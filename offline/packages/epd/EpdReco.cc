#include "EpdReco.h"

#include "EpdGeomV2.h"

#include <caloreco/CaloTowerDefs.h>

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoContainerv1.h>
#include <calobase/TowerInfoDefs.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNode.h>  // for PHNode
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>  // for PHObject
#include <phool/getClass.h>
#include <phool/phool.h>  // for PHWHERE

#include <algorithm>  // for min
#include <array>      // for array
#include <cmath>      // for M_PI, std::isfinite
#include <iostream>
#include <string>

EpdReco::EpdReco(const std::string &name)
  : CaloTowerCalib(name)
{
  set_detector_type(CaloTowerDefs::SEPD);
  // sEPD: energy calibration only (no time calibration, no ZS cross calibration)
  set_doCalibOnly();
  set_doZScrosscalibT0(false);
  FillTilePhi0Array();
  FillTilePhiArray();
}

int EpdReco::InitRun(PHCompositeNode *topNode)
{
  int iret = CaloTowerCalib::InitRun(topNode);
  if (iret != Fun4AllReturnCodes::EVENT_OK)
  {
    return iret;
  }

  const TowerInfoContainer *rawtowers = findNode::getClass<TowerInfoContainer>(topNode, m_rawNodeName);
  if (!rawtowers || rawtowers->size() != 744)
  {
    std::cout << PHWHERE << " " << m_rawNodeName << " has " << (rawtowers ? rawtowers->size() : 0)
              << " towers, expected 744 - aborting run" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  // the calibrated towers are a copy of the raw ones: without status bits isNoCalib and isHot would be lost
  if (dynamic_cast<const TowerInfoContainerv1 *>(rawtowers))
  {
    std::cout << PHWHERE << " " << m_rawNodeName << " is a TowerInfoContainerv1, which has no status bits"
              << " (isNoCalib, isHot); build the sEPD towers with CaloTowerDefs::kPRDFTowerv4 or a waveform"
              << " type - aborting run" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_badConst.fill(false);

  return FillGeometry(topNode);
}

int EpdReco::process_event(PHCompositeNode *topNode)
{
  int iret = CaloTowerCalib::process_event(topNode);
  if (iret != Fun4AllReturnCodes::EVENT_OK)
  {
    return iret;
  }
  // CaloTowerCalib flags only a constant of exactly 0; a key missing from the payload reads back as NaN, and a
  // negative constant gives a negative energy. Seen from the towers (energy = raw x constant), for a finite raw
  // amplitude: energy not finite = constant not finite; raw and energy of opposite sign = constant < 0.
  // Such a channel gets energy 0 and isNoCalib, from the first event it shows up in to the end of the run.
  TowerInfoContainer *rawtowers = findNode::getClass<TowerInfoContainer>(topNode, m_rawNodeName);
  TowerInfoContainer *calibtowers = findNode::getClass<TowerInfoContainer>(topNode, m_calibNodeName);
  if (!rawtowers || !calibtowers)
  {
    std::cout << PHWHERE << " " << m_rawNodeName << " or " << m_calibNodeName << " missing - aborting run" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  std::string newBad;
  const unsigned int ntowers = std::min<unsigned int>(calibtowers->size(), m_badConst.size());
  for (unsigned int ch = 0; ch < ntowers; ch++)
  {
    TowerInfo *calibtower = calibtowers->get_tower_at_channel(ch);
    if (!m_badConst[ch])
    {
      const float raw = rawtowers->get_tower_at_channel(ch)->get_energy();
      const float energy = calibtower->get_energy();
      if (std::isfinite(raw) && (!std::isfinite(energy) || (raw != 0 && energy * raw < 0)))
      {
        m_badConst[ch] = true;
        newBad += " " + std::to_string(ch);
      }
    }
    if (m_badConst[ch])
    {
      calibtower->set_energy(0);
      calibtower->set_isNoCalib(true);
    }
  }
  if (!newBad.empty())
  {
    std::cout << PHWHERE << " calibration constant not finite or negative for channel(s)" << newBad
              << ": energy 0, isNoCalib for the rest of the run" << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int EpdReco::FillGeometry(PHCompositeNode *topNode)
{
  PHNodeIterator node_itr(topNode);
  PHCompositeNode *runNode = dynamic_cast<PHCompositeNode *>(node_itr.findFirst("PHCompositeNode", "RUN"));
  if (!runNode)
  {
    std::cout << PHWHERE << "RUN Node not found - that is fatal" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  PHNodeIterator runiter(runNode);
  PHCompositeNode *DetNode = dynamic_cast<PHCompositeNode *>(runiter.findFirst("PHCompositeNode", m_Detector));
  if (!DetNode)
  {
    DetNode = new PHCompositeNode(m_Detector);
    runNode->addNode(DetNode);
  }

  EpdGeom *epdGeom = findNode::getClass<EpdGeom>(topNode, "TOWERGEOM_EPD");
  if (!epdGeom)
  {
    epdGeom = new EpdGeomV2();
    PHIODataNode<PHObject> *newNode = new PHIODataNode<PHObject>(epdGeom, "TOWERGEOM_EPD", "PHObject");
    DetNode->addNode(newNode);
  }

  // fill epd geometry
  unsigned int epdchannels = 744;
  for (unsigned int ch = 0; ch < epdchannels; ch++)
  {
    unsigned int thiskey = TowerInfoDefs::encode_epd(ch);
    epdGeom->set_z(thiskey, GetTileZ(TowerInfoDefs::get_epd_arm(thiskey)));
    epdGeom->set_r(thiskey, GetTileR(TowerInfoDefs::get_epd_rbin(thiskey)));
    if (TowerInfoDefs::get_epd_rbin(thiskey) == 0)
    {
      epdGeom->set_phi0(thiskey, GetTilePhi0(TowerInfoDefs::get_epd_phibin(thiskey)));
    }
    else
    {
      epdGeom->set_phi(thiskey, GetTilePhi(TowerInfoDefs::get_epd_phibin(thiskey)));
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

float EpdReco::GetTilePhi(int thisphi)
{
  return tilephi.at(thisphi);
}

float EpdReco::GetTilePhi0(int thisphi0)
{
  return tilephi0.at(thisphi0);
}

float EpdReco::GetTileR(int thisr)
{
  static const std::array<float, 16> tileR{
      6.8, 11.2, 15.6, 20.565, 26.095, 31.625, 37.155, 42.685,
      48.215, 53.745, 59.275, 64.805, 70.335, 75.865, 81.395, 86.925};
  return tileR.at(thisr);
}

float EpdReco::GetTileZ(int thisz)
{
  static const std::array<float, 2> tileZ{-316.0, 316.0};
  return tileZ.at(thisz);
}

void EpdReco::FillTilePhiArray()
{
  size_t i = 0;
  for (float &iter : tilephi)
  {
    iter = ((2 * i + 1) * M_PI) / 24;
    i++;
  }
  return;
}

void EpdReco::FillTilePhi0Array()
{
  size_t i = 0;
  for (float &iter : tilephi0)
  {
    iter = ((2 * i + 1) * M_PI) / 12;
    i++;
  }
  return;
}
