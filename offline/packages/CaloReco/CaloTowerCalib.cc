#include "CaloTowerCalib.h"
#include "CaloTowerDefs.h"

#include <calobase/TowerInfo.h>  // for TowerInfo
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoContainerv1.h>
#include <calobase/TowerInfoContainerv2.h>
#include <calobase/TowerInfov1.h>
#include <calobase/TowerInfov2.h>

#include <cdbobjects/CDBTTree.h>  // for CDBTTree

#include <ffamodules/CDBInterface.h>

#include <ffaobjects/EventHeader.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/SubsysReco.h>  // for SubsysReco

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>    // for PHIODataNode
#include <phool/PHNode.h>          // for PHNode
#include <phool/PHNodeIterator.h>  // for PHNodeIterator
#include <phool/PHObject.h>        // for PHObject
#include <phool/getClass.h>
#include <phool/phool.h>
#include <phool/recoConsts.h>

#include <mbd/MbdOut.h>

#include <TSystem.h>

#include <cmath>
#include <cstdlib>    // for exit
#include <exception>  // for exception
#include <iostream>   // for operator<<, basic_ostream
#include <stdexcept>  // for runtime_error

//____________________________________________________________________________..
CaloTowerCalib::CaloTowerCalib(const std::string &name)
  : SubsysReco(name)
  , m_dettype(CaloTowerDefs::HCALOUT)
  , m_detector("HCALOUT")
  , m_DETECTOR(TowerInfoContainer::HCAL)
{
  if (Verbosity() > 0)
  {
    std::cout << "CaloTowerCalib::CaloTowerCalib(const std::string &name) Calling ctor" << std::endl;
  }
}

//____________________________________________________________________________..
CaloTowerCalib::~CaloTowerCalib()
{
  delete cdbttree;
  delete cdbttree_time;
  delete cdbttree_ZScrosscalib;
  if (Verbosity() > 0)
  {
    std::cout << "CaloTowerCalib::~CaloTowerCalib() Calling dtor" << std::endl;
  }
}

//____________________________________________________________________________..
int CaloTowerCalib::InitRun(PHCompositeNode *topNode)
{
  PHNodeIterator nodeIter(topNode);

  if (m_dettype == CaloTowerDefs::CEMC)
  {
    m_detector = "CEMC";
    m_DETECTOR = TowerInfoContainer::EMCAL;
  }
  else if (m_dettype == CaloTowerDefs::HCALIN)
  {
    m_detector = "HCALIN";
    m_DETECTOR = TowerInfoContainer::HCAL;
  }
  else if (m_dettype == CaloTowerDefs::HCALOUT)
  {
    m_detector = "HCALOUT";
    m_DETECTOR = TowerInfoContainer::HCAL;
  }
  else if (m_dettype == CaloTowerDefs::ZDC)
  {
    m_detector = "ZDC";
    m_DETECTOR = TowerInfoContainer::ZDC;
  }
  else if (m_dettype == CaloTowerDefs::SEPD)
  {
    m_detector = "SEPD";
    m_DETECTOR = TowerInfoContainer::SEPD;
  }

  m_apply_neg_energy_threshold = m_doNegEnergyThreshold &&
                                 (m_dettype == CaloTowerDefs::CEMC ||
                                  m_dettype == CaloTowerDefs::HCALIN ||
                                  m_dettype == CaloTowerDefs::HCALOUT);

  ///////////////////////////////////////
  // energy calibration getting from CDB
  std::string default_time_independent_calib = m_detector+"_calib_ADC_to_ETower_default";
  if (!m_overrideCalibName)
  {
    m_calibName = m_detector+"_calib_ADC_to_ETower";
  }
  if (!m_overrideFieldName)
  {
    m_fieldname = m_detector+"_calib_ADC_to_ETower";
  }

  if (m_giveDirectURL)
  {
    cdbttree = new CDBTTree(m_directURL);
  }
  else
  {
    std::string calibdir = CDBInterface::instance()->getUrl(m_calibName);
    if (!calibdir.empty())
    {
      cdbttree = new CDBTTree(calibdir);
    }
    else
    {
      if (m_doAbortNoEnergyCalib)
      {
        std::cout << "CaloTowerCalib::InitRun: No energy calibration found for " << m_calibName << " and abort mode is set. Exiting." << std::endl;
        gSystem->Exit(1);
      }

      calibdir = CDBInterface::instance()->getUrl(default_time_independent_calib);

      if (calibdir.empty())
      {
        std::cout << "CaloTowerCalib::::InitRun No EMCal Calibration NOT even a default" << std::endl;
        exit(1);
      }
      cdbttree = new CDBTTree(calibdir);
      std::cout << "CaloTowerCalib::::InitRun No specific file for " << m_calibName << " found, using default calib " << default_time_independent_calib << std::endl;
    }
  }

  //////////////////////////////////
  //time calibration getting the CDB
  m_calibName_time = m_detector + "_meanTime";
  m_fieldname_time = "time";
  std::string calibdir;

  if (m_giveDirectURL_time)
  {
    calibdir = m_directURL_time;
    std::cout << "CaloTowerCalib::InitRun: Using setted url " << calibdir << std::endl;
    cdbttree_time = new CDBTTree(calibdir);
  }
  else
  {
    calibdir = CDBInterface::instance()->getUrl(m_calibName_time);
    if (!calibdir.empty())
    {
      cdbttree_time = new CDBTTree(calibdir);
      if (Verbosity() > 0)
      {
        std::cout << "CaloTowerCalib:InitRun Found " << m_calibName_time << " doing time calibration" << std::endl;
      }
    }
    else
    {
      if (m_doAbortNoTimeCalib)
      {
        std::cout << "CaloTowerCalib::InitRun: No time calibration found for " << m_calibName_time << " and abort mode is set. Exiting." << std::endl;
        gSystem->Exit(1);
      }
      m_dotimecalib = false;
      if (Verbosity() > 0)
      {
        std::cout << "CaloTowerCalib::InitRun no timing info, " << m_calibName_time << " not found, not doing time calibration" << std::endl;
      }
    }
  }

  ////////////////////////////////////
  //Zero suppression cross calibration getting the CDB
  m_calibName_ZScrosscalib = m_detector + "_ZSCrossCalib";
  m_calibName_ZScrosscalibT0 = m_detector + "_ZSCrossCalibT0";
  m_fieldname_ZScrosscalib = "ratio";
  m_fieldname_ZScrosscalib_minus5 = "ratio_minus5";
  m_fieldname_ZScrosscalib_main = "ratio_main";
  m_fieldname_ZScrosscalib_plus5 = "ratio_plus5";
  m_has_ZScrosscalibT0 = false;

  if (m_doZScrosscalib)
  {
    bool is_t0_supported = (m_dettype == CaloTowerDefs::CEMC ||
                            m_dettype == CaloTowerDefs::HCALIN ||
                            m_dettype == CaloTowerDefs::HCALOUT);

    if (m_doZScrosscalibT0 && is_t0_supported)
    {
      if (m_giveDirectURL_ZScrosscalibT0)
      {
        calibdir = m_directURL_ZScrosscalibT0;
        std::cout << "CaloTowerCalib::InitRun: Using setted url for ZScrosscalibT0 " << calibdir << std::endl;
        cdbttree_ZScrosscalib = new CDBTTree(calibdir);
        m_has_ZScrosscalibT0 = true;
      }
      else
      {
        calibdir = CDBInterface::instance()->getUrl(m_calibName_ZScrosscalibT0);
        if (!calibdir.empty())
        {
          cdbttree_ZScrosscalib = new CDBTTree(calibdir);
          m_has_ZScrosscalibT0 = true;
          if (Verbosity() > 0)
          {
            std::cout << "CaloTowerCalib:InitRun Found " << m_calibName_ZScrosscalibT0 << " doing T0-dependent ZS cross calibration" << std::endl;
          }
        }
        else
        {
          if (Verbosity() > 0)
          {
            std::cout << "CaloTowerCalib::InitRun No T0-dependent ZS cross calib found for " << m_calibName_ZScrosscalibT0 << ", falling back to standard ZS cross calib." << std::endl;
          }
        }
      }
    }

    if (!m_has_ZScrosscalibT0)
    {
      if (m_giveDirectURL_ZScrosscalib)
      {
        calibdir = m_directURL_ZScrosscalib;
        std::cout << "CaloTowerCalib::InitRun: Using setted url " << calibdir << std::endl;
        cdbttree_ZScrosscalib = new CDBTTree(calibdir);
      }
      else
      {
        calibdir = CDBInterface::instance()->getUrl(m_calibName_ZScrosscalib);
        if (!calibdir.empty())
        {
          cdbttree_ZScrosscalib = new CDBTTree(calibdir);
          if (Verbosity() > 0)
          {
            std::cout << "CaloTowerCalib:InitRun Found " << m_calibName_ZScrosscalib << " doing ZS cross calibration" << std::endl;
          }
        }
        else
        {
          if (m_doAbortNoZSCalib)
          {
            std::cout << "CaloTowerCalib::InitRun: No ZS cross calibration found for " << m_calibName_ZScrosscalib << " and abort mode is set. Exiting." << std::endl;
            gSystem->Exit(1);
          }
          m_doZScrosscalib = false;
          if (Verbosity() > 0)
          {
            std::cout << "CaloTowerCalib::InitRun no ZS cross calib info, " << m_calibName_ZScrosscalib << " not found, not doing ZS cross calibration" << std::endl;
          }
        }
      }
    }
  }

  LoadZSNegEnergyCut();

  PHNodeIterator iter(topNode);

  // Looking for the DST node
  PHCompositeNode *dstNode;
  dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cout << Name() << "::" << m_detector << "::" << __PRETTY_FUNCTION__
              << "DST Node missing, doing nothing." << std::endl;
    exit(1);
  }
  try
  {
    CreateNodeTree(topNode);
    LoadCalib(topNode);
  }
  catch (std::exception &e)
  {
    std::cout << e.what() << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (Verbosity() > 0)
  {
    topNode->print();
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________..
void CaloTowerCalib::LoadZSNegEnergyCut()
{
  // One payload per dataset with one cut in GeV per calorimeter (single floats CEMC, HCALIN, HCALOUT).
  // Without a payload (e.g. MC) no cut is applied.
  m_apply_ZSNegEnergyCut = false;
  if (!m_doZSNegEnergyCut || (m_dettype != CaloTowerDefs::CEMC &&
                              m_dettype != CaloTowerDefs::HCALIN &&
                              m_dettype != CaloTowerDefs::HCALOUT))
  {
    return;
  }

  std::string url = m_directURL_ZSNegEnergyCut;
  if (!m_giveDirectURL_ZSNegEnergyCut)
  {
    // getUrl() ends the job if these flags are missing. Jobs with only local calibration files do not need them.
    // Payloads already found without the flags come from CDBInterface::ReadCalibrationsFromFile(), which works without them.
    recoConsts *rc = recoConsts::instance();
    if ((!rc->FlagExist("CDB_GLOBALTAG") || !rc->FlagExist("TIMESTAMP")) && CDBInterface::instance()->getUrls().empty())
    {
      std::cout << "CaloTowerCalib::InitRun: CDB_GLOBALTAG or TIMESTAMP not set, no negative energy cut on ZS towers of " << m_detector << std::endl;
      return;
    }
    url = CDBInterface::instance()->getUrl(m_calibName_ZSNegEnergyCut);
  }
  if (url.empty())
  {
    if (Verbosity() > 0)
    {
      std::cout << "CaloTowerCalib::InitRun " << m_calibName_ZSNegEnergyCut << " not found, no negative energy cut on ZS towers" << std::endl;
    }
    return;
  }

  CDBTTree cuttree(url);
  m_ZSNegEnergyCut = cuttree.GetSingleFloatValue(m_detector);
  // a missing value reads as NaN; a cut that is not negative would flag good towers
  if (!std::isfinite(m_ZSNegEnergyCut) || m_ZSNegEnergyCut >= 0.0F)
  {
    std::cout << "CaloTowerCalib::InitRun: invalid ZS negative energy cut " << m_ZSNegEnergyCut << " for " << m_detector
              << " in " << url << ", not applied" << std::endl;
    return;
  }
  m_apply_ZSNegEnergyCut = true;
  if (Verbosity() > 0)
  {
    std::cout << "CaloTowerCalib::InitRun " << m_detector << " ZS towers below " << m_ZSNegEnergyCut << " GeV are flagged isBadChi2, from " << url << std::endl;
  }
}

//____________________________________________________________________________..
void CaloTowerCalib::LoadCalib(PHCompositeNode *topNode)
{
  TowerInfoContainer *_raw_towers = findNode::getClass<TowerInfoContainer>(topNode, RawTowerNodeName);
  unsigned int ntowers = _raw_towers->size();
  m_cdbInfo_vec.resize(ntowers);

  for (unsigned int channel = 0; channel < ntowers; channel++)
  {
    unsigned int key = _raw_towers->encode_key(channel);

    m_cdbInfo_vec[channel].calibconst = cdbttree->GetFloatValue(key, m_fieldname);

    if (m_doZScrosscalib)
    {
      m_cdbInfo_vec[channel].crosscalibconst = cdbttree_ZScrosscalib->GetFloatValue(key, m_fieldname_ZScrosscalib);
      if (m_has_ZScrosscalibT0)
      {
        m_cdbInfo_vec[channel].crosscalibconst_minus5 = cdbttree_ZScrosscalib->GetFloatValue(key, m_fieldname_ZScrosscalib_minus5);
        m_cdbInfo_vec[channel].crosscalibconst_main = cdbttree_ZScrosscalib->GetFloatValue(key, m_fieldname_ZScrosscalib_main);
        m_cdbInfo_vec[channel].crosscalibconst_plus5 = cdbttree_ZScrosscalib->GetFloatValue(key, m_fieldname_ZScrosscalib_plus5);
      }
    }

    if(m_dotimecalib)
    {
      m_cdbInfo_vec[channel].meantime = cdbttree_time->GetFloatValue(key, m_fieldname_time);
    }
  }
}

//____________________________________________________________________________..
CaloTowerCalib::BunchT0 CaloTowerCalib::getBunchT0(PHCompositeNode *topNode) const
{
  MbdOut *mbdout = findNode::getClass<MbdOut>(topNode, "MbdOut");
  if (!mbdout)
  {
    return BunchT0::OUT_OF_RANGE;
  }
  float t0 = mbdout->get_t0();
  if (!std::isfinite(t0))
  {
    return BunchT0::OUT_OF_RANGE;
  }
  if (t0 >= -7.5F && t0 < -2.5F)
  {
    return BunchT0::MINUS5;
  }
  if (t0 >= -2.5F && t0 < 2.5F)
  {
    return BunchT0::MAIN;
  }
  if (t0 >= 2.5F && t0 < 7.5F)
  {
    return BunchT0::PLUS5;
  }
  return BunchT0::OUT_OF_RANGE;
}

//____________________________________________________________________________..
int CaloTowerCalib::process_event(PHCompositeNode *topNode)
{
  TowerInfoContainer *_raw_towers = findNode::getClass<TowerInfoContainer>(topNode, RawTowerNodeName);
  TowerInfoContainer *_calib_towers = findNode::getClass<TowerInfoContainer>(topNode, CalibTowerNodeName);
  unsigned int ntowers = _raw_towers->size();

  BunchT0 bunch = BunchT0::OUT_OF_RANGE;
  if (m_doZScrosscalib && m_has_ZScrosscalibT0)
  {
    bunch = getBunchT0(topNode);
  }

  for (unsigned int channel = 0; channel < ntowers; channel++)
  {
    TowerInfo *caloinfo_raw = _raw_towers->get_tower_at_channel(channel);
    TowerInfo *calib_tower = _calib_towers->get_tower_at_channel(channel);
    calib_tower->copy_tower(caloinfo_raw);
    float raw_amplitude = caloinfo_raw->get_energy();
    float calibconst = m_cdbInfo_vec[channel].calibconst;
    bool isZS = caloinfo_raw->get_isZS();

    float calib_energy = 0.0F;
    if (isZS && m_doZScrosscalib)
    {
      float crosscalibconst = 0.0F;
      if (m_has_ZScrosscalibT0)
      {
        switch (bunch)
        {
          case BunchT0::MINUS5:
            crosscalibconst = m_cdbInfo_vec[channel].crosscalibconst_minus5;
            break;
          case BunchT0::MAIN:
            crosscalibconst = m_cdbInfo_vec[channel].crosscalibconst_main;
            break;
          case BunchT0::PLUS5:
            crosscalibconst = m_cdbInfo_vec[channel].crosscalibconst_plus5;
            break;
          case BunchT0::OUT_OF_RANGE:
          default:
            crosscalibconst = m_cdbInfo_vec[channel].crosscalibconst;
            break;
        }
        if (crosscalibconst <= 0.0F)
        {
          crosscalibconst = m_cdbInfo_vec[channel].crosscalibconst;
        }
      }
      else
      {
        crosscalibconst = m_cdbInfo_vec[channel].crosscalibconst;
      }

      // The ZSCrossCalib CDB tree stores <E_ZS / E_template> directly from CaloFittingQA.
      // Invert the ratio (E_template / E_ZS) so multiplying raw ZS amplitude (E_ZS) scales it back
      // to the template-fit energy scale. Default to 1.0 if unmeasured or non-positive.
      if (crosscalibconst > 0.0F)
      {
        crosscalibconst = 1.0F / crosscalibconst;
      }
      else
      {
        crosscalibconst = 1.0F;
      }
      calib_energy = raw_amplitude * calibconst * crosscalibconst;
    }
    else
    {
      calib_energy = raw_amplitude * calibconst;
    }
    calib_tower->set_energy(calib_energy);

    if (m_apply_neg_energy_threshold && calib_energy < m_negEnergyThreshold)
    {
      calib_tower->set_isBadChi2(true);
    }

    if (isZS && m_apply_ZSNegEnergyCut && calib_energy < m_ZSNegEnergyCut)
    {
      calib_tower->set_isBadChi2(true);
    }

    if (calibconst == 0)
    {
      calib_tower->set_isNoCalib(true);
    }
    if(m_dotimecalib)
    {
      //timing is not useful for ZS towers
      if(!isZS)
      {
      //I realized that there is no point to do timing calibration for the towerinfov1 object since the resolution is not enough...
      float raw_time = caloinfo_raw->get_time();
      float meantime = m_cdbInfo_vec[channel].meantime;
      calib_tower->set_time(raw_time - meantime);
      }
    }
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

void CaloTowerCalib::CreateNodeTree(PHCompositeNode *topNode)
{
  PHNodeIterator iter(topNode);
  PHCompositeNode *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cerr << Name() << "::" << m_detector << "::" << __PRETTY_FUNCTION__
              << "DST Node missing, doing nothing." << std::endl;
    throw std::runtime_error("Failed to find DST node in RawTowerCalibration::CreateNodes");
  }
  // detector node

  PHCompositeNode *DetNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", m_detector));

  if (!DetNode)
  {
    DetNode = new PHCompositeNode(m_detector);
    dstNode->addNode(DetNode);
  }

  // towers
  RawTowerNodeName = m_inputNodePrefix + m_detector;
  TowerInfoContainer *_raw_towers = findNode::getClass<TowerInfoContainer>(dstNode, RawTowerNodeName);
  if (!_raw_towers)
  {
    std::cout << Name() << "::" << m_detector << "::" << __PRETTY_FUNCTION__
              << " " << RawTowerNodeName << " Node missing, doing bail out!"
              << std::endl;
    throw std::runtime_error(
        "Failed to find " + RawTowerNodeName + " node in RawTowerCalibration::CreateNodes");
  }

  CalibTowerNodeName = m_outputNodePrefix + m_detector;
  TowerInfoContainer *_calib_towers = findNode::getClass<TowerInfoContainer>(dstNode, CalibTowerNodeName);
  if (!_calib_towers)
  {
    _calib_towers = dynamic_cast<TowerInfoContainer *>(_raw_towers->CloneMe());
  }
  PHIODataNode<PHObject> *calibtowerNode = new PHIODataNode<PHObject>(_calib_towers, CalibTowerNodeName, "PHObject");
  DetNode->addNode(calibtowerNode);
  return;
}
