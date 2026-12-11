#include "JetInsituCalib.h"

#include "Jet.h"
#include "JetContainer.h"
#include "JetContainerv3.h"

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TSystem.h>

#include <algorithm>  // for std::clamp, std::max, std::min
#include <cmath>
#include <iostream>
#include <string>

JetInsituCalib::JetInsituCalib(const std::string &name)
  : SubsysReco(name)
{
}

JetInsituCalib::~JetInsituCalib()
{
  clearCalib();
}

void JetInsituCalib::clearCalib()
{
  delete m_fPa;
  delete m_gPaLow;
  delete m_gPaHigh;
  m_fPa = nullptr;
  m_gPaLow = nullptr;
  m_gPaHigh = nullptr;
  m_doInsitu = false;
  m_nBadPa = 0;
}

int JetInsituCalib::InitRun(PHCompositeNode *topNode)
{
  // Node name and jet radius have no defaults and must be set by the user.
  if (m_inputCalibNode.empty() || jet_radius <= 0)
  {
    std::cout << PHWHERE << " JetInsituCalib::InitRun() : set_InputCalibNode and set_JetRadius must both be set! Exiting." << std::endl;
    gSystem->Exit(1);
  }
  m_rIndex = static_cast<int>(jet_radius * 10 + 0.1);

  // Reset per run, so a run never keeps an earlier run's calibration.
  clearCalib();
  m_isSim = isSimulation(topNode);
  if (m_isSim)
  {
    std::cout << "JetInsituCalib::InitRun() : simulation (truth nodes found); no in-situ JES for "
              << m_inputCalibNode << " (pt_insitu stays NaN)." << std::endl;
    return Fun4AllReturnCodes::EVENT_OK;
  }

  initInsitu();
  return Fun4AllReturnCodes::EVENT_OK;
}

// Loads pa and its uncertainty band for this radius. On any failure m_doInsitu stays false and the
// jets get pt_insitu* = pt_calib, with a warning.
void JetInsituCalib::initInsitu()
{
  const std::string notApplied = " In-situ JES NOT applied: pt_insitu, pt_insitu_up and pt_insitu_down are set to pt_calib.";

  std::string calibFile = m_calibFileOverride.empty() ? fetchCalibDir("JES_Insitu") : m_calibFileOverride;
  if (calibFile.empty())
  {
    std::cout << PHWHERE << " JetInsituCalib::initInsitu() : WARNING: no JES_Insitu payload found for "
              << m_inputCalibNode << " (R = " << jet_radius << ")!" << notApplied << std::endl;
    return;
  }

  TFile *file = TFile::Open(calibFile.c_str(), "READ");
  if (!file || file->IsZombie())
  {
    std::cout << PHWHERE << " JetInsituCalib::initInsitu() : WARNING: could not open JES_Insitu payload " << calibFile
              << " for " << m_inputCalibNode << "!" << notApplied << std::endl;
    delete file;
    return;
  }

  const std::string r_suffix = "_R0" + std::to_string(m_rIndex);
  const std::string fName = "fJES_pa" + r_suffix;
  const std::string lowName = "gJES_pa_low" + r_suffix;
  const std::string highName = "gJES_pa_high" + r_suffix;
  auto *fPa = dynamic_cast<TF1 *>(file->Get(fName.c_str()));
  auto *gLow = dynamic_cast<TGraph *>(file->Get(lowName.c_str()));
  auto *gHigh = dynamic_cast<TGraph *>(file->Get(highName.c_str()));
  if (!fPa || !gLow || !gHigh || gLow->GetN() < 1 || gHigh->GetN() < 1)
  {
    std::cout << PHWHERE << " JetInsituCalib::initInsitu() : WARNING: JES_Insitu payload " << calibFile << " has no "
              << fName << " / " << lowName << " / " << highName << " for R = " << jet_radius << "!" << notApplied << std::endl;
    file->Close();
    delete file;
    return;
  }

  // cloned and detached from the file so it can be closed below
  m_fPa = dynamic_cast<TF1 *>(fPa->Clone());
  m_gPaLow = dynamic_cast<TGraph *>(gLow->Clone());
  m_gPaHigh = dynamic_cast<TGraph *>(gHigh->Clone());
  file->Close();
  delete file;

  // pT range of the band: the overlap of the two graphs (graph points are in increasing pT)
  m_gPaLow->Sort();
  m_gPaHigh->Sort();
  m_ptMin = std::max(m_gPaLow->GetX()[0], m_gPaHigh->GetX()[0]);
  m_ptMax = std::min(m_gPaLow->GetX()[m_gPaLow->GetN() - 1], m_gPaHigh->GetX()[m_gPaHigh->GetN() - 1]);
  if (!(std::isfinite(m_ptMin) && std::isfinite(m_ptMax) && m_ptMin <= m_ptMax))
  {
    std::cout << PHWHERE << " JetInsituCalib::initInsitu() : WARNING: JES_Insitu payload " << calibFile << " has no common pT range in "
              << lowName << " and " << highName << " (" << m_ptMin << "-" << m_ptMax << " GeV)!" << notApplied << std::endl;
    clearCalib();
    return;
  }

  // every value used must be a valid response
  for (double pt : {m_ptMin, m_ptMax, 0.5 * (m_ptMin + m_ptMax)})
  {
    double paLow = 0;
    double paHigh = 0;
    const double pa = evalPa(pt, paLow, paHigh);
    if (!validPa(pa, paLow, paHigh))
    {
      std::cout << PHWHERE << " JetInsituCalib::initInsitu() : WARNING: JES_Insitu payload " << calibFile
                << " gives no valid pa for R = " << jet_radius << " at pT = " << pt << " (pa " << pa << ", low " << paLow
                << ", high " << paHigh << ")!" << notApplied << std::endl;
      clearCalib();
      return;
    }
  }
  m_doInsitu = true;

  double paLow = 0;
  double paHigh = 0;
  const double ptRef = 0.5 * (m_ptMin + m_ptMax);
  const double pa = evalPa(ptRef, paLow, paHigh);
  std::cout << "JetInsituCalib::initInsitu() : " << m_inputCalibNode << " R = " << jet_radius << ": pa(" << ptRef
            << " GeV) = " << pa << " -" << pa - paLow << " +" << paHigh - pa << ", band " << m_ptMin << "-" << m_ptMax
            << " GeV (" << calibFile << ")" << std::endl;
}

// pa at the jet's calibrated pT, then its uncertainty band at the in-situ corrected pT (pt_calib / pa),
// both clamped to the band's pT range.
double JetInsituCalib::evalPa(double pt_calib, double &paLow, double &paHigh) const
{
  const double pa = m_fPa->Eval(std::clamp(pt_calib, m_ptMin, m_ptMax));
  const double x = std::clamp(pt_calib / pa, m_ptMin, m_ptMax);
  paLow = m_gPaLow->Eval(x);
  paHigh = m_gPaHigh->Eval(x);
  return pa;
}

bool JetInsituCalib::validPa(double pa, double paLow, double paHigh)
{
  return std::isfinite(pa) && pa > 0 && std::isfinite(paLow) && paLow > 0 && std::isfinite(paHigh) && paHigh > 0;
}

int JetInsituCalib::process_event(PHCompositeNode *topNode)
{
  if (m_isSim)
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }

  JetContainer *jets = findNode::getClass<JetContainer>(topNode, m_inputCalibNode);
  if (!jets)
  {
    std::cout << PHWHERE << " WARNING::Missing node " << m_inputCalibNode << "! Exiting." << std::endl;
    gSystem->Exit(1);
  }

  // The in-situ pT is stored in the jets (pt_insitu*) and starts from pt_calib: only Jetv3 jets hold these, and
  // pt_calib is filled by JetCalib run in place on a JetContainerv3.
  if (!m_checkedInput)
  {
    if (!dynamic_cast<JetContainerv3 *>(jets))
    {
      std::cout << PHWHERE << " JetInsituCalib : node " << m_inputCalibNode
                << " is not a JetContainerv3; use the jet node that JetCalib calibrates in place. Exiting." << std::endl;
      gSystem->Exit(1);
    }
    for (auto *jet : *jets)
    {
      if (!std::isfinite(jet->get_pt_calib()))
      {
        std::cout << PHWHERE << " JetInsituCalib : jets in " << m_inputCalibNode
                  << " have no pt_calib (run JetCalib on this node before JetInsituCalib). Exiting." << std::endl;
        gSystem->Exit(1);
      }
      m_checkedInput = true;  // checked once a jet was seen
      break;
    }
  }

  for (auto *jet : *jets)
  {
    const float pt_calib = jet->get_pt_calib();
    double pa = 1;
    double paLow = 1;
    double paHigh = 1;
    if (m_doInsitu)
    {
      pa = evalPa(pt_calib, paLow, paHigh);
      // InitRun checks the response only at a few pT points; a jet where it is not valid gets pt_calib
      if (!validPa(pa, paLow, paHigh))
      {
        if (m_nBadPa++ == 0)
        {
          std::cout << PHWHERE << " JetInsituCalib : WARNING: no valid pa for a jet in " << m_inputCalibNode << " at calib pT "
                    << pt_calib << " (pa " << pa << ", low " << paLow << ", high " << paHigh
                    << "); such jets get pt_insitu* = pt_calib (further ones this run are not reported)." << std::endl;
        }
        pa = paLow = paHigh = 1;
      }
    }
    jet->set_pt_insitu(pt_calib / pa);
    jet->set_pt_insitu_up(pt_calib / paLow);
    jet->set_pt_insitu_down(pt_calib / paHigh);

    if (Verbosity() > 10)
    {
      std::cout << "JetInsituCalib::process_event : jet " << jet->get_id() << " calib pT " << pt_calib
                << " insitu pT " << jet->get_pt_insitu() << " (up " << jet->get_pt_insitu_up()
                << ", down " << jet->get_pt_insitu_down() << ")" << std::endl;
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

std::string JetInsituCalib::fetchCalibDir(const char *calibType)
{
  std::string calibName = calibType;
  return CDBInterface::instance()->getUrl(calibName);
}

// Simulation: the Geant4 truth container or the HepMC event map is on the node tree
// (never in data DSTs). Looked up by name, so jetbase needs no simulation libraries.
bool JetInsituCalib::isSimulation(PHCompositeNode *topNode)
{
  PHNodeIterator iter(topNode);
  return iter.findFirst("PHIODataNode", "G4TruthInfo") || iter.findFirst("PHIODataNode", "PHHepMCGenEventMap");
}
