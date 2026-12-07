#include "JetSmear.h"

#include "Jet.h"
#include "JetContainer.h"
#include "JetContainerv3.h"

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TAxis.h>
#include <TFile.h>
#include <TH1.h>
#include <TSystem.h>

#include <algorithm>  // for std::sort
#include <array>
#include <bit>
#include <cmath>
#include <iostream>  // for operator<<, basic_ostream
#include <string>

JetSmear::JetSmear(const std::string &name)
  : SubsysReco(name)
{
}

JetSmear::~JetSmear()
{
  for (auto *h : m_JerSmearBand)
  {
    delete h;
  }
}

int JetSmear::InitRun(PHCompositeNode * /*topNode*/)
{
  // Node names and jet radius have no defaults and must be set by the user.
  if (m_inputCalibNode.empty() || m_inputTruthNode.empty() || jet_radius <= 0)
  {
    std::cout << PHWHERE << " JetSmear::InitRun() : set_InputCalibNode, set_InputTruthNode, and set_JetRadius must all be set! Exiting." << std::endl;
    gSystem->Exit(1);
  }
  m_rIndex = static_cast<int>(jet_radius * 10 + 0.1);
  if (dr_cut <= 0)
  {
    std::cout << PHWHERE << " JetSmear::InitRun() : set_dRCut must be > 0 (got " << dr_cut << ")! Exiting." << std::endl;
    gSystem->Exit(1);
  }
  if (Verbosity() > 0)
  {
    std::cout << "JetSmear::InitRun : " << m_inputCalibNode << " / " << m_inputTruthNode << ", R = " << jet_radius
              << ", matching dR < " << dr_cut << " with reco pt_calib > " << m_minRecoPt << " GeV, "
              << (m_useEMfracCalib ? "EMfrac" : "legacy") << " calibration, seed offset " << m_seedOffset << std::endl;
  }

  // Load the JER smear band histograms.
  return initSmearing();
}

int JetSmear::initSmearing()
{
  std::string calibFile = m_calibFileOverride.empty() ? fetchCalibDir("JERSmear") : m_calibFileOverride;
  if (calibFile.empty())
  {
    std::cout << PHWHERE << " JetSmear::initSmearing() : No JERSmear calibration file found! Exiting." << std::endl;
    gSystem->Exit(1);
  }

  TFile *smearFile = TFile::Open(calibFile.c_str(), "READ");
  if (!smearFile || smearFile->IsZombie())
  {
    std::cout << PHWHERE << " JetSmear::initSmearing() : Could not open calibration file " << calibFile << "! Exiting." << std::endl;
    gSystem->Exit(1);
  }

  const std::string r_suffix = "_r0" + std::to_string(m_rIndex);
  const std::string jes_suffix = m_useEMfracCalib ? "_EMfracJES" : "_legacyJES";
  const std::array<std::string, 3> systematic_suffix_list = {"_nominal", "_sysup", "_sysdown"};

  for (int isys = 0; isys < 3; isys++)
  {
    const std::string histo_name = "h_jer_smear" + r_suffix + jes_suffix + systematic_suffix_list[isys];
    delete m_JerSmearBand[isys];
    m_JerSmearBand[isys] = nullptr;

    TH1 *jerSmearBand = dynamic_cast<TH1 *>(smearFile->Get(histo_name.c_str()));
    if (!jerSmearBand)
    {
      std::cout << PHWHERE << " JetSmear::initSmearing() : Histogram " << histo_name << " not found in " << calibFile << "! Exiting." << std::endl;
      smearFile->Close();
      delete smearFile;
      gSystem->Exit(1);
    }

    // cloned and detached from the file so it can be closed below
    m_JerSmearBand[isys] = dynamic_cast<TH1 *>(jerSmearBand->Clone());
    m_JerSmearBand[isys]->SetDirectory(nullptr);
  }
  smearFile->Close();
  delete smearFile;

  return Fun4AllReturnCodes::EVENT_OK;
}

int JetSmear::process_event(PHCompositeNode *topNode)
{
  m_calib_jets.clear();
  m_truth_jets.clear();
  m_matched_jets.clear();

  if (Verbosity() > 10)
  {
    std::cout << "JetSmear::process_event : calib node " << m_inputCalibNode << ", truth node " << m_inputTruthNode << std::endl;
  }

  m_calib_jetcontainer = findNode::getClass<JetContainer>(topNode, m_inputCalibNode);
  if (!m_calib_jetcontainer)
  {
    std::cout << PHWHERE << " WARNING::Missing node " << m_inputCalibNode << "! Exiting." << std::endl;
    gSystem->Exit(1);
  }

  m_truth_jetcontainer = findNode::getClass<JetContainer>(topNode, m_inputTruthNode);
  if (!m_truth_jetcontainer)
  {
    std::cout << PHWHERE << " WARNING::Missing node " << m_inputTruthNode << "! Exiting." << std::endl;
    gSystem->Exit(1);
  }

  // The smeared pT is stored in the jets (pt_smear*) and starts from pt_calib: only Jetv3 jets hold these, and
  // pt_calib is filled by JetCalib run in place on a JetContainerv3 (its separate output node has neither E nor pt_calib).
  if (!m_checkedInput)
  {
    if (!dynamic_cast<JetContainerv3 *>(m_calib_jetcontainer))
    {
      std::cout << PHWHERE << " JetSmear : calib node " << m_inputCalibNode
                << " is not a JetContainerv3; use the jet node that JetCalib calibrates in place. Exiting." << std::endl;
      gSystem->Exit(1);
    }
    for (auto *jet : *m_calib_jetcontainer)
    {
      if (!std::isfinite(jet->get_pt_calib()))
      {
        std::cout << PHWHERE << " JetSmear : jets in " << m_inputCalibNode
                  << " have no pt_calib (run JetCalib on this node before JetSmear). Exiting." << std::endl;
        gSystem->Exit(1);
      }
      m_checkedInput = true;  // checked once a jet was seen
      break;
    }
  }

  // Calib jets with E > 0 (as in ppg08) are matched and smeared; the others keep pt_smear* = pt_calib.
  m_calib_jets.reserve(m_calib_jetcontainer->size());
  for (auto *jet : *m_calib_jetcontainer)
  {
    if (!(jet->get_e() > 0))
    {
      const float pt_calib = jet->get_pt_calib();
      jet->set_pt_smear(pt_calib);
      jet->set_pt_smear_up(pt_calib);
      jet->set_pt_smear_down(pt_calib);
      continue;
    }
    m_calib_jets.push_back(jet);
  }

  m_truth_jets.reserve(m_truth_jetcontainer->size());
  for (auto *jet : *m_truth_jetcontainer)
  {
    m_truth_jets.push_back(jet);
  }

  match_reco_truth();

  smear_reco_jets();

  return Fun4AllReturnCodes::EVENT_OK;
}

std::string JetSmear::fetchCalibDir(const char *calibType)
{
  std::string calibName = calibType;
  return CDBInterface::instance()->getUrl(calibName);
}

// Grid matching (as in ppg08 dijetfinder::match_dijets_grid): build every
// truth-reco pair within dr_cut (reco jets with pt_calib > m_minRecoPt only), sort by dR, and greedily accept pairs whose
// truth and reco jets are both still free. Each jet gets its nearest available
// partner. m_matched_jets holds (truth, reco) for every reco jet, in reco order;
// truth is nullptr for unmatched reco jets.
void JetSmear::match_reco_truth()
{
  struct candidate
  {
    float dR;
    size_t it;
    size_t ir;
  };
  std::vector<candidate> candidates;

  for (size_t it = 0; it < m_truth_jets.size(); it++)
  {
    for (size_t ir = 0; ir < m_calib_jets.size(); ir++)
    {
      // soft reco jets do not take part (they would otherwise take the truth match of a nearby hard jet)
      if (!(m_calib_jets[ir]->get_pt_calib() > m_minRecoPt))
      {
        continue;
      }
      float dR = getDR(m_calib_jets[ir], m_truth_jets[it]);
      if (dR < dr_cut)
      {
        candidates.push_back({dR, it, ir});
      }
    }
  }

  std::sort(candidates.begin(), candidates.end(),
            [](const candidate &a, const candidate &b) { return a.dR < b.dR; });

  std::vector<bool> truth_used(m_truth_jets.size(), false);
  std::vector<Jet *> reco_match(m_calib_jets.size(), nullptr);

  for (const auto &c : candidates)
  {
    if (truth_used[c.it] || reco_match[c.ir])
    {
      continue;
    }
    reco_match[c.ir] = m_truth_jets[c.it];
    truth_used[c.it] = true;
  }

  m_matched_jets.reserve(m_calib_jets.size());
  for (size_t ir = 0; ir < m_calib_jets.size(); ir++)
  {
    m_matched_jets.emplace_back(reco_match[ir], m_calib_jets[ir]);
  }
}

double JetSmear::getDR(Jet *j1, Jet *j2)
{
  double dphi = std::fabs(j1->get_phi() - j2->get_phi());
  if (dphi > M_PI)
  {
    dphi = 2 * M_PI - dphi;
  }
  const double deta = j1->get_eta() - j2->get_eta();
  return std::sqrt(deta * deta + dphi * dphi);
}

void JetSmear::smear_reco_jets()
{
  TAxis *xa = m_JerSmearBand[0]->GetXaxis();
  const double x_lo = xa->GetBinCenter(1);
  const double x_hi = xa->GetBinCenter(xa->GetNbins());

  for (auto &match : m_matched_jets)
  {
    Jet *truth_jet = match.first;
    Jet *reco_jet = match.second;
    const double pt_calib = reco_jet->get_pt_calib();

    // Unsmeared jets keep pt_calib in all three.
    std::array<double, 3> pt_calib_smear = {pt_calib, pt_calib, pt_calib};

    // Matched jets smear by the truth pT; unmatched jets (if enabled) by the calibrated pT.
    if (truth_jet || m_smear_unmatched_reco)
    {
      const double ref_pt = truth_jet ? truth_jet->get_pt() : pt_calib;
      // fractional width held constant outside the histogram range
      const double lookup_pt = std::clamp(ref_pt, x_lo, x_hi);

      // seed: the matched truth jet's kinematics, or the reco jet's own for unmatched jets
      const double random_smearing = truth_jet ? jetGaus(truth_jet, kTruthKey) : jetGaus(reco_jet, kRecoKey);
      for (int isys = 0; isys < 3; isys++)
      {
        const double sigma_frac = m_JerSmearBand[isys]->Interpolate(lookup_pt);
        double smeared_pt = pt_calib + random_smearing * sigma_frac * ref_pt;
        // A negative smeared pT would flip the jet direction; floor it at 100 MeV.
        if (smeared_pt < 0)
        {
          smeared_pt = 0.1;
        }
        pt_calib_smear[isys] = smeared_pt;
      }
    }

    reco_jet->set_pt_smear(pt_calib_smear[0]);
    reco_jet->set_pt_smear_up(pt_calib_smear[1]);
    reco_jet->set_pt_smear_down(pt_calib_smear[2]);

    if (Verbosity() > 10)
    {
      std::cout << "JetSmear::smear_reco_jets : jet " << reco_jet->get_id()
                << " calib pT " << pt_calib
                << " smear pT " << reco_jet->get_pt_smear()
                << " (up " << reco_jet->get_pt_smear_up() << ", down " << reco_jet->get_pt_smear_down() << ")" << std::endl;
    }
  }
}

// splitmix64 finalizer: maps a 64-bit value to a well-mixed 64-bit value.
uint64_t JetSmear::splitmix64(uint64_t x)
{
  x += 0x9E3779B97F4A7C15ULL;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ULL;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBULL;
  return x ^ (x >> 31);
}

// Standard-normal draw for one jet, fully determined by the bit patterns of the key jet's (pT, eta, phi),
// the jet radius, the key type (truth or reco jet) and the seed offset. The same jet in the same input
// therefore always gets the same draw, independent of file names, run/event numbers and job splitting;
// different events (in any file or sample) have different jets and hence independent draws.
double JetSmear::jetGaus(const Jet *key_jet, uint32_t key_type) const
{
  uint64_t h = splitmix64(static_cast<uint32_t>(m_seedOffset));
  h = splitmix64(h ^ static_cast<uint32_t>(m_rIndex));
  h = splitmix64(h ^ key_type);
  h = splitmix64(h ^ std::bit_cast<uint32_t>(key_jet->get_pt()));
  h = splitmix64(h ^ std::bit_cast<uint32_t>(key_jet->get_eta()));
  h = splitmix64(h ^ std::bit_cast<uint32_t>(key_jet->get_phi()));

  // Two uniforms in (0,1) from the top 53 bits, then Box-Muller.
  const uint64_t h2 = splitmix64(h);
  const double u1 = (static_cast<double>(h >> 11) + 0.5) / 9007199254740992.0;
  const double u2 = (static_cast<double>(h2 >> 11) + 0.5) / 9007199254740992.0;
  return std::sqrt(-2.0 * std::log(u1)) * std::cos(2.0 * M_PI * u2);
}
