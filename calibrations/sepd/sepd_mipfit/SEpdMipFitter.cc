#include "SEpdMipFitter.h"
#include "SEpdDirectPeak.h"
#include "SEpdFitPage.h"
#include "SEpdJointFit.h"
#include "SEpdLangauMode.h"
#include "SEpdPeakFind.h"

#include <epd/EPDDefs.h>

#include <calobase/TowerInfoDefs.h>
#include <cdbobjects/CDBTTree.h>

#include <ffamodules/CDBInterface.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/phool.h>

#include <TBox.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TDirectory.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TPaveText.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <climits>
#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <numeric>
#include <sstream>
#include <utility>
#include <vector>

namespace
{
  // a payload file can be (re)created: its directory exists and is writable, and an existing file is writable
  // (CDBTTree::WriteCDBTTree does not check whether TFile::Open succeeded)
  bool sepd_payload_writable(const std::string &file)
  {
    const TString dir = gSystem->GetDirName(file.c_str());
    if (gSystem->AccessPathName(dir, kWritePermission))
    {
      return false;
    }
    return gSystem->AccessPathName(file.c_str(), kFileExists) || !gSystem->AccessPathName(file.c_str(), kWritePermission);
  }
  // remove an old payload before writing, so the check afterwards cannot pass on a file from an earlier job
  bool sepd_remove_old_payload(const std::string &file)
  {
    return gSystem->AccessPathName(file.c_str(), kFileExists) || gSystem->Unlink(file.c_str()) == 0;
  }
  // two payload names refer to the same file (e.g. calib.root and ./calib.root)
  bool sepd_same_file(const std::string &a, const std::string &b)
  {
    std::error_code ec1;
    std::error_code ec2;
    const auto pa = std::filesystem::weakly_canonical(std::filesystem::absolute(a, ec1), ec1);
    const auto pb = std::filesystem::weakly_canonical(std::filesystem::absolute(b, ec2), ec2);
    return ec1 || ec2 || pa == pb;  // unresolvable paths are treated as the same (rejected)
  }
  // the payload file can be created right now. Called just before CDBTTree::WriteCDBTTree, which does not check
  // whether its TFile::Open succeeded (null file -> crash); the probe's file is closed again before that open
  bool sepd_payload_creatable(const std::string &file)
  {
    const TDirectory::TContext keepdir;  // TFile::Open changes gDirectory; restore it on return
    TFile *f = TFile::Open(file.c_str(), "RECREATE");
    const bool ok = f && !f->IsZombie();
    delete f;
    if (!ok)
    {
      std::cout << PHWHERE << "ERROR: Cannot create payload file " << file << std::endl;
    }
    return ok;
  }
  // a written payload file can be opened and has content
  bool sepd_payload_ok(const std::string &file)
  {
    TFile *f = TFile::Open(file.c_str(), "READ");
    const bool ok = f && !f->IsZombie() && f->GetNkeys() > 0;
    delete f;
    return ok;
  }
  // bad tower map, CaloTowerStatus convention (hot map domain and fields for CaloTowerDefs::SEPD)
  const std::string sepd_btm_domain = "SEPD_BadTowerMap";
  const std::string sepd_btm_status_field = "status";
  const std::string sepd_btm_sigma_field = "SEPD_sigma";
  // calibration payload, CaloTowerCalib convention: keyed by the sEPD tower key, constant multiplies the ADC
  const std::string sepd_calib_field = "SEPD_calib_ADC_to_ETower";
  // constant = 1/MPV (nMIP = ADC / MPV); no usable MPV (0, negative, NaN, inf) -> 0, which CaloTowerCalib
  // treats as "no calibration" (isNoCalib, energy 0)
  float sepd_inverse_mpv(double mpv)
  {
    if (!std::isfinite(mpv) || mpv <= 0)
    {
      return 0.0F;
    }
    const float c = static_cast<float>(1.0 / mpv);
    return std::isfinite(c) ? c : 0.0F;
  }
}  // namespace

SEpdMipFitter::SEpdMipFitter(const std::string &name)
  : SubsysReco(name)
{
  for (int i = 0; i < m_nChannels; i++)
  {
    m_mpv[i] = 0.0;
    m_mpv_error[i] = 0.0;
    m_landau_sigma[i] = 0.0;
    m_landau_sigma_error[i] = 0.0;
    m_gauss_sigma[i] = 0.0;
    m_gauss_sigma_error[i] = 0.0;
    m_chi2_ndf[i] = 0.0;
    m_fit_status[i] = FIT_FAILED;  // Default to failed fit
  }
}

SEpdMipFitter::~SEpdMipFitter()
{
  delete m_inputFile;

  delete m_outputFile;
}

int SEpdMipFitter::Init(PHCompositeNode * /*topNode*/)
{
  // fail now rather than after the fit, and before any file is created: payloads must be writable and distinct
  for (const std::string &f : {m_cdbFileName, m_badChannelFileName, m_badTowerMapFileName})
  {
    if (!f.empty() && !sepd_payload_writable(f))
    {
      std::cout << PHWHERE << "ERROR: Cannot write payload " << f << " (directory missing or not writable, or file not writable)" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
  }
  if (!m_cdbFileName.empty() && !m_badChannelFileName.empty() && sepd_same_file(m_cdbFileName, m_badChannelFileName))
  {
    std::cout << PHWHERE << "ERROR: calibration payload and bad channel payload are the same file: " << m_cdbFileName
              << " / " << m_badChannelFileName << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  for (const std::string &f : {m_cdbFileName, m_badChannelFileName})
  {
    if (!f.empty() && !m_badTowerMapFileName.empty() && sepd_same_file(f, m_badTowerMapFileName))
    {
      std::cout << PHWHERE << "ERROR: bad tower map and another payload are the same file: " << m_badTowerMapFileName << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
  }

  std::cout << "SEpdMipFitter::Init - Opening input file " << m_inputFileName << std::endl;

  m_inputFile = new TFile(m_inputFileName.c_str(), "READ");
  if (!m_inputFile || m_inputFile->IsZombie())
  {
    std::cout << PHWHERE << "ERROR: Cannot open input file " << m_inputFileName << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_outputFile = new TFile(m_outputFileName.c_str(), "RECREATE");
  if (!m_outputFile || m_outputFile->IsZombie())
  {
    std::cout << PHWHERE << "ERROR: Cannot create output file " << m_outputFileName << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  h_mpv_map = new TH2F("h_mpv_map", "MPV vs Channel (Arm, Sector, Tile)",
                       24, 0, 24, 31, 0, 31);
  h_mpv_map->GetXaxis()->SetTitle("Sector (0-11 South, 12-23 North)");
  h_mpv_map->GetYaxis()->SetTitle("Tile");
  h_mpv_map->GetZaxis()->SetTitle("MPV (ADC)");

  h_mpv_distribution = new TH1F("h_mpv_distribution", "MPV Distribution",
                                200, 0, 2000);
  h_mpv_distribution->GetXaxis()->SetTitle("MPV (ADC)");
  h_mpv_distribution->GetYaxis()->SetTitle("Channels");

  h_width_map = new TH2F("h_width_map", "Landau Width vs Channel",
                         24, 0, 24, 31, 0, 31);
  h_width_map->GetXaxis()->SetTitle("Sector (0-11 South, 12-23 North)");
  h_width_map->GetYaxis()->SetTitle("Tile");
  h_width_map->GetZaxis()->SetTitle("Width (ADC)");

  h_chi2_map = new TH2F("h_chi2_map", "#chi^{2}/NDF vs Channel",
                        24, 0, 24, 31, 0, 31);
  h_chi2_map->GetXaxis()->SetTitle("Sector (0-11 South, 12-23 North)");
  h_chi2_map->GetYaxis()->SetTitle("Tile");
  h_chi2_map->GetZaxis()->SetTitle("#chi^{2}/NDF");

  h_status_map = new TH2F("h_status_map", "Fit Status vs Channel (0=Good, 1=Warning, 2=Bad)",
                          24, 0, 24, 31, 0, 31);
  h_status_map->GetXaxis()->SetTitle("Sector (0-11 South, 12-23 North)");
  h_status_map->GetYaxis()->SetTitle("Tile");
  h_status_map->GetZaxis()->SetTitle("Fit Status");

  h_fit_quality = new TH1F("h_fit_quality", "Fit Quality Distribution",
                           3, 0, 3);
  h_fit_quality->GetXaxis()->SetBinLabel(1, "Good");
  h_fit_quality->GetXaxis()->SetBinLabel(2, "Warning");
  h_fit_quality->GetXaxis()->SetBinLabel(3, "Bad");
  h_fit_quality->GetYaxis()->SetTitle("Channels");

  // Create diagnostic histograms for fit quality validation
  h_sigma_over_mpv = new TH1F("h_sigma_over_mpv",
                              "#sigma/MPV Distribution;#sigma/MPV;Channels",
                              100, 0, 0.5);

  h_sigma_vs_mpv = new TH2F("h_sigma_vs_mpv",
                            "#sigma/MPV vs MPV;MPV (ADC);#sigma/MPV",
                            100, 0, 2000, 100, 0, 0.5);

  h_formula_vs_fit_sigma = new TH2F("h_formula_vs_fit_sigma",
                                    "Formula #sigma vs Fitted #sigma;Formula #sigma (ADC);Fitted #sigma (ADC)",
                                    100, 0, 100, 100, 0, 100);

  h_peak_centering = new TH1F("h_peak_centering",
                              "Peak Centering: (MPV - peak)/sigma;(MPV - peak)/#sigma;Channels",
                              100, -2, 5);

  // Create TTree for per-channel fit results
  // Note: Branch addresses will be set in FitAllChannels() when filling
  m_fitResultsTree = new TTree("fit_results", "Per-channel fit parameters");
  m_fitResultsTree->Branch("channel", (int *) nullptr, "channel/I");
  m_fitResultsTree->Branch("mpv", (double *) nullptr, "mpv/D");
  m_fitResultsTree->Branch("mpv_error", (double *) nullptr, "mpv_error/D");
  m_fitResultsTree->Branch("landau_sigma", (double *) nullptr, "landau_sigma/D");
  m_fitResultsTree->Branch("gauss_sigma", (double *) nullptr, "gauss_sigma/D");
  m_fitResultsTree->Branch("chi2_ndf", (double *) nullptr, "chi2_ndf/D");
  m_fitResultsTree->Branch("fit_status", (int *) nullptr, "fit_status/I");
  m_fitResultsTree->Branch("peak_position", (double *) nullptr, "peak_position/D");
  m_fitResultsTree->Branch("formula_sigma", (double *) nullptr, "formula_sigma/D");
  m_fitResultsTree->Branch("peak_mode", (double *) nullptr, "peak_mode/D");
  m_fitResultsTree->Branch("joint_code", (int *) nullptr, "joint_code/I");
  m_fitResultsTree->Branch("joint_used", (int *) nullptr, "joint_used/I");
  m_fitResultsTree->Branch("joint_max_mip", (int *) nullptr, "joint_max_mip/I");
  m_fitResultsTree->Branch("joint_occupancy", (double *) nullptr, "joint_occupancy/D");
  m_fitResultsTree->Branch("joint_amp_signal", (double *) nullptr, "joint_amp_signal/D");
  m_fitResultsTree->Branch("joint_amp_background", (double *) nullptr, "joint_amp_background/D");
  m_fitResultsTree->Branch("joint_slope", (double *) nullptr, "joint_slope/D");
  m_fitResultsTree->Branch("fit_lo", (double *) nullptr, "fit_lo/D");
  m_fitResultsTree->Branch("fit_hi", (double *) nullptr, "fit_hi/D");
  // ring check (rreed1); -1 / RING_NOT_CHECKED when the check is off
  m_fitResultsTree->Branch("ring_r", (double *) nullptr, "ring_r/D");
  m_fitResultsTree->Branch("ring_r_first", (double *) nullptr, "ring_r_first/D");
  m_fitResultsTree->Branch("ring_r0", (double *) nullptr, "ring_r0/D");
  m_fitResultsTree->Branch("ring_flag", (int *) nullptr, "ring_flag/I");
  m_fitResultsTree->Branch("ring_ncand", (int *) nullptr, "ring_ncand/I");
  m_fitResultsTree->Branch("ring_cand_used", (int *) nullptr, "ring_cand_used/I");
  m_fitResultsTree->Branch("first_mode", (double *) nullptr, "first_mode/D");
  m_fitResultsTree->Branch("first_peak", (double *) nullptr, "first_peak/D");
  m_fitResultsTree->Branch("first_status", (int *) nullptr, "first_status/I");
  // k fallback (rreed1): code KFallbackCode, constant median k C (-1 none), half range, cut used, references
  m_fitResultsTree->Branch("kf_code", (int *) nullptr, "kf_code/I");
  m_fitResultsTree->Branch("kf_const", (double *) nullptr, "kf_const/D");
  m_fitResultsTree->Branch("kf_err", (double *) nullptr, "kf_err/D");
  m_fitResultsTree->Branch("kf_cut", (double *) nullptr, "kf_cut/D");
  m_fitResultsTree->Branch("kf_nref", (int *) nullptr, "kf_nref/I");
  m_fitResultsTree->Branch("kf_rel_edge", (int *) nullptr, "kf_rel_edge/I");

  return Fun4AllReturnCodes::EVENT_OK;
}

int SEpdMipFitter::process_event(PHCompositeNode * /*topNode*/)
{
  // This module doesn't process events - all work done in End()
  return Fun4AllReturnCodes::EVENT_OK;
}

int SEpdMipFitter::End(PHCompositeNode * /*topNode*/)
{
  // Check total statistics before fitting
  if (m_minTotalEntries > 0 && m_inputFile)
  {
    double totalEntries = 0;
    int nHists = 0;
    for (int ich = 0; ich < m_nChannels; ich++)
    {
      unsigned int epdkey = TowerInfoDefs::encode_epd(ich);
      int arm = TowerInfoDefs::get_epd_arm(epdkey);
      int sector = TowerInfoDefs::get_epd_sector(epdkey);
      int tile = epdkey & 0x1FU;

      std::stringstream hname;
      hname << "h_tile_arm" << arm << "_sec" << sector << "_tile" << tile;

      TH1 *hist = dynamic_cast<TH1 *>(m_inputFile->Get(hname.str().c_str()));
      if (hist)
      {
        totalEntries += hist->GetEntries();
        nHists++;
      }
    }
    double avgEntries = nHists > 0 ? totalEntries / nHists : 0;

    std::cout << "Statistics check: " << avgEntries << " avg entries/channel ("
              << nHists << " histograms found)" << std::endl;

    if (avgEntries < m_minTotalEntries)
    {
      std::cout << "INSUFFICIENT STATISTICS: Average " << avgEntries
                << " entries/channel (minimum " << m_minTotalEntries << " required)" << std::endl;
      std::cout << "Skipping fitting for this run." << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
  }

  std::cout << "SEpdMipFitter::End - Fitting all channels" << std::endl;

  FitAllChannels();

  std::cout << "SEpdMipFitter::End - Generating fit diagnostics" << std::endl;

  // Fill diagnostic histograms and calculate statistics
  for (int ich = 0; ich < m_nChannels; ich++)
  {
    // Only analyze good fits
    if (m_fit_status[ich] == FIT_GOOD && m_mpv[ich] > 0 && m_landau_sigma[ich] > 0)
    {
      double sigma_over_mpv = m_landau_sigma[ich] / m_mpv[ich];

      h_sigma_over_mpv->Fill(sigma_over_mpv);
      h_sigma_vs_mpv->Fill(m_mpv[ich], sigma_over_mpv);
      h_formula_vs_fit_sigma->Fill(m_formula_sigma[ich], m_landau_sigma[ich]);

      // Peak centering: (MPV - peak) / sigma
      if (m_peak_positions[ich] > 0)
      {
        double centering = (m_mpv[ich] - m_peak_positions[ich]) / m_landau_sigma[ich];
        h_peak_centering->Fill(centering);
      }
    }
  }

  std::cout << "SEpdMipFitter::End - Generating fit overlay plots" << std::endl;
  GenerateFitOverlayPlots();

  std::cout << "SEpdMipFitter::End - Generating CDB file" << std::endl;
  bool payloadOk = GenerateCDBFile();
  if (!m_badTowerMapFileName.empty())
  {
    std::cout << "SEpdMipFitter::End - Making the bad tower map" << std::endl;
    BadTowerMap();
    payloadOk = GenerateBadTowerMapFile() && payloadOk;
  }

  // QA check: enough channels have a constant, from the fit or recovered by the k fallback
  // (m_calib_source 0 or 1, set in GenerateCDBFile)
  {
    int nUsable = 0;
    for (int source : m_calib_source)
    {
      if (source == 0 || source == 1)
      {
        nUsable++;
      }
    }
    float calibFraction = static_cast<float>(nUsable) / m_nChannels;
    m_qaPass = (calibFraction >= m_minCalibFraction);

    if (m_qaPass)
    {
      std::cout << "CALIBRATION QA: PASS (" << calibFraction * 100 << "% channels calibrated)" << std::endl;
    }
    else
    {
      std::cout << "CALIBRATION QA: FAIL (" << calibFraction * 100 << "% channels calibrated, minimum "
                << m_minCalibFraction * 100 << "% required)" << std::endl;
    }
  }

  std::cout << "SEpdMipFitter::End - Generating QA summary PDF" << std::endl;
  GenerateQASummaryPDF();

  std::cout << "SEpdMipFitter::End - Writing results to " << m_outputFileName << std::endl;

  if (m_outputFile)
  {
    m_outputFile->cd();
    if (h_mpv_map)
    {
      h_mpv_map->Write();
    }
    if (h_mpv_distribution)
    {
      h_mpv_distribution->Write();
    }
    if (h_width_map)
    {
      h_width_map->Write();
    }
    if (h_chi2_map)
    {
      h_chi2_map->Write();
    }
    if (h_status_map)
    {
      h_status_map->Write();
    }
    if (h_fit_quality)
    {
      h_fit_quality->Write();
    }

    // Write diagnostic histograms
    if (h_sigma_over_mpv)
    {
      h_sigma_over_mpv->Write();
    }
    if (h_sigma_vs_mpv)
    {
      h_sigma_vs_mpv->Write();
    }
    if (h_formula_vs_fit_sigma)
    {
      h_formula_vs_fit_sigma->Write();
    }
    if (h_peak_centering)
    {
      h_peak_centering->Write();
    }

    // Write TTree with per-channel fit results
    if (m_fitResultsTree)
    {
      m_fitResultsTree->Write();
    }
    WriteFitConfig();
    if (m_btmDone)
    {
      WriteBadTowerMapTree();
    }

    m_outputFile->Close();
  }

  return (m_qaPass && payloadOk) ? Fun4AllReturnCodes::EVENT_OK : Fun4AllReturnCodes::ABORTRUN;
}

void SEpdMipFitter::FitAllChannels()
{
  // Open diagnostic log file
  std::string logFileName = "sepd_fit_diagnostics.log";
  if (m_runNumber > 0)
  {
    std::string outputDir = m_outputFileName.substr(0, m_outputFileName.rfind('/'));
    if (!outputDir.empty() && outputDir != m_outputFileName)
    {
      logFileName = outputDir + "/sepd_fit_diagnostics_run" + std::to_string(m_runNumber) + ".log";
    }
  }
  m_logFile.open(logFileName);
  if (m_logFile.is_open())
  {
    m_logFile << "sEPD MIP Calibration Fit Diagnostics" << std::endl;
    m_logFile << "=====================================" << std::endl
              << std::endl;
  }

  // Set up TTree branch addresses for filling
  int tree_channel;
  double tree_mpv;
  double tree_mpv_error;
  double tree_landau_sigma;
  double tree_gauss_sigma;
  double tree_chi2_ndf;
  double tree_peak_pos;
  double tree_formula_sigma;
  double tree_peak_mode = -1;
  int tree_status;
  int tree_joint_code = -1;

  m_fitResultsTree->SetBranchAddress("channel", &tree_channel);
  m_fitResultsTree->SetBranchAddress("mpv", &tree_mpv);
  m_fitResultsTree->SetBranchAddress("mpv_error", &tree_mpv_error);
  m_fitResultsTree->SetBranchAddress("landau_sigma", &tree_landau_sigma);
  m_fitResultsTree->SetBranchAddress("gauss_sigma", &tree_gauss_sigma);
  m_fitResultsTree->SetBranchAddress("chi2_ndf", &tree_chi2_ndf);
  m_fitResultsTree->SetBranchAddress("fit_status", &tree_status);
  m_fitResultsTree->SetBranchAddress("peak_position", &tree_peak_pos);
  m_fitResultsTree->SetBranchAddress("formula_sigma", &tree_formula_sigma);
  m_fitResultsTree->SetBranchAddress("peak_mode", &tree_peak_mode);
  m_fitResultsTree->SetBranchAddress("joint_code", &tree_joint_code);
  int tree_joint_used = 0;
  int tree_joint_max_mip = m_jointMaxMip;
  double tree_joint_occupancy = 0;
  double tree_joint_amp_signal = 0;
  double tree_joint_amp_background = 0;
  double tree_joint_slope = 0;
  double tree_fit_lo = 0;
  double tree_fit_hi = 0;
  m_fitResultsTree->SetBranchAddress("joint_used", &tree_joint_used);
  m_fitResultsTree->SetBranchAddress("joint_max_mip", &tree_joint_max_mip);
  m_fitResultsTree->SetBranchAddress("joint_occupancy", &tree_joint_occupancy);
  m_fitResultsTree->SetBranchAddress("joint_amp_signal", &tree_joint_amp_signal);
  m_fitResultsTree->SetBranchAddress("joint_amp_background", &tree_joint_amp_background);
  m_fitResultsTree->SetBranchAddress("joint_slope", &tree_joint_slope);
  m_fitResultsTree->SetBranchAddress("fit_lo", &tree_fit_lo);
  m_fitResultsTree->SetBranchAddress("fit_hi", &tree_fit_hi);
  double tree_ring_r = -1;
  double tree_ring_r_first = -1;
  double tree_ring_r0 = 1;
  double tree_first_mode = -1;
  double tree_first_peak = -1;
  int tree_ring_flag = RING_NOT_CHECKED;
  int tree_ring_ncand = 0;
  int tree_ring_cand_used = 0;
  int tree_first_status = FIT_FAILED;
  m_fitResultsTree->SetBranchAddress("ring_r", &tree_ring_r);
  m_fitResultsTree->SetBranchAddress("ring_r_first", &tree_ring_r_first);
  m_fitResultsTree->SetBranchAddress("ring_r0", &tree_ring_r0);
  m_fitResultsTree->SetBranchAddress("ring_flag", &tree_ring_flag);
  m_fitResultsTree->SetBranchAddress("ring_ncand", &tree_ring_ncand);
  m_fitResultsTree->SetBranchAddress("ring_cand_used", &tree_ring_cand_used);
  m_fitResultsTree->SetBranchAddress("first_mode", &tree_first_mode);
  m_fitResultsTree->SetBranchAddress("first_peak", &tree_first_peak);
  m_fitResultsTree->SetBranchAddress("first_status", &tree_first_status);
  int tree_kf_code = KF_NOT_RUN;
  int tree_kf_nref = 0;
  int tree_kf_rel_edge = 0;
  double tree_kf_const = -1;
  double tree_kf_err = -1;
  double tree_kf_cut = -1;
  m_fitResultsTree->SetBranchAddress("kf_code", &tree_kf_code);
  m_fitResultsTree->SetBranchAddress("kf_const", &tree_kf_const);
  m_fitResultsTree->SetBranchAddress("kf_err", &tree_kf_err);
  m_fitResultsTree->SetBranchAddress("kf_cut", &tree_kf_cut);
  m_fitResultsTree->SetBranchAddress("kf_nref", &tree_kf_nref);
  m_fitResultsTree->SetBranchAddress("kf_rel_edge", &tree_kf_rel_edge);
  auto setJointBranches = [&](int ch)
  {
    tree_joint_code = m_joint_code[ch];
    tree_joint_used = m_joint_used[ch];
    tree_joint_occupancy = m_joint_occupancy[ch];
    tree_joint_amp_signal = m_joint_amp_signal[ch];
    tree_joint_amp_background = m_joint_amp_background[ch];
    tree_joint_slope = m_joint_used[ch] ? m_background_slope[ch] : 0.0;
    tree_fit_lo = m_fit_lo[ch];
    tree_fit_hi = m_fit_hi[ch];
  };

  int nGood = 0;
  int nBoundaryHit = 0;
  int nBad = 0;

  // Determine which channels to process based on test mode
  std::vector<int> channelsToProcess;

  if (m_testModeNChannels > 0)
  {
    // Testing mode enabled
    if (m_testModeDistributed)
    {
      // Evenly distribute test channels across all 744
      int stride = std::max(m_nChannels / m_testModeNChannels, 1);

      for (int i = 0; i < m_nChannels && (int) channelsToProcess.size() < m_testModeNChannels; i += stride)
      {
        channelsToProcess.push_back(i);
      }

      std::cout << "TEST MODE: Processing " << channelsToProcess.size()
                << " evenly distributed channels (every ~" << stride << " channels)" << std::endl;
    }
    else
    {
      // Test first N channels
      for (int i = 0; i < std::min(m_testModeNChannels, m_nChannels); i++)
      {
        channelsToProcess.push_back(i);
      }

      std::cout << "TEST MODE: Processing first " << channelsToProcess.size() << " channels only" << std::endl;
    }
  }
  else
  {
    // Normal mode - process all channels
    for (int i = 0; i < m_nChannels; i++)
    {
      channelsToProcess.push_back(i);
    }

    std::cout << "Processing all " << m_nChannels << " channels" << std::endl;
  }

  // Store processed channels for use in GenerateFitOverlayPlots()
  m_processedChannels = channelsToProcess;

  // Main fitting loop - iterate over selected channels
  // (rreed1 2026-11-05: split into fit -> optional ring check + retry -> tree fill; with the ring check
  //  off the results and the tree are the same as before)
  m_hists.assign(m_nChannels, nullptr);
  // channels not processed (test mode) must not count as fitted: KF_NOT_RUN -> no constant in GenerateCDBFile
  for (int &code : m_kf_code)
  {
    code = KF_NOT_RUN;
  }
  for (int ich : channelsToProcess)
  {
    m_ring_flag[ich] = RING_NOT_CHECKED;
    m_ring_r[ich] = -1;
    m_ring_r_first[ich] = -1;
    m_ring_r0[ich] = 1;
    m_ring_ncand[ich] = 0;
    m_ring_cand_used[ich] = 0;
    m_peak_override_pos[ich] = -1;
    m_kf_code[ich] = KF_NOT_RUN;
    m_kf_const[ich] = -1;
    m_kf_err[ich] = -1;
    m_kf_cut[ich] = -1;
    m_kf_nref[ich] = 0;
    m_kf_rel_edge[ich] = 0;

    unsigned int epdkey0 = TowerInfoDefs::encode_epd(ich);
    std::string hname = "h_tile_arm" + std::to_string(TowerInfoDefs::get_epd_arm(epdkey0)) + "_sec" +
                        std::to_string(TowerInfoDefs::get_epd_sector(epdkey0)) + "_tile" + std::to_string(epdkey0 & 0x1FU);
    TH1 *hist = dynamic_cast<TH1 *>(m_inputFile->Get(hname.c_str()));
    m_hists[ich] = hist;
    if (!hist)
    {
      std::cout << "WARNING: Cannot find histogram " << hname << std::endl;
      m_joint_code[ich] = -1;
      m_joint_used[ich] = 0;
      m_joint_occupancy[ich] = 0.0;
      m_joint_amp_signal[ich] = 0.0;
      m_joint_amp_background[ich] = 0.0;
      m_background_slope[ich] = 0.0;
      m_fit_lo[ich] = 0.0;
      m_fit_hi[ich] = 0.0;
      m_fit_status[ich] = FIT_FAILED;
      m_fitOk[ich] = 0;
      continue;
    }
    FitOneChannel(ich, hist);
    m_first_mode[ich] = m_fitOk[ich] ? m_peak_mode[ich] : -1.0;
    m_first_peak[ich] = m_peak_positions[ich];
    m_first_status[ich] = m_fit_status[ich];
  }

  if (m_ringCheck)
  {
    RingCheckAndRetry();
  }
  if (m_kFallback)
  {
    KFallback();
  }

  // tree + maps, final values
  for (int ich : channelsToProcess)
  {
    unsigned int epdkey = TowerInfoDefs::encode_epd(ich);
    int arm = TowerInfoDefs::get_epd_arm(epdkey);
    int sector = TowerInfoDefs::get_epd_sector(epdkey);
    int tile = epdkey & 0x1FU;
    int sector_map = sector + (arm == 1 ? 12 : 0);
    tree_channel = ich;
    tree_ring_r = m_ring_r[ich];
    tree_ring_r_first = m_ring_r_first[ich];
    tree_ring_r0 = m_ring_r0[ich];
    tree_ring_flag = m_ring_flag[ich];
    tree_ring_ncand = m_ring_ncand[ich];
    tree_ring_cand_used = m_ring_cand_used[ich];
    tree_first_mode = m_first_mode[ich];
    tree_first_peak = m_first_peak[ich];
    tree_first_status = m_first_status[ich];
    tree_kf_code = m_kf_code[ich];
    tree_kf_const = m_kf_const[ich];
    tree_kf_err = m_kf_err[ich];
    tree_kf_cut = m_kf_cut[ich];
    tree_kf_nref = m_kf_nref[ich];
    tree_kf_rel_edge = m_kf_rel_edge[ich];

    if (m_hists[ich] && m_fitOk[ich])
    {
      const int status = m_fit_status[ich];
      h_mpv_map->SetBinContent(sector_map + 1, tile + 1, m_mpv[ich]);
      h_mpv_distribution->Fill(m_mpv[ich]);
      h_width_map->SetBinContent(sector_map + 1, tile + 1, m_landau_sigma[ich]);
      h_chi2_map->SetBinContent(sector_map + 1, tile + 1, m_chi2_ndf[ich]);
      h_status_map->SetBinContent(sector_map + 1, tile + 1, status);

      tree_mpv = m_mpv[ich];
      tree_mpv_error = m_mpv_error[ich];
      tree_landau_sigma = m_landau_sigma[ich];
      tree_gauss_sigma = m_gauss_sigma[ich];
      tree_chi2_ndf = m_chi2_ndf[ich];
      tree_status = status;
      tree_peak_pos = m_peak_positions[ich];
      tree_formula_sigma = m_formula_sigma[ich];
      tree_peak_mode = m_peak_mode[ich];
      setJointBranches(ich);
      m_fitResultsTree->Fill();

      if (status == FIT_GOOD)
      {
        nGood++;
      }
      else if (status == FIT_BOUNDARY_HIT || status == FIT_FALLBACK_RECOVERY || status == FIT_EXTREME_RATIO)
      {
        nBoundaryHit++;
      }
      else
      {
        nBad++;  // DARK_CURRENT (3), FAILED (4), LOW_STATS (5), RING_OUTLIER (8)
      }
    }
    else
    {
      h_status_map->SetBinContent(sector_map + 1, tile + 1, FIT_FAILED);
      tree_mpv = 0;
      tree_mpv_error = 0;
      tree_landau_sigma = 0;
      tree_gauss_sigma = 0;
      tree_chi2_ndf = -1;
      tree_status = FIT_FAILED;
      tree_peak_pos = m_hists[ich] ? m_peak_positions[ich] : -1;
      tree_formula_sigma = m_hists[ich] ? m_formula_sigma[ich] : 0;
      tree_peak_mode = -1;
      setJointBranches(ich);
      m_fitResultsTree->Fill();
      nBad++;
    }
  }

  h_fit_quality->SetBinContent(1, nGood);
  h_fit_quality->SetBinContent(2, nBoundaryHit);
  h_fit_quality->SetBinContent(3, nBad);

  std::cout << "Fit Summary: " << nGood << " good, " << nBoundaryHit << " warning, " << nBad << " bad/failed" << std::endl;

  // Close diagnostic log file
  if (m_logFile.is_open())
  {
    m_logFile << std::endl
              << "Fit Summary: " << nGood << " good, " << nBoundaryHit << " warning, " << nBad << " bad/failed" << std::endl;
    m_logFile.close();
    std::cout << "Diagnostic log written to: " << logFileName << std::endl;
  }
}

void SEpdMipFitter::FitOneChannel(int ich, TH1 *hist)
{
  m_currentChannel = ich;
  m_joint_code[ich] = -1;
  m_joint_used[ich] = 0;
  m_joint_occupancy[ich] = 0.0;
  m_joint_amp_signal[ich] = 0.0;
  m_joint_amp_background[ich] = 0.0;
  m_background_slope[ich] = 0.0;
  m_fit_lo[ich] = 0.0;
  m_fit_hi[ich] = 0.0;

  double mpv;
  double mpv_error;
  double landau_sigma;
  double gauss_sigma;
  double chi2_ndf;
  double background_slope;
  double signal_frac;
  int status;

  // Find peak position for diagnostic tracking
  double peak_width;
  double peak_pos = FindHistogramPeak(hist, m_minADCThreshold, peak_width);
  m_peak_positions[ich] = peak_pos;

  // Calculate formula-based sigma estimate for comparison
  bool is_mip_peak = ClassifyPeak(peak_pos);
  double formula_sigma = is_mip_peak ? 0.15 * peak_pos : 0.08 * peak_pos;
  formula_sigma = is_mip_peak ? std::max(8.0, std::min(formula_sigma, 30.0)) : std::max(3.0, std::min(formula_sigma, 10.0));
  m_formula_sigma[ich] = formula_sigma;

  // Landau x Gauss joint fit (sepd_joint_fit)
  bool success = FitHistogramMultiStage(hist, ich, mpv, mpv_error, landau_sigma, gauss_sigma, chi2_ndf, status,
                                        background_slope, signal_frac);
  m_joint_used[ich] = (success && m_joint_code[ich] == kSEpdJointOk) ? 1 : 0;

  if (success)
  {
    const double mode = sepd_langau_mode(mpv, landau_sigma, gauss_sigma, m_fit_lo[ich], m_fit_hi[ich]);
    m_peak_mode[ich] = std::isfinite(mode) ? mode : -1.0;
    if (status == FIT_GOOD && !std::isfinite(mode))
    {
      status = FIT_BOUNDARY_HIT;
    }

    m_mpv[ich] = mpv;
    m_mpv_error[ich] = mpv_error;
    m_landau_sigma[ich] = landau_sigma;
    m_gauss_sigma[ich] = gauss_sigma;
    m_chi2_ndf[ich] = chi2_ndf;
    m_fit_status[ich] = status;
    m_background_slope[ich] = background_slope;
    m_signal_fraction[ich] = signal_frac;
    m_fitOk[ich] = 1;
  }
  else
  {
    m_fit_status[ich] = FIT_FAILED;
    m_peak_mode[ich] = -1.0;
    m_joint_used[ich] = 0;
    m_fitOk[ich] = 0;
  }
  m_currentChannel = -1;
}

double SEpdMipFitter::RingMetric(TH1 *hist, double C)
{
  // mean number of MIPs per entry-normalised event, up to a common factor: sum over A > 0.5 C of N(A) A / C
  if (!hist || !(C > 0))
  {
    return -1;
  }
  double s = 0;
  for (int b = hist->FindBin(0.5 * C) + 1; b <= hist->GetNbinsX(); b++)
  {
    s += hist->GetBinContent(b) * hist->GetXaxis()->GetBinCenter(b);
  }
  return s / C;
}

namespace
{
  int sepd_ring_key(int ich)
  {
    unsigned int key = TowerInfoDefs::encode_epd(ich);
    return TowerInfoDefs::get_epd_arm(key) * 16 + TowerInfoDefs::get_epd_rbin(key);
  }
  double sepd_median(std::vector<double> v)
  {
    if (v.empty())
    {
      return -1;
    }
    std::sort(v.begin(), v.end());
    const size_t n = v.size();
    return n % 2 ? v[n / 2] : 0.5 * (v[n / 2 - 1] + v[n / 2]);
  }
}  // namespace

void SEpdMipFitter::RingCheckAndRetry()
{
  // baseline r0 per channel (optional)
  for (double &r0 : m_ring_r0)
  {
    r0 = 1.0;
  }
  if (!m_ringBaselineFile.empty())
  {
    std::ifstream f(m_ringBaselineFile);
    if (!f.is_open())
    {
      std::cout << "SEpdMipFitter ring check: WARNING cannot open baseline " << m_ringBaselineFile << ", using r0 = 1" << std::endl;
    }
    std::string line;
    int n = 0;
    while (std::getline(f, line))
    {
      if (line.empty() || line[0] == '#')
      {
        continue;
      }
      std::istringstream ss(line);
      int ch;
      double r0;
      if ((ss >> ch >> r0) && ch >= 0 && ch < m_nChannels && r0 > 0)
      {
        m_ring_r0[ch] = r0;
        n++;
      }
    }
    std::cout << "SEpdMipFitter ring check: baseline r0 for " << n << " channels from " << m_ringBaselineFile << std::endl;
  }

  auto good = [&](int ich)
  { return m_hists[ich] && m_fitOk[ich] && m_fit_status[ich] == FIT_GOOD && m_peak_mode[ich] > 0; };

  // ring medians of m / r0 from the first fits (kept fixed for all decisions)
  std::map<int, std::vector<double>> byRing;
  std::vector<double> m(m_nChannels, -1);
  for (int ich : m_processedChannels)
  {
    if (!good(ich))
    {
      continue;
    }
    m[ich] = RingMetric(m_hists[ich], m_peak_mode[ich]);
    if (m[ich] > 0)
    {
      byRing[sepd_ring_key(ich)].push_back(m[ich] / m_ring_r0[ich]);
    }
  }
  std::map<int, double> med;
  for (auto &g : byRing)
  {
    med[g.first] = sepd_median(g.second);
  }
  auto ringR = [&](int ich, double C) -> double
  {
    auto it = med.find(sepd_ring_key(ich));
    if (it == med.end() || !(it->second > 0))
    {
      return -1;
    }
    const double mm = RingMetric(m_hists[ich], C);
    return mm > 0 ? mm / it->second / m_ring_r0[ich] : -1;
  };
  auto inBand = [&](double r)
  { return r >= m_ringLo && r <= m_ringHi; };

  // per-channel state, to put a channel back after a rejected retry
  struct State
  {
    double mpv, mpv_error, landau_sigma, gauss_sigma, chi2_ndf, background_slope, signal_fraction, peak_position,
        formula_sigma, fit_lo, fit_hi, peak_mode, joint_occupancy, joint_amp_signal, joint_amp_background;
    int fit_status, joint_code, joint_used, fitOk;
  };
  auto save = [&](int i) -> State
  {
    return {m_mpv[i], m_mpv_error[i], m_landau_sigma[i], m_gauss_sigma[i], m_chi2_ndf[i], m_background_slope[i],
            m_signal_fraction[i], m_peak_positions[i], m_formula_sigma[i], m_fit_lo[i], m_fit_hi[i], m_peak_mode[i],
            m_joint_occupancy[i], m_joint_amp_signal[i], m_joint_amp_background[i], m_fit_status[i],
            m_joint_code[i], m_joint_used[i], m_fitOk[i]};
  };
  auto restore = [&](int i, const State &s)
  {
    m_mpv[i] = s.mpv;
    m_mpv_error[i] = s.mpv_error;
    m_landau_sigma[i] = s.landau_sigma;
    m_gauss_sigma[i] = s.gauss_sigma;
    m_chi2_ndf[i] = s.chi2_ndf;
    m_background_slope[i] = s.background_slope;
    m_signal_fraction[i] = s.signal_fraction;
    m_peak_positions[i] = s.peak_position;
    m_formula_sigma[i] = s.formula_sigma;
    m_fit_lo[i] = s.fit_lo;
    m_fit_hi[i] = s.fit_hi;
    m_peak_mode[i] = s.peak_mode;
    m_joint_occupancy[i] = s.joint_occupancy;
    m_joint_amp_signal[i] = s.joint_amp_signal;
    m_joint_amp_background[i] = s.joint_amp_background;
    m_fit_status[i] = s.fit_status;
    m_joint_code[i] = s.joint_code;
    m_joint_used[i] = s.joint_used;
    m_fitOk[i] = s.fitOk;
  };

  int nChecked = 0;
  int nFlagged = 0;
  int nResolved = 0;
  int nUnresolved = 0;
  for (int ich : m_processedChannels)
  {
    if (!good(ich))
    {
      continue;
    }
    const double r = ringR(ich, m_peak_mode[ich]);
    if (r < 0)
    {
      continue;
    }
    nChecked++;
    m_ring_r_first[ich] = r;
    std::vector<SEpdPeakCandidate> cand = sepd_valley_rise_candidates(
        m_hists[ich], m_peakSearchLow, m_peakSearchHigh, m_peakSmoothHalfWidthADC, m_peakMinSignificance, m_ringMaxCandidates);
    m_ring_ncand[ich] = cand.size();
    if (inBand(r))
    {
      m_ring_flag[ich] = RING_OK;
      continue;
    }
    nFlagged++;
    if (m_logFile.is_open())
    {
      m_logFile << "Channel " << ich << " RING CHECK FAILED: mode=" << m_peak_mode[ich] << " r=" << r << " r0="
                << m_ring_r0[ich] << " candidates:";
      for (auto &c : cand)
      {
        m_logFile << " " << c.position << "(sig " << c.significance << ")";
      }
      m_logFile << std::endl;
    }

    // other candidates, best predicted r first; only those predicted to be closer to 1 than the first fit
    std::vector<std::pair<double, int>> order;
    for (size_t k = 1; k < cand.size(); k++)
    {
      const double rp = ringR(ich, cand[k].position);
      if (rp > 0 && std::abs(std::log(rp)) < std::abs(std::log(r)))
      {
        order.emplace_back(std::abs(std::log(rp)), k);
      }
    }
    std::sort(order.begin(), order.end());

    const State first = save(ich);
    bool accepted = false;
    for (auto &o : order)
    {
      const int k = o.second;
      m_peak_override_pos[ich] = cand[k].position;
      m_peak_override_width[ich] = cand[k].width;
      if (m_logFile.is_open())
      {
        m_logFile << "Channel " << ich << " RING RETRY with candidate " << k << " at " << cand[k].position << std::endl;
      }
      FitOneChannel(ich, m_hists[ich]);
      m_peak_override_pos[ich] = -1;
      const double rNew = good(ich) ? ringR(ich, m_peak_mode[ich]) : -1;
      if (m_logFile.is_open())
      {
        m_logFile << "Channel " << ich << " RING RETRY result: ok=" << m_fitOk[ich] << " status=" << m_fit_status[ich]
                  << " mode=" << m_peak_mode[ich] << " r=" << rNew << (inBand(rNew) ? " ACCEPTED" : " rejected") << std::endl;
      }
      if (rNew > 0 && inBand(rNew))
      {
        accepted = true;
        m_ring_cand_used[ich] = k;
        break;
      }
      restore(ich, first);
    }
    if (accepted)
    {
      m_ring_flag[ich] = RING_RESOLVED;
      nResolved++;
    }
    else
    {
      restore(ich, first);
      m_ring_flag[ich] = RING_UNRESOLVED;
      nUnresolved++;
      if (m_ringRejectUnresolved)
      {
        m_fit_status[ich] = FIT_RING_OUTLIER;
      }
    }
    std::cout << "  ring check ch " << ich << ": first mode " << m_first_mode[ich] << " r " << r << " -> "
              << (accepted ? "resolved, mode " : "unresolved, keeps mode ") << m_peak_mode[ich] << std::endl;
  }

  // final r with ring medians of the final fits
  byRing.clear();
  for (int ich : m_processedChannels)
  {
    if (!good(ich))
    {
      continue;
    }
    const double mm = RingMetric(m_hists[ich], m_peak_mode[ich]);
    if (mm > 0)
    {
      byRing[sepd_ring_key(ich)].push_back(mm / m_ring_r0[ich]);
    }
  }
  med.clear();
  for (auto &g : byRing)
  {
    med[g.first] = sepd_median(g.second);
  }
  for (int ich : m_processedChannels)
  {
    if (m_hists[ich] && m_fitOk[ich] && m_peak_mode[ich] > 0)
    {
      m_ring_r[ich] = ringR(ich, m_peak_mode[ich]);
    }
  }

  std::cout << "Ring check: " << nChecked << " checked, " << nFlagged << " outside [" << m_ringLo << ", " << m_ringHi
            << "], " << nResolved << " resolved by another candidate, " << nUnresolved << " unresolved"
            << (m_ringRejectUnresolved ? " (set to RING_OUTLIER)" : " (first fit kept)") << std::endl;
  if (m_logFile.is_open())
  {
    m_logFile << "Ring check: " << nChecked << " checked, " << nFlagged << " flagged, " << nResolved << " resolved, "
              << nUnresolved << " unresolved" << std::endl;
  }
}

namespace
{
  // counts with A > cut (linear inside the bin of the cut, any bin width), overflow included;
  // -1 if the cut is in the underflow or overflow (no bin edges to interpolate in)
  double sepd_above(TH1 *h, double cut)
  {
    const int b = h->FindBin(cut);
    if (b < 1 || b > h->GetNbinsX())
    {
      return -1;
    }
    const double frac = (h->GetXaxis()->GetBinUpEdge(b) - cut) / h->GetBinWidth(b);
    return h->Integral(b + 1, h->GetNbinsX() + 1) + h->GetBinContent(b) * frac;
  }
  // T with N(A > T) = n (linear inside the bin); -1 if h has fewer than n, or if T would be in the overflow
  double sepd_level(TH1 *h, double n)
  {
    const int nb = h->GetNbinsX();
    double sum = h->GetBinContent(nb + 1);
    if (sum > n)
    {
      return -1;  // more than n entries in the overflow alone
    }
    if (sum == n)
    {
      return h->GetXaxis()->GetBinUpEdge(nb);  // exactly at the upper edge
    }
    for (int b = nb; b >= 1; b--)
    {
      const double c = h->GetBinContent(b);
      if (c > 0 && sum + c >= n)
      {
        return h->GetXaxis()->GetBinUpEdge(b) - (n - sum) / c * h->GetBinWidth(b);
      }
      sum += c;
    }
    return -1;
  }
}  // namespace

bool SEpdMipFitter::IsGoodFit(int ich) const
{
  return m_hists[ich] && m_fitOk[ich] && m_fit_status[ich] == FIT_GOOD && m_peak_mode[ich] > 0;
}

void SEpdMipFitter::KFallback()
{
  // geometry: (arm, ring, phi) -> channel
  std::map<std::vector<int>, int> at;
  for (int c = 0; c < m_nChannels; c++)
  {
    const unsigned int key = TowerInfoDefs::encode_epd(c);
    at[{(int) TowerInfoDefs::get_epd_arm(key), (int) TowerInfoDefs::get_epd_rbin(key), (int) TowerInfoDefs::get_epd_phibin(key)}] = c;
  }
  // a reference must have a good fit that the ring check did not leave unresolved
  auto isRef = [&](int c)
  { return IsGoodFit(c) && m_ring_flag[c] != RING_UNRESOLVED; };

  int n[6] = {0, 0, 0, 0, 0, 0};
  for (int ich : m_processedChannels)
  {
    m_kf_const[ich] = -1;
    m_kf_err[ich] = -1;
    m_kf_cut[ich] = -1;
    m_kf_nref[ich] = 0;
    m_kf_rel_edge[ich] = 0;
    TH1 *h = m_hists[ich];
    const unsigned int key = TowerInfoDefs::encode_epd(ich);
    const int arm = TowerInfoDefs::get_epd_arm(key);
    const int ring = TowerInfoDefs::get_epd_rbin(key);
    const int phi = TowerInfoDefs::get_epd_phibin(key);
    const int nphi = ring == 0 ? 12 : 24;

    std::vector<int> refs;
    for (int d = 1; d <= m_kfNSide; d++)
    {
      for (int sgn : {-1, 1})
      {
        const int p = ((phi + sgn * d) % nphi + nphi) % nphi;
        auto it = at.find({arm, ring, p});
        // each tile once: with large nside in ring 0, +d and -d can reach the same tile
        if (it != at.end() && it->second != ich && isRef(it->second) && std::find(refs.begin(), refs.end(), it->second) == refs.end())
        {
          refs.push_back(it->second);
        }
      }
    }

    // k method, also for good fits (cross-check)
    std::vector<double> pred;
    std::string refText;
    if (h && !refs.empty())
    {
      // k_j C_j for every reference at cut `cut` (empty if the cut is unavailable); with refEdge, a reference whose
      // threshold T_j is at its own zero-suppression edge (more than m_kfRelEdge of its entries above T_j) is left out
      auto predictAt = [&](double cut, bool refEdge, std::vector<double> &out, std::string &text)
      {
        out.clear();
        text.clear();
        const double nt = cut > 0 ? sepd_above(h, cut) : -1;
        for (int r : refs)
        {
          const double T = nt > 0 ? sepd_level(m_hists[r], nt) : -1;
          const double refTotal = m_hists[r]->Integral(0, m_hists[r]->GetNbinsX() + 1);
          if (T > 0 && refEdge && sepd_above(m_hists[r], T) > m_kfRelEdge * refTotal)
          {
            continue;
          }
          if (T > 0)
          {
            out.push_back(cut / T * m_peak_mode[r]);
            text += " " + std::to_string(r) + ":" + std::to_string(cut / T).substr(0, 5) + "*" + std::to_string((int) std::lround(m_peak_mode[r]));
          }
        }
      };
      // high cut if it has enough counts, else the low cut; a cut outside the regular bins is unavailable
      double cu = -1;
      if (sepd_above(h, m_kfCut) >= m_kfMinCounts)
      {
        cu = m_kfCut;
      }
      else if (sepd_above(h, m_kfCutLow) >= 0)
      {
        cu = m_kfCutLow;
      }
      predictAt(cu, false, pred, refText);
      // iterated cut: frac x the current estimate; an iteration without an estimate or with fewer than m_kfMinCounts
      // entries above the new cut keeps the previous one, and a cut at the zero-suppression edge goes back to the
      // fixed cut
      const double fixedCut = cu;
      const std::vector<double> fixedPred = pred;
      const std::string fixedText = refText;
      const double total = h->Integral(0, h->GetNbinsX() + 1);
      for (int it = 0; m_kfRelCut > 0 && it < m_kfRelIter && !pred.empty(); it++)
      {
        const double next = m_kfRelCut * sepd_median(pred);
        if (m_kfRelEdge > 0 && total > 0 && sepd_above(h, next) > m_kfRelEdge * total)
        {
          m_kf_rel_edge[ich] = it + 1;
          cu = fixedCut;
          pred = fixedPred;
          refText = fixedText;
          break;
        }
        if (sepd_above(h, next) < m_kfMinCounts)
        {
          break;
        }
        std::vector<double> predNext;
        std::string textNext;
        predictAt(next, m_kfRelEdge > 0, predNext, textNext);
        if (predNext.empty())
        {
          break;
        }
        cu = next;
        pred.swap(predNext);
        refText.swap(textNext);
      }
      m_kf_cut[ich] = cu;
      m_kf_nref[ich] = pred.size();
      if (!pred.empty())
      {
        m_kf_const[ich] = sepd_median(pred);
        if (pred.size() >= 2)
        {
          m_kf_err[ich] = 0.5 * (*std::max_element(pred.begin(), pred.end()) - *std::min_element(pred.begin(), pred.end()));
        }
      }
    }

    int code;
    if (IsGoodFit(ich))
    {
      code = KF_FIT;
    }
    else if (!h)
    {
      code = KF_NO_HIST;
    }
    else
    {
      std::vector<double> nref;
      nref.reserve(refs.size());
      for (int r : refs)
      {
        const double nr = sepd_above(m_hists[r], m_kfDeadCut);
        if (nr >= 0)
        {
          nref.push_back(nr);
        }
      }
      const double nself = sepd_above(h, m_kfDeadCut);
      if (!nref.empty() && nself >= 0 && nself < m_kfDeadFrac * sepd_median(nref))
      {
        code = KF_DEAD;
      }
      else if (pred.empty())
      {
        code = KF_NO_REF;
      }
      else if (m_kf_const[ich] < m_kfMinConst)
      {
        code = KF_BELOW_NOISE;
      }
      else
      {
        code = KF_RECOVERED;
      }
    }
    m_kf_code[ich] = code;
    n[code]++;
    // calib source: 0 fit, 1 k fallback, 2 no constant
    if (code == KF_FIT)
    {
      m_calib_source[ich] = 0;
      m_calib_value[ich] = m_peak_mode[ich];
    }
    else if (code == KF_RECOVERED)
    {
      m_calib_source[ich] = 1;
      m_calib_value[ich] = m_kf_const[ich];
    }
    else
    {
      m_calib_source[ich] = 2;
      m_calib_value[ich] = 0.0;
    }

    if (code != KF_FIT)
    {
      static const char *names[] = {"fit", "k fallback", "dead", "below noise", "no reference", "no spectrum"};
      std::cout << "  k fallback ch " << ich << " (" << (arm ? "N" : "S") << " sec " << TowerInfoDefs::get_epd_sector(key)
                << " ring " << ring << " phi " << phi << ", fit status " << m_fit_status[ich] << "): " << names[code];
      if (code == KF_RECOVERED)
      {
        std::cout << " " << m_kf_const[ich] << " +- " << m_kf_err[ich] << " (cut " << m_kf_cut[ich];
        if (m_kf_rel_edge[ich] > 0)
        {
          std::cout << ", fixed: iteration " << m_kf_rel_edge[ich] << " reached the zero-suppression edge";
        }
        std::cout << ")";
      }
      std::cout << " refs" << (refText.empty() ? " none" : refText) << std::endl;
    }
  }
  std::cout << "K fallback: " << n[KF_FIT] << " fit, " << n[KF_RECOVERED] << " recovered, " << n[KF_DEAD] << " dead, "
            << n[KF_BELOW_NOISE] << " below noise, " << n[KF_NO_REF] << " no reference, " << n[KF_NO_HIST] << " no spectrum" << std::endl;
}

void SEpdMipFitter::BadTowerMap()
{
  m_btmDone = false;
  for (int c = 0; c < m_nChannels; c++)
  {
    m_btm_status[c] = 0;
    m_btm_sigma[c] = 0;
    m_btm_hits[c] = -1;
    m_btm_cut[c] = -1;
    m_btm_ref_status[c] = -1;
  }
  if (m_processedChannels.size() != static_cast<size_t>(m_nChannels))
  {
    std::cout << PHWHERE << "ERROR: the bad tower map needs all " << m_nChannels << " channels (test mode?): not made" << std::endl;
    return;
  }
  // same ring window as the calorimeter noisy tower finder: tiles between these multiples of the ring median
  // enter the ring mean and RMS
  constexpr double ringWindowLo = 0.1;
  constexpr double ringWindowHi = 5.0;

  std::map<std::pair<int, int>, std::vector<int>> rings;  // (arm, ring) -> channels
  for (int c = 0; c < m_nChannels; c++)
  {
    const unsigned int key = TowerInfoDefs::encode_epd(c);
    rings[{(int) TowerInfoDefs::get_epd_arm(key), (int) TowerInfoDefs::get_epd_rbin(key)}].push_back(c);
  }

  for (const auto &[ar, chans] : rings)
  {
    // nominal MIP of the ring, for tiles without a constant
    std::vector<double> consts;
    std::vector<double> deadCounts;
    for (int c : chans)
    {
      if (m_calib_value[c] > 0)
      {
        consts.push_back(m_calib_value[c]);
      }
      if (m_hists[c])
      {
        const double nd = sepd_above(m_hists[c], m_kfDeadCut);
        if (nd >= 0)
        {
          deadCounts.push_back(nd);
        }
      }
    }
    const double ringC = consts.empty() ? -1 : sepd_median(consts);
    const double deadMedian = deadCounts.empty() ? -1 : sepd_median(deadCounts);

    std::vector<double> hits;
    for (int c : chans)
    {
      TH1 *h = m_hists[c];
      bool dead = !h || h->GetEntries() <= 0 || m_kf_code[c] == KF_DEAD;
      if (!dead && deadMedian > 0)
      {
        const double nd = sepd_above(h, m_kfDeadCut);
        dead = nd >= 0 && nd < m_kfDeadFrac * deadMedian;
      }
      if (dead)
      {
        m_btm_status[c] = 1;
        continue;
      }
      const double C = m_calib_value[c] > 0 ? m_calib_value[c] : ringC;
      if (C > 0)
      {
        m_btm_cut[c] = m_btmMipFrac * C;
        m_btm_hits[c] = sepd_above(h, m_btm_cut[c]);
      }
      if (m_btm_hits[c] >= 0)
      {
        hits.push_back(m_btm_hits[c]);
      }
    }
    if (hits.empty())
    {
      continue;
    }
    const double median = sepd_median(hits);
    double sum = 0;
    double sum2 = 0;
    int n = 0;
    for (double v : hits)
    {
      if (v > ringWindowLo * median && v < ringWindowHi * median)
      {
        sum += v;
        sum2 += v * v;
        n++;
      }
    }
    const double mean = n > 0 ? sum / n : 0;
    const double rms = n > 0 ? std::sqrt(std::max(0.0, sum2 / n - mean * mean)) : 0;
    for (int c : chans)
    {
      if (m_btm_status[c] == 1 || m_btm_hits[c] < 0)
      {
        continue;
      }
      // significance only with at least 3 tiles in the window
      const double z = (n >= 3 && rms > 0) ? (m_btm_hits[c] - mean) / rms : 0;
      m_btm_sigma[c] = static_cast<float>(z);
      if (z > m_btmZCut)
      {
        m_btm_status[c] = 2;
      }
      if (z < -m_btmZCut || m_btm_hits[c] < m_btmColdFrac * mean)
      {
        m_btm_status[c] = 3;
      }
    }
  }
  m_btmDone = true;

  int nst[4] = {0, 0, 0, 0};
  std::string flagged;
  for (int c = 0; c < m_nChannels; c++)
  {
    nst[m_btm_status[c]]++;
    if (m_btm_status[c] != 0)
    {
      flagged += " " + std::to_string(c) + "(" + std::to_string(m_btm_status[c]) + ")";
    }
    else if (m_btm_hits[c] < 0)
    {
      std::cout << "  bad tower map: ch " << c << " has no hit count (no MIP in its ring, or cut outside the spectrum): good" << std::endl;
    }
  }
  std::cout << "Bad tower map: " << nst[0] << " good, " << nst[1] << " dead, " << nst[2] << " hot, " << nst[3]
            << " cold; channel(status):" << (flagged.empty() ? " none" : flagged) << std::endl;
}

bool SEpdMipFitter::GenerateBadTowerMapFile()
{
  // an old file at this path must not survive: it would be taken for this job's map
  if (!sepd_remove_old_payload(m_badTowerMapFileName))
  {
    std::cout << PHWHERE << "ERROR: Cannot remove old bad tower map " << m_badTowerMapFileName << std::endl;
    return false;
  }
  if (!m_btmDone)
  {
    std::cout << PHWHERE << "ERROR: bad tower map not made, no file written" << std::endl;
    return false;
  }

  std::string ref = m_badTowerMapReference;
  if (ref == "CDB")
  {
    ref = CDBInterface::instance()->getUrl(sepd_btm_domain);
    std::cout << "Bad tower map reference from the CDB: " << (ref.empty() ? "none" : ref) << std::endl;
  }
  bool write = true;
  if (!ref.empty())
  {
    TFile *probe = TFile::Open(ref.c_str(), "READ");
    const bool readable = probe && !probe->IsZombie();
    delete probe;
    if (!readable)
    {
      std::cout << PHWHERE << "ERROR: Cannot read the reference bad tower map " << ref << ": map written without comparison" << std::endl;
    }
    else
    {
      CDBTTree r(ref);
      r.LoadCalibrations();
      int ndiff = 0;
      std::string diffs;
      for (int c = 0; c < m_nChannels; c++)
      {
        const int rs = r.GetIntValue(static_cast<int>(TowerInfoDefs::encode_epd(c)), sepd_btm_status_field);
        m_btm_ref_status[c] = rs == INT_MIN ? -1 : rs;  // INT_MIN: key missing
        if (m_btm_ref_status[c] != m_btm_status[c])
        {
          ndiff++;
          diffs += " " + std::to_string(c) + "(" + std::to_string(m_btm_ref_status[c]) + "->" + std::to_string(m_btm_status[c]) + ")";
        }
      }
      write = ndiff > 0;
      std::cout << "Bad tower map vs " << ref << ": " << ndiff << " tiles differ" << (diffs.empty() ? "" : ", channel(old->new):") << diffs << std::endl;
    }
  }
  if (!write)
  {
    std::cout << "Bad tower map unchanged: " << m_badTowerMapFileName << " not written" << std::endl;
    return true;
  }

  CDBTTree out(m_badTowerMapFileName);
  for (int c = 0; c < m_nChannels; c++)
  {
    const int key = static_cast<int>(TowerInfoDefs::encode_epd(c));
    out.SetIntValue(key, sepd_btm_status_field, m_btm_status[c]);
    out.SetFloatValue(key, sepd_btm_sigma_field, m_btm_sigma[c]);
  }
  out.Commit();
  if (sepd_payload_creatable(m_badTowerMapFileName))
  {
    out.WriteCDBTTree();
  }
  if (!sepd_payload_ok(m_badTowerMapFileName))
  {
    std::cout << PHWHERE << "ERROR: bad tower map " << m_badTowerMapFileName << " was not written correctly" << std::endl;
    return false;
  }
  std::cout << "Bad tower map written: " << m_badTowerMapFileName << std::endl;
  return true;
}

void SEpdMipFitter::WriteBadTowerMapTree()
{
  int channel = 0;
  int status = 0;
  float sigma = 0;
  double hits = 0;
  double cut = 0;
  int ref_status = 0;
  TTree *t = new TTree("bad_tower_map", "SEpdMipFitter bad tower map: status 0 good, 1 dead, 2 hot, 3 cold");
  t->Branch("channel", &channel, "channel/I");
  t->Branch("status", &status, "status/I");
  t->Branch("sigma", &sigma, "sigma/F");
  t->Branch("hits", &hits, "hits/D");
  t->Branch("cut", &cut, "cut/D");
  t->Branch("ref_status", &ref_status, "ref_status/I");
  for (channel = 0; channel < m_nChannels; channel++)
  {
    status = m_btm_status[channel];
    sigma = m_btm_sigma[channel];
    hits = m_btm_hits[channel];
    cut = m_btm_cut[channel];
    ref_status = m_btm_ref_status[channel];
    t->Fill();
  }
  t->Write();
  t->ResetBranchAddresses();
}

double SEpdMipFitter::FindHistogramPeak(TH1 *hist, double /*min_adc*/, double &peak_width)
{
  if (m_currentChannel >= 0 && m_currentChannel < m_nChannels && m_peak_override_pos[m_currentChannel] > 0)
  {
    peak_width = m_peak_override_width[m_currentChannel];
    return m_peak_override_pos[m_currentChannel];
  }
  const SEpdPeakCandidate candidate = sepd_valley_rise_peak(hist, m_peakSearchLow, m_peakSearchHigh, m_peakSmoothHalfWidthADC);
  if (candidate.position < 0.0 || candidate.significance < m_peakMinSignificance)
  {
    peak_width = 30.0;
    return -1.0;
  }
  peak_width = candidate.width;
  return candidate.position;
}

bool SEpdMipFitter::ClassifyPeak(double peak_pos) const
{
  return (peak_pos >= m_mipThreshold);
}

void SEpdMipFitter::DetermineFitRange(TH1 *hist, double peak_pos, bool is_mip,
                                      double &fit_lo, double &fit_hi)
{
  double mpv_estimate;
  double sigma_estimate;
  EstimateLandauParameters(peak_pos, is_mip, mpv_estimate, sigma_estimate);

  double range_below_mpv = is_mip ? m_fitRangeBelowMIP : m_fitRangeBelowPed;
  double range_above_mpv = is_mip ? m_fitRangeAboveMIP : m_fitRangeAbovePed;

  // Scale ranges based on estimated sigma
  double sigma_scaling = sigma_estimate / 15.0;  // 15 ADC is baseline
  sigma_scaling = std::min(std::max(sigma_scaling, 0.5), 2.0);

  range_below_mpv *= sigma_scaling;
  range_above_mpv *= sigma_scaling;

  fit_lo = mpv_estimate - range_below_mpv;
  fit_hi = mpv_estimate + range_above_mpv;

  // Apply physics constraints
  fit_lo = std::max<double>(fit_lo, m_darkCurrentLimit);

  double h_min = hist->GetXaxis()->GetXmin();
  double h_max = hist->GetXaxis()->GetXmax();
  fit_lo = std::max(fit_lo, h_min);
  fit_hi = std::min(fit_hi, h_max);

  if (fit_hi - fit_lo < 50.0)
  {
    double center = (fit_lo + fit_hi) / 2.0;
    fit_lo = center - 25.0;
    fit_hi = center + 25.0;
    fit_lo = std::max(fit_lo, h_min);
    fit_hi = std::min(fit_hi, h_max);
  }
}

void SEpdMipFitter::EstimateLandauParameters(double peak_pos, bool is_mip,
                                             double &mpv_guess, double &sigma_guess)
{
  // For Landau distributions: peak_position = MPV - 0.22278 * sigma
  // Therefore: MPV = peak_position + 0.22278 * sigma

  if (is_mip)
  {
    // For MIP peaks, typical sigma is 10-15% of peak position
    sigma_guess = 0.15 * peak_pos;
    sigma_guess = std::max(8.0, std::min(sigma_guess, 30.0));
  }
  else
  {
    // For pedestal/low-energy peaks, use narrower sigma
    sigma_guess = 0.08 * peak_pos;
    sigma_guess = std::max(3.0, std::min(sigma_guess, 10.0));
  }

  mpv_guess = peak_pos + 0.22278 * sigma_guess;
}

void SEpdMipFitter::WriteFitConfig()
{
  double joint_floor_adc = m_jointFloorADC;
  int joint_min_entries = m_minStatistics;
  int joint_max_mip = m_jointMaxMip;
  double joint_hi_fraction = m_jointHiFraction;
  double joint_lo_fraction = m_jointLoFraction;
  int joint_background = m_jointBackground ? 1 : 0;
  double joint_gauss_fixed = m_jointGaussFixed;
  double gauss_sigma_fraction = m_gaussSigmaFraction;
  double peak_search_low = m_peakSearchLow;
  double peak_search_high = m_peakSearchHigh;
  double peak_smooth_half_width = m_peakSmoothHalfWidthADC;
  double peak_min_significance = m_peakMinSignificance;
  int ring_check = m_ringCheck ? 1 : 0;
  double ring_lo = m_ringLo;
  double ring_hi = m_ringHi;
  int ring_max_candidates = m_ringMaxCandidates;
  int ring_reject_unresolved = m_ringRejectUnresolved ? 1 : 0;
  std::string ring_baseline_file = m_ringBaselineFile;
  int k_fallback = m_kFallback ? 1 : 0;
  double kf_cut = m_kfCut;
  double kf_cut_low = m_kfCutLow;
  double kf_min_counts = m_kfMinCounts;
  int kf_nside = m_kfNSide;
  double kf_dead_cut = m_kfDeadCut;
  double kf_dead_frac = m_kfDeadFrac;
  double kf_min_const = m_kfMinConst;
  double kf_rel_cut = m_kfRelCut;
  int kf_rel_iter = m_kfRelIter;
  double kf_rel_edge_frac = m_kfRelEdge;
  std::string bad_tower_map = m_badTowerMapFileName;
  std::string bad_tower_map_reference = m_badTowerMapReference;
  double btm_mip_frac = m_btmMipFrac;
  double btm_z_cut = m_btmZCut;
  double btm_cold_frac = m_btmColdFrac;
  TTree *config = new TTree("fit_config", "SEpdMipFitter configuration");
  config->Branch("joint_floor_adc", &joint_floor_adc, "joint_floor_adc/D");
  config->Branch("joint_min_entries", &joint_min_entries, "joint_min_entries/I");
  config->Branch("joint_max_mip", &joint_max_mip, "joint_max_mip/I");
  config->Branch("joint_hi_fraction", &joint_hi_fraction, "joint_hi_fraction/D");
  config->Branch("joint_lo_fraction", &joint_lo_fraction, "joint_lo_fraction/D");
  config->Branch("joint_background", &joint_background, "joint_background/I");
  config->Branch("joint_gauss_fixed", &joint_gauss_fixed, "joint_gauss_fixed/D");
  config->Branch("gauss_sigma_fraction", &gauss_sigma_fraction, "gauss_sigma_fraction/D");
  config->Branch("peak_search_low", &peak_search_low, "peak_search_low/D");
  config->Branch("peak_search_high", &peak_search_high, "peak_search_high/D");
  config->Branch("peak_smooth_half_width", &peak_smooth_half_width, "peak_smooth_half_width/D");
  config->Branch("peak_min_significance", &peak_min_significance, "peak_min_significance/D");
  config->Branch("ring_check", &ring_check, "ring_check/I");
  config->Branch("ring_lo", &ring_lo, "ring_lo/D");
  config->Branch("ring_hi", &ring_hi, "ring_hi/D");
  config->Branch("ring_max_candidates", &ring_max_candidates, "ring_max_candidates/I");
  config->Branch("ring_reject_unresolved", &ring_reject_unresolved, "ring_reject_unresolved/I");
  config->Branch("ring_baseline_file", &ring_baseline_file);
  config->Branch("k_fallback", &k_fallback, "k_fallback/I");
  config->Branch("kf_cut", &kf_cut, "kf_cut/D");
  config->Branch("kf_cut_low", &kf_cut_low, "kf_cut_low/D");
  config->Branch("kf_min_counts", &kf_min_counts, "kf_min_counts/D");
  config->Branch("kf_nside", &kf_nside, "kf_nside/I");
  config->Branch("kf_dead_cut", &kf_dead_cut, "kf_dead_cut/D");
  config->Branch("kf_dead_frac", &kf_dead_frac, "kf_dead_frac/D");
  config->Branch("kf_min_const", &kf_min_const, "kf_min_const/D");
  config->Branch("kf_rel_cut", &kf_rel_cut, "kf_rel_cut/D");
  config->Branch("kf_rel_iter", &kf_rel_iter, "kf_rel_iter/I");
  config->Branch("kf_rel_edge_frac", &kf_rel_edge_frac, "kf_rel_edge_frac/D");
  config->Branch("bad_tower_map", &bad_tower_map);
  config->Branch("bad_tower_map_reference", &bad_tower_map_reference);
  config->Branch("btm_mip_frac", &btm_mip_frac, "btm_mip_frac/D");
  config->Branch("btm_z_cut", &btm_z_cut, "btm_z_cut/D");
  config->Branch("btm_cold_frac", &btm_cold_frac, "btm_cold_frac/D");
  config->Fill();
  config->Write();
  config->ResetBranchAddresses();
}

bool SEpdMipFitter::ValidateFitResults(double mpv, double landau_sigma)
{
  // Minimal sanity check of a fit result
  return mpv > 0 && landau_sigma > 0;
}

bool SEpdMipFitter::FitHistogramMultiStage(TH1 *hist, int channel,
                                           double &mpv, double &mpv_error,
                                           double &landau_sigma, double &gauss_sigma,
                                           double &chi2_ndf, int &status,
                                           double &background_slope, double &signal_frac)
{
  // Two-stage fitting: (1) Signal only, (2) Add exponential background
  if (!hist || hist->GetEntries() < m_minStatistics)
  {
    status = FIT_LOW_STATISTICS;
    return false;
  }

  // Find peak and measure its width
  double peak_width;
  double peak_pos = FindHistogramPeak(hist, m_minADCThreshold, peak_width);

  if (peak_pos < 0)
  {
    status = FIT_FAILED;
    return false;
  }

  // Initial fit range (kept for channels whose fit fails; replaced by the joint-fit range on success)
  bool is_mip = ClassifyPeak(peak_pos);
  double fit_lo;
  double fit_hi;
  DetermineFitRange(hist, peak_pos, is_mip, fit_lo, fit_hi);
  m_fit_lo[channel] = fit_lo;
  m_fit_hi[channel] = fit_hi;

  // Estimate Landau parameters from measured width
  double sigma_guess = peak_width / 2.4;
  sigma_guess = std::max(sigma_guess, 5.0);
  sigma_guess = std::min(sigma_guess, 50.0);

  double mpv_guess = peak_pos + 0.22278 * sigma_guess;

  SEpdJointFitOptions seedOptions;
  seedOptions.floorADC = m_jointFloorADC;
  seedOptions.minEntries = m_minStatistics;
  seedOptions.maxMip = m_jointMaxMip;
  seedOptions.hiFraction = m_jointHiFraction;
  seedOptions.loFraction = m_jointLoFraction;
  seedOptions.background = m_jointBackground;
  seedOptions.gaussSigmaFixed = m_jointGaussFixed >= 0 ? m_jointGaussFixed * peak_pos : -1.0;
  const SEpdJointFitResult seeded = sepd_joint_fit(hist, mpv_guess, sigma_guess, m_gaussSigmaFraction * mpv_guess, peak_pos, seedOptions);
  m_joint_code[channel] = seeded.code;
  if (m_logFile.is_open())
  {
    m_logFile << "Channel " << channel << " JOINT SEEDED FROM PEAK: peak=" << peak_pos << " width=" << peak_width
              << " code=" << seeded.code << " attempts=" << seeded.attempts << " range=[" << seeded.lo << ", " << seeded.hi
              << "] mode=" << seeded.mode << " chi2/NDF=" << seeded.chi2ndf << std::endl;
  }
  if (!seeded.ok)
  {
    status = FIT_FAILED;
    return false;
  }
  mpv = seeded.mpv;
  mpv_error = seeded.mpvError;
  landau_sigma = seeded.sigmaL;
  gauss_sigma = seeded.sigmaG;
  chi2_ndf = seeded.chi2ndf;
  background_slope = seeded.slope;
  signal_frac = seeded.signalFraction;
  m_fit_lo[channel] = seeded.lo;
  m_fit_hi[channel] = seeded.hi;
  m_joint_occupancy[channel] = seeded.occupancy;
  m_joint_amp_signal[channel] = seeded.signalAmplitude;
  m_joint_amp_background[channel] = seeded.backgroundAmplitude;
  if (!ValidateFitResults(mpv, landau_sigma))
  {
    status = FIT_FAILED;
    return false;
  }
  status = FIT_GOOD;
  return true;
}

bool SEpdMipFitter::GenerateCDBFile()
{
  bool writeOk = true;
  if (!sepd_remove_old_payload(m_cdbFileName))
  {
    std::cout << PHWHERE << "ERROR: Cannot remove old CDB file " << m_cdbFileName << std::endl;
    return false;
  }
  CDBTTree *cdbttree = new CDBTTree(m_cdbFileName);

  int nGoodChannels = 0;
  int nDeadChannels = 0;

  if (m_kFallback)
  {
    // constants from KFallback(): fit, k fallback, or 0
    int nRec = 0;
    for (int ich = 0; ich < m_nChannels; ich++)
    {
      const bool processed = m_kf_code[ich] != KF_NOT_RUN;
      if (!processed)
      {
        m_calib_source[ich] = 2;
        m_calib_value[ich] = 0.0;
      }
      cdbttree->SetFloatValue(static_cast<int>(TowerInfoDefs::encode_epd(ich)), sepd_calib_field, sepd_inverse_mpv(m_calib_value[ich]));
      if (m_calib_source[ich] == 0)
      {
        nGoodChannels++;
      }
      else if (m_calib_source[ich] == 1)
      {
        nRec++;
      }
      else
      {
        nDeadChannels++;
      }
    }
    cdbttree->Commit();
    if (sepd_payload_creatable(m_cdbFileName))
    {
      cdbttree->WriteCDBTTree();
    }
    delete cdbttree;
    if (sepd_payload_ok(m_cdbFileName))
    {
      std::cout << "CDB file written: " << m_cdbFileName << " (fit " << nGoodChannels << ", k fallback " << nRec
                << ", no constant " << nDeadChannels << ")" << std::endl;
    }
    else
    {
      std::cout << PHWHERE << "ERROR: CDB file " << m_cdbFileName << " was not written correctly" << std::endl;
      writeOk = false;
    }

    if (!m_badChannelFileName.empty())
    {
      if (!sepd_remove_old_payload(m_badChannelFileName))
      {
        std::cout << PHWHERE << "ERROR: Cannot remove old bad channel file " << m_badChannelFileName << std::endl;
        return false;
      }
      CDBTTree bad(m_badChannelFileName);
      for (int ich = 0; ich < m_nChannels; ich++)
      {
        const int key = static_cast<int>(TowerInfoDefs::encode_epd(ich));
        bad.SetIntValue(key, "isNoCalib", m_calib_value[ich] > 0 ? 0 : 1);
        bad.SetIntValue(key, "isRecovered", m_calib_source[ich] == 1 ? 1 : 0);
      }
      bad.Commit();
      if (sepd_payload_creatable(m_badChannelFileName))
      {
        bad.WriteCDBTTree();
      }
      if (sepd_payload_ok(m_badChannelFileName))
      {
        std::cout << "Bad channel file written: " << m_badChannelFileName << std::endl;
      }
      else
      {
        std::cout << PHWHERE << "ERROR: bad channel file " << m_badChannelFileName << " was not written correctly" << std::endl;
        writeOk = false;
      }
    }
    return writeOk;
  }

  for (int ich = 0; ich < m_nChannels; ich++)
  {
    const int key = static_cast<int>(TowerInfoDefs::encode_epd(ich));
    if (m_fit_status[ich] == FIT_GOOD && m_peak_mode[ich] > 0)
    {
      cdbttree->SetFloatValue(key, sepd_calib_field, sepd_inverse_mpv(m_peak_mode[ich]));
      m_calib_source[ich] = 0;
      m_calib_value[ich] = m_peak_mode[ich];
      nGoodChannels++;
    }
    else
    {
      cdbttree->SetFloatValue(key, sepd_calib_field, 0.0F);
      m_calib_source[ich] = 2;
      m_calib_value[ich] = 0.0;
      nDeadChannels++;
    }
  }

  cdbttree->Commit();
  if (sepd_payload_creatable(m_cdbFileName))
  {
    cdbttree->WriteCDBTTree();
  }
  delete cdbttree;

  if (!sepd_payload_ok(m_cdbFileName))
  {
    std::cout << PHWHERE << "ERROR: CDB file " << m_cdbFileName << " was not written correctly" << std::endl;
    return false;
  }
  std::cout << "CDB file written: " << m_cdbFileName << std::endl;
  std::cout << "Good channels: " << nGoodChannels
            << ", no constant: " << nDeadChannels << std::endl;
  return writeOk;
}

void SEpdMipFitter::GenerateQASummaryPDF()
{
  // Derive PDF path from output file
  std::string pdfFileName = "sepd_qa_summary.pdf";
  if (m_runNumber > 0)
  {
    std::string outputDir = m_outputFileName.substr(0, m_outputFileName.rfind('/'));
    if (!outputDir.empty() && outputDir != m_outputFileName)
    {
      pdfFileName = outputDir + "/sepd_qa_summary_run" + std::to_string(m_runNumber) + ".pdf";
    }
  }

  // Compute summary stats
  int nGood = 0;
  int nWarning = 0;
  int nBad = 0;
  double mpvSum = 0;
  double mpvSqSum = 0;
  int mpvCount = 0;
  for (int ich = 0; ich < m_nChannels; ich++)
  {
    if (m_fit_status[ich] == FIT_GOOD)
    {
      nGood++;
    }
    else if (m_fit_status[ich] == FIT_BOUNDARY_HIT || m_fit_status[ich] == FIT_FALLBACK_RECOVERY || m_fit_status[ich] == FIT_EXTREME_RATIO)
    {
      nWarning++;
    }
    else
    {
      nBad++;
    }

    if (m_fit_status[ich] <= 1 && m_mpv[ich] > 0)
    {
      mpvSum += m_mpv[ich];
      mpvSqSum += m_mpv[ich] * m_mpv[ich];
      mpvCount++;
    }
  }
  double meanMPV = mpvCount > 0 ? mpvSum / mpvCount : 0;
  double rmsMPV = mpvCount > 1 ? std::sqrt(mpvSqSum / mpvCount - meanMPV * meanMPV) : 0;
  float successFrac = static_cast<float>(nGood + nWarning) / m_nChannels;

  // Collect representative channels by category
  std::vector<std::pair<double, int>> goodChi2;  // chi2, channel
  std::vector<int> boundaryCh;
  std::vector<int> failedCh;

  for (int ich = 0; ich < m_nChannels; ich++)
  {
    if (m_fit_status[ich] == FIT_GOOD && m_chi2_ndf[ich] > 0)
    {
      goodChi2.emplace_back(m_chi2_ndf[ich], ich);
    }
    else if (m_fit_status[ich] == FIT_BOUNDARY_HIT)
    {
      boundaryCh.push_back(ich);
    }
    else if (m_fit_status[ich] >= 3)
    {
      failedCh.push_back(ich);
    }
  }
  std::sort(goodChi2.begin(), goodChi2.end());

  // Select 8 representative channels: 2 best, 2 typical, 2 boundary, 2 failed
  std::vector<int> exampleChannels;
  if (goodChi2.size() >= 4)
  {
    exampleChannels.push_back(goodChi2[0].second);
    exampleChannels.push_back(goodChi2[1].second);
    size_t mid = goodChi2.size() / 2;
    exampleChannels.push_back(goodChi2[mid].second);
    exampleChannels.push_back(goodChi2[mid + 1].second);
  }
  for (size_t i = 0; i < 2 && i < boundaryCh.size(); i++)
  {
    exampleChannels.push_back(boundaryCh[i]);
  }
  for (size_t i = 0; i < 2 && i < failedCh.size(); i++)
  {
    exampleChannels.push_back(failedCh[i]);
  }

  // === Page 1: Maps and Stats ===
  TCanvas *c1 = new TCanvas("c_qa1", "QA Summary Page 1", 1200, 900);
  c1->Divide(2, 2);

  c1->cd(1);
  gPad->SetRightMargin(0.15);
  if (h_mpv_map)
  {
    h_mpv_map->SetTitle("MPV Map (ADC)");
    h_mpv_map->Draw("COLZ");
  }

  c1->cd(2);
  gPad->SetRightMargin(0.15);
  if (h_status_map)
  {
    h_status_map->SetTitle("Fit Status Map");
    h_status_map->Draw("COLZ");
  }

  c1->cd(3);
  if (h_fit_quality)
  {
    h_fit_quality->SetTitle("Fit Quality");
    h_fit_quality->SetFillColor(kBlue - 7);
    h_fit_quality->Draw("bar");
  }

  c1->cd(4);
  TPaveText *stats = new TPaveText(0.05, 0.05, 0.95, 0.95, "NDC");
  stats->SetTextAlign(12);
  stats->SetTextSize(0.06);
  stats->SetFillColor(kWhite);
  stats->AddText(std::format("Run {}", m_runNumber).c_str());
  stats->AddText(std::format("Success: {:.1f}% ({}/{})", successFrac * 100, nGood + nWarning, m_nChannels).c_str());
  stats->AddText(std::format("Good: {}  Warning: {}  Failed: {}", nGood, nWarning, nBad).c_str());
  stats->AddText(std::format("Mean MPV: {:.1f} ADC", meanMPV).c_str());
  stats->AddText(std::format("MPV RMS: {:.1f} ADC", rmsMPV).c_str());
  stats->AddText(m_qaPass ? "QA: PASS" : "QA: FAIL");
  stats->Draw();

  c1->Print((pdfFileName + "(").c_str());

  // === Page 2: Representative Fit Overlays ===
  int nExamples = std::min((int) exampleChannels.size(), 8);
  if (nExamples > 0)
  {
    TCanvas *c2 = new TCanvas("c_qa2", "QA Summary Page 2", 1600, 800);
    c2->Divide(4, 2);

    const char *labels[] = {"Best #1", "Best #2", "Typical #1", "Typical #2",
                            "Boundary #1", "Boundary #2", "Failed #1", "Failed #2"};

    for (int i = 0; i < nExamples; i++)
    {
      c2->cd(i + 1);
      gPad->SetLogy();
      int ich = exampleChannels[i];
      unsigned int exkey = TowerInfoDefs::encode_epd(ich);
      int arm = TowerInfoDefs::get_epd_arm(exkey);
      int sector = TowerInfoDefs::get_epd_sector(exkey);
      int tile = exkey & 0x1FU;

      std::stringstream hname;
      hname << "h_tile_arm" << arm << "_sec" << sector << "_tile" << tile;
      TH1 *hist = dynamic_cast<TH1 *>(m_inputFile->Get(hname.str().c_str()));
      if (hist)
      {
        hist->GetXaxis()->SetRangeUser(-100, 1000);
        hist->SetTitle(std::format("{}: ch{} (a{}s{}t{}) MPV={:.0f}", labels[i], ich, arm, sector, tile, m_mpv[ich]).c_str());
        hist->DrawCopy();
      }
    }
    c2->Print(pdfFileName.c_str());
    delete c2;
  }

  // === Page 3: EPD Wheel Visualizations ===
  TCanvas *c3 = new TCanvas("c_qa3", "QA Summary Page 3", 1200, 1200);
  c3->Divide(2, 2);

  // Create wheel histograms: 4 pairs (source S/N, MPV S/N)
  // Main histograms: 24 azimuthal bins (2 per sector), 16 radial bins
  // Tile 0 histograms: 12 azimuthal bins (1 per sector, double width)
  TH2F *h_src_S = new TH2F("h_src_S", "", 24, 0, 2 * M_PI, 16, 0.15, 3.5);
  TH2F *h_src_N = new TH2F("h_src_N", "", 24, 0, 2 * M_PI, 16, 0.15, 3.5);
  TH2F *h_src_S0 = new TH2F("h_src_S0", "", 12, 0, 2 * M_PI, 16, 0.15, 3.5);
  TH2F *h_src_N0 = new TH2F("h_src_N0", "", 12, 0, 2 * M_PI, 16, 0.15, 3.5);

  TH2F *h_val_S = new TH2F("h_val_S", "", 24, 0, 2 * M_PI, 16, 0.15, 3.5);
  TH2F *h_val_N = new TH2F("h_val_N", "", 24, 0, 2 * M_PI, 16, 0.15, 3.5);
  TH2F *h_val_S0 = new TH2F("h_val_S0", "", 12, 0, 2 * M_PI, 16, 0.15, 3.5);
  TH2F *h_val_N0 = new TH2F("h_val_N0", "", 12, 0, 2 * M_PI, 16, 0.15, 3.5);

  // Fill wheel histograms using correct linear→key mapping
  for (int ich = 0; ich < m_nChannels; ich++)
  {
    unsigned int wkey = TowerInfoDefs::encode_epd(ich);
    int arm = TowerInfoDefs::get_epd_arm(wkey);
    int sector = TowerInfoDefs::get_epd_sector(wkey);
    int tile = wkey & 0x1FU;
    // azimuth bin from the detector mapping (the north arm is flipped, so not 2*sector + odd/even tile)
    int phibin = static_cast<int>(TowerInfoDefs::get_epd_phibin(wkey));

    double srcVal = m_calib_source[ich] + 1;
    double mpvVal = m_calib_value[ich];

    if (arm == 0)
    {
      if (tile == 0)
      {
        h_src_S0->SetBinContent(sector + 1, 1, srcVal);
        h_val_S0->SetBinContent(sector + 1, 1, mpvVal);
      }
      else
      {
        h_src_S->SetBinContent(phibin + 1, (tile + 1) / 2 + 1, srcVal);
        h_val_S->SetBinContent(phibin + 1, (tile + 1) / 2 + 1, mpvVal);
      }
    }
    else
    {
      if (tile == 0)
      {
        h_src_N0->SetBinContent(sector + 1, 1, srcVal);
        h_val_N0->SetBinContent(sector + 1, 1, mpvVal);
      }
      else
      {
        h_src_N->SetBinContent(phibin + 1, (tile + 1) / 2 + 1, srcVal);
        h_val_N->SetBinContent(phibin + 1, (tile + 1) / 2 + 1, mpvVal);
      }
    }
  }

  gStyle->SetOptStat(0);
  TText tLabel;
  tLabel.SetNDC();
  tLabel.SetTextFont(42);
  tLabel.SetTextSize(0.05);

  // --- Calibration Source: South (top left) ---
  c3->cd(1);
  {
    // Custom 3-color palette: green (fit), orange (k fallback), red (no constant)
    const Int_t nSrcColors = 3;
    Int_t srcColors[nSrcColors] = {kGreen + 1, kOrange, kRed + 1};
    gStyle->SetPalette(nSrcColors, srcColors);
    h_src_S->GetZaxis()->SetRangeUser(0.5, 3.5);
    h_src_S0->GetZaxis()->SetRangeUser(0.5, 3.5);
    gPad->DrawFrame(-3.8, -3.8, 3.8, 3.8);
    h_src_S->Draw("same col pol AH");
    h_src_S0->Draw("same col pol AH");
    tLabel.DrawText(0.40, 0.92, "Source: South");
  }

  // --- Calibration Source: North (top right) ---
  c3->cd(2);
  {
    const Int_t nSrcColors = 3;
    Int_t srcColors[nSrcColors] = {kGreen + 1, kOrange, kRed + 1};
    gStyle->SetPalette(nSrcColors, srcColors);
    h_src_N->GetZaxis()->SetRangeUser(0.5, 3.5);
    h_src_N0->GetZaxis()->SetRangeUser(0.5, 3.5);
    gPad->DrawFrame(-3.8, -3.8, 3.8, 3.8);
    h_src_N->Draw("same col pol AH");
    h_src_N0->Draw("same col pol AH");
    tLabel.DrawText(0.40, 0.92, "Source: North");
  }

  // --- MPV Value: South (bottom left) ---
  c3->cd(3);
  {
    gStyle->SetPalette(kBird);
    h_val_S->GetZaxis()->SetRangeUser(0, 300);
    h_val_S0->GetZaxis()->SetRangeUser(0, 300);
    gPad->DrawFrame(-3.8, -3.8, 3.8, 3.8);
    h_val_S->Draw("same col pol AH");
    h_val_S0->Draw("same col pol AH");
    tLabel.DrawText(0.35, 0.92, "MPV (ADC): South");
  }

  // --- MPV Value: North (bottom right) ---
  c3->cd(4);
  {
    gStyle->SetPalette(kBird);
    gPad->SetRightMargin(0.15);
    h_val_N->GetZaxis()->SetRangeUser(0, 300);
    h_val_N0->GetZaxis()->SetRangeUser(0, 300);
    gPad->DrawFrame(-3.8, -3.8, 3.8, 3.8);
    h_val_N->Draw("same colz pol AH");
    h_val_N0->Draw("same col pol AH");
    tLabel.DrawText(0.35, 0.92, "MPV (ADC): North");
  }

  c3->Print((pdfFileName + ")").c_str());

  delete h_src_S;
  delete h_src_N;
  delete h_src_S0;
  delete h_src_N0;
  delete h_val_S;
  delete h_val_N;
  delete h_val_S0;
  delete h_val_N0;
  delete c3;
  delete stats;
  delete c1;
  std::cout << "QA summary PDF written: " << pdfFileName << std::endl;
}

namespace
{
  std::string FitStatusLabel(int status)
  {
    switch (status)
    {
    case FIT_GOOD:
      return "GOOD";
    case FIT_BOUNDARY_HIT:
      return "BOUNDARY";
    case FIT_EXTREME_RATIO:
      return "EXTREME_RATIO";
    case FIT_DARK_CURRENT:
      return "DARK_CURRENT";
    case FIT_FAILED:
      return "FAILED";
    case FIT_LOW_STATISTICS:
      return "LOW_STATS";
    case FIT_FALLBACK_RECOVERY:
      return "FALLBACK";
    case FIT_RING_OUTLIER:
      return "RING_OUTLIER";
    default:
      return std::to_string(status);
    }
  }
}  // namespace

void SEpdMipFitter::GenerateFitOverlayPlots()
{
  std::cout << "SEpdMipFitter::GenerateFitOverlayPlots - Creating multi-page PDF with " << m_processedChannels.size() << " channels" << std::endl;

  std::string pdfFileName = "sepd_mip_fitresults_all_channels.pdf";
  if (m_runNumber > 0)
  {
    std::string outputDir = m_outputFileName.substr(0, m_outputFileName.rfind('/'));
    if (!outputDir.empty() && outputDir != m_outputFileName)
    {
      pdfFileName = outputDir + "/sepd_mip_fitresults_all_channels_run" + std::to_string(m_runNumber) + ".pdf";
    }
  }

  TCanvas *c = new TCanvas("c", "c", 1000, 750);
  const SEpdFitBook book = sepd_open_fit_book(c, pdfFileName);

  for (size_t idx = 0; idx < m_processedChannels.size(); idx++)
  {
    int ich = m_processedChannels[idx];

    if (idx % 100 == 0)
    {
      std::cout << "  Processing channel " << ich << " (" << (idx + 1) << " / " << m_processedChannels.size() << ")" << std::endl;
    }

    TH1 *hist = dynamic_cast<TH1 *>(m_inputFile->Get(sepd_fit_page_histogram_name(ich).c_str()));

    SEpdFitPage page;
    page.channel = ich;
    page.status = FitStatusLabel(m_fit_status[ich]);
    page.jointCode = m_joint_code[ich];
    page.joint = m_joint_used[ich] != 0;
    page.maxMip = page.joint ? m_jointMaxMip : 1;
    page.mpv = m_mpv[ich];
    page.sigmaL = m_landau_sigma[ich];
    page.sigmaG = m_gauss_sigma[ich];
    page.lo = m_fit_lo[ich];
    page.hi = m_fit_hi[ich];
    page.chi2ndf = m_chi2_ndf[ich];
    page.peak = m_peak_mode[ich];
    if (page.joint)
    {
      page.occupancy = m_joint_occupancy[ich];
      page.signalAmplitude = m_joint_amp_signal[ich];
      page.backgroundAmplitude = m_joint_amp_background[ich];
      page.slope = m_background_slope[ich];
    }
    else if (m_fit_status[ich] != FIT_FAILED)
    {
      page.signalAmplitude = sepd_fit_page_stage1_amplitude(hist, page.mpv, page.sigmaL, page.sigmaG, page.lo, page.hi);
    }
    if (hist)
    {
      sepd_direct_peak::FFResult dp = sepd_direct_peak::ff_extract(hist, sepd_direct_peak::kFloorADC);
      delete dp.bg;
      page.direct = (dp.status <= 1 && dp.mode > 0.0) ? dp.mode : -1.0;
    }

    if (m_outputFile && hist && sepd_fit_page_has_fit(page))
    {
      TGraph *fitCurve = sepd_fit_page_curve(page, hist->GetBinWidth(1));
      m_outputFile->cd();
      fitCurve->Write(("curve_ch" + std::to_string(ich)).c_str());
      delete fitCurve;
    }

    sepd_print_fit_page(c, hist, page, pdfFileName);
  }

  sepd_close_fit_book(c, pdfFileName, book);
  delete c;

  std::cout << "Generated multi-page PDF: " << pdfFileName << " with " << m_processedChannels.size() << " channels" << std::endl;
}
