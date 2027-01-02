#ifndef SEPDMIPFITTER_H
#define SEPDMIPFITTER_H

#include <fun4all/SubsysReco.h>

#include <fstream>
#include <string>
#include <vector>

class PHCompositeNode;
class TFile;
class TH1;
class TH1F;
class TH2F;
class TF1;
class TTree;
class CDBTTree;

enum FitStatus
{
  FIT_GOOD = 0,
  FIT_BOUNDARY_HIT = 1,
  FIT_EXTREME_RATIO = 2,  // Landau sigma/MPV ratio > 55%
  FIT_DARK_CURRENT = 3,   // MPV < dark current limit (unphysical region)
  FIT_FAILED = 4,
  FIT_LOW_STATISTICS = 5,
  FIT_FALLBACK_RECOVERY = 7,  // Fallback fit used (manual review recommended)
  FIT_RING_OUTLIER = 8        // ring check failed, no candidate passed (only with SetRingCheckRejectUnresolved)
};

// ring check result per channel (ring_flag branch)
enum RingFlag
{
  RING_NOT_CHECKED = -1,  // ring check off, or channel without a good fit
  RING_OK = 0,            // first fit passes
  RING_RESOLVED = 1,      // first fit failed the check; another peak candidate passed and replaced it
  RING_UNRESOLVED = 2     // first fit failed and no other candidate passed
};

// k fallback result per channel (kf_code branch); calib_source: 0 fit, 1 k fallback, 2 no constant
enum KFallbackCode
{
  KF_NOT_RUN = -1,     // k fallback off
  KF_FIT = 0,          // good fit, constant = fit (kf_const is the cross-check)
  KF_RECOVERED = 1,    // constant = k fallback
  KF_DEAD = 2,         // no signal compared with the references
  KF_BELOW_NOISE = 3,  // fallback constant < minconst
  KF_NO_REF = 4,       // no usable reference
  KF_NO_HIST = 5       // no spectrum
};

class SEpdMipFitter : public SubsysReco
{
 public:
  explicit SEpdMipFitter(const std::string &name = "SEpdMipFitter");
  ~SEpdMipFitter() override;
  // owns the input and output TFiles: no copies or moves
  SEpdMipFitter(const SEpdMipFitter &) = delete;
  SEpdMipFitter &operator=(const SEpdMipFitter &) = delete;
  SEpdMipFitter(SEpdMipFitter &&) = delete;
  SEpdMipFitter &operator=(SEpdMipFitter &&) = delete;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void SetInputFileName(const std::string &filename) { m_inputFileName = filename; }
  void SetOutputFileName(const std::string &filename) { m_outputFileName = filename; }
  // calibration payload (CDBTTree, CaloTowerCalib convention): tower key TowerInfoDefs::encode_epd(channel) ->
  // field SEPD_calib_ADC_to_ETower = 1/MPV (nMIP = ADC x constant); 0 for channels without a constant
  void SetCDBFileName(const std::string &filename) { m_cdbFileName = filename; }
  void SetMinStatistics(int minstat) { m_minStatistics = minstat; }
  void SetJointFloorADC(float adc) { m_jointFloorADC = adc; }
  void SetJointMaxMip(int n) { m_jointMaxMip = n; }
  void SetJointHiFraction(float frac) { m_jointHiFraction = frac; }
  void SetJointLoFraction(float frac) { m_jointLoFraction = frac; }
  void SetJointBackground(bool use) { m_jointBackground = use; }
  // Gaussian smearing of the Landaus fixed to frac x the tile's peak (the peak the fit is seeded from); frac = 0 is a
  // pure Landau, frac < 0 lets the width float (start m_gaussSigmaFraction x MPV). Default 0.20: at that width the
  // two-particle fraction of the multi-MIP fit matches the one implied by the counted hit rate (Au+Au, run 78894).
  void SetJointGaussSigmaFixed(float frac) { m_jointGaussFixed = frac; }
  void SetPeakSearchRange(float lo, float hi)
  {
    m_peakSearchLow = lo;
    m_peakSearchHigh = hi;
  }
  void SetPeakSmoothHalfWidth(float adc) { m_peakSmoothHalfWidthADC = adc; }
  void SetPeakMinSignificance(float sig) { m_peakMinSignificance = sig; }
  void SetTestMode(int nTestChannels, bool distributed = false)
  {
    m_testModeNChannels = nTestChannels;
    m_testModeDistributed = distributed;
  }

  // Ring check + retry (rreed1, 2026-11-05). Off by default: then the fitter behaves exactly as before.
  // After all channels are fitted, per channel m = sum over bins with A > 0.5 C of N(A) A / C (C = 1-MIP
  // mode), r = m / median of m over good fits of the same arm + ring. A gain change scales A and C together
  // and leaves r alone; a fit on the wrong feature moves r by a large factor. If r is outside [lo, hi], the
  // other valley-rise candidates are tried, the one whose predicted r is closest to 1 first; the first refit
  // that passes replaces the original.
  void SetRingCheck(bool use, float lo = 0.6, float hi = 1.6)
  {
    m_ringCheck = use;
    m_ringLo = lo;
    m_ringHi = hi;
  }
  void SetRingMaxCandidates(int n) { m_ringMaxCandidates = n; }
  // Text file "channel r0" per line: r is divided by r0 before the cut (tiles whose occupancy is always
  // different from their ring). Channels not in the file use r0 = 1.
  void SetRingBaselineFile(const std::string &f) { m_ringBaselineFile = f; }
  // false (default): an unresolved channel keeps its first fit (status unchanged, ring_flag 2).
  // true: it gets FIT_RING_OUTLIER, so it is not written as a good constant.
  void SetRingCheckRejectUnresolved(bool b) { m_ringRejectUnresolved = b; }

  // k fallback (rreed1, 2026-11-05; same method as template_check/mip_calib_auto.C). Off by default: then the
  // CDB file and the tree values are as before. For every channel without a good fit (status 0, mode > 0):
  // references = tiles at phi +-1 .. +-nside, same arm and ring (phi wraps), with a good fit and not ring-check
  // unresolved. k_j from equal counts: N_j(A > cut / k_j) = N_tile(A > cut), cut = `cut` ADC (`cutlow` if the
  // tile has < `mincounts` above `cut`). Constant = median_j(k_j C_j), error = half range over j.
  // No constant (0, bad) if: counts above `deadcut` < `deadfrac` x median of the references (dead), the
  // constant is below `minconst` ADC (MIP inside the noise), or there is no usable reference.
  void SetKFallback(bool use) { m_kFallback = use; }
  void SetKFallbackParams(double cut = 100, double cutlow = 60, double mincounts = 2000, int nside = 2,
                          double deadcut = 40, double deadfrac = 1e-3, double minconst = 5)
  {
    m_kfCut = cut;
    m_kfCutLow = cutlow;
    m_kfMinCounts = mincounts;
    m_kfNSide = nside;
    m_kfDeadCut = deadcut;
    m_kfDeadFrac = deadfrac;
    m_kfMinConst = minconst;
  }
  // Iterated cut for the k method: after the estimate at the fixed cut above, the cut is set to `frac` x the
  // tile's current estimate and the estimate redone, `niter` times, so the tile and its references are compared at
  // the same multiple of their own MIP (a fixed 100 ADC cut biases low-gain tiles high). An iteration without an
  // estimate, or with fewer than the minimum count (SetKFallbackParams mincounts) above the new cut, keeps the previous
  // one. frac <= 0: fixed cut only. Default 0.9.
  // edgeFrac: if more than this fraction of the tile's entries is above a new cut, the cut has reached the tile's
  // zero-suppression edge (a MIP close to the readout threshold), the comparison has no information left there, and
  // the tile keeps the estimate at the fixed cut (kf_rel_edge = the iteration where that happened). In the
  // iterations, a reference whose matching threshold is at its own edge is left out. <= 0: off.
  void SetKFallbackRelativeCut(double frac, int niter = 6, double edgeFrac = 0.9)
  {
    m_kfRelCut = frac;
    m_kfRelIter = niter;
    m_kfRelEdge = edgeFrac;
  }
  // Optional bad-channel payload (CDBTTree, tower key -> isNoCalib, isRecovered).
  // Written only with the k fallback on and a non-empty name.
  void SetBadChannelFileName(const std::string &f) { m_badChannelFileName = f; }

  // Optional bad tower map in the CaloTowerStatus format (domain SEPD_BadTowerMap): tower key -> status
  // (0 good, 1 dead, 2 hot, 3 cold) and SEPD_sigma (significance of the tile's hit count against its ring). Off
  // (no map) with an empty name, the default. Made from the same spectra as the constants, after the fit:
  //   hits = entries above mipFrac x the tile's own MIP (its constant; the ring median constant if it has none),
  //          so a low-gain tile is not cold just because of its gain
  //   dead:  no spectrum, no entries, or the k fallback dead test (counts above the dead cut of
  //          SetKFallbackParams < deadfrac x the ring median), also when the k fallback is off
  //   ring mean and RMS of the hits over the tiles of the same arm and ring between 0.1 and 5 x the ring median
  //   significance = (hits - mean) / RMS; hot above +zcut; cold below -zcut or below coldFrac x mean
  void SetBadTowerMapFileName(const std::string &f) { m_badTowerMapFileName = f; }
  void SetBadTowerMapParams(double mipFrac = 0.5, double zcut = 5, double coldFrac = 0.1)
  {
    m_btmMipFrac = mipFrac;
    m_btmZCut = zcut;
    m_btmColdFrac = coldFrac;
  }
  // Existing map to compare with: the map is written only if the status of at least one tile differs from it.
  // "" (default): no comparison, always written. "CDB": the SEPD_BadTowerMap payload CDBInterface gives for the
  // global tag and timestamp set in recoConsts (none found: written). Otherwise a payload file.
  void SetBadTowerMapReference(const std::string &ref) { m_badTowerMapReference = ref; }

  void SetRunNumber(int run) { m_runNumber = run; }
  void SetMinCalibrationFraction(float frac) { m_minCalibFraction = frac; }
  void SetMinTotalEntries(int entries) { m_minTotalEntries = entries; }

  void FitAllChannels();
  bool GenerateCDBFile();  // false if a payload file was not written correctly
  void GenerateFitOverlayPlots();
  void GenerateQASummaryPDF();

 private:
  bool FitHistogramMultiStage(TH1 *hist, int channel, double &mpv, double &mpv_error,
                              double &landau_sigma, double &gauss_sigma,
                              double &chi2_ndf, int &status,
                              double &background_slope, double &signal_frac);

  double FindHistogramPeak(TH1 *hist, double min_adc, double &peak_width);
  bool ClassifyPeak(double peak_pos) const;
  void WriteFitConfig();
  void DetermineFitRange(TH1 *hist, double peak_pos, bool is_mip,
                         double &fit_lo, double &fit_hi);
  void EstimateLandauParameters(double peak_pos, bool is_mip,
                                double &mpv_guess, double &sigma_guess);

  // one channel: peak search + fit, results into the per-channel arrays (no tree fill)
  void FitOneChannel(int ich, TH1 *hist);
  void RingCheckAndRetry();
  double RingMetric(TH1 *hist, double C);
  bool IsGoodFit(int ich) const;
  void KFallback();
  void BadTowerMap();              // needs the constants (m_calib_value): after GenerateCDBFile
  bool GenerateBadTowerMapFile();  // false if the map was requested but not made or not written correctly
  void WriteBadTowerMapTree();

  bool ValidateFitResults(double mpv, double landau_sigma);

  std::string m_inputFileName = "sepd_mip_histograms.root";
  std::string m_outputFileName = "sepd_mip_fitresults.root";
  std::string m_cdbFileName = "sepd_calib.root";

  int m_runNumber = 0;
  float m_minCalibFraction = 0.70;
  bool m_qaPass = false;
  int m_minTotalEntries = 5000;

  TFile *m_inputFile = nullptr;
  TFile *m_outputFile = nullptr;
  TTree *m_fitResultsTree = nullptr;  // Per-channel fit parameters

  static constexpr int m_nChannels = 744;

  double m_mpv[744]{};
  double m_mpv_error[744]{};
  double m_landau_sigma[744]{};
  double m_landau_sigma_error[744]{};
  double m_gauss_sigma[744]{};
  double m_gauss_sigma_error[744]{};
  double m_chi2_ndf[744]{};
  int m_fit_status[744]{};
  double m_background_slope[744]{};
  double m_signal_fraction[744]{};
  int m_calib_source[744]{};
  double m_calib_value[744]{};

  // Arrays for diagnostic tracking
  double m_peak_positions[744]{};  // Measured peak positions from FindHistogramPeak()
  double m_formula_sigma[744]{};   // Estimated sigma from formula (0.15 * peak_pos)
  double m_fit_lo[744]{};
  double m_fit_hi[744]{};
  double m_peak_mode[744]{};
  int m_joint_code[744]{};
  int m_joint_used[744]{};
  double m_joint_occupancy[744]{};
  double m_joint_amp_signal[744]{};
  double m_joint_amp_background[744]{};

  // ring check
  bool m_ringCheck = false;
  float m_ringLo = 0.6;
  float m_ringHi = 1.6;
  int m_ringMaxCandidates = 4;
  std::string m_ringBaselineFile;
  bool m_ringRejectUnresolved = false;
  int m_currentChannel = -1;
  double m_peak_override_pos[744]{};  // > 0: FindHistogramPeak returns this for the channel
  double m_peak_override_width[744]{};
  double m_ring_r0[744]{};       // baseline (1 if none)
  double m_ring_r[744]{};        // final r / r0 (-1 if not computed)
  double m_ring_r_first[744]{};  // first fit r / r0
  int m_ring_flag[744]{};
  int m_ring_ncand[744]{};      // number of valley-rise candidates
  int m_ring_cand_used[744]{};  // index of candidate in the final fit (0 = original)
  double m_first_mode[744]{};   // 1-MIP mode of the first fit
  double m_first_peak[744]{};   // peak position of the first fit
  int m_first_status[744]{};
  int m_fitOk[744]{};          // FitOneChannel succeeded
  std::vector<TH1 *> m_hists;  // input histograms by channel (owned by m_inputFile)

  // k fallback
  bool m_kFallback = false;
  double m_kfCut = 100;
  double m_kfCutLow = 60;
  double m_kfMinCounts = 2000;
  int m_kfNSide = 2;
  double m_kfDeadCut = 40;
  double m_kfDeadFrac = 1e-3;
  double m_kfMinConst = 5;
  double m_kfRelCut = 0.9;  // iterated cut, fraction of the tile's own estimate; <= 0: fixed cut
  int m_kfRelIter = 6;
  double m_kfRelEdge = 0.9;  // zero-suppression edge: fraction of the tile's entries above the cut; <= 0: off
  std::string m_badChannelFileName;
  int m_kf_code[744]{};      // KFallbackCode
  double m_kf_const[744]{};  // median k C over references (also for good fits, cross-check); -1 if none
  double m_kf_err[744]{};    // half range; -1 if < 2 references
  double m_kf_cut[744]{};    // cut used [ADC]; -1 if none
  int m_kf_nref[744]{};      // references with a finite k
  int m_kf_rel_edge[744]{};  // iteration where the iterated cut reached the zero-suppression edge (0 = never)

  // bad tower map
  std::string m_badTowerMapFileName;
  std::string m_badTowerMapReference;
  double m_btmMipFrac = 0.5;
  double m_btmZCut = 5;
  double m_btmColdFrac = 0.1;
  bool m_btmDone = false;
  int m_btm_status[744]{};      // 0 good, 1 dead, 2 hot, 3 cold
  float m_btm_sigma[744]{};     // significance against the ring (0 if not computed)
  double m_btm_hits[744]{};     // entries above the cut; -1 if not computed
  double m_btm_cut[744]{};      // cut [ADC]; -1 if none
  int m_btm_ref_status[744]{};  // status in the reference map; -1 if no reference or key missing

  TH2F *h_mpv_map = nullptr;
  TH1F *h_mpv_distribution = nullptr;
  TH2F *h_width_map = nullptr;
  TH2F *h_chi2_map = nullptr;
  TH2F *h_status_map = nullptr;
  TH1F *h_fit_quality = nullptr;

  // Diagnostic histograms for fit quality validation
  TH1F *h_sigma_over_mpv = nullptr;        // Distribution of σ/MPV ratios
  TH2F *h_sigma_vs_mpv = nullptr;          // 2D plot: σ/MPV vs MPV
  TH2F *h_formula_vs_fit_sigma = nullptr;  // Compare estimated vs fitted σ
  TH1F *h_peak_centering = nullptr;        // (MPV - peak_pos) / σ distribution

  int m_minStatistics = 1000;       // Minimum entries required for fit
  float m_minADCThreshold = 40.0;   // Minimum ADC for peak finding
  float m_mipThreshold = 70.0;      // ADC threshold for MIP vs pedestal classification
  float m_darkCurrentLimit = 60.0;  // Absolute minimum for fit ranges and MPV (floor/clamp)

  float m_peakSearchLow = 40.0;
  float m_peakSearchHigh = 400.0;
  float m_peakSmoothHalfWidthADC = 10.0;
  float m_peakMinSignificance = 5.0;

  float m_fitRangeBelowMIP = 40.0;  // ADC below MPV for MIP peaks
  float m_fitRangeAboveMIP = 80.0;  // ADC above MPV for MIP peaks (reduced from 120 to exclude problematic Landau tail)
  float m_fitRangeBelowPed = 20.0;  // ADC below MPV for pedestal peaks
  float m_fitRangeAbovePed = 30.0;  // ADC above MPV for pedestal peaks

  float m_gaussSigmaFraction = 0.12;  // Gaussian sigma as fraction of MPV
  float m_jointFloorADC = 45.0;
  int m_jointMaxMip = 1;
  float m_jointHiFraction = 1.8;
  float m_jointLoFraction = 0.5;
  bool m_jointBackground = true;
  float m_jointGaussFixed = 0.20;  // Gaussian width / peak, fixed; < 0: free

  // Testing mode parameters
  int m_testModeNChannels = -1;          // -1 = all channels, >0 = test N channels only
  bool m_testModeDistributed = false;    // false = first N channels, true = evenly distributed
  std::vector<int> m_processedChannels;  // Channels actually processed (respects test mode)

  std::ofstream m_logFile;  // Diagnostic log file
};

#endif  // SEPDMIPFITTER_H
