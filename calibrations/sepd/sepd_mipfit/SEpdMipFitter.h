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

class RooRealVar;
class RooDataHist;
class RooLandau;
class RooGaussian;
class RooFFTConvPdf;
class RooFitResult;

enum FitStatus
{
  FIT_GOOD = 0,
  FIT_BOUNDARY_HIT = 1,
  FIT_EXTREME_RATIO = 2,        // Landau sigma/MPV ratio > 55%
  FIT_DARK_CURRENT = 3,         // MPV < dark current limit (unphysical region)
  FIT_FAILED = 4,
  FIT_LOW_STATISTICS = 5,
  FIT_FALLBACK_RECOVERY = 7     // Fallback fit used (manual review recommended)
};

class SEpdMipFitter : public SubsysReco
{
 public:
  SEpdMipFitter(const std::string &name = "SEpdMipFitter");
  ~SEpdMipFitter() override;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void SetInputFileName(const std::string &filename) { m_inputFileName = filename; }
  void SetOutputFileName(const std::string &filename) { m_outputFileName = filename; }
  void SetCDBFileName(const std::string &filename) { m_cdbFileName = filename; }
  void SetMinStatistics(int minstat) { m_minStatistics = minstat; }
  void SetChi2Cut(float chi2cut) { m_chi2Cut = chi2cut; }
  void SetUseMultiStageFitting(bool use) { m_useMultiStageFitting = use; }
  void SetJointFloorADC(float adc) { m_jointFloorADC = adc; }
  void SetJointMaxMip(int n) { m_jointMaxMip = n; }
  void SetJointHiFraction(float frac) { m_jointHiFraction = frac; }
  void SetJointLoFraction(float frac) { m_jointLoFraction = frac; }
  void SetJointBackground(bool use) { m_jointBackground = use; }
  void SetPeakSearchRange(float lo, float hi)
  {
    m_peakSearchLow = lo;
    m_peakSearchHigh = hi;
  }
  void SetPeakSmoothHalfWidth(float adc) { m_peakSmoothHalfWidthADC = adc; }
  void SetPeakMinSignificance(float sig) { m_peakMinSignificance = sig; }
  void SetSeedJointFromStage1(bool use) { m_seedJointFromStage1 = use; }
  void SetTestMode(int nTestChannels, bool distributed = false)
  {
    m_testModeNChannels = nTestChannels;
    m_testModeDistributed = distributed;
  }

  void SetRunNumber(int run) { m_runNumber = run; }
  void SetMinCalibrationFraction(float frac) { m_minCalibFraction = frac; }
  void SetMinTotalEntries(int entries) { m_minTotalEntries = entries; }

  void FitAllChannels();
  void GenerateCDBFile();
  void GenerateFitOverlayPlots();
  void GenerateQASummaryPDF();

 private:
  bool FitHistogramMultiStage(TH1 *hist, int channel, double &mpv, double &mpv_error,
                               double &landau_sigma, double &gauss_sigma,
                               double &chi2_ndf, int &status,
                               double &background_slope, double &signal_frac);

  bool FitHistogramSimple(TH1 *hist, int channel, double &mpv, double &mpv_error,
                          double &landau_sigma, double &gauss_sigma,
                          double &chi2_ndf, int &status);

  double FindHistogramPeak(TH1 *hist, double min_adc, double &peak_width);
  bool ClassifyPeak(double peak_pos);
  void WriteFitConfig();
  void DetermineFitRange(TH1 *hist, double peak_pos, bool is_mip,
                         double &fit_lo, double &fit_hi);
  void EstimateLandauParameters(double peak_pos, bool is_mip,
                                double &mpv_guess, double &sigma_guess);

  bool ValidateFitResults(double mpv, double landau_sigma);
  int AssessFitQuality(double mpv, double landau_sigma, double gauss_sigma,
                       double chi2_ndf, double peak_guess);

  std::string m_inputFileName = "sepd_mip_histograms.root";
  std::string m_outputFileName = "sepd_mip_fitresults.root";
  std::string m_cdbFileName = "sepd_nmip_calib.root";

  int m_runNumber = 0;
  float m_minCalibFraction = 0.70;
  bool m_qaPass = false;
  int m_minTotalEntries = 5000;

  TFile *m_inputFile = nullptr;
  TFile *m_outputFile = nullptr;
  TTree *m_fitResultsTree = nullptr;  // Per-channel fit parameters

  static const int m_nChannels = 744;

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
  double m_peak_positions[744]{};     // Measured peak positions from FindHistogramPeak()
  double m_formula_sigma[744]{};      // Estimated sigma from formula (0.15 * peak_pos)
  double m_fit_lo[744]{};
  double m_fit_hi[744]{};
  double m_peak_mode[744]{};
  int m_joint_code[744]{};
  int m_joint_used[744]{};
  double m_mode_s1[744]{};
  double m_joint_occupancy[744]{};
  double m_joint_amp_signal[744]{};
  double m_joint_amp_background[744]{};

  TH2F *h_mpv_map = nullptr;
  TH1F *h_mpv_distribution = nullptr;
  TH2F *h_width_map = nullptr;
  TH2F *h_chi2_map = nullptr;
  TH2F *h_status_map = nullptr;
  TH1F *h_fit_quality = nullptr;

  // Diagnostic histograms for fit quality validation
  TH1F *h_sigma_over_mpv = nullptr;       // Distribution of σ/MPV ratios
  TH2F *h_sigma_vs_mpv = nullptr;          // 2D plot: σ/MPV vs MPV
  TH2F *h_formula_vs_fit_sigma = nullptr;  // Compare estimated vs fitted σ
  TH1F *h_peak_centering = nullptr;        // (MPV - peak_pos) / σ distribution

  int m_minStatistics = 1000;         // Minimum entries required for fit
  float m_minADCThreshold = 40.0;     // Minimum ADC for peak finding
  float m_mipThreshold = 70.0;        // ADC threshold for MIP vs pedestal classification
  float m_darkCurrentLimit = 60.0;    // Absolute minimum for fit ranges and MPV (floor/clamp)
  float m_chi2Cut = 3.0;              // Chi2/NDF cut for good fit (values > 3 indicate poor fit)

  float m_peakSearchLow = 40.0;
  float m_peakSearchHigh = 400.0;
  float m_peakSmoothHalfWidthADC = 10.0;
  float m_peakMinSignificance = 5.0;
  bool m_seedJointFromStage1 = false;

  float m_fitRangeBelowMIP = 40.0;    // ADC below MPV for MIP peaks
  float m_fitRangeAboveMIP = 80.0;    // ADC above MPV for MIP peaks (reduced from 120 to exclude problematic Landau tail)
  float m_fitRangeBelowPed = 20.0;    // ADC below MPV for pedestal peaks
  float m_fitRangeAbovePed = 30.0;    // ADC above MPV for pedestal peaks

  float m_maxSigmaToMPVRatio = 0.5;   // Maximum allowed sigma/MPV ratio
  float m_minSigmaToMPVRatio = 0.01;  // Minimum allowed sigma/MPV ratio
  float m_maxMPVError = 0.2;          // Maximum MPV error as fraction of MPV
  float m_maxSigmaError = 0.3;        // Maximum sigma error as fraction of sigma

  int m_roofitBins = 10000;           // Number of bins for FFT convolution
  float m_roofitBufferFraction = 0.25; // Buffer fraction for FFT
  float m_gaussSigmaFraction = 0.12;  // Gaussian sigma as fraction of MPV
  bool m_useMultiStageFitting = false; // Enable Stage 2 (exponential background) - default false
  float m_jointFloorADC = 45.0;
  int m_jointMaxMip = 1;
  float m_jointHiFraction = 1.8;
  float m_jointLoFraction = 0.5;
  bool m_jointBackground = true;

  // Testing mode parameters
  int m_testModeNChannels = -1;        // -1 = all channels, >0 = test N channels only
  bool m_testModeDistributed = false;  // false = first N channels, true = evenly distributed
  std::vector<int> m_processedChannels;  // Channels actually processed (respects test mode)

  std::ofstream m_logFile;            // Diagnostic log file
};

#endif  // SEPDMIPFITTER_H
