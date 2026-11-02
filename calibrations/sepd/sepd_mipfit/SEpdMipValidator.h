#ifndef SEPDMIPVALIDATOR_H
#define SEPDMIPVALIDATOR_H

#include <fun4all/SubsysReco.h>

#include <string>

class PHCompositeNode;
class TFile;
class TH1F;
class TH2F;
class TowerInfoContainer;
class CDBTTree;
class CentralityInfo;
class Gl1Packet;

class SEpdMipValidator : public SubsysReco
{
 public:
  SEpdMipValidator(const std::string &name = "SEpdMipValidator");
  ~SEpdMipValidator() override;

  int Init(PHCompositeNode *topNode) override;
  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void SetOutputFileName(const std::string &filename) { m_outputFileName = filename; }
  void SetCalibFileName(const std::string &filename) { m_calibFileName = filename; }
  void SetTargetMipPeak(float target) { m_targetMipPeak = target; }
  void SetValidationTolerance(float tolerance) { m_validationTolerance = tolerance; }
  void SetTriggerSelection(int triggerBit);
  void SetCentralityRange(float min, float max);
  void SetRequireCentrality(bool require);

 private:
  bool LoadCalibration();
  float ApplyCalibration(int channel, float raw_adc);
  int GetRingFromTile(int tile_id) const;

  TowerInfoContainer *m_towerContainer = nullptr;

  static const int m_nChannels = 744;
  float m_calibConstants[744]{};
  bool m_calibLoaded = false;
  std::string m_calibFileName = "sepd_nmip_calib.root";

  TFile *m_outputFile = nullptr;
  std::string m_outputFileName = "sepd_validation.root";

  TH1F *h_raw_aggregate = nullptr;
  TH2F *h_raw_map = nullptr;

  TH1F *h_calib_aggregate = nullptr;
  TH2F *h_calib_map = nullptr;
  TH1F *h_calib_mean_per_channel = nullptr;

  TH2F *h_calibration_factors = nullptr;
  TH1F *h_residuals = nullptr;           // (mean - target) / target
  TH2F *h_residuals_map = nullptr;
  TH1F *h_channel_uniformity = nullptr;  // RMS / mean per channel
  TH2F *h_before_vs_after = nullptr;

  TH1F *h_outlier_channels = nullptr;

  // Per-tile histograms for ring validation plots
  TH1F *h_nmip_by_tile[744]{};

  float m_targetMipPeak = 1.0;        // Expected MIP peak after calibration
  float m_validationTolerance = 0.2;  // ±20% tolerance for validation

  bool m_requireTrigger = false;
  int m_triggerBit = -1;
  uint64_t m_triggerMask = 0;
  int m_triggeredEvents = 0;
  int m_skippedEvents = 0;

  bool m_requireCentrality = false;
  float m_centralityMin = 0.0;
  float m_centralityMax = 1.0;
  int m_centralityPassedEvents = 0;
  int m_centralityFailedEvents = 0;

  int m_eventCounter = 0;
  int m_nOutliers = 0;
};

#endif  // SEPDMIPVALIDATOR_H
