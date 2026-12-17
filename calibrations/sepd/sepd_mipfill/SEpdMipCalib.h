#ifndef SEPDMIPCALIB_H
#define SEPDMIPCALIB_H

#include <fun4all/SubsysReco.h>

#include <cstdint>
#include <string>
#include <vector>

class PHCompositeNode;
class TFile;
class TH1D;
class TH1F;
class TH2F;
class TowerInfoContainer;
class CentralityInfo;
class MbdOut;
class SEpdMipEventSelect;

class SEpdMipCalib : public SubsysReco
{
 public:
  explicit SEpdMipCalib(const std::string &name = "SEpdMipCalib");
  ~SEpdMipCalib() override;
  // owns the output TFile: no copies or moves
  SEpdMipCalib(const SEpdMipCalib &) = delete;
  SEpdMipCalib &operator=(const SEpdMipCalib &) = delete;
  SEpdMipCalib(SEpdMipCalib &&) = delete;
  SEpdMipCalib &operator=(SEpdMipCalib &&) = delete;

  int Init(PHCompositeNode *topNode) override;
  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void SetOutputFileName(const std::string &filename) { m_outputFileName = filename; }
  void SetMinEnergyCut(float emin) { m_minEnergyCut = emin; }
  void SetMaxEnergyCut(float emax) { m_maxEnergyCut = emax; }
  void SetHistogramBins(int nbins) { m_nBins = nbins; }
  void SetHistogramRange(float min, float max)
  {
    m_histMin = min;
    m_histMax = max;
  }
  void SetRequireVertex(bool require) { m_requireVertex = require; }
  void SetVertexZCut(float zcut) { m_vertexZCut = zcut; }
  void SetTriggerSelection(int triggerBit);
  void SetTriggerSelection(const std::vector<int> &triggerBits);
  void SetCentralityRange(float min, float max);  // percent (0-100)
  void SetRequireCentrality(bool require);
  void SetMbdTimingCut(float cut);
  void SetInputNodeName(const std::string &name) { m_inputNodeName = name; }
  // Selection module registered before the sEPD tower builder: its event counts and centile
  // histogram are written into the output file. Leave this module's own cuts off when it is used.
  void SetEventSelect(SEpdMipEventSelect *sel) { m_eventSelect = sel; }
  // free text stored as TNamed "info" in the output file (run, system, CDB tag, template, map, inputs)
  void SetInfo(const std::string &info) { m_info = info; }

 private:
  bool PassEventSelection(PHCompositeNode *topNode);
  bool GetTriggerVector(PHCompositeNode *topNode, uint64_t &triggerVector);

  TowerInfoContainer *m_towerContainer = nullptr;
  MbdOut *m_mbdOut = nullptr;
  SEpdMipEventSelect *m_eventSelect = nullptr;
  std::string m_info;

  TFile *m_outputFile = nullptr;
  std::string m_outputFileName = "sepd_mip_histograms.root";
  std::string m_inputNodeName = "TOWERS_SEPD";

  static const int m_nChannels = 744;
  TH1F *h_tile_adc[744]{};

  TH1F *h_mip_aggregate = nullptr;
  TH2F *h_energy_vs_channel = nullptr;
  TH2F *h_occupancy_map = nullptr;
  TH2F *h_energy_vs_centrality = nullptr;
  TH2F *h_energy_vs_centrality_all = nullptr;

  TH1F *h_vertex_z = nullptr;
  TH1F *h_nhits_per_event = nullptr;
  TH2F *h_hits_north_vs_south = nullptr;

  TH1F *h_trigger_bits = nullptr;

  TH1D *h_zs_accounting = nullptr;

  float m_minEnergyCut = -100.0;
  float m_maxEnergyCut = 10000.0;
  int m_nBins = 5100;
  float m_histMin = -100.0;
  float m_histMax = 5000.0;
  bool m_requireVertex = true;
  float m_vertexZCut = 30.0;

  bool m_requireTrigger = false;
  int m_triggerBit = -1;
  uint64_t m_triggerMask = 0;

  bool m_requireCentrality = false;
  float m_centralityMin = 0.0;
  float m_centralityMax = 80.0;
  int m_centralityPassedEvents = 0;
  int m_centralityFailedEvents = 0;

  bool m_requireMbdTiming = false;
  float m_mbdTimingCut = 2.5;
  int m_mbdTimingPassedEvents = 0;
  int m_mbdTimingFailedEvents = 0;

  int m_vertexPassedEvents = 0;
  int m_vertexFailedEvents = 0;

  int m_eventCounter = 0;
  int m_passedEventCounter = 0;
  int m_triggeredEvents = 0;
  int m_skippedEvents = 0;

  long long m_towersSeen = 0;
  long long m_towersFilled = 0;
  long long m_zsRejected = 0;
  long long m_notInstrRejected = 0;
};

#endif
