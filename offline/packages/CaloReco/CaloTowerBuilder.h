// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef CALORECO_CALOTOWERBUILDER_H
#define CALORECO_CALOTOWERBUILDER_H

#include "CaloTowerDefs.h"
#include "CaloWaveformProcessing.h"

#include <cdbobjects/CDBTTree.h>  // for CDBTTree

#include <fun4all/SubsysReco.h>

#include <limits>
#include <array>
#include <map>
#include <string>

class CaloWaveformProcessing;
class PHCompositeNode;
class TowerInfoContainer;
class TowerInfoContainerv3;

class CaloTowerBuilder : public SubsysReco
{
 public:
  explicit CaloTowerBuilder(const std::string &name = "CaloTowerBuilder");
  ~CaloTowerBuilder() override;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;

  void CreateNodeTree(PHCompositeNode *topNode);

  int process_data(PHCompositeNode *topNode, std::vector<std::vector<float>> &waveforms);

  void set_detector_type(CaloTowerDefs::DetectorSystem dettype)
  {
    m_dettype = dettype;
    return;
  }

  void set_builder_type(CaloTowerDefs::BuilderType buildertype)
  {
    m_buildertype = buildertype;
    return;
  }

  void set_dataflag(bool flag)
  {
    m_isdata = flag;
    return;
  }

  void set_processing_type(CaloWaveformProcessing::process processingtype)
  {
    _processingtype = processingtype;
  }

  void set_softwarezerosuppression(bool usezerosuppression, int softwarezerosuppression)
  {
    m_nsoftwarezerosuppression = softwarezerosuppression;
    m_bdosoftwarezerosuppression = usezerosuppression;
  }

  void set_inputNodePrefix(const std::string &name)
  {
    m_inputNodePrefix = name;
    return;
  }

  void set_outputNodePrefix(const std::string &name)
  {
    m_outputNodePrefix = name;
    return;
  }

  void set_timeFitLim(float low, float high)
  {
    m_setTimeLim = true;
    m_timeLim_low = low;
    m_timeLim_high = high;
    return;
  }

  void set_ihcalSwapFix(bool doswap)
  {
    m_doihcalswap = doswap;
  }

  void set_bitFlipRecovery(bool dobitfliprecovery)
  {
    m_dobitfliprecovery = dobitfliprecovery;
  }

  // Functional fit options: 0 = PowerLawExp, 1 = PowerLawDoubleExp
  void set_funcfit_type(int type)
  {
    m_funcfit_type = type;
  }

  void set_powerlaw_params(double power, double decay)
  {
    m_powerlaw_power = power;
    m_powerlaw_decay = decay;
  }

  void set_doubleexp_params(double power, double peaktime1, double peaktime2, double ratio)
  {
    m_doubleexp_power = power;
    m_doubleexp_peaktime1 = peaktime1;
    m_doubleexp_peaktime2 = peaktime2;
    m_doubleexp_ratio = ratio;
  }

  // FermiExp only: fixed decay time per channel (for the ZDC the tower index, e.g. the SMD strips), saturated pulses keep tau free
  void set_fixed_tau(const std::map<int, double> &fixtau)
  {
    m_fixtau = fixtau;
  }

  // FermiExp only: read the fixed decay time per channel from the CDB in InitRun (double field "tau" per tower index,
  // channels not in the payload keep tau free). For the ZDC (SMD strips). A map given with set_fixed_tau takes precedence.
  void set_fixed_tau_from_cdb(bool use, const std::string &domain = "ZDC_SMD_TAU")
  {
    m_fixtau_cdb = use;
    m_fixtau_domain = domain;
  }

  // same, from a local payload file instead of the CDB (for tests)
  void set_fixed_tau_url(const std::string &url)
  {
    m_fixtau_url = url;
    m_fixtau_cdb = true;
  }

  // ZDC, FUNCFIT: pile-up (early pulse) check, see CaloWaveformFitting::set_pileup_check. The flag is stored in the isBadChi2 status bit
  // (CaloTowerStatus does not run on the ZDC, so that bit is otherwise unused there).
  void set_pileup_check(float minheight, float frac = 0.05, float floor = 20, int mode = 0)
  {
    m_pileup_minheight = minheight;
    m_pileup_frac = frac;
    m_pileup_floor = floor;
    m_pileup_mode = mode;
  }

  void set_tbt_softwarezerosuppression(const std::string &url)
  {
    m_zsURL = url;
    m_dotbtszs = true;
    return;
  }

  void set_zs_fieldname(const std::string &fieldname)
  {
    m_zs_fieldname = fieldname;
    return;
  }

  CaloWaveformProcessing *get_WaveformProcessing() { return WaveformProcessing; }

 private:
  int process_sim();
  bool skipChannel(int ich, int pid);
  static bool isSZS(float time, float chi2);
  CaloWaveformProcessing *WaveformProcessing{nullptr};
  TowerInfoContainer *m_CaloInfoContainer{nullptr};      //! Calo info
  TowerInfoContainer *m_CalowaveformContainer{nullptr};  // waveform from simulation
  CDBTTree *cdbttree{nullptr};
  CDBTTree *cdbttree_sepd_map{nullptr};
  CDBTTree *cdbttree_tbt_zs{nullptr};

  // sEPD packet 9001, channels 0-31 (north sector 7): before this run the
  // uninstrumented input is ch 1 (Run 24 cabling), from this run on it is ch 14
  // like every other 32-channel group
  static constexpr int m_sepd_first_run25{66000};
  int m_runnumber{0};

  // IHCal channel swaps: for these tower pairs (same ieta, adjacent iphi) the
  // readout channel labelled with one tower actually reads the other tower.
  // (Established with cosmics MIP spectra of the 2024-2026
  // cosmics runs). The map of tower index -> index to read from is filled in InitRun 
  // and applied when filling the TowerInfoContainer.

  bool m_doihcalswap{true};
  static constexpr std::array<std::array<int, 3>, 5> m_ihcal_swap_pairs{{
      {10, 18, 19}, {10, 60, 61}, {10, 62, 63}, {13, 60, 61}, {13, 62, 63}}};  // {ieta, iphi_a, iphi_b}
  std::map<int, int> m_ihcal_swap_map;

  bool m_isdata{true};
  bool m_bdosoftwarezerosuppression{false};
  bool m_dotbtszs{false};
  int m_packet_low{std::numeric_limits<int>::min()};
  int m_packet_high{std::numeric_limits<int>::min()};
  int m_nchannels{192};
  int m_nzerosuppsamples{2};
  int m_nsoftwarezerosuppression{40};
  CaloTowerDefs::DetectorSystem m_dettype{CaloTowerDefs::CEMC};
  CaloTowerDefs::BuilderType m_buildertype{CaloTowerDefs::kPRDFTowerv1};
  CaloWaveformProcessing::process _processingtype{CaloWaveformProcessing::NONE};
  std::string m_detector{"CEMC"};
  std::string m_inputNodePrefix{"WAVEFORM_"};
  std::string m_outputNodePrefix{"TOWERS_"};
  std::string TowerNodeName;
  bool m_setTimeLim{false};
  float m_timeLim_low{-3.0};
  float m_timeLim_high{4.0};
  bool m_dobitfliprecovery{false};

  int m_saturation{16383};
  std::string calibdir;
  std::string m_fieldname;
  std::string m_calibName;
  std::string m_directURL;
  std::string m_zsURL;
  std::string m_zs_fieldname{"zs_threshold"};

  // Functional fit parameters
  int m_funcfit_type{1};  // 0 = PowerLawExp, 1 = PowerLawDoubleExp
  double m_powerlaw_power{4.0};
  double m_powerlaw_decay{1.5};
  double m_doubleexp_power{2.0};
  double m_doubleexp_peaktime1{5.0};
  double m_doubleexp_peaktime2{5.0};
  double m_doubleexp_ratio{0.3};
  std::map<int, double> m_fixtau;
  bool m_fixtau_cdb{false};
  std::string m_fixtau_domain{"ZDC_SMD_TAU"};
  std::string m_fixtau_url;
  float m_pileup_minheight{0};
  float m_pileup_frac{0.05};
  float m_pileup_floor{20};
  int m_pileup_mode{0};
};

#endif  // CALORECO_CALOTOWERBUILDER_H
