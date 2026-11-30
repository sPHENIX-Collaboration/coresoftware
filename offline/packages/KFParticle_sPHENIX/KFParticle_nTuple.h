#ifndef KFPARTICLESPHENIX_KFPARTICLENTUPLE_H
#define KFPARTICLESPHENIX_KFPARTICLENTUPLE_H

#include "KFParticle_Config.h"
#include "KFParticle_caloInfo.h"
#include "KFParticle_detectorInfo.h"
#include "KFParticle_triggerInfo.h"
#include "KFParticle_truthInfo.h"
#include "KFParticle_util.h"

#include <KFParticle.h>

#include <array>
#include <cstdint>  // fixed width integer types used for BCO counters
#include <limits>
#include <map>
#include <string>  // for string
#include <vector>

class PHCompositeNode;
class TTree;
class CentralityInfo;

class KFParticle_nTuple
{
 public:
  /// Constructor; binds the configuration only (the owner's instance is not constructed yet)
  explicit KFParticle_nTuple(const KFParticle_Config &config)
    : m_config(config)
    , m_detector(config)
    , m_truth(config)
    , m_calo(config)
  {
  }
  KFParticle_nTuple(const KFParticle_Config &&) = delete;  // the config must outlive this object, so no temporary

  /// Destructor
  virtual ~KFParticle_nTuple() = default;

  /// Initialises required branches based off the user selection (number of tracks, PV constraints etc ) and sets branch names if specified
  void initializeBranches(PHCompositeNode *topNode);

  /// Fills required information for your selection, also requests truth and detector information if needed
  void fillBranch(PHCompositeNode *topNode,
                  KFParticle motherParticle,
                  const KFParticle &vertex,
                  std::vector<KFParticle> daughters,
                  std::vector<KFParticle> intermediates);

  // pass event-level BCO values from KFParticle_sPHENIX
  void set_event_bcos(const int64_t this_bco, const int64_t last_bco)
  {
    m_event_bco = this_bco;
    m_last_event_bco = last_bco;
  }

  float calc_secondary_vertex_mass_noPID(std::vector<KFParticle> kfp_daughters) const;

  bool fillConditionMet() const;

 protected:
  // Called by KFParticle_sPHENIX once per event, before the candidates are filled
  void clearEventCache() { m_siSeedMultiplicityByCrossing.clear(); }

 private:
  const KFParticle_Config &m_config;

  bool isTrackEMCalmatch{true};  // all daughters matched to an EMCal cluster (fillConditionMet)

  KFParticle_detectorInfo m_detector;
  KFParticle_truthInfo m_truth;
  KFParticle_caloInfo m_calo;
  KFParticle_triggerInfo m_trigger;

  // This fills a reduced output meant for the ML momentum calibration
  // It contains mother mass/pT/eta/phi/PID, daughter pT/pTErr/eta/phi/charge/PID/covariance and runNumber only
  void initializeMomentumCalibrationBranches(const std::string &mother_name);
  void fillMomentumCalibrationBranch(PHCompositeNode *topNode,
                                     KFParticle &motherParticle,
                                     KFParticle *daughterArray);

  // Distance of the mother, daughters and intermediates to every primary vertex in the event
  void allPVInfo(PHCompositeNode *topNode,
                 const KFParticle &motherParticle,
                 const std::vector<KFParticle> &daughters,
                 const std::vector<KFParticle> &intermediates);
  void clearAllPVInfo();

  // Sizes every per-track buffer (here and in truth/detector/calo info) once, before any branch is booked
  void resizePerTrackBuffers();
  // Sizes every per-intermediate buffer once, before any branch is booked
  void resizePerIntermediateBuffers();

  // Event-level counts and jT, used only by the nTuple
  void getTracksFromBC(PHCompositeNode *topNode, const int &bunch_crossing, int &nTracks, int &nPVs) const;
  int getTracksFromVertex(PHCompositeNode *topNode, const KFParticle &vertex) const;
  static int getNchargedSiSeedMultiplicity(PHCompositeNode *topNode, const int &bunch_crossing, const KFParticle_Config::NodeName &siliconSeedNode);
  static float calculateJT(const KFParticle &mother, const KFParticle &daughter);

  TTree *m_tree{nullptr};

  float m_calculated_mother_mass{-1};
  float m_calculated_mother_mass_err{-1};
  float m_calculated_mother_decaytime{-1};
  float m_calculated_mother_decaytime_err{-1};
  float m_calculated_mother_decaylength{-1};
  float m_calculated_mother_decaylength_err{-1};
  float m_calculated_mother_decaylength_xy{-1};
  float m_calculated_mother_decaylength_xy_err{-1};
  float m_calculated_mother_dira{-1};
  float m_calculated_mother_dira_xy{-1};
  float m_calculated_mother_fdchi2{-1};
  float m_calculated_mother_PV_dca{-1};
  float m_calculated_mother_PV_dca_xy{-1};
  float m_calculated_mother_PV_dca_sig{-1};
  float m_calculated_mother_PV_dca_err{-1};
  float m_calculated_mother_x{-1};
  float m_calculated_mother_y{-1};
  float m_calculated_mother_z{-1};
  float m_calculated_mother_px{-1};
  float m_calculated_mother_py{-1};
  float m_calculated_mother_pz{-1};
  float m_calculated_mother_pe{-1};
  float m_calculated_mother_p{-1};
  float m_calculated_mother_p_err{-1};
  float m_calculated_mother_pt{-1};
  float m_calculated_mother_pt_err{-1};
  char m_calculated_mother_q{-1};
  float m_calculated_mother_eta{-1};
  float m_calculated_mother_rapidity{-1};
  float m_calculated_mother_theta{-1};
  float m_calculated_mother_phi{-1};
  float m_calculated_mother_v{-1};
  float m_calculated_mother_chi2{-1};
  int m_calculated_mother_ndof{-1};
  int m_calculated_mother_pdgID{-1};
  float m_calculated_mother_cov[21]{0};

  std::vector<float> m_calculated_intermediate_mass;
  std::vector<float> m_calculated_intermediate_mass_err;
  std::vector<float> m_calculated_intermediate_decaytime;
  std::vector<float> m_calculated_intermediate_decaytime_err;
  std::vector<float> m_calculated_intermediate_decaylength;
  std::vector<float> m_calculated_intermediate_decaylength_err;
  std::vector<float> m_calculated_intermediate_decaylength_xy;
  std::vector<float> m_calculated_intermediate_decaylength_xy_err;
  std::vector<float> m_calculated_intermediate_dira;
  std::vector<float> m_calculated_intermediate_fdchi2;
  std::vector<float> m_calculated_intermediate_PV_dca;
  std::vector<float> m_calculated_intermediate_PV_dca_xy;
  std::vector<float> m_calculated_intermediate_PV_dca_sig;
  std::vector<float> m_calculated_intermediate_PV_dca_err;
  std::vector<float> m_calculated_intermediate_x;
  std::vector<float> m_calculated_intermediate_y;
  std::vector<float> m_calculated_intermediate_z;
  std::vector<float> m_calculated_intermediate_px;
  std::vector<float> m_calculated_intermediate_py;
  std::vector<float> m_calculated_intermediate_pz;
  std::vector<float> m_calculated_intermediate_pe;
  std::vector<float> m_calculated_intermediate_p;
  std::vector<float> m_calculated_intermediate_p_err;
  std::vector<float> m_calculated_intermediate_pt;
  std::vector<float> m_calculated_intermediate_pt_err;
  std::vector<char> m_calculated_intermediate_q;
  std::vector<float> m_calculated_intermediate_eta;
  std::vector<float> m_calculated_intermediate_rapidity;
  std::vector<float> m_calculated_intermediate_theta;
  std::vector<float> m_calculated_intermediate_phi;
  std::vector<float> m_calculated_intermediate_v;
  std::vector<float> m_calculated_intermediate_chi2;
  std::vector<int> m_calculated_intermediate_ndof;
  std::vector<int> m_calculated_intermediate_pdgID;
  std::vector<std::array<float, 21>> m_calculated_intermediate_cov;

  std::vector<float> m_calculated_daughter_mass;
  std::vector<float> m_calculated_daughter_PV_dca;
  std::vector<float> m_calculated_daughter_PV_dca_err;
  std::vector<float> m_calculated_daughter_PV_dca_sig;
  std::vector<float> m_calculated_daughter_PV_dca_xy;
  std::vector<float> m_calculated_daughter_PV_dca_xy_sig;
  std::vector<float> m_calculated_daughter_x;
  std::vector<float> m_calculated_daughter_y;
  std::vector<float> m_calculated_daughter_z;
  std::vector<float> m_calculated_daughter_px;
  std::vector<float> m_calculated_daughter_py;
  std::vector<float> m_calculated_daughter_pz;
  std::vector<float> m_calculated_daughter_pe;
  std::vector<float> m_calculated_daughter_p;
  std::vector<float> m_calculated_daughter_p_err;
  std::vector<float> m_calculated_daughter_pt;
  std::vector<float> m_calculated_daughter_pt_err;
  std::vector<float> m_calculated_daughter_jt;
  std::vector<char> m_calculated_daughter_q;
  std::vector<int> m_calculated_daughter_bunch_crossing;
  std::vector<float> m_calculated_daughter_eta;
  std::vector<float> m_calculated_daughter_rapidity;
  std::vector<float> m_calculated_daughter_theta;
  std::vector<float> m_calculated_daughter_phi;
  std::vector<float> m_calculated_daughter_chi2;
  std::vector<int> m_calculated_daughter_ndof;
  std::vector<int> m_calculated_daughter_trid;
  std::vector<int> m_calculated_daughter_pdgID;
  std::vector<std::array<float, 21>> m_calculated_daughter_cov;
  std::vector<float> m_calculated_daughter_dedx;
  // float m_calculated_daughter_expected_dedx_pion[maxTracks] {0};
  // float m_calculated_daughter_expected_dedx_kaon[maxTracks] {0};
  // float m_calculated_daughter_expected_dedx_proton[maxTracks] {0};
  std::vector<float> m_daughter_dca;
  std::vector<float> m_daughter_dca_xy;
  std::vector<float> m_daughter_dca_sig;
  std::vector<float> m_daughter_dca_sig_xy;

  float m_calculated_vertex_x{-1};
  float m_calculated_vertex_y{-1};
  float m_calculated_vertex_z{-1};
  float m_calculated_vertex_v{-1};
  float m_calculated_vertex_chi2{-1};
  unsigned int m_calculated_vertex_ndof{std::numeric_limits<unsigned int>::max()};
  int m_calculated_vertex_ID{-1};
  float m_calculated_vertex_cov[6]{0};
  float m_centrality_mbd{-1};
  CentralityInfo *m_CentInfo{nullptr};

  float m_sv_mass{-1};

  int m_nPVs{-1};
  int m_multiplicity{-1};
  int m_ncharged_siseed_multiplicity{-1};
  std::map<int, int> m_siSeedMultiplicityByCrossing;  // this event's count per bunch crossing (clearEventCache)
  int m_nTracksOfVertex{-1};

  int m_runNumber{-1};
  int m_evtNumber{-1};
  int64_t m_bco{-1};
  uint64_t m_event_bco{0};       // current event BCO
  uint64_t m_last_event_bco{0};  // only keeping this, BCO for the last event

  std::vector<float> allPV_x;
  std::vector<float> allPV_y;
  std::vector<float> allPV_z;
  std::vector<float> allPV_mother_PV_DCA;
  std::vector<float> allPV_mother_PV_DCA_StdDev;
  std::vector<std::vector<float>> allPV_daughter_PV_DCA;
  std::vector<std::vector<float>> allPV_daughter_PV_DCA_StdDev;
  std::vector<std::vector<float>> allPV_intermediates_PV_DCA;
  std::vector<std::vector<float>> allPV_intermediates_PV_DCA_StdDev;
};

#endif
