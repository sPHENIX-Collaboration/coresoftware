#ifndef KSHORTRECONSTRUCTION_H
#define KSHORTRECONSTRUCTION_H

#include <fun4all/SubsysReco.h>

#include <trackbase/ActsTrackingGeometry.h>

#include <g4eval/SvtxEvalStack.h>
#include <g4eval/SvtxTrackEval.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>

#include <Eigen/Dense>

class TFile;
class TH1;
class TNtuple;

class ActsGeometry;
class PHCompositeNode;
class SvtxTrack;
class SvtxTrackMap;
class SvtxVertex;
class SvtxVertexMap;
class TrackSeedContainer;

class KshortReconstruction : public SubsysReco
{
 public:
  KshortReconstruction(const std::string& name = "KshortReconstruction");
  virtual ~KshortReconstruction() = default;

  int InitRun(PHCompositeNode* topNode) override;
  int process_event(PHCompositeNode* topNode) override;
  int End(PHCompositeNode* /*topNode*/) override;

  void setPtCut(double ptcut) { invariant_pt_cut = ptcut; }
  void setTrackPtCut(double ptcut) { track_pt_cut = ptcut; }
  void setTrackQualityCut(double cut) { _qual_cut = cut; }
  void setPairDCACut(double cut) { pair_dca_cut = cut; }
  void setTrackDCACut(double cut) { track_dca_cut = cut; }
  void setRequireMVTX(bool set) { _require_mvtx = set; }
  void setDecayMass1(float decayMassSet) { decaymass1 = decayMassSet; }  //(muons decaymass = 0.1057) (pions = 0.13957) (electron = 0.000511)
  void setDecayMass2(float decayMassSet) { decaymass2 = decayMassSet; }  //(muons decaymass = 0.1057) (pions = 0.13957) (electron = 0.000511)
  //  void setDecayMass(float decayMassSet) { decaymass = decayMassSet; }  //(muons decaymass = 0.1057) (pions = 0.13957) (electron = 0.000511)
  void set_output_file(const std::string& outputfile) { filepath = outputfile; }
  void set_input_trackmap_nodename(const std::string& inputfile) { m_input_trackMap_node_name = inputfile; }
  void save_tracks(bool save = true) { m_save_tracks = save; }

  //Truth matching code
  void truthMatch(bool match = true) { m_truth_match = match; }
  void setMotherID(const std::string &id = "K_S0") { m_mother_name = id; m_used_string = true; }
  void setMotherID(int id = 310) { m_mother_id = id; m_used_string = false; }

  //! vertex map node to use (default SvtxVertexMap)
  void setVertexMapName(const std::string& name) { m_vertex_map_name = name; }

  //! Use the vertex with the decay tracks removed from the vertex fit
  //! (TrackAnalysisUtils::remove_tracks_from_vertex), so that the vertex is
  //! not biased by them. Only valid for PHActsIterativeVertexFinder vertices.
  //! The single-track DCA cuts use the vertex without that track; the pair
  //! ntuple (vertex, path length, both DCAs) uses the vertex without both
  //! tracks, and gets a vertex_unbiased column: the number of tracks removed
  //! (0 if neither was in the fit), -1 if the removal failed and the
  //! original vertex was used, or -2 if track 1 has no vertex (the fallback
  //! vertex (0, 0, z1) is used for the path length and both DCAs)
  void setUnbiasedVertex(bool set = true) { m_unbiased_vertex = set; }
  //! must match PHActsIterativeVertexFinder::setTrackCovarianceScale
  void setIVFTrackCovarianceScale(double scale) { m_ivf_cov_scale = scale; }
  //! must match PHActsIterativeVertexFinder::setTrackMSTerm (cm*GeV)
  void setIVFTrackMSTerm(double bD0, double bZ0)
  {
    m_ivf_ms_d0 = bD0;
    m_ivf_ms_z0 = bZ0;
  }
  //! must match PHActsIterativeVertexFinder::setFixNonPDCovariance and
  //! setNonPDEigenvalueFloor: with the IVF repair on, the removal repairs the
  //! track covariances the same way; without, tracks with a covariance that
  //! is not positive definite make the removal fail (vertex_unbiased = -1)
  void setIVFFixNonPDCovariance(bool set = true, double floor = 1e-6)
  {
    m_ivf_fix_nonpd_cov = set;
    m_ivf_nonpd_floor = floor;
  }

 private:
  void fillNtp(SvtxTrack* track1, SvtxTrack* track2, float mass1, float mass2, Acts::Vector3 dcavals1, Acts::Vector3 dcavals2, Acts::Vector3 pca_rel1, Acts::Vector3 pca_rel2, double pair_dca, double invariantMass, double invariantPt, float invariantPhi, float rapidity, float pseudorapidity, Eigen::Vector3d projected_pos1, Eigen::Vector3d projected_pos2, Eigen::Vector3d projected_mom1, Eigen::Vector3d projected_mom2, Acts::Vector3 pca_rel1_proj, Acts::Vector3 pca_rel2_proj, double pair_dca_proj,unsigned int track1_silicon_cluster_size, unsigned int track2_silicon_cluster_size, unsigned int track1_mvtx_cluster_size, unsigned int track1_mvtx_state_size, unsigned int track1_intt_cluster_size, unsigned int track1_intt_state_size, unsigned int track2_mvtx_cluster_size, unsigned int track2_mvtx_state_size, unsigned int track2_intt_cluster_size, unsigned int track2_intt_state_size, int runNumber, int eventNumber);

  //  void fillNtp(SvtxTrack* track1, SvtxTrack* track2, Acts::Vector3 dcavals1, Acts::Vector3 dcavals2, Acts::Vector3 pca_rel1, Acts::Vector3 pca_rel2, double pair_dca, double invariantMass, double invariantPt, float invariantPhi, float rapidity, float pseudorapidity, Eigen::Vector3d projected_pos1, Eigen::Vector3d projected_pos2, Eigen::Vector3d projected_mom1, Eigen::Vector3d projected_mom2, Acts::Vector3 pca_rel1_proj, Acts::Vector3 pca_rel2_proj, double pair_dca_proj,unsigned int track1_silicon_cluster_size, unsigned int track2_silicon_cluster_size, unsigned int track1_mvtx_cluster_size, unsigned int track1_mvtx_state_size, unsigned int track1_intt_cluster_size, unsigned int track1_intt_state_size, unsigned int track2_mvtx_cluster_size, unsigned int track2_mvtx_state_size, unsigned int track2_intt_cluster_size, unsigned int track2_intt_state_size, int runNumber, int eventNumber);

  void fillHistogram(Eigen::Vector3d mom1, Eigen::Vector3d mom2, TH1* massreco, double& invariantMass, double& invariantPt, float& invariantPhi, float& rapidity, float& pseudorapidity, float& decaymassa, float& decaymassb);
  
  //  void fillHistogram(Eigen::Vector3d mom1, Eigen::Vector3d mom2, TH1* massreco, double& invariantMass, double& invariantPt, float& invariantPhi, float& rapidity, float& pseudorapidity);

  // void findPcaTwoTracks(SvtxTrack *track1, SvtxTrack *track2, Acts::Vector3& pca1, Acts::Vector3& pca2, double& dca);
  void findPcaTwoTracks(const Acts::Vector3& pos1, const Acts::Vector3& pos2, Acts::Vector3 mom1, Acts::Vector3 mom2, Acts::Vector3& pca1, Acts::Vector3& pca2, double& dca) const;

  int getNodes(PHCompositeNode* topNode);

  Acts::Vector3 calculateDca(SvtxTrack* track, const Acts::Vector3& momentum, const Acts::Vector3& position);
  //! dca xy, dca z and phi of the straight track through position to the point vertex
  static Acts::Vector3 dcaToPoint(const Acts::Vector3& momentum, const Acts::Vector3& position, const Acts::Vector3& vertex);
  //! position of the vertex with the tracks removed from its fit (see
  //! setUnbiasedVertex), status = number of tracks removed, or -1 if the
  //! removal failed and the original vertex position is returned
  Acts::Vector3 unbiasedVertexPosition(const SvtxVertex* vertex, const std::vector<const SvtxTrack*>& tracks, int& status);

  bool projectTrackToCylinder(SvtxTrack* track, double Radius, Eigen::Vector3d& pos, Eigen::Vector3d& mom);
  bool projectTrackToPoint(SvtxTrack* track, Eigen::Vector3d PCA, Eigen::Vector3d& pos, Eigen::Vector3d& mom);

  Acts::Vector3 getVertex(SvtxTrack* track);
  static std::vector<unsigned int> getTrackStates(SvtxTrack *track);
  
  TNtuple* ntp_reco_info {nullptr};
  ActsGeometry* _tGeometry {nullptr};
  SvtxTrackMap* m_svtxTrackMap {nullptr};
  SvtxVertexMap* m_vertexMap {nullptr};
  TrackSeedContainer* m_silseedMap {nullptr};
  TrackSeedContainer* m_tpcseedMap {nullptr};
  
  std::string filepath {""};
  float decaymass1 = 0.13957;  // pion decay mass
  float decaymass2 = 0.13957;  // pion decay mass

  //float decaymass {0.13957};  // pion decay mass
  bool _require_mvtx {true};
  double _qual_cut {1000.0};
  double pair_dca_cut {0.05};  // kshort relative cut 500 microns
  double track_dca_cut {0.01};
  double invariant_pt_cut {0.1};
  double track_pt_cut {0.1};
  TFile* fout {nullptr};
  TH1* recomass {nullptr};

  bool m_save_tracks {false};
  SvtxTrackMap *m_output_trackMap {nullptr};
  std::string m_output_trackMap_node_name {"KshortReconstruction_SvtxTrackMap"};
  std::string m_input_trackMap_node_name {"SvtxTrackMap"};
  std::string m_vertex_map_name {"SvtxVertexMap"};

  //! unbiased vertex option
  bool m_unbiased_vertex {false};
  double m_ivf_cov_scale {1.};
  double m_ivf_ms_d0 {0.};
  double m_ivf_ms_z0 {0.};
  bool m_ivf_fix_nonpd_cov {false};
  double m_ivf_nonpd_floor {1e-6};
  unsigned long m_n_unbiased_track {0};
  unsigned long m_n_unbiased_track_failed {0};
  unsigned long m_n_unbiased_pair {0};
  unsigned long m_n_unbiased_pair_failed {0};
  unsigned long m_n_unbiased_pair_novertex {0};

  //Truth matching code
  bool m_truth_match {false};
  bool m_used_string {false};
  std::string m_mother_name {"K_S0"};
  int m_mother_id {310};

  PHG4Particle *truth_particle_1 {nullptr};
  PHG4Particle *truth_particle_2 {nullptr};
  int truth_mother_id_particle_1 {0};
  int truth_mother_id_particle_2 {0};

  PHG4TruthInfoContainer *m_truthinfo {nullptr};
  SvtxEvalStack *m_svtx_evalstack {nullptr};
  SvtxTrackEval *trackeval {nullptr};

  int getMotherPDG();
  PHG4Particle *getTruthTrack(SvtxTrack *thisTrack, PHCompositeNode *topNode);

};

#endif  // KSHORTRECONSTRUCTION_H
