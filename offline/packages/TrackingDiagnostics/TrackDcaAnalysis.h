#ifndef TRACKINGDIAGNOSTICS_TRACKDCAANALYSIS_H
#define TRACKINGDIAGNOSTICS_TRACKDCAANALYSIS_H

/*!
 * \file TrackDcaAnalysis.h
 * \brief Writes the DCA of each selected track to its associated vertex, in xy and z, to a TTree,
 *        and the vertices of each event to a second TTree
 */

#include <fun4all/SubsysReco.h>

#include <string>

class PHCompositeNode;
class SvtxTrack;
class SvtxTrackMap;
class SvtxVertex;
class SvtxVertexMap;
class TrackSeed;
class TrackSeedContainer;
class TFile;
class TTree;

class TrackDcaAnalysis : public SubsysReco
{
 public:
  explicit TrackDcaAnalysis(const std::string &name = "TrackDcaAnalysis");
  ~TrackDcaAnalysis() override = default;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  //! input node names
  void set_track_map_name(const std::string &name) { m_track_map_name = name; }
  void set_vertex_map_name(const std::string &name) { m_vertex_map_name = name; }

  //! output file
  void set_output_file(const std::string &name) { m_output_file = name; }

  //! track cuts
  void set_min_mvtx_clusters(unsigned int n) { m_min_mvtx = n; }  // require >= n
  void set_min_intt_clusters(unsigned int n) { m_min_intt = n; }  // require >= n
  void set_min_tpc_clusters(unsigned int n) { m_min_tpc = n; }    // require > n
  void set_max_quality(float q) { m_max_quality = q; }            // require < q

  //! unbiased DCA: the track errors the vertex fit used, so the track's
  //! contribution can be removed from the vertex correctly. These must match
  //! PHActsIterativeVertexFinder::setTrackCovarianceScale and setTrackMSTerm
  //! (b in cm*GeV) of the IVF that made the vertices; the defaults match the
  //! IVF defaults. They are used for the track removal and for the biased
  //! uncertainties dca_*_bias_err (track minus vertex covariance in the fit
  //! model); dca_*_err and dca_*_unb_err keep the stored track covariance
  void set_ivf_track_covariance_scale(double scale) { m_ivf_cov_scale = scale; }
  void set_ivf_track_ms_term(double bD0, double bZ0)
  {
    m_ivf_ms_d0 = bD0;
    m_ivf_ms_z0 = bZ0;
  }
  //! must match PHActsIterativeVertexFinder::setFixNonPDCovariance and
  //! setNonPDEigenvalueFloor: with the IVF repair on, the removal repairs the
  //! track covariances the same way; without, tracks with a covariance that
  //! is not positive definite get no unbiased DCA (vtx_in_fit = -1)
  void set_ivf_fix_nonpd_covariance(bool set = true, double floor = 1e-6)
  {
    m_ivf_fix_nonpd_cov = set;
    m_ivf_nonpd_floor = floor;
  }

 private:
  TrackSeed *get_silicon_seed(SvtxTrack *track) const;
  TrackSeed *get_tpc_seed(SvtxTrack *track) const;
  // fill the unbiased DCA members for this track and vertex
  void unbiased_dca(SvtxTrack *track, const SvtxVertex *vertex);

  std::string m_track_map_name{"SvtxTrackMap"};
  std::string m_vertex_map_name{"SvtxVertexMap"};
  std::string m_output_file{"TrackDcaAnalysis.root"};

  unsigned int m_min_mvtx{3};
  unsigned int m_min_intt{2};
  unsigned int m_min_tpc{30};
  float m_max_quality{5.0};

  double m_ivf_cov_scale{1.};
  double m_ivf_ms_d0{0.};
  double m_ivf_ms_z0{0.};
  bool m_ivf_fix_nonpd_cov{false};
  double m_ivf_nonpd_floor{1e-6};

  SvtxTrackMap *m_track_map{nullptr};
  SvtxVertexMap *m_vertex_map{nullptr};
  TrackSeedContainer *m_silicon_seeds{nullptr};
  TrackSeedContainer *m_tpc_seeds{nullptr};

  TFile *m_file{nullptr};
  TTree *m_tree{nullptr};
  TTree *m_vertex_tree{nullptr};

  // tree variables
  float m_dca_xy{0};
  float m_dca_z{0};
  float m_dca_xy_err{0};
  float m_dca_z_err{0};
  float m_quality{0};
  float m_p{0};
  float m_pt{0};
  float m_eta{0};
  float m_phi{0};
  int m_nmvtx{0};
  int m_nintt{0};
  int m_ntpc{0};
  int m_vtx_ntracks{0};  // number of tracks associated with the vertex
  int m_crossing{0};     // track beam crossing

  // DCA to the vertex refitted without this track (linearized removal of the
  // track's weight from the vertex fit, valid for PHActsIterativeVertexFinder
  // vertices, whose covariance is the fit covariance)
  float m_dca_xy_unb{0};
  float m_dca_z_unb{0};
  float m_dca_xy_unb_err{0};
  float m_dca_z_unb_err{0};
  // uncertainty of the biased DCA for a track that was in the vertex fit: the
  // track and vertex are correlated, so sqrt(sigma_trk^2 - sigma_vtx^2).
  // For tracks not in the fit, same as dca_xy_err / dca_z_err (sum)
  float m_dca_xy_bias_err{0};
  float m_dca_z_bias_err{0};
  int m_vtx_in_fit{0};  // 1: track was in the vertex fit and was removed, 0: not in the fit (dca already unbiased), -1: removal failed

  // vertex tree variables, one entry per vertex
  float m_vx{0};
  float m_vy{0};
  float m_vz{0};
  int m_vertex_crossing{0};
  int m_vertex_ntracks{0};  // number of tracks associated with the vertex
  unsigned int m_vertex_id{0};
  int m_nvertices{0};  // number of vertices in the event
};

#endif  // TRACKINGDIAGNOSTICS_TRACKDCAANALYSIS_H
