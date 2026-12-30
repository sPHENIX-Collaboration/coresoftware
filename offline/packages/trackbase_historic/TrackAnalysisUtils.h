#ifndef TRACKBASEHISTORIC_TRACKANALYSISUTILS_H
#define TRACKBASEHISTORIC_TRACKANALYSISUTILS_H

#include <trackbase/TrkrDefs.h>
#include <Acts/Definitions/Algebra.hpp>

#include <tpc/TpcClusterMover.h>
#include <tpc/TpcClusterZCrossingCorrection.h>
#include <tpc/TpcGlobalPositionWrapper.h>

#include <limits>
#include <utility>
#include <vector>

class SvtxTrack;
class TrackSeed;
class ActsGeometry;
class TrkrClusterContainer;
class GlobalVertex;
class Vertex;
namespace TrackAnalysisUtils
{

  struct TrackFitResiduals
  {
    std::map<TrkrDefs::cluskey, Acts::Vector2> local_residuals;
    std::map<TrkrDefs::cluskey, Acts::Vector3> global_residuals;
  };

  /// Returns DCA as .first and uncertainty on DCA as .second
  using DCA = std::pair<float, float>;
  using DCAPair = std::pair<DCA, DCA>;

  DCAPair get_dca(SvtxTrack* track, Acts::Vector3& vertex);
  DCAPair get_dca(SvtxTrack* track, GlobalVertex* vertex);

  /// Track errors as used by PHActsIterativeVertexFinder, needed to remove a
  /// track from its vertex fit. Must match the IVF setTrackCovarianceScale,
  /// setTrackMSTerm, setFixNonPDCovariance and setNonPDEigenvalueFloor
  /// settings; the defaults are the IVF defaults
  struct VertexFitTrackModel
  {
    double cov_scale = 1.;        //< every track sigma multiplied by cov_scale
    double ms_d0 = 0.;            //< added to the d0 sigma in quadrature as ms_d0 / pT, cm*GeV
    double ms_z0 = 0.;            //< added to the z0 sigma in quadrature as ms_z0 / pT, cm*GeV
    bool fix_nonpd_cov = false;   //< repair covariances that are not positive definite as the IVF does
    double nonpd_floor = 1e-6;    //< correlation eigenvalue floor of that repair
  };

  /// a vertex position and covariance (cm) after removing tracks from the fit
  struct VertexEstimate
  {
    Acts::Vector3 position = Acts::Vector3::Constant(std::numeric_limits<double>::quiet_NaN());
    Acts::ActsSquareMatrix<3> covariance = Acts::ActsSquareMatrix<3>::Constant(std::numeric_limits<double>::quiet_NaN());
    unsigned int nremoved = 0;  //< tracks removed, i.e. found in the vertex track list
    bool valid = false;         //< false if the removal failed, see remove_tracks_from_vertex
  };

  /// 3x3 position covariance (cm^2) of the track at its PCA as used by the
  /// vertex fit: the stored covariance with the model's scale and MS terms,
  /// in the convention of the stored covariance (ActsTransformations), where
  /// the perigee d0 lies along the dca_xy direction and z0 along
  /// (-cos(phi) cos(theta), -sin(phi) cos(theta), sin(theta)). Without the
  /// fix_nonpd_cov repair, which leaves the d0 and z0 variances unchanged but
  /// can change their correlation
  Acts::ActsSquareMatrix<3> get_vertex_fit_track_covariance(const SvtxTrack* track,
                                                            const VertexFitTrackModel& model = {});

  /// Remove tracks from a vertex fit, e.g. all daughters of a decay candidate,
  /// to get the vertex they did not bias. Linearized removal, each track
  /// treated as a straight line at its stored PCA position:
  ///   C' = (C^-1 - sum W_i)^-1,  V' = C' (C^-1 V - sum W_i x_i)
  /// with W_i = J^T C_b^-1 J the weight of track i in the vertex fit: C_b its
  /// (d0, z0) covariance as used by the IVF (bound covariance with the scale
  /// and MS terms, repaired as by the IVF if fix_nonpd_cov is set) and J the derivative of (d0, z0)
  /// with respect to the vertex position (dz0/dV has length 1/sin(theta)),
  /// as in Acts::HelicalTrackLinearizer. Only tracks in the vertex track list
  /// are removed, the others did not take part in the fit and are skipped, so
  /// passing no fitted track returns the vertex itself with nremoved = 0. The
  /// result is not valid if the vertex is unconstrained without the tracks
  /// (less than 1e-4 of the vertex information left in some direction, e.g.
  /// one track left and no beam spot constraint), or a removed track has a
  /// covariance the IVF would not use (no state at pathlength 0, not finite,
  /// or not positive definite and not repaired: with setFixNonPDCovariance
  /// in the IVF, set fix_nonpd_cov, or such tracks make the removal fail).
  /// Valid for vertices from PHActsIterativeVertexFinder only, whose stored
  /// covariance is the fit covariance (not for PHSimpleVertexFinder).
  /// Unreliable when only one or two fitted tracks remain
  VertexEstimate remove_tracks_from_vertex(const Vertex* vertex,
                                           const std::vector<const SvtxTrack*>& tracks,
                                           const VertexFitTrackModel& model = {});

  /// DCA of the track to its vertex with the track removed from the vertex
  /// fit (see remove_tracks_from_vertex), same convention as get_dca, the
  /// uncertainty includes the covariance of the new vertex. For a track not in
  /// the vertex fit this is the DCA to the vertex itself. NaN if the removal
  /// failed
  DCAPair get_unbiased_dca(const SvtxTrack* track, const Vertex* vertex,
                           const VertexFitTrackModel& model = {});
  Acts::RotationMatrix3 rotationMatrixToLocal(const Acts::Vector3& mom);
  std::vector<TrkrDefs::cluskey> get_cluster_keys(const SvtxTrack* track);
  std::vector<TrkrDefs::cluskey> get_cluster_keys(const TrackSeed* seed);
  // returns cluster counts for a track, in order mvtx, intt, tpc, tpot
  std::tuple<int, int, int, int> get_cluster_counts(const SvtxTrack* track);
  int get_cluster_count(const TrackSeed* seed, const TrkrDefs::TrkrId& trkrid);
  float calc_dedx_calib(SvtxTrack* track, TrkrClusterContainer* cluster_map,
                        ActsGeometry* tgeometry,
                        // this is the thickness from R1[0],R1[1],R2[2], and R4[3]. You need
                        // to pass these from the geometry object, which keeps the dependencies
                        // of this helper class minimal. This will also help us catch any changes
                        // when/if the tpc geometry changes in the future. This is to get us going
                        const float thickness_per_region[4]);
  float calc_dedx(TrackSeed* tpcseed, TrkrClusterContainer* clustermap, ActsGeometry* tgeometry,
                  const float thickness_per_region[4]);
  TrackFitResiduals
  get_residuals(SvtxTrack* track, TrkrClusterContainer* clustermap,
                PHCompositeNode* topNode);

};  // namespace TrackAnalysisUtils

#endif
