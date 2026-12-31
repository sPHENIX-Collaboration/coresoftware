// first, before TrackAnalysisUtils.h: that pulls in
// <trackbase_historic/ActsTransformations.h> through <tpc/TpcClusterMover.h>,
// which during a build is the installed copy, and its include guard would
// then hide the declarations added in this package's copy
#include "ActsTransformations.h"

#include "TrackAnalysisUtils.h"

#include "SvtxTrack.h"
#include "SvtxTrackState.h"
#include "TrackSeed.h"

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/Vertex.h>

#include <trackbase/ActsGeometry.h>
#include <trackbase/TpcDefs.h>
#include <trackbase/TrkrCluster.h>
#include <trackbase/TrkrClusterContainer.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

#include <Acts/Definitions/Units.hpp>

#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>

#include <cmath>
#include <set>

namespace TrackAnalysisUtils
{

  float calc_dedx(TrackSeed* tpcseed,
                  TrkrClusterContainer* clustermap,
                  ActsGeometry* tgeometry,
                  const float thickness_per_region[4])
  {
    if (!tpcseed)
      {
	return std::numeric_limits<float>::quiet_NaN();
      }
    
    const float seed_dedx = tpcseed->get_dedx();
  
    if(std::isfinite(seed_dedx) && seed_dedx>0)
      {
	return seed_dedx;
      }
    
    std::vector<TrkrDefs::cluskey> clusterKeys;
    clusterKeys.insert(clusterKeys.end(), tpcseed->begin_cluster_keys(),
                       tpcseed->end_cluster_keys());

    std::vector<float> dedxlist;
    for (unsigned long cluster_key : clusterKeys)
    {
      auto detid = TrkrDefs::getTrkrId(cluster_key);
      if (detid != TrkrDefs::TrkrId::tpcId)
      {
        continue;  // the micromegas clusters are added to the TPC seeds
      }
      unsigned int layer_local = TrkrDefs::getLayer(cluster_key);
      TrkrCluster* cluster = clustermap->findCluster(cluster_key);
      float adc = cluster->getAdc();
      float thick = 0;
      if (layer_local < 23)
      {
        if (layer_local % 2 == 0)
        {
          thick = thickness_per_region[1];
        }
        else
        {
          thick = thickness_per_region[0];
        }
      }
      else if (layer_local < 39)
      {
        thick = thickness_per_region[2];
      }
      else
      {
        thick = thickness_per_region[3];
      }
      auto cglob = tgeometry->getGlobalPosition(cluster_key, cluster);
      float r = std::sqrt(cglob(0) * cglob(0) + cglob(1) * cglob(1));
      float alpha = (r * r) / (2 * r * std::abs(1.0 / tpcseed->get_qOverR()));
      float beta = std::atan(tpcseed->get_slope());
      float alphacorr = std::cos(alpha);
      if (alphacorr < 0 || alphacorr > 4)
      {
        alphacorr = 4;
      }
      float betacorr = std::cos(beta);
      if (betacorr < 0 || betacorr > 4)
      {
        betacorr = 4;
      }
      adc /= thick;
      adc *= alphacorr;
      adc *= betacorr;
      dedxlist.push_back(adc);
      sort(dedxlist.begin(), dedxlist.end());
    }
    int trunc_min = 0;
    if (dedxlist.empty())
    {
      return std::numeric_limits<float>::quiet_NaN();
    }
    int trunc_max = (int) dedxlist.size() * 0.7;
    float sumdedx = 0;
    int ndedx = 0;
    for (int j = trunc_min; j <= trunc_max; j++)
    {
      sumdedx += dedxlist.at(j);
      ndedx++;
    }
    sumdedx /= ndedx;
    return sumdedx;
  }

  float calc_dedx_calib(SvtxTrack* track,
                        TrkrClusterContainer* cluster_map,
                        ActsGeometry* tgeometry,
                        const float thickness_per_region[4])
  {
    auto clusterKeys = get_cluster_keys(track->get_tpc_seed());

    std::vector<float> dedxlist;
    for (unsigned long cluster_key : clusterKeys)
    {
      unsigned int layer_local = TrkrDefs::getLayer(cluster_key);
      if (TrkrDefs::getTrkrId(cluster_key) != TrkrDefs::TrkrId::tpcId)
      {
        continue;
      }
      TrkrCluster* cluster = cluster_map->findCluster(cluster_key);
      Acts::Vector3 cglob;
      cglob = tgeometry->getGlobalPosition(cluster_key, cluster);

      int csegment = 0;
      float thickness = 0;
      if (layer_local >= 7 + 32)
      {
        csegment = 2;
        thickness = thickness_per_region[3];
      }
      else if (layer_local >= 7 + 16)
      {
        csegment = 1;
        thickness = thickness_per_region[2];
      }
      if (csegment == 0)
      {
        if (layer_local % 2 == 0)
        {
          thickness = thickness_per_region[1];
        }
        else
        {
          thickness = thickness_per_region[0];
        }
      }
      float adc = cluster->getAdc();

      float r = std::sqrt(cglob(0) * cglob(0) + cglob(1) * cglob(1));
      auto* tpcseed = track->get_tpc_seed();
      float alpha = (r * r) / (2 * r * std::abs(1.0 / tpcseed->get_qOverR()));
      float beta = std::atan(tpcseed->get_slope());
      float alphacorr = std::cos(alpha);
      if (alphacorr < 0 || alphacorr > 4)
      {
        alphacorr = 4;
      }
      float betacorr = std::cos(beta);
      if (betacorr < 0 || betacorr > 4)
      {
        betacorr = 4;
      }
      if (track->get_crossing() < SHRT_MAX)
      {
        double z_crossing_corrected =
          TpcClusterZCrossingCorrection::correctZ(cglob.z(),
          TpcDefs::getSide(cluster_key), track->get_crossing());

        double maxz = tgeometry->get_max_driftlength() + tgeometry->get_CM_halfwidth();
        adc /= (1 - ((maxz - abs(z_crossing_corrected)) * 0.50 / maxz));
      }
      adc /= thickness;
      adc *= alphacorr;
      adc *= betacorr;
      dedxlist.push_back(adc);
      sort(dedxlist.begin(), dedxlist.end());
    }
    int trunc_min = 0;
    int trunc_max = (int) dedxlist.size() * 0.7;
    float sumdedx = 0;
    int ndedx = 0;
    for (int j = trunc_min; j <= trunc_max; j++)
    {
      sumdedx += dedxlist.at(j);
      ndedx++;
    }
    sumdedx /= ndedx;
    return sumdedx;
  }

  TrackAnalysisUtils::DCAPair get_dca(SvtxTrack* track,
                                      GlobalVertex* vertex)
  {
    Acts::Vector3 vpos(vertex->get_x(),
                       vertex->get_y(),
                       vertex->get_z());
    Acts::Vector3 mom(track->get_px(),
                      track->get_py(),
                      track->get_pz());
    auto dca = get_dca(track, vpos);
    auto rot = rotationMatrixToLocal(mom);
    Acts::RotationMatrix3 rot_T = rot.transpose();

    Acts::ActsSquareMatrix<3> posCov;
    Acts::ActsSquareMatrix<3> vertexCov;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
      {
        posCov(i, j) = track->get_error(i, j);
        vertexCov(i, j) = vertex->get_error(i, j);
      }
    }

    Acts::ActsSquareMatrix<3> rotCov = rot * (posCov + vertexCov) * rot_T;
    dca.first.second = sqrt(rotCov(0, 0));
    dca.second.second = sqrt(rotCov(2, 2));

    return dca;
  }

  TrackAnalysisUtils::DCAPair get_dca(SvtxTrack* track,
                                      Acts::Vector3& vertex)
  {
    TrackAnalysisUtils::DCAPair pair;
    if (!track)
    {
      std::cout << "You passed a nullptr, can't calculate DCA" << std::endl;
      return pair;
    }

    Acts::Vector3 pos(track->get_x(),
                      track->get_y(),
                      track->get_z());
    Acts::Vector3 mom(track->get_px(),
                      track->get_py(),
                      track->get_pz());

    pos -= vertex;

    Acts::ActsSquareMatrix<3> posCov;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
      {
        posCov(i, j) = track->get_error(i, j);
      }
    }

    auto rot = rotationMatrixToLocal(mom);
    Acts::RotationMatrix3 rot_T = rot.transpose();

    Acts::Vector3 pos_R = rot * pos;
    Acts::ActsSquareMatrix<3> rotCov = rot * posCov * rot_T;
    //! First pair is DCA_xy +/- DCA_xy_err
    pair.first.first = pos_R(0);
    pair.first.second = sqrt(rotCov(0, 0));

    //! Second pair is DCA_z +/- DCA_z_err
    pair.second.first = pos_R(2);
    pair.second.second = sqrt(rotCov(2, 2));

    return pair;
  }
  namespace
  {
    // the (d0, z0) covariance (cm^2) that PHActsIterativeVertexFinder::
    // processCrossing gives the vertex fit for this track: its bound
    // covariance at pathlength 0 with the IVF's scale and MS terms, and, if
    // that is not positive definite, the IVF's repair (setFixNonPDCovariance,
    // the same ActsTransformations code). Returns false for a track the IVF
    // skips: no state, a non finite covariance, or one that is not positive
    // definite and not repaired
    bool ivf_track_d0z0_covariance(const SvtxTrack* track, const VertexFitTrackModel& model,
                                   Eigen::Matrix2d& cov2)
    {
      const SvtxTrackState* state = track->get_state(0.0);
      if (!state)
      {
        return false;
      }
      const ActsTransformations transformer;
      Acts::BoundSquareMatrix cov = transformer.rotateSvtxTrackCovToActs(state, track->get_charge());
      cov *= model.cov_scale * model.cov_scale;
      const double pt = std::hypot(state->get_px(), state->get_py());
      if (pt > 0)
      {
        const double bD0 = model.ms_d0 * Acts::UnitConstants::cm / pt;
        const double bZ0 = model.ms_z0 * Acts::UnitConstants::cm / pt;
        cov(Acts::eBoundLoc0, Acts::eBoundLoc0) += bD0 * bD0;
        cov(Acts::eBoundLoc1, Acts::eBoundLoc1) += bZ0 * bZ0;
      }
      if (!cov.allFinite())
      {
        return false;
      }
      if (cov.llt().info() != Eigen::Success)
      {
        if (!model.fix_nonpd_cov ||
            !transformer.repairBoundCovariance(transformer.boundCorrelationEigen(cov), model.nonpd_floor, cov))
        {
          return false;
        }
      }
      constexpr double cm2 = Acts::UnitConstants::cm * Acts::UnitConstants::cm;
      cov2 = cov.topLeftCorner<2, 2>() / cm2;
      return true;
    }
  }  // namespace

  Acts::ActsSquareMatrix<3> get_vertex_fit_track_covariance(const SvtxTrack* track,
                                                            const VertexFitTrackModel& model)
  {
    Acts::ActsSquareMatrix<3> cov;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
      {
        cov(i, j) = track->get_error(i, j);
      }
    }
    cov *= model.cov_scale * model.cov_scale;

    // MS terms as in PHActsIterativeVertexFinder, which adds them to the
    // bound loc0 (d0) and loc1 (z0) variances. The stored covariance maps
    // loc0 to the dca_xy direction and loc1 to the theta direction
    // (ActsTransformations::rotateSvtxTrackCovToActs), so the terms are added
    // along those directions
    const Acts::Vector3 mom(track->get_px(), track->get_py(), track->get_pz());
    const double p = mom.norm();
    const double pt = std::hypot(mom.x(), mom.y());
    if (pt > 0)
    {
      const Acts::Vector3 ud0 = rotationMatrixToLocal(mom).row(0).transpose();
      const Acts::Vector3 uz0 = (mom / p).cross(ud0).normalized();
      const double msD0 = model.ms_d0 / pt;
      const double msZ0 = model.ms_z0 / pt;
      cov += msD0 * msD0 * ud0 * ud0.transpose() + msZ0 * msZ0 * uz0 * uz0.transpose();
    }
    return cov;
  }

  VertexEstimate remove_tracks_from_vertex(const Vertex* vertex,
                                           const std::vector<const SvtxTrack*>& tracks,
                                           const VertexFitTrackModel& model)
  {
    using Matrix3 = Acts::ActsSquareMatrix<3>;
    using Matrix23 = Eigen::Matrix<double, 2, 3>;

    VertexEstimate out;
    if (!vertex)
    {
      return out;
    }

    const Acts::Vector3 vpos(vertex->get_x(), vertex->get_y(), vertex->get_z());
    Matrix3 vertexCov;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
      {
        vertexCov(i, j) = vertex->get_error(i, j);
      }
    }

    // sum of the weights W_i and of W_i x_i of the tracks to remove, each
    // track removed once even if it is passed more than once
    Matrix3 weightSum = Matrix3::Zero();
    Acts::Vector3 weightPosSum = Acts::Vector3::Zero();
    std::set<unsigned int> removed;
    for (const auto* track : tracks)
    {
      // a track not in the vertex track list did not take part in the fit
      // (e.g. attached afterwards by setAssignUnusedTracks)
      if (!track || vertex->find_track(track->get_id()) == vertex->end_tracks() || !removed.insert(track->get_id()).second)
      {
        continue;
      }

      // the track constrains the vertex only in the two directions
      // transverse to its momentum: u1 is the dca_xy (d0) direction, u2 the
      // theta direction, along which the stored covariance holds z0
      const Acts::Vector3 pos(track->get_x(), track->get_y(), track->get_z());
      const Acts::Vector3 mom(track->get_px(), track->get_py(), track->get_pz());
      const double p = mom.norm();
      const double pt = std::hypot(mom.x(), mom.y());
      if (!(p > 0) || !(pt > 0))
      {
        return out;
      }
      // the (d0, z0) covariance the IVF uses
      Eigen::Matrix2d trackCov2;
      if (!ivf_track_d0z0_covariance(track, model, trackCov2))
      {
        return out;
      }
      const Acts::Vector3 u1 = rotationMatrixToLocal(mom).row(0).transpose();
      const Acts::Vector3 u2 = (mom / p).cross(u1).normalized();
      Matrix23 proj;
      proj.row(0) = u1.transpose();
      proj.row(1) = u2.transpose();

      const Eigen::LLT<Eigen::Matrix2d> trackLLT(trackCov2);
      if (trackLLT.info() != Eigen::Success)
      {
        return out;
      }
      // derivative of (d0, z0) with respect to the vertex position, as in
      // Acts::HelicalTrackLinearizer: d0 moves with u1, z0 with u2 / sin(theta)
      Matrix23 jac = proj;
      jac.row(1) /= pt / p;
      const Matrix3 weight = jac.transpose() * trackLLT.solve(Eigen::Matrix2d::Identity()) * jac;
      weightSum += weight;
      weightPosSum += weight * pos;
    }
    out.nremoved = removed.size();

    if (removed.empty())
    {
      out.position = vpos;
      out.covariance = vertexCov;
      out.valid = vpos.allFinite() && vertexCov.allFinite();
      return out;
    }

    const Eigen::LLT<Matrix3> vertexLLT(vertexCov);
    if (vertexLLT.info() != Eigen::Success)
    {
      return out;
    }
    const Matrix3 vertexInfo = vertexLLT.solve(Matrix3::Identity());
    const Matrix3 newInfo = vertexInfo - weightSum;

    // fraction of the vertex information left in each direction (the
    // generalized eigenvalues of the new and the original information). An
    // unconstrained direction has exactly 0, but rounding of the stored
    // (float) covariances can leave a small positive value, so require a
    // fraction well above that
    constexpr double minInfoFraction = 1e-4;
    const Eigen::GeneralizedSelfAdjointEigenSolver<Matrix3> infoFraction(newInfo, vertexInfo, Eigen::EigenvaluesOnly);
    if (infoFraction.info() != Eigen::Success || !(infoFraction.eigenvalues().minCoeff() > minInfoFraction))
    {
      // the vertex is not constrained without these tracks
      return out;
    }
    const Eigen::LLT<Matrix3> newLLT(newInfo);
    if (newLLT.info() != Eigen::Success)
    {
      return out;
    }
    const Matrix3 newCov = newLLT.solve(Matrix3::Identity());
    const Acts::Vector3 newPos = newCov * (vertexInfo * vpos - weightPosSum);
    if (!newPos.allFinite() || !newCov.allFinite())
    {
      return out;
    }

    out.position = newPos;
    out.covariance = newCov;
    out.valid = true;
    return out;
  }

  DCAPair get_unbiased_dca(const SvtxTrack* track, const Vertex* vertex,
                           const VertexFitTrackModel& model)
  {
    const float nan = std::numeric_limits<float>::quiet_NaN();
    DCAPair pair{{nan, nan}, {nan, nan}};
    if (!track)
    {
      return pair;
    }

    const auto estimate = remove_tracks_from_vertex(vertex, {track}, model);
    if (!estimate.valid)
    {
      return pair;
    }

    const Acts::Vector3 pos(track->get_x(), track->get_y(), track->get_z());
    const Acts::Vector3 mom(track->get_px(), track->get_py(), track->get_pz());
    Acts::ActsSquareMatrix<3> trackCov;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
      {
        trackCov(i, j) = track->get_error(i, j);
      }
    }

    const auto rot = rotationMatrixToLocal(mom);
    const Acts::Vector3 dloc = rot * (pos - estimate.position);
    const Acts::ActsSquareMatrix<3> cov = rot * (trackCov + estimate.covariance) * rot.transpose();
    pair.first = {dloc(0), std::sqrt(cov(0, 0))};
    pair.second = {dloc(2), std::sqrt(cov(2, 2))};
    return pair;
  }

  Acts::RotationMatrix3 rotationMatrixToLocal(const Acts::Vector3& mom)
  {
    Acts::Vector3 r = mom.cross(Acts::Vector3(0., 0., 1.));
    float phi = atan2(r(1), r(0));
    phi *= -1;
    Acts::RotationMatrix3 rot;

    rot(0, 0) = std::cos(phi);
    rot(0, 1) = -std::sin(phi);
    rot(0, 2) = 0;
    rot(1, 0) = std::sin(phi);
    rot(1, 1) = std::cos(phi);
    rot(1, 2) = 0;
    rot(2, 0) = 0;
    rot(2, 1) = 0;
    rot(2, 2) = 1;
    return rot;
  }
  std::vector<TrkrDefs::cluskey> get_cluster_keys(const TrackSeed* seed)
  {
    std::vector<TrkrDefs::cluskey> out;

    if (seed)
    {
      std::copy(seed->begin_cluster_keys(), seed->end_cluster_keys(), std::back_inserter(out));
    }

    return out;
  }
  std::tuple<int, int, int, int> get_cluster_counts(const SvtxTrack* track)
  {
    std::tuple<int, int, int, int> counts(0, 0, 0, 0);
    for (const auto& key : get_cluster_keys(track))
    {
      auto trkrid = TrkrDefs::getTrkrId(key);
      switch (trkrid)
      {
        case TrkrDefs::mvtxId:
          std::get<0>(counts)++;
          break;
        case TrkrDefs::inttId:
          std::get<1>(counts)++;
          break;
        case TrkrDefs::tpcId:
          std::get<2>(counts)++;
          break;
        case TrkrDefs::micromegasId:
          std::get<3>(counts)++;
          break;
        default:
          break;
      }
    }
    return counts;
  }
  int get_cluster_count(const TrackSeed* seed, const TrkrDefs::TrkrId& trkrid)
  {
    int count = 0;
    if (seed)
    {
      for (const auto& key : get_cluster_keys(seed))
      {
        if (TrkrDefs::getTrkrId(key) == trkrid)
        {
          count++;
        }
      }
    }
    return count;
  }
  std::vector<TrkrDefs::cluskey> get_cluster_keys(const SvtxTrack* track)
  {
    std::vector<TrkrDefs::cluskey> out;
    for (const auto& seed : {track->get_silicon_seed(), track->get_tpc_seed()})
    {
      if (seed)
      {
        std::copy(seed->begin_cluster_keys(), seed->end_cluster_keys(), std::back_inserter(out));
      }
    }
    return out;
  }

  TrackAnalysisUtils::TrackFitResiduals
  get_residuals(SvtxTrack* track, TrkrClusterContainer* clustermap,
                PHCompositeNode* topNode)
  {
    TrackAnalysisUtils::TrackFitResiduals residuals;
    TpcGlobalPositionWrapper globalWrapper;
    globalWrapper.loadNodes(topNode);
    globalWrapper.set_suppressCrossing(true);


    auto* geometry = findNode::getClass<ActsGeometry>(topNode, "ActsGeometry");
    TpcClusterMover mover;
    mover.initialize_geometry(geometry, topNode);
    mover.set_verbosity(0);

    std::vector<std::pair<TrkrDefs::cluskey, Acts::Vector3>> global_raw;

    for (const auto& key : get_cluster_keys(track))
    {
      auto* clus = clustermap->findCluster(key);

      // Fully correct the cluster positions for the crossing and all distortions
      Acts::Vector3 global = globalWrapper.getGlobalPositionDistortionCorrected(key, clus, track->get_crossing());
      // add the global positions to a vector to give to the cluster mover
      global_raw.emplace_back(key, global);
    }

    //  auto global_moved = mover.processTrack(global_raw);
     std::vector<std::pair<TrkrDefs::cluskey, std::pair<Surface, Acts::Vector3>>> global_surf_moved = mover.processTrack(global_raw);
    for (const auto& ckey : get_cluster_keys(track))
    {
      auto* cluster = clustermap->findCluster(ckey);
      // loop over global vectors and get this cluster
      Acts::Vector3 clusglob(0, 0, 0);
      for (const auto& pair : global_raw)
      {
        auto thiskey = pair.first;
        clusglob = pair.second;
        if (thiskey == ckey)
        {
          break;
        }
      }

      Acts::Vector3 clusglob_moved(0, 0, 0);
      Surface surf = nullptr;
      for (auto&& [cluskey, surf_global] : global_surf_moved)
      {
        auto thiskey = cluskey;
        clusglob_moved = surf_global.second;
        if (thiskey == ckey)
        {
	  surf = surf_global.first;
          break;
        }
      }

      if(!surf) { continue; }

      SvtxTrackState* state = nullptr;
      for (auto state_iter = track->begin_states();
           state_iter != track->end_states();
           ++state_iter)
      {
        SvtxTrackState* tstate = state_iter->second;
        auto stateckey = tstate->get_cluskey();
        if (stateckey == ckey)
        {
          state = tstate;
          break;
        }
      }
      Surface surf_ideal = surf;

      auto loc = geometry->getLocalCoords(ckey, cluster, track->get_crossing());
      // in this case we get local coords from transform of corrected global coords
      clusglob_moved *= Acts::UnitConstants::cm;  // we want mm for transformations
      Acts::Vector3 normal = surf->normal(geometry->geometry().getGeoContext(),
                                          Acts::Vector3(1, 1, 1), Acts::Vector3(1, 1, 1));
      auto local = surf->globalToLocal(geometry->geometry().getGeoContext(),
                                       clusglob_moved, normal);
      if (local.ok())
      {
        loc = local.value() / Acts::UnitConstants::cm;
      }
      else
      {
        // otherwise take the manual calculation for the TPC
        // doing it this way just avoids the bounds check that occurs in the surface class method
        Acts::Vector3 loct = surf->localToGlobalTransform(geometry->geometry().getGeoContext()).inverse() * clusglob_moved;  // global is in mm
        loct /= Acts::UnitConstants::cm;

        loc(0) = loct(0);
        loc(1) = loct(1);
      }
      clusglob_moved /= Acts::UnitConstants::cm;  // we want cm for the tree
      Acts::Vector2 stateloc(state->get_localX(), state->get_localY());
      Acts::Vector3 stateglob(state->get_x(), state->get_y(), state->get_z());
      residuals.local_residuals[ckey] = stateloc - loc;
      residuals.global_residuals[ckey] = stateglob - clusglob_moved;
    }

    return residuals;
  }

}  // namespace TrackAnalysisUtils
