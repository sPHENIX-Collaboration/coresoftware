#include "TrackDcaAnalysis.h"

#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>

#include <trackbase/TrkrDefs.h>

#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/TrackAnalysisUtils.h>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TFile.h>
#include <TTree.h>

#include <climits>
#include <cmath>
#include <iostream>
#include <limits>

//____________________________________________________________________________
TrackDcaAnalysis::TrackDcaAnalysis(const std::string &name)
  : SubsysReco(name)
{
}

//____________________________________________________________________________
int TrackDcaAnalysis::InitRun(PHCompositeNode *topNode)
{
  m_track_map = findNode::getClass<SvtxTrackMap>(topNode, m_track_map_name);
  if (!m_track_map)
  {
    std::cout << PHWHERE << " Can't find track map " << m_track_map_name << ", quit." << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_vertex_map = findNode::getClass<SvtxVertexMap>(topNode, m_vertex_map_name);
  if (!m_vertex_map)
  {
    std::cout << PHWHERE << " Can't find vertex map " << m_vertex_map_name << ", quit." << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // seed containers are needed for SvtxTrack_v5 and later, which store seed ids instead of seed pointers
  m_silicon_seeds = findNode::getClass<TrackSeedContainer>(topNode, "SiliconTrackSeedContainer");
  m_tpc_seeds = findNode::getClass<TrackSeedContainer>(topNode, "TpcTrackSeedContainer");
  if (!m_silicon_seeds || !m_tpc_seeds)
  {
    std::cout << PHWHERE << " Warning: SiliconTrackSeedContainer or TpcTrackSeedContainer not found."
              << " Tracks that store seed ids (SvtxTrack_v5 and later) will fail the cluster cuts." << std::endl;
  }

  m_file = new TFile(m_output_file.c_str(), "RECREATE");
  if (!m_file || m_file->IsZombie())
    {
      std::cerr << "TrackDcaAnalysis::Init - cannot open output file "
		<< m_output_file << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }  
  m_tree = new TTree("dca", "track DCA to associated vertex");
  m_tree->Branch("dca_xy", &m_dca_xy, "dca_xy/F");
  m_tree->Branch("dca_z", &m_dca_z, "dca_z/F");
  m_tree->Branch("dca_xy_err", &m_dca_xy_err, "dca_xy_err/F");
  m_tree->Branch("dca_z_err", &m_dca_z_err, "dca_z_err/F");
  m_tree->Branch("quality", &m_quality, "quality/F");
  m_tree->Branch("p", &m_p, "p/F");
  m_tree->Branch("pt", &m_pt, "pt/F");
  m_tree->Branch("eta", &m_eta, "eta/F");
  m_tree->Branch("phi", &m_phi, "phi/F");
  m_tree->Branch("nmvtx", &m_nmvtx, "nmvtx/I");
  m_tree->Branch("nintt", &m_nintt, "nintt/I");
  m_tree->Branch("ntpc", &m_ntpc, "ntpc/I");
  m_tree->Branch("vtx_ntracks", &m_vtx_ntracks, "vtx_ntracks/I");
  m_tree->Branch("crossing", &m_crossing, "crossing/I");
  m_tree->Branch("dca_xy_unb", &m_dca_xy_unb, "dca_xy_unb/F");
  m_tree->Branch("dca_z_unb", &m_dca_z_unb, "dca_z_unb/F");
  m_tree->Branch("dca_xy_unb_err", &m_dca_xy_unb_err, "dca_xy_unb_err/F");
  m_tree->Branch("dca_z_unb_err", &m_dca_z_unb_err, "dca_z_unb_err/F");
  m_tree->Branch("vtx_in_fit", &m_vtx_in_fit, "vtx_in_fit/I");
  m_tree->Branch("dca_xy_bias_err", &m_dca_xy_bias_err, "dca_xy_bias_err/F");
  m_tree->Branch("dca_z_bias_err", &m_dca_z_bias_err, "dca_z_bias_err/F");

  m_vertex_tree = new TTree("vertex", "vertices, one entry per vertex");
  m_vertex_tree->Branch("vx", &m_vx, "vx/F");
  m_vertex_tree->Branch("vy", &m_vy, "vy/F");
  m_vertex_tree->Branch("vz", &m_vz, "vz/F");
  m_vertex_tree->Branch("crossing", &m_vertex_crossing, "crossing/I");
  m_vertex_tree->Branch("ntracks", &m_vertex_ntracks, "ntracks/I");
  m_vertex_tree->Branch("vertex_id", &m_vertex_id, "vertex_id/i");
  m_vertex_tree->Branch("nvertices", &m_nvertices, "nvertices/I");

  std::cout << PHWHERE << " track map " << m_track_map_name
            << ", vertex map " << m_vertex_map_name
            << ", cuts: nmvtx >= " << m_min_mvtx
            << " nintt >= " << m_min_intt
            << " ntpc > " << m_min_tpc
            << " quality < " << m_max_quality
            << ", IVF track cov scale " << m_ivf_cov_scale
            << ", IVF track MS term d0/z0 " << m_ivf_ms_d0 << "/" << m_ivf_ms_z0 << " cm GeV"
            << ", output " << m_output_file << std::endl;

  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________
TrackSeed *TrackDcaAnalysis::get_silicon_seed(SvtxTrack *track) const
{
  TrackSeed *seed = track->get_silicon_seed();  // v4 and earlier
  if (!seed && m_silicon_seeds)
  {
    const auto id = track->get_silicon_seed_id();  // v5
    if (id != USHRT_MAX)
    {
      seed = m_silicon_seeds->get(id);
    }
  }
  return seed;
}

//____________________________________________________________________________
TrackSeed *TrackDcaAnalysis::get_tpc_seed(SvtxTrack *track) const
{
  TrackSeed *seed = track->get_tpc_seed();  // v4 and earlier
  if (!seed && m_tpc_seeds)
  {
    const auto id = track->get_tpc_seed_id();  // v5
    if (id != USHRT_MAX)
    {
      seed = m_tpc_seeds->get(id);
    }
  }
  return seed;
}

//____________________________________________________________________________
int TrackDcaAnalysis::process_event(PHCompositeNode * /*topNode*/)
{
  // all vertices in the event, no cuts
  m_nvertices = m_vertex_map->size();
  for (const auto &[vkey, vertex] : *m_vertex_map)
  {
    if (!vertex)
    {
      continue;
    }
    m_vertex_id = vkey;
    m_vx = vertex->get_x();
    m_vy = vertex->get_y();
    m_vz = vertex->get_z();
    m_vertex_crossing = vertex->get_beam_crossing();
    m_vertex_ntracks = vertex->size_tracks();
    m_vertex_tree->Fill();

    if (Verbosity() > 1)
    {
      std::cout << " vertex " << m_vertex_id << " of " << m_nvertices
                << " x " << m_vx << " y " << m_vy << " z " << m_vz
                << " crossing " << m_vertex_crossing << " ntracks " << m_vertex_ntracks << std::endl;
    }
  }

  for (const auto &[key, track] : *m_track_map)
  {
    if (!track)
    {
      continue;
    }

    // quality cut
    if (!(track->get_quality() < m_max_quality))
    {
      continue;
    }

    // count clusters by detector from the silicon and tpc seeds
    unsigned int nmvtx = 0;
    unsigned int nintt = 0;
    unsigned int ntpc = 0;
    for (const TrackSeed *seed : {static_cast<const TrackSeed *>(get_silicon_seed(track)), static_cast<const TrackSeed *>(get_tpc_seed(track))})
    {
      if (!seed)
      {
        continue;
      }
      for (const auto &ckey : TrackAnalysisUtils::get_cluster_keys(seed))
      {
        switch (TrkrDefs::getTrkrId(ckey))
        {
        case TrkrDefs::mvtxId:
          ++nmvtx;
          break;
        case TrkrDefs::inttId:
          ++nintt;
          break;
        case TrkrDefs::tpcId:
          ++ntpc;
          break;
        default:
          break;
        }
      }
    }

    if (nmvtx < m_min_mvtx || nintt < m_min_intt || ntpc <= m_min_tpc)
    {
      continue;
    }

    // vertex associated with this track, reject the track if there is none
    const SvtxVertex *vertex = m_vertex_map->get(track->get_vertex_id());
    if (!vertex)
    {
      continue;
    }

    Acts::Vector3 vpos(vertex->get_x(), vertex->get_y(), vertex->get_z());
    const auto dca = TrackAnalysisUtils::get_dca(track, vpos);

    m_dca_xy = dca.first.first;
    m_dca_z = dca.second.first;

    // uncertainties: track and vertex covariances combined, rotated into the DCA frame
    // (same calculation as TrackAnalysisUtils::get_dca for a GlobalVertex)
    Acts::Vector3 mom(track->get_px(), track->get_py(), track->get_pz());
    const auto rot = TrackAnalysisUtils::rotationMatrixToLocal(mom);
    Acts::ActsSquareMatrix<3> cov;
    for (int i = 0; i < 3; ++i)
    {
      for (int j = 0; j < 3; ++j)
      {
        cov(i, j) = track->get_error(i, j) + vertex->get_error(i, j);
      }
    }
    const Acts::ActsSquareMatrix<3> rotCov = rot * cov * rot.transpose();
    m_dca_xy_err = std::sqrt(rotCov(0, 0));
    m_dca_z_err = std::sqrt(rotCov(2, 2));

    // fall back to the track-only uncertainties if the vertex covariance is not available
    if (!std::isfinite(m_dca_xy_err) || !std::isfinite(m_dca_z_err))
    {
      m_dca_xy_err = dca.first.second;
      m_dca_z_err = dca.second.second;
    }
    m_quality = track->get_quality();
    m_p = track->get_p();
    m_pt = track->get_pt();
    m_eta = track->get_eta();
    m_phi = track->get_phi();
    m_nmvtx = nmvtx;
    m_nintt = nintt;
    m_ntpc = ntpc;
    m_vtx_ntracks = vertex->size_tracks();
    m_crossing = track->get_crossing();
    unbiased_dca(track, vertex);
    m_tree->Fill();

    if (Verbosity() > 1)
    {
      std::cout << " track " << key << " nmvtx " << nmvtx << " nintt " << nintt << " ntpc " << ntpc << " vtx_ntracks " << m_vtx_ntracks << " crossing " << m_crossing
                << " quality " << m_quality << " pt " << m_pt
                << " dca_xy " << m_dca_xy << " +/- " << m_dca_xy_err
                << " dca_z " << m_dca_z << " +/- " << m_dca_z_err
                << " in fit " << m_vtx_in_fit
                << " dca_xy_unb " << m_dca_xy_unb << " +/- " << m_dca_xy_unb_err
                << " dca_z_unb " << m_dca_z_unb << " +/- " << m_dca_z_unb_err << std::endl;
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

//____________________________________________________________________________
void TrackDcaAnalysis::unbiased_dca(SvtxTrack *track, const SvtxVertex *vertex)
{
  using Matrix3 = Acts::ActsSquareMatrix<3>;
  using Matrix23 = Eigen::Matrix<double, 2, 3>;

  const Acts::Vector3 pos(track->get_x(), track->get_y(), track->get_z());
  const Acts::Vector3 mom(track->get_px(), track->get_py(), track->get_pz());
  const Acts::Vector3 vpos(vertex->get_x(), vertex->get_y(), vertex->get_z());

  Matrix3 trackCov;
  Matrix3 vertexCov;
  for (int i = 0; i < 3; ++i)
  {
    for (int j = 0; j < 3; ++j)
    {
      trackCov(i, j) = track->get_error(i, j);
      vertexCov(i, j) = vertex->get_error(i, j);
    }
  }

  // DCA (xy and z) of the track position pos to the point v, with its
  // uncertainties, same convention as TrackAnalysisUtils::get_dca, so that
  // the biased and unbiased values differ only through the vertex position
  const auto rot = TrackAnalysisUtils::rotationMatrixToLocal(mom);
  const double pt = std::hypot(mom.x(), mom.y());
  auto fill_dca = [&](const Acts::Vector3 &v, const Matrix3 &vcov)
  {
    const Acts::Vector3 dloc = rot * (pos - v);
    const Matrix3 cov = rot * (trackCov + vcov) * rot.transpose();
    m_dca_xy_unb = dloc(0);
    m_dca_z_unb = dloc(2);
    m_dca_xy_unb_err = std::sqrt(cov(0, 0));
    m_dca_z_unb_err = std::sqrt(cov(2, 2));
  };

  // the track covariance as used by the vertex fit (see
  // set_ivf_track_covariance_scale and set_ivf_track_ms_term): scaled, with
  // the MS terms added to d0 (along the dca_xy direction) and to z0 (along
  // global z), as in PHActsIterativeVertexFinder
  Matrix3 trackCovFit = trackCov * (m_ivf_cov_scale * m_ivf_cov_scale);
  if (pt > 0)
  {
    const Acts::Vector3 ud0 = rot.row(0).transpose();
    const Acts::Vector3 uz0(0., 0., 1.);
    const double msD0 = m_ivf_ms_d0 / pt;
    const double msZ0 = m_ivf_ms_z0 / pt;
    trackCovFit += msD0 * msD0 * ud0 * ud0.transpose() + msZ0 * msZ0 * uz0 * uz0.transpose();
  }

  // a track that is not in the vertex track list did not take part in the
  // fit (e.g. tracks attached afterwards by setAssignUnusedTracks)
  if (vertex->find_track(track->get_id()) == vertex->end_tracks())
  {
    m_vtx_in_fit = 0;
    fill_dca(vpos, vertexCov);
    m_dca_xy_bias_err = m_dca_xy_unb_err;
    m_dca_z_bias_err = m_dca_z_unb_err;
    return;
  }

  // biased DCA uncertainty for a track in the fit: track and vertex are
  // positively correlated, cov(track - vertex) = C_trk - C_vtx, with C_trk
  // the track covariance of the fit model that gave C_vtx
  const float nan = std::numeric_limits<float>::quiet_NaN();
  const Matrix3 biasCov = rot * (trackCovFit - vertexCov) * rot.transpose();
  m_dca_xy_bias_err = biasCov(0, 0) > 0 ? std::sqrt(biasCov(0, 0)) : nan;
  m_dca_z_bias_err = biasCov(2, 2) > 0 ? std::sqrt(biasCov(2, 2)) : nan;

  m_vtx_in_fit = -1;
  m_dca_xy_unb = m_dca_z_unb = m_dca_xy_unb_err = m_dca_z_unb_err = nan;

  // the track constrains the vertex only in the two directions transverse to
  // its momentum: u1 is the dca_xy direction, u2 completes the frame
  const double p = mom.norm();
  if (!(p > 0) || !(pt > 0))
  {
    return;
  }
  const Acts::Vector3 u1 = rot.row(0).transpose();
  const Acts::Vector3 u2 = (mom / p).cross(u1).normalized();
  Matrix23 proj;
  proj.row(0) = u1.transpose();
  proj.row(1) = u2.transpose();

  // the fit's track covariance in the frame where the track constrains the vertex
  const Eigen::Matrix2d trackCov2 = proj * trackCovFit * proj.transpose();
  const Eigen::LLT<Eigen::Matrix2d> trackLLT(trackCov2);
  const Eigen::LLT<Matrix3> vertexLLT(vertexCov);
  if (trackLLT.info() != Eigen::Success || vertexLLT.info() != Eigen::Success)
  {
    return;
  }

  // weight of the track in the vertex fit, and its removal from the fit:
  // C' = (C^-1 - W)^-1, V' = C' (C^-1 V - W x)
  const Matrix3 weight = proj.transpose() * trackLLT.solve(Eigen::Matrix2d::Identity()) * proj;
  const Matrix3 vertexInfo = vertexLLT.solve(Matrix3::Identity());
  const Matrix3 newInfo = vertexInfo - weight;
  const Eigen::LLT<Matrix3> newLLT(newInfo);
  if (newLLT.info() != Eigen::Success)
  {
    // the vertex is not constrained without this track
    return;
  }
  const Matrix3 newCov = newLLT.solve(Matrix3::Identity());
  const Acts::Vector3 newPos = newCov * (vertexInfo * vpos - weight * pos);
  if (!newPos.allFinite() || !newCov.allFinite())
  {
    return;
  }

  m_vtx_in_fit = 1;
  fill_dca(newPos, newCov);
}

//____________________________________________________________________________
int TrackDcaAnalysis::End(PHCompositeNode * /*topNode*/)
{
  if (m_file)
  {
    m_file->cd();
    m_tree->Write();
    m_vertex_tree->Write();
    m_file->Close();
    delete m_file;
    m_file = nullptr;
    m_tree = nullptr;
    m_vertex_tree = nullptr;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
