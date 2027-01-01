#include "TrackFittingQA.h"

#include <micromegas/MicromegasDefs.h>

#include <trackbase/ActsGeometry.h>
#include <trackbase/TpcDefs.h>
#include <trackbase/TrkrCluster.h>
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrDefs.h>

#include <trackbase_historic/SvtxAlignmentState.h>
#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrackState.h>
#include <trackbase_historic/TrackSeed.h>

#include <qautils/QAHistManagerDef.h>
#include <qautils/QAUtil.h>

#include <fun4all/Fun4AllHistoManager.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/SubsysReco.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <Rtypes.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TProfile.h>

#include <algorithm>
#include <cmath>
#include <format>
#include <iostream>
#include <limits>
#include <map>
#include <vector>

namespace
{
  template <typename T>
  inline T square (T const& t) { return t * t; }

  template <class T>
  class range_adaptor
  {
   public:
    explicit range_adaptor(
        T const& begin,
        T const& end)
      : m_begin(begin)
      , m_end(end)
    {
    }
    T const& begin() { return m_begin; }
    T const& end() { return m_end; }

   private:
    T m_begin;
    T m_end;
  };
}  // namespace

TrackFittingQA::TrackFittingQA(const std::string& name)
  : SubsysReco(name)
{
  // ...
}

int TrackFittingQA::Init(PHCompositeNode* /*unused*/)
{
  auto* hm = QAHistManagerDef::getHistoManager();
  if (!hm)
  {
    std::cout
        << PHWHERE << "\n"
        << "\tCould not get QAHistManager\n"
        << "\tAborting\n"
        << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // Create histograms

  for (int charge = 0; charge < 2; ++charge)
  {
    std::string charge_str = charge ? "positively" : "negatively";
    EColor color = charge ? kRed : kBlue;

    delete m_quality_hist[charge];
    m_quality_hist[charge] = new TH1F(
        std::format("h_{}_quality_{}_charged_tracks", Name(), charge_str).c_str(),
        std::format("quality distribution ({} charged tracks);quality;Counts", charge_str).c_str(),
        50, m_quality_hist_xrange.first, m_quality_hist_xrange.second);
    hm->registerHisto(m_quality_hist[charge]);
    m_quality_hist[charge]->SetMarkerColor(color);
    m_quality_hist[charge]->SetLineColor(color);
    // ...

    delete m_p_hist[charge];
    m_p_hist[charge] = new TH1F(
        std::format("h_{}_p_{}_charged_tracks", Name(), charge_str).c_str(),
        std::format("p distribution ({} charged tracks);p (GeV);Counts", charge_str).c_str(),
        50, m_p_hist_xrange.first, m_p_hist_xrange.second);
    hm->registerHisto(m_p_hist[charge]);
    m_p_hist[charge]->SetMarkerColor(color);
    m_p_hist[charge]->SetLineColor(color);
    // ...

    delete m_pt_hist[charge];
    m_pt_hist[charge] = new TH1F(
        std::format("h_{}_pt_{}_charged_tracks", Name(), charge_str).c_str(),
        std::format("pt distribution ({} charged tracks);pt (GeV);Counts", charge_str).c_str(),
        50, m_pt_hist_xrange.first, m_pt_hist_xrange.second);
    hm->registerHisto(m_pt_hist[charge]);
    m_pt_hist[charge]->SetMarkerColor(color);
    m_pt_hist[charge]->SetLineColor(color);
    // ...

    delete m_pt_err_hist[charge];
    m_pt_err_hist[charge] = new TH2F(
        std::format("h_{}_pt_err_{}_charged_tracks", Name(), charge_str).c_str(),
        std::format("relative pt err vs pt distribution ({} charged tracks);pt (GeV);pt err / pt (unitless)", charge_str).c_str(),
        50, m_pt_err_hist_xrange.first, m_pt_err_hist_xrange.second,
        50, m_pt_err_hist_yrange.first, m_pt_err_hist_yrange.second);
    hm->registerHisto(m_pt_err_hist[charge]);
    m_pt_err_hist[charge]->SetMarkerColor(color);
    m_pt_err_hist[charge]->SetLineColor(color);
    // ...

    delete m_pt_err_profile[charge];
    m_pt_err_profile[charge] = new TProfile(
        std::format("h_{}_pt_err_{}_charged_tracks_profile", Name(), charge_str).c_str(),
        std::format("relative pt err vs pt distribution ({} charged tracks);pt (GeV);pt err / pt (unitless)", charge_str).c_str(),
        50, m_pt_err_hist_xrange.first, m_pt_err_hist_xrange.second,
        m_pt_err_hist_yrange.first, m_pt_err_hist_yrange.second);
    hm->registerHisto(m_pt_err_profile[charge]);
    m_pt_err_profile[charge]->SetMarkerColor(color);
    m_pt_err_profile[charge]->SetLineColor(color);
    // ...

    delete m_eta_hist[charge];
    m_eta_hist[charge] = new TH1F(
        std::format("h_{}_eta_{}_charged_tracks", Name(), charge_str).c_str(),
        std::format("eta distribution ({} charged tracks);eta;Counts", charge_str).c_str(),
        50, -1.2, 1.2);
    hm->registerHisto(m_eta_hist[charge]);
    m_eta_hist[charge]->SetMarkerColor(color);
    m_eta_hist[charge]->SetLineColor(color);
    // ...

    delete m_phi_eta_hist[charge];
    m_phi_eta_hist[charge] = new TH2F(
        std::format("h_{}_phi_eta_{}_charged_tracks", Name(), charge_str).c_str(),
        std::format("phi-eta distribution ({} charged tracks);phi (radians);eta", charge_str).c_str(),
        50, -3.2, 3.2,
        50, -1.2, 1.2);
    hm->registerHisto(m_phi_eta_hist[charge]);
    // ...

    delete m_mvtx_states_hist[charge];
    m_mvtx_states_hist[charge] = new TH1F(
        std::format("h_{}_mvtx_states_{}_charged_tracks", Name(), charge_str).c_str(),
        std::format("mvtx states distribution ({} charged tracks);number of mvtx states;tracks with that number of mvtx states", charge_str).c_str(),
        6, -0.5, 5.5);
    hm->registerHisto(m_mvtx_states_hist[charge]);
    m_mvtx_states_hist[charge]->SetMarkerColor(color);
    m_mvtx_states_hist[charge]->SetLineColor(color);
    // ...

    delete m_intt_states_hist[charge];
    m_intt_states_hist[charge] = new TH1F(
        std::format("h_{}_intt_states_{}_charged_tracks", Name(), charge_str).c_str(),
        std::format("intt states distribution ({} charged tracks);number of intt states;tracks with that number of intt states", charge_str).c_str(),
        5, -0.5, 4.5);
    hm->registerHisto(m_intt_states_hist[charge]);
    m_intt_states_hist[charge]->SetMarkerColor(color);
    m_intt_states_hist[charge]->SetLineColor(color);
    // ...

    delete m_tpc_states_hist[charge];
    m_tpc_states_hist[charge] = new TH1F(
        std::format("h_{}_tpc_states_{}_charged_tracks", Name(), charge_str).c_str(),
        std::format("tpc states distribution ({} charged tracks);number of tpc states;tracks with that number of tpc states", charge_str).c_str(),
        61, -0.5, 60.5);
    hm->registerHisto(m_tpc_states_hist[charge]);
    m_tpc_states_hist[charge]->SetMarkerColor(color);
    m_tpc_states_hist[charge]->SetLineColor(color);
    // ...

    delete m_tpot_states_hist[charge];
    m_tpot_states_hist[charge] = new TH1F(
        std::format("h_{}_tpot_states_{}_charged_tracks", Name(), charge_str).c_str(),
        std::format("tpot states distribution ({} charged tracks);number of tpot states;tracks with that number of tpot states", charge_str).c_str(),
        4, -0.5, 3.5);
    hm->registerHisto(m_tpot_states_hist[charge]);
    m_tpot_states_hist[charge]->SetMarkerColor(color);
    m_tpot_states_hist[charge]->SetLineColor(color);
    // ...
  }

  // Residual histograms are booked in InitRun, once it is known whether tracks are slim

  return Fun4AllReturnCodes::EVENT_OK;
}

void TrackFittingQA::book_residual_hists()
{
  auto* hm = QAHistManagerDef::getHistoManager();

  std::string const coord[2] = {"rphi", "z"};
  std::string const ytitle[2] = {"cluster - state r#Delta#phi (cm)", "cluster - state #Deltaz (cm)"};
  std::string const subsys[4] = {"mvtx", "intt", "tpc", "tpot"};
  std::string const tpot_tiles[2] = {"phi", "z"};
  int const nres = 200;

  for (int c = 0; c < 2; ++c)
  {
    float const rmax = std::max({m_residual_range[0][c], m_residual_range[1][c], m_residual_range[2][c], m_residual_range[3][c]});

    delete m_res_vs_layer[c];
    m_res_vs_layer[c] = new TH2F(
        std::format("h_{}_{}_residual_vs_layer", Name(), coord[c]).c_str(),
        std::format("{} residual vs layer;layer;{}", coord[c], ytitle[c]).c_str(),
        57, -0.5, 56.5,
        nres, -rmax, rmax);
    hm->registerHisto(m_res_vs_layer[c]);

    // TPOT: c = 0 -> phi-segmented tiles (r*dphi measured), c = 1 -> z-segmented tiles (z measured)
    delete m_res_vs_tpot_tile[c];
    m_res_vs_tpot_tile[c] = new TH2F(
        std::format("h_{}_tpot_{}_residual_vs_tile", Name(), coord[c]).c_str(),
        std::format("tpot {} residual vs tile ({}-segmented tiles);tile;{}", coord[c], tpot_tiles[c], ytitle[c]).c_str(),
        m_n_tpot_tiles, -0.5, m_n_tpot_tiles - 0.5,
        nres, -m_residual_range[3][c], m_residual_range[3][c]);
    hm->registerHisto(m_res_vs_tpot_tile[c]);

    delete m_res_vs_tpc_sector[c];
    m_res_vs_tpc_sector[c] = new TH2F(
        std::format("h_{}_tpc_{}_residual_vs_sector", Name(), coord[c]).c_str(),
        std::format("tpc {} residual vs sector;TPC side #times 12 + sector;{}", coord[c], ytitle[c]).c_str(),
        24, -0.5, 23.5,
        nres, -m_residual_range[2][c], m_residual_range[2][c]);
    hm->registerHisto(m_res_vs_tpc_sector[c]);

    for (int s = 0; s < 4; ++s)
    {
      delete m_res_vs_phi[s][c];
      m_res_vs_phi[s][c] = new TH2F(
          std::format("h_{}_{}_{}_residual_vs_phi", Name(), subsys[s], coord[c]).c_str(),
          std::format("{} {} residual vs cluster phi;cluster phi (radians);{}", subsys[s], coord[c], ytitle[c]).c_str(),
          128, -M_PI, M_PI,
          nres, -m_residual_range[s][c], m_residual_range[s][c]);
      hm->registerHisto(m_res_vs_phi[s][c]);

      delete m_res_vs_eta[s][c];
      m_res_vs_eta[s][c] = new TH2F(
          std::format("h_{}_{}_{}_residual_vs_eta", Name(), subsys[s], coord[c]).c_str(),
          std::format("{} {} residual vs track eta;track eta;{}", subsys[s], coord[c], ytitle[c]).c_str(),
          60, -1.2, 1.2,
          nres, -m_residual_range[s][c], m_residual_range[s][c]);
      hm->registerHisto(m_res_vs_eta[s][c]);
    }
  }
}

int TrackFittingQA::InitRun(
    PHCompositeNode* top_node)
{
  // F4A will not actually ABORTRUN unless that return code is issued here
  auto* track_map = findNode::getClass<SvtxTrackMap>(top_node, m_track_map_node_name);
  if (!track_map)
  {
    std::cout
        << PHWHERE << "\n"
        << "\tCould not get track map:\n"
        << "\t\"" << m_track_map_node_name << "\"\n"
        << "\tAborting\n"
        << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // Residual histograms are booked in fill_residuals() on the first track that carries
  // fitted cluster states. With slim tracks the fitter does not fill states
  // (PHActsTrkFitter::setUpdateSvtxTrackStates(false)), so they are never booked.
  if (m_do_residuals)
  {
    m_geometry = findNode::getClass<ActsGeometry>(top_node, "ActsGeometry");

    // cluster container: the one the fitter used.
    // Seed DSTs carry TRKR_CLUSTER_SEED, chains running clustering themselves only TRKR_CLUSTER.
    std::string cluster_map_name;
    for (std::string const name : {"TRKR_CLUSTER_SEED", "TRKR_CLUSTER"})
    {
      if (findNode::getClass<TrkrClusterContainer>(top_node, name))
      {
        cluster_map_name = name;
        break;
      }
    }
    m_clusters = cluster_map_name.empty() ? nullptr : findNode::getClass<TrkrClusterContainer>(top_node, cluster_map_name); 

    if (!m_geometry || !m_clusters)
    {
      std::cout
          << PHWHERE << "\n"
          << "\tCould not get ActsGeometry or a cluster container (TRKR_CLUSTER_SEED / TRKR_CLUSTER)\n"
          << "\tResidual histograms will not be filled\n"
          << std::endl;
      m_do_residuals = false;
    }
    else
    {
      m_globalPositionWrapper.loadNodes(top_node);
      m_clusterMover.initialize_geometry(m_geometry, top_node);
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int TrackFittingQA::process_event(
    PHCompositeNode* top_node)
{
  auto* track_map = findNode::getClass<SvtxTrackMap>(top_node, m_track_map_node_name);
  if (!track_map)
  {
    std::cout
        << PHWHERE << "\n"
        << "\tCould not get track map:\n"
        << "\t\"" << m_track_map_node_name << "\"\n"
        << "\tAborting\n"
        << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  for (auto const& [idkey, track] : *track_map)
  {
    // count states
    std::map<TrkrDefs::TrkrId, int> counters = {
        {TrkrDefs::mvtxId, 0},
        {TrkrDefs::inttId, 0},
        {TrkrDefs::tpcId, 0},
        {TrkrDefs::micromegasId, 0},
    };

    for (auto const& [path_length, state] : range_adaptor(track->begin_states(), track->end_states()))
    {
      // There is an additional state representing the vertex at the beginning of the map,
      // but getTrkrId will return 0 for its corresponding cluster
      // Identify it as having path_length identically equal to 0
      if (path_length == 0) { continue; }

      auto trkr_id = static_cast<TrkrDefs::TrkrId>(TrkrDefs::getTrkrId(state->get_cluskey()));
      auto itr = counters.find(trkr_id);
      if (itr == counters.end()) { continue; }
      ++itr->second;
    }

    // Cuts
    if ( track->get_quality() < m_min_quality ) { continue; }
    if ( m_max_quality < track->get_quality() ) { continue; }
    if ( track->get_p() < m_min_p ) { continue; }
    if ( track->get_pt() < m_min_pt ) { continue; }
    if ( m_max_abs_eta < std::abs(track->get_eta()) ) { continue; }
    if ( counters[TrkrDefs::inttId] < m_min_intt_states ) { continue; }
    if ( counters[TrkrDefs::mvtxId] < m_min_mvtx_states ) { continue; }
    if ( counters[TrkrDefs::tpcId] < m_min_tpc_states ) { continue; }
    if ( counters[TrkrDefs::micromegasId] < m_min_tpot_states ) { continue; }
    if ( track->get_crossing() < m_min_crossing ) { continue; }
    if ( m_max_crossing < track->get_crossing() ) { continue; }

    // Fill histograms if passing
    int charge = (0 < track->get_charge()) ? 1 : 0;

    // Immitated from TrackResiduals.cc:1896-1899 (as of commit b75c9ef557d096f7d6ec9bbf2082d4291eddc4a1)
    float px = track->get_px();
    float py = track->get_py();
    float CVxx = track->get_error(3, 3);
    float CVxy = track->get_error(3, 4);
    float CVyy = track->get_error(4, 4);
    float pt_err = std::sqrt((CVxx * square(px) + 2 * CVxy * px * py + CVyy * square(py)) / (square(px) + square(py)));

    m_quality_hist[charge]->Fill(track->get_quality());
    m_p_hist[charge]->Fill(track->get_p());
    m_pt_hist[charge]->Fill(track->get_pt());
    m_pt_err_hist[charge]->Fill(track->get_pt(), pt_err);
    m_pt_err_profile[charge]->Fill(track->get_pt(), pt_err);
    m_eta_hist[charge]->Fill(track->get_eta());
    m_phi_eta_hist[charge]->Fill(track->get_phi(), track->get_eta());

    m_mvtx_states_hist[charge]->Fill(counters[TrkrDefs::mvtxId]);
    m_intt_states_hist[charge]->Fill(counters[TrkrDefs::inttId]);
    m_tpc_states_hist[charge]->Fill(counters[TrkrDefs::tpcId]);
    m_tpot_states_hist[charge]->Fill(counters[TrkrDefs::micromegasId]);

    if (m_do_residuals)
    {
      fill_residuals(track);
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

void TrackFittingQA::fill_residuals(SvtxTrack const* track)
{
  // slim tracks only carry the vertex state at path length 0: nothing to compare
  if (track->size_states() <= 1) { return; }

  // book on the first track that actually carries fitted cluster states
  if (!m_residual_hists_booked)
  {
    book_residual_hists();
    m_residual_hists_booked = true;
  }

  short const crossing = track->get_crossing();
  float const eta = track->get_eta();

  // TPC cluster positions as used in the fit: distortion corrected with the track crossing,
  // then moved onto their readout surfaces by TpcClusterMover, as PHActsTrkFitter does
  // (MakeSourceLinks::getSourceLinksClusterMover). The fitted TPC states lie on those
  // surfaces, so residuals must use the moved positions.
  std::map<TrkrDefs::cluskey, Acts::Vector3> tpc_moved;
  if (crossing != std::numeric_limits<short>::max())
  {
    std::vector<std::pair<TrkrDefs::cluskey, Acts::Vector3>> global_raw;
    auto add_tpc_cluster = [&](TrkrDefs::cluskey key)
    {
      if (TrkrDefs::getTrkrId(key) != TrkrDefs::tpcId) { return; }
      TrkrCluster* tpc_cluster = m_clusters->findCluster(key);
      if (!tpc_cluster) { return; }
      global_raw.emplace_back(key, m_globalPositionWrapper.getGlobalPositionDistortionCorrected(key, tpc_cluster, crossing));
    };

    // same cluster set as the fitter: the TPC seed (fall back to the fitted states)
    if (TrackSeed const* tpcseed = track->get_tpc_seed())
    {
      for (auto iter = tpcseed->begin_cluster_keys(); iter != tpcseed->end_cluster_keys(); ++iter)
      {
        add_tpc_cluster(*iter);
      }
    }
    else
    {
      for (auto const& [path_length, state] : range_adaptor(track->begin_states(), track->end_states()))
      {
        if (path_length != 0) { add_tpc_cluster(state->get_cluskey()); }
      }
    }

    for (auto const& [key, surf_global] : m_clusterMover.processTrack(global_raw, m_clusters))
    {
      tpc_moved[key] = surf_global.second;
    }
  }

  for (auto const& [path_length, state] : range_adaptor(track->begin_states(), track->end_states()))
  {
    // skip the vertex state (see process_event)
    if (path_length == 0) { continue; }

    TrkrDefs::cluskey const key = state->get_cluskey();
    TrkrCluster* cluster = m_clusters->findCluster(key);
    if (!cluster) { continue; }

    int subsys = -1;
    bool fill_coord[2] = {true, true};  // which coordinates this cluster measures
    int tpot_tile = -1;
    Acts::Vector3 glob;
    switch (TrkrDefs::getTrkrId(key))
    {
    case TrkrDefs::mvtxId:
      subsys = 0;
      glob = m_geometry->getGlobalPosition(key, cluster);
      break;
    case TrkrDefs::inttId:
      subsys = 1;
      glob = m_geometry->getGlobalPosition(key, cluster);
      break;
    case TrkrDefs::tpcId:
    {
      // moved position from above; missing if the track has no valid crossing
      auto const moved = tpc_moved.find(key);
      if (moved == tpc_moved.end()) { continue; }
      if (std::isnan(moved->second.x()) || std::isnan(moved->second.y())) { continue; }
      subsys = 2;
      glob = moved->second;
      break;
    }
    case TrkrDefs::micromegasId:
    {
      // each TPOT tile measures only one coordinate:
      // phi-segmented tiles measure r*phi, z-segmented tiles measure z.
      // The other coordinate is just the strip centre, so its residual is not filled.
      subsys = 3;
      glob = m_geometry->getGlobalPosition(key, cluster);
      TrkrDefs::hitsetkey const hitsetkey = TrkrDefs::getHitSetKeyFromClusKey(key);
      bool const phi_segmented = (MicromegasDefs::getSegmentationType(hitsetkey) == MicromegasDefs::SegmentationType::SEGMENTATION_PHI);
      fill_coord[0] = phi_segmented;
      fill_coord[1] = !phi_segmented;
      tpot_tile = MicromegasDefs::getTileId(hitsetkey);
      break;
    }
    default:
      continue;
    }

    float const clus_r = std::hypot(glob.x(), glob.y());
    float const clus_phi = std::atan2(glob.y(), glob.x());
    float const state_phi = std::atan2(state->get_y(), state->get_x());
    float const dphi = std::remainder(clus_phi - state_phi, 2. * M_PI);  // wrapped to [-pi, pi]

    float const res[2] = {
        clus_r * dphi,
        static_cast<float>(glob.z()) - state->get_z()};

    int const layer = TrkrDefs::getLayer(key);

    for (int c = 0; c < 2; ++c)
    {
      if (!fill_coord[c]) { continue; }

      m_res_vs_layer[c]->Fill(layer, res[c]);
      m_res_vs_phi[subsys][c]->Fill(clus_phi, res[c]);
      m_res_vs_eta[subsys][c]->Fill(eta, res[c]);
      if (subsys == 2)
      {
        int const sector = TpcDefs::getSide(key) * 12 + TpcDefs::getSectorId(key);
        m_res_vs_tpc_sector[c]->Fill(sector, res[c]);
      }
      if (subsys == 3)
      {
        m_res_vs_tpot_tile[c]->Fill(tpot_tile, res[c]);
      }
    }
  }
}

int TrackFittingQA::ResetEvent(
    PHCompositeNode* /*unused*/)
{
  return Fun4AllReturnCodes::EVENT_OK;
}

int TrackFittingQA::EndRun(
    int const /*unused*/)
{
  return Fun4AllReturnCodes::EVENT_OK;
}

int TrackFittingQA::End(
    PHCompositeNode* /*unused*/)
{
  return Fun4AllReturnCodes::EVENT_OK;
}

int TrackFittingQA::Reset(
    PHCompositeNode* /*unused*/)
{
  return Fun4AllReturnCodes::EVENT_OK;
}

void TrackFittingQA::Print(
    std::string const& /*unused*/) const
{
  // ...
}
