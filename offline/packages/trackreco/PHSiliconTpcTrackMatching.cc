#include "PHSiliconTpcTrackMatching.h"

/// Tracking includes
#include <trackbase/ActsGeometry.h>
#include <trackbase/TrackFitUtils.h>
#include <trackbase/TpcDefs.h>
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrClusterCrossingAssoc.h>
#include <trackbase/TrkrDefs.h>  // for cluskey, getTrkrId, tpcId

#include <trackbase_historic/SvtxTrackSeed_v3.h>
#include <trackbase_historic/TrackSeedContainer_v1.h>
#include <trackbase_historic/TrackSeedHelper.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>
#include <phool/sphenix_constants.h>

#include <TFile.h>
#include <TNtuple.h>

#include <cmath>     // for fabs, sqrt
#include <iostream>  // for operator<<, basic_ostream
#include <limits>
#include <memory>
#include <set>      // for _Rb_tree_const_iterator
#include <utility>  // for pair
#include <vector>

namespace
{
  int count_mvtx_clusters(TrackSeed *seed)
  {
    int n = 0;
    for (auto it = seed->begin_cluster_keys(); it != seed->end_cluster_keys(); ++it)
    {
      if (TrkrDefs::getTrkrId(*it) == TrkrDefs::mvtxId)
      {
        ++n;
      }
    }
    return n;
  }
}  // namespace

//____________________________________________________________________________..
PHSiliconTpcTrackMatching::PHSiliconTpcTrackMatching(const std::string &name)
  : SubsysReco(name)
  , PHParameterInterface(name)
{
  InitializeParameters();
}

//____________________________________________________________________________..
int PHSiliconTpcTrackMatching::InitRun(PHCompositeNode *topNode)
{
  UpdateParametersWithMacro();
  if(_test_windows)
  {
  _file = new TFile(_file_name.c_str(), "RECREATE");
  _tree = new TNtuple("track_match", "track_match",
                      "event:sicrossing:siq:siphi:sieta:six:siy:siz:sipx:sipy:sipz:tpcq:tpcphi:tpceta:tpcx:tpcy:tpcz:tpcpx:tpcpy:tpcpz:tpcid:siid");
  }
  // put these in the output file
  std::cout << PHWHERE << " Search windows: phi " << _phi_search_win << " eta "
       << _eta_search_win << " _pp_mode " << _pp_mode 
       << " _use_silicon_crossing_only " << _use_silicon_crossing_only
       << " _use_tpc_crossing_only " << _use_tpc_crossing_only << std::endl;

  int ret = GetNodes(topNode);
  if (ret != Fun4AllReturnCodes::EVENT_OK)
  {
    return ret;
  }
  std::istringstream stringline(m_fieldMap);
  stringline >> fieldstrength;

  // initialize the WindowMatchers
  window_dx.init_bools("dx", _print_windows || Verbosity()   >0);
  window_dy.init_bools("dy", _print_windows || Verbosity()   >0);
  window_dz.init_bools("dz", _print_windows || Verbosity()   >0);
  window_dphi.init_bools("dphi", _print_windows || Verbosity() >0);
  window_deta.init_bools("deta", _print_windows || Verbosity() >0);
  if (_use_few_mvtx_windows)
  {
    window_dx_few_mvtx.init_bools("dx (fewer than 3 MVTX clusters)", _print_windows || Verbosity() > 0);
    window_dy_few_mvtx.init_bools("dy (fewer than 3 MVTX clusters)", _print_windows || Verbosity() > 0);
    window_dz_few_mvtx.init_bools("dz (fewer than 3 MVTX clusters)", _print_windows || Verbosity() > 0);
    window_deta_few_mvtx.init_bools("deta (fewer than 3 MVTX clusters)", _print_windows || Verbosity() > 0);
  }


  return ret;
}

//_____________________________________________________________________
void PHSiliconTpcTrackMatching::SetDefaultParameters()
{
  // Data on gasses @20 C and 760 Torr from the following source:
  // http://www.slac.stanford.edu/pubs/icfa/summer98/paper3/paper3.pdf
  // diffusion and drift velocity for 400kV for NeCF4 50/50 from calculations:
  // http://skipper.physics.sunysb.edu/~prakhar/tpc/HTML_Gases/split.html

  return;
}

std::string PHSiliconTpcTrackMatching::WindowMatcher::print_fn(const Arr3D& dat) {
  std::ostringstream os;
  if (dat[1]==0.) {
    os << dat[0];
  } else {
    os << dat[0] << (dat[1]>0 ? "+" : "") << dat[1] <<"*exp("<<dat[2]<<"/pT)";
  }
  return os.str();
}

void PHSiliconTpcTrackMatching::WindowMatcher::init_bools(const std::string& tag, const bool print) {
  // set values for positive tracks
  fabs_max_posQ = (posLo[0]==100.);
  posLo_b0 = (posLo[1]==0.);
  posHi_b0 = (posHi[1]==0.);
  // if no values for negative tracks, copy over from positive tracks
  if (negHi[0]==100.) {
    negLo = posLo;
    negHi = posHi;
    fabs_max_negQ = fabs_max_posQ;
    negLo_b0 = posLo_b0;
    negHi_b0 = posHi_b0;
    min_pt_negQ = min_pt_posQ;
  } else {
    fabs_max_negQ = (negLo[0]==100.);
    negLo_b0 = (negLo[1]==0.);
    negHi_b0 = (negHi[1]==0.);
  }
  if (print) {
    std::cout << " Track matching window, " << tag << ":" << std::endl;

    if (posHi==negHi && posLo == negLo) {
      std::cout << "  all tracks: ";
    } else {
      std::cout << "   +Q tracks: ";
    }
    if (posLo[0]==100) {
      std::cout << "  |" << tag <<"| < " << print_fn(posHi) << std::endl;
    } else {
      std::cout << print_fn(posLo) <<" < " << tag << " < " << print_fn(posHi) << std::endl;
    }

    if (posHi != negHi || posLo != negLo) {
      std::cout << "   -Q tracks: ";
      if (negLo[0]==100) {
        std::cout << "  |" << tag <<"| < " << print_fn(negHi) << std::endl;
      } else {
        std::cout << print_fn(negLo) <<" < " << tag << " < " << print_fn(negHi) << std::endl;
      }
    }
  }

}

bool PHSiliconTpcTrackMatching::WindowMatcher::in_window
(const bool posQ, const double tpc_pt, const double tpc_X, const double si_X)
{
  const auto delta = tpc_X-si_X;
  
  if (posQ) {
    double pt = (tpc_pt<min_pt_posQ) ? min_pt_posQ : tpc_pt;
    if (fabs_max_posQ) {
      return std::abs(delta) < fn_exp(posHi, posHi_b0, pt);
    }
    return (delta > fn_exp(posLo, posLo_b0, pt)
	    && delta < fn_exp(posHi, posHi_b0, pt));
  }
  double pt = (tpc_pt<min_pt_negQ) ? min_pt_negQ : tpc_pt;
  if (fabs_max_negQ) {
    return std::abs(delta) < fn_exp(negHi, negHi_b0, pt);
  }
  return (delta > fn_exp(negLo, negLo_b0, pt)
	  && delta < fn_exp(negHi, negHi_b0, pt));
}

//____________________________________________________________________________..
int PHSiliconTpcTrackMatching::process_event(PHCompositeNode * /*unused*/)
{
  if(Verbosity() > 2)
  {
    std::cout << " Warning: PHSiliconTpcTrackMatching "
      << ( _zero_field ? "zero field is ON" : " zero field is OFF") << std::endl;
  }
  // _track_map contains the TPC seed track stubs
  // _track_map_silicon contains the silicon seed track stubs
  // _svtx_seed_map contains the combined silicon and tpc track seeds

    // in case these objects are in the input file, we clear the nodes and replace them
  _svtx_seed_map->Reset(); 
  
  if (Verbosity() > 0)
  {
    std::cout << PHWHERE << " TPC track map size " << _track_map->size() << " Silicon track map size " << _track_map_silicon->size() << std::endl;
  }

  if (_track_map->empty())
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }
  
  // Find all matches of tpc and si tracklets in eta and phi, x and y
  std::multimap<unsigned int, unsigned int> tpc_matches;
  std::set<unsigned int> tpc_matched_set;
  std::set<unsigned int> tpc_unmatched_set;
  findEtaPhiMatches(tpc_matched_set, tpc_unmatched_set, tpc_matches);

  // check z matching for all matches of tpc and si
  // for _pp_mode=false, assume zero crossings for all tracks
  // for _pp_mode=true, correct tpc seed z according to crossing number, do nothing if no crossing set
  // remove matches from tpc_matches if z matching is not satisfied
  std::multimap<unsigned int, unsigned int> bad_map;
  checkZMatches(tpc_matches, bad_map);

  // update tpc_matched_set and tpc_unmatched_set
  tpc_matched_set.clear();
  for (const auto& [key, _] : tpc_matches)
  {
    tpc_matched_set.insert(key);
  }

  for (const auto& [key, _] : bad_map)
  {
    if (!tpc_matched_set.contains(key))
    {
        tpc_unmatched_set.insert(key);
    }
  }

  // We have a complete list of all eta/phi matched tracks in the map "tpc_matches"
  // make the combined track seeds from tpc_matches
  for (auto [tpcid, si_id] : tpc_matches)
  {
    auto svtxseed = std::make_unique<SvtxTrackSeed_v3>();
    svtxseed->set_silicon_seed_index(si_id);
    svtxseed->set_tpc_seed_index(tpcid);

    // the intt and tpc crossings are in the seeds already, add the geometric crossing to the full seed
    std::vector<short int> crossing_list = getBestCrossing(tpcid, si_id);
    short int best_crossing = crossing_list[3];        // the fourth entry is the best crossing choice
    short int geometric_crossing_estimate = crossing_list[2];
    svtxseed->set_crossing_estimate(geometric_crossing_estimate);
    svtxseed->set_crossing(best_crossing);
    _svtx_seed_map->insert(svtxseed.get());

    if (Verbosity() > 1)
    {
      std::cout << "  combined seed id " << _svtx_seed_map->size() - 1 << " si id " << si_id << " tpc id " << tpcid
		<< " sil crossing " << crossing_list[0]
		<< " tpc crossing " << crossing_list[1]
		<< " estimate " << geometric_crossing_estimate
		<< " best crossing " << best_crossing
		<< std::endl;
    }
  }

  // Also make the unmatched TPC seeds into SvtxTrackSeeds
  for (auto tpcid : tpc_unmatched_set)
  {
    auto svtxseed = std::make_unique<SvtxTrackSeed_v3>();
    svtxseed->set_tpc_seed_index(tpcid);
    _svtx_seed_map->insert(svtxseed.get());

    if (Verbosity() > 1)
    {
      std::cout << "  converted unmatched TPC seed id " << _svtx_seed_map->size() - 1 << " tpc id " << tpcid << std::endl;
    }
  }

  if (Verbosity() > 0)
  {
    std::cout << "final svtx seed map size " << _svtx_seed_map->size() << std::endl;
  }

  if (Verbosity() > 1)
  {
    for (const auto &seed : *_svtx_seed_map)
    {
      seed->identify();
      std::cout << std::endl;
    }

    std::cout << "PHSiliconTpcTrackMatching::process_event(PHCompositeNode *topNode) Leaving process_event" << std::endl;
  }
  m_event++;
  return Fun4AllReturnCodes::EVENT_OK;
}

short int PHSiliconTpcTrackMatching::findCrossingGeometrically(unsigned int tpcid, unsigned int si_id)
{
  // loop over all matches and check for ones with no INTT clusters in the silicon seed
  TrackSeed *si_track = _track_map_silicon->get(si_id);
  const short int crossing = si_track->get_crossing();
  const double si_z = TrackSeedHelper::get_z(si_track);

  TrackSeed *tpc_track = _track_map->get(tpcid);
  const double tpc_z = TrackSeedHelper::get_z(tpc_track);
  const short int tpc_crossing = tpc_track->get_crossing();

  // this is an initial estimate of the bunch crossing based on the z-mismatch of the seeds for this track
  double rounded_crossing_estimate = std::round(getBunchCrossing(tpcid, tpc_z - si_z));
  short int crossing_estimate = (short int) rounded_crossing_estimate;
  
  if (Verbosity() > 1)
  {
    std::cout << "findCrossing: "
              << " tpcid " << tpcid << " si_id " << si_id << " tpc_z " << tpc_z << " si_z " << si_z << " dz " << tpc_z - si_z
              << " INTT crossing " << crossing << " TPC crossing " << tpc_crossing << " crossing_estimate " << crossing_estimate << std::endl;
  }

  return crossing_estimate;
}

double PHSiliconTpcTrackMatching::getBunchCrossing(unsigned int trid, double z_mismatch)
{
  const double vdrift = _tGeometry->get_drift_velocity();  // cm/ns
  const double z_bunch_separation = sphenix_constants::time_between_crossings * vdrift; // cm

  // The sign of z_mismatch will depend on which side of the TPC the tracklet is in
  TrackSeed *track = _track_map->get(trid);

  // crossing
  double crossings = z_mismatch / z_bunch_separation;

  // Check the TPC side for the first cluster in the track
  unsigned int side = 10;
  std::set<short int> side_set;
  for (TrackSeed::ConstClusterKeyIter iter = track->begin_cluster_keys();
       iter != track->end_cluster_keys();
       ++iter)
  {
    TrkrDefs::cluskey cluster_key = *iter;
    unsigned int trkrid = TrkrDefs::getTrkrId(cluster_key);
    if (trkrid == TrkrDefs::tpcId)
    {
      const unsigned int this_side = TpcDefs::getSide(cluster_key);
      if (side == 10)
      {
        side = this_side;  // use the first TPC cluster, consistent with checkZMatches
      }
      side_set.insert(this_side);
    }
  }

  if (side == 10)
  {
    return std::numeric_limits<short>::max();
  }

  if (side_set.size() == 2 && Verbosity() > 1)
  {
    std::cout << "     WARNING: tpc seed " << trid << " changed TPC sides, "
              << "  using side of first cluster " << side << std::endl;
  }

  // if side = 1 (north, +ve z side), a positive t0 will make the cluster late relative to true z, so it will look like z is less positive
  // so a negative z mismatch for side 1 means a positive t0, and positive crossing, so reverse the sign for side 1
  if (side == 1)
  {
    crossings *= -1.0;
  }

  if (Verbosity() > 1)
  {
    std::cout << "  gettrackid " << trid << " side " << side << " z_mismatch " << z_mismatch << " crossings " << crossings << std::endl;
  }

  return crossings;
}

int PHSiliconTpcTrackMatching::End(PHCompositeNode * /*unused*/)
{
  if(_test_windows)
  {
  _file->cd();
  _tree->Write();
  _file->Close();
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int PHSiliconTpcTrackMatching::GetNodes(PHCompositeNode *topNode)
{
  //---------------------------------
  // Get additional objects off the Node Tree
  //---------------------------------

  _cluster_crossing_map = findNode::getClass<TrkrClusterCrossingAssoc>(topNode, "TRKR_CLUSTERCROSSINGASSOC");
  if (!_cluster_crossing_map)
  {
    //std::cout << PHWHERE << " ERROR: Can't find TRKR_CLUSTERCROSSINGASSOC " << std::endl;
    // return Fun4AllReturnCodes::ABORTEVENT;
  }

  _track_map_silicon = findNode::getClass<TrackSeedContainer>(topNode, _silicon_track_map_name);
  if (!_track_map_silicon)
  {
    std::cout << PHWHERE << " ERROR: Can't find SiliconTrackSeedContainer " << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  _track_map = findNode::getClass<TrackSeedContainer>(topNode, _track_map_name);
  if (!_track_map)
  {
    std::cout << PHWHERE << " ERROR: Can't find " << _track_map_name << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  _svtx_seed_map = findNode::getClass<TrackSeedContainer>(topNode, "SvtxTrackSeedContainer");
  if (!_svtx_seed_map)
  {
    std::cout << "Creating node SvtxTrackSeedContainer" << std::endl;
    /// Get the DST Node
    PHNodeIterator iter(topNode);
    PHCompositeNode *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));

    /// Check that it is there
    if (!dstNode)
    {
      std::cout << "DST Node missing, quitting" << std::endl;
      throw std::runtime_error("failed to find DST node in PHActsSourceLinks::createNodes");
    }

    /// Get the tracking subnode
    PHNodeIterator dstIter(dstNode);
    PHCompositeNode *svtxNode = dynamic_cast<PHCompositeNode *>(dstIter.findFirst("PHCompositeNode", "SVTX"));

    /// Check that it is there
    if (!svtxNode)
    {
      svtxNode = new PHCompositeNode("SVTX");
      dstNode->addNode(svtxNode);
    }

    _svtx_seed_map = new TrackSeedContainer_v1();
    PHIODataNode<PHObject> *node = new PHIODataNode<PHObject>(_svtx_seed_map, "SvtxTrackSeedContainer", "PHObject");
    svtxNode->addNode(node);
  }

  _cluster_map = findNode::getClass<TrkrClusterContainer>(topNode, _cluster_map_name);
  if (!_cluster_map)
  {
    std::cout << PHWHERE << " ERROR: Can't find node " <<_cluster_map_name << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  _tGeometry = findNode::getClass<ActsGeometry>(topNode, "ActsGeometry");
  if (!_tGeometry)
  {
    std::cout << PHWHERE << "Error, can't find acts tracking geometry" << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

void PHSiliconTpcTrackMatching::findEtaPhiMatches(
    std::set<unsigned int> &tpc_matched_set,
    std::set<unsigned int> &tpc_unmatched_set,
    std::multimap<unsigned int, unsigned int> &tpc_matches)
{
  // silicon seed quantities, computed once per event
  struct SiSeedPars
  {
    double eta{0}, phi{0};
    Acts::Vector3 pos{0, 0, 0};
    float px{0}, py{0}, pz{0};
    int q{0};
    int nmvtx{3};
  };
  std::vector<SiSeedPars> si_pars;
  if (!_zero_field)
  {
    si_pars.resize(_track_map_silicon->size());
    for (unsigned int i = 0; i < _track_map_silicon->size(); ++i)
    {
      TrackSeed *seed = _track_map_silicon->get(i);
      if (!seed) { continue; }
      auto &p = si_pars[i];
      p.eta = seed->get_eta();
      p.phi = seed->get_phi();
      p.pos = TrackSeedHelper::get_xyz(seed);
      p.px = seed->get_px();
      p.py = seed->get_py();
      p.pz = seed->get_pz();
      p.q = seed->get_charge();
      p.nmvtx = _use_few_mvtx_windows ? count_mvtx_clusters(seed) : 3;
    }
  }

  // loop over the TPC track seeds
  for (unsigned int phtrk_iter = 0;
       phtrk_iter < _track_map->size();
       ++phtrk_iter)
  {
    _tracklet_tpc = _track_map->get(phtrk_iter);
    if (!_tracklet_tpc)
    {
      continue;
    }

    unsigned int tpcid = phtrk_iter;
    if (Verbosity() > 1)
    {
      std::cout
          << __LINE__
          << ": Processing seed itrack: " << tpcid
          << ": nhits: " << _tracklet_tpc->size_cluster_keys()
          << ": Total tracks: " << _track_map->size()
          << ": phi: " << _tracklet_tpc->get_phi()
          << std::endl;
    }

    double tpc_phi;
    double tpc_eta;
    double tpc_pt;
    float tpc_px;
    float tpc_py;
    float tpc_pz;
    int tpc_q;
    short int tpc_crossing = -999;
    Acts::Vector3 tpc_pos;
    if (_zero_field) {
      auto cluster_list = getTrackletClusterList(_tracklet_tpc);

      Acts::Vector3  mom;
      bool ok_track;

      std::tie(ok_track, tpc_phi, tpc_eta, tpc_pt, tpc_pos, mom) =
        TrackFitUtils::zero_field_track_params(_tGeometry, _cluster_map, cluster_list);
      if (!ok_track)
      {
        // keep the tpc seed for fitting, as for any unmatched seed
        tpc_unmatched_set.insert(tpcid);
        continue;
      }
      tpc_px = mom.x();
      tpc_py = mom.y();
      tpc_pz = mom.z();
      tpc_q = -100;
    } else {
      tpc_phi = _tracklet_tpc->get_phi();
      tpc_eta = _tracklet_tpc->get_eta();
      tpc_pt = std::abs(1. / _tracklet_tpc->get_qOverR()) * (0.3 / 100.) * fieldstrength;

      tpc_crossing = _tracklet_tpc->get_crossing();

      tpc_pos = TrackSeedHelper::get_xyz(_tracklet_tpc);

      tpc_px = _tracklet_tpc->get_px();
      tpc_py = _tracklet_tpc->get_py();
      tpc_pz = _tracklet_tpc->get_pz();

      tpc_q = _tracklet_tpc->get_charge();
    }

    bool is_posQ = (tpc_q>0.);

    if (Verbosity() > 8)
    {
      std::cout << " tpc stub: " << tpcid << " tpc crossing " << tpc_crossing << " eta " << tpc_eta << " phi " << tpc_phi << " pt " << tpc_pt << " tpc z " << TrackSeedHelper::get_z(_tracklet_tpc) << std::endl;
    }

    if (Verbosity() > 3)
    {
      std::cout << "TPC tracklet:" << std::endl;
      _tracklet_tpc->identify();
    }


    bool matched = false;

    // Now search the silicon track list for a match in eta and phi
    for (unsigned int phtrk_iter_si = 0;
         phtrk_iter_si < _track_map_silicon->size();
         ++phtrk_iter_si)
    {
      _tracklet_si = _track_map_silicon->get(phtrk_iter_si);
      if (!_tracklet_si)
      {

        continue;
      }

      double si_phi;
      double si_eta;
      double si_pt;
      float si_px;
      float si_py;
      float si_pz;
      int si_q;
      Acts::Vector3 si_pos;
      if (_zero_field) {
      auto cluster_list = getTrackletClusterList(_tracklet_si);

      Acts::Vector3  mom;
      bool ok_track;

      std::tie(ok_track, si_phi, si_eta, si_pt, si_pos, mom) =
        TrackFitUtils::zero_field_track_params(_tGeometry, _cluster_map, cluster_list);
      if (!ok_track) { continue; }
        si_px = mom.x();
        si_py = mom.y();
        si_pz = mom.z();
        si_q = -100;
      } else {
        const auto &p = si_pars[phtrk_iter_si];
        si_eta = p.eta;
        si_phi = p.phi;
        si_pos = p.pos;
        si_px = p.px;
        si_py = p.py;
        si_pz = p.pz;
        si_q = p.q;
      }
      int si_crossing = _tracklet_si->get_crossing();
      unsigned int siid = phtrk_iter_si;

      if(_test_windows)
      {
        float data[] = {
          (float) m_event, (float) si_crossing,
          (float) si_q, (float) si_phi, (float) si_eta, (float) si_pos.x(), (float) si_pos.y(), (float) si_pos.z(), si_px, si_py, si_pz,
          (float) tpc_q, (float) tpc_phi, (float) tpc_eta, (float) tpc_pos.x(), (float) tpc_pos.y(), (float) tpc_pos.z(), tpc_px, tpc_py, tpc_pz,
          (float) tpcid, (float) siid
	};
        _tree->Fill(data);
      }

      // silicon seeds with fewer than three MVTX clusters can have their own windows
      const bool few_mvtx = _use_few_mvtx_windows && (_zero_field ? count_mvtx_clusters(_tracklet_si) : si_pars[phtrk_iter_si].nmvtx) < 3;
      auto &wdeta = few_mvtx ? window_deta_few_mvtx : window_deta;
      auto &wdx = few_mvtx ? window_dx_few_mvtx : window_dx;
      auto &wdy = few_mvtx ? window_dy_few_mvtx : window_dy;
      const double deta_min = few_mvtx ? _deltaeta_min_few_mvtx : _deltaeta_min;
      bool eta_match = false;
      if (wdeta.in_window(is_posQ, tpc_pt, tpc_eta, si_eta))
      { // NOLINT(bugprone-branch-clone)
        eta_match = true;
      }
      else if (std::abs(tpc_eta-si_eta) < deta_min)
      {
	eta_match = true;
      }
      if (!eta_match)
      {
        continue;
      }

      bool position_match = false;
      if (wdx.in_window(is_posQ, tpc_pt, tpc_pos.x(), si_pos.x())
       && wdy.in_window(is_posQ, tpc_pt, tpc_pos.y(), si_pos.y()))
      {
        position_match = true;
      }
      if (!position_match)
      {
        continue;
      }

      bool phi_match = false;
      if (window_dphi.in_window(is_posQ, tpc_pt, tpc_phi, si_phi))
      {
        phi_match = true;
        // if phi fails, account for case where |tpc_phi-si_phi|>PI
      } else if (std::abs(tpc_phi-si_phi)>M_PI) {
        auto tpc_phi_wrap = tpc_phi;
        if ((tpc_phi_wrap - si_phi) > M_PI) {
          tpc_phi_wrap -= 2*M_PI;
        } else {
          tpc_phi_wrap += 2*M_PI;
        }
        phi_match = window_dphi.in_window(is_posQ, tpc_pt, tpc_phi_wrap, si_phi);
      }
      if (!phi_match)
      {
        continue;
      }

      if (Verbosity() > 3)
      {
        std::cout << " testing for a match for TPC track " << tpcid << " with pT " << _tracklet_tpc->get_pt()
             << " and eta " << _tracklet_tpc->get_eta() << " with Si track " << siid << " with crossing " << _tracklet_si->get_crossing() << std::endl;
        std::cout << " tpc_phi " << tpc_phi << " si_phi " << si_phi << " dphi " << tpc_phi - si_phi << " phi search " << _phi_search_win << " tpc_eta " << tpc_eta
             << " si_eta " << si_eta << " deta " << tpc_eta - si_eta << " eta search " << _eta_search_win  << std::endl;
        std::cout << "      tpc x " << tpc_pos.x() << " si x " << si_pos.x() << " tpc y " << tpc_pos.y() << " si y " << si_pos.y() << " tpc_z " << tpc_pos.z() << " si z " << si_pos.z() << std::endl;
        std::cout << "      x search " << _x_search_win  << " y search " << _y_search_win << " z search " << _z_search_win << std::endl;
      }

      // got a match, add to the list
      // These stubs are matched in eta, phi, x and y already
      matched = true;
      tpc_matches.insert(std::make_pair(tpcid, siid));
      tpc_matched_set.insert(tpcid);

      if (Verbosity() > 1)
      {
        std::cout << " found a match for TPC track " << tpcid << " with Si track " << siid << std::endl;
        std::cout << "          tpc_phi " << tpc_phi << " si_phi " << si_phi << " phi_match " << phi_match
             << " tpc_eta " << tpc_eta << " si_eta " << si_eta << " eta_match " << eta_match << std::endl;
        std::cout << "      tpc x " << tpc_pos.x() << " si x " << si_pos.x() << " tpc y " << tpc_pos.y() << " si y " << si_pos.y() << " tpc_z " << tpc_pos.z() << " si z " << si_pos.z() << std::endl;
      }

      // temporary!
      if (_test_windows && Verbosity() > 1)
      {
        std::cout << " Try_silicon: crossing" << si_crossing <<  "  pt " << tpc_pt << " tpc_phi " << tpc_phi << " si_phi " << si_phi << " dphi " << tpc_phi - si_phi <<  "   si_q" << si_q << "   tpc_q" << tpc_q
             << " tpc_eta " << tpc_eta << " si_eta " << si_eta << " deta " << tpc_eta - si_eta << " tpc_x " << tpc_pos.x() << " tpc_y " << tpc_pos.y() << " tpc_z " << tpc_pos.z()
             << " dx " << tpc_pos.x() - si_pos.x() << " dy " << tpc_pos.y() - si_pos.y() << " dz " << tpc_pos.z() - si_pos.z()
			 << std::endl;
      }

    }
    // if no match found, keep tpc seed for fitting
    if (!matched)
    {
      if (Verbosity() > 1)
      {
        std::cout << "inserted unmatched tpc seed " << tpcid << std::endl;
      }
      tpc_unmatched_set.insert(tpcid);
    }
  }

  return;
}
void PHSiliconTpcTrackMatching::checkZMatches(
    std::multimap<unsigned int, unsigned int> &tpc_matches,
    std::multimap<unsigned int, unsigned int> &bad_map)
{
  // for _pp_mode=false, assume zero crossings for all track matches
  // for _pp_mode=true, do crossing correction on track position z according to side and vdrift
  // z matching criteria follows window_z
  // there is a dz threshold cut to avoid window_z blow up at low pT
  
  float vdrift = _tGeometry->get_drift_velocity();

  for (auto [tpcid, si_id] : tpc_matches)
  {
    TrackSeed *tpc_track = _track_map->get(tpcid);
    TrackSeed *si_track = _track_map_silicon->get(si_id);

    float tpc_pt;
    float tpc_z;
    float si_z;
    int tpc_q;
    if (_zero_field) {
      auto cluster_list_tpc = getTrackletClusterList(tpc_track);
      auto cluster_list_si = getTrackletClusterList(si_track);

      const auto tpc_params = TrackFitUtils::zero_field_track_params(_tGeometry, _cluster_map, cluster_list_tpc);
      const auto si_params = TrackFitUtils::zero_field_track_params(_tGeometry, _cluster_map, cluster_list_si);
      if (!std::get<0>(tpc_params) || !std::get<0>(si_params)) { continue; }

      tpc_pt = std::get<3>(tpc_params);
      tpc_z = std::get<4>(tpc_params).z();
      tpc_q = -100;

      si_z = std::get<4>(si_params).z();
    } else {
      tpc_pt = std::abs(1. / tpc_track->get_qOverR()) * (0.3 / 100.) * fieldstrength;
      tpc_z = TrackSeedHelper::get_z(tpc_track);
      tpc_q = tpc_track->get_charge();
      si_z = TrackSeedHelper::get_z(si_track);
    }

    // get TPC side from one of the TPC clusters
    std::vector<TrkrDefs::cluskey> temp_clusters = getTrackletClusterList(tpc_track);
    if(temp_clusters.empty()) { continue; }
    unsigned int this_side = TpcDefs::getSide(temp_clusters[0]);

    bool is_posQ = (tpc_q>0.);

    auto &wdz = (_use_few_mvtx_windows && count_mvtx_clusters(si_track) < 3) ? window_dz_few_mvtx : window_dz;
    bool z_match = false;

    std::vector<short int> crossing_list = getBestCrossing(tpcid, si_id);
    short int crossing = crossing_list[3];        // the fourth entry is the best crossing choice
    if(crossing == std::numeric_limits<short>::max()) { continue; }  // no INTT or TPC crossing, maybe can recover in the fitter using geometric crossing - don't delete
    
    float z_mismatch = tpc_z - si_z;
    float tpc_z_corrected = TpcClusterZCrossingCorrection::correctZ(tpc_z, this_side, crossing);
    float z_mismatch_corrected = tpc_z_corrected - si_z;
    
    if(_pp_mode)
      {
	if (wdz.in_window(is_posQ, tpc_pt, tpc_z_corrected, si_z) && (std::abs(z_mismatch_corrected) < _crossing_deltaz_max))
	{ //NOLINT(bugprone-branch-clone)
	    z_match = true;
	  }
	else if (std::abs(z_mismatch_corrected) < _crossing_deltaz_min)
	  {
	    z_match = true;
	  }
      }
    else
      {
	if (wdz.in_window(is_posQ, tpc_pt, tpc_z, si_z) && (std::abs(z_mismatch) < _crossing_deltaz_max))
	  { //NOLINT(bugprone-branch-clone)
	    z_match = true;
	  }
	else if (std::abs(z_mismatch) < _crossing_deltaz_min)
	  {
	    z_match = true;
	  }
      }
      
    if (z_match)
      {
	if (Verbosity() > 1)
	  {
	    std::cout << "  Success:  crossing " << crossing << " INTT crossing " << si_track->get_crossing()
		      << " TPC crossing " << tpc_track->get_crossing()
		      << " tpcid " << tpcid << " si id " << si_id
		      << " tpc z " << tpc_z << " si z " << si_z << " z_mismatch " << z_mismatch << "tpc z corrected " << tpc_z_corrected
		      << " z_mismatch_corrected " << z_mismatch_corrected << " drift velocity " << vdrift << std::endl;
	  }
      }
    else
      {
	if (Verbosity() > 1)
	  {
	    std::cout << "  FAILURE:  crossing " << crossing << " INTT crossing " << si_track->get_crossing()
		      << " TPC crossing " <<  tpc_track->get_crossing() << " tpcid " << tpcid << " si id " << si_id
		      << " tpc z " << tpc_z << " si z " << si_z << " z_mismatch " << z_mismatch << "tpc_z_corrected " << tpc_z_corrected
		      << " z_mismatch_corrected " << z_mismatch_corrected << std::endl;
	  }
	
	bad_map.insert(std::make_pair(tpcid, si_id));
      }
  }
  
  // remove bad entries from tpc_matches
  for (auto [tpcid, si_id] : bad_map)
  {
    // Have to iterate over tpc_matches and examine each pair to find the one matching bad_map
    // this logic works because we call the equal range on vertex_map for every id_pair
    // so we only delete one entry per equal range call
    auto ret = tpc_matches.equal_range(tpcid);
    for (auto it = ret.first; it != ret.second; ++it)
    {
      if (it->first == tpcid && it->second == si_id)
      {
        if (Verbosity() > 1)
        {
          std::cout << "                        erasing tpc_matches entry for tpcid " << tpcid << " si_id " << si_id << std::endl;
        }
        tpc_matches.erase(it);
        break;  // the iterator is no longer valid
      }
    }
  }

  return;
}

std::vector<short int>  PHSiliconTpcTrackMatching::getBestCrossing(unsigned int tpcid, unsigned int si_id)
{
  // returns vector containing (intt,tpc,geometric,best) crossing list 
  
  TrackSeed *tpc_track = _track_map->get(tpcid);
  TrackSeed *si_track = _track_map_silicon->get(si_id);

  std::vector<short int> crossing_list;  
  short int intt_crossing = si_track->get_crossing();
  short int tpc_crossing = tpc_track->get_crossing();
  short int geom_crossing = findCrossingGeometrically(tpcid, si_id);
  crossing_list.emplace_back(intt_crossing);
  crossing_list.emplace_back(tpc_crossing);
  crossing_list.emplace_back(geom_crossing);

  // get the best crossing reference for this track
  
  short int crossing = std::numeric_limits<short>::max();

  // discard the track if there is no input crossing, or no geometric reference
  if ((intt_crossing == std::numeric_limits<short>::max() && tpc_crossing == std::numeric_limits<short>::max()) || geom_crossing == std::numeric_limits<short>::max())
    {
      crossing_list.emplace_back(crossing);
      return crossing_list;
    }

  // decision tree
  if(intt_crossing == tpc_crossing)
    {
      crossing = intt_crossing;
    }
  else 
    {
      const int inttdiff = intt_crossing - geom_crossing;
      const int tpcdiff = tpc_crossing - geom_crossing;
      if( std::abs(inttdiff) < _max_crossing_diff || std::abs(tpcdiff) < _max_crossing_diff )
	{
	  crossing = ( std::abs(inttdiff) < std::abs(tpcdiff) ) ? (intt_crossing) : (tpc_crossing);
	}
    }

  // special cases, default to false, set from macro
  if(_use_silicon_crossing_only)
    {
      crossing = intt_crossing;
    }
  else if(_use_tpc_crossing_only)
    {
      crossing = tpc_crossing;
    }
  
  crossing_list.emplace_back(crossing);

  return crossing_list;
}

std::vector<TrkrDefs::cluskey> PHSiliconTpcTrackMatching::getTrackletClusterList(TrackSeed* tracklet)
{
  std::vector<TrkrDefs::cluskey> cluskey_vec;
  for (auto clusIter = tracklet->begin_cluster_keys();
       clusIter != tracklet->end_cluster_keys();
       ++clusIter)
  {
    auto key = *clusIter;
    auto *cluster = _cluster_map->findCluster(key);
    if (!cluster)
    {
      if(Verbosity() > 1)
      {
        std::cout << PHWHERE << "Failed to get cluster with key " << key << std::endl;
      }
      continue;
    }

    /// Make a safety check for clusters that couldn't be attached to a surface
    auto surf = _tGeometry->maps().getSurface(key, cluster);
    if (!surf)
    {
      continue;
    }

    // drop some bad layers in the TPC completely
    unsigned int layer = TrkrDefs::getLayer(key);
    if (layer == 7 || layer == 22 || layer == 23 || layer == 38 || layer == 39)
    {
      continue;
    }

    cluskey_vec.push_back(key);
  }  // end loop over clusters for this track
  return cluskey_vec;
}
