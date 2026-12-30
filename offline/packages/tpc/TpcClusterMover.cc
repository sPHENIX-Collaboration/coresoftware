/*!
 * \file TpcClusterMover.cc
 * \brief moves distortion corrected clusters back to their TPC surface
 * \author Tony Frawley, April 2022
 */

#include "TpcClusterMover.h"

#include <fun4all/Fun4AllReturnCodes.h>
#include <trackbase/TpcDefs.h>
#include <trackbase/TrackFitUtils.h>
#include <trackbase/TrkrCluster.h>
#include <trackbase/TrkrClusterContainer.h>

#include <g4detectors/PHG4TpcGeom.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHDataNode.h>
#include <phool/PHNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <climits>
#include <cmath>
#include <iostream>
#include <stdexcept>

namespace
{
  [[maybe_unused]] std::ostream& operator<<(std::ostream& out, const Acts::Vector3& v)
  {
    out << "(" << v.x() << ", " << v.y() << ", " << v.z() << ")";
    return out;
  }
}  // namespace

void TpcClusterMover::initialize_geometry(ActsGeometry* tGeometry, PHCompositeNode* topNode)
{

  if (!tGeometry)
  {
    std::cout << PHWHERE << " Failed to get ActsGeometry cannot continue - quit!" << std::endl;
    exit(1);
  }

  _topNode = topNode;
  _tGeometry = tGeometry;
}

//____________________________________________________________________________..
std::vector<std::pair<TrkrDefs::cluskey, std::pair<Surface, Acts::Vector3>>> TpcClusterMover::processTrack(const std::vector<std::pair<TrkrDefs::cluskey, Acts::Vector3>>& global_in) const
{
  // Preserve node lookup for callers using the original interface.
  auto* cluster_map = findNode::getClass<TrkrClusterContainer>(_topNode, "TRKR_CLUSTER_SEED");
  if (!cluster_map)
  {
    cluster_map = findNode::getClass<TrkrClusterContainer>(_topNode, "TRKR_CLUSTER");
    if (!cluster_map)
    {
      std::cout << PHWHERE << " Did not find TRKR_CLUSTER_SEED or TRKR_CLUSTER nodes, quit." << std::endl;
      exit(1);
    }
  }

  return processTrack(global_in, cluster_map);
}

//____________________________________________________________________________..
std::vector<std::pair<TrkrDefs::cluskey, std::pair<Surface, Acts::Vector3>>>
TpcClusterMover::processTrack(
    const std::vector<std::pair<TrkrDefs::cluskey, Acts::Vector3>>& global_in,
    TrkrClusterContainer* cluster_map) const
{
  if (!cluster_map || !_tGeometry)
  {
    throw std::runtime_error(
        "TpcClusterMover::processTrack - missing cluster container or geometry");
  }

  // Get the global positions of the TPC clusters for this track, already corrected for distortions, and move them to the surfaces
  // The input object contains all clusters for the track in world coordinates
  // The surface radii are in global coordinates. Needed because we are dealing with aligned surfaces

  const auto& surfMaps = _tGeometry->maps();

  std::vector<std::pair<TrkrDefs::cluskey, std::pair<Surface, Acts::Vector3>>> global_moved;

  std::vector<Acts::Vector3> tpc_global_vec;
  std::vector<Surface> tpc_surface_vec;
  std::vector<TrkrDefs::cluskey> tpc_cluskey_vec;

  for (const auto& [ckey, global] : global_in)
  {
    auto* cluster = cluster_map->findCluster(ckey);
    if (!cluster)
    {
      continue;
    }
    auto surface = surfMaps.getSurface(ckey, cluster);
    if (!surface)
    {
      continue;
    }
    
    const auto trkrid = TrkrDefs::getTrkrId(ckey);
    if (trkrid == TrkrDefs::tpcId)
    {
      tpc_cluskey_vec.push_back(ckey);
      tpc_surface_vec.push_back(surface);
      tpc_global_vec.push_back(global);
    }
    else
    {
      // si clusters stay where they are
      global_moved.emplace_back(ckey, std::make_pair(surface, global));
    }
  }

  // need at least 3 clusters to fit a circle
  if (tpc_global_vec.size() < 3)
  {
    if (_verbosity > 0)
    {
      std::cout << "  -- skip this tpc track, not enough clusters: " << tpc_global_vec.size() << std::endl;
    }
    for(unsigned int i=0;i<tpc_global_vec.size();++i)
      {
	global_moved.emplace_back(tpc_cluskey_vec[i], std::make_pair(tpc_surface_vec[i], tpc_global_vec[i]));
      }
    return global_moved;
  }

  std::vector<float> fitpars = TrackFitUtils::fitClusters(tpc_global_vec, tpc_cluskey_vec, false);

  // punt if fit failed
  if (fitpars.size() < 5)
  {
    if (_verbosity > 1)
    {
      std::cout << PHWHERE << "Warning: fit failed, return input positions. " << std::endl;
    }
    for(unsigned int i=0;i<tpc_global_vec.size();++i)
      {
	global_moved.emplace_back(tpc_cluskey_vec[i], std::make_pair(tpc_surface_vec[i], tpc_global_vec[i]));
      }
    return global_moved;
  }

  // Now we need to move each TPC cluster associated with this track to the readout surface radius
  for (unsigned int i = 0; i < tpc_global_vec.size(); ++i)
  {
    TrkrDefs::cluskey cluskey = tpc_cluskey_vec[i];
    Acts::Vector3 global = tpc_global_vec[i];
        
    // get target surface radius in global coordinates
    auto* cluster = cluster_map->findCluster(cluskey);
    if (!cluster)
    {
      continue;
    }
    auto surface = surfMaps.getSurface(cluskey, cluster);
    if (!surface)
    {
      continue;
    }

    // Find the intersection of the helix fitted to the global cluster positions with
    // the surface associated with this cluster key
    TrkrDefs::subsurfkey sskey = cluster->getSubSurfKey();
    Acts::Vector3 global_new = global;
    TrkrDefs::subsurfkey new_subsurfkey = sskey;
    Surface new_surface = surface;
    
    bool ret = get_moved_position(cluskey, cluster, fitpars, global, global_new, new_subsurfkey, new_surface);

    // handle failures
    if (!ret)
    {
      global_moved.emplace_back(cluskey, std::make_pair(surface, global));
      if (_verbosity > 1)
      {
        std::cout << PHWHERE << "Warning: get_moved_position failed, use input position. " << std::endl;
      }
      continue;
    }

    // sskey changed, check that the new assignment is stable 
    if(new_subsurfkey != sskey)
      {
	TrkrDefs::subsurfkey check_subsurfkey = new_subsurfkey;
	TrkrDefs::hitsetkey hkey = TrkrDefs::getHitSetKeyFromClusKey(cluskey);
	const unsigned int surface_hint = new_subsurfkey;
	auto check_surf = _tGeometry->get_tpc_surface_from_coords(hkey, global_new, check_subsurfkey, surface_hint);
	if(check_subsurfkey != new_subsurfkey)
	  {
	    std::cout << "Warning - subsurface key check is inconsistent: original sskey " << sskey
		      << " new_sskey " << new_subsurfkey
		      << " check_sskey " << check_subsurfkey << std::endl;
	  }
      }

    global_moved.emplace_back(cluskey, std::make_pair(new_surface, global_new));    
  }
  return global_moved;
}

bool TpcClusterMover::get_moved_position(TrkrDefs::cluskey cluskey, TrkrCluster* cluster, std::vector<float>& fitpars, Acts::Vector3& global, Acts::Vector3& global_new, TrkrDefs::subsurfkey& new_subsurfkey, Surface& new_surface) const
{
  const auto& surfMaps = _tGeometry->maps();
  auto surface = surfMaps.getSurface(cluskey, cluster);
  if (!surface)
  {
    return false;
  }

  const Acts::Vector3 surf_intercept = TrackFitUtils::get_helix_surface_intersection(surface, fitpars, global, _tGeometry);

  // get circle position at cluster radius
  double cluster_radius = sqrt(global[0] * global[0] + global[1] * global[1]);
  double R = fitpars[0];
  double X0 = fitpars[1];
  double Y0 = fitpars[2];
  double x_start = 0.0;
  double y_start = 0.0;
  int ret = get_circle_circle_intersection(cluster_radius, R, X0, Y0, global[0], global[1], x_start, y_start);
  if (ret == Fun4AllReturnCodes::ABORTEVENT)
  {
    return false;  // skip to next cluster
  }
  // z projection is unique
  double A = fitpars[3];
  double B = fitpars[4];
  double z_start = B + A * cluster_radius;

  Acts::Vector3 start_point(x_start, y_start, z_start);

  // calculate dx, dy, dz along circle trajectory from cluster radius to surface radius
  double xnew = global[0] - (start_point.x() - surf_intercept.x());
  double ynew = global[1] - (start_point.y() - surf_intercept.y());
  double znew = global[2] - (start_point.z() - surf_intercept.z());

  global_new(0) = xnew;
  global_new(1) = ynew;
  global_new(2) = znew;

  // get the new subsurface key, moved global position, and return them, along with the surface 
  TrkrDefs::hitsetkey hkey = TrkrDefs::getHitSetKeyFromClusKey(cluskey);
  // the cluster stays at its surface or moves to a neighbour, so its present surface is the hint
  const unsigned int surface_hint = new_subsurfkey;
  new_surface = _tGeometry->get_tpc_surface_from_coords(hkey, global_new, new_subsurfkey, surface_hint);

  return true;
}

int TpcClusterMover::get_circle_circle_intersection(double target_radius, double R, double X0, double Y0, double xclus, double yclus, double& x, double& y) const
{
  // finds the intersection of the fitted circle with the cylinder having radius = target_radius
  const auto [xplus, yplus, xminus, yminus] = TrackFitUtils::circle_circle_intersection(target_radius, R, X0, Y0);

  // We only need to check xplus for failure, skip this TPC cluster in that case
  if (std::isnan(xplus))
  {
    {
      if (_verbosity > 1)
      {
        std::cout << " circle/circle intersection calculation failed, skip this cluster" << std::endl;
        std::cout << " target_radius " << target_radius << " fitted R " << R << " fitted X0 " << X0 << " fitted Y0 " << Y0 << std::endl;
      }
    }
    return Fun4AllReturnCodes::ABORTEVENT;  // skip to next cluster
  }

  // we can figure out which solution is correct based on the cluster position in the TPC
  if (fabs(xclus - xplus) < 5.0 && fabs(yclus - yplus) < 5.0)  // 5 cm, large and arbitrary
  {
    x = xplus;
    y = yplus;
  }
  else
  {
    x = xminus;
    y = yminus;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
