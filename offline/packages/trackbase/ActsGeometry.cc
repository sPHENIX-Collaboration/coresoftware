#include "ActsGeometry.h"
#include "TpcDefs.h"
#include "TrkrCluster.h"
#include "alignmentTransformationContainer.h"

#include <phool/sphenix_constants.h>

#include <Acts/Definitions/Algebra.hpp>

#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <Eigen/LU>

#include <cmath>
#include <iostream>
#include <map>
#include <memory>
#include <utility>
#include <vector>

namespace
{
  /// square
  template <class T>
  constexpr T square(const T& x)
  {
    return x * x;
  }

  /// get radius from coordinates
  template <class T>
  T radius(const T& x, const T& y)
  {
    return std::sqrt(square(x) + square(y));
  }
}  // namespace

//________________________________________________________________________________________________
Acts::Vector3 ActsGeometry::getGlobalPosition(TrkrDefs::cluskey key, TrkrCluster* cluster, short int crossing) const
{
  // note that crossing defaults to zero, if not supplied

  Acts::Vector3 glob;

  const auto trkrid = TrkrDefs::getTrkrId(key);
  if (trkrid == TrkrDefs::tpcId)
  {
    return getGlobalPositionTpc(key, cluster, crossing);
  }

  /// If silicon/TPOT, the transform is one-to-one since the surface is planar

  auto surface = m_surfMaps.getSurface(key, cluster);

  if (!surface)
  {
    std::cerr << "Couldn't identify cluster surface. Returning NAN"
              << std::endl;
    glob(0) = NAN;
    glob(1) = NAN;
    glob(2) = NAN;
    return glob;
  }

  Acts::Vector2 local(cluster->getLocalX(), cluster->getLocalY());
  Acts::Vector3 global;
  global = surface->localToGlobal(m_tGeometry.getGeoContext(),
                                  local * Acts::UnitConstants::cm,
                                  Acts::Vector3(1, 1, 1));
  global /= Acts::UnitConstants::cm;

  return global;
}

//________________________________________________________________________________________________
Acts::Vector3 ActsGeometry::getGlobalPositionTpc(const TrkrDefs::hitsetkey& hitsetkey,
const TrkrDefs::hitkey& hitkey, const float& phi, const float& rad,
const float& clockPeriod) const
{
  Acts::Vector3 glob;
  const auto trkrid = TrkrDefs::getTrkrId(hitsetkey);
  if (trkrid != TrkrDefs::tpcId)
  {
    std::cout << "ActsGeometry::getGlobalPositionTpc -  this is the wrong global transform for silicon or MM's clusters! Returning zero" << std::endl;
    return glob;
  }

  auto tbin = TpcDefs::getTBin(hitkey);
  double zdriftlength = tbin * clockPeriod * _drift_velocity;  // cm
  double zloc =  _max_driftlength / 2.0 - zdriftlength;                   // local z relative to surface center (for north side):
  unsigned int side = TpcDefs::getSide(hitsetkey);
  if (side == 0)
  {
    zloc = -zloc;
  }
  
  float surfaceZCenter = _max_driftlength/2.0 + _CM_halfwidth;
  
  auto x = rad * std::cos(phi);
  auto y = rad * std::sin(phi);
  auto z = surfaceZCenter + zloc;
  glob.x() = x;
  glob.y() = y;
  glob.z() = z;
  return glob;
}

//________________________________________________________________________________________________
Acts::Vector3 ActsGeometry::getGlobalPositionTpc(TrkrDefs::cluskey key, TrkrCluster* cluster, short int crossing) const
{
  Acts::Vector3 glob;

  // This method is for the TPC only
  const auto trkrid = TrkrDefs::getTrkrId(key);
  if (trkrid != TrkrDefs::tpcId)
  {
    std::cout << "ActsGeometry::getGlobalPositionTpc -  this is the wrong global transform for silicon or MM's clusters! Returning zero" << std::endl;
    return glob;
  }

  auto surface = m_surfMaps.getSurface(key, cluster);

  if (!surface)
  {
    std::cerr << "Couldn't identify cluster surface. Returning NAN"
              << std::endl;
    glob(0) = NAN;
    glob(1) = NAN;
    glob(2) = NAN;
    return glob;
  }

    // this corrects the local z for the crossing offset before transforming to global 
  Acts::Vector2 local = getLocalCoords(key, cluster, crossing);  // crossing correction applied to local z

  glob = surface->localToGlobal(m_tGeometry.getGeoContext(),
                                local * Acts::UnitConstants::cm,
                                Acts::Vector3(1, 1, 1));
  glob /= Acts::UnitConstants::cm;

  bool debugging = false;
  if(debugging)
    {
      // Leaving this here for now, since it gives comprehensive diagnostic info 
      
      unsigned int sskey = cluster->getSubSurfKey();
      unsigned int layer = TrkrDefs::getLayer(key);
      unsigned int side = TpcDefs::getSide(key);
      unsigned int sector = TpcDefs::getSectorId(key);

      bool align_flag = alignmentTransformationContainer::use_alignment;
      alignmentTransformationContainer::use_alignment = false;
      Acts::Vector3 ideal_center = surface->center(m_tGeometry.getGeoContext()) * 0.1;
      if(align_flag) {alignmentTransformationContainer::use_alignment = true; }
      
      Acts::Vector3 env_center = m_tpc_world_envelope_transform * ideal_center;
      Acts::Vector3 sensorCenter = surface->center(m_tGeometry.getGeoContext()) * 0.1;  // cm
      
      std::cout << "  layer " << layer << " side " << side << " sector " << sector << " sskey " << sskey
		<< "  aligned global: " << glob[0] << "  " << glob[1] << "  " << glob[2]  
		<< "  aligned surf: " << sensorCenter[0] << "  " << sensorCenter[1] << "  " << sensorCenter[2]
		<< "  ideal surf: " << ideal_center[0] << "  " << ideal_center[1] << "  " << ideal_center[2]
		<< "  env surf: " << env_center[0] << "  " << env_center[1] << "  " << env_center[2]
		<< std::endl;
    }
  
  return glob;
}

std::shared_ptr<const ActsGeometry::TpcSurfCache> ActsGeometry::getTpcSurfaceCache() const
{
  auto cache = m_tpcSurfCache.get();
  if (cache)
  {
    return cache;
  }
  // Built in full before it is published, so other threads see either no cache or a complete one.
  auto fresh = std::make_shared<TpcSurfCache>();
  for (const auto& [layer, surf_vec] : m_surfMaps.m_tpcSurfaceMap)
  {
    std::vector<TpcSurfInfo> layer_info(surf_vec.size());
    for (unsigned int isurf = 0; isurf < surf_vec.size(); ++isurf)
    {
      const Surface& this_surf = surf_vec[isurf];
      layer_info[isurf].side = (this_surf->center(m_tGeometry.getGeoContext()).z() > 0.0) ? 1 : 0;
      bool align_flag = alignmentTransformationContainer::use_alignment;
      alignmentTransformationContainer::use_alignment = false;
      auto surf_center_noalign = this_surf->center(m_tGeometry.getGeoContext());
      alignmentTransformationContainer::use_alignment = align_flag;
      Acts::Vector3 surf_center_envelope = transformTpcWorldToEnvelope(surf_center_noalign / 10.0) * 10.0;
      layer_info[isurf].phi = atan2(surf_center_envelope[1], surf_center_envelope[0]);
    }
    fresh->emplace(layer, std::move(layer_info));
  }
  m_tpcSurfCache.set(fresh);
  return fresh;
}

Surface ActsGeometry::get_tpc_surface_from_coords(
    TrkrDefs::hitsetkey hitsetkey,
    Acts::Vector3 cluster,
    TrkrDefs::subsurfkey& subsurfkey) const
{
  return get_tpc_surface_from_coords(hitsetkey, std::move(cluster), subsurfkey, NoSurfaceHint);
}

Surface ActsGeometry::get_tpc_surface_from_coords(
    TrkrDefs::hitsetkey hitsetkey,
    Acts::Vector3 cluster,
    TrkrDefs::subsurfkey& subsurfkey,
    unsigned int hint) const
{
  // This method finds the subsurface for global cluster positions

  unsigned int layer = TrkrDefs::getLayer(hitsetkey);
  unsigned int side = TpcDefs::getSide(hitsetkey);
  unsigned int sector = TpcDefs::getSectorId(hitsetkey);

  //    std::cout << " get_tpc_surface_from_coords: layer " << layer << " side " << side << " sector " << sector << std::endl;
    
  double surfStepPhi = m_tGeometry.tpcSurfStepPhi;
	
  // returns an iterator to all of the surfaces for this layer
  auto mapIter = m_surfMaps.m_tpcSurfaceMap.find(layer);

  if (mapIter == m_surfMaps.m_tpcSurfaceMap.end())
  {
    std::cout << "Error: hitsetkey not found in ActsGeometry::get_tpc_surface_from_coords, hitsetkey = "
              << hitsetkey << std::endl;
    return nullptr;
  }

  const auto& surf_vec = mapIter->second;
  unsigned int surf_index = 999;

  // convert global to mm for consistency with surface centers
  cluster *= 10.0;
  
  // Tilting the TPC leads to the surfaces not being sorted in phi in some layers, so the index cannot be calculated.
  // The side and the envelope phi of every surface center do not depend on the cluster and are cached.
  auto cache = getTpcSurfaceCache();
  auto cacheIter = cache->find(layer);
  if(cacheIter == cache->end() || cacheIter->second.size() != surf_vec.size())
    {
      // the surface list was changed without a call of a setter
      m_tpcSurfCache.set(nullptr);
      cache = getTpcSurfaceCache();
      cacheIter = cache->find(layer);
      if(cacheIter == cache->end() || cacheIter->second.size() != surf_vec.size())
	{
	  std::cout << "Error: surface cache is inconsistent in ActsGeometry::get_tpc_surface_from_coords, hitsetkey = "
		    << hitsetkey << std::endl;
	  return nullptr;
	}
    }
  const auto& info = cacheIter->second;

  // With a hint, the surfaces of the requested side within 2.5 phi steps of the hinted surface are tested first (pass 0).
  // Their result is accepted only if it is below half a phi step and the chosen surface lies within 1.5 steps of the hint,
  // so that both of its phi neighbours were tested with their own alignment transforms and are farther from the cluster.
  // A surface beyond those neighbours could only be closer if alignment rotated it by about one phi step relative to them.
  // In all other cases all surfaces of the side are tested (pass 1).
  // A caller without a hint gets one here: the surface of the requested side whose cached envelope phi is closest to
  // the cluster phi. It only selects which surfaces are tested first. The acceptance test below is the same as for a
  // hint from the caller, and all surfaces of the side are tested whenever it fails, so the result does not change.
  if(!(hint < surf_vec.size() && info[hint].side == side))
    {
      const double cluster_phi = std::atan2(cluster[1], cluster[0]);
      double best_dphi = 999.0;
      for(unsigned int isurf = 0; isurf < surf_vec.size(); ++isurf)
	{
	  if(info[isurf].side != side) { continue; }
	  double d = cluster_phi - info[isurf].phi;
	  if(d > M_PI) { d -= 2.0*M_PI; }
	  if(d < -M_PI) { d += 2.0*M_PI; }
	  if(std::abs(d) < best_dphi)
	    {
	      best_dphi = std::abs(d);
	      hint = isurf;
	    }
	}
    }
  const bool have_hint = hint < surf_vec.size() && info[hint].side == side;

  double min_dphi = 999.0;
  unsigned int min_surf_index = 999;
  for(int pass = (have_hint ? 0 : 1); pass < 2; ++pass)
  {
  if(pass == 1 && have_hint)
    {
      double dhint = 999.0;
      if(min_surf_index < surf_vec.size())
	{
	  dhint = info[hint].phi - info[min_surf_index].phi;
	  if(dhint > M_PI) { dhint -= 2.0*M_PI; }
	  if(dhint < -M_PI) { dhint += 2.0*M_PI; }
	}
      if(min_dphi < 0.5*surfStepPhi && std::abs(dhint) < 1.5*surfStepPhi) { break; }
      min_dphi = 999.0;
      min_surf_index = 999;
    }
  for(unsigned int isurf = 0; isurf < surf_vec.size(); ++isurf)
    {
      if(info[isurf].side != side) { continue; }
      if(pass == 0)
	{
	  double d = info[hint].phi - info[isurf].phi;
	  if(d > M_PI) { d -= 2.0*M_PI; }
	  if(d < -M_PI) { d += 2.0*M_PI; }
	  if(std::abs(d) > 2.5*surfStepPhi) { continue; }
	}
      const Surface& this_surf = surf_vec[isurf];

      // the cluster coordinates are in the sPHENIX frame, where the TPC is tilted and alignment
      // transforms are implemented. We must convert the cluster  to tpc envelope coordinates,
      // where we know where the fake surfaces are located.
      //    so, transform:  cluster_aligned->local->cluster_noalign->envelope
      
      Acts::Vector3 local = this_surf->localToGlobalTransform(m_tGeometry.getGeoContext()).inverse() * (cluster);
      // transform local to unaligned geometry (simulation) global
      bool align_flag = alignmentTransformationContainer::use_alignment;
      alignmentTransformationContainer::use_alignment = false;
      Acts::Vector3 cluster_noalign = this_surf->localToGlobalTransform(m_tGeometry.getGeoContext()) * (local);   
      if(align_flag)
	{
	  alignmentTransformationContainer::use_alignment = true;
	}
      
      // transform simulation geometry global to envelope coords
      Acts::Vector3 cluster_envelope = transformTpcWorldToEnvelope(cluster_noalign/10.0) * 10.0;  // transform needs cm
      
      double cluster_phi_envelope = atan2(cluster_envelope[1], cluster_envelope[0]);
      double surf_phi_envelope = info[isurf].phi;
      const double dphi = std::atan2(std::sin(cluster_phi_envelope - surf_phi_envelope), std::cos(cluster_phi_envelope - surf_phi_envelope));
      
      if(std::abs(dphi) < min_dphi)
	{
	  min_dphi = std::abs(dphi);
	  min_surf_index = isurf;
	}
    }
  }
  
  surf_index = min_surf_index;
  subsurfkey = min_surf_index;
  
  if(min_dphi > surfStepPhi)
    {
      // too large to be due to cluster uncertainty
      std::cout << "Error: surface not found in ActsGeometry::get_tpc_surface_from_coords "
		<< " layer " << layer << " side " << side << " sector " << sector
		<< " min_dphi " << min_dphi << " min_surf_index " << min_surf_index
		<< " cluster[0]  " << cluster[0] << " cluster[1] " << cluster[1] << " cluster[2] " << cluster[2] << " mm "
		<< " cluster phi " << atan2(cluster[1],cluster[0])
		<< " hitsetkey " << hitsetkey << std::endl;
      return nullptr;
    }
  
  return surf_vec[surf_index];
}

Surface ActsGeometry::get_clusterizer_tpc_surface(
    TrkrDefs::hitsetkey hitsetkey,
    Acts::Vector3 clus_envelope,
    TrkrDefs::subsurfkey& subsurfkey) const
{
  // This method finds the subsurface for the clusterizer so the key can be added to the cluster
  // The input cluster position is in envelope coordinates

  unsigned int layer = TrkrDefs::getLayer(hitsetkey);
  unsigned int side = TpcDefs::getSide(hitsetkey);
  unsigned int sector = TpcDefs::getSectorId(hitsetkey);

  double surfStepPhi = m_tGeometry.tpcSurfStepPhi;
  
  // returns an iterator to all of the surfaces for this layer
  auto mapIter = m_surfMaps.m_tpcSurfaceMap.find(layer);

  if (mapIter == m_surfMaps.m_tpcSurfaceMap.end())
  {
    std::cout << "Error: hitsetkey not found in ActsGeometry::get_tpc_surface_from_coords, hitsetkey = "
              << hitsetkey << std::endl;
    return nullptr;
  }

  const auto& surf_vec = mapIter->second;
  unsigned int surf_index = 999;

  // convert position to mm for consistency with surfaces
  clus_envelope *= 10.0;

  double clus_phi_envelope = atan2(clus_envelope[1], clus_envelope[0]);
      
  // Apparently, tilting the TPC leads to the surfaces not being sorted in phi in the outer layers
  // just test all surfaces in each layer for now
  double min_dphi = 999.0;
  unsigned int min_surf_index = 999;
  for(unsigned int isurf = 0; isurf < surf_vec.size(); ++isurf)
    {
      Surface this_surf = surf_vec[isurf];
      
      // get the surface center before alignment
      // leave the alignment flag the way you found it!
      Acts::Vector3 surf_center_noalign(0,0,0);
      Acts::Vector3 surf_center_local(0,0,0);
      if(alignmentTransformationContainer::use_alignment)
	{
	  alignmentTransformationContainer::use_alignment = false;
	  surf_center_noalign = this_surf->center(m_tGeometry.getGeoContext());
	  surf_center_local = this_surf->localToGlobalTransform(m_tGeometry.getGeoContext()).inverse() * (surf_center_noalign);
	  alignmentTransformationContainer::use_alignment = true;	  
	}
      else
	{
	  // this will be the case when called from the clusterizer, leave it alone 
	  surf_center_noalign = this_surf->center(m_tGeometry.getGeoContext());
	  surf_center_local = this_surf->localToGlobalTransform(m_tGeometry.getGeoContext()).inverse() * (surf_center_noalign);
	}

      // eliminate wrong side surfaces 
      unsigned int surf_side = 0;
      if(surf_center_noalign.z() > 0.0) { surf_side = 1; }
      if(surf_side != side) { continue; }

      
      // transform simulation geometry global to envelope coords
      Acts::Vector3 surf_center_envelope = transformTpcWorldToEnvelope(surf_center_noalign/10.0) * 10.0;    // transform uses cm
      double surf_phi_envelope = atan2(surf_center_envelope[1], surf_center_envelope[0]);  
      const double dphi = std::atan2(std::sin(clus_phi_envelope - surf_phi_envelope), std::cos(clus_phi_envelope - surf_phi_envelope));

      if(std::abs(dphi) < min_dphi)
	{
	  min_dphi = std::abs(dphi);
	  min_surf_index = isurf;
	}
    }
  
  surf_index = min_surf_index;
  subsurfkey = min_surf_index;
  
  if(min_dphi > surfStepPhi)
    {
      // too large to be due to cluster uncertainty
      std::cout << "Error: surface not found in ActsGeometry::get_clusterizer_tpc_surface "
		<< " layer " << layer << " side " << side << " sector " << sector
		<< " min_dphi " << min_dphi << " min_surf_index " << min_surf_index
		<< " cluster[0]  " << clus_envelope[0] << " cluster[1] " << clus_envelope[1] << " cluster[2] " << clus_envelope[2] << " mm "
		<< " cluster phi " << atan2(clus_envelope[1],clus_envelope[0])
		<< " hitsetkey " << hitsetkey << std::endl;
      return nullptr;
    }
  
  return surf_vec[surf_index];
}

//________________________________________________________________________________________________
Acts::Transform3 ActsGeometry::makeAffineTransform(Acts::Vector3 rot, Acts::Vector3 trans) const
{
  Acts::Transform3 actsAffine;

  Eigen::AngleAxisd alpha(rot(0), Eigen::Vector3d::UnitX());
  Eigen::AngleAxisd beta(rot(1), Eigen::Vector3d::UnitY());
  Eigen::AngleAxisd gamma(rot(2), Eigen::Vector3d::UnitZ());
  Eigen::Quaternion<double> q = gamma * beta * alpha;
  actsAffine.linear() = q.matrix();

  Eigen::Vector3d translation(trans(0), trans(1), trans(2));
  actsAffine.translation() = translation;

  return actsAffine;
}

//________________________________________________________________________________________________
Acts::Vector2 ActsGeometry::getLocalCoords(TrkrDefs::cluskey key, TrkrCluster* cluster) const
{
  short int crossing = 0;
  Acts::Vector2 local = getLocalCoords(key, cluster, crossing);
  return local;
}

  
//________________________________________________________________________________________________
Acts::Vector2 ActsGeometry::getLocalCoords(TrkrDefs::cluskey key, TrkrCluster* cluster, short int crossing) const
{
  Acts::Vector2 local;
  
  const auto trkrid = TrkrDefs::getTrkrId(key);
  if (trkrid == TrkrDefs::tpcId)
  {
    unsigned int side = TpcDefs::getSide(key);
    double crossing_tzero_correction = crossing * sphenix_constants::time_between_crossings;
    double tcorrected = cluster->getLocalY() +  _tpc_tzero + _sampa_tzero_bias - crossing_tzero_correction;
    double zdriftlength = tcorrected * _drift_velocity; 
    double zloc = _max_driftlength/2.0 - zdriftlength;         // local z relative to surface center (for north side):
    if (side == 0)
    {
      zloc = -zloc;
    }
    local(0) = cluster->getLocalX();
    local(1) = zloc;

    /*
    std::cout << " clust " << cluster->getLocalY() << " tpc tzero " << _tpc_tzero
              << " sampa tbias " << _sampa_tzero_bias
	      << " side " << side
	      << " crossing tzero correction " << crossing_tzero_correction << " corrected clust " << tcorrected
	      << " drift vel " << _drift_velocity 
	      << " crossing " << crossing << " crossing period " << sphenix_constants::time_between_crossings
	      << " maxdriftlength " << _max_driftlength << " zdriftlength " << zdriftlength << " zloc " << zloc << std::endl;
    */
    
  }
  else
  {
    local(0) = cluster->getLocalX();
    local(1) = cluster->getLocalY();
  }

  return local;
}

  Acts::Vector3  ActsGeometry::transformTpcWorldToEnvelope(const Acts::Vector3& world) const
  {
    Acts::Vector3 envelope = m_tpc_world_envelope_transform * world;

    return envelope;
  }

  Acts::Vector3  ActsGeometry::transformTpcEnvelopeToWorld(const Acts::Vector3& envelope) const
  {
    Acts::Vector3 world = m_tpc_world_envelope_transform.inverse() * envelope;

    return world;
  }
