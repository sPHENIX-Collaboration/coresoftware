#ifndef TRACKBASE_ACTSGEOMETRY_H
#define TRACKBASE_ACTSGEOMETRY_H

#include "ActsSurfaceMaps.h"

#include <Acts/Definitions/Units.hpp>

#include <limits>
#include <map>
#include <memory>
#include <mutex>
#include <utility>
#include <vector>

class TrkrCluster;

class ActsGeometry
{
 public:
  ~ActsGeometry() = default;

  void setGeometry(const ActsTrackingGeometry& tGeometry)
  {
    m_tGeometry = tGeometry;
    resetTpcSurfaceCache();
  }

  void setSurfMaps(const ActsSurfaceMaps& surfMaps)
  {
    m_surfMaps = surfMaps;
    resetTpcSurfaceCache();
  }

  //! const accessor
  const ActsTrackingGeometry& geometry() const
  {
    return m_tGeometry;
  }

  //! mutable accessor
  ActsTrackingGeometry& geometry()
  {
    return m_tGeometry;
  }

  //! const accessor
  const ActsSurfaceMaps& maps() const
  {
    return m_surfMaps;
  }

  //! mutable accessor
  ActsSurfaceMaps& maps()
  {
    return m_surfMaps;
  }

  void set_drift_velocity(double vd) { _drift_velocity = vd; }
  void set_max_driftlength(double val) { _max_driftlength = val; }
  void set_CM_halfwidth(double val) { _CM_halfwidth = val; }
  void set_tpc_tzero(double tz) { _tpc_tzero = tz; }
  void set_sampa_tzero_bias(double tzb) { _sampa_tzero_bias = tzb; }
  void set_tpc_world_envelope_transform(Acts::Transform3 transf)
  {
    m_tpc_world_envelope_transform = transf;
    resetTpcSurfaceCache();
  }

  double get_tpc_tzero() const { return _tpc_tzero; }
  double get_sampa_tzero_bias() const { return _sampa_tzero_bias; }
  double get_max_driftlength() { return _max_driftlength; }
  double get_CM_halfwidth() { return _CM_halfwidth; }
  double get_drift_velocity() const { return _drift_velocity; }

  Acts::Vector3 getGlobalPosition(
      TrkrDefs::cluskey key,
      TrkrCluster* cluster,
      short int crossing = 0) const;

  Acts::Vector3 getGlobalPositionTpc(
      TrkrDefs::cluskey key,
      TrkrCluster* cluster,
      short int crossing = 0) const;

  Acts::Vector3 getGlobalPositionTpc(
      const TrkrDefs::hitsetkey& hitsetkey, const TrkrDefs::hitkey& hitkey, const float& phi, const float& rad,
      const float& clockPeriod) const;

  //! value of the hint argument that means "no hint"
  static constexpr unsigned int NoSurfaceHint = std::numeric_limits<unsigned int>::max();

  //! subsurfkey is an output only
  Surface get_tpc_surface_from_coords(
      TrkrDefs::hitsetkey hitsetkey,
      Acts::Vector3 cluster,
      TrkrDefs::subsurfkey& subsurfkey) const ;

  //! as above, with the index of a surface of this layer that is expected to be close in phi (tested first, the result is unchanged)
  Surface get_tpc_surface_from_coords(
      TrkrDefs::hitsetkey hitsetkey,
      Acts::Vector3 cluster,
      TrkrDefs::subsurfkey& subsurfkey,
      unsigned int hint) const ;

  //! to be called if the TPC surfaces or transforms are changed through the mutable accessors
  void resetTpcSurfaceCache() { m_tpcSurfCache.set(nullptr); }

  Surface get_clusterizer_tpc_surface(
      TrkrDefs::hitsetkey hitsetkey,
      Acts::Vector3 clus_envelope,
      TrkrDefs::subsurfkey& subsurfkey) const;

  Acts::Transform3 makeAffineTransform(Acts::Vector3 rotation, Acts::Vector3 translation) const;

  Acts::Vector3 transformTpcWorldToEnvelope(const Acts::Vector3& world) const ;
  Acts::Vector3 transformTpcEnvelopeToWorld(const Acts::Vector3& envelope) const ;

  Acts::Vector2 getLocalCoords(TrkrDefs::cluskey key, TrkrCluster* cluster) const;
  Acts::Vector2 getLocalCoords(TrkrDefs::cluskey key, TrkrCluster* cluster, short int crossing) const;

 private:
  //! side and envelope phi of the center of each TPC surface, by layer. They do not depend on the cluster.
  struct TpcSurfInfo
  {
    unsigned int side;
    double phi;
  };
  using TpcSurfCache = std::map<unsigned int, std::vector<TpcSurfInfo>>;

  //! holds the cache behind a mutex. A copy of the geometry starts with an empty cache.
  class TpcSurfCacheHolder
  {
   public:
    TpcSurfCacheHolder() = default;
    // a copy starts with an empty cache on purpose
    // cppcheck-suppress missingMemberCopy
    TpcSurfCacheHolder(const TpcSurfCacheHolder& /*unused*/) {}
    TpcSurfCacheHolder& operator=(const TpcSurfCacheHolder& /*unused*/)
    {
      set(nullptr);
      return *this;
    }
    ~TpcSurfCacheHolder() = default;
    std::shared_ptr<const TpcSurfCache> get() const
    {
      std::lock_guard<std::mutex> lock(m_mutex);
      return m_cache;
    }
    void set(std::shared_ptr<const TpcSurfCache> cache)
    {
      std::lock_guard<std::mutex> lock(m_mutex);
      m_cache = std::move(cache);
    }

   private:
    mutable std::mutex m_mutex;
    std::shared_ptr<const TpcSurfCache> m_cache;
  };

  std::shared_ptr<const TpcSurfCache> getTpcSurfaceCache() const;

  ActsTrackingGeometry m_tGeometry;
  ActsSurfaceMaps m_surfMaps;
  Acts::Transform3 m_tpc_world_envelope_transform;
  Acts::Transform3 m_tpc_envelope_world_transform;
  double _drift_velocity = 8.0e-3;  // cm/ns
  double _max_driftlength = 102.325;  // cm
  double _CM_halfwidth = 0.28;  // cm
  double _tpc_tzero = 0.0;  // ns
  double _sampa_tzero_bias = 0.0;  // ns
  mutable TpcSurfCacheHolder m_tpcSurfCache;
};

#endif
