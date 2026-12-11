#ifndef G4TPC_PHG4TPCGARFIELDTRANSPORT_H
#define G4TPC_PHG4TPCGARFIELDTRANSPORT_H

#include <array>
#include <cstdint>
#include <iosfwd>
#include <memory>
#include <string>

class TFile;
class PHGarfieldForwardTransport;

// Owns opt-in deterministic transport LUTs and their optional direct model.
// It has no legacy-displacement, event-node or detector-geometry side effects.
class PHG4TpcGarfieldTransport
{
 public:
  enum class ReachCellClass : std::uint8_t
  {
    AllLost = 0,
    Mixed = 1,
    AllReach = 2,
    NumericallyUnresolved = 3,
    Invalid = 255
  };

  enum class GarfieldTransportQueryStatus : std::uint8_t
  {
    Success = 0,
    OutsideDriftVolume = 1,
    DiscardedByLutPolicy = 2,
    Invalid = 255
  };

  enum class NonCertifiedCellPolicy : std::uint8_t
  {
    Reject = 0,
    FastApproximate = 1
  };

  struct GarfieldTransportSample
  {
    ReachCellClass reach{ReachCellClass::Invalid};
    bool used_direct_fallback{false};
    bool used_relaxed_interpolation{false};
    unsigned int direct_fallback_reason{0};  // 0 none,1 physical Mixed,2 numerical mask
    bool used_adaptive_lookup{false};
    std::uint64_t adaptive_cell_id{0};  // meaningful only when used_adaptive_lookup
    unsigned int adaptive_depth{0};
    // Adaptive source classifications are PHGarfieldAdaptiveMap enums, not
    // ReachCellClass. They survive a direct query that changes reach/loss.
    int adaptive_leaf_class{-1};
    int adaptive_fallback_reason{-1};
    double delta_r_cm{0.0};
    double delta_rphi_cm{0.0};
    double drift_time_ns{0.0};
  };

  struct GarfieldCompactReadLimits
  {
    std::uint64_t max_nodes{0};
    std::uint64_t max_corners{0};
    std::uint64_t max_values{0};
    std::uint64_t max_bytes{0};
  };

  struct GarfieldLutMetadata
  {
    double interpolation_tolerance_um{0.0};
    std::string interpolation_error_probe_scheme;
    std::string adaptive_layout;
    std::string adaptive_policy;
    std::string adaptive_all_lost_policy;
    int adaptive_max_depth{0};
    unsigned int adaptive_max_nodes_per_root{0};
    unsigned int adaptive_max_queries_per_root{0};
    unsigned long long adaptive_cell_count{0};
    unsigned long long adaptive_root_count{0};
    unsigned long long compact_value_count{0};
    unsigned long long compact_corner_count{0};
    GarfieldCompactReadLimits compact_read_limits;
    bool compact_read_limits_explicit{false};
    std::string field_model;
    std::array<std::string, 2> electric_field_map_3d{};
    std::array<std::string, 2> electric_field_map_3d_md5{};
    std::string frame_field_map;
    std::string frame_field_map_md5;
    std::array<std::string, 2> frame_field_map_3d{};
    std::array<std::string, 2> frame_field_map_3d_md5{};
    std::array<double, 2> frame_charge_scale{{0.0, 0.0}};
    std::array<double, 2> cm_field_factor{{1.0, 1.0}};
    std::array<double, 4> field_cage_offsets_v{{0.0, 0.0, 0.0, 0.0}};
    bool use_ifc_voltage_distortion{false};
    bool use_ofc_voltage_distortion{false};

    int schema_version{0};
    int phi_nodes{0};
    int radial_nodes{0};
    int longitudinal_nodes{0};
    double gas_inner_radius_cm{0.0};
    double gas_outer_radius_cm{0.0};
    double max_radial_field_extension_cm{0.0};
    double central_membrane_half_width_cm{0.0};
    double readout_abs_z_cm{0.0};
    double integration_step_ns{0.0};
    double nominal_phg4_drift_velocity_cm_per_ns{0.0};
    double maximum_nominal_time_mismatch{0.0};
    double scale_zero_reference_time_side0_ns{0.0};
    double scale_zero_reference_time_side1_ns{0.0};
    double scale_zero_maximum_time_mismatch{0.0};
    double maximum_drift_time_ns{0.0};
    double tpc_place_x_cm{0.0};
    double tpc_place_y_cm{0.0};
    double tpc_place_z_cm{0.0};
    double tpc_rotation_x_rad{0.0};
    double tpc_rotation_y_rad{0.0};
    double tpc_rotation_z_rad{0.0};
    double nominal_electric_field_vcm{0.0};
    double space_charge_scale_side0{0.0};
    double space_charge_scale_side1{0.0};
    double magnetic_field_scale{0.0};
    int maximum_integration_steps{0};
    bool zero_magnetic_field{false};
    bool cell_center_probes{false};
    unsigned long long cdb_timestamp{0};
    std::string integrator;
    std::string electric_field_map;
    std::string magnetic_field_map;
    std::string gas_file;
    std::string electric_field_map_md5;
    std::string magnetic_field_map_md5;
    std::string gas_file_md5;
    std::string cdb_global_tag;
    std::string configuration_label;
    std::string reach_probe_scheme;
    std::string magnetic_field_domain_policy;
    std::string nominal_time_reference_policy;
    std::string configuration_fingerprint;
  };

  struct BoundaryFallbackStats
  {
    unsigned long long total_queries{0};
    // Adaptive in-volume queries partition into exact-readout and located
    // leaves. A Certified interpolation failure is additionally Invalid; no
    // direct/error result is ever relabeled as interpolated.
    unsigned long long adaptive_queries{0};
    unsigned long long adaptive_readout_queries{0};
    unsigned long long adaptive_leaf_queries{0};
    unsigned long long adaptive_interpolated_queries{0};
    unsigned long long adaptive_lost_queries{0};  // sampled-AllLost source leaf
    unsigned long long adaptive_mixed_queries{0};
    unsigned long long adaptive_uncertified_queries{0};
    unsigned long long adaptive_numerical_queries{0};
    unsigned long long adaptive_max_depth_seen{0};
    unsigned long long adaptive_physical_direct_queries{0};
    unsigned long long adaptive_numerical_direct_queries{0};
    // Indices are PHGarfieldAdaptiveMap::FallbackReason. None(index0) stays0.
    std::array<unsigned long long, 8> adaptive_direct_reason_queries{};
    unsigned long long adaptive_direct_reaching_queries{0};
    unsigned long long adaptive_direct_physical_losses{0};
    unsigned long long adaptive_direct_failures{0};
    unsigned long long lut_reaching_queries{0};
    unsigned long long lut_lost_queries{0};
    unsigned long long mixed_direct_queries{0};
    unsigned long long numerical_direct_queries{0};
    unsigned long long unresolved_mixed_queries{0};
    unsigned long long outside_queries{0};
    unsigned long long invalid_queries{0};
    // Explicit approximate no-fallback mode; not a measured physical loss.
    unsigned long long policy_discarded_queries{0};
    unsigned long long physical_policy_discarded_queries{0};
    unsigned long long unavailable_policy_discarded_queries{0};
    // Relaxed queries are a subset of lut_reaching_queries, never certified.
    unsigned long long relaxed_queries{0};
    unsigned long long relaxed_unavailable_or_unsafe_queries{0};
    unsigned long long calls{0};
    unsigned long long mixed_calls{0};
    unsigned long long numerical_calls{0};
    unsigned long long reaching{0};
    unsigned long long physical_losses{0};
    unsigned long long failures{0};
  };
  //! Opt in before Init: adaptive/compact noncertified leaves use the same
  //! pinned direct model, including finite-probe AllLost leaves. Disabled by default.
  void set_garfield_boundary_fallback(bool value) { m_garfieldBoundaryFallback = value; }
  bool garfield_boundary_fallback_enabled() const { return m_garfieldBoundaryFallback; }
  //! Select before Init. FastApproximate discards Mixed/AllLost leaves and
  //! uses retained usable numeric/budget corners without the certification
  //! guard. Missing/unsafe numeric corners use explicitly enabled fallback,
  //! or are counted and discarded when fallback is disabled.
  void set_garfield_noncertified_cell_policy(NonCertifiedCellPolicy value) { m_nonCertifiedCellPolicy = value; }
  NonCertifiedCellPolicy garfield_noncertified_cell_policy() const { return m_nonCertifiedCellPolicy; }
  const BoundaryFallbackStats &boundary_fallback_stats() const { return m_boundaryFallbackStats; }

  //! Optional, explicit admission limits before Init. These bound allocations;
  //! they neither preallocate storage nor change the transport/lookup policy.
  //! Omitting this setter retains PHGarfieldCompactMap's default limits.
  void set_garfield_compact_read_limits(std::uint64_t max_nodes, std::uint64_t max_corners,
                                        std::uint64_t max_values, std::uint64_t max_bytes);
  const GarfieldCompactReadLimits &garfield_compact_read_limits() const { return m_compactReadLimits; }
  bool garfield_compact_read_limits_explicit() const { return m_compactReadLimitsExplicit; }

  PHG4TpcGarfieldTransport();
  ~PHG4TpcGarfieldTransport();
  PHG4TpcGarfieldTransport(const PHG4TpcGarfieldTransport &) = delete;
  PHG4TpcGarfieldTransport &operator=(const PHG4TpcGarfieldTransport &) = delete;
  PHG4TpcGarfieldTransport(PHG4TpcGarfieldTransport &&) noexcept;
  PHG4TpcGarfieldTransport &operator=(PHG4TpcGarfieldTransport &&) noexcept;
  void Reset();  // Clear loaded state/statistics; retain explicit caller configuration.
  void PrintSummary(std::ostream &output) const;
  bool Init(const std::string &filename);
  GarfieldTransportQueryStatus query_garfield_transport(double r, double phi, double z,
                                                        GarfieldTransportSample &sample) const;
  const GarfieldLutMetadata &garfield_lut_metadata() const { return m_garfield_metadata; }

 private:
  bool initialize_garfield_full_transport();
  bool initialize_garfield_compact_transport();
  bool validate_fallback_policy() const;
  GarfieldTransportQueryStatus query_garfield_adaptive_transport(unsigned int side, double r, double phi, double z, GarfieldTransportSample &sample) const;
  GarfieldTransportQueryStatus query_garfield_transport_impl(double r, double phi, double z, GarfieldTransportSample &sample) const;
  bool initialize_garfield_boundary_fallback();
  GarfieldTransportQueryStatus query_garfield_boundary_fallback(double r, double phi, double z, GarfieldTransportSample &sample, bool numerical = false) const;

  bool m_initialized{false};
  std::string m_static_distortion_filename;
  std::unique_ptr<TFile> m_static_tfile;
  struct CompactTransportData;
  std::unique_ptr<CompactTransportData> m_garfieldCompact;
  GarfieldCompactReadLimits m_compactReadLimits;
  bool m_compactReadLimitsExplicit{false};
  GarfieldLutMetadata m_garfield_metadata;
  bool m_garfieldBoundaryFallback{false};
  NonCertifiedCellPolicy m_nonCertifiedCellPolicy{NonCertifiedCellPolicy::Reject};
  std::unique_ptr<PHGarfieldForwardTransport> m_boundaryGarfield;
  mutable BoundaryFallbackStats m_boundaryFallbackStats;
};
#endif
