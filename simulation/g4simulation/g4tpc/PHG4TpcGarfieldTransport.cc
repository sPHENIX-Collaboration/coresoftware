#include "PHG4TpcGarfieldTransport.h"

#include <tpcforwardtransport/PHGarfieldAdaptiveMap.h>
#include <tpcforwardtransport/PHGarfieldCompactMap.h>
#include <tpcforwardtransport/PHGarfieldForwardMap.h>
#include <tpcforwardtransport/PHGarfieldForwardTransport.h>

#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <iostream>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string_view>
#include <utility>

namespace
{
  PHGarfieldCompactMap::Limits compact_limits(const PHG4TpcGarfieldTransport::GarfieldCompactReadLimits &limits)
  {
    PHGarfieldCompactMap::Limits result;
    result.max_nodes = limits.max_nodes;
    result.max_corners = limits.max_corners;
    result.max_values = limits.max_values;
    result.max_bytes = limits.max_bytes;
    return result;
  }

  using Metadata = PHG4TpcGarfieldTransport::GarfieldLutMetadata;
  using Map = PHGarfieldForwardMap;

  // Keep persisted ROOT types explicit. Init reports the offending key and file.
  template <class T>
  T parameter(TDirectory &directory, const std::string &key)
  {
    const auto *value = dynamic_cast<TParameter<T> *>(directory.Get(key.c_str()));
    if (!value)
    {
      throw std::runtime_error("Missing or mistyped parameter " + key);
    }
    return value->GetVal();
  }

  std::string named(TDirectory &directory, const std::string &key)
  {
    const auto *value = dynamic_cast<TNamed *>(directory.Get(key.c_str()));
    if (!value)
    {
      throw std::runtime_error("Missing named value " + key);
    }
    return value->GetTitle();
  }

  bool flag(TDirectory &directory, const std::string &key)
  {
    const int value = parameter<int>(directory, key);
    if (value != 0 && value != 1)
    {
      throw std::runtime_error("Invalid flag " + key);
    }
    return value != 0;
  }

  void expect(TDirectory &directory, const std::string &key, std::string_view expected)
  {
    if (named(directory, key) != expected)
    {
      throw std::runtime_error("Incompatible LUT metadata " + key);
    }
  }

  bool valid_digest(const std::string &digest)
  {
    return digest.size() == 32 && digest.find_first_not_of("0123456789abcdef") == std::string::npos;
  }

  bool valid_payload(const std::string &path, const std::string &digest)
  {
    return path.empty() ? digest.empty() : valid_digest(digest);
  }

  void read_fields(TDirectory &dir, Metadata &m)
  {
    m.field_model = named(dir, "field_model");
    const bool per_side = m.field_model == "per_side_3d";
    if (per_side || m.field_model == "axisymmetric_2d")
    {
      expect(dir, "space_charge_z_coordinate_policy", Map::SpaceChargeZCoordinatePolicy);
    }
    else if (m.field_model != "nominal")
    {
      throw std::runtime_error("Unsupported field model " + m.field_model);
    }
    m.gas_file = named(dir, "gas_file");
    m.gas_file_md5 = named(dir, "gas_file_md5");
    m.electric_field_map = named(dir, "electric_field_map");
    m.electric_field_map_md5 = named(dir, "electric_field_map_md5");
    m.frame_field_map = named(dir, "frame_field_map");
    m.frame_field_map_md5 = named(dir, "frame_field_map_md5");
    m.magnetic_field_map = named(dir, "magnetic_field_map");
    m.magnetic_field_map_md5 = named(dir, "magnetic_field_map_md5");
    m.zero_magnetic_field = flag(dir, "zero_magnetic_field");
    // B=0 may carry a model label without a corresponding file.
    const bool magnetic_valid = m.zero_magnetic_field
                                    ? (m.magnetic_field_map_md5.empty() || valid_digest(m.magnetic_field_map_md5))
                                    : (!m.magnetic_field_map.empty() && valid_digest(m.magnetic_field_map_md5));
    if (!magnetic_valid || m.gas_file.empty() || !valid_digest(m.gas_file_md5) ||
        !valid_payload(m.electric_field_map, m.electric_field_map_md5) ||
        !valid_payload(m.frame_field_map, m.frame_field_map_md5))
    {
      throw std::runtime_error("Invalid LUT payload provenance");
    }
    m.use_ifc_voltage_distortion = flag(dir, "use_ifc_voltage_distortion");
    m.use_ofc_voltage_distortion = flag(dir, "use_ofc_voltage_distortion");
    for (std::size_t side = 0; side < 2; ++side)
    {
      const auto suffix = "_side" + std::to_string(side);
      m.electric_field_map_3d[side] = named(dir, "electric_field_map_3d" + suffix);
      m.electric_field_map_3d_md5[side] = named(dir, "electric_field_map_3d_md5" + suffix);
      m.frame_field_map_3d[side] = named(dir, "frame_field_map_3d" + suffix);
      m.frame_field_map_3d_md5[side] = named(dir, "frame_field_map_3d_md5" + suffix);
      m.frame_charge_scale[side] = parameter<double>(dir, "frame_charge_scale" + suffix);
      m.cm_field_factor[side] = parameter<double>(dir, "cm_field_factor" + suffix);
      if (per_side == m.electric_field_map_3d[side].empty() ||
          !valid_payload(m.electric_field_map_3d[side], m.electric_field_map_3d_md5[side]) ||
          !valid_payload(m.frame_field_map_3d[side], m.frame_field_map_3d_md5[side]) ||
          !std::isfinite(m.frame_charge_scale[side]) ||
          !std::isfinite(m.cm_field_factor[side]) || m.cm_field_factor[side] <= 0.)
      {
        throw std::runtime_error("Invalid field metadata for side " + std::to_string(side));
      }
    }
    if (m.frame_field_map_3d[0].empty() != m.frame_field_map_3d[1].empty())
    {
      throw std::runtime_error("Incomplete frame-map pair");
    }
    for (std::size_t i = 0; i < m.field_cage_offsets_v.size(); ++i)
    {
      m.field_cage_offsets_v[i] = parameter<double>(dir, "field_cage_offset_v_" + std::to_string(i));
      if (!std::isfinite(m.field_cage_offsets_v[i]))
      {
        throw std::runtime_error("Invalid field-cage offset");
      }
    }
  }

  Map::Config configuration_from_metadata(const Metadata &m)
  {
    Map::Config config;
    config.output_filename = "input LUT";
    config.interpolation_tolerance_um = m.interpolation_tolerance_um;
    config.phi_nodes = static_cast<unsigned int>(m.phi_nodes);
    config.radial_nodes = static_cast<unsigned int>(m.radial_nodes);
    config.longitudinal_nodes = static_cast<unsigned int>(m.longitudinal_nodes);
    config.inner_radius_cm = m.gas_inner_radius_cm;
    config.outer_radius_cm = m.gas_outer_radius_cm;
    config.max_radial_field_extension_cm = m.max_radial_field_extension_cm;
    config.central_membrane_half_width_cm = m.central_membrane_half_width_cm;
    config.readout_abs_z_cm = m.readout_abs_z_cm;
    config.integration_step_ns = m.integration_step_ns;
    config.nominal_phg4_drift_velocity_cm_per_ns = m.nominal_phg4_drift_velocity_cm_per_ns;
    config.maximum_nominal_time_mismatch = m.maximum_nominal_time_mismatch;
    config.tpc_place_x_cm = m.tpc_place_x_cm;
    config.tpc_place_y_cm = m.tpc_place_y_cm;
    config.tpc_place_z_cm = m.tpc_place_z_cm;
    config.tpc_rotation_x_rad = m.tpc_rotation_x_rad;
    config.tpc_rotation_y_rad = m.tpc_rotation_y_rad;
    config.tpc_rotation_z_rad = m.tpc_rotation_z_rad;
    config.cdb_global_tag = m.cdb_global_tag;
    config.cdb_timestamp = m.cdb_timestamp;
    config.configuration_label = m.configuration_label;
    return config;
  }

  Map::Provenance provenance_from_metadata(const Metadata &m)
  {
    Map::Provenance provenance;
    provenance.nominal_electric_field_vcm = m.nominal_electric_field_vcm;
    provenance.space_charge_scale_side0 = m.space_charge_scale_side0;
    provenance.space_charge_scale_side1 = m.space_charge_scale_side1;
    provenance.magnetic_field_scale = m.magnetic_field_scale;
    provenance.zero_magnetic_field = m.zero_magnetic_field;
    provenance.electric_field_map = m.electric_field_map;
    provenance.magnetic_field_map = m.magnetic_field_map;
    provenance.gas_file = m.gas_file;
    provenance.electric_field_map_md5 = m.electric_field_map_md5;
    provenance.magnetic_field_map_md5 = m.magnetic_field_map_md5;
    provenance.gas_file_md5 = m.gas_file_md5;
    provenance.maximum_integration_steps = static_cast<unsigned int>(m.maximum_integration_steps);
    provenance.reach_probe_scheme = m.reach_probe_scheme;
    provenance.scale_zero_reference_time_side0_ns = m.scale_zero_reference_time_side0_ns;
    provenance.scale_zero_reference_time_side1_ns = m.scale_zero_reference_time_side1_ns;
    provenance.scale_zero_maximum_time_mismatch = m.scale_zero_maximum_time_mismatch;
    provenance.field_model = m.field_model;
    provenance.electric_field_map_3d = m.electric_field_map_3d;
    provenance.electric_field_map_3d_md5 = m.electric_field_map_3d_md5;
    provenance.frame_field_map = m.frame_field_map;
    provenance.frame_field_map_md5 = m.frame_field_map_md5;
    provenance.frame_field_map_3d = m.frame_field_map_3d;
    provenance.frame_field_map_3d_md5 = m.frame_field_map_3d_md5;
    provenance.frame_charge_scale = m.frame_charge_scale;
    provenance.cm_field_factor = m.cm_field_factor;
    provenance.field_cage_offsets_v = m.field_cage_offsets_v;
    provenance.use_ifc_voltage_distortion = m.use_ifc_voltage_distortion;
    provenance.use_ofc_voltage_distortion = m.use_ofc_voltage_distortion;
    return provenance;
  }

  void read_metadata(TDirectory &dir, Metadata &m)
  {
    m.schema_version = parameter<int>(dir, "schema_version");
    if (m.schema_version != Map::SchemaVersion)
    {
      throw std::runtime_error("Unsupported forward LUT schema " + std::to_string(m.schema_version));
    }
    expect(dir, "schema_name", Map::SchemaName);
    expect(dir, "transport_contract", Map::TransportContract);
    expect(dir, "coordinate_frame", "TPC_ENVELOPE_LOCAL");
    expect(dir, "axis_order_units", "phi_rad,r_cm,z_cm");
    expect(dir, "transverse_quantity", "delta_r_cm,r0_delta_phi_cm");
    expect(dir, "time_quantity", "absolute_drift_duration_ns");
    expect(dir, "reach_encoding", PHGarfieldAdaptiveMap::LeafEncoding);
    m.integrator = named(dir, "integrator");
    m.magnetic_field_domain_policy = named(dir, "magnetic_field_domain_policy");
    m.nominal_time_reference_policy = named(dir, "nominal_time_reference_policy");
    m.reach_probe_scheme = named(dir, "reach_probe_scheme");
    m.interpolation_error_probe_scheme = named(dir, "interpolation_error_probe_scheme");
    m.cell_center_probes = flag(dir, "cell_center_probes");
    if (m.integrator != "explicit_euler" || m.magnetic_field_domain_policy != Map::MagneticFieldDomainPolicy ||
        m.nominal_time_reference_policy != Map::NominalTimeReferencePolicy || !m.cell_center_probes ||
        m.reach_probe_scheme != PHGarfieldAdaptiveMap::ProbeScheme ||
        m.interpolation_error_probe_scheme != PHGarfieldAdaptiveMap::ProbeScheme)
    {
      throw std::runtime_error("Unsupported transport or probe policy");
    }

    m.configuration_label = named(dir, "configuration_label");
    m.configuration_fingerprint = named(dir, "configuration_fingerprint_fnv1a64");
    m.cdb_global_tag = named(dir, "cdb_global_tag");
    const auto timestamp = named(dir, "cdb_timestamp");
    const auto *end = timestamp.data() + timestamp.size();
    const auto parsed = std::from_chars(timestamp.data(), end, m.cdb_timestamp);
    if (parsed.ec != std::errc{} || parsed.ptr != end)
    {
      throw std::runtime_error("Invalid CDB timestamp");
    }
    // Older schema-9 metadata omitted the extension for strict radial coverage.
    if (dir.Get("max_radial_field_extension_cm"))
    {
      m.max_radial_field_extension_cm = parameter<double>(dir, "max_radial_field_extension_cm");
    }
    m.interpolation_tolerance_um = parameter<double>(dir, "interpolation_tolerance_um");
    m.phi_nodes = parameter<int>(dir, "phi_nodes");
    m.radial_nodes = parameter<int>(dir, "radial_nodes");
    m.longitudinal_nodes = parameter<int>(dir, "longitudinal_nodes");
    m.maximum_integration_steps = parameter<int>(dir, "maximum_integration_steps");
    m.gas_inner_radius_cm = parameter<double>(dir, "gas_inner_radius_cm");
    m.gas_outer_radius_cm = parameter<double>(dir, "gas_outer_radius_cm");
    m.central_membrane_half_width_cm = parameter<double>(dir, "central_membrane_half_width_cm");
    m.readout_abs_z_cm = parameter<double>(dir, "readout_abs_z_cm");
    m.integration_step_ns = parameter<double>(dir, "integration_step_ns");
    m.nominal_phg4_drift_velocity_cm_per_ns = parameter<double>(dir, "nominal_phg4_drift_velocity_cm_per_ns");
    m.maximum_nominal_time_mismatch = parameter<double>(dir, "maximum_nominal_time_mismatch");
    m.scale_zero_reference_time_side0_ns = parameter<double>(dir, "scale_zero_reference_time_side0_ns");
    m.scale_zero_reference_time_side1_ns = parameter<double>(dir, "scale_zero_reference_time_side1_ns");
    m.scale_zero_maximum_time_mismatch = parameter<double>(dir, "scale_zero_maximum_time_mismatch");
    m.maximum_drift_time_ns = parameter<double>(dir, "maximum_drift_time_ns");
    m.tpc_place_x_cm = parameter<double>(dir, "tpc_place_x_cm");
    m.tpc_place_y_cm = parameter<double>(dir, "tpc_place_y_cm");
    m.tpc_place_z_cm = parameter<double>(dir, "tpc_place_z_cm");
    m.tpc_rotation_x_rad = parameter<double>(dir, "tpc_rotation_x_rad");
    m.tpc_rotation_y_rad = parameter<double>(dir, "tpc_rotation_y_rad");
    m.tpc_rotation_z_rad = parameter<double>(dir, "tpc_rotation_z_rad");
    m.nominal_electric_field_vcm = parameter<double>(dir, "nominal_electric_field_vcm");
    m.space_charge_scale_side0 = parameter<double>(dir, "space_charge_scale_side0");
    m.space_charge_scale_side1 = parameter<double>(dir, "space_charge_scale_side1");
    m.magnetic_field_scale = parameter<double>(dir, "magnetic_field_scale");
    read_fields(dir, m);
  }

  bool validate_metadata(TDirectory &dir, const Metadata &m, const Map::Config &config)
  {
    if (!Map::ValidateConfig(config, std::cerr) || m.interpolation_tolerance_um <= 0. ||
        !std::isfinite(m.scale_zero_reference_time_side0_ns) || m.scale_zero_reference_time_side0_ns <= 0. ||
        !std::isfinite(m.scale_zero_reference_time_side1_ns) || m.scale_zero_reference_time_side1_ns <= 0. ||
        !std::isfinite(m.scale_zero_maximum_time_mismatch) || m.scale_zero_maximum_time_mismatch < 0. ||
        !std::isfinite(m.maximum_drift_time_ns) || m.maximum_drift_time_ns < 0. ||
        !std::isfinite(m.nominal_electric_field_vcm) || m.nominal_electric_field_vcm <= 0. ||
        !std::isfinite(m.space_charge_scale_side0) || !std::isfinite(m.space_charge_scale_side1) ||
        !std::isfinite(m.magnetic_field_scale) || m.maximum_integration_steps <= 0)
    {
      std::cerr << "Invalid numeric LUT metadata" << std::endl;
      return false;
    }

    const auto canonical = Map::BuildCanonicalConfiguration(config, provenance_from_metadata(m));
    if (named(dir, "canonical_configuration") != canonical || m.configuration_fingerprint != Map::Fingerprint(canonical))
    {
      std::cerr << "Configuration fingerprint does not match LUT metadata" << std::endl;
      return false;
    }
    const double reference = (m.readout_abs_z_cm - m.central_membrane_half_width_cm) / m.nominal_phg4_drift_velocity_cm_per_ns;
    const double mismatch = std::max(std::abs(m.scale_zero_reference_time_side0_ns - reference),
                                     std::abs(m.scale_zero_reference_time_side1_ns - reference)) /
                            reference;
    if (!std::isfinite(mismatch) ||
        std::abs(mismatch - m.scale_zero_maximum_time_mismatch) > 1.e-12 * std::max({1., mismatch, m.scale_zero_maximum_time_mismatch}))
    {
      std::cerr << "Inconsistent scale-zero timing metadata" << std::endl;
      return false;
    }
    if (m.scale_zero_maximum_time_mismatch > m.maximum_nominal_time_mismatch)
    {
      std::cerr << "WARNING: LUT gas-model/reference drift-time difference " << m.scale_zero_maximum_time_mismatch
                << " exceeds warning threshold " << m.maximum_nominal_time_mismatch
                << ". Retaining the calculated gas-model drift times" << std::endl;
    }
    return true;
  }

  bool valid_reaching_transport(double radius, const Map::NodeValue &value, const Metadata &m)
  {
    constexpr double tolerance = 1.e-9;
    const double endpoint = radius + value.delta_r_cm;
    return value.reaches_readout && std::isfinite(value.drift_time_ns) && value.drift_time_ns >= 0. &&
           value.drift_time_ns <= m.maximum_drift_time_ns + tolerance &&
           endpoint >= m.gas_inner_radius_cm - tolerance && endpoint <= m.gas_outer_radius_cm + tolerance &&
           radius > 0. && std::abs(value.delta_rphi_cm / radius) <= std::numbers::pi + tolerance;
  }

  void store_endpoint(PHG4TpcGarfieldTransport::GarfieldTransportSample &sample, const Map::NodeValue &value)
  {
    sample.reach = PHG4TpcGarfieldTransport::ReachCellClass::AllReach;
    sample.delta_r_cm = value.delta_r_cm;
    sample.delta_rphi_cm = value.delta_rphi_cm;
    sample.drift_time_ns = value.drift_time_ns;
  }

}  // namespace

struct PHG4TpcGarfieldTransport::CompactTransportData
{
  PHGarfieldCompactMap::Data data;
};

PHG4TpcGarfieldTransport::PHG4TpcGarfieldTransport()
{
  const PHGarfieldCompactMap::Limits defaults;
  m_compactReadLimits = {defaults.max_nodes,
                         defaults.max_corners, defaults.max_values, defaults.max_bytes};
}
PHG4TpcGarfieldTransport::~PHG4TpcGarfieldTransport() = default;
PHG4TpcGarfieldTransport::PHG4TpcGarfieldTransport(PHG4TpcGarfieldTransport &&) noexcept = default;
PHG4TpcGarfieldTransport &PHG4TpcGarfieldTransport::operator=(PHG4TpcGarfieldTransport &&) noexcept = default;

void PHG4TpcGarfieldTransport::require_configurable() const
{
  if (m_initialized)
  {
    throw std::logic_error("Configure Garfield transport before Init or after Reset");
  }
}

void PHG4TpcGarfieldTransport::set_garfield_compact_read_limits(
    const std::uint64_t max_nodes,
    const std::uint64_t max_corners, const std::uint64_t max_values,
    const std::uint64_t max_bytes)
{
  require_configurable();
  const GarfieldCompactReadLimits requested{max_nodes, max_corners, max_values, max_bytes};
  std::ostringstream error;
  if (!PHGarfieldCompactMap::ValidateLimits(compact_limits(requested), error))
  {
    throw std::invalid_argument("invalid compact read limits: " + error.str());
  }
  m_compactReadLimits = requested;
  m_compactReadLimitsExplicit = true;
}

bool PHG4TpcGarfieldTransport::initialize_garfield_boundary_fallback()
{
  const auto &m = m_garfield_metadata;
  if (m.field_model != "per_side_3d")
  {
    std::cerr << "Direct boundary fallback requires explicit per-side 3D fields" << std::endl;
    return false;
  }
  const auto verify = [](const std::string &path, const std::string &expected)
  {
    if (path.empty())
    {
      return expected.empty();
    }
    const auto actual = PHGarfieldForwardMap::PayloadMd5(path);
    return !actual.empty() && expected == actual;
  };
  bool payloads_valid = verify(m.electric_field_map, m.electric_field_map_md5) &&
                        verify(m.frame_field_map, m.frame_field_map_md5) && verify(m.gas_file, m.gas_file_md5) &&
                        // B=0 records a model label, not a field-map payload.
                        (m.zero_magnetic_field || verify(m.magnetic_field_map, m.magnetic_field_map_md5));
  for (std::size_t side = 0; side < 2; ++side)
  {
    payloads_valid = payloads_valid && verify(m.electric_field_map_3d[side], m.electric_field_map_3d_md5[side]) &&
                     verify(m.frame_field_map_3d[side], m.frame_field_map_3d_md5[side]);
  }
  if (!payloads_valid)
  {
    std::cerr << "Direct boundary fallback payload checksum mismatch" << std::endl;
    return false;
  }
  auto g = std::make_unique<PHGarfieldForwardTransport>("GarfieldLutBoundaryFallback", m.electric_field_map,
                                                        m.space_charge_scale_side0, m.space_charge_scale_side1, m.electric_field_map_3d[0], m.electric_field_map_3d[1]);
  g->SetForwardTransportMode(true);
  g->SetFrameElectricFieldMap(m.frame_field_map);
  g->SetFrameElectricFieldMap3D(m.frame_field_map_3d[0], m.frame_field_map_3d[1]);
  g->SetFrameChargeScaleSide0(m.frame_charge_scale[0]);
  g->SetFrameChargeScaleSide1(m.frame_charge_scale[1]);
  g->SetCMVoltageDefault(m.nominal_electric_field_vcm);
  g->SetCMFieldRunFactor(m.cm_field_factor[0], m.cm_field_factor[1]);
  g->SetUsePTCorrection(false);
  g->SetUseBCOkEffs(false);
  g->SetUseSurveyGeometry(false);
  g->SetUseCDBDriftCorrections(false);
  g->SetDeltaT0Tbins(0., 0.);
  g->SetUseIFCVoltageDistortion(m.use_ifc_voltage_distortion);
  g->SetUseOFCVoltageDistortion(m.use_ofc_voltage_distortion);
  g->SetFieldCageVoltageOffsets(m.field_cage_offsets_v[0], m.field_cage_offsets_v[1], m.field_cage_offsets_v[2], m.field_cage_offsets_v[3]);
  g->SetLoadTpcFeeMap(false);
  g->SetPublishToNodeTree(false);
  g->SetGasFile(m.gas_file);
  g->SetMagneticFieldMap(m.magnetic_field_map, m.magnetic_field_scale);
  g->SetZeroMagneticField(m.zero_magnetic_field);
  g->SetCentralMembraneHalfWidth(m.central_membrane_half_width_cm);
  g->SetDriftVolumeRadii(m.gas_inner_radius_cm, m.gas_outer_radius_cm);
  g->MoveTpc(m.tpc_place_x_cm, m.tpc_place_y_cm, m.tpc_place_z_cm);
  g->SetTpcRotation(m.tpc_rotation_x_rad, m.tpc_rotation_y_rad, m.tpc_rotation_z_rad);
  if (g->InitRun(nullptr) != 0 || !g->IsReady() ||
      !g->HasLoadedElectricFieldMap3D(0) || !g->HasLoadedElectricFieldMap3D(1) ||
      !g->ForwardElectricFieldMapsCover(m.gas_inner_radius_cm, m.gas_outer_radius_cm,
                                        m.readout_abs_z_cm - m.central_membrane_half_width_cm, std::cerr,
                                        m.max_radial_field_extension_cm))
  {
    return false;
  }
  m_boundaryGarfield = std::move(g);
  std::cout << "PHG4TpcGarfieldTransport: direct fallback enabled, Euler step " << m.integration_step_ns << " ns" << std::endl;
  return true;
}

PHG4TpcGarfieldTransport::GarfieldTransportQueryStatus PHG4TpcGarfieldTransport::query_garfield_boundary_fallback(
    const double r, const double phi, const double z, GarfieldTransportSample &sample, const bool numerical) const
{
  // Preserve the source leaf even if direct drift finds a different outcome.
  auto &stats = m_boundaryFallbackStats;
  sample.used_direct_fallback = true;
  sample.direct_fallback_reason = numerical ? 2U : 1U;
  ++stats.calls;
  ++stats.adaptive_direct_reason_queries.at(static_cast<std::size_t>(sample.adaptive_fallback_reason));
  if (numerical)
  {
    ++stats.numerical_calls;
    ++stats.adaptive_numerical_direct_queries;
  }
  else
  {
    ++stats.mixed_calls;
    ++stats.adaptive_physical_direct_queries;
  }

  PHGarfieldForwardTransport::ForwardDriftResult result;
  Map::NodeValue value;
  const auto &m = m_garfield_metadata;
  if (m_boundaryGarfield && m_boundaryGarfield->ForwardDrift(r * std::cos(phi), r * std::sin(phi), z, m.readout_abs_z_cm, m.integration_step_ns, result, true) &&
      Map::EncodeNode(r, phi, result, value))
  {
    store_endpoint(sample, value);
    ++stats.reaching;
    ++stats.adaptive_direct_reaching_queries;
  }
  else if (result.status == PHGarfieldForwardTransport::ForwardDriftStatus::LeftDriftVolume)
  {
    sample.reach = ReachCellClass::AllLost;
    ++stats.physical_losses;
    ++stats.adaptive_direct_physical_losses;
  }
  else
  {
    ++stats.failures;
    ++stats.adaptive_direct_failures;
    return GarfieldTransportQueryStatus::Invalid;
  }
  // The final query categories count only completed calls.
  if (numerical)
  {
    ++stats.numerical_direct_queries;
  }
  else
  {
    ++stats.mixed_direct_queries;
  }
  return GarfieldTransportQueryStatus::Success;
}

bool PHG4TpcGarfieldTransport::initialize_garfield_full_transport(TFile &file)
{
  auto *directory = file.GetDirectory("GarfieldFullTransport/Metadata");
  if (!directory)
  {
    std::cerr << "Missing forward LUT metadata" << std::endl;
    return false;
  }
  auto &m = m_garfield_metadata;
  read_metadata(*directory, m);
  const auto configuration = configuration_from_metadata(m);
  const auto first = parameter<Long64_t>(*directory, "generation_root_first");
  const auto end = parameter<Long64_t>(*directory, "generation_root_end");
  if (!validate_metadata(*directory, m, configuration) || first < 0 || end < first)
  {
    return false;
  }

  auto compact = std::make_unique<CompactTransportData>();
  if (!PHGarfieldCompactMap::Read(file.GetDirectory("GarfieldFullTransport/Runtime"),
                                  PHGarfieldAdaptiveMap::FromConfig(configuration), compact->data,
                                  compact_limits(m_compactReadLimits), std::cerr, true) ||
      compact->data.first_root != static_cast<std::uint64_t>(first) ||
      compact->data.end_root != static_cast<std::uint64_t>(end) ||
      compact->data.guard_um != m.interpolation_tolerance_um ||
      compact->data.maximum_drift_time_ns != m.maximum_drift_time_ns ||
      compact->data.configuration_fingerprint_fnv1a64 != m.configuration_fingerprint)
  {
    std::cerr << "Compact configuration, topology, range, guard or duration mismatch" << std::endl;
    return false;
  }
  const auto &data = compact->data;
  m.adaptive_layout = PHGarfieldCompactMap::Layout;
  m.adaptive_policy = data.canonical_policy;
  m.adaptive_all_lost_policy = PHGarfieldAdaptiveMap::AllLostPolicy;
  m.adaptive_max_depth = static_cast<int>(data.max_depth);
  m.adaptive_max_nodes_per_root = data.max_nodes_per_root;
  m.adaptive_max_queries_per_root = data.max_queries_per_root;
  m.adaptive_cell_count = data.nodes.size();
  m.adaptive_root_count = data.end_root - data.first_root;
  m.compact_value_count = data.values.size();
  m.compact_corner_count = data.corners.size();
  m.compact_read_limits = m_compactReadLimits;
  m.compact_read_limits_explicit = m_compactReadLimitsExplicit;
  m_garfieldCompact = std::move(compact);
  std::cout << "PHG4TpcGarfieldTransport: loaded adaptive transport LUT schema "
            << PHGarfieldForwardMap::SchemaVersion << ", " << data.nodes.size()
            << " nodes and " << data.values.size() << " corner values; configuration "
            << data.configuration_fingerprint_fnv1a64 << std::endl;
  return true;
}

PHG4TpcGarfieldTransport::GarfieldTransportQueryStatus
PHG4TpcGarfieldTransport::query_garfield_adaptive_transport(
    const unsigned int side, const double r, const double phi, const double z,
    GarfieldTransportSample &sample) const
{
  if (!m_garfieldCompact)
  {
    return GarfieldTransportQueryStatus::Invalid;
  }
  PHGarfieldCompactMap::Lookup cell;
  if (!PHGarfieldCompactMap::FindLeaf(m_garfieldCompact->data, side, phi, r, z, cell))
  {
    return GarfieldTransportQueryStatus::Invalid;
  }
  auto &stats = m_boundaryFallbackStats;
  ++stats.adaptive_leaf_queries;
  stats.adaptive_max_depth_seen = std::max(stats.adaptive_max_depth_seen, static_cast<unsigned long long>(cell.depth));
  sample.used_adaptive_lookup = true;
  sample.adaptive_cell_id = cell.cell_id;
  sample.adaptive_depth = cell.depth;
  sample.adaptive_leaf_class = cell.leaf_class;
  sample.adaptive_fallback_reason = cell.fallback_reason;

  using Leaf = PHGarfieldAdaptiveMap::LeafClass;
  const auto source = static_cast<Leaf>(cell.leaf_class);
  switch (source)
  {
  case Leaf::Certified:
    break;
  case Leaf::Mixed:
    ++stats.adaptive_mixed_queries;
    break;
  case Leaf::AllLost:
    ++stats.adaptive_lost_queries;
    break;
  case Leaf::NumericallyUnresolved:
    ++stats.adaptive_numerical_queries;
    break;
  case Leaf::Uncertified:
    ++stats.adaptive_uncertified_queries;
    break;
  default:
    return GarfieldTransportQueryStatus::Invalid;
  }

  const bool certified = source == Leaf::Certified;
  const bool sampled_loss = source == Leaf::Mixed || source == Leaf::AllLost;
  if (!certified && (cell.fallback_reason <= 0 ||
                     static_cast<std::size_t>(cell.fallback_reason) >= stats.adaptive_direct_reason_queries.size()))
  {
    return GarfieldTransportQueryStatus::Invalid;
  }
  if (certified || m_nonCertifiedCellPolicy == NonCertifiedCellPolicy::FastApproximate)
  {
    if (sampled_loss)
    {
      ++stats.physical_policy_discarded_queries;
      return GarfieldTransportQueryStatus::DiscardedByLutPolicy;
    }
    // InterpolateRelaxed dispatches certified leaves to the ordinary interpolator.
    Map::NodeValue value;
    bool used_certified = false;
    if (PHGarfieldCompactMap::InterpolateRelaxed(m_garfieldCompact->data, cell, phi, r, z, value, used_certified) &&
        used_certified == certified && valid_reaching_transport(r, value, m_garfield_metadata))
    {
      store_endpoint(sample, value);
      sample.used_relaxed_interpolation = !certified;
      ++stats.lut_reaching_queries;
      if (certified)
      {
        ++stats.adaptive_interpolated_queries;
      }
      else
      {
        ++stats.relaxed_queries;
      }
      return GarfieldTransportQueryStatus::Success;
    }
    if (certified)
    {
      return GarfieldTransportQueryStatus::Invalid;
    }
    ++stats.relaxed_unavailable_or_unsafe_queries;
    if (!m_garfieldBoundaryFallback)
    {
      ++stats.unavailable_policy_discarded_queries;
      return GarfieldTransportQueryStatus::DiscardedByLutPolicy;
    }
  }
  if (!m_garfieldBoundaryFallback)
  {
    return GarfieldTransportQueryStatus::Invalid;
  }
  // Mixed leaves can also carry a depth or node budget reason. Classify
  // direct attempts by that reason, independently of the fast discard policy.
  using Reason = PHGarfieldAdaptiveMap::FallbackReason;
  const auto reason = static_cast<Reason>(cell.fallback_reason);
  const bool numerical = reason != Reason::PhysicalMixed && reason != Reason::SampledAllLost;
  return query_garfield_boundary_fallback(r, phi, z, sample, numerical);
}

PHG4TpcGarfieldTransport::GarfieldTransportQueryStatus
PHG4TpcGarfieldTransport::query_garfield_transport(
    const double r, const double phi, const double z, GarfieldTransportSample &sample) const
{
  ++m_boundaryFallbackStats.total_queries;
  const auto status = query_garfield_transport_impl(r, phi, z, sample);
  if (status == GarfieldTransportQueryStatus::OutsideDriftVolume)
  {
    ++m_boundaryFallbackStats.outside_queries;
  }
  else if (status == GarfieldTransportQueryStatus::Invalid)
  {
    ++m_boundaryFallbackStats.invalid_queries;
  }
  else if (status == GarfieldTransportQueryStatus::DiscardedByLutPolicy)
  {
    ++m_boundaryFallbackStats.policy_discarded_queries;
  }
  return status;
}

PHG4TpcGarfieldTransport::GarfieldTransportQueryStatus
PHG4TpcGarfieldTransport::query_garfield_transport_impl(
    const double r,
    double phi,
    double z,
    GarfieldTransportSample &sample) const
{
  sample = GarfieldTransportSample{};
  if (!m_initialized ||
      !std::isfinite(r) ||
      !std::isfinite(phi) ||
      !std::isfinite(z))
  {
    return GarfieldTransportQueryStatus::Invalid;
  }

  constexpr double tolerance = 1.0e-9;
  const auto in_closed_range =
      [](const double value, const double minimum, const double maximum)
  {
    const double scale =
        std::max({1.0, std::abs(value), std::abs(minimum), std::abs(maximum)});
    return value >= minimum - tolerance * scale &&
           value <= maximum + tolerance * scale;
  };

  if (!in_closed_range(
          r,
          m_garfield_metadata.gas_inner_radius_cm,
          m_garfield_metadata.gas_outer_radius_cm) ||
      std::abs(z) <
          m_garfield_metadata.central_membrane_half_width_cm -
              tolerance ||
      std::abs(z) >
          m_garfield_metadata.readout_abs_z_cm + tolerance)
  {
    return GarfieldTransportQueryStatus::OutsideDriftVolume;
  }

  const double two_pi = 2.0 * std::numbers::pi;
  phi = std::fmod(phi, two_pi);
  if (phi < 0.0)
  {
    phi += two_pi;
  }
  if (phi >= two_pi)
  {
    phi = 0.0;
  }

  const unsigned int side = z > 0.0 ? 1U : 0U;
  const double r_query = std::clamp(
      r,
      m_garfield_metadata.gas_inner_radius_cm,
      m_garfield_metadata.gas_outer_radius_cm);
  const double z_min =
      side == 0
          ? -m_garfield_metadata.readout_abs_z_cm
          : m_garfield_metadata.central_membrane_half_width_cm;
  const double z_max =
      side == 0
          ? -m_garfield_metadata.central_membrane_half_width_cm
          : m_garfield_metadata.readout_abs_z_cm;
  z = std::clamp(z, z_min, z_max);

  ++m_boundaryFallbackStats.adaptive_queries;

  // Transport from the physical readout plane is exactly zero for every
  // in-range r/phi. Do not let an adjacent conservative Mixed cell turn this
  // known endpoint into a false loss.
  if (std::abs(
          std::abs(z) -
          m_garfield_metadata.readout_abs_z_cm) <= tolerance)
  {
    sample.reach = ReachCellClass::AllReach;
    ++m_boundaryFallbackStats.adaptive_readout_queries;
    ++m_boundaryFallbackStats.lut_reaching_queries;
    return GarfieldTransportQueryStatus::Success;
  }

  return query_garfield_adaptive_transport(side, r_query, phi, z, sample);
}

void PHG4TpcGarfieldTransport::Reset()
{
  m_initialized = false;
  m_garfield_metadata = GarfieldLutMetadata{};
  m_garfieldCompact.reset();
  m_boundaryGarfield.reset();
  m_boundaryFallbackStats = BoundaryFallbackStats{};
}

bool PHG4TpcGarfieldTransport::Init(const std::string &filename)
{
  Reset();
  try
  {
    // The lookup arrays own their data. Close the ROOT file on every exit,
    // including failures, before opening any fallback field payloads.
    bool loaded = false;
    {
      TDirectory::TContext context;
      TFile file(filename.c_str(), "READ");
      if (file.IsOpen() && !file.IsZombie() && !file.TestBit(TFile::kRecovered))
      {
        loaded = initialize_garfield_full_transport(file) && validate_fallback_policy();
      }
    }
    if (loaded && (!m_garfieldBoundaryFallback || initialize_garfield_boundary_fallback()))
    {
      m_initialized = true;
      return true;
    }
  }
  catch (const std::exception &exception)
  {
    std::cerr << "PHG4TpcGarfieldTransport::Init - " << filename << ": " << exception.what() << std::endl;
  }
  Reset();
  return false;
}

bool PHG4TpcGarfieldTransport::validate_fallback_policy() const
{
  if (m_nonCertifiedCellPolicy != NonCertifiedCellPolicy::Reject &&
      m_nonCertifiedCellPolicy != NonCertifiedCellPolicy::FastApproximate)
  {
    std::cerr << "PHG4TpcGarfieldTransport::Init - invalid noncertified-cell policy" << std::endl;
    return false;
  }
  if (m_garfieldBoundaryFallback || m_nonCertifiedCellPolicy == NonCertifiedCellPolicy::FastApproximate)
  {
    return true;
  }
  const auto required = PHGarfieldCompactMap::CountNonCertifiedLeaves(m_garfieldCompact->data);
  if (required)
  {
    std::cerr << "PHG4TpcGarfieldTransport::Init - " << required
              << " leaves/cells in the declared drift volume require direct transport; "
                 "enable set_garfield_boundary_fallback(true) with the pinned payloads, "
                 "explicitly select NonCertifiedCellPolicy::FastApproximate, or supply a table with no such cells"
              << std::endl;
    return false;
  }
  return true;
}

void PHG4TpcGarfieldTransport::PrintSummary(std::ostream &output) const
{
  const auto &stats = m_boundaryFallbackStats;
  output << "Garfield forward transport: queries=" << stats.total_queries
         << " direct_fallback_enabled=" << m_garfieldBoundaryFallback
         << " noncertified_policy=" << (m_nonCertifiedCellPolicy == NonCertifiedCellPolicy::FastApproximate ? "fast_approximate" : "reject")
         << " certified_queries=" << stats.adaptive_interpolated_queries
         << " readout_queries=" << stats.adaptive_readout_queries
         << " lut_reaching=" << stats.lut_reaching_queries
         << " lut_lost=" << stats.lut_lost_queries
         << " direct=" << stats.calls
         << " direct_reaching=" << stats.reaching
         << " direct_lost=" << stats.physical_losses
         << " direct_failures=" << stats.failures
         << " unresolved_mixed=" << stats.unresolved_mixed_queries
         << " outside=" << stats.outside_queries
         << " invalid=" << stats.invalid_queries
         << " policy_discarded_queries=" << stats.policy_discarded_queries
         << " physical_policy_discarded_queries=" << stats.physical_policy_discarded_queries
         << " unavailable_policy_discarded_queries=" << stats.unavailable_policy_discarded_queries
         << " relaxed_queries=" << stats.relaxed_queries
         << " relaxed_unavailable_or_unsafe_queries=" << stats.relaxed_unavailable_or_unsafe_queries << '\n';
}
