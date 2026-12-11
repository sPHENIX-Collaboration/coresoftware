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
#include <cctype>
#include <cmath>
#include <initializer_list>
#include <iostream>
#include <limits>
#include <numbers>
#include <sstream>
#include <stdexcept>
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

  bool close_value(
      const double first,
      const double second,
      const double tolerance = 1.0e-12)
  {
    const double scale =
        std::max({1.0, std::abs(first), std::abs(second)});
    return std::abs(first - second) <= tolerance * scale;
  }

  bool is_lowercase_hex_digest(
      const std::string &value,
      const std::size_t length)
  {
    return value.size() == length &&
           std::all_of(
               value.begin(),
               value.end(),
               [](const unsigned char character)
               {
                 return std::isdigit(character) ||
                        (character >= 'a' && character <= 'f');
               });
  }

  template <class T>
  bool read_parameter(TDirectory *file, const char *path, T &value)
  {
    const auto *parameter =
        dynamic_cast<TParameter<T> *>(file ? file->Get(path) : nullptr);
    if (!parameter)
    {
      return false;
    }
    value = parameter->GetVal();
    return true;
  }

  bool read_named(TDirectory *file, const char *path, std::string &value)
  {
    const auto *named =
        dynamic_cast<TNamed *>(file ? file->Get(path) : nullptr);
    if (!named)
    {
      return false;
    }
    value = named->GetTitle();
    return true;
  }

  template <class T>
  bool read_parameters(TDirectory *directory, std::initializer_list<std::pair<const char *, T *>> fields)
  {
    for (const auto &field : fields)
    {
      if (!read_parameter(directory, field.first, *field.second))
      {
        return false;
      }
    }
    return true;
  }

  bool read_named_fields(TDirectory *directory, std::initializer_list<std::pair<const char *, std::string *>> fields)
  {
    for (const auto &field : fields)
    {
      if (!read_named(directory, field.first, *field.second))
      {
        return false;
      }
    }
    return true;
  }

  PHGarfieldForwardMap::Config configuration_from_metadata(
      const PHG4TpcGarfieldTransport::GarfieldLutMetadata &metadata)
  {
    PHGarfieldForwardMap::Config configuration;
    configuration.output_filename = "input LUT";
    configuration.interpolation_tolerance_um = metadata.interpolation_tolerance_um;
    configuration.phi_nodes =
        static_cast<unsigned int>(metadata.phi_nodes);
    configuration.radial_nodes =
        static_cast<unsigned int>(metadata.radial_nodes);
    configuration.longitudinal_nodes =
        static_cast<unsigned int>(metadata.longitudinal_nodes);
    configuration.inner_radius_cm =
        metadata.gas_inner_radius_cm;
    configuration.outer_radius_cm =
        metadata.gas_outer_radius_cm;
    configuration.max_radial_field_extension_cm = metadata.max_radial_field_extension_cm;
    configuration.central_membrane_half_width_cm =
        metadata.central_membrane_half_width_cm;
    configuration.readout_abs_z_cm =
        metadata.readout_abs_z_cm;
    configuration.integration_step_ns =
        metadata.integration_step_ns;
    configuration.nominal_phg4_drift_velocity_cm_per_ns =
        metadata.nominal_phg4_drift_velocity_cm_per_ns;
    configuration.maximum_nominal_time_mismatch =
        metadata.maximum_nominal_time_mismatch;
    configuration.tpc_place_x_cm =
        metadata.tpc_place_x_cm;
    configuration.tpc_place_y_cm =
        metadata.tpc_place_y_cm;
    configuration.tpc_place_z_cm =
        metadata.tpc_place_z_cm;
    configuration.tpc_rotation_x_rad =
        metadata.tpc_rotation_x_rad;
    configuration.tpc_rotation_y_rad =
        metadata.tpc_rotation_y_rad;
    configuration.tpc_rotation_z_rad =
        metadata.tpc_rotation_z_rad;
    configuration.cdb_global_tag =
        metadata.cdb_global_tag;
    configuration.cdb_timestamp =
        metadata.cdb_timestamp;
    configuration.configuration_label =
        metadata.configuration_label;

    return configuration;
  }

  bool valid_metadata(const PHG4TpcGarfieldTransport::GarfieldLutMetadata &metadata)
  {
    return PHGarfieldForwardMap::ValidateConfig(configuration_from_metadata(metadata), std::cerr) &&
           metadata.schema_version > 0 && metadata.central_membrane_half_width_cm > 0. &&
           std::isfinite(metadata.scale_zero_reference_time_side0_ns) && metadata.scale_zero_reference_time_side0_ns > 0. &&
           std::isfinite(metadata.scale_zero_reference_time_side1_ns) && metadata.scale_zero_reference_time_side1_ns > 0. &&
           std::isfinite(metadata.scale_zero_maximum_time_mismatch) && metadata.scale_zero_maximum_time_mismatch >= 0. &&
           std::isfinite(metadata.maximum_drift_time_ns) && metadata.maximum_drift_time_ns >= 0. &&
           std::isfinite(metadata.nominal_electric_field_vcm) && metadata.nominal_electric_field_vcm > 0. &&
           std::isfinite(metadata.space_charge_scale_side0) && std::isfinite(metadata.space_charge_scale_side1) &&
           std::isfinite(metadata.magnetic_field_scale) && metadata.maximum_integration_steps > 0;
  }

  bool valid_reaching_transport(double radius, double dr, double rdphi, double time,
                                const PHG4TpcGarfieldTransport::GarfieldLutMetadata &metadata)
  {
    constexpr double tolerance = 1.e-9;
    return std::isfinite(dr) && std::isfinite(rdphi) && std::isfinite(time) && time >= 0. &&
           time <= metadata.maximum_drift_time_ns + tolerance &&
           radius + dr >= metadata.gas_inner_radius_cm - tolerance &&
           radius + dr <= metadata.gas_outer_radius_cm + tolerance && radius > 0. &&
           std::abs(rdphi / radius) <= std::numbers::pi + tolerance;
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

void PHG4TpcGarfieldTransport::set_garfield_compact_read_limits(
    const std::uint64_t max_nodes,
    const std::uint64_t max_corners, const std::uint64_t max_values,
    const std::uint64_t max_bytes)
{
  if (m_initialized)
  {
    throw std::logic_error("compact read limits must be set before Init");
  }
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
  sample = GarfieldTransportSample{};
  sample.used_direct_fallback = true;
  sample.direct_fallback_reason = numerical ? 2U : 1U;
  ++m_boundaryFallbackStats.calls;
  if (numerical)
  {
    ++m_boundaryFallbackStats.numerical_calls;
  }
  else
  {
    ++m_boundaryFallbackStats.mixed_calls;
  }
  if (!m_boundaryGarfield)
  {
    ++m_boundaryFallbackStats.failures;
    return GarfieldTransportQueryStatus::Invalid;
  }
  PHGarfieldForwardTransport::ForwardDriftResult result;
  const bool ok = m_boundaryGarfield->ForwardDrift(r * std::cos(phi), r * std::sin(phi), z,
                                                   m_garfield_metadata.readout_abs_z_cm, m_garfield_metadata.integration_step_ns, result, true);
  if (ok && result.reached_readout)
  {
    PHGarfieldForwardMap::NodeValue encoded;
    if (PHGarfieldForwardMap::EncodeNode(r, phi, result, encoded))
    {
      sample.reach = ReachCellClass::AllReach;
      sample.delta_r_cm = encoded.delta_r_cm;
      sample.delta_rphi_cm = encoded.delta_rphi_cm;
      sample.drift_time_ns = encoded.drift_time_ns;
      ++m_boundaryFallbackStats.reaching;
      return GarfieldTransportQueryStatus::Success;
    }
  }
  if (result.status == PHGarfieldForwardTransport::ForwardDriftStatus::LeftDriftVolume)
  {
    sample.reach = ReachCellClass::AllLost;
    ++m_boundaryFallbackStats.physical_losses;
    return GarfieldTransportQueryStatus::Success;
  }
  ++m_boundaryFallbackStats.failures;
  return GarfieldTransportQueryStatus::Invalid;
}

bool PHG4TpcGarfieldTransport::initialize_garfield_full_transport()
{
  const char *metadata_directory = "GarfieldFullTransport/Metadata/";
  int input_schema = 0;
  if (!read_parameter(m_static_tfile.get(),
                      "GarfieldFullTransport/Metadata/schema_version", input_schema) ||
      input_schema != PHGarfieldForwardMap::SchemaVersion)
  {
    std::cerr << "Unsupported forward LUT schema " << input_schema
              << "; expected directly generated adaptive transport LUT schema "
              << PHGarfieldForwardMap::SchemaVersion << std::endl;
    return false;
  }

  std::string schema_name;
  std::string transport_contract;
  std::string coordinate_frame;
  std::string axis_order_units;
  std::string transverse_quantity;
  std::string time_quantity;
  std::string reach_encoding;
  std::string canonical_configuration;
  std::string cdb_timestamp_text;
  auto *metadata_root = m_static_tfile->GetDirectory("GarfieldFullTransport/Metadata");
  if (!read_named_fields(metadata_root, {{"schema_name", &schema_name},
                                         {"transport_contract", &transport_contract},
                                         {"coordinate_frame", &coordinate_frame},
                                         {"axis_order_units", &axis_order_units},
                                         {"transverse_quantity", &transverse_quantity},
                                         {"time_quantity", &time_quantity},
                                         {"reach_encoding", &reach_encoding},
                                         {"integrator", &m_garfield_metadata.integrator},
                                         {"magnetic_field_domain_policy", &m_garfield_metadata.magnetic_field_domain_policy},
                                         {"nominal_time_reference_policy", &m_garfield_metadata.nominal_time_reference_policy},
                                         {"reach_probe_scheme", &m_garfield_metadata.reach_probe_scheme},
                                         {"electric_field_map", &m_garfield_metadata.electric_field_map},
                                         {"magnetic_field_map", &m_garfield_metadata.magnetic_field_map},
                                         {"gas_file", &m_garfield_metadata.gas_file},
                                         {"electric_field_map_md5", &m_garfield_metadata.electric_field_map_md5},
                                         {"magnetic_field_map_md5", &m_garfield_metadata.magnetic_field_map_md5},
                                         {"gas_file_md5", &m_garfield_metadata.gas_file_md5},
                                         {"cdb_global_tag", &m_garfield_metadata.cdb_global_tag},
                                         {"configuration_label", &m_garfield_metadata.configuration_label},
                                         {"cdb_timestamp", &cdb_timestamp_text},
                                         {"canonical_configuration", &canonical_configuration},
                                         {"configuration_fingerprint_fnv1a64", &m_garfield_metadata.configuration_fingerprint}}))
  {
    std::cerr
        << "PHG4TpcGarfieldTransport::initialize_garfield_full_transport - "
           "missing required metadata"
        << std::endl;
    return false;
  }

  if (schema_name != PHGarfieldForwardMap::SchemaName ||
      transport_contract != PHGarfieldForwardMap::TransportContract ||
      coordinate_frame != "TPC_ENVELOPE_LOCAL" ||
      axis_order_units != "phi_rad,r_cm,z_cm" ||
      transverse_quantity != "delta_r_cm,r0_delta_phi_cm" ||
      time_quantity != "absolute_drift_duration_ns" ||
      reach_encoding != PHGarfieldAdaptiveMap::LeafEncoding ||
      m_garfield_metadata.integrator != "explicit_euler" ||
      m_garfield_metadata.magnetic_field_domain_policy !=
          PHGarfieldForwardMap::MagneticFieldDomainPolicy ||
      m_garfield_metadata.nominal_time_reference_policy !=
          PHGarfieldForwardMap::NominalTimeReferencePolicy ||
      canonical_configuration.empty())
  {
    std::cerr
        << "PHG4TpcGarfieldTransport::initialize_garfield_full_transport - "
           "unsupported schema semantics"
        << std::endl;
    return false;
  }

  const auto metadata_path =
      [metadata_directory](const char *name)
  {
    return std::string(metadata_directory) + name;
  };
  int zero_magnetic_field = -1;
  int cell_center_probes = -1;
  // Earlier schema-9 files used strict radial coverage and omitted this field.
  if (metadata_root->Get("max_radial_field_extension_cm") &&
      !read_parameter(metadata_root, "max_radial_field_extension_cm", m_garfield_metadata.max_radial_field_extension_cm))
  {
    std::cerr << "Invalid radial field extension metadata" << std::endl;
    return false;
  }
  if (!read_parameters<int>(metadata_root, {{"schema_version", &m_garfield_metadata.schema_version},
                                            {"phi_nodes", &m_garfield_metadata.phi_nodes},
                                            {"radial_nodes", &m_garfield_metadata.radial_nodes},
                                            {"longitudinal_nodes", &m_garfield_metadata.longitudinal_nodes},
                                            {"maximum_integration_steps", &m_garfield_metadata.maximum_integration_steps},
                                            {"zero_magnetic_field", &zero_magnetic_field},
                                            {"cell_center_probes", &cell_center_probes}}) ||
      !read_parameters<double>(metadata_root, {{"gas_inner_radius_cm", &m_garfield_metadata.gas_inner_radius_cm},
                                               {"gas_outer_radius_cm", &m_garfield_metadata.gas_outer_radius_cm},
                                               {"central_membrane_half_width_cm", &m_garfield_metadata.central_membrane_half_width_cm},
                                               {"readout_abs_z_cm", &m_garfield_metadata.readout_abs_z_cm},
                                               {"integration_step_ns", &m_garfield_metadata.integration_step_ns},
                                               {"nominal_phg4_drift_velocity_cm_per_ns", &m_garfield_metadata.nominal_phg4_drift_velocity_cm_per_ns},
                                               {"maximum_nominal_time_mismatch", &m_garfield_metadata.maximum_nominal_time_mismatch},
                                               {"scale_zero_reference_time_side0_ns", &m_garfield_metadata.scale_zero_reference_time_side0_ns},
                                               {"scale_zero_reference_time_side1_ns", &m_garfield_metadata.scale_zero_reference_time_side1_ns},
                                               {"scale_zero_maximum_time_mismatch", &m_garfield_metadata.scale_zero_maximum_time_mismatch},
                                               {"maximum_drift_time_ns", &m_garfield_metadata.maximum_drift_time_ns},
                                               {"tpc_place_x_cm", &m_garfield_metadata.tpc_place_x_cm},
                                               {"tpc_place_y_cm", &m_garfield_metadata.tpc_place_y_cm},
                                               {"tpc_place_z_cm", &m_garfield_metadata.tpc_place_z_cm},
                                               {"tpc_rotation_x_rad", &m_garfield_metadata.tpc_rotation_x_rad},
                                               {"tpc_rotation_y_rad", &m_garfield_metadata.tpc_rotation_y_rad},
                                               {"tpc_rotation_z_rad", &m_garfield_metadata.tpc_rotation_z_rad},
                                               {"nominal_electric_field_vcm", &m_garfield_metadata.nominal_electric_field_vcm},
                                               {"space_charge_scale_side0", &m_garfield_metadata.space_charge_scale_side0},
                                               {"space_charge_scale_side1", &m_garfield_metadata.space_charge_scale_side1},
                                               {"magnetic_field_scale", &m_garfield_metadata.magnetic_field_scale}}))
  {
    std::cerr
        << "PHG4TpcGarfieldTransport::initialize_garfield_full_transport - "
           "missing numeric metadata"
        << std::endl;
    return false;
  }
  try
  {
    std::size_t parsed = 0;
    m_garfield_metadata.cdb_timestamp =
        std::stoull(cdb_timestamp_text, &parsed);
    if (parsed != cdb_timestamp_text.size())
    {
      throw std::invalid_argument("trailing timestamp characters");
    }
  }
  catch (const std::exception &)
  {
    std::cerr
        << "PHG4TpcGarfieldTransport::initialize_garfield_full_transport - "
           "invalid CDB timestamp metadata"
        << std::endl;
    return false;
  }

  if (m_garfield_metadata.schema_version != PHGarfieldForwardMap::SchemaVersion ||
      (zero_magnetic_field != 0 && zero_magnetic_field != 1) ||
      cell_center_probes != 1 ||
      !valid_metadata(m_garfield_metadata))
  {
    std::cerr
        << "PHG4TpcGarfieldTransport::initialize_garfield_full_transport - "
           "invalid or unsupported metadata values"
        << std::endl;
    return false;
  }
  m_garfield_metadata.zero_magnetic_field =
      zero_magnetic_field != 0;
  if (m_garfield_metadata.scale_zero_maximum_time_mismatch > m_garfield_metadata.maximum_nominal_time_mismatch)
  {
    std::cerr << "WARNING: LUT gas-model/reference drift-time difference "
              << m_garfield_metadata.scale_zero_maximum_time_mismatch
              << " exceeds warning threshold " << m_garfield_metadata.maximum_nominal_time_mismatch
              << "; retaining the calculated gas-model drift times" << std::endl;
  }
  m_garfield_metadata.cell_center_probes = true;
  const std::string expected_probe_scheme = PHGarfieldAdaptiveMap::ProbeScheme;
  if (m_garfield_metadata.reach_probe_scheme != expected_probe_scheme)
  {
    std::cerr
        << "PHG4TpcGarfieldTransport::initialize_garfield_full_transport - "
           "reach-probe metadata is inconsistent"
        << std::endl;
    return false;
  }
  const double nominal_reference_time_ns =
      (m_garfield_metadata.readout_abs_z_cm -
       m_garfield_metadata.central_membrane_half_width_cm) /
      m_garfield_metadata.nominal_phg4_drift_velocity_cm_per_ns;
  const double observed_reference_mismatch =
      std::max(
          std::abs(
              m_garfield_metadata.scale_zero_reference_time_side0_ns -
              nominal_reference_time_ns),
          std::abs(
              m_garfield_metadata.scale_zero_reference_time_side1_ns -
              nominal_reference_time_ns)) /
      nominal_reference_time_ns;
  if (!close_value(
          observed_reference_mismatch,
          m_garfield_metadata.scale_zero_maximum_time_mismatch))
  {
    std::cerr
        << "PHG4TpcGarfieldTransport::initialize_garfield_full_transport - "
           "scale-zero timing metadata is internally inconsistent"
        << std::endl;
    return false;
  }
  if (m_garfield_metadata.gas_file.empty() ||
      !is_lowercase_hex_digest(
          m_garfield_metadata.gas_file_md5, 32) ||
      (m_garfield_metadata.electric_field_map.empty() !=
       m_garfield_metadata.electric_field_map_md5.empty()) ||
      (!m_garfield_metadata.electric_field_map_md5.empty() &&
       !is_lowercase_hex_digest(
           m_garfield_metadata.electric_field_map_md5, 32)) ||
      (!m_garfield_metadata.magnetic_field_map_md5.empty() &&
       !is_lowercase_hex_digest(
           m_garfield_metadata.magnetic_field_map_md5, 32)) ||
      (!m_garfield_metadata.zero_magnetic_field &&
       (m_garfield_metadata.magnetic_field_map.empty() ||
        !is_lowercase_hex_digest(
            m_garfield_metadata.magnetic_field_map_md5, 32))))
  {
    std::cerr
        << "PHG4TpcGarfieldTransport::initialize_garfield_full_transport - "
           "invalid input-payload provenance"
        << std::endl;
    return false;
  }

  {
    auto &metadata = m_garfield_metadata;
    int use_ifc = -1;
    int use_ofc = -1;
    bool valid = read_named(m_static_tfile.get(), metadata_path("field_model").c_str(), metadata.field_model) &&
                 read_named(m_static_tfile.get(), metadata_path("frame_field_map").c_str(), metadata.frame_field_map) &&
                 read_named(m_static_tfile.get(), metadata_path("frame_field_map_md5").c_str(), metadata.frame_field_map_md5) &&
                 read_parameter(m_static_tfile.get(), metadata_path("use_ifc_voltage_distortion").c_str(), use_ifc) &&
                 read_parameter(m_static_tfile.get(), metadata_path("use_ofc_voltage_distortion").c_str(), use_ofc);
    const auto payload_valid = [](const std::string &path, const std::string &digest)
    {
      return path.empty() ? digest.empty() : is_lowercase_hex_digest(digest, 32);
    };
    valid = valid && payload_valid(metadata.frame_field_map, metadata.frame_field_map_md5) &&
            (use_ifc == 0 || use_ifc == 1) && (use_ofc == 0 || use_ofc == 1) &&
            (metadata.field_model == "per_side_3d" || metadata.field_model == "axisymmetric_2d" || metadata.field_model == "nominal");
    if (metadata.field_model == "per_side_3d" || metadata.field_model == "axisymmetric_2d")
    {
      std::string policy;
      if (!read_named(m_static_tfile.get(), metadata_path("space_charge_z_coordinate_policy").c_str(), policy) ||
          policy != PHGarfieldForwardMap::SpaceChargeZCoordinatePolicy)
      {
        std::cerr << "Missing or incompatible space-charge coordinate policy; regenerate the LUT" << std::endl;
        return false;
      }
    }
    for (std::size_t side = 0; side < 2; ++side)
    {
      const std::string side_tag = "_side" + std::to_string(side);
      const auto path = [&metadata_path, &side_tag](const char *key)
      { return metadata_path((std::string(key) + side_tag).c_str()); };
      valid = read_named(m_static_tfile.get(), path("electric_field_map_3d").c_str(), metadata.electric_field_map_3d[side]) && valid;
      valid = read_named(m_static_tfile.get(), path("electric_field_map_3d_md5").c_str(), metadata.electric_field_map_3d_md5[side]) && valid;
      valid = read_named(m_static_tfile.get(), path("frame_field_map_3d").c_str(), metadata.frame_field_map_3d[side]) && valid;
      valid = read_named(m_static_tfile.get(), path("frame_field_map_3d_md5").c_str(), metadata.frame_field_map_3d_md5[side]) && valid;
      valid = read_parameter(m_static_tfile.get(), path("frame_charge_scale").c_str(), metadata.frame_charge_scale[side]) && valid;
      valid = read_parameter(m_static_tfile.get(), path("cm_field_factor").c_str(), metadata.cm_field_factor[side]) && valid;
      valid = valid && payload_valid(metadata.electric_field_map_3d[side], metadata.electric_field_map_3d_md5[side]) &&
              payload_valid(metadata.frame_field_map_3d[side], metadata.frame_field_map_3d_md5[side]) &&
              std::isfinite(metadata.frame_charge_scale[side]) && std::isfinite(metadata.cm_field_factor[side]) && metadata.cm_field_factor[side] > 0.0;
      valid = valid && ((metadata.field_model == "per_side_3d") != metadata.electric_field_map_3d[side].empty());
    }
    valid = valid && (metadata.frame_field_map_3d[0].empty() == metadata.frame_field_map_3d[1].empty());
    for (std::size_t index = 0; index < 4; ++index)
    {
      valid = read_parameter(m_static_tfile.get(), metadata_path(("field_cage_offset_v_" + std::to_string(index)).c_str()).c_str(),
                             metadata.field_cage_offsets_v[index]) &&
              valid;
      valid = valid && std::isfinite(metadata.field_cage_offsets_v[index]);
    }
    if (!valid)
    {
      std::cerr << "PHG4TpcGarfieldTransport: missing or invalid field provenance" << std::endl;
      return false;
    }
    metadata.use_ifc_voltage_distortion = use_ifc != 0;
    metadata.use_ofc_voltage_distortion = use_ofc != 0;
  }

  {
    auto &metadata = m_garfield_metadata;
    if (!read_parameter(m_static_tfile.get(), metadata_path("interpolation_tolerance_um").c_str(), metadata.interpolation_tolerance_um) ||
        !read_named(m_static_tfile.get(), metadata_path("interpolation_error_probe_scheme").c_str(), metadata.interpolation_error_probe_scheme) ||
        !std::isfinite(metadata.interpolation_tolerance_um) || metadata.interpolation_tolerance_um <= 0. || !metadata.cell_center_probes ||
        metadata.interpolation_error_probe_scheme != PHGarfieldAdaptiveMap::ProbeScheme)
    {
      std::cerr << "Invalid numerical-mask provenance" << std::endl;
      return false;
    }
  }

  const auto fingerprint_config = configuration_from_metadata(m_garfield_metadata);

  PHGarfieldForwardMap::Provenance fingerprint_provenance;
  fingerprint_provenance.nominal_electric_field_vcm =
      m_garfield_metadata.nominal_electric_field_vcm;
  fingerprint_provenance.space_charge_scale_side0 =
      m_garfield_metadata.space_charge_scale_side0;
  fingerprint_provenance.space_charge_scale_side1 =
      m_garfield_metadata.space_charge_scale_side1;
  fingerprint_provenance.magnetic_field_scale =
      m_garfield_metadata.magnetic_field_scale;
  fingerprint_provenance.zero_magnetic_field =
      m_garfield_metadata.zero_magnetic_field;
  fingerprint_provenance.electric_field_map =
      m_garfield_metadata.electric_field_map;
  fingerprint_provenance.magnetic_field_map =
      m_garfield_metadata.magnetic_field_map;
  fingerprint_provenance.gas_file =
      m_garfield_metadata.gas_file;
  fingerprint_provenance.electric_field_map_md5 =
      m_garfield_metadata.electric_field_map_md5;
  fingerprint_provenance.magnetic_field_map_md5 =
      m_garfield_metadata.magnetic_field_map_md5;
  fingerprint_provenance.gas_file_md5 =
      m_garfield_metadata.gas_file_md5;
  fingerprint_provenance.maximum_integration_steps =
      static_cast<unsigned int>(
          m_garfield_metadata.maximum_integration_steps);
  fingerprint_provenance.reach_probe_scheme =
      m_garfield_metadata.reach_probe_scheme;
  fingerprint_provenance.scale_zero_reference_time_side0_ns =
      m_garfield_metadata.scale_zero_reference_time_side0_ns;
  fingerprint_provenance.scale_zero_reference_time_side1_ns =
      m_garfield_metadata.scale_zero_reference_time_side1_ns;
  fingerprint_provenance.scale_zero_maximum_time_mismatch =
      m_garfield_metadata.scale_zero_maximum_time_mismatch;

  fingerprint_provenance.field_model = m_garfield_metadata.field_model;
  fingerprint_provenance.electric_field_map_3d = m_garfield_metadata.electric_field_map_3d;
  fingerprint_provenance.electric_field_map_3d_md5 = m_garfield_metadata.electric_field_map_3d_md5;
  fingerprint_provenance.frame_field_map = m_garfield_metadata.frame_field_map;
  fingerprint_provenance.frame_field_map_md5 = m_garfield_metadata.frame_field_map_md5;
  fingerprint_provenance.frame_field_map_3d = m_garfield_metadata.frame_field_map_3d;
  fingerprint_provenance.frame_field_map_3d_md5 = m_garfield_metadata.frame_field_map_3d_md5;
  fingerprint_provenance.frame_charge_scale = m_garfield_metadata.frame_charge_scale;
  fingerprint_provenance.cm_field_factor = m_garfield_metadata.cm_field_factor;
  fingerprint_provenance.field_cage_offsets_v = m_garfield_metadata.field_cage_offsets_v;
  fingerprint_provenance.use_ifc_voltage_distortion = m_garfield_metadata.use_ifc_voltage_distortion;
  fingerprint_provenance.use_ofc_voltage_distortion = m_garfield_metadata.use_ofc_voltage_distortion;

  const std::string reconstructed_configuration =
      PHGarfieldForwardMap::BuildCanonicalConfiguration(
          fingerprint_config,
          fingerprint_provenance);
  if (canonical_configuration != reconstructed_configuration ||
      m_garfield_metadata.configuration_fingerprint !=
          PHGarfieldForwardMap::Fingerprint(reconstructed_configuration))
  {
    std::cerr
        << "PHG4TpcGarfieldTransport::initialize_garfield_full_transport - "
           "configuration fingerprint is not bound to the stored metadata"
        << std::endl;
    return false;
  }

  return initialize_garfield_compact_transport();
}

bool PHG4TpcGarfieldTransport::initialize_garfield_compact_transport()
{
  if (!m_static_tfile || m_static_tfile->TestBit(TFile::kRecovered))
  {
    return false;
  }
  Long64_t first = -1;
  Long64_t end = -1;
  if (!read_parameter(m_static_tfile.get(),
                      "GarfieldFullTransport/Metadata/generation_root_first", first) ||
      !read_parameter(m_static_tfile.get(),
                      "GarfieldFullTransport/Metadata/generation_root_end", end) ||
      first < 0 || end < first)
  {
    return false;
  }
  const auto configuration = configuration_from_metadata(m_garfield_metadata);
  auto compact = std::make_unique<CompactTransportData>();
  if (!PHGarfieldCompactMap::Read(m_static_tfile->GetDirectory("GarfieldFullTransport/Runtime"),
                                  PHGarfieldAdaptiveMap::FromConfig(configuration), compact->data,
                                  compact_limits(m_compactReadLimits), std::cerr, true) ||
      compact->data.first_root != static_cast<std::uint64_t>(first) ||
      compact->data.end_root != static_cast<std::uint64_t>(end) ||
      compact->data.guard_um != m_garfield_metadata.interpolation_tolerance_um ||
      compact->data.maximum_drift_time_ns != m_garfield_metadata.maximum_drift_time_ns ||
      compact->data.configuration_fingerprint_fnv1a64 != m_garfield_metadata.configuration_fingerprint)
  {
    std::cerr << "Compact configuration, topology, range, guard or duration mismatch" << std::endl;
    return false;
  }
  const auto &data = compact->data;
  m_garfield_metadata.adaptive_layout = PHGarfieldCompactMap::Layout;
  m_garfield_metadata.adaptive_policy = data.canonical_policy;
  m_garfield_metadata.adaptive_all_lost_policy = PHGarfieldAdaptiveMap::AllLostPolicy;
  m_garfield_metadata.adaptive_max_depth = static_cast<int>(data.max_depth);
  m_garfield_metadata.adaptive_max_nodes_per_root = data.max_nodes_per_root;
  m_garfield_metadata.adaptive_max_queries_per_root = data.max_queries_per_root;
  m_garfield_metadata.adaptive_cell_count = data.nodes.size();
  m_garfield_metadata.adaptive_root_count = data.end_root - data.first_root;
  m_garfield_metadata.compact_value_count = data.values.size();
  m_garfield_metadata.compact_corner_count = data.corners.size();
  m_garfield_metadata.compact_read_limits = m_compactReadLimits;
  m_garfield_metadata.compact_read_limits_explicit = m_compactReadLimitsExplicit;
  m_garfieldCompact = std::move(compact);
  m_static_tfile.reset();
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
  ++m_boundaryFallbackStats.adaptive_leaf_queries;
  m_boundaryFallbackStats.adaptive_max_depth_seen = std::max(
      m_boundaryFallbackStats.adaptive_max_depth_seen,
      static_cast<unsigned long long>(cell.depth));
  const auto preserve_source = [&sample, &cell]()
  {
    sample.used_adaptive_lookup = true;
    sample.adaptive_cell_id = cell.cell_id;
    sample.adaptive_depth = cell.depth;
    sample.adaptive_leaf_class = cell.leaf_class;
    sample.adaptive_fallback_reason = cell.fallback_reason;
  };
  preserve_source();
  const auto source = static_cast<PHGarfieldAdaptiveMap::LeafClass>(cell.leaf_class);
  if (source != PHGarfieldAdaptiveMap::LeafClass::Certified)
  {
    switch (source)
    {
    case PHGarfieldAdaptiveMap::LeafClass::Mixed:
      ++m_boundaryFallbackStats.adaptive_mixed_queries;
      break;
    case PHGarfieldAdaptiveMap::LeafClass::AllLost:
      ++m_boundaryFallbackStats.adaptive_lost_queries;
      break;
    case PHGarfieldAdaptiveMap::LeafClass::NumericallyUnresolved:
      ++m_boundaryFallbackStats.adaptive_numerical_queries;
      break;
    case PHGarfieldAdaptiveMap::LeafClass::Uncertified:
      ++m_boundaryFallbackStats.adaptive_uncertified_queries;
      break;
    default:
      return GarfieldTransportQueryStatus::Invalid;
    }
    if (cell.fallback_reason <= 0 ||
        static_cast<std::size_t>(cell.fallback_reason) >= m_boundaryFallbackStats.adaptive_direct_reason_queries.size())
    {
      return GarfieldTransportQueryStatus::Invalid;
    }
    // FastApproximate never integrates leaves with sampled physical loss.
    // Numeric/budget leaves can use separately retained usable corners;
    // absent or unsafe support is handled below, without inventing a value.
    if (m_nonCertifiedCellPolicy == NonCertifiedCellPolicy::FastApproximate)
    {
      if (source == PHGarfieldAdaptiveMap::LeafClass::Mixed ||
          source == PHGarfieldAdaptiveMap::LeafClass::AllLost)
      {
        ++m_boundaryFallbackStats.physical_policy_discarded_queries;
        return GarfieldTransportQueryStatus::DiscardedByLutPolicy;
      }
      PHGarfieldForwardMap::NodeValue value;
      bool certified = false;
      const bool interpolated = PHGarfieldCompactMap::InterpolateRelaxed(
          m_garfieldCompact->data, cell, phi, r, z, value, certified);
      if (interpolated && !certified && value.reaches_readout &&
          valid_reaching_transport(r, value.delta_r_cm, value.delta_rphi_cm, value.drift_time_ns, m_garfield_metadata))
      {
        sample.reach = ReachCellClass::AllReach;
        sample.used_relaxed_interpolation = true;
        sample.delta_r_cm = value.delta_r_cm;
        sample.delta_rphi_cm = value.delta_rphi_cm;
        sample.drift_time_ns = value.drift_time_ns;
        return GarfieldTransportQueryStatus::Success;
      }
      ++m_boundaryFallbackStats.relaxed_unavailable_or_unsafe_queries;
      if (!m_garfieldBoundaryFallback)
      {
        ++m_boundaryFallbackStats.unavailable_policy_discarded_queries;
        return GarfieldTransportQueryStatus::DiscardedByLutPolicy;
      }
    }
    if (!m_garfieldBoundaryFallback)
    {
      return GarfieldTransportQueryStatus::Invalid;
    }
    const auto reason = static_cast<PHGarfieldAdaptiveMap::FallbackReason>(cell.fallback_reason);
    const bool numerical = reason != PHGarfieldAdaptiveMap::FallbackReason::PhysicalMixed &&
                           reason != PHGarfieldAdaptiveMap::FallbackReason::SampledAllLost;
    if (numerical)
    {
      ++m_boundaryFallbackStats.adaptive_numerical_direct_queries;
    }
    else
    {
      ++m_boundaryFallbackStats.adaptive_physical_direct_queries;
    }
    ++m_boundaryFallbackStats.adaptive_direct_reason_queries[static_cast<std::size_t>(cell.fallback_reason)];
    const auto status = query_garfield_boundary_fallback(r, phi, z, sample, numerical);
    if (status == GarfieldTransportQueryStatus::Success && sample.reach == ReachCellClass::AllReach)
    {
      ++m_boundaryFallbackStats.adaptive_direct_reaching_queries;
    }
    else if (status == GarfieldTransportQueryStatus::Success && sample.reach == ReachCellClass::AllLost)
    {
      ++m_boundaryFallbackStats.adaptive_direct_physical_losses;
    }
    else
    {
      ++m_boundaryFallbackStats.adaptive_direct_failures;
    }
    // The direct fallback resets the sample; retain the actual adaptive source
    // independently of the subsequently observed reaching/loss classification.
    preserve_source();
    return status;
  }
  PHGarfieldForwardMap::NodeValue value;
  const bool interpolated = PHGarfieldCompactMap::Interpolate(
      m_garfieldCompact->data, cell, phi, r, z, value);
  if (!interpolated || !value.reaches_readout ||
      !valid_reaching_transport(r, value.delta_r_cm, value.delta_rphi_cm, value.drift_time_ns, m_garfield_metadata))
  {
    return GarfieldTransportQueryStatus::Invalid;
  }
  sample.reach = ReachCellClass::AllReach;
  sample.delta_r_cm = value.delta_r_cm;
  sample.delta_rphi_cm = value.delta_rphi_cm;
  sample.drift_time_ns = value.drift_time_ns;
  ++m_boundaryFallbackStats.adaptive_interpolated_queries;
  return GarfieldTransportQueryStatus::Success;
}

//__________________________________________________________________________________________________________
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
  else if (sample.used_direct_fallback && sample.direct_fallback_reason == 1)
  {
    ++m_boundaryFallbackStats.mixed_direct_queries;
  }
  else if (sample.used_direct_fallback && sample.direct_fallback_reason == 2)
  {
    ++m_boundaryFallbackStats.numerical_direct_queries;
  }
  else if (sample.reach == ReachCellClass::AllReach)
  {
    ++m_boundaryFallbackStats.lut_reaching_queries;
    if (sample.used_relaxed_interpolation)
    {
      ++m_boundaryFallbackStats.relaxed_queries;
    }
  }
  else if (sample.reach == ReachCellClass::AllLost)
  {
    ++m_boundaryFallbackStats.lut_lost_queries;
  }
  else if (sample.reach == ReachCellClass::Mixed)
  {
    ++m_boundaryFallbackStats.unresolved_mixed_queries;
  }
  else
  {
    ++m_boundaryFallbackStats.invalid_queries;
    return GarfieldTransportQueryStatus::Invalid;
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
  m_static_tfile.reset();
  m_static_distortion_filename.clear();
}

bool PHG4TpcGarfieldTransport::Init(const std::string &filename)
{
  Reset();
  m_static_distortion_filename = filename;
  try
  {
    m_static_tfile = std::make_unique<TFile>(filename.c_str(), "READ");
    if (!m_static_tfile->IsOpen() || m_static_tfile->IsZombie() ||
        m_static_tfile->TestBit(TFile::kRecovered) || !initialize_garfield_full_transport() ||
        !validate_fallback_policy() ||
        (m_garfieldBoundaryFallback && !initialize_garfield_boundary_fallback()))
    {
      return false;
    }
  }
  catch (const std::exception &exception)
  {
    std::cerr << "PHG4TpcGarfieldTransport::Init - " << filename << ": "
              << exception.what() << std::endl;
    return false;
  }
  m_initialized = true;
  return true;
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
  const auto required = m_garfieldCompact
                            ? PHGarfieldCompactMap::CountNonCertifiedLeaves(m_garfieldCompact->data)
                            : 0ULL;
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
