#include "../PHG4TpcDistortion.h"

#include <tpcforwardtransport/PHGarfieldAdaptiveMap.h>
#include <tpcforwardtransport/PHGarfieldCompactMap.h>
#include <tpcforwardtransport/PHGarfieldForwardMap.h>
#include <tpcforwardtransport/PHGarfieldForwardTransport.h>

#include <TDirectory.h>
#include <TFile.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TROOT.h>
#include <TSeqCollection.h>
#include <TTree.h>

#include <unistd.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

namespace
{
  constexpr int PhiNodes = 3;
  constexpr int RadialNodes = 2;
  constexpr int LongitudinalNodes = 2;
  constexpr double InnerRadiusCm = 20.0;
  constexpr double OuterRadiusCm = 30.0;
  constexpr double CentralMembraneHalfWidthCm = 1.0;
  constexpr double ReadoutAbsZCm = 100.0;
  constexpr double TwoPi = 2.0 * std::numbers::pi;

  class TemporaryFile
  {
   public:
    TemporaryFile()
    {
      std::string pattern = "/tmp/PHG4TpcGarfieldLutTest.XXXXXX.root";
      const int descriptor = mkstemps(pattern.data(), 5);
      if (descriptor < 0)
      {
        throw std::runtime_error("Could not reserve temporary LUT file");
      }
      close(descriptor);
      m_filename = std::move(pattern);
    }

    TemporaryFile(const TemporaryFile &) = delete;
    TemporaryFile &operator=(const TemporaryFile &) = delete;
    TemporaryFile(TemporaryFile &&) = delete;
    TemporaryFile &operator=(TemporaryFile &&) = delete;
    ~TemporaryFile() { std::remove(m_filename.c_str()); }

    const std::string &filename() const { return m_filename; }

   private:
    std::string m_filename;
  };

  std::uint64_t fnv1a64(const std::string &text)
  {
    std::uint64_t value = 14695981039346656037ULL;
    for (const unsigned char character : text)
    {
      value ^= character;
      value *= 1099511628211ULL;
    }
    return value;
  }

  std::string hexadecimal(const std::uint64_t value)
  {
    std::ostringstream output;
    output << std::hex << std::setfill('0') << std::setw(16) << value;
    return output.str();
  }

  template <class T>
  void write_parameter(const char *name, const T value)
  {
    TParameter<T> parameter(name, value);
    parameter.Write();
  }

  void write_named(const char *name, const std::string &value)
  {
    TNamed named(name, value.c_str());
    named.Write();
  }

  // Metadata is deliberately written independently of WriteMetadata so a
  // matching producer/reader bug cannot manufacture its own expected fixture.
  bool write_synthetic_lut(const std::string &filename, const PHGarfieldAdaptiveMap::Data &source,
                           double radial_extension_cm = .3, double reference_time_difference = 0.)
  {
    const auto *adaptive = &source;
    std::unique_ptr<TFile> output(TFile::Open(filename.c_str(), "RECREATE"));
    if (!output || output->IsZombie())
    {
      return false;
    }

    TDirectory *transport = output->mkdir("GarfieldFullTransport");
    if (!transport)
    {
      return false;
    }
    transport->cd();

    TDirectory *metadata = transport->mkdir("Metadata");
    if (!metadata)
    {
      return false;
    }
    metadata->cd();

    PHGarfieldForwardMap::Config fingerprint_config;
    fingerprint_config.max_radial_field_extension_cm = radial_extension_cm;
    fingerprint_config.phi_nodes = PhiNodes;
    fingerprint_config.radial_nodes = RadialNodes;
    fingerprint_config.longitudinal_nodes = LongitudinalNodes;
    fingerprint_config.inner_radius_cm = InnerRadiusCm;
    fingerprint_config.outer_radius_cm = OuterRadiusCm;
    fingerprint_config.central_membrane_half_width_cm =
        CentralMembraneHalfWidthCm;
    fingerprint_config.readout_abs_z_cm = ReadoutAbsZCm;
    fingerprint_config.integration_step_ns = 12.5;
    fingerprint_config.nominal_phg4_drift_velocity_cm_per_ns =
        0.00755;
    fingerprint_config.maximum_nominal_time_mismatch = 0.02;
    fingerprint_config.cdb_global_tag = "SYNTHETIC";
    fingerprint_config.cdb_timestamp = 1;
    fingerprint_config.configuration_label =
        "synthetic reader fixture";

    PHGarfieldForwardMap::Provenance fingerprint_provenance;
    fingerprint_provenance.nominal_electric_field_vcm = 400.0;
    fingerprint_provenance.space_charge_scale_side0 = 1.0;
    fingerprint_provenance.space_charge_scale_side1 = 1.0;
    fingerprint_provenance.magnetic_field_scale = 1.0;
    fingerprint_provenance.zero_magnetic_field = true;
    fingerprint_provenance.gas_file = "synthetic.gas";
    fingerprint_provenance.gas_file_md5 =
        "00000000000000000000000000000000";
    fingerprint_provenance.maximum_integration_steps = 1000;
    fingerprint_provenance.reach_probe_scheme =
        "corners+center+faces+cage-biased-v1";
    const double nominal_reference_time_ns =
        (ReadoutAbsZCm - CentralMembraneHalfWidthCm) /
        fingerprint_config.nominal_phg4_drift_velocity_cm_per_ns * (1. + reference_time_difference);
    fingerprint_provenance.scale_zero_reference_time_side0_ns =
        nominal_reference_time_ns;
    fingerprint_provenance.scale_zero_reference_time_side1_ns =
        nominal_reference_time_ns;
    fingerprint_provenance.scale_zero_maximum_time_mismatch = reference_time_difference;
    {
      fingerprint_provenance.field_model = "per_side_3d";
      fingerprint_provenance.electric_field_map_3d = {{"south.root", "north.root"}};
      fingerprint_provenance.electric_field_map_3d_md5 = {{std::string(32, 'a'), std::string(32, 'b')}};
      fingerprint_provenance.frame_field_map_3d = {{"frames_south.root", "frames_north.root"}};
      fingerprint_provenance.frame_field_map_3d_md5 = {{std::string(32, 'c'), std::string(32, 'd')}};
      fingerprint_provenance.frame_charge_scale = {{-180.0, -180.0}};
    }
    fingerprint_provenance.reach_probe_scheme = PHGarfieldAdaptiveMap::ProbeScheme;
    fingerprint_config.interpolation_tolerance_um = adaptive->policy.guard_um;
    const int schema_version = PHGarfieldForwardMap::SchemaVersion;
    const std::string canonical_configuration =
        PHGarfieldForwardMap::BuildCanonicalConfiguration(
            fingerprint_config,
            fingerprint_provenance);
    write_named("schema_name", PHGarfieldForwardMap::SchemaName);
    write_parameter(
        "schema_version", schema_version);
    write_named(
        "transport_contract", PHGarfieldForwardMap::TransportContract);
    write_named("coordinate_frame", "TPC_ENVELOPE_LOCAL");
    write_named("axis_order_units", "phi_rad,r_cm,z_cm");
    write_named(
        "transverse_quantity", "delta_r_cm,r0_delta_phi_cm");
    write_named("time_quantity", "absolute_drift_duration_ns");
    write_named("integrator", "explicit_euler");
    write_named(
        "magnetic_field_domain_policy",
        PHGarfieldForwardMap::MagneticFieldDomainPolicy);
    write_named(
        "nominal_time_reference_policy",
        PHGarfieldForwardMap::NominalTimeReferencePolicy);
    write_named("reach_encoding", PHGarfieldAdaptiveMap::LeafEncoding);
    {
      write_parameter("interpolation_tolerance_um", fingerprint_config.interpolation_tolerance_um);
      write_named("interpolation_error_probe_scheme", PHGarfieldAdaptiveMap::ProbeScheme);
    }
    write_named(
        "reach_probe_scheme", fingerprint_provenance.reach_probe_scheme);
    write_named("configuration_label", "synthetic reader fixture");
    {
      write_named("field_model", fingerprint_provenance.field_model);
      write_named("space_charge_z_coordinate_policy", PHGarfieldForwardMap::SpaceChargeZCoordinatePolicy);
      write_named("frame_field_map", "");
      write_named("frame_field_map_md5", "");
      for (std::size_t side = 0; side < 2; ++side)
      {
        const std::string side_tag = "_side" + std::to_string(side);
        write_named(("electric_field_map_3d" + side_tag).c_str(), fingerprint_provenance.electric_field_map_3d[side]);
        write_named(("electric_field_map_3d_md5" + side_tag).c_str(), fingerprint_provenance.electric_field_map_3d_md5[side]);
        write_named(("frame_field_map_3d" + side_tag).c_str(), fingerprint_provenance.frame_field_map_3d[side]);
        write_named(("frame_field_map_3d_md5" + side_tag).c_str(), fingerprint_provenance.frame_field_map_3d_md5[side]);
        write_parameter(("frame_charge_scale" + side_tag).c_str(), -180.0);
        write_parameter(("cm_field_factor" + side_tag).c_str(), 1.0);
      }
      write_parameter("use_ifc_voltage_distortion", 0);
      write_parameter("use_ofc_voltage_distortion", 0);
      for (std::size_t index = 0; index < 4; ++index)
      {
        write_parameter(("field_cage_offset_v_" + std::to_string(index)).c_str(), 0.0);
      }
    }
    write_named("electric_field_map", "");
    write_named("magnetic_field_map", "");
    write_named("gas_file", "synthetic.gas");
    write_named("electric_field_map_md5", "");
    write_named("magnetic_field_map_md5", "");
    write_named("gas_file_md5", "00000000000000000000000000000000");
    write_named("cdb_global_tag", "SYNTHETIC");
    write_named("canonical_configuration", canonical_configuration);
    write_named(
        "configuration_fingerprint_fnv1a64",
        hexadecimal(fnv1a64(canonical_configuration)));

    write_parameter("phi_nodes", PhiNodes);
    write_parameter("radial_nodes", RadialNodes);
    write_parameter("longitudinal_nodes", LongitudinalNodes);
    write_parameter("gas_inner_radius_cm", InnerRadiusCm);
    write_parameter("gas_outer_radius_cm", OuterRadiusCm);
    if (radial_extension_cm > 0.)
    {
      write_parameter("max_radial_field_extension_cm", radial_extension_cm);
    }
    write_parameter(
        "central_membrane_half_width_cm",
        CentralMembraneHalfWidthCm);
    write_parameter("readout_abs_z_cm", ReadoutAbsZCm);
    write_parameter("integration_step_ns", 12.5);
    write_parameter(
        "nominal_phg4_drift_velocity_cm_per_ns", 0.00755);
    write_parameter("maximum_nominal_time_mismatch", 0.02);
    write_parameter(
        "scale_zero_reference_time_side0_ns",
        nominal_reference_time_ns);
    write_parameter(
        "scale_zero_reference_time_side1_ns",
        nominal_reference_time_ns);
    write_parameter("scale_zero_maximum_time_mismatch", reference_time_difference);
    write_parameter("maximum_drift_time_ns", adaptive->maximum_drift_time_ns);
    {
      write_parameter("generation_root_first", static_cast<Long64_t>(adaptive->first_root));
      write_parameter("generation_root_end", static_cast<Long64_t>(adaptive->end_root));
    }
    write_parameter("tpc_place_x_cm", 0.0);
    write_parameter("tpc_place_y_cm", 0.0);
    write_parameter("tpc_place_z_cm", 0.0);
    write_parameter("tpc_rotation_x_rad", 0.0);
    write_parameter("tpc_rotation_y_rad", 0.0);
    write_parameter("tpc_rotation_z_rad", 0.0);
    write_parameter("nominal_electric_field_vcm", 400.0);
    write_parameter("space_charge_scale_side0", 1.0);
    write_parameter("space_charge_scale_side1", 1.0);
    write_parameter("magnetic_field_scale", 1.0);
    write_parameter("zero_magnetic_field", 1);
    write_parameter("maximum_integration_steps", 1000);
    write_parameter("cell_center_probes", 1);
    write_named("reach_probe_trajectories", "0");
    write_named("cdb_timestamp", "1");

    PHGarfieldCompactMap::Data packed;
    if (!PHGarfieldCompactMap::Pack(source, hexadecimal(fnv1a64(canonical_configuration)),
                                    packed, PHGarfieldCompactMap::Limits{}, std::cerr, false) ||
        !PHGarfieldCompactMap::Write(transport->mkdir("Runtime"), packed,
                                     PHGarfieldCompactMap::Limits{}, std::cerr))
    {
      return false;
    }

    output->Write();
    output->Flush();
    const bool write_ok =
        !output->TestBit(TFile::kWriteError) &&
        output->GetBytesWritten() > 0;
    output->Close();
    return write_ok;
  }

  bool close_sample(
      const PHG4TpcDistortion::GarfieldTransportSample &first,
      const PHG4TpcDistortion::GarfieldTransportSample &second)
  {
    constexpr double tolerance = 1.0e-11;
    return first.reach == second.reach &&
           std::abs(first.delta_r_cm - second.delta_r_cm) < tolerance &&
           std::abs(first.delta_rphi_cm - second.delta_rphi_cm) <
               tolerance &&
           std::abs(first.drift_time_ns - second.drift_time_ns) <
               tolerance;
  }

  PHGarfieldForwardMap::Config adaptive_geometry_configuration()
  {
    PHGarfieldForwardMap::Config config;
    config.phi_nodes = PhiNodes;
    config.radial_nodes = RadialNodes;
    config.longitudinal_nodes = LongitudinalNodes;
    config.inner_radius_cm = InnerRadiusCm;
    config.outer_radius_cm = OuterRadiusCm;
    config.central_membrane_half_width_cm = CentralMembraneHalfWidthCm;
    config.readout_abs_z_cm = ReadoutAbsZCm;
    return config;
  }

  // An explicit analytic numerical fixture, not a gas/detector response model.
  // Its quadratic radial term requires a radial split at the10um guard; its
  // drift duration is linear in signed z within each side and zero at readout.
  bool build_adaptive_fixture(PHGarfieldAdaptiveMap::Data &data,
                              const unsigned int query_budget = 2048,
                              const bool partial = false,
                              const unsigned int node_budget = 127,
                              const bool physical_loss_fixture = false)
  {
    const auto geometry = PHGarfieldAdaptiveMap::FromConfig(adaptive_geometry_configuration());
    PHGarfieldAdaptiveMap::Policy policy;
    policy.guard_um = 10.;
    policy.max_queries_per_root = query_budget;
    policy.max_nodes_per_root = node_budget;
    const auto sampler = [physical_loss_fixture](const std::array<double, 3> &coordinate,
                                                 PHGarfieldAdaptiveMap::Point &point, std::ostream &)
    {
      point.coordinate = coordinate;
      point.reaches = 1;
      point.forward_status = static_cast<int>(PHGarfieldForwardTransport::ForwardDriftStatus::ReachedReadout);
      const double drift = ReadoutAbsZCm - std::abs(coordinate[2]);
      if (physical_loss_fixture && drift > 0.)
      {
        point.reaches = 0;
        point.forward_status = static_cast<int>(PHGarfieldForwardTransport::ForwardDriftStatus::LeftDriftVolume);
        point.value = {{0., 0., 0.}};
        return true;
      }
      const double fraction = drift / (ReadoutAbsZCm - CentralMembraneHalfWidthCm);
      point.value = {{1.e-4 * (coordinate[1] - InnerRadiusCm) *
                          (OuterRadiusCm - coordinate[1]) * fraction,
                      1.e-5 * std::sin(coordinate[0]) * fraction, 10. * drift}};
      return true;
    };
    PHGarfieldAdaptiveMap::BuildSummary summary;
    std::ostringstream log;
    const auto end = PHGarfieldAdaptiveMap::RootCount(geometry) - (partial ? 1U : 0U);
    return PHGarfieldAdaptiveMap::Build(geometry, policy, 0, end, sampler, data, summary, log, std::cerr);
  }

  bool reader_fixtures(double radial_extension_cm = .3, double reference_time_difference = 0.)
  {
    using Map = PHGarfieldAdaptiveMap;
    using Status = PHG4TpcDistortion::GarfieldTransportQueryStatus;
    Map::Data data;
    TemporaryFile file;
    if (!build_adaptive_fixture(data) ||
        !write_synthetic_lut(file.filename(), data, radial_extension_cm, reference_time_difference))
    {
      std::cerr << "Could not build analytic adaptive ROOT fixture\n";
      return false;
    }
    unsigned int splits = 0;
    for (const auto &cell : data.cells)
    {
      if (cell.split_axis >= 0)
      {
        if (cell.split_axis != 1)
        {
          std::cerr << "Analytic radial curvature refined another axis\n";
          return false;
        }
        ++splits;
      }
    }
    if (!splits)
    {
      std::cerr << "Adaptive fixture never refined radial curvature\n";
      return false;
    }
    PHG4TpcDistortion map;
    map.set_application_mode(PHG4TpcDistortion::ApplicationMode::GarfieldFullTransport);
    map.set_do_static_distortions(true);
    map.set_static_distortion_filename(file.filename());
    map.Init();
    const auto &metadata = map.garfield_lut_metadata();
    if (metadata.schema_version != PHGarfieldForwardMap::SchemaVersion || metadata.interpolation_tolerance_um != 10. ||
        metadata.max_radial_field_extension_cm != radial_extension_cm ||
        metadata.scale_zero_maximum_time_mismatch != reference_time_difference ||
        metadata.adaptive_cell_count != data.cells.size() ||
        metadata.adaptive_root_count != data.roots.size() ||
        metadata.adaptive_all_lost_policy != Map::AllLostPolicy ||
        gROOT->GetListOfFiles()->FindObject(file.filename().c_str()))
    {
      std::cerr << "Adaptive metadata or owning-reader lifetime mismatch\n";
      return false;
    }
    // The reader must remain usable without an open ROOT file or live TTree.
    if (std::remove(file.filename().c_str()) != 0)
    {
      return false;
    }
    unsigned long long leaf_queries = 0;
    unsigned long long readout_queries = 0;
    for (const double z : {-99., -50.5, -1., 1., 50.5, 99.})
    {
      for (const double radius : {InnerRadiusCm, 22.5, 25., 27.5, OuterRadiusCm})
      {
        for (const double phi : {.2, 2.4, 5.1})
        {
          PHG4TpcDistortion::GarfieldTransportSample sample;
          if (map.query_garfield_transport(radius, phi, z, sample) != Status::Success ||
              !sample.used_adaptive_lookup || sample.used_direct_fallback ||
              sample.adaptive_leaf_class != static_cast<int>(Map::LeafClass::Certified))
          {
            std::cerr << "Certified adaptive query failed\n";
            return false;
          }
          ++leaf_queries;
          const auto found = std::find_if(data.cells.begin(), data.cells.end(),
                                          [&sample](const auto &cell)
                                          { return cell.id == sample.adaptive_cell_id; });
          if (found == data.cells.end())
          {
            return false;
          }
          // Independently reconstruct the tensor weights from persisted corner
          // values. Do not call the implementation's Interpolate for expected values.
          std::array<double, 3> expected{{0., 0., 0.}};
          const std::array<double, 3> coordinate{{phi, radius, z}};
          for (unsigned int corner = 0; corner < 8; ++corner)
          {
            double weight = 1.;
            for (unsigned int axis = 0; axis < 3; ++axis)
            {
              const double fraction = (coordinate[axis] - found->lo[axis]) / (found->hi[axis] - found->lo[axis]);
              weight *= (corner & (1U << (2U - axis))) ? fraction : 1. - fraction;
            }
            const auto point = std::find_if(data.points.begin(), data.points.end(),
                                            [id = found->corner_id[corner]](const auto &value)
                                            { return value.id == static_cast<std::uint64_t>(id); });
            if (point == data.points.end())
            {
              return false;
            }
            for (unsigned int component = 0; component < 3; ++component)
            {
              expected[component] += weight * point->value[component];
            }
          }
          if (std::abs(sample.delta_r_cm - expected[0]) > 1.e-12 ||
              std::abs(sample.delta_rphi_cm - expected[1]) > 1.e-12 ||
              std::abs(sample.drift_time_ns - expected[2]) > 1.e-10)
          {
            std::cerr << "Adaptive tensor interpolation disagrees with independent weights\n";
            return false;
          }
          const double truth = 1.e-4 * (radius - InnerRadiusCm) * (OuterRadiusCm - radius) *
                               (ReadoutAbsZCm - std::abs(z)) / (ReadoutAbsZCm - CentralMembraneHalfWidthCm);
          if (1.e4 * std::abs(sample.delta_r_cm - truth) > 10. + 1.e-8)
          {
            std::cerr << "Analytic adaptive interpolation exceeds fixture guard\n";
            return false;
          }
          // Midpoint equality must select the upper radial child, even though
          // the shared face has continuous values from either child.
          if (radius == 25.)
          {
            const auto root = std::find_if(data.roots.begin(), data.roots.end(),
                                           [&found](const auto &value)
                                           { return value.root_id == found->root_id; });
            if (root == data.roots.end())
            {
              return false;
            }
            const auto parent = std::find_if(data.cells.begin(), data.cells.end(),
                                             [&root](const auto &value)
                                             { return value.id == root->cell_id; });
            if (parent == data.cells.end() || parent->child_id[1] != static_cast<std::int64_t>(sample.adaptive_cell_id))
            {
              std::cerr << "Adaptive split equality did not choose upper child\n";
              return false;
            }
          }
        }
      }
    }
    for (const double z : {-1., 1.})
    {
      for (const auto &pair : {std::array<double, 2>{{-1.e-8, TwoPi - 1.e-8}},
                               std::array<double, 2>{{1.e-8, TwoPi + 1.e-8}},
                               std::array<double, 2>{{0., TwoPi}}})
      {
        PHG4TpcDistortion::GarfieldTransportSample first;
        PHG4TpcDistortion::GarfieldTransportSample second;
        if (map.query_garfield_transport(25., pair[0], z, first) != Status::Success ||
            map.query_garfield_transport(25., pair[1], z, second) != Status::Success ||
            !close_sample(first, second) || first.adaptive_cell_id != second.adaptive_cell_id)
        {
          std::cerr << "Adaptive periodic seam mismatch\n";
          return false;
        }
        leaf_queries += 2;
      }
    }
    for (const double z : {-ReadoutAbsZCm, ReadoutAbsZCm})
    {
      for (const double radius : {InnerRadiusCm, 25., OuterRadiusCm})
      {
        PHG4TpcDistortion::GarfieldTransportSample sample;
        if (map.query_garfield_transport(radius, TwoPi, z, sample) != Status::Success ||
            sample.reach != PHG4TpcDistortion::ReachCellClass::AllReach ||
            sample.used_adaptive_lookup || sample.used_direct_fallback ||
            sample.delta_r_cm != 0. || sample.delta_rphi_cm != 0. || sample.drift_time_ns != 0.)
        {
          std::cerr << "Adaptive readout endpoint is not exact zero\n";
          return false;
        }
        ++readout_queries;
      }
    }
    PHG4TpcDistortion::GarfieldTransportSample invalid;
    if (map.query_garfield_transport(25., 0., 0., invalid) != Status::OutsideDriftVolume ||
        map.query_garfield_transport(25., std::numeric_limits<double>::quiet_NaN(), 1., invalid) != Status::Invalid)
    {
      return false;
    }
    const auto &stats = map.boundary_fallback_stats();
    if (stats.adaptive_leaf_queries != leaf_queries || stats.adaptive_interpolated_queries != leaf_queries ||
        stats.adaptive_readout_queries != readout_queries || stats.adaptive_queries != leaf_queries + readout_queries ||
        stats.total_queries != leaf_queries + readout_queries + 2 || stats.outside_queries != 1 || stats.invalid_queries != 1 ||
        stats.lut_reaching_queries != leaf_queries + readout_queries || stats.calls != 0 || stats.adaptive_max_depth_seen != 1)
    {
      std::cerr << "Adaptive query/source counter partition mismatch\n";
      return false;
    }
    // Reinitializing the dispatcher in legacy mode must release the old LUT
    // and its metadata/counters rather than retain a usable stale reader.
    map.set_application_mode(PHG4TpcDistortion::ApplicationMode::LegacyDisplacement);
    map.set_do_static_distortions(false);
    map.Init();
    if (map.garfield_lut_metadata().schema_version != 0 || map.boundary_fallback_stats().total_queries != 0)
    {
      std::cerr << "Legacy reinitialization retained stale Garfield state\n";
      return false;
    }
    return true;
  }

  bool check_fast_policy(const PHG4TpcGarfieldTransport &reader,
                         const PHGarfieldAdaptiveMap::Data &source)
  {
    using Map = PHGarfieldAdaptiveMap;
    using Status = PHG4TpcGarfieldTransport::GarfieldTransportQueryStatus;
    unsigned long long certified = 0;
    unsigned long long relaxed = 0;
    unsigned long long physical = 0;
    unsigned long long unavailable = 0;
    for (const auto &cell : source.cells)
    {
      if (cell.split_axis >= 0)
      {
        continue;
      }
      const double phi = .5 * (cell.lo[0] + cell.hi[0]);
      const double radius = .5 * (cell.lo[1] + cell.hi[1]);
      const double z = .5 * (cell.lo[2] + cell.hi[2]);
      PHG4TpcGarfieldTransport::GarfieldTransportSample sample;
      const auto status = reader.query_garfield_transport(radius, phi, z, sample);
      if (!sample.used_adaptive_lookup || sample.used_direct_fallback ||
          sample.adaptive_cell_id != cell.id || sample.adaptive_leaf_class != cell.leaf_class ||
          sample.adaptive_fallback_reason != cell.fallback_reason)
      {
        return false;
      }
      const auto type = static_cast<Map::LeafClass>(cell.leaf_class);
      if (type == Map::LeafClass::Mixed || type == Map::LeafClass::AllLost)
      {
        ++physical;
      }
      else if (type == Map::LeafClass::Certified || Map::HasUsableCorners(source, cell))
      {
        // At the mathematical cell center all tensor weights are1/8;
        // floating-point midpoint coordinates can differ by roundoff.
        std::array<double, 3> expected{};
        for (const auto corner : cell.corner_id)
        {
          for (unsigned int component = 0; component < 3; ++component)
          {
            expected[component] += source.points.at(corner).value[component] / 8.;
          }
        }
        const bool is_certified = type == Map::LeafClass::Certified;
        const auto roundoff_equal = [](const double first, const double second)
        {
          return std::abs(first - second) <= 32. * std::numeric_limits<double>::epsilon() *
                                                 std::max({1., std::abs(first), std::abs(second)});
        };
        if (status != Status::Success || sample.reach != PHG4TpcGarfieldTransport::ReachCellClass::AllReach ||
            sample.used_relaxed_interpolation == is_certified ||
            !roundoff_equal(sample.delta_r_cm, expected[0]) || !roundoff_equal(sample.delta_rphi_cm, expected[1]) ||
            !roundoff_equal(sample.drift_time_ns, expected[2]))
        {
          std::cerr << "Fast policy value mismatch at cell " << cell.id << '\n';
          return false;
        }
        is_certified ? ++certified : ++relaxed;
        continue;
      }
      else
      {
        ++unavailable;
      }
      if (status != Status::DiscardedByLutPolicy || sample.used_relaxed_interpolation ||
          sample.reach != PHG4TpcGarfieldTransport::ReachCellClass::Invalid)
      {
        return false;
      }
    }
    for (const double z : {-ReadoutAbsZCm, ReadoutAbsZCm})
    {
      PHG4TpcGarfieldTransport::GarfieldTransportSample sample;
      if (reader.query_garfield_transport(25., .2, z, sample) != Status::Success ||
          sample.used_adaptive_lookup || sample.used_relaxed_interpolation || sample.drift_time_ns != 0.)
      {
        return false;
      }
    }
    PHG4TpcGarfieldTransport::GarfieldTransportSample sample;
    if (reader.query_garfield_transport(25., std::numeric_limits<double>::quiet_NaN(), 50., sample) != Status::Invalid ||
        sample.used_relaxed_interpolation ||
        reader.query_garfield_transport(InnerRadiusCm - 1., 0., 50., sample) != Status::OutsideDriftVolume)
    {
      return false;
    }
    const auto &stats = reader.boundary_fallback_stats();
    if (stats.policy_discarded_queries != physical + unavailable ||
        stats.physical_policy_discarded_queries != physical || stats.unavailable_policy_discarded_queries != unavailable ||
        stats.relaxed_unavailable_or_unsafe_queries != unavailable || stats.relaxed_queries != relaxed ||
        stats.adaptive_interpolated_queries != certified || stats.lut_reaching_queries != certified + relaxed + 2 ||
        stats.calls || stats.physical_losses || stats.lut_lost_queries || stats.invalid_queries != 1 || stats.outside_queries != 1)
    {
      return false;
    }
    std::ostringstream summary;
    reader.PrintSummary(summary);
    return summary.str().find("noncertified_policy=fast_approximate") != std::string::npos &&
           summary.str().find("policy_discarded_queries=") != std::string::npos;
  }

  bool fast_policy_fixtures()
  {
    using Map = PHGarfieldAdaptiveMap;
    using Policy = PHG4TpcGarfieldTransport::NonCertifiedCellPolicy;
    constexpr std::array<unsigned int, 6> node_budgets{{127, 1, 3, 1, 1, 1}};
    for (unsigned int fixture = 0; fixture < node_budgets.size(); ++fixture)
    {
      Map::Data source;
      const auto node_budget = node_budgets[fixture];
      if (!build_adaptive_fixture(source, fixture == 1 ? 27 : 2048, false,
                                  node_budget, fixture == 2))
      {
        return false;
      }
      if (fixture == 4 || fixture == 5)
      {
        auto &leaf = source.cells.front();
        leaf.leaf_class = static_cast<int>(fixture == 4 ? Map::LeafClass::Uncertified : Map::LeafClass::NumericallyUnresolved);
        leaf.fallback_reason = static_cast<int>(fixture == 4 ? Map::FallbackReason::QueryBudget : Map::FallbackReason::AngularBranch);
        if (fixture == 5)
        {
          leaf.angular_valid = 0;
        }
      }
      TemporaryFile file;
      if (!write_synthetic_lut(file.filename(), source))
      {
        return false;
      }
      PHG4TpcGarfieldTransport strict;
      if (strict.Init(file.filename()) != (fixture == 0))
      {
        std::cerr << "Default policy did not require fallback exactly for noncertified input\n";
        return false;
      }
      PHG4TpcGarfieldTransport reader;
      reader.set_garfield_noncertified_cell_policy(Policy::FastApproximate);
      if (!reader.Init(file.filename()))
      {
        return false;
      }
      // A configured direct fallback must not override the fast physical-discard
      // policy. These synthetic queries do not require a physical fallback model.
      if (fixture == 2)
      {
        reader.set_garfield_boundary_fallback(true);
      }
      if (!check_fast_policy(reader, source))
      {
        std::cerr << "Fast-policy fixture failed: " << fixture << '\n';
        return false;
      }
      reader.Reset();
      PHG4TpcGarfieldTransport::GarfieldTransportSample stale;
      stale.used_relaxed_interpolation = true;
      if (reader.boundary_fallback_stats().policy_discarded_queries ||
          reader.boundary_fallback_stats().relaxed_queries ||
          reader.garfield_noncertified_cell_policy() != Policy::FastApproximate ||
          reader.query_garfield_transport(25., .2, 50., stale) != PHG4TpcGarfieldTransport::GarfieldTransportQueryStatus::Invalid ||
          stale.used_relaxed_interpolation)
      {
        return false;
      }
    }
    return true;
  }

  bool read_limit_fixtures()
  {
    using Map = PHGarfieldCompactMap;
    using Caps = std::array<std::uint64_t, 4>;
    const auto set_caps = [](PHG4TpcGarfieldTransport &map, const Caps &caps)
    { map.set_garfield_compact_read_limits(caps[0], caps[1], caps[2], caps[3]); };
    const auto observed = [](const PHG4TpcGarfieldTransport::GarfieldCompactReadLimits &caps)
    { return Caps{{caps.max_nodes, caps.max_corners, caps.max_values, caps.max_bytes}}; };
    const Map::Limits defaults;
    const Caps expected{{defaults.max_nodes, defaults.max_corners, defaults.max_values, defaults.max_bytes}};
    PHG4TpcGarfieldTransport map;
    if (observed(map.garfield_compact_read_limits()) != expected || map.garfield_compact_read_limits_explicit())
    {
      return false;
    }
    for (std::size_t field = 0; field < expected.size(); ++field)
    {
      auto invalid = expected;
      invalid[field] = 0;
      bool rejected = false;
      try
      {
        set_caps(map, invalid);
      }
      catch (const std::invalid_argument &)
      {
        rejected = true;
      }
      if (!rejected || observed(map.garfield_compact_read_limits()) != expected)
      {
        return false;
      }
    }
    PHGarfieldAdaptiveMap::Data source;
    TemporaryFile file;
    if (!build_adaptive_fixture(source) ||
        !write_synthetic_lut(file.filename(), source))
    {
      return false;
    }
    auto capped = expected;
    capped[0] = 1;
    set_caps(map, capped);
    if (map.Init(file.filename()))
    {
      std::cerr << "Reader ignored its node admission limit\n";
      return false;
    }
    set_caps(map, expected);
    if (!map.Init(file.filename()) || !map.garfield_lut_metadata().compact_read_limits_explicit)
    {
      return false;
    }
    bool rejected = false;
    try
    {
      set_caps(map, expected);
    }
    catch (const std::logic_error &)
    {
      rejected = true;
    }
    return rejected;
  }

  bool malformed_fixtures()
  {
    PHGarfieldAdaptiveMap::Data source;
    if (!build_adaptive_fixture(source))
    {
      return false;
    }
    // Mutate independently written physical metadata and persisted runtime
    // objects rather than asking the production writer to create invalid data.
    for (unsigned int mutation = 0; mutation < 23; ++mutation)
    {
      TemporaryFile file;
      if (!write_synthetic_lut(file.filename(), source))
      {
        return false;
      }
      {
        TFile changed(file.filename().c_str(), "UPDATE");
        auto *metadata = changed.GetDirectory("GarfieldFullTransport/Metadata");
        auto *runtime = changed.GetDirectory("GarfieldFullTransport/Runtime");
        metadata->cd();
        switch (mutation)
        {
        case 0:
          metadata->Delete("space_charge_z_coordinate_policy;*");
          break;
        case 1:
          TNamed("space_charge_z_coordinate_policy", "abs_z_cm").Write("", TObject::kOverwrite);
          break;
        case 2:
          TParameter<int>("schema_version", 4).Write("", TObject::kOverwrite);
          break;
        case 3:
          TParameter<double>("integration_step_ns", 6.25).Write("", TObject::kOverwrite);
          break;
        case 4:
          TParameter<int>("cell_center_probes", 0).Write("", TObject::kOverwrite);
          break;
        case 5:
          metadata->Delete("electric_field_map_3d_side0;*");
          break;
        case 6:
          TParameter<double>("nominal_phg4_drift_velocity_cm_per_ns", std::numeric_limits<double>::quiet_NaN()).Write("", TObject::kOverwrite);
          break;
        case 7:
          TNamed("coordinate_frame", "GLOBAL").Write("", TObject::kOverwrite);
          break;
        case 8:
          TParameter<Long64_t>("generation_root_first", 1).Write("", TObject::kOverwrite);
          break;
        case 9:
          TParameter<Long64_t>("generation_root_end", static_cast<Long64_t>(source.end_root - 1)).Write("", TObject::kOverwrite);
          break;
        case 10:
          TParameter<Long64_t>("generation_root_first", -1).Write("", TObject::kOverwrite);
          break;
        case 11:
          TParameter<int>("generation_root_first", 0).Write("", TObject::kOverwrite);
          break;
        case 12:
          metadata->Delete("generation_root_end;*");
          break;
        case 13:
          changed.GetDirectory("GarfieldFullTransport")->Delete("Runtime;*");
          break;
        case 14:
          runtime->Delete("Nodes;*");
          break;
        case 15:
          runtime->Delete("Corners;*");
          break;
        case 16:
          runtime->Delete("Values;*");
          break;
        case 17:
          runtime->Delete("Roots;*");
          break;
        case 18:
          runtime->cd();
          TNamed("content_fingerprint_fnv1a64", "0000000000000000").Write("", TObject::kOverwrite);
          break;
        case 19:
          runtime->cd();
          TNamed("configuration_fingerprint_fnv1a64", "0000000000000000").Write("", TObject::kOverwrite);
          break;
        case 20:
          runtime->cd();
          TParameter<Long64_t>("value_count", -1).Write("", TObject::kOverwrite);
          break;
        case 21:
          runtime->cd();
          TParameter<int>("schema_version", 7).Write("", TObject::kOverwrite);
          break;
        case 22:
        {
          runtime->cd();
          runtime->Delete("Nodes;*");
          TTree nodes("Nodes", "Malformed independent fixture: missing node branches");
          UInt_t first = 0;
          nodes.Branch("first", &first);
          for (std::size_t row = 0; row < source.cells.size(); ++row)
          {
            nodes.Fill();
          }
          nodes.Write();
          break;
        }
        default:
          std::cerr << "Unexpected corruption-fixture index\n";
          return false;
        }
        changed.Close();
      }
      PHG4TpcGarfieldTransport reader;
      reader.set_garfield_noncertified_cell_policy(PHG4TpcGarfieldTransport::NonCertifiedCellPolicy::FastApproximate);
      if (reader.Init(file.filename()))
      {
        std::cerr << "Invalid persisted fixture accepted: " << mutation << '\n';
        return false;
      }
    }
    PHGarfieldAdaptiveMap::Data partial;
    TemporaryFile file;
    PHG4TpcGarfieldTransport reader;
    return build_adaptive_fixture(partial, 2048, true) &&
           write_synthetic_lut(file.filename(), partial) && !reader.Init(file.filename());
  }
}  // namespace

int main()
try
{
  PHG4TpcDistortion unchanged;
  PHG4TpcDistortion::GarfieldTransportSample sample;
  if (unchanged.application_mode() != PHG4TpcDistortion::ApplicationMode::LegacyDisplacement ||
      unchanged.garfield_noncertified_cell_policy() != PHG4TpcDistortion::NonCertifiedCellPolicy::Reject ||
      unchanged.garfield_boundary_fallback_enabled() ||
      unchanged.get_r_distortion(40., .5, -50.) != 0. ||
      unchanged.get_rphi_distortion(40., .5, 50.) != 0. ||
      unchanged.get_z_distortion(40., .5, -50.) != 0. ||
      unchanged.get_reaches_readout(40., .5, 50.) != 1. ||
      unchanged.query_garfield_transport(25., 0., 50., sample) != PHG4TpcDistortion::GarfieldTransportQueryStatus::Invalid)
  {
    std::cerr << "Default behavior changed without explicit forward enablement\n";
    return 1;
  }
  return reader_fixtures() && reader_fixtures(0.) && reader_fixtures(.3, .025) && fast_policy_fixtures() && read_limit_fixtures() && malformed_fixtures() ? 0 : 1;
}
catch (const std::exception &error)
{
  std::cerr << "LUT test failed: " << error.what() << '\n';
  return 1;
}
