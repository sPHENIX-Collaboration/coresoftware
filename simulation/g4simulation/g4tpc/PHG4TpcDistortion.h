// $Id: $

/*!
 * \file PHG4TPCDistortion.h
 * \brief
 * \author Jin Huang <jhuang@bnl.gov>, Henry Klest <henry.klest@stonybrook.edu>, Hugo Pereira Da Costa <hugo.pereira-da-costa@cea.fr>, Ross Corliss <ross.corliss@stonybrook.edu>
 * \version $Revision:   $
 * \date $Date: $
 */

#ifndef G4TPC_PHG4TPCDISTORTION_H
#define G4TPC_PHG4TPCDISTORTION_H

#include "PHG4TpcGarfieldTransport.h"

#include <array>
#include <cstdint>
#include <memory>
#include <string>

class TFile;
class TH3;
class TTree;

//! handle distortions (static and time-ordered)
class PHG4TpcDistortion
{
 public:
  enum class ApplicationMode
  {
    LegacyDisplacement,
    GarfieldFullTransport
  };

  using ReachCellClass = PHG4TpcGarfieldTransport::ReachCellClass;
  using GarfieldTransportQueryStatus = PHG4TpcGarfieldTransport::GarfieldTransportQueryStatus;
  using NonCertifiedCellPolicy = PHG4TpcGarfieldTransport::NonCertifiedCellPolicy;
  using GarfieldTransportSample = PHG4TpcGarfieldTransport::GarfieldTransportSample;
  using GarfieldCompactReadLimits = PHG4TpcGarfieldTransport::GarfieldCompactReadLimits;
  using GarfieldLutMetadata = PHG4TpcGarfieldTransport::GarfieldLutMetadata;
  //! constructor
  PHG4TpcDistortion();
  ~PHG4TpcDistortion();
  PHG4TpcDistortion(const PHG4TpcDistortion &) = delete;
  PHG4TpcDistortion &operator=(const PHG4TpcDistortion &) = delete;
  PHG4TpcDistortion(PHG4TpcDistortion &&) noexcept;
  PHG4TpcDistortion &operator=(PHG4TpcDistortion &&) noexcept;

  //!@name accessors
  //@{

  //! x distortion for a given truth location of the primary ionization
  double get_x_distortion_cartesian(double x, double y, double z) const;

  //! y distortion for a given truth location of the primary ionization
  double get_y_distortion_cartesian(double x, double y, double z) const;

  //! z distortion for a given truth location of the primary ionization
  double get_z_distortion_cartesian(double x, double y, double z) const;

  //! radial distortion for a given cylindrical truth location of the primary ionization
  double get_r_distortion(double r, double phi, double z) const;

  //! R*phi (hence the unitful phi-hat) distortion for a given cylindrical truth location of the primary ionization
  double get_rphi_distortion(double r, double phi, double z) const;

  //! z distortion for a given cylindrical truth location of the primary ionization
  double get_z_distortion(double r, double phi, double z) const;

  // The ReachesReadout serves as a fourth axis in the distortion histogram
  double get_reaches_readout(double r, double phi, double z) const;

  //! Atomically sample a full deterministic Garfield transport LUT while
  //! distinguishing physical source coordinates outside the drift volume from
  //! invalid configuration or LUT contents.
  GarfieldTransportQueryStatus query_garfield_transport(
      double r,
      double phi,
      double z,
      GarfieldTransportSample &sample) const;

  //! Convenience boolean query. False combines an outside-volume
  //! source with an invalid query; callers that need to distinguish them must
  //! use query_garfield_transport.
  bool get_garfield_transport(double r,
                              double phi,
                              double z,
                              GarfieldTransportSample &sample) const;

  ApplicationMode application_mode() const
  {
    return m_application_mode;
  }

  const GarfieldLutMetadata &garfield_lut_metadata() const
  {
    return m_garfieldTransport.garfield_lut_metadata();
  }

  bool is_initialized() const
  {
    return m_initialized;
  }

  //! Gets the verbosity of this module.
  int Verbosity() const
  {
    return verbosity;
  }

  //@}

  //!@name modifiers
  //@{

  //! enable distortions from a single fixed source
  void set_do_static_distortions(bool value)
  {
    m_do_static_distortions = value;
  }

  //! set the filename for the single fixed distortion
  void set_static_distortion_filename(const std::string &value)
  {
    m_static_distortion_filename = value;
  }

  //! enable time ordered distortions
  void set_do_time_ordered_distortions(bool value)
  {
    m_do_time_ordered_distortions = value;
  }

  //! time ordered distortion filename
  void set_time_ordered_distortion_filename(const std::string &value)
  {
    m_time_ordered_distortion_filename = value;
  }

  //! enable reaches readout
  void set_do_ReachesReadout(bool value)
  {
    m_do_ReachesReadout = value;
  }

  void set_read_phi_as_radians(bool flag)
  {
    m_phi_hist_in_radians = flag;
  }

  void set_application_mode(ApplicationMode mode)
  {
    m_application_mode = mode;
  }

  using BoundaryFallbackStats = PHG4TpcGarfieldTransport::BoundaryFallbackStats;
  //! Opt in before Init: under Reject, noncertified adaptive/compact leaves
  //! use the pinned direct model. FastApproximate keeps its physical-discard
  //! policy and uses this model only when relaxed numeric support is unavailable.
  void set_garfield_boundary_fallback(bool value) { m_garfieldTransport.set_garfield_boundary_fallback(value); }
  bool garfield_boundary_fallback_enabled() const { return m_garfieldTransport.garfield_boundary_fallback_enabled(); }
  void set_garfield_noncertified_cell_policy(NonCertifiedCellPolicy value) { m_garfieldTransport.set_garfield_noncertified_cell_policy(value); }
  NonCertifiedCellPolicy garfield_noncertified_cell_policy() const { return m_garfieldTransport.garfield_noncertified_cell_policy(); }
  const BoundaryFallbackStats &boundary_fallback_stats() const { return m_garfieldTransport.boundary_fallback_stats(); }
  void print_garfield_transport_summary(std::ostream &output) const { m_garfieldTransport.PrintSummary(output); }

  //! Optional, explicit admission limits before Init. These bound allocations;
  //! they neither preallocate storage nor change the transport/lookup policy.
  //! Omitting this setter retains PHGarfieldCompactMap's default limits.
  void set_garfield_compact_read_limits(std::uint64_t max_nodes, std::uint64_t max_corners,
                                        std::uint64_t max_values, std::uint64_t max_bytes);
  const GarfieldCompactReadLimits &garfield_compact_read_limits() const { return m_garfieldTransport.garfield_compact_read_limits(); }
  bool garfield_compact_read_limits_explicit() const { return m_garfieldTransport.garfield_compact_read_limits_explicit(); }

  //! initialize
  void Init();

  //! get relevant histogram from time ordered TTrees
  void load_event(int event_num);

  //! Sets the verbosity of this module (0 by default=quiet).
  void Verbosity(const int ival)
  {
    verbosity = ival;
  }

  //@}

 private:
  //! get distortion for a set of histogram and an input momentum distribution
  double get_distortion(char axis, double r, double phi, double z) const;
  //! The verbosity level. 0 means not verbose at all.
  int verbosity = 0;
  bool m_initialized = false;
  ApplicationMode m_application_mode{ApplicationMode::LegacyDisplacement};

  //! Flag controls whether to assume the phi hist units are radians or cm.
  bool m_phi_hist_in_radians = true;

  bool m_do_ReachesReadout = false;

  //!@name static histograms
  //@{
  bool m_do_static_distortions = false;
  std::string m_static_distortion_filename;
  std::unique_ptr<TFile> m_static_tfile;
  TH3 *hDRint[2] = {nullptr, nullptr};
  TH3 *hDPint[2] = {nullptr, nullptr};
  TH3 *hDZint[2] = {nullptr, nullptr};
  TH3 *hReach[2] = {nullptr, nullptr};
  //@}

  //!@name full deterministic Garfield transport
  //@{
  PHG4TpcGarfieldTransport m_garfieldTransport;
  //@}

  //!@name time ordered histograms
  //@{
  bool m_do_time_ordered_distortions = false;
  std::string m_time_ordered_distortion_filename;
  std::unique_ptr<TFile> m_time_ordered_tfile;
  TTree *TimeTree = nullptr;
  TH3 *TimehDR[2] = {nullptr, nullptr};
  TH3 *TimehDP[2] = {nullptr, nullptr};
  TH3 *TimehDZ[2] = {nullptr, nullptr};
  TH3 *TimehRR[2] = {nullptr, nullptr};
  //@}
};

#endif /* G4TPC_PHG4TPCDISTORTION_H */
