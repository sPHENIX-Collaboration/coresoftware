// $Id: $

/*!
 * \file PHG4TpcDistortion.cc
 * \brief
 * \author Jin Huang <jhuang@bnl.gov>, Henry Klest <henry.klest@stonybrook.edu>, Hugo Pereira Da Costa <hugo.pereira-da-costa@cea.fr>
 * \version $Revision:   $
 * \date $Date: $
 */

#include "PHG4TpcDistortion.h"

#include <TFile.h>
#include <TH3.h>
#include <TTree.h>

#include <cmath>
#include <cstdlib>
#include <iostream>
#include <stdexcept>

namespace
{
  template <class T>
  constexpr T square(const T& x)
  {
    return x * x;
  }

  // check boundaries in axis
  /* for the interpolation to work, the value must be within the range of the provided axis, and not into the first and last bin */
  inline bool check_boundaries(const TAxis* axis, double value)
  {
    const auto bin = axis->FindBin(value);
    return (bin >= 2 && bin < axis->GetNbins());
  }

  // check boundaries in histogram, before interpolation
  /* for the interpolation to work, the value must be within the range of the provided axis, and not into the first and last bin */
  inline bool check_boundaries(const TH3* h, double r, double phi, double z)
  {
    return check_boundaries(h->GetXaxis(), r) && check_boundaries(h->GetYaxis(), phi) && check_boundaries(h->GetZaxis(), z);
  }

  // print histogram
  [[maybe_unused]] void print_histogram(TH3* h)
  {
    std::cout << "PHG4TpcDistortion::print_histogram - name: " << h->GetName() << std::endl;
    for (const auto& axis : {h->GetXaxis(), h->GetYaxis(), h->GetZaxis()})
    {
      std::cout
          << "  " << axis->GetName()
          << " bins: " << axis->GetNbins()
          << " min: " << axis->GetXmin()
          << " max: " << axis->GetXmax()
          << std::endl;
    }
    std::cout << std::endl;
  }

}  // namespace

PHG4TpcDistortion::PHG4TpcDistortion() = default;
PHG4TpcDistortion::~PHG4TpcDistortion() = default;
PHG4TpcDistortion::PHG4TpcDistortion(PHG4TpcDistortion &&) noexcept = default;
PHG4TpcDistortion &PHG4TpcDistortion::operator=(PHG4TpcDistortion &&) noexcept = default;

void PHG4TpcDistortion::Init()
{
  m_initialized = false;
  m_garfieldTransport.Reset();
  if (m_garfieldTransport.garfield_compact_read_limits_explicit() && m_application_mode != ApplicationMode::GarfieldFullTransport)
  {
    std::cerr << "Explicit compact read limits require GarfieldFullTransport application mode" << std::endl;
    exit(1);
  }
  std::cout << "PHG4TpcDistortion::Init - m_phi_hist_in_radians: " << m_phi_hist_in_radians << std::endl;

  if (m_application_mode == ApplicationMode::GarfieldFullTransport)
  {
    if (!m_do_static_distortions || m_do_time_ordered_distortions)
    {
      std::cerr
          << "PHG4TpcDistortion::Init - Garfield full transport requires "
             "exactly one static map and forbids time-ordered map addition"
          << std::endl;
      exit(1);
    }

    if (!m_garfieldTransport.Init(m_static_distortion_filename))
    {
      std::cerr << "PHG4TpcDistortion::Init - invalid Garfield full transport map" << std::endl;
      exit(1);
    }
    m_initialized = true;
    return;
  }

  if (m_do_static_distortions)
  {
    std::cout << "PHG4TpcDistortion::Init - m_static_distortion_filename: " << m_static_distortion_filename << std::endl;
    m_static_tfile.reset(new TFile(m_static_distortion_filename.c_str()));
    if (!m_static_tfile->IsOpen())
    {
      std::cout << "PHG4TpcDistortion::Init - Static distortion file could not be opened!" << std::endl;
      exit(1);
    }

    // Open Static Space Charge Maps
    hDRint[0] = dynamic_cast<TH3*>(m_static_tfile->Get("hIntDistortionR_negz"));
    hDRint[1] = dynamic_cast<TH3*>(m_static_tfile->Get("hIntDistortionR_posz"));
    hDPint[0] = dynamic_cast<TH3*>(m_static_tfile->Get("hIntDistortionP_negz"));
    hDPint[1] = dynamic_cast<TH3*>(m_static_tfile->Get("hIntDistortionP_posz"));
    hDZint[0] = dynamic_cast<TH3*>(m_static_tfile->Get("hIntDistortionZ_negz"));
    hDZint[1] = dynamic_cast<TH3*>(m_static_tfile->Get("hIntDistortionZ_posz"));
    if (m_do_ReachesReadout)
    {
      hReach[0] = dynamic_cast<TH3*>(m_static_tfile->Get("hReachesReadout_negz"));
      hReach[1] = dynamic_cast<TH3*>(m_static_tfile->Get("hReachesReadout_posz"));
    }
  }

  if (m_do_time_ordered_distortions)
  {
    std::cout << "PHG4TpcDistortion::Init - m_time_ordered_distortion_filename: " << m_time_ordered_distortion_filename << std::endl;
    m_time_ordered_tfile.reset(new TFile(m_time_ordered_distortion_filename.c_str()));
    if (!m_time_ordered_tfile->IsOpen())
    {
      std::cout << "PHG4TpcDistortion::Init - TimeOrdered distortion file could not be opened!" << std::endl;
      exit(1);
    }

    TimeTree = static_cast<TTree*>(m_time_ordered_tfile->Get("TimeDists"));
    if (!TimeTree)
    {
      std::cout << "PHG4TpcDistortion::Init - TimeOrdered distortion tree could not be found!" << std::endl;
      exit(1);
    }

    // create histograms
    TimehDR[0] = new TH3F();
    TimehDR[1] = new TH3F();
    TimehDP[0] = new TH3F();
    TimehDP[1] = new TH3F();
    TimehDZ[0] = new TH3F();
    TimehDZ[1] = new TH3F();
    TimehRR[0] = new TH3F();  // RR stands for ReachesReadout
    TimehRR[1] = new TH3F();  // RR stands for ReachesReadout

    // assign to tree branches
    TimeTree->SetBranchAddress("hIntDistortionR_negz", &(TimehDR[0]));
    TimeTree->SetBranchAddress("hIntDistortionR_posz", &(TimehDR[1]));
    TimeTree->SetBranchAddress("hIntDistortionP_negz", &(TimehDP[0]));
    TimeTree->SetBranchAddress("hIntDistortionP_posz", &(TimehDP[1]));
    TimeTree->SetBranchAddress("hIntDistortionZ_negz", &(TimehDZ[0]));
    TimeTree->SetBranchAddress("hIntDistortionZ_posz", &(TimehDZ[1]));
    if (m_do_ReachesReadout)
    {
      TimeTree->SetBranchAddress("hReachesReadout_negz", &(TimehRR[0]));
      TimeTree->SetBranchAddress("hReachesReadout_posz", &(TimehRR[1]));
    }
  }
  m_initialized = true;
}

//__________________________________________________________________________________________________________
void PHG4TpcDistortion::load_event(int event_num)
{
  if (TimeTree)
  {
    int nentries = TimeTree->GetEntries();
    if (event_num > nentries)
    {
      event_num = event_num % nentries;
    }
    if (event_num % nentries == 0 && event_num != 0)
    {
      std::cout << "Distortion map sequence repeating as of event number " << event_num << std::endl;
    }
    TimeTree->GetEntry(event_num);
  }

  return;
}

//__________________________________________________________________________________________________________
double PHG4TpcDistortion::get_x_distortion_cartesian(double x, double y, double z) const
{
  double r = sqrt(x * x + y * y);
  double phi = std::atan2(y, x);

  // get components
  double dr = get_distortion('r', r, phi, z);
  double dphi = get_distortion('p', r, phi, z);

  // rotate into cartesian based on local r phi:
  double cosphi = cos(phi);
  double sinphi = sin(phi);
  double dx = dr * cosphi - dphi * sinphi;
  return dx;
}

//__________________________________________________________________________________________________________
double PHG4TpcDistortion::get_y_distortion_cartesian(double x, double y, double z) const
{
  double r = sqrt(x * x + y * y);
  double phi = std::atan2(y, x);

  // get components
  double dr = get_distortion('r', r, phi, z);
  double dphi = get_distortion('p', r, phi, z);

  // rotate into cartesian based on local r phi:
  double cosphi = cos(phi);
  double sinphi = sin(phi);
  double dy = dphi * cosphi + dr * sinphi;
  return dy;
}

//__________________________________________________________________________________________________________
double PHG4TpcDistortion::get_z_distortion_cartesian(double x, double y, double z) const
{
  double r = sqrt(x * x + y * y);
  double phi = std::atan2(y, x);

  // get components
  double dz = get_distortion('z', r, phi, z);

  return dz;
}

//__________________________________________________________________________________________________________
double PHG4TpcDistortion::get_r_distortion(double r, double phi, double z) const
{
  return get_distortion('r', r, phi, z);
}

//__________________________________________________________________________________________________________
double PHG4TpcDistortion::get_rphi_distortion(double r, double phi, double z) const
{
  if (m_phi_hist_in_radians)
  {  // if the hist is in radians, multiply by r to get the rphi distortion
    return r * get_distortion('p', r, phi, z);
  }

  return get_distortion('p', r, phi, z);
}

//__________________________________________________________________________________________________________
double PHG4TpcDistortion::get_z_distortion(double r, double phi, double z) const
{
  return get_distortion('z', r, phi, z);
}
//__________________________________________________________________________________________________________
double PHG4TpcDistortion::get_reaches_readout(double r, double phi, double z) const
{
  if (m_do_ReachesReadout)
  {
    return get_distortion('R', r, phi, z);
  }

  return 1;
}

//__________________________________________________________________________________________________________
double PHG4TpcDistortion::get_distortion(char axis, double r, double phi, double z) const
{
  if (phi < 0)
  {
    phi += 2 * M_PI;
  }
  const int zpart = (z > 0 ? 1 : 0);  // z<0 corresponds to the negative side, which is element 0.

  TH3* hdistortion = nullptr;

  if (axis != 'r' && axis != 'p' && axis != 'z' && axis != 'R')
  {
    std::cout << "Distortion Requested along axis " << axis << " which is invalid.  Exiting.\n"
              << std::endl;
    exit(1);
  }

  double _distortion = 0.;

  // select the appropriate histogram:
  if (m_do_static_distortions)
  {
    if (axis == 'r')
    {
      hdistortion = hDRint[zpart];
    }
    else if (axis == 'p')
    {
      hdistortion = hDPint[zpart];
    }
    else if (axis == 'z')
    {
      hdistortion = hDZint[zpart];
    }
    else if (axis == 'R')
    {
      hdistortion = hReach[zpart];
    }
    if (hdistortion)
    {
      if (check_boundaries(hdistortion, phi, r, z))
      {
        _distortion += hdistortion->Interpolate(phi, r, z);
      }
    }
    else
    {
      std::cout << "Static Distortion Requested along axis " << axis << ", but distortion map does not exist.  Exiting.\n"
                << std::endl;
      exit(1);
    }
  }

  if (m_do_time_ordered_distortions)
  {
    if (axis == 'r')
    {
      hdistortion = TimehDR[zpart];
    }
    else if (axis == 'p')
    {
      hdistortion = TimehDP[zpart];
    }
    else if (axis == 'z')
    {
      hdistortion = TimehDZ[zpart];
    }
    else if (axis == 'R')
    {
      hdistortion = TimehRR[zpart];
    }
    if (hdistortion)
    {
      if (check_boundaries(hdistortion, phi, r, z))
      {
        _distortion += hdistortion->Interpolate(phi, r, z);
      }
    }
    else
    {
      std::cout << "Time Series Distortion Requested along axis " << axis << ", but distortion map does not exist.  Exiting.\n"
                << std::endl;
      exit(1);
    }
  }

  return _distortion;
}

PHG4TpcDistortion::GarfieldTransportQueryStatus
PHG4TpcDistortion::query_garfield_transport(double r, double phi, double z, GarfieldTransportSample &sample) const
{
  if (m_application_mode != ApplicationMode::GarfieldFullTransport)
  {
    sample = GarfieldTransportSample{};
    return GarfieldTransportQueryStatus::Invalid;
  }
  return m_garfieldTransport.query_garfield_transport(r, phi, z, sample);
}

bool PHG4TpcDistortion::get_garfield_transport(double r, double phi, double z, GarfieldTransportSample &sample) const
{
  return query_garfield_transport(r, phi, z, sample) == GarfieldTransportQueryStatus::Success;
}

void PHG4TpcDistortion::set_garfield_compact_read_limits(std::uint64_t nodes,
                                                         std::uint64_t corners, std::uint64_t values, std::uint64_t bytes)
{
  if (m_initialized)
  {
    throw std::logic_error("compact read limits must be set before Init");
  }
  m_garfieldTransport.set_garfield_compact_read_limits(nodes, corners, values, bytes);
}
