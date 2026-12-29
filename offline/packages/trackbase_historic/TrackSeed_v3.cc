#include "TrackSeed_v3.h"

TrackSeed_v3::TrackSeed_v3(const TrackSeed& seed)
{
  TrackSeed_v3::CopyFrom(seed);
}

void TrackSeed_v3::CopyFrom(const TrackSeed& seed)
{
  if (this == &seed) { return; }

  // parent class method
  TrackSeed_v2::CopyFrom(seed);

  // additional members
  m_dedx = seed.get_dedx();
}

void TrackSeed_v3::identify(std::ostream& os) const
{
  TrackSeed_v2::identify(os);
  os << "TrackSeed_v3 object " << std::endl;
  os << "dedx " << m_dedx << std::endl;
}
