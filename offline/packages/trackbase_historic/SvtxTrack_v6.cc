#include "SvtxTrack_v6.h"

SvtxTrack_v6::SvtxTrack_v6(const SvtxTrack& source)
{
  SvtxTrack_v6::CopyFrom(source);
}

void SvtxTrack_v6::CopyFrom(const SvtxTrack& source)
{
  if (this == &source) { return; }

  // parent class method
  SvtxTrack_v4::CopyFrom(source);

  // additional members
  _tpc_dedx = source.get_tpc_dedx();
}

void SvtxTrack_v6::identify(std::ostream& os) const
{
  SvtxTrack_v4::identify(os);
  os << "SvtxTrack_v6 Object " << std::endl;
  os << "tpc_dedx: " << _tpc_dedx << std::endl;
}
