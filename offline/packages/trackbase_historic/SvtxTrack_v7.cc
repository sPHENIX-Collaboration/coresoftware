#include "SvtxTrack_v7.h"

SvtxTrack_v7::SvtxTrack_v7(const SvtxTrack& source)
{
  SvtxTrack_v7::CopyFrom(source);
}

void SvtxTrack_v7::CopyFrom(const SvtxTrack& source)
{
  if (this == &source) { return; }

  // parent class method
  SvtxTrack_v5::CopyFrom(source);

  // additional members
  _tpc_dedx = source.get_tpc_dedx();
}

void SvtxTrack_v7::identify(std::ostream& os) const
{
  SvtxTrack_v5::identify(os);
  os << "SvtxTrack_v7 Object " << std::endl;
  os << "tpc_dedx: " << _tpc_dedx << std::endl;
}
