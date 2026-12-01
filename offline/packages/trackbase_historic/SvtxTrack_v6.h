#ifndef TRACKBASEHISTORIC_SVTXTRACKV6_H
#define TRACKBASEHISTORIC_SVTXTRACKV6_H

#include "SvtxTrack_v4.h"

#include <cmath>
#include <iostream>
#include <limits>

class PHObject;

class SvtxTrack_v6 : public SvtxTrack_v4
{
 public:
  SvtxTrack_v6() = default;
  SvtxTrack_v6(const SvtxTrack&);
  ~SvtxTrack_v6() override = default;

  void identify(std::ostream& os = std::cout) const override;
  void Reset() override { *this = SvtxTrack_v6(); }
  PHObject* CloneMe() const override { return new SvtxTrack_v6(*this); }

  using PHObject::CopyFrom;
  void CopyFrom(const SvtxTrack&) override;
  void CopyFrom(SvtxTrack* source) override { CopyFrom(*source); }

  // the only thing this version adds
  float get_tpc_dedx() const override { return _tpc_dedx; }
  void  set_tpc_dedx(float tpc_dedx) override { _tpc_dedx = tpc_dedx; }

 private:
  float _tpc_dedx = std::numeric_limits<float>::quiet_NaN();

  ClassDefOverride(SvtxTrack_v6, 1)
};

#endif
