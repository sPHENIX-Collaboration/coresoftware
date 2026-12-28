#ifndef TRACKBASEHISTORIC_SVTXTRACKV7_H
#define TRACKBASEHISTORIC_SVTXTRACKV7_H

#include "SvtxTrack_v5.h"

#include <cmath>
#include <iostream>
#include <limits>

class PHObject;

class SvtxTrack_v7 : public SvtxTrack_v5
{
 public:
  SvtxTrack_v7() = default;
  SvtxTrack_v7(const SvtxTrack&);
  ~SvtxTrack_v7() override = default;

  void identify(std::ostream& os = std::cout) const override;
  void Reset() override { *this = SvtxTrack_v7(); }
  PHObject* CloneMe() const override { return new SvtxTrack_v7(*this); }

  using PHObject::CopyFrom;
  void CopyFrom(const SvtxTrack&) override;
  void CopyFrom(SvtxTrack* source) override { CopyFrom(*source); }

  // the only thing this version adds
  float get_tpc_dedx() const override { return _tpc_dedx; }
  void  set_tpc_dedx(float tpc_dedx) override { _tpc_dedx = tpc_dedx; }

 private:
  float _tpc_dedx = std::numeric_limits<float>::quiet_NaN();

  ClassDefOverride(SvtxTrack_v7, 1)
};

#endif
