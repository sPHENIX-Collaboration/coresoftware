#ifndef TRACKBASEHISTORIC_TRACKSEED_V3_H
#define TRACKBASEHISTORIC_TRACKSEED_V3_H

#include "TrackSeed_v2.h"

#include <cmath>
#include <iostream>

class TrackSeed_v3 : public TrackSeed_v2
{
 public:
  TrackSeed_v3() = default;
  TrackSeed_v3(const TrackSeed&);  
  ~TrackSeed_v3() override = default;

  void identify(std::ostream& os = std::cout) const override;
  void Reset() override { *this = TrackSeed_v3(); }
  PHObject* CloneMe() const override { return new TrackSeed_v3(*this); }

  void CopyFrom(const TrackSeed&) override;
  void CopyFrom(TrackSeed* seed) override { CopyFrom(*seed); }

  // the only thing this version adds
  float get_dedx() const override { return m_dedx; }
  void  set_dedx(const float dedx) override { m_dedx = dedx; }

 private:
  float m_dedx = NAN;

  ClassDefOverride(TrackSeed_v3, 1);
};

#endif
