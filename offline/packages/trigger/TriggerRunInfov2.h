#ifndef TRIGGER_TRIGGERRUNINFOV2_H_
#define TRIGGER_TRIGGERRUNINFOV2_H_

#include "TriggerRunInfov1.h"

#include <array>
#include <cstdint>
#include <iostream>
#include <string>

class TriggerRunInfov2 : public TriggerRunInfov1
{
 public:
  TriggerRunInfov2() = default;

  ~TriggerRunInfov2() override = default;

  void setGl1pTrigbit(int gl1p_index, int trigbit) override;

  int getGl1pIndexByBit(int triggerbit) const override;



 private:
  std::array<int, 16> gl1p_switchyard{};

 private:  // so the ClassDef does not show up with doc++
  ClassDefOverride(TriggerRunInfov2, 1);
};

#endif
