#ifndef TRUTHETWEIGHT_TRUTHETWEIGHTINFOV1_H
#define TRUTHETWEIGHT_TRUTHETWEIGHTINFOV1_H

#include "TruthEtWeightInfo.h"

#include <cmath>

class TruthEtWeightInfov1 : public TruthEtWeightInfo
{
 public:
  TruthEtWeightInfov1() = default;
  ~TruthEtWeightInfov1() override = default;

  void identify(std::ostream &os = std::cout) const override
  {
    os << "TruthEtWeightInfov1: truth ET " << m_truth_et << ", weight " << m_weight << std::endl;
  }
  void Reset() override { *this = TruthEtWeightInfov1(); }
  int isValid() const override { return std::isfinite(m_weight); }
  PHObject *CloneMe() const override { return new TruthEtWeightInfov1(*this); }

  float get_truth_et() const override { return m_truth_et; }
  void set_truth_et(float et) override { m_truth_et = et; }

  float get_weight() const override { return m_weight; }
  void set_weight(float weight) override { m_weight = weight; }

 private:
  float m_truth_et{std::numeric_limits<float>::quiet_NaN()};
  float m_weight{std::numeric_limits<float>::quiet_NaN()};

  ClassDefOverride(TruthEtWeightInfov1, 1);
};

#endif
