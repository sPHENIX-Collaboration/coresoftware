#ifndef HIJINGCALOETWEIGHT_HIJINGCALOETWEIGHTINFOV1_H
#define HIJINGCALOETWEIGHT_HIJINGCALOETWEIGHTINFOV1_H

#include "HijingCaloEtWeightInfo.h"

#include <cmath>

class HijingCaloEtWeightInfov1 : public HijingCaloEtWeightInfo
{
 public:
  HijingCaloEtWeightInfov1() = default;
  ~HijingCaloEtWeightInfov1() override = default;

  void identify(std::ostream &os = std::cout) const override
  {
    os << "HijingCaloEtWeightInfov1: truth ET " << m_truth_et << ", weight " << m_weight << std::endl;
  }
  void Reset() override { *this = HijingCaloEtWeightInfov1(); }
  int isValid() const override { return std::isfinite(m_weight); }
  PHObject *CloneMe() const override { return new HijingCaloEtWeightInfov1(*this); }

  float get_truth_et() const override { return m_truth_et; }
  void set_truth_et(float et) override { m_truth_et = et; }

  float get_weight() const override { return m_weight; }
  void set_weight(float weight) override { m_weight = weight; }

 private:
  float m_truth_et{std::numeric_limits<float>::quiet_NaN()};
  float m_weight{std::numeric_limits<float>::quiet_NaN()};

  ClassDefOverride(HijingCaloEtWeightInfov1, 1);
};

#endif
