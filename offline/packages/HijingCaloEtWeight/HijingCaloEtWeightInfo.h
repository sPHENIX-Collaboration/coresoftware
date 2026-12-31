#ifndef HIJINGCALOETWEIGHT_HIJINGCALOETWEIGHTINFO_H
#define HIJINGCALOETWEIGHT_HIJINGCALOETWEIGHTINFO_H

#include <phool/PHObject.h>

#include <iostream>
#include <limits>

class HijingCaloEtWeightInfo : public PHObject
{
 public:
  ~HijingCaloEtWeightInfo() override = default;

  void identify(std::ostream &os = std::cout) const override { os << "HijingCaloEtWeightInfo base class" << std::endl; }
  int isValid() const override { return 0; }

  // HIJING truth ET, |eta| < 1.1
  virtual float get_truth_et() const { return std::numeric_limits<float>::quiet_NaN(); }
  virtual void set_truth_et(float /*et*/) {}

  // event weight for this truth ET
  virtual float get_weight() const { return std::numeric_limits<float>::quiet_NaN(); }
  virtual void set_weight(float /*weight*/) {}

 protected:
  HijingCaloEtWeightInfo() = default;

 private:
  ClassDefOverride(HijingCaloEtWeightInfo, 1);
};

#endif
