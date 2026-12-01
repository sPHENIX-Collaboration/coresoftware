#ifndef TPCTRACKRECO_TPCCLUSTERDXMAPV1_H
#define TPCTRACKRECO_TPCCLUSTERDXMAPV1_H

#include "TpcClusterdxMap.h"

#include <cstdint>
#include <iostream>
#include <map>

class TpcClusterdxMapv1 : public TpcClusterdxMap
{
 public:
  TpcClusterdxMapv1() = default;
  ~TpcClusterdxMapv1() override = default;

  void identify(std::ostream& os = std::cout) const override;
  void Reset() override { m_dx.clear(); }
  int isValid() const override { return 1; }
  PHObject* CloneMe() const override { return new TpcClusterdxMapv1(*this); }

  /// store dx for one (layer, side, sector, zbin) cell; out-of-range input is ignored
  void set_dx(unsigned int layer, unsigned int side, unsigned int sector,
              unsigned int zbin, double dx) override;

  /// dx for the cell containing z; NaN if the cell is empty or the input is out of range
  double get_dx(unsigned int layer, unsigned int side, unsigned int sector,
                double z) const override;

  unsigned int size() const { return static_cast<unsigned int>(m_dx.size()); }

  /// read-only access for diagnostics; keys are built by TpcClusterdxMap::key()
  const std::map<uint64_t, double>& get_map() const { return m_dx; }

 private:
  std::map<uint64_t, double> m_dx;

  ClassDefOverride(TpcClusterdxMapv1, 1)
};

#endif  // TPCTRACKRECO_TPCCLUSTERDXMAPV1_H
