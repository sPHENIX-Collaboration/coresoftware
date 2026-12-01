#ifndef TPCTRACKRECO_TPCCLUSTERDXMAP_H
#define TPCTRACKRECO_TPCCLUSTERDXMAP_H

#include <phool/PHObject.h>

#include <cmath>
#include <cstdint>
#include <limits>

class TpcClusterdxMap : public PHObject
{
 public:
  // ---- the single definition of the binning ------------------------------
  static constexpr unsigned int FirstLayer       = 7;
  static constexpr unsigned int NLayers          = 48;
  static constexpr unsigned int NLayersPerRegion = 16;
  static constexpr unsigned int NSides           = 2;
  static constexpr unsigned int NSectors         = 12;
  static constexpr unsigned int NZBins           = 205;
  static constexpr double ZMin      = 0.25;
  static constexpr double ZBinWidth = 0.5;
  static constexpr double ZMax      = ZMin + NZBins * ZBinWidth;   // 102.75

  static constexpr unsigned int InvalidBin = std::numeric_limits<unsigned int>::max();

  /// centre of a bin -- the writer samples the drift here
  static double z_for_bin(unsigned int zbin)
  { return ZMin + (zbin + 0.5) * ZBinWidth; }

  /// exact inverse of z_for_bin; InvalidBin when |z| is off the map or NaN
  static unsigned int bin_for_z(double z)
  {
    const double a = std::abs(z);
    if (!(a >= ZMin) || a >= ZMax) { return InvalidBin; }
    return static_cast<unsigned int>((a - ZMin) / ZBinWidth);
  }

  /// edge pad rows borrow dx from their neighbour: 15,31,47 -> -1 and 16,32 -> +1
  static unsigned int lookup_layer(unsigned int layer_index)
  {
    if (layer_index >= NLayers) { return layer_index; }
    const unsigned int in_region = layer_index % NLayersPerRegion;
    if (in_region == NLayersPerRegion - 1) { return layer_index - 1; }
    if (in_region == 0)  { return layer_index + 1; }
    return layer_index;
  }

  ~TpcClusterdxMap() override = default;

  // ---- physical-coordinate interface -------------------------------------
  virtual void set_dx(unsigned int /*layer*/, unsigned int /*side*/,
                      unsigned int /*sector*/, unsigned int /*zbin*/, double /*dx*/) {}

  virtual double get_dx(unsigned int /*layer*/, unsigned int /*side*/,
                        unsigned int /*sector*/, double /*z*/) const
  { return std::numeric_limits<double>::quiet_NaN(); }

 protected:
  TpcClusterdxMap() = default;

  static uint64_t key(unsigned int layer_index, unsigned int side,
                      unsigned int sector, unsigned int zbin)
  {
    return (((static_cast<uint64_t>(layer_index) * NSides + side) * NSectors + sector)
            * NZBins) + zbin;
  }

  ClassDefOverride(TpcClusterdxMap, 0)
};
#endif
