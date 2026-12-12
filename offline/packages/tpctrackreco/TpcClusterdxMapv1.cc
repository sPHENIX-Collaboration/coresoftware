#include "TpcClusterdxMapv1.h"

void TpcClusterdxMapv1::identify(std::ostream& os) const
{
  os << "TpcClusterdxMapv1: " << m_dx.size() << " of "
     << NLayers * NSides * NSectors * NZBins << " cells filled" << std::endl;
}

void TpcClusterdxMapv1::set_dx(unsigned int layer, unsigned int side,
                               unsigned int sector, unsigned int zbin, double dx)
{
  if (layer < FirstLayer || layer >= FirstLayer + NLayers) { return; }
  if (side >= NSides || sector >= NSectors || zbin >= NZBins) { return; }
  m_dx.insert_or_assign(key(layer - FirstLayer, side, sector, zbin), dx);
}

double TpcClusterdxMapv1::get_dx(unsigned int layer, unsigned int side,
                                 unsigned int sector, double z) const
{
  constexpr double nan = std::numeric_limits<double>::quiet_NaN();
  if (layer < FirstLayer || layer >= FirstLayer + NLayers) { return nan; }
  if (side >= NSides || sector >= NSectors) { return nan; }

  const unsigned int zbin = bin_for_z(z);
  if (zbin == InvalidBin) { return nan; }

  const auto it = m_dx.find(key(lookup_layer(layer - FirstLayer), side, sector, zbin));
  return (it != m_dx.end()) ? it->second : nan;
}
