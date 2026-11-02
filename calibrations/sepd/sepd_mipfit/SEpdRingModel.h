#ifndef SEPDRINGMODEL_H
#define SEPDRINGMODEL_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

struct SEpdRingLine
{
  int ring = -1;
  int n = 0;
  double a = std::numeric_limits<double>::quiet_NaN();
  double b = std::numeric_limits<double>::quiet_NaN();
  double loo_q68 = std::numeric_limits<double>::quiet_NaN();
  double loo_q95 = std::numeric_limits<double>::quiet_NaN();
  bool valid = false;
};

constexpr int kSEpdNRings = 16;
constexpr int kSEpdRingMinAnchors = 10;

inline int sepd_ring_of_channel(int ich)
{
  static const int epd_rmap[31] = {0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 5, 6, 6, 7, 7, 8,
                                   8, 9, 9, 10, 10, 11, 11, 12, 12, 13, 13, 14, 14, 15, 15};
  if (ich < 0 || ich >= 744)
  {
    return -1;
  }
  return epd_rmap[(ich % 372) % 31];
}

inline double sepd_quantile(std::vector<double> values, double p)
{
  if (values.empty())
  {
    return std::numeric_limits<double>::quiet_NaN();
  }
  std::sort(values.begin(), values.end());
  const double x = p * static_cast<double>(values.size() - 1);
  const std::size_t lo = static_cast<std::size_t>(std::floor(x));
  const std::size_t hi = static_cast<std::size_t>(std::ceil(x));
  if (lo == hi)
  {
    return values[lo];
  }
  return values[lo] * (static_cast<double>(hi) - x) + values[hi] * (x - static_cast<double>(lo));
}

inline bool sepd_ols(const std::vector<double> &x, const std::vector<double> &y, std::size_t excluded,
                     double &a, double &b)
{
  double sx = 0.0;
  double sy = 0.0;
  double sxx = 0.0;
  double sxy = 0.0;
  int n = 0;
  for (std::size_t i = 0; i < x.size(); ++i)
  {
    if (i == excluded)
    {
      continue;
    }
    sx += x[i];
    sy += y[i];
    sxx += x[i] * x[i];
    sxy += x[i] * y[i];
    ++n;
  }
  const double denominator = n * sxx - sx * sx;
  if (n < 3 || std::fabs(denominator) < 1e-12)
  {
    return false;
  }
  a = (n * sxy - sx * sy) / denominator;
  b = (sy - a * sx) / n;
  return std::isfinite(a) && std::isfinite(b);
}

inline std::vector<SEpdRingLine> sepd_fit_ring_lines(const std::vector<int> &ich,
                                                     const std::vector<double> &tailT,
                                                     const std::vector<double> &value)
{
  std::vector<std::vector<double>> xs(kSEpdNRings);
  std::vector<std::vector<double>> ys(kSEpdNRings);
  const std::size_t n = std::min(ich.size(), std::min(tailT.size(), value.size()));
  for (std::size_t k = 0; k < n; ++k)
  {
    const int ring = sepd_ring_of_channel(ich[k]);
    if (ring < 0 || !std::isfinite(tailT[k]) || !std::isfinite(value[k]) || value[k] <= 0.0)
    {
      continue;
    }
    xs[ring].push_back(tailT[k]);
    ys[ring].push_back(value[k]);
  }

  std::vector<SEpdRingLine> lines(kSEpdNRings);
  for (int ring = 0; ring < kSEpdNRings; ++ring)
  {
    SEpdRingLine &line = lines[ring];
    line.ring = ring;
    line.n = static_cast<int>(xs[ring].size());
    if (line.n < kSEpdRingMinAnchors)
    {
      continue;
    }
    const std::size_t none = std::numeric_limits<std::size_t>::max();
    if (!sepd_ols(xs[ring], ys[ring], none, line.a, line.b))
    {
      continue;
    }
    std::vector<double> residuals;
    for (std::size_t i = 0; i < xs[ring].size(); ++i)
    {
      double a = 0.0;
      double b = 0.0;
      if (sepd_ols(xs[ring], ys[ring], i, a, b))
      {
        residuals.push_back(std::fabs(a * xs[ring][i] + b - ys[ring][i]) / ys[ring][i]);
      }
    }
    line.loo_q68 = sepd_quantile(residuals, 0.68);
    line.loo_q95 = sepd_quantile(residuals, 0.95);
    line.valid = true;
  }
  return lines;
}

#endif
