#ifndef SEPDPEAKFIND_H
#define SEPDPEAKFIND_H

#include <TAxis.h>
#include <TH1.h>

#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

struct SEpdPeakCandidate
{
  double position = -1.0;
  double width = 30.0;
  double significance = 0.0;
};

inline double sepd_smoothed_content(TH1 *hist, int bin, int window_half_width)
{
  double sum = 0;
  int count = 0;
  for (int j = -window_half_width; j <= window_half_width; j++)
  {
    const int check_bin = bin + j;
    if (check_bin >= 1 && check_bin <= hist->GetNbinsX())
    {
      sum += hist->GetBinContent(check_bin);
      count++;
    }
  }
  return (count > 0) ? sum / count : 0;
}

inline SEpdPeakCandidate sepd_valley_rise_peak(TH1 *hist, double searchLow, double searchHigh, double smoothHalfWidthADC)
{
  SEpdPeakCandidate c;
  const double bin_width = hist->GetXaxis()->GetBinWidth(1);
  const int half = std::max(1, static_cast<int>(std::lround(smoothHalfWidthADC / bin_width)));
  const int first_bin = std::max(1, hist->FindBin(searchLow));
  const int last_bin = std::min(hist->GetNbinsX(), hist->FindBin(searchHigh));
  if (last_bin <= first_bin)
  {
    return c;
  }

  std::vector<double> smoothed(last_bin - first_bin + 1);
  for (int b = first_bin; b <= last_bin; ++b)
  {
    smoothed[b - first_bin] = sepd_smoothed_content(hist, b, half);
  }

  double running_min = smoothed[0];
  double best_rise = 0.0;
  double best_valley = 0.0;
  int best_index = -1;
  for (size_t i = 0; i < smoothed.size(); ++i)
  {
    running_min = std::min(running_min, smoothed[i]);
    const double rise = smoothed[i] - running_min;
    if (rise > best_rise)
    {
      best_rise = rise;
      best_valley = running_min;
      best_index = static_cast<int>(i);
    }
  }
  if (best_index < 0)
  {
    return c;
  }

  const double n_window = 2.0 * half + 1.0;
  const double variance = (smoothed[best_index] + best_valley) / n_window;
  c.significance = variance > 0.0 ? best_rise / std::sqrt(variance) : 0.0;

  const double half_max = 0.5 * smoothed[best_index];
  int left = best_index;
  while (left > 0 && smoothed[left] > half_max)
  {
    --left;
  }
  int right = best_index;
  while (right < static_cast<int>(smoothed.size()) - 1 && smoothed[right] > half_max)
  {
    ++right;
  }
  c.width = std::clamp((right - left) * bin_width, 20.0, 80.0);
  c.position = hist->GetXaxis()->GetBinCenter(first_bin + best_index);
  return c;
}

// Several peak candidates (rreed1, 2026-11-05). The first is exactly what sepd_valley_rise_peak gives on the
// full range. Then the range is split around each accepted candidate and searched again on both sides:
// [lo, pos - width] and [pos + width/2, hi], so a small bump above the noise edge and the MIP peak
// above it both appear. Only candidates with significance >= minSignificance are kept, at most maxN,
// in the order they were found (first = the original candidate).
inline std::vector<SEpdPeakCandidate> sepd_valley_rise_candidates(TH1 *hist, double searchLow, double searchHigh,
                                                                  double smoothHalfWidthADC, double minSignificance,
                                                                  int maxN)
{
  std::vector<SEpdPeakCandidate> out;
  std::vector<std::pair<double, double>> todo{{searchLow, searchHigh}};
  const double minLength = 4.0 * smoothHalfWidthADC;
  for (size_t k = 0; k < todo.size() && static_cast<int>(out.size()) < maxN; ++k)
  {
    const double lo = todo[k].first;
    const double hi = todo[k].second;
    if (hi - lo < minLength)
    {
      continue;
    }
    const SEpdPeakCandidate c = sepd_valley_rise_peak(hist, lo, hi, smoothHalfWidthADC);
    if (c.position < 0.0 || c.significance < minSignificance)
    {
      continue;
    }
    // still rising at the end of a sub-range = the leading edge of a peak further up, not a peak
    // (the full range is searched first, so the original candidate is never dropped by this)
    if (k > 0 && c.position > hi - smoothHalfWidthADC)
    {
      continue;
    }
    out.push_back(c);
    todo.emplace_back(lo, c.position - c.width);
    todo.emplace_back(c.position + 0.5 * c.width, hi);
  }
  return out;
}

#endif
