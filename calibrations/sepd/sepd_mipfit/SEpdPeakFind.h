#ifndef SEPDPEAKFIND_H
#define SEPDPEAKFIND_H

#include <TAxis.h>
#include <TH1.h>

#include <algorithm>
#include <cmath>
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

#endif
