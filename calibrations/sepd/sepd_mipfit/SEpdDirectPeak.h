#ifndef SEPDDIRECTPEAK_H
#define SEPDDIRECTPEAK_H
#include <TH1.h>
#include <TMath.h>
#include <TSpectrum.h>
#include <TString.h>
#include <algorithm>
#include <cmath>
#include <string>
#include <vector>

namespace sepd_direct_peak
{
  constexpr double kFloorADC = 55.0;

  struct FFSnipConfig
  {
    int iterations = 60;
    int direction = TSpectrum::kBackDecreasingWindow;
    int filter_order = TSpectrum::kBackOrder2;
    bool smoothing = true;
    int smooth_window = TSpectrum::kBackSmoothing5;
    bool compton = false;
    bool low_adc_hybrid = false;
  };

  struct FFResult
  {
    double mode, centroid, signif, fwhm, sigcounts, occ;
    double primary_mode, primary_centroid;
    double rescue_mode, rescue_centroid;
    double rescue_amplitude_ratio;
    double rescue_signif;
    int selection_reason;
    double effective_snip_lo;
    double low_adc_fraction;
    bool adaptive_snip_selected;
    int snip_iterations;
    int snip_smooth_window;
    bool hybrid_applied;
    bool hybrid_fallback;
    double hybrid_valley;
    int status;
    double fwhm_lo, fwhm_hi;
    TH1 *bg;
  };

  constexpr double FF_LOW_ADC_HI = 80.0;
  constexpr double FF_LOW_ADC_FRACTION_CUT = 0.002;
  constexpr double FF_TURN_ON_FRACTION = 0.05;
  constexpr double FF_MAX_ADAPTIVE_SNIP_LO = 120.0;
  constexpr double FF_EDGE_MODE_MARGIN = 25.0;
  constexpr int FF_RESCUE_GAP_BINS = 3;
  constexpr double FF_RESCUE_MIN_SEPARATION = 40.0;
  constexpr double FF_RESCUE_MIN_AMPLITUDE_RATIO = 0.50;
  constexpr double FF_RESCUE_MIN_SIGNIFICANCE = 5.0;
  constexpr double FF_RESCUE_MIN_FWHM = 15.0;
  constexpr double FF_RESCUE_MAX_FWHM = 250.0;

  enum FFSelectionReason
  {
    FF_PRIMARY = 0,
    FF_EDGE_RESCUED = 1,
    FF_EDGE_AMBIGUOUS = 2
  };

  struct FFCandidate
  {
    int best = -1;
    int left = -1;
    int right = -1;
    double mode = -1.0;
    double centroid = -1.0;
    double amplitude = 0.0;
    double significance = 0.0;
    double fwhm = 0.0;
    double fwhm_lo = 0.0;
    double fwhm_hi = 0.0;
  };

  inline void ff_snip_background(TH1 *h, int bLo, int n, const FFSnipConfig &config,
                                 std::vector<double> &orig, std::vector<double> &bg)
  {
    orig.resize(n);
    bg.resize(n);
    for (int i = 0; i < n; ++i)
    {
      orig[i] = bg[i] = h->GetBinContent(bLo + i);
    }
    TSpectrum sp;
    sp.Background(bg.data(), n, config.iterations, config.direction,
                  config.filter_order, config.smoothing, config.smooth_window,
                  config.compton);
  }

  inline void ff_residual_smooth(const std::vector<double> &orig,
                                 const std::vector<double> &bg,
                                 std::vector<double> &res,
                                 std::vector<double> &sm)
  {
    const int n = static_cast<int>(orig.size());
    res.resize(n);
    sm.resize(n);
    for (int i = 0; i < n; ++i)
    {
      res[i] = orig[i] - bg[i];
    }
    for (int i = 0; i < n; ++i)
    {
      double sum = 0.0;
      int count = 0;
      for (int j = -3; j <= 3; ++j)
      {
        const int k = i + j;
        if (k >= 0 && k < n)
        {
          sum += res[k];
          ++count;
        }
      }
      sm[i] = count > 0 ? sum / count : 0.0;
    }
  }

  inline std::vector<double> ff_boxcar_smooth(const std::vector<double> &values, int radius = 3)
  {
    std::vector<double> out(values.size(), 0.0);
    for (int i = 0; i < static_cast<int>(values.size()); ++i)
    {
      double sum = 0.0;
      int count = 0;
      for (int j = -radius; j <= radius; ++j)
      {
        const int k = i + j;
        if (k >= 0 && k < static_cast<int>(values.size()))
        {
          sum += values[k];
          ++count;
        }
      }
      out[i] = count > 0 ? sum / count : 0.0;
    }
    return out;
  }

  inline TH1 *ff_background_histogram(TH1 *h, int bLo, const std::vector<double> &bg)
  {
    TH1 *out = static_cast<TH1 *>(h->Clone((std::string(h->GetName()) + "_snipbg").c_str()));
    out->SetDirectory(nullptr);
    for (int b = 1; b <= out->GetNbinsX(); ++b)
    {
      out->SetBinContent(b, 0.0);
    }
    for (int i = 0; i < static_cast<int>(bg.size()); ++i)
    {
      out->SetBinContent(bLo + i, bg[i]);
    }
    return out;
  }

  inline FFCandidate ff_primary_candidate(TH1 *h, int bLo,
                                          const std::vector<double> &orig,
                                          const std::vector<double> &sm,
                                          double floorADC)
  {
    FFCandidate c;
    double bestValue = -1e30;
    for (int i = 1; i < static_cast<int>(sm.size()) - 1; ++i)
    {
      const double x = h->GetBinCenter(bLo + i);
      if (x < floorADC || x > 400.0)
      {
        continue;
      }
      if (sm[i] > bestValue)
      {
        bestValue = sm[i];
        c.best = i;
      }
    }
    if (c.best < 1)
    {
      return c;
    }

    const double y0 = sm[c.best - 1];
    const double y1 = sm[c.best];
    const double y2 = sm[c.best + 1];
    const double denominator = y0 - 2.0 * y1 + y2;
    const double center = h->GetBinCenter(bLo + c.best);
    const double width = h->GetBinWidth(bLo + c.best);
    c.mode = center + (denominator != 0.0 ? 0.5 * width * (y0 - y2) / denominator : 0.0);
    c.amplitude = y1;
    c.significance = y1 > 0.0 && orig[c.best] > 0.0 ? y1 / TMath::Sqrt(orig[c.best]) : 0.0;

    c.left = c.right = c.best;
    while (c.left > 0 && sm[c.left] > y1 / 2.0)
    {
      --c.left;
    }
    while (c.right < static_cast<int>(sm.size()) - 1 && sm[c.right] > y1 / 2.0)
    {
      ++c.right;
    }
    c.fwhm = (c.right - c.left) * width;
    c.fwhm_lo = h->GetBinCenter(bLo + c.left);
    c.fwhm_hi = h->GetBinCenter(bLo + c.right);

    double numerator = 0.0;
    double denominatorWeight = 0.0;
    for (int i = c.left; i <= c.right; ++i)
    {
      const double x = h->GetBinCenter(bLo + i);
      if (x < floorADC)
      {
        continue;
      }
      const double weight = sm[i] > 0.0 ? sm[i] : 0.0;
      numerator += weight * x;
      denominatorWeight += weight;
    }
    c.centroid = denominatorWeight > 0.0 && c.right > c.left
                     ? numerator / denominatorWeight
                     : c.mode;
    return c;
  }

  inline FFCandidate ff_rescue_candidate(TH1 *h, int bLo,
                                         const std::vector<double> &orig,
                                         const std::vector<double> &sm,
                                         int searchStart)
  {
    FFCandidate c;
    const int searchEnd = std::min(static_cast<int>(sm.size()) - 2,
                                   h->FindBin(400.0) - bLo);
    searchStart = std::max(1, searchStart);
    double bestValue = -1e30;
    for (int i = searchStart; i <= searchEnd; ++i)
    {
      if (sm[i] < sm[i - 1] || sm[i] < sm[i + 1])
      {
        continue;
      }
      if (sm[i] > bestValue)
      {
        bestValue = sm[i];
        c.best = i;
      }
    }
    if (c.best < 1)
    {
      return c;
    }

    const double y0 = sm[c.best - 1];
    const double y1 = sm[c.best];
    const double y2 = sm[c.best + 1];
    const double denominator = y0 - 2.0 * y1 + y2;
    const double center = h->GetBinCenter(bLo + c.best);
    const double width = h->GetBinWidth(bLo + c.best);
    c.mode = center + (denominator != 0.0 ? 0.5 * width * (y0 - y2) / denominator : 0.0);
    c.amplitude = y1;
    c.significance = y1 > 0.0 && orig[c.best] > 0.0 ? y1 / TMath::Sqrt(orig[c.best]) : 0.0;

    double leftBase = y1;
    double rightBase = y1;
    for (int i = searchStart; i <= c.best; ++i)
    {
      leftBase = std::min(leftBase, sm[i]);
    }
    for (int i = c.best; i <= searchEnd; ++i)
    {
      rightBase = std::min(rightBase, sm[i]);
    }
    const double base = std::max(leftBase, rightBase);
    if (!(y1 > base))
    {
      return FFCandidate{};
    }
    const double halfHeight = base + 0.5 * (y1 - base);
    c.left = c.right = c.best;
    while (c.left > searchStart && sm[c.left] > halfHeight)
    {
      --c.left;
    }
    while (c.right < searchEnd && sm[c.right] > halfHeight)
    {
      ++c.right;
    }
    c.fwhm = (c.right - c.left) * width;
    c.fwhm_lo = h->GetBinCenter(bLo + c.left);
    c.fwhm_hi = h->GetBinCenter(bLo + c.right);

    double numerator = 0.0;
    double denominatorWeight = 0.0;
    for (int i = c.left; i <= c.right; ++i)
    {
      const double x = h->GetBinCenter(bLo + i);
      const double weight = std::max(0.0, sm[i] - base);
      numerator += weight * x;
      denominatorWeight += weight;
    }
    c.centroid = denominatorWeight > 0.0 && c.right > c.left
                     ? numerator / denominatorWeight
                     : c.mode;
    return c;
  }

  inline FFResult ff_extract(TH1 *h, double floorADC, double snipLo,
                             bool adaptiveSnipLo, const FFSnipConfig &config)
  {
    FFResult r{};
    r.mode = r.centroid = -1;
    r.signif = r.fwhm = r.sigcounts = 0;
    r.primary_mode = r.primary_centroid = -1;
    r.rescue_mode = r.rescue_centroid = -1;
    r.rescue_amplitude_ratio = r.rescue_signif = 0;
    r.selection_reason = FF_PRIMARY;
    r.effective_snip_lo = snipLo;
    r.low_adc_fraction = 0;
    r.adaptive_snip_selected = false;
    r.snip_iterations = config.iterations;
    r.snip_smooth_window = config.smooth_window;
    r.hybrid_applied = false;
    r.hybrid_fallback = false;
    r.hybrid_valley = -1;
    r.status = 3;
    r.fwhm_lo = r.fwhm_hi = 0;
    r.bg = nullptr;
    r.occ = h->Integral();

    const int b40 = h->FindBin(40.0);
    const int b80 = h->FindBin(FF_LOW_ADC_HI);
    const int b400 = h->FindBin(400.0);
    const double lowRangeCounts = h->Integral(b40, b400 - 1);
    if (lowRangeCounts > 0)
    {
      r.low_adc_fraction = h->Integral(b40, b80 - 1) / lowRangeCounts;
    }

    if (adaptiveSnipLo && snipLo <= 40.0 &&
        r.low_adc_fraction < FF_LOW_ADC_FRACTION_CUT && lowRangeCounts > 0)
    {
      r.adaptive_snip_selected = true;
      std::vector<double> turnOnSmooth(b400 - b40 + 1, 0.0);
      double maximum = 0.0;
      for (int b = b40; b <= b400; ++b)
      {
        double sum = 0.0;
        int count = 0;
        for (int j = -3; j <= 3; ++j)
        {
          const int sample = b + j;
          if (sample >= b40 && sample <= b400)
          {
            sum += h->GetBinContent(sample);
            ++count;
          }
        }
        turnOnSmooth[b - b40] = count > 0 ? sum / count : 0.0;
        maximum = std::max(maximum, turnOnSmooth[b - b40]);
      }
      if (maximum > 0)
      {
        for (int b = b40; b <= b400; ++b)
        {
          if (turnOnSmooth[b - b40] >= FF_TURN_ON_FRACTION * maximum)
          {
            r.effective_snip_lo = std::min(FF_MAX_ADAPTIVE_SNIP_LO,
                                           std::max(snipLo, h->GetBinLowEdge(b)));
            break;
          }
        }
      }
    }

    if (r.occ < 500)
    {
      return r;
    }
    int bLo = h->FindBin(r.effective_snip_lo);
    int b700 = h->FindBin(700.0);
    int n = b700 - bLo + 1;
    std::vector<double> orig(n);
    std::vector<double> bg(n);
    ff_snip_background(h, bLo, n, config, orig, bg);
    std::vector<double> res(n);
    std::vector<double> sm(n);
    ff_residual_smooth(orig, bg, res, sm);

    FFCandidate primary = ff_primary_candidate(h, bLo, orig, sm, floorADC);
    if (primary.best < 1)
    {
      r.bg = ff_background_histogram(h, bLo, bg);
      r.status = 2;
      return r;
    }

    if (config.low_adc_hybrid)
    {
      const double binWidth = h->GetBinWidth(bLo + primary.best);
      const bool edgeConnected = primary.mode < floorADC + FF_EDGE_MODE_MARGIN &&
                                 primary.fwhm_lo <= floorADC + binWidth;
      const FFCandidate provisionalRescue = edgeConnected
                                                ? ff_rescue_candidate(h, bLo, orig, sm, primary.right + FF_RESCUE_GAP_BINS)
                                                : FFCandidate{};
      if (edgeConnected && provisionalRescue.best >= 1 &&
          provisionalRescue.mode - primary.mode >= FF_RESCUE_MIN_SEPARATION)
      {
        const std::vector<double> rawSmooth = ff_boxcar_smooth(orig, 3);
        const int searchLo = std::min(provisionalRescue.best - 2, primary.best + 3);
        const int searchHi = provisionalRescue.best - 2;
        int valley = -1;
        if (searchLo <= searchHi)
        {
          valley = searchLo;
          for (int i = searchLo + 1; i <= searchHi; ++i)
          {
            if (rawSmooth[i] < rawSmooth[valley])
            {
              valley = i;
            }
          }
        }
        if (valley >= 1)
        {
          FFSnipConfig lowConfig = config;
          lowConfig.low_adc_hybrid = false;
          lowConfig.iterations = std::max(15, std::min(45,
                                                       static_cast<int>(std::lround(0.5 * valley))));
          lowConfig.smoothing = true;
          lowConfig.smooth_window = TSpectrum::kBackSmoothing15;
          std::vector<double> lowOrig;
          std::vector<double> lowBg;
          ff_snip_background(h, bLo, n, lowConfig, lowOrig, lowBg);
          std::vector<double> hybridBg = bg;
          const double valleyX = h->GetBinCenter(bLo + valley);
          for (int i = 0; i < n; ++i)
          {
            const double x = h->GetBinCenter(bLo + i);
            double weight = x <= valleyX ? 1.0 : std::max(0.0, 1.0 - (x - valleyX) / 10.0);
            const double raised = bg[i] + weight * std::max(0.0, lowBg[i] - bg[i]);
            hybridBg[i] = std::min(rawSmooth[i], raised);
          }
          std::vector<double> hybridRes;
          std::vector<double> hybridSm;
          ff_residual_smooth(orig, hybridBg, hybridRes, hybridSm);
          const FFCandidate hybridPrimary = ff_primary_candidate(h, bLo, orig, hybridSm, floorADC);
          const bool modeGuard = hybridPrimary.best >= 1 && hybridPrimary.significance >= 3.0 &&
                                 std::abs(hybridPrimary.mode - provisionalRescue.mode) <=
                                     0.15 * provisionalRescue.mode;
          if (modeGuard)
          {
            bg.swap(hybridBg);
            res.swap(hybridRes);
            sm.swap(hybridSm);
            primary = hybridPrimary;
            r.hybrid_applied = true;
            r.hybrid_valley = valleyX;
          }
          else
          {
            r.hybrid_fallback = true;
            r.hybrid_valley = valleyX;
          }
        }
      }
    }

    for (int i = 0; i < n; ++i)
    {
      if (res[i] > 0)
      {
        r.sigcounts += res[i];
      }
    }

    r.bg = ff_background_histogram(h, bLo, bg);
    r.primary_mode = primary.mode;
    r.primary_centroid = primary.centroid;
    r.mode = primary.mode;
    r.centroid = primary.centroid;
    r.signif = primary.significance;
    r.fwhm = primary.fwhm;
    r.fwhm_lo = primary.fwhm_lo;
    r.fwhm_hi = primary.fwhm_hi;

    const double binWidth = h->GetBinWidth(bLo + primary.best);
    const bool edgeConnected = primary.mode < floorADC + FF_EDGE_MODE_MARGIN &&
                               primary.fwhm_lo <= floorADC + binWidth;
    if (edgeConnected && primary.significance >= 3.0 && primary.amplitude > 0.0)
    {
      const FFCandidate rescue = ff_rescue_candidate(
          h, bLo, orig, sm, primary.right + FF_RESCUE_GAP_BINS);
      if (rescue.best >= 1)
      {
        r.rescue_mode = rescue.mode;
        r.rescue_centroid = rescue.centroid;
        r.rescue_amplitude_ratio = rescue.amplitude / primary.amplitude;
        r.rescue_signif = rescue.significance;
      }
      const bool rescuePass = rescue.best >= 1 &&
                              rescue.mode - primary.mode >= FF_RESCUE_MIN_SEPARATION &&
                              r.rescue_amplitude_ratio >= FF_RESCUE_MIN_AMPLITUDE_RATIO &&
                              rescue.significance >= FF_RESCUE_MIN_SIGNIFICANCE &&
                              rescue.fwhm >= FF_RESCUE_MIN_FWHM && rescue.fwhm <= FF_RESCUE_MAX_FWHM &&
                              rescue.fwhm_lo > floorADC + binWidth &&
                              std::isfinite(rescue.centroid) && rescue.centroid >= floorADC && rescue.centroid <= 400.0;
      if (rescuePass)
      {
        r.mode = rescue.mode;
        r.centroid = rescue.centroid;
        r.signif = rescue.significance;
        r.fwhm = rescue.fwhm;
        r.fwhm_lo = rescue.fwhm_lo;
        r.fwhm_hi = rescue.fwhm_hi;
        r.selection_reason = FF_EDGE_RESCUED;
        r.status = 0;
        return r;
      }
      r.selection_reason = FF_EDGE_AMBIGUOUS;
      r.status = 1;
      return r;
    }

    if (primary.significance < 3.0 || primary.amplitude <= 0.0)
    {
      r.status = 2;
    }
    else if (primary.mode < floorADC + 6.0)
    {
      r.status = 1;
    }
    else
    {
      r.status = 0;
    }
    return r;
  }

  inline FFResult ff_extract(TH1 *h, double floorADC, double snipLo = 40.0,
                             bool adaptiveSnipLo = true)
  {
    return ff_extract(h, floorADC, snipLo, adaptiveSnipLo, FFSnipConfig{});
  }
}  // namespace sepd_direct_peak

#endif
