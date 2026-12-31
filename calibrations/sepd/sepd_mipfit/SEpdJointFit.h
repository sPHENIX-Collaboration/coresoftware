#ifndef SEPDJOINTFIT_H
#define SEPDJOINTFIT_H

#include "SEpdLangauMode.h"

#include <Fit/BinData.h>
#include <Fit/DataRange.h>
#include <Fit/FitResult.h>
#include <Fit/Fitter.h>
#include <HFitInterface.h>
#include <Math/WrappedMultiTF1.h>
#include <TF1.h>
#include <TH1.h>
#include <TString.h>

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>

constexpr int kSEpdJointOk = 0;
constexpr int kSEpdJointLowStatistics = 1;
constexpr int kSEpdJointFitFailed = 2;
constexpr int kSEpdJointAtLimit = 3;
constexpr int kSEpdJointNoMode = 4;

struct SEpdJointFitResult
{
  bool ok = false;
  int code = kSEpdJointFitFailed;
  int attempts = 0;
  double mpv = std::numeric_limits<double>::quiet_NaN();
  double mpvError = std::numeric_limits<double>::quiet_NaN();
  double sigmaL = std::numeric_limits<double>::quiet_NaN();
  double sigmaG = std::numeric_limits<double>::quiet_NaN();
  double mode = std::numeric_limits<double>::quiet_NaN();
  double signalFraction = std::numeric_limits<double>::quiet_NaN();
  double slope = std::numeric_limits<double>::quiet_NaN();
  double lo = std::numeric_limits<double>::quiet_NaN();
  double hi = std::numeric_limits<double>::quiet_NaN();
  double chi2ndf = std::numeric_limits<double>::quiet_NaN();
  double occupancy = std::numeric_limits<double>::quiet_NaN();
  double signalAmplitude = std::numeric_limits<double>::quiet_NaN();
  double backgroundAmplitude = std::numeric_limits<double>::quiet_NaN();
};

struct SEpdJointFitOptions
{
  double floorADC = 45.0;
  int minEntries = 1000;
  double loFraction = 0.5;
  double hiFraction = 1.8;
  int maxMip = 1;
  bool background = true;
  double gaussSigmaFixed = -1.0;  // >= 0: Gaussian width fixed to this value [ADC] (0 = pure Landau); < 0: free
};

inline double sepd_nmip_landau_location(double mpv, double sigmaL, int n)
{
  return n * mpv + n * sigmaL * std::log(static_cast<double>(n));
}

inline double sepd_multimip_value(double x, double mpv, double sigmaL, double sigmaG, double occupancy, int maxMip,
                                  int nsteps = 100)
{
  if (maxMip <= 1)
  {
    return sepd_langau_value(x, mpv, sigmaL, sigmaG, nsteps);
  }
  double weight = 1.0;
  double norm = 0.0;
  double sum = 0.0;
  for (int n = 1; n <= maxMip; ++n)
  {
    weight *= occupancy / n;
    norm += weight;
    sum += weight * sepd_langau_value(x, sepd_nmip_landau_location(mpv, sigmaL, n), n * sigmaL,
                                      std::sqrt(static_cast<double>(n)) * sigmaG, nsteps);
  }
  return norm > 0.0 ? sum / norm : sepd_langau_value(x, mpv, sigmaL, sigmaG, nsteps);
}

inline double sepd_multimip_maximum(double mpv, double sigmaL, double sigmaG, double occupancy, int maxMip, double lo, double hi)
{
  const double step = 0.5;
  const int npts = static_cast<int>(std::floor((hi - lo) / step));
  int best = 0;
  double bestval = -1.0;
  for (int i = 0; i <= npts; ++i)
  {
    const double v = sepd_multimip_value(lo + i * step, mpv, sigmaL, sigmaG, occupancy, maxMip, 400);
    if (v > bestval)
    {
      bestval = v;
      best = i;
    }
  }
  if (best == 0 || best == npts)
  {
    return std::numeric_limits<double>::quiet_NaN();
  }
  const double gr = 0.5 * (std::sqrt(5.0) - 1.0);
  double a = lo + (best - 1) * step;
  double b = lo + (best + 1) * step;
  while (b - a > 1e-3)
  {
    const double c = b - gr * (b - a);
    const double d = a + gr * (b - a);
    if (sepd_multimip_value(c, mpv, sigmaL, sigmaG, occupancy, maxMip, 400) > sepd_multimip_value(d, mpv, sigmaL, sigmaG, occupancy, maxMip, 400))
    {
      b = d;
    }
    else
    {
      a = c;
    }
  }
  return 0.5 * (a + b);
}

class SEpdJointModel
{
 public:
  SEpdJointModel(double lo, double binWidth, int maxMip)
    : m_lo(lo)
    , m_binWidth(binWidth)
    , m_maxMip(maxMip)
  {
  }
  double operator()(const double *x, const double *p) const
  {
    return m_binWidth * (p[0] * sepd_multimip_value(x[0], p[1], p[2], p[3], p[6], m_maxMip) + p[4] * std::exp(-p[5] * (x[0] - m_lo)));
  }
  double binWidth() const { return m_binWidth; }

 private:
  double m_lo;
  double m_binWidth;
  int m_maxMip;
};

inline SEpdJointFitResult sepd_joint_fit(TH1 *hist, double mpvStart, double sigmaLStart, double sigmaGStart,
                                         double modeStart, const SEpdJointFitOptions &opt = SEpdJointFitOptions())
{
  SEpdJointFitResult r;
  if (!hist || hist->GetEntries() < opt.minEntries || !(modeStart > 0.0) || !(mpvStart > 0.0))
  {
    r.code = kSEpdJointLowStatistics;
    return r;
  }
  r.lo = std::max({opt.floorADC, opt.loFraction * modeStart, hist->GetXaxis()->GetXmin()});
  r.hi = std::min(opt.hiFraction * modeStart + 20.0, hist->GetXaxis()->GetXmax());
  const int bLo = hist->FindBin(r.lo);
  // regular bins only: when r.hi is the upper axis edge, FindBin gives the overflow, which the fit does not use
  const int bHi = std::min(hist->FindBin(r.hi), hist->GetNbinsX());
  const double inRange = r.hi - r.lo >= 20.0 ? hist->Integral(bLo, bHi) : 0.0;
  if (inRange < opt.minEntries)
  {
    r.code = kSEpdJointLowStatistics;
    return r;
  }

  const SEpdJointModel model(r.lo, hist->GetBinWidth(bLo), opt.maxMip);
  constexpr int npar = 7;
  TF1 f("sepd_joint_fit", model, r.lo, r.hi, npar);
  const double edge = hist->GetBinContent(bLo) / model.binWidth();
  const double limits[npar][2] = {{0.0, 2.0 * inRange},
                                  {0.6 * mpvStart, 2.0 * mpvStart},
                                  {0.03 * modeStart, 0.4 * modeStart},
                                  {0.2, 0.5 * modeStart},
                                  {0.0, 10.0 * std::max(1.0, hist->GetMaximum()) / model.binWidth()},
                                  {0.0, 0.5},
                                  {0.0, 3.0}};
  const bool checkLower[npar] = {false, true, true, false, false, false, false};
  // a fixed parameter is not checked against the limits of the free one
  const bool checkUpper[npar] = {false, true, true, opt.gaussSigmaFixed < 0.0, false, false, opt.maxMip > 1};
  const double steps[npar] = {0.05 * inRange, 0.02 * mpvStart, 0.01 * modeStart, 0.01 * modeStart, 0.05 * std::max(1.0, edge), 0.002, 0.02};
  const double starts[2][5] = {
      {std::clamp(sigmaLStart, 0.05 * modeStart, 0.35 * modeStart), std::clamp(sigmaGStart, 0.5, 0.25 * modeStart), 0.3, 0.02, 0.7},
      {0.08 * modeStart, 0.06 * modeStart, 0.6, 0.04, 0.5}};

  const ROOT::Fit::DataOptions options;
  ROOT::Fit::DataRange range(r.lo, r.hi);
  ROOT::Fit::BinData data(options, range);
  ROOT::Fit::FillData(data, hist);
  ROOT::Math::WrappedMultiTF1 wrapped(f, 1);
  for (int attempt = 0; attempt < 2; ++attempt)
  {
    r.attempts = attempt + 1;
    const double start[npar] = {starts[attempt][4] * inRange, mpvStart, starts[attempt][0], starts[attempt][1],
                                starts[attempt][2] * edge, starts[attempt][3], opt.maxMip > 1 ? 0.3 : 0.0};
    ROOT::Fit::Fitter fitter;
    fitter.SetFunction(wrapped, false);
    for (int i = 0; i < npar; ++i)
    {
      fitter.Config().ParSettings(i).Set("p" + std::to_string(i), start[i], steps[i], limits[i][0], limits[i][1]);
    }
    if (opt.maxMip <= 1)
    {
      fitter.Config().ParSettings(6).Fix();
    }
    if (opt.gaussSigmaFixed >= 0.0)
    {
      // no limits: a fixed value may be below the lower limit of the free parameter (0 for the pure Landau)
      fitter.Config().ParSettings(3).Set("p3", opt.gaussSigmaFixed, steps[3]);
      fitter.Config().ParSettings(3).Fix();
    }
    if (!opt.background)
    {
      fitter.Config().ParSettings(4).SetValue(0.0);
      fitter.Config().ParSettings(4).Fix();
      fitter.Config().ParSettings(5).Fix();
    }
    fitter.Config().MinimizerOptions().SetMaxFunctionCalls(20000);
    fitter.Config().MinimizerOptions().SetMaxIterations(20000);
    fitter.Config().MinimizerOptions().SetStrategy(attempt == 0 ? 1 : 2);
    fitter.Config().MinimizerOptions().SetTolerance(1.0);
    fitter.Config().MinimizerOptions().SetPrintLevel(ROOT::Math::MinimizerOptions::DefaultPrintLevel());
    const bool fitted = fitter.LeastSquareFit(data);
    const ROOT::Fit::FitResult &fr = fitter.Result();
    if (!fitted || !fr.IsValid() || fr.Status() > 1)
    {
      r.code = kSEpdJointFitFailed;
      continue;
    }
    f.SetParameters(fr.GetParams());
    bool atLimit = f.GetParameter(0) < 0.02 * inRange;
    for (int i = 0; i < npar; ++i)
    {
      const double margin = 0.005 * (limits[i][1] - limits[i][0]);
      if ((checkLower[i] && f.GetParameter(i) <= limits[i][0] + margin) || (checkUpper[i] && f.GetParameter(i) >= limits[i][1] - margin))
      {
        atLimit = true;
      }
    }
    if (atLimit)
    {
      r.code = kSEpdJointAtLimit;
      continue;
    }
    const double mode = sepd_langau_mode(f.GetParameter(1), f.GetParameter(2), f.GetParameter(3), r.lo, r.hi);
    const double visible = opt.maxMip > 1 ? sepd_multimip_maximum(f.GetParameter(1), f.GetParameter(2), f.GetParameter(3), f.GetParameter(6), opt.maxMip, r.lo, r.hi) : mode;
    if (!std::isfinite(mode) || !std::isfinite(visible))
    {
      r.code = kSEpdJointNoMode;
      continue;
    }
    double signal = 0.0;
    double total = 0.0;
    for (int b = bLo; b <= bHi; ++b)
    {
      const double xc = hist->GetBinCenter(b);
      const double s = model.binWidth() * f.GetParameter(0) * sepd_multimip_value(xc, f.GetParameter(1), f.GetParameter(2), f.GetParameter(3), f.GetParameter(6), opt.maxMip);
      signal += s;
      total += f.Eval(xc);
    }
    r.mpv = f.GetParameter(1);
    r.mpvError = fr.ParError(1);
    r.sigmaL = f.GetParameter(2);
    r.sigmaG = f.GetParameter(3);
    r.mode = mode;
    r.occupancy = opt.maxMip > 1 ? f.GetParameter(6) : 0.0;
    r.signalFraction = total > 0.0 ? signal / total : 0.0;
    r.slope = f.GetParameter(5);
    r.signalAmplitude = f.GetParameter(0);
    r.backgroundAmplitude = f.GetParameter(4);
    r.chi2ndf = fr.Ndf() > 0 ? fr.Chi2() / fr.Ndf() : std::numeric_limits<double>::quiet_NaN();
    r.code = kSEpdJointOk;
    r.ok = true;
    return r;
  }
  return r;
}

#endif
