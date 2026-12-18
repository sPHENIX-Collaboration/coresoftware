#ifndef SEPDLANGAUMODE_H
#define SEPDLANGAUMODE_H

#include <TMath.h>

#include <cmath>
#include <limits>

inline double sepd_langau_value(double x, double mpv, double sigmaL, double sigmaG, int nsteps = 400)
{
  if (!(sigmaG > 0.0))
  {
    return TMath::Landau(x, mpv, sigmaL, true);
  }
  const double half = 5.0 * sigmaG;
  const double dt = 2.0 * half / nsteps;
  double sum = 0.0;
  for (int i = 0; i <= nsteps; ++i)
  {
    const double u = -half + i * dt;
    const double w = (i == 0 || i == nsteps) ? 0.5 : 1.0;
    sum += w * TMath::Landau(x - u, mpv, sigmaL, true) * TMath::Gaus(u, 0.0, sigmaG, true);
  }
  return sum * dt;
}

inline double sepd_langau_mode(double mpv, double sigmaL, double sigmaG, double lo, double hi)
{
  const double nan = std::numeric_limits<double>::quiet_NaN();
  if (!std::isfinite(mpv) || !std::isfinite(sigmaL) || !std::isfinite(sigmaG) ||
      !std::isfinite(lo) || !std::isfinite(hi) || sigmaL <= 0.0 || sigmaG <= 0.0 || hi <= lo + 1.0)
  {
    return nan;
  }

  const double step = 0.5;
  const int npts = static_cast<int>(std::floor((hi - lo) / step));
  int best = 0;
  double bestval = -1.0;
  for (int i = 0; i <= npts; ++i)
  {
    const double v = sepd_langau_value(lo + i * step, mpv, sigmaL, sigmaG);
    if (v > bestval)
    {
      bestval = v;
      best = i;
    }
  }
  if (best == 0 || best == npts)
  {
    return nan;
  }

  const double gr = 0.5 * (std::sqrt(5.0) - 1.0);
  double a = lo + (best - 1) * step;
  double b = lo + (best + 1) * step;
  double c = b - gr * (b - a);
  double d = a + gr * (b - a);
  double fc = sepd_langau_value(c, mpv, sigmaL, sigmaG);
  double fd = sepd_langau_value(d, mpv, sigmaL, sigmaG);
  while (b - a > 1e-3)
  {
    if (fc > fd)
    {
      b = d;
      d = c;
      fd = fc;
      c = b - gr * (b - a);
      fc = sepd_langau_value(c, mpv, sigmaL, sigmaG);
    }
    else
    {
      a = c;
      c = d;
      fc = fd;
      d = a + gr * (b - a);
      fd = sepd_langau_value(d, mpv, sigmaL, sigmaG);
    }
  }
  const double mode = 0.5 * (a + b);
  if (mode - lo < 0.5 || hi - mode < 0.5)
  {
    return nan;
  }
  return mode;
}

#endif
