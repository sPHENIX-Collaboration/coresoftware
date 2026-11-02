#ifndef SEPDRESCUECORE_H
#define SEPDRESCUECORE_H

#include "SEpdDirectPeak.h"
#include "SEpdJointFit.h"
#include "SEpdPeakFind.h"
#include "SEpdRingModel.h"

#include <TF1.h>
#include <TFile.h>
#include <TFitResult.h>
#include <TH1.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <ostream>
#include <string>
#include <utility>
#include <vector>

namespace sepd_rescue
{
  constexpr int kNChannels = 744;
  constexpr int kNMin = 372;
  constexpr double kMpvMin = 50.0;
  constexpr double kDeadSentinel = 0.0;

  constexpr double kPeakPosLo = 30.0;
  constexpr double kPeakPosHi = 400.0;
  constexpr double kTailLoFactor = 1.3;
  constexpr double kTailHiFactor = 4.0;
  constexpr double kTailHiCap = 2000.0;
  constexpr double kFixedWindowLo = 100.0;
  constexpr double kFixedWindowHi = 400.0;
  constexpr double kMinNInRange = 500.0;
  constexpr const char *kTailFitOption = "QRSNL";

  constexpr double kSanityAMin = 0.0;
  constexpr double kSanityAMaxAbs = 5.0;
  constexpr double kSanityBMin = 0.0;
  constexpr double kSanityBMax = 200.0;

  constexpr double kRefitMinSignificance = 3.0;
  constexpr double kRefitWindowLoFactor = 0.6;
  constexpr double kRefitWindowHiFactor = 1.5;
  constexpr double kRefitStartPeak = 150.0;
  constexpr int kRefitMaxIterations = 30;
  constexpr double kRefitChi2Quantile = 0.99;
  constexpr double kRefitConvergenceADC = 0.5;

  constexpr int kRefitOk = 0;
  constexpr int kRefitNoConfig = 1;
  constexpr int kRefitRingInvalid = 2;
  constexpr int kRefitNoPrediction = 3;
  constexpr int kRefitNoPeak = 4;
  constexpr int kRefitJointFailed = 5;
  constexpr int kRefitModeOutsideWindow = 6;
  constexpr int kRefitChi2AboveThreshold = 7;
  constexpr int kRefitNCodes = 8;

  inline const char *refit_code_name(int code)
  {
    static const char *names[kRefitNCodes] = {"ok", "no_config", "ring_invalid", "no_prediction", "no_peak", "joint_failed",
                                              "mode_outside_window", "chi2_above_threshold"};
    return code >= 0 && code < kRefitNCodes ? names[code] : "unknown";
  }

  struct RefitConfig
  {
    bool available = false;
    bool use_joint = false;
    bool seed_joint_from_stage1 = true;
    double joint_floor_adc = 0.0;
    int joint_min_entries = 0;
    int joint_max_mip = 1;
    double joint_hi_fraction = 0.0;
    double joint_lo_fraction = 0.0;
    bool joint_background = true;
    double gauss_sigma_fraction = 0.0;
    double peak_search_low = 0.0;
    double peak_search_high = 0.0;
    double peak_smooth_half_width = 0.0;
    double peak_min_significance = 0.0;
  };

  struct RefitResult
  {
    int code = kRefitNoConfig;
    double predicted = -1.0;
    double peak = -1.0;
    double significance = 0.0;
    int joint_code = -1;
    double mode = -1.0;
    double chi2ndf = -1.0;
  };

  constexpr int kStatusGood = 0;
  constexpr int kStatusBoundary = 1;
  constexpr int kStatusFallback = 7;

  struct Channel
  {
    int channel = -1;
    int arm = 0;
    int sector = 0;
    int tile = 0;
    int status = -1;
    double peak_pos = 0.0;
    double peak_mode = -1.0;
    double chi2_ndf = -1.0;
    int direct_status = -1;
    double direct_mode = -1.0;
    bool has_peak_window = false;
    double T = 0.0;
    double T_err = -1.0;
    bool tail_ok = false;
    double mpv_final = 0.0;
    bool is_fitted = false;
    bool is_dead = false;
    bool is_rescued = false;
    bool is_refitted = false;
    bool is_uncalibrated = false;
    RefitResult refit;
  };

  struct RingLines
  {
    std::vector<SEpdRingLine> peak;
  };

  struct Outcome
  {
    std::vector<Channel> channels;
    RingLines lines;
    int n_min = kNMin;
    bool degraded = false;
    int n_eligible = 0;
    double chi2_threshold = -1.0;
    int n_tail_ok = 0;
    int n_good = 0;
    int n_rescued = 0;
    int n_refitted = 0;
    int n_uncalibrated = 0;
    int uncalibrated_by_code[kRefitNCodes] = {0};
    int n_dead = 0;
    int dead_missing_in_tree = 0;
    int dead_run_degraded = 0;
    int dead_no_tail = 0;
    int dead_pred_below_min = 0;
    int dead_ring_invalid = 0;
    int dead_rescue_disabled = 0;
    int fitted_status0 = 0;
    int fitted_status1 = 0;
    int fitted_status7 = 0;
  };

  inline bool is_good_only(int status)
  {
    return status == kStatusGood;
  }

  inline bool is_conditional(int status)
  {
    return status == kStatusBoundary || status == kStatusFallback;
  }

  inline bool line_out_of_bounds(const SEpdRingLine &l)
  {
    return l.a <= kSanityAMin || std::fabs(l.a) > kSanityAMaxAbs || l.b <= kSanityBMin || l.b > kSanityBMax;
  }

  inline bool in_peak_window_range(double peak)
  {
    return peak >= kPeakPosLo && peak <= kPeakPosHi;
  }

  inline TH1 *channel_histogram(TFile *hists, const Channel &r)
  {
    return dynamic_cast<TH1 *>(hists->Get(Form("h_tile_arm%d_sec%d_tile%d", r.arm, r.sector, r.tile)));
  }

  inline bool tail_slope(TH1 *h, double peak_pos, int ich, double &T, double &T_err)
  {
    double lo = kFixedWindowLo;
    double hi = kFixedWindowHi;
    if (in_peak_window_range(peak_pos))
    {
      lo = kTailLoFactor * peak_pos;
      hi = std::min(kTailHiFactor * peak_pos, kTailHiCap);
    }
    if (lo >= hi)
    {
      return false;
    }
    const double nInRange = h->Integral(h->FindBin(lo), h->FindBin(hi));
    if (nInRange < kMinNInRange)
    {
      return false;
    }
    TF1 fexp(Form("fexp_%d", ich), "expo", lo, hi);
    TFitResultPtr res = h->Fit(&fexp, kTailFitOption, "", lo, hi);
    const int fit_status = res.Get() ? res->Status() : -1;
    const double slope = fexp.GetParameter(1);
    if (fit_status != 0 || slope >= 0.0)
    {
      return false;
    }
    T = -1.0 / slope;
    T_err = fexp.GetParError(1) / (slope * slope);
    return true;
  }

  inline void load_fit_results(TTree *tFit, std::vector<Channel> &channels)
  {
    int ch_fit = -1;
    int st_fit = -1;
    double peak_fit = 0.0;
    double mode_fit = -1.0;
    double chi2_fit = -1.0;
    tFit->SetBranchAddress("channel", &ch_fit);
    tFit->SetBranchAddress("chi2_ndf", &chi2_fit);
    tFit->SetBranchAddress("fit_status", &st_fit);
    tFit->SetBranchAddress("peak_position", &peak_fit);
    tFit->SetBranchAddress("peak_mode", &mode_fit);
    channels.assign(kNChannels, Channel{});
    for (Long64_t e = 0; e < tFit->GetEntries(); ++e)
    {
      tFit->GetEntry(e);
      if (ch_fit < 0 || ch_fit >= kNChannels)
      {
        continue;
      }
      Channel &r = channels[ch_fit];
      r.channel = ch_fit;
      r.arm = ch_fit / 372;
      r.sector = (ch_fit % 372) / 31;
      r.tile = (ch_fit % 372) % 31;
      r.status = st_fit;
      r.peak_pos = peak_fit;
      r.peak_mode = mode_fit;
      r.chi2_ndf = chi2_fit;
    }
    tFit->ResetBranchAddresses();
  }

  inline RefitConfig read_refit_config(TFile *f)
  {
    RefitConfig c;
    TTree *t = f ? dynamic_cast<TTree *>(f->Get("fit_config")) : nullptr;
    if (!t || t->GetEntries() != 1)
    {
      return c;
    }
    int use_joint = 0;
    int seed_joint_from_stage1 = 1;
    int joint_background = 1;
    t->SetBranchAddress("use_joint", &use_joint);
    t->SetBranchAddress("seed_joint_from_stage1", &seed_joint_from_stage1);
    t->SetBranchAddress("joint_floor_adc", &c.joint_floor_adc);
    t->SetBranchAddress("joint_min_entries", &c.joint_min_entries);
    t->SetBranchAddress("joint_max_mip", &c.joint_max_mip);
    t->SetBranchAddress("joint_hi_fraction", &c.joint_hi_fraction);
    t->SetBranchAddress("joint_lo_fraction", &c.joint_lo_fraction);
    t->SetBranchAddress("joint_background", &joint_background);
    t->SetBranchAddress("gauss_sigma_fraction", &c.gauss_sigma_fraction);
    t->SetBranchAddress("peak_search_low", &c.peak_search_low);
    t->SetBranchAddress("peak_search_high", &c.peak_search_high);
    t->SetBranchAddress("peak_smooth_half_width", &c.peak_smooth_half_width);
    t->SetBranchAddress("peak_min_significance", &c.peak_min_significance);
    c.available = t->GetEntry(0) > 0;
    t->ResetBranchAddresses();
    c.use_joint = use_joint != 0;
    c.seed_joint_from_stage1 = seed_joint_from_stage1 != 0;
    c.joint_background = joint_background != 0;
    return c;
  }

  inline double predicted_peak(TH1 *h, const SEpdRingLine &line, int ich)
  {
    double p = kRefitStartPeak;
    for (int iteration = 0; iteration < kRefitMaxIterations; ++iteration)
    {
      double T = 0.0;
      double T_err = 0.0;
      if (!in_peak_window_range(p) || !tail_slope(h, p, ich, T, T_err))
      {
        return -1.0;
      }
      const double next = line.a * T + line.b;
      if (std::fabs(next - p) < kRefitConvergenceADC)
      {
        return in_peak_window_range(next) ? next : -1.0;
      }
      p = next;
    }
    return -1.0;
  }

  inline RefitResult seeded_refit(TH1 *h, const SEpdRingLine *line, int ich, const RefitConfig &cfg, double chi2Threshold)
  {
    RefitResult rr;
    if (!h || !cfg.available || !cfg.use_joint || cfg.seed_joint_from_stage1)
    {
      rr.code = kRefitNoConfig;
      return rr;
    }
    if (!line)
    {
      rr.code = kRefitRingInvalid;
      return rr;
    }
    rr.predicted = predicted_peak(h, *line, ich);
    if (rr.predicted < 0.0)
    {
      rr.code = kRefitNoPrediction;
      return rr;
    }
    const double windowLo = std::max(cfg.peak_search_low, kRefitWindowLoFactor * rr.predicted);
    const double windowHi = std::min(cfg.peak_search_high, kRefitWindowHiFactor * rr.predicted);
    const SEpdPeakCandidate candidate = sepd_valley_rise_peak(h, windowLo, windowHi, cfg.peak_smooth_half_width);
    rr.peak = candidate.position;
    rr.significance = candidate.significance;
    if (candidate.position < 0.0 || candidate.significance < kRefitMinSignificance)
    {
      rr.code = kRefitNoPeak;
      return rr;
    }
    SEpdJointFitOptions options;
    options.floorADC = cfg.joint_floor_adc;
    options.minEntries = cfg.joint_min_entries;
    options.maxMip = cfg.joint_max_mip;
    options.hiFraction = cfg.joint_hi_fraction;
    options.loFraction = cfg.joint_lo_fraction;
    options.background = cfg.joint_background;
    const double sigmaGuess = std::min(std::max(candidate.width / 2.4, 5.0), 50.0);
    const double mpvGuess = candidate.position + 0.22278 * sigmaGuess;
    const SEpdJointFitResult joint = sepd_joint_fit(h, mpvGuess, sigmaGuess, cfg.gauss_sigma_fraction * mpvGuess, candidate.position, options);
    rr.joint_code = joint.code;
    if (!joint.ok)
    {
      rr.code = kRefitJointFailed;
      return rr;
    }
    rr.mode = joint.mode;
    rr.chi2ndf = joint.chi2ndf;
    if (!(rr.mode >= windowLo && rr.mode <= windowHi))
    {
      rr.code = kRefitModeOutsideWindow;
      return rr;
    }
    if (!(chi2Threshold > 0.0) || !(rr.chi2ndf < chi2Threshold))
    {
      rr.code = kRefitChi2AboveThreshold;
      return rr;
    }
    rr.code = kRefitOk;
    return rr;
  }

  inline bool is_anchor(const Channel &r)
  {
    return r.channel >= 0 && r.has_peak_window && r.tail_ok && is_good_only(r.status) && r.is_fitted;
  }

  inline int count_anchors(const std::vector<Channel> &channels)
  {
    return static_cast<int>(std::count_if(channels.begin(), channels.end(), is_anchor));
  }

  inline RingLines fit_ring_lines(const std::vector<Channel> &channels, int excluded = -1)
  {
    std::vector<int> anchorCh;
    std::vector<double> xT;
    std::vector<double> yMPV;
    for (const Channel &r : channels)
    {
      if (r.channel == excluded || !is_anchor(r))
      {
        continue;
      }
      anchorCh.push_back(r.channel);
      xT.push_back(r.T);
      yMPV.push_back(r.peak_mode);
    }
    RingLines lines;
    lines.peak = sepd_fit_ring_lines(anchorCh, xT, yMPV);
    return lines;
  }

  inline const SEpdRingLine *line_for(const RingLines &lines, const Channel &r)
  {
    const std::vector<SEpdRingLine> &set = lines.peak;
    const int ring = sepd_ring_of_channel(r.channel);
    if (ring < 0 || ring >= static_cast<int>(set.size()) || !set[ring].valid)
    {
      return nullptr;
    }
    return &set[ring];
  }

  inline bool predict(const RingLines &lines, const Channel &r, double &pred)
  {
    const SEpdRingLine *line = line_for(lines, r);
    if (!line)
    {
      return false;
    }
    pred = line->a * r.T + line->b;
    return true;
  }

  inline double anchor_chi2_threshold(const std::vector<Channel> &channels)
  {
    std::vector<double> chi2;
    for (const Channel &r : channels)
    {
      if (is_anchor(r) && std::isfinite(r.chi2_ndf) && r.chi2_ndf > 0.0)
      {
        chi2.push_back(r.chi2_ndf);
      }
    }
    return chi2.empty() ? -1.0 : sepd_quantile(chi2, kRefitChi2Quantile);
  }

  inline void mark_dead(Outcome &o, Channel &r, int &reason)
  {
    r.is_dead = true;
    r.mpv_final = kDeadSentinel;
    ++o.n_dead;
    ++reason;
  }

  inline Outcome decide(TTree *tFit, TFile *hists, double directPeakTolerance, const RefitConfig &refitConfig,
                        int nMin = kNMin, bool rescue = true)
  {
    Outcome o;
    o.n_min = nMin;
    load_fit_results(tFit, o.channels);

    for (int ich = 0; ich < kNChannels; ++ich)
    {
      Channel &r = o.channels[ich];
      if (r.channel < 0)
      {
        continue;
      }
      TH1 *h = channel_histogram(hists, r);
      if (!h)
      {
        continue;
      }
      if (is_conditional(r.status))
      {
        sepd_direct_peak::FFResult dp = sepd_direct_peak::ff_extract(h, sepd_direct_peak::kFloorADC);
        r.direct_status = dp.status;
        r.direct_mode = dp.mode;
        delete dp.bg;
      }
      r.has_peak_window = in_peak_window_range(r.peak_pos);
      r.tail_ok = tail_slope(h, r.peak_pos, ich, r.T, r.T_err);
      o.n_tail_ok += r.tail_ok ? 1 : 0;
    }

    for (Channel &r : o.channels)
    {
      if (r.channel < 0)
      {
        continue;
      }
      if (is_good_only(r.status) && r.peak_mode > 0.0)
      {
        r.is_fitted = true;
        ++o.fitted_status0;
      }
      else if (is_conditional(r.status) && r.peak_mode > 0.0 && r.direct_status == 0 && r.direct_mode > 0.0 &&
               std::fabs(r.peak_mode / r.direct_mode - 1.0) < directPeakTolerance)
      {
        r.is_fitted = true;
        ++(r.status == kStatusBoundary ? o.fitted_status1 : o.fitted_status7);
      }
    }

    o.n_eligible = count_anchors(o.channels);
    o.degraded = o.n_eligible < o.n_min;
    if (!o.degraded)
    {
      o.lines = fit_ring_lines(o.channels);
      o.chi2_threshold = anchor_chi2_threshold(o.channels);
    }

    for (Channel &r : o.channels)
    {
      if (r.channel < 0)
      {
        mark_dead(o, r, o.dead_missing_in_tree);
        continue;
      }
      if (r.is_fitted)
      {
        r.mpv_final = r.peak_mode;
        ++o.n_good;
        continue;
      }
      if (!rescue)
      {
        mark_dead(o, r, o.dead_rescue_disabled);
        continue;
      }
      if (o.degraded)
      {
        mark_dead(o, r, o.dead_run_degraded);
        continue;
      }
      if (!r.has_peak_window)
      {
        r.refit = seeded_refit(channel_histogram(hists, r), line_for(o.lines, r), r.channel, refitConfig, o.chi2_threshold);
        if (r.refit.code == kRefitOk)
        {
          r.mpv_final = r.refit.mode;
          r.is_rescued = true;
          r.is_refitted = true;
          ++o.n_rescued;
          ++o.n_refitted;
          continue;
        }
        r.is_uncalibrated = true;
        ++o.uncalibrated_by_code[r.refit.code];
        mark_dead(o, r, o.n_uncalibrated);
        continue;
      }
      if (!r.tail_ok)
      {
        mark_dead(o, r, o.dead_no_tail);
        continue;
      }
      double pred = 0.0;
      if (!predict(o.lines, r, pred))
      {
        mark_dead(o, r, o.dead_ring_invalid);
        continue;
      }
      if (pred < kMpvMin)
      {
        mark_dead(o, r, o.dead_pred_below_min);
        continue;
      }
      r.mpv_final = pred;
      r.is_rescued = true;
      ++o.n_rescued;
    }
    return o;
  }

  inline void write_ring_lines(std::ostream &mf, const char *key, const std::vector<SEpdRingLine> &lines)
  {
    mf << key << ":\n";
    for (const SEpdRingLine &l : lines)
    {
      mf << "  - ring: " << l.ring << "\n";
      mf << "    n: " << l.n << "\n";
      mf << "    valid: " << (l.valid ? "true" : "false") << "\n";
      mf << "    a: " << l.a << "\n";
      mf << "    b: " << l.b << "\n";
      mf << "    loo_q68: " << l.loo_q68 << "\n";
      mf << "    loo_q95: " << l.loo_q95 << "\n";
    }
  }

  inline void write_manifest(std::ostream &mf, const Outcome &o, int run, double directPeakTolerance,
                             const RefitConfig &refitConfig,
                             const std::vector<std::pair<std::string, std::string>> &provenance,
                             const std::string &nmipFile, const std::string &badFile)
  {
    mf << "run: " << run << "\n";
    mf << "status: " << (o.degraded ? "RUN_DEGRADED" : "RUN_OK") << "\n";
    if (o.degraded)
    {
      mf << "reason: insufficient_anchors\n";
    }
    mf << "goods: " << o.n_good << "\n";
    mf << "rescued: " << o.n_rescued << "\n";
    mf << "dead: " << o.n_dead << "\n";
    mf << "anchors: " << o.n_eligible << "\n";
    mf << "n_min: " << o.n_min << "\n";
    mf << "rescued_breakdown:\n";
    mf << "  extrapolated: " << o.n_rescued - o.n_refitted << "\n";
    mf << "  refitted: " << o.n_refitted << "\n";
    mf << "uncalibrated: " << o.n_uncalibrated << "\n";
    mf << "uncalibrated_breakdown:\n";
    for (int code = 1; code < kRefitNCodes; ++code)
    {
      mf << "  " << refit_code_name(code) << ": " << o.uncalibrated_by_code[code] << "\n";
    }
    mf << "tail_ok: " << o.n_tail_ok << "\n";
    mf << "tail_fit_option: " << kTailFitOption << "\n";
    mf << "min_n_in_range: " << kMinNInRange << "\n";
    mf << "refit:\n";
    mf << "  fit_config_available: " << (refitConfig.available ? "true" : "false") << "\n";
    mf << "  joint_max_mip: " << refitConfig.joint_max_mip << "\n";
    mf << "  joint_lo_fraction: " << refitConfig.joint_lo_fraction << "\n";
    mf << "  joint_hi_fraction: " << refitConfig.joint_hi_fraction << "\n";
    mf << "  joint_background: " << (refitConfig.joint_background ? "true" : "false") << "\n";
    mf << "  min_significance: " << kRefitMinSignificance << "\n";
    mf << "  window_factors: [" << kRefitWindowLoFactor << ", " << kRefitWindowHiFactor << "]\n";
    mf << "  chi2_quantile: " << kRefitChi2Quantile << "\n";
    mf << "  chi2_threshold: " << o.chi2_threshold << "\n";
    mf << "dead_breakdown:\n";
    mf << "  run_degraded: " << o.dead_run_degraded << "\n";
    mf << "  no_tail: " << o.dead_no_tail << "\n";
    mf << "  pred_below_min: " << o.dead_pred_below_min << "\n";
    mf << "  ring_invalid: " << o.dead_ring_invalid << "\n";
    mf << "  missing_in_tree: " << o.dead_missing_in_tree << "\n";
    mf << "  rescue_disabled: " << o.dead_rescue_disabled << "\n";
    mf << "fitted_by_status:\n";
    mf << "  status0: " << o.fitted_status0 << "\n";
    mf << "  status1: " << o.fitted_status1 << "\n";
    mf << "  status7: " << o.fitted_status7 << "\n";
    mf << "direct_peak_tolerance: " << directPeakTolerance << "\n";
    write_ring_lines(mf, "rings", o.lines.peak);
    mf << "rescued_channels:\n";
    for (const Channel &r : o.channels)
    {
      if (r.is_rescued)
      {
        mf << "  - {channel: " << r.channel << ", ring: " << sepd_ring_of_channel(r.channel)
           << ", method: " << (r.is_refitted ? "refitted" : "extrapolated") << ", value: " << r.mpv_final << "}\n";
      }
    }
    mf << "uncalibrated_channels:\n";
    for (const Channel &r : o.channels)
    {
      if (r.is_uncalibrated)
      {
        mf << "  - {channel: " << r.channel << ", ring: " << sepd_ring_of_channel(r.channel)
           << ", reason: " << refit_code_name(r.refit.code) << ", predicted: " << r.refit.predicted
           << ", peak: " << r.refit.peak << ", significance: " << r.refit.significance
           << ", joint_code: " << r.refit.joint_code << ", mode: " << r.refit.mode
           << ", chi2ndf: " << r.refit.chi2ndf << "}\n";
      }
    }
    mf << "provenance:\n";
    for (const auto &kv : provenance)
    {
      mf << "  " << kv.first << ": \"" << kv.second << "\"\n";
    }
    mf << "artifacts:\n";
    mf << "  - domain: SEPD_NMIP_CALIB\n";
    mf << "    file: " << nmipFile << "\n";
    mf << "    start_run: " << run << "\n";
    mf << "  - domain: SEPD_BAD_CHANNELS\n";
    mf << "    file: " << badFile << "\n";
    mf << "    start_run: " << run << "\n";
  }
}

#endif
