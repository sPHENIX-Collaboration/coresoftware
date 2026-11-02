#include "SEpdSlopeRescue.h"
#include "SEpdRescueCore.h"
#include "SEpdRingModel.h"

#include <fun4all/Fun4AllReturnCodes.h>

#include <cdbobjects/CDBTTree.h>

#include <TFile.h>
#include <TTree.h>

#include <cstdio>
#include <fstream>
#include <string>
#include <utility>
#include <vector>

namespace
{
unsigned int encode_epd_inline(int ich)
{
  constexpr unsigned int channels_per_sector = 31;
  constexpr unsigned int supersector = channels_per_sector * 12;
  unsigned int t = static_cast<unsigned int>(ich);
  unsigned int supersectornumber = t / supersector;
  unsigned int sector = (t % supersector) / channels_per_sector;
  unsigned int channel = (t % supersector) % channels_per_sector;
  return channel + (sector << 5U) + (supersectornumber << 9U);
}

std::string path_dirname(const std::string &p)
{
  auto pos = p.find_last_of('/');
  return (pos == std::string::npos) ? std::string() : p.substr(0, pos);
}

std::string path_basename(const std::string &p)
{
  auto pos = p.find_last_of('/');
  return (pos == std::string::npos) ? p : p.substr(pos + 1);
}
}

SEpdSlopeRescue::SEpdSlopeRescue(const std::string &name)
  : SubsysReco(name)
{
}

void SEpdSlopeRescue::SetProvenance(const std::string &key, const std::string &value)
{
  m_provenance.emplace_back(key, value);
}

int SEpdSlopeRescue::Init(PHCompositeNode * /*topNode*/)
{
  return Fun4AllReturnCodes::EVENT_OK;
}

int SEpdSlopeRescue::process_event(PHCompositeNode * /*topNode*/)
{
  return Fun4AllReturnCodes::EVENT_OK;
}

int SEpdSlopeRescue::End(PHCompositeNode * /*topNode*/)
{
  TFile *fFit = TFile::Open(m_fitterOutputPath.c_str());
  if (!fFit || fFit->IsZombie())
  {
    std::printf("[SEPD_CALIB] FATAL run=%d cannot open fitter output: %s\n",
                m_runNumber, m_fitterOutputPath.c_str());
    if (fFit) delete fFit;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  TTree *tFit = static_cast<TTree *>(fFit->Get("fit_results"));
  if (!tFit)
  {
    std::printf("[SEPD_CALIB] FATAL run=%d no 'fit_results' tree in %s\n",
                m_runNumber, m_fitterOutputPath.c_str());
    delete fFit;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  if (!tFit->GetBranch("peak_mode"))
  {
    std::printf("[SEPD_CALIB] FATAL run=%d no 'peak_mode' branch in %s\n",
                m_runNumber, m_fitterOutputPath.c_str());
    delete fFit;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  const sepd_rescue::RefitConfig refitConfig = sepd_rescue::read_refit_config(fFit);
  if (!refitConfig.available)
  {
    std::printf("[SEPD_CALIB] FATAL run=%d no 'fit_config' tree in %s\n",
                m_runNumber, m_fitterOutputPath.c_str());
    delete fFit;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  TFile *fHist = TFile::Open(m_mergedHistogramsPath.c_str());
  if (!fHist || fHist->IsZombie())
  {
    std::printf("[SEPD_CALIB] FATAL run=%d cannot open merged histograms: %s\n",
                m_runNumber, m_mergedHistogramsPath.c_str());
    if (fHist) delete fHist;
    delete fFit;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  const sepd_rescue::Outcome o = sepd_rescue::decide(tFit, fHist, m_directPeakTolerance, refitConfig, sepd_rescue::kNMin, m_rescue);

  const std::pair<const char *, const std::vector<SEpdRingLine> *> lineSets[1] = {{"peak_window", &o.lines.peak}};
  for (const auto &set : lineSets)
  {
    for (const SEpdRingLine &l : *set.second)
    {
      if (l.valid && sepd_rescue::line_out_of_bounds(l))
      {
        std::printf("[SEPD_CALIB] WARN run=%d lines=%s ring=%d line_oob a=%.4f b=%.4f\n",
                    m_runNumber, set.first, l.ring, l.a, l.b);
      }
    }
  }

  std::printf("[SEPD_CALIB] %s run=%d%s n_good=%d n_rescued=%d n_dead=%d anchors=%d n_min=%d tail_ok=%d "
              "refitted=%d uncalibrated=%d dead_run_degraded=%d dead_no_tail=%d dead_pred_below_min=%d dead_ring_invalid=%d "
              "dead_missing_tree=%d dead_rescue_disabled=%d fitted_status0=%d fitted_status1=%d fitted_status7=%d\n",
              o.degraded ? "RUN_DEGRADED" : "RUN_OK", m_runNumber, o.degraded ? " reason=insufficient_anchors" : "",
              o.n_good, o.n_rescued, o.n_dead, o.n_eligible, o.n_min, o.n_tail_ok,
              o.n_refitted, o.n_uncalibrated, o.dead_run_degraded, o.dead_no_tail, o.dead_pred_below_min, o.dead_ring_invalid,
              o.dead_missing_in_tree, o.dead_rescue_disabled, o.fitted_status0, o.fitted_status1, o.fitted_status7);
  for (const auto &set : lineSets)
  {
    for (const SEpdRingLine &l : *set.second)
    {
      std::printf("[SEPD_CALIB] RING run=%d lines=%s ring=%d n=%d valid=%d a=%.4f b=%.4f loo_q68=%.4f loo_q95=%.4f\n",
                  m_runNumber, set.first, l.ring, l.n, l.valid ? 1 : 0, l.a, l.b, l.loo_q68, l.loo_q95);
    }
  }

  CDBTTree *cdb_calib = new CDBTTree(m_nmipCalibOutputPath);
  for (int ich = 0; ich < sepd_rescue::kNChannels; ich++)
  {
    cdb_calib->SetFloatValue(ich, "sepd_calib", static_cast<float>(o.channels[ich].mpv_final));
  }
  cdb_calib->Commit();
  cdb_calib->WriteCDBTTree();
  delete cdb_calib;
  std::printf("[SEPD_CALIB] wrote %s\n", m_nmipCalibOutputPath.c_str());

  CDBTTree *cdb_bad = new CDBTTree(m_badChannelsOutputPath);
  int n_iso_no_calib = 0, n_iso_recovered = 0;
  for (int ich = 0; ich < sepd_rescue::kNChannels; ich++)
  {
    unsigned int key = encode_epd_inline(ich);
    int isNoCalib = o.channels[ich].is_dead ? 1 : 0;
    int isRecovered = o.channels[ich].is_rescued ? 1 : 0;
    cdb_bad->SetIntValue(static_cast<int>(key), "isNoCalib", isNoCalib);
    cdb_bad->SetIntValue(static_cast<int>(key), "isRecovered", isRecovered);
    if (isNoCalib) n_iso_no_calib++;
    if (isRecovered) n_iso_recovered++;
  }
  cdb_bad->Commit();
  cdb_bad->WriteCDBTTree();
  delete cdb_bad;
  std::printf("[SEPD_CALIB] wrote %s (isNoCalib=%d isRecovered=%d)\n",
              m_badChannelsOutputPath.c_str(), n_iso_no_calib, n_iso_recovered);

  std::string manifest_path = m_manifestOutputPath;
  if (manifest_path.empty())
  {
    std::string dir = path_dirname(m_nmipCalibOutputPath);
    char fname[128];
    std::snprintf(fname, sizeof(fname),
                  "slope_rescue_manifest_run%d.yaml", m_runNumber);
    manifest_path = dir.empty() ? std::string(fname) : dir + "/" + fname;
  }

  std::ofstream mf(manifest_path);
  if (!mf.good())
  {
    std::printf("[SEPD_CALIB] WARN run=%d cannot write manifest %s\n",
                m_runNumber, manifest_path.c_str());
  }
  else
  {
    mf << "# sEPD MIP calibration manifest\n";
    mf << "# Generated by SEpdSlopeRescue (libsepdmipcalib)\n";
    mf << "# Per-run sidecar; consumed by downstream CDB management.\n";
    sepd_rescue::write_manifest(mf, o, m_runNumber, m_directPeakTolerance, refitConfig, m_provenance,
                                path_basename(m_nmipCalibOutputPath), path_basename(m_badChannelsOutputPath));
    mf.close();
    std::printf("[SEPD_CALIB] wrote %s\n", manifest_path.c_str());
  }

  delete fHist;
  delete fFit;

  return Fun4AllReturnCodes::EVENT_OK;
}
