#include "TpcHitPruner.h"

#include <cdbobjects/CDBTTree.h>
#include <ffarawobjects/Gl1Packet.h>
#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllHistoManager.h>
#include <qautils/QAHistManagerDef.h>
#include <phool/getClass.h>
#include <phool/recoConsts.h>
#include <trackbase/TpcDefs.h>
#include <trackbase/TrkrHitSetContainer.h>
#include <trackbase/TrkrHitSetv1.h>

#include <TFile.h>
#include <TH2D.h>
#include <TNamed.h>
#include <TH1D.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <iterator>
#include <limits>
#include <memory>
#include <vector>

#include <ffamodules/CDBInterface.h>

namespace
{
  // Provisional convention for future time-dependent payloads.
  constexpr unsigned int BcoShift = 29;
  constexpr float WtfThreshold = 0.2F;
}

TpcHitPruner::TpcHitPruner(const std::string &name) : SubsysReco(name) {}
TpcHitPruner::~TpcHitPruner() = default;

void TpcHitPruner::DetermineSimulationMode(PHCompositeNode * /*topNode*/)
{
  // Temporary stub pending the standard sPHENIX simulation flag.
  m_IsSimulation = false;
}

std::string TpcHitPruner::ResolveMapFilename(int /*run*/)
{
  // for testing purposes only.  --TKH 12/21/2026
  // return "/sphenix/user/hemmick/DeadAnalysis/CDB_Files/tpc_dead_channels_" + std::to_string(run) + ".root";
  return CDBInterface::instance()->getUrl("TPC_DEADCHANNELMAP");
}

int TpcHitPruner::PadsPerSector(int layer)
{
  if (layer < 7 || layer > 54) { return 0;
}
  if (layer < 23)
  {
    return 94;
  }
  if (layer < 39)
  {
    return 128;
  }
  return 192;
}

int TpcHitPruner::CreateOccupancyHistograms()
{
  using Fun4AllReturnCodes::ABORTRUN;
  using Fun4AllReturnCodes::EVENT_OK;
  auto *hm = QAHistManagerDef::getHistoManager();
  if (!hm) { return ABORTRUN;
}
  const auto prefix = "h_" + Name() + "_";
  for (int s = 0; s < 2; ++s) {
    for (int sec = 0; sec < 12; ++sec)
    {
      const auto suffix = "_side" + std::to_string(s) + "_sector" + std::to_string(sec);
      for (auto *h : {&m_before, &m_after})
      {
        auto name = prefix;
        name += (h == &m_before ? "Before" : "After");
        name += suffix;
        auto *hist = new TH2D(name.c_str(), (name + ";Sector-local pad;Layer").c_str(), 192, -0.5, 191.5, 48, 6.5, 54.5);
        hist->SetDirectory(nullptr);
        (*h)[s][sec] = hm->makeHisto(hist);
        if (!(*h)[s][sec]) { return ABORTRUN;
}
      }
    }
}
  auto *metadata = new TH1D((prefix + "Metadata").c_str(), "Pruner metadata", 5, 0.5, 5.5);
  metadata->SetDirectory(nullptr);
  m_metadata = hm->makeHisto(metadata);
  m_mapPath = hm->makeHisto(new TNamed((prefix + "DeadMapPath").c_str(), ""));
  if (!m_metadata || !m_mapPath) { return ABORTRUN;
}
  const char *labels[] = {"RunNumber", "RunSegment", "Events", "RemovedHits", "EventsWithoutCalibration"};
  for (int i = 0; i < 5; ++i) { m_metadata->GetXaxis()->SetBinLabel(i+1, labels[i]);
}
  return EVENT_OK;
}

int TpcHitPruner::InitRun(PHCompositeNode *topNode)
{
  using Fun4AllReturnCodes::ABORTRUN;
  using Fun4AllReturnCodes::EVENT_OK;
  m_failed = true;
  if (m_initializedRun)
  {
    std::cerr << Name() << ": multiple InitRun calls in one job are not supported" << std::endl;
    return ABORTRUN;
  }
  auto *rc = recoConsts::instance();
  m_run = rc->get_IntFlag("RUNNUMBER");
  m_segment = rc->get_IntFlag("RUNSEGMENT", 0);
  DetermineSimulationMode(topNode);
  m_payload = ResolveMapFilename(m_run);
  m_masks.clear();
  m_events = m_removed = 0;
  int count = 0;
  if (m_payload.empty())
  {
    std::cerr << Name() << ": WARNING: no TPC dead channel calibration for run "
              << m_run << "; continuing with an empty mask and mandatory occupancy QA"
              << std::endl;
    m_saveOccupancy = true;
  }
  else
  {
    // Check the file before CDBTTree, which can terminate on missing input.
    {
      std::unique_ptr<TFile> file(TFile::Open(m_payload.c_str(), "READ"));
      if (!file || file->IsZombie() || !file->Get<TTree>("Single"))
      {
        std::cerr << Name() << ": invalid payload " << m_payload << std::endl;
        return ABORTRUN;
      }
    }
    CDBTTree cdb(m_payload);
    cdb.LoadCalibrations();
    count = cdb.GetSingleIntValue("TotalDeadChannels");
    if (count < 0 || static_cast<size_t>(count) != cdb.GetIntMapSize() ||
        static_cast<size_t>(count) != cdb.GetUInt64MapSize())
    {
      std::cerr << Name() << ": inconsistent payload row count" << std::endl;
      return ABORTRUN;
    }
    for (int i = 0; i < count; ++i)
    {
      const int side = cdb.GetIntValue(i, "side");
      const int sector = cdb.GetIntValue(i, "sector");
      const int layer = cdb.GetIntValue(i, "layer");
      const int pad = cdb.GetIntValue(i, "pad");
      const int reason = cdb.GetIntValue(i, "reason");
      const float epsilon = cdb.GetFloatValue(i, "epsilon");
      const uint64_t bco = cdb.GetUInt64Value(i, "bco");
      const int n = PadsPerSector(layer);
      if (side < 0 || side >= 2 || sector < 0 || sector >= 12 || !n ||
          pad < sector*n || pad >= (sector+1)*n ||
          (reason != 0 && reason != 1 && reason != 2 && reason != 4) ||
          (reason == 0 && (!std::isfinite(epsilon) || epsilon > WtfThreshold)) ||
          bco == std::numeric_limits<uint64_t>::max() || ((bco >> BcoShift) << BcoShift) != bco)
      {
        std::cerr << Name() << ": invalid payload row " << i << std::endl;
        return ABORTRUN;
      }
      const auto key = TpcDefs::genHitSetKey(layer, sector, side);
      m_masks[bco][key].push_back(static_cast<unsigned int>(pad));
    }
    // Sort once per run, and reject duplicate channels within each BCO mask.
    for (auto &bucket : m_masks) {
      for (auto &entry : bucket.second)
      {
        auto &pads = entry.second;
        std::sort(pads.begin(), pads.end());
        if (std::adjacent_find(pads.begin(), pads.end()) != pads.end())
        {
          std::cerr << Name() << ": duplicate channel in payload, BCO="
                    << bucket.first << " hitset=" << entry.first << std::endl;
          return ABORTRUN;
        }
      }
}
  }
  if (m_masks.empty()) { m_masks[0];
}
  if (m_saveOccupancy)
  {
    if (CreateOccupancyHistograms() != EVENT_OK) { return ABORTRUN;
}
    m_metadata->SetBinContent(1, m_run);
    m_metadata->SetBinContent(2, m_segment);
    m_mapPath->SetTitle(m_payload.c_str());
  }
  m_initializedRun = true;
  m_failed = false;
  std::cout << Name() << ": " << (m_IsSimulation ? "simulation" : "real data") << ", " << count << " rows from " << m_payload << std::endl;
  return EVENT_OK;
}

int TpcHitPruner::process_event(PHCompositeNode *topNode)
{
  using Fun4AllReturnCodes::ABORTRUN;
  using Fun4AllReturnCodes::EVENT_OK;
  auto *hits = findNode::getClass<TrkrHitSetContainer>(topNode, "TRKR_HITSET");
  const Mask *mask = nullptr;
  auto selected = m_masks.find(0);
  if (m_masks.size() != 1 || selected == m_masks.end())
  {
    if (m_IsSimulation)
    {
      auto first = m_masks.upper_bound(0);
      std::uniform_int_distribution<size_t> pick(0, std::distance(first, m_masks.end())-1);
      selected = std::next(first, pick(m_rng));
    }
    else
    {
      auto *gl1 = findNode::getClass<Gl1Packet>(topNode, "GL1RAWHIT");
      if (!gl1) { gl1 = findNode::getClass<Gl1Packet>(topNode, "GL1Packet");
}
      if (!gl1)
      {
        std::cerr << Name() << ": missing GL1 for timed mask" << std::endl;
        m_failed = true;
        return ABORTRUN;
      }
      const auto bucket = (gl1->getBCO() >> BcoShift) << BcoShift;
      selected = m_masks.find(bucket);
      if (selected == m_masks.end()) { selected = m_masks.find(0);
}
    }
  }
  if (selected != m_masks.end()) { mask = &selected->second;
}
  if (!hits || !mask)
  {
    std::cerr << Name() << ": missing hits or mask" << std::endl;
    m_failed = true;
    return ABORTRUN;
  }
  const auto sets = hits->getHitSets(TrkrDefs::TrkrId::tpcId);
  auto deadSet = mask->begin();
  const std::vector<unsigned int> emptyPads;
  // Reuse the deletion buffer across hitsets within this event.
  std::vector<TrkrDefs::hitkey> remove;
  for (auto it = sets.first; it != sets.second; ++it)
  {
    const int side = TpcDefs::getSide(it->first);
    const int sector = TpcDefs::getSectorId(it->first);
    const int layer = TrkrDefs::getLayer(it->first);
    const int n = PadsPerSector(layer);
    auto *set = dynamic_cast<TrkrHitSetv1 *>(it->second);
    if (!set || side >= 2 || sector >= 12 || !n)
    {
      std::cerr << Name() << ": unsupported hitset type or address " << it->first << std::endl;
      m_failed = true;
      return ABORTRUN;
    }
    while (deadSet != mask->end() && deadSet->first < it->first) { ++deadSet;
}
    const auto &pads = (deadSet != mask->end() && deadSet->first == it->first)
                           ? deadSet->second : emptyPads;
    auto deadPad = pads.begin();
    auto *before = m_saveOccupancy ? m_before[side][sector] : nullptr;
    auto *after = m_saveOccupancy ? m_after[side][sector] : nullptr;
    const int offset = sector*n;
    unsigned int previousPad = std::numeric_limits<unsigned int>::max();
    int local = 0;
    bool bad = false;
    remove.clear();
    const auto range = set->getHits();
    for (auto hit = range.first; hit != range.second; ++hit)
    {
      const unsigned int pad = TpcDefs::getPad(hit->first);
      // Ordered hitkeys group all time bins of a pad together.
      if (pad != previousPad)
      {
        local = static_cast<int>(pad) - offset;
        if (local < 0 || local >= n)
        {
          std::cerr << Name() << ": pad outside expected sector: side=" << side
                    << " sector=" << sector << " layer=" << layer << " pad=" << pad << std::endl;
          m_failed = true;
          return ABORTRUN;
        }
        while (deadPad != pads.end() && *deadPad < pad) { ++deadPad;
}
        bad = deadPad != pads.end() && *deadPad == pad;
        previousPad = pad;
      }
      if (before) { before->Fill(local, layer);
}
      if (bad) { remove.push_back(hit->first);
      } else if (after) { after->Fill(local, layer);
}
    }
    // Erase only after traversal: getHits() exposes const iterators.
    for (auto key : remove) { set->removeHit(key);
}
    m_removed += remove.size();
  }
  ++m_events;
  return EVENT_OK;
}

int TpcHitPruner::End(PHCompositeNode * /*topNode*/)
{
  using Fun4AllReturnCodes::ABORTRUN;
  using Fun4AllReturnCodes::EVENT_OK;
  if (m_failed) { return ABORTRUN;
}
  if (m_saveOccupancy && m_metadata)
  {
    m_metadata->SetBinContent(3, m_events);
    m_metadata->SetBinContent(4, m_removed);
    m_metadata->SetBinContent(5, m_payload.empty() ? m_events : 0);
  }
  std::cout << Name() << ": " << m_events << " events, " << m_removed << " hits removed" << std::endl;
  return EVENT_OK;
}
