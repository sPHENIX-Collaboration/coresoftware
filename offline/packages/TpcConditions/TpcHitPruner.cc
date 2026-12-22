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
  if (layer < 7 || layer > 54) return 0;
  return layer < 23 ? 94 : (layer < 39 ? 128 : 192);
}

uint64_t TpcHitPruner::ChannelKey(TrkrDefs::hitsetkey key, unsigned int pad)
{
  return (static_cast<uint64_t>(key) << 16) | pad;
}

int TpcHitPruner::Init(PHCompositeNode * /*topNode*/)
{
  using namespace Fun4AllReturnCodes;
  if (!m_saveOccupancy) return EVENT_OK;
  auto *hm = QAHistManagerDef::getHistoManager();
  if (!hm) return ABORTRUN;
  const auto prefix = "h_" + Name() + "_";
  for (int s = 0; s < 2; ++s)
    for (int sec = 0; sec < 12; ++sec)
    {
      const auto suffix = "_side" + std::to_string(s) + "_sector" + std::to_string(sec);
      for (auto *h : {&m_before, &m_after})
      {
        const auto name = prefix + (h == &m_before ? "Before" : "After") + suffix;
        auto *hist = new TH2D(name.c_str(), (name + ";Sector-local pad;Layer").c_str(), 192, -0.5, 191.5, 48, 6.5, 54.5);
        hist->SetDirectory(nullptr);
        (*h)[s][sec] = hm->makeHisto(hist);
        if (!(*h)[s][sec]) return ABORTRUN;
      }
    }
  auto *metadata = new TH1D((prefix + "Metadata").c_str(), "Pruner metadata", 4, 0.5, 4.5);
  metadata->SetDirectory(nullptr);
  m_metadata = hm->makeHisto(metadata);
  m_mapPath = hm->makeHisto(new TNamed((prefix + "DeadMapPath").c_str(), ""));
  if (!m_metadata || !m_mapPath) return ABORTRUN;
  const char *labels[] = {"RunNumber", "RunSegment", "Events", "RemovedHits"};
  for (int i = 0; i < 4; ++i) m_metadata->GetXaxis()->SetBinLabel(i+1, labels[i]);
  return EVENT_OK;
}

int TpcHitPruner::InitRun(PHCompositeNode *topNode)
{
  using namespace Fun4AllReturnCodes;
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
  if (m_payload.empty())
    {
      std::cerr << Name()
		<< ": CDB returned no TPC dead channel map"
		<< std::endl;
      return ABORTRUN;
    }
  m_masks.clear();
  m_events = m_removed = 0;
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
  const int count = cdb.GetSingleIntValue("TotalDeadChannels");
  if (count < 0 || static_cast<size_t>(count) != cdb.GetIntMapSize() ||
      static_cast<size_t>(count) != cdb.GetUInt64MapSize())
  {
    std::cerr << Name() << ": inconsistent payload row count" << std::endl;
    return ABORTRUN;
  }
  std::map<uint64_t, Mask> seen;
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
    const auto key = ChannelKey(TpcDefs::genHitSetKey(layer, sector, side), pad);
    if (!seen[bco].insert(key).second)
    {
      std::cerr << Name() << ": duplicate channel in row " << i << std::endl;
      return ABORTRUN;
    }
    m_masks[bco].insert(key);
  }
  if (m_masks.empty()) m_masks[0];
  if (m_saveOccupancy)
  {
    m_metadata->SetBinContent(1, m_run);
    m_metadata->SetBinContent(2, m_segment);
    m_mapPath->SetTitle(m_payload.c_str());
  }
  m_initializedRun = true;
  m_failed = false;
  std::cout << Name() << ": " << (m_IsSimulation ? "simulation" : "real data") << ", " << count << " rows from " << m_payload << std::endl;
  return EVENT_OK;
}

bool TpcHitPruner::FillOccupancy(TrkrHitSetContainer &hits, Histograms &histograms)
{
  const auto sets = hits.getHitSets(TrkrDefs::TrkrId::tpcId);
  for (auto it = sets.first; it != sets.second; ++it)
  {
    const int side = TpcDefs::getSide(it->first), sector = TpcDefs::getSectorId(it->first);
    const int layer = TrkrDefs::getLayer(it->first), n = PadsPerSector(layer);
    auto *set = dynamic_cast<TrkrHitSetv1 *>(it->second);
    if (!set || side >= 2 || sector >= 12 || !n)
    {
      std::cerr << Name() << ": unsupported hitset type or address " << it->first << std::endl;
      return false;
    }
    const auto range = set->getHits();
    for (auto hit = range.first; hit != range.second; ++hit)
    {
      const int local = static_cast<int>(TpcDefs::getPad(hit->first)) - sector*n;
      // Never silently discard a numbering discrepancy or fill an unused bin.
      if (local < 0 || local >= n)
      {
        std::cerr << Name() << ": pad outside expected sector: side=" << side << " sector=" << sector << " layer=" << layer << " pad=" << TpcDefs::getPad(hit->first) << std::endl;
        return false;
      }
      if (m_saveOccupancy) histograms[side][sector]->Fill(local, layer);
    }
  }
  return true;
}

int TpcHitPruner::process_event(PHCompositeNode *topNode)
{
  using namespace Fun4AllReturnCodes;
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
      if (!gl1) gl1 = findNode::getClass<Gl1Packet>(topNode, "GL1Packet");
      if (!gl1)
      {
        std::cerr << Name() << ": missing GL1 for timed mask" << std::endl;
        m_failed = true;
        return ABORTRUN;
      }
      const auto bucket = (gl1->getBCO() >> BcoShift) << BcoShift;
      selected = m_masks.find(bucket);
      if (selected == m_masks.end()) selected = m_masks.find(0);
    }
  }
  if (selected != m_masks.end()) mask = &selected->second;
  if (!hits || !mask || !FillOccupancy(*hits, m_before))
  {
    std::cerr << Name() << ": missing hits/mask or invalid BEFORE occupancy" << std::endl;
    m_failed = true;
    return ABORTRUN;
  }
  const auto sets = hits->getHitSets(TrkrDefs::TrkrId::tpcId);
  for (auto it = sets.first; it != sets.second; ++it)
  {
    auto *set = static_cast<TrkrHitSetv1 *>(it->second); // checked above
    std::vector<TrkrDefs::hitkey> remove;
    const auto range = set->getHits();
    for (auto hit = range.first; hit != range.second; ++hit)
      if (mask->count(ChannelKey(it->first, TpcDefs::getPad(hit->first)))) remove.push_back(hit->first);
    for (auto key : remove) set->removeHit(key);
    m_removed += remove.size();
  }
  if (m_saveOccupancy && !FillOccupancy(*hits, m_after))
  {
    m_failed = true;
    return ABORTRUN;
  }
  ++m_events;
  return EVENT_OK;
}

int TpcHitPruner::End(PHCompositeNode * /*topNode*/)
{
  using namespace Fun4AllReturnCodes;
  if (m_failed) return ABORTRUN;
  if (m_saveOccupancy && m_metadata)
  {
    m_metadata->SetBinContent(3, m_events);
    m_metadata->SetBinContent(4, m_removed);
  }
  std::cout << Name() << ": " << m_events << " events, " << m_removed << " hits removed" << std::endl;
  return EVENT_OK;
}
