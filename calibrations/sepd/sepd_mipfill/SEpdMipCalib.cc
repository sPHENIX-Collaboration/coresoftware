#include "SEpdMipCalib.h"
#include "SEpdMipEventSelect.h"

#include <epd/EPDDefs.h>

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoDefs.h>
#include <calobase/TowerInfov2.h>
#include <calobase/TowerInfov4.h>

#include <centrality/CentralityInfo.h>

#include <ffarawobjects/Gl1Packet.h>

#include <Event/Event.h>
#include <Event/packet.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>

#include <mbd/MbdOut.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TFile.h>
#include <TH1D.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TNamed.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <sstream>
#include <utility>
#include <vector>

SEpdMipCalib::SEpdMipCalib(const std::string &name)
  : SubsysReco(name)
{
}

SEpdMipCalib::~SEpdMipCalib()
{
  delete m_outputFile;
}

int SEpdMipCalib::Init(PHCompositeNode * /*topNode*/)
{
  std::cout << "SEpdMipCalib::Init - Creating histograms" << std::endl;

  m_outputFile = new TFile(m_outputFileName.c_str(), "RECREATE");
  if (!m_outputFile || m_outputFile->IsZombie())
  {
    std::cout << PHWHERE << "ERROR: Cannot create output file " << m_outputFileName << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  for (int ich = 0; ich < m_nChannels; ich++)
  {
    unsigned int key = TowerInfoDefs::encode_epd(ich);
    int arm = TowerInfoDefs::get_epd_arm(key);
    int sector = TowerInfoDefs::get_epd_sector(key);
    int tile = key & 0x1FU;

    std::stringstream name;
    std::stringstream title;
    name << "h_tile_arm" << arm << "_sec" << sector << "_tile" << tile;
    title << "MIP Spectrum Arm " << arm << " Sector " << sector << " Tile " << tile;

    h_tile_adc[ich] = new TH1F(name.str().c_str(), title.str().c_str(),
                               m_nBins, m_histMin, m_histMax);
    h_tile_adc[ich]->GetXaxis()->SetTitle("ADC");
    h_tile_adc[ich]->GetYaxis()->SetTitle("Counts");
  }

  h_mip_aggregate = new TH1F("h_mip_aggregate", "Aggregate MIP Spectrum (All Tiles)",
                             m_nBins, m_histMin, m_histMax);
  h_mip_aggregate->GetXaxis()->SetTitle("ADC");
  h_mip_aggregate->GetYaxis()->SetTitle("Counts");

  h_energy_vs_channel = new TH2F("h_energy_vs_channel", "Energy vs Channel",
                                 m_nChannels, 0, m_nChannels,
                                 200, 0, m_histMax);
  h_energy_vs_channel->GetXaxis()->SetTitle("Channel");
  h_energy_vs_channel->GetYaxis()->SetTitle("ADC");

  h_occupancy_map = new TH2F("h_occupancy_map", "sEPD Occupancy Map",
                             24, 0, 24,
                             31, 0, 31);
  h_occupancy_map->GetXaxis()->SetTitle("Sector (0-11 South, 12-23 North)");
  h_occupancy_map->GetYaxis()->SetTitle("Tile");

  h_vertex_z = new TH1F("h_vertex_z", "Vertex Z Distribution", 200, -50, 50);
  h_vertex_z->GetXaxis()->SetTitle("Vertex Z (cm)");
  h_vertex_z->GetYaxis()->SetTitle("Events");

  h_nhits_per_event = new TH1F("h_nhits_per_event", "Number of Hits per Event",
                               750, 0, 750);
  h_nhits_per_event->GetXaxis()->SetTitle("Number of Hits");
  h_nhits_per_event->GetYaxis()->SetTitle("Events");

  h_hits_north_vs_south = new TH2F("h_hits_north_vs_south", "Hits North vs South",
                                   400, 0, 400, 400, 0, 400);
  h_hits_north_vs_south->GetXaxis()->SetTitle("Hits North");
  h_hits_north_vs_south->GetYaxis()->SetTitle("Hits South");

  h_energy_vs_centrality = new TH2F("h_energy_vs_centrality", "sEPD Tower Energy vs Centrality (Selected Events)",
                                    100, 0, 1, 250, 0, 2500);
  h_energy_vs_centrality->GetXaxis()->SetTitle("Centrality (fraction)");
  h_energy_vs_centrality->GetYaxis()->SetTitle("Tower Energy (ADC)");

  h_energy_vs_centrality_all = new TH2F("h_energy_vs_centrality_all", "sEPD Tower Energy vs Centrality (All Events)",
                                        100, 0, 1, 250, 0, 2500);
  h_energy_vs_centrality_all->GetXaxis()->SetTitle("Centrality (fraction)");
  h_energy_vs_centrality_all->GetYaxis()->SetTitle("Tower Energy (ADC)");

  h_trigger_bits = new TH1F("h_trigger_bits", "Trigger Bit Occupancy (All Events)", 64, 0, 64);

  h_zs_accounting = new TH1D("h_zs_accounting", "Tower accounting;;towers", 4, 0, 4);
  h_zs_accounting->GetXaxis()->SetBinLabel(1, "seen");
  h_zs_accounting->GetXaxis()->SetBinLabel(2, "filled");
  h_zs_accounting->GetXaxis()->SetBinLabel(3, "rejected_isZS");
  h_zs_accounting->GetXaxis()->SetBinLabel(4, "rejected_isNotInstr");
  h_trigger_bits->GetXaxis()->SetTitle("Trigger Bit");
  h_trigger_bits->GetYaxis()->SetTitle("Events");

  return Fun4AllReturnCodes::EVENT_OK;
}

int SEpdMipCalib::InitRun(PHCompositeNode *topNode)
{
  std::cout << "SEpdMipCalib::InitRun - Getting node pointers" << std::endl;

  // input must be raw ADC towers (CaloTowerBuilder output), not calibrated towers
  m_towerContainer = findNode::getClass<TowerInfoContainer>(topNode, m_inputNodeName);
  if (!m_towerContainer)
  {
    std::cout << PHWHERE << "ERROR: Cannot find sEPD tower container " << m_inputNodeName << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // the isZS / isNotInstr rejection needs status bits: TowerInfov2 (and v3) or TowerInfov4,
  // e.g. CaloTowerBuilder with set_builder_type(CaloTowerDefs::kPRDFTowerv4)
  TowerInfo *first = m_towerContainer->get_tower_at_channel(0);
  if (!dynamic_cast<TowerInfov2 *>(first) && !dynamic_cast<TowerInfov4 *>(first))
  {
    std::cout << PHWHERE << "ERROR: " << m_inputNodeName << " has towers without status bits (zero-suppressed"
              << " towers cannot be rejected). Use a CaloTowerBuilder type that keeps them, e.g. kPRDFTowerv4" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_mbdOut = findNode::getClass<MbdOut>(topNode, "MbdOut");
  if (!m_mbdOut && m_requireMbdTiming)
  {
    std::cout << PHWHERE << "ERROR: MBD timing cut enabled but cannot find MbdOut node" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int SEpdMipCalib::process_event(PHCompositeNode *topNode)
{
  m_eventCounter++;

  if (m_eventCounter % 100 == 0)
  {
    std::cout << "Processed " << m_eventCounter << " events, " << m_passedEventCounter << " passed selection" << std::endl;
  }

  {
    uint64_t triggerVector = 0;
    if (GetTriggerVector(topNode, triggerVector))
    {
      if (m_eventCounter <= 10)
      {
        std::cout << "Event " << m_eventCounter << " trigger vector: 0x"
                  << std::hex << triggerVector << std::dec << std::endl;
        std::cout << "  Bits fired: ";
        bool anyBitFired = false;
        for (int bit = 0; bit < 64; bit++)
        {
          if (triggerVector & (1ULL << static_cast<unsigned int>(bit)))
          {
            std::cout << bit << " ";
            anyBitFired = true;
          }
        }
        if (!anyBitFired)
        {
          std::cout << "(none)";
        }
        std::cout << std::endl;
      }

      for (int bit = 0; bit < 64; bit++)
      {
        if (triggerVector & (1ULL << static_cast<unsigned int>(bit)))
        {
          h_trigger_bits->Fill(bit);
        }
      }
    }
    else if (m_eventCounter <= 10)
    {
      std::cout << "Event " << m_eventCounter << ": no trigger source (no Gl1Packet node, no packet 14001 on PRDF)" << std::endl;
    }
  }

  float centrality = -1.0;
  CentralityInfo *cent_node = findNode::getClass<CentralityInfo>(topNode, "CentralityInfo");
  if (cent_node && cent_node->has_centile(CentralityInfo::PROP::mbd_NS))
  {
    centrality = cent_node->get_centile(CentralityInfo::PROP::mbd_NS);
  }

  if (centrality >= 0)
  {
    unsigned int ntowers = m_towerContainer->size();
    for (unsigned int ich = 0; ich < ntowers && ich < m_nChannels; ich++)
    {
      TowerInfo *tower = m_towerContainer->get_tower_at_channel(ich);
      if (!tower)
      {
        continue;
      }

      float energy = tower->get_energy();
      if (energy < m_minEnergyCut || energy > m_maxEnergyCut)
      {
        continue;
      }

      h_energy_vs_centrality_all->Fill(centrality, energy);
    }
  }

  if (!PassEventSelection(topNode))
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }

  m_passedEventCounter++;

  if (m_eventCounter % 100 == 0)
  {
    std::cout << "Event " << m_eventCounter << ": CentralityInfo "
              << (cent_node ? "found" : "NOT FOUND")
              << ", centrality = " << centrality << std::endl;
  }

  int nhits = 0;
  int nhits_north = 0;
  int nhits_south = 0;

  unsigned int ntowers = m_towerContainer->size();
  for (unsigned int ich = 0; ich < ntowers && ich < m_nChannels; ich++)
  {
    TowerInfo *tower = m_towerContainer->get_tower_at_channel(ich);
    if (!tower)
    {
      continue;
    }

    m_towersSeen++;

    if (tower->get_isZS())
    {
      m_zsRejected++;
      continue;
    }
    if (tower->get_isNotInstr())
    {
      m_notInstrRejected++;
      continue;
    }

    float energy = tower->get_energy();

    if (energy < m_minEnergyCut || energy > m_maxEnergyCut)
    {
      continue;
    }

    m_towersFilled++;
    h_tile_adc[ich]->Fill(energy);
    h_mip_aggregate->Fill(energy);
    h_energy_vs_channel->Fill(ich, energy);

    if (centrality >= 0)
    {
      h_energy_vs_centrality->Fill(centrality, energy);
      static int nFills = 0;
      nFills++;
      if (nFills <= 10)
      {
        std::cout << "Filling h_energy_vs_centrality: cent=" << centrality
                  << ", energy=" << energy << " (fill #" << nFills << ")" << std::endl;
      }
    }

    unsigned int occ_key = TowerInfoDefs::encode_epd(ich);
    int arm = TowerInfoDefs::get_epd_arm(occ_key);
    int sector = TowerInfoDefs::get_epd_sector(occ_key);
    int tile = occ_key & 0x1FU;
    int sector_map = sector + (arm == 1 ? 12 : 0);
    h_occupancy_map->Fill(sector_map, tile);

    nhits++;
    if (arm == 0)
    {
      nhits_south++;
    }
    else
    {
      nhits_north++;
    }
  }

  h_nhits_per_event->Fill(nhits);
  h_hits_north_vs_south->Fill(nhits_north, nhits_south);

  return Fun4AllReturnCodes::EVENT_OK;
}

int SEpdMipCalib::End(PHCompositeNode * /*topNode*/)
{
  std::cout << "SEpdMipCalib::End - Writing histograms to " << m_outputFileName << std::endl;
  std::cout << "Processed " << m_eventCounter << " events, " << m_passedEventCounter << " passed selection" << std::endl;

  if (m_requireTrigger)
  {
    std::cout << "Trigger statistics:" << std::endl;
    std::cout << "  Trigger mask: 0x" << std::hex << m_triggerMask << std::dec
              << " (bits:";
    for (int b = 0; b < 64; ++b)
    {
      if (m_triggerMask & (1ULL << static_cast<unsigned int>(b)))
      {
        std::cout << " " << b;
      }
    }
    std::cout << ")" << std::endl;
    std::cout << "  Triggered events: " << m_triggeredEvents << std::endl;
    std::cout << "  Skipped (no trigger): " << m_skippedEvents << std::endl;
  }

  if (m_requireCentrality)
  {
    std::cout << "Centrality statistics:" << std::endl;
    std::cout << "  Range: " << m_centralityMin << "-" << m_centralityMax << "%" << std::endl;
    std::cout << "  Passed events: " << m_centralityPassedEvents << std::endl;
    std::cout << "  Failed events: " << m_centralityFailedEvents << std::endl;
  }

  if (m_requireMbdTiming)
  {
    std::cout << "MBD timing statistics:" << std::endl;
    std::cout << "  Cut: |t0| < " << m_mbdTimingCut << " ns" << std::endl;
    std::cout << "  Passed events: " << m_mbdTimingPassedEvents << std::endl;
    std::cout << "  Failed events: " << m_mbdTimingFailedEvents << std::endl;
  }

  if (m_requireVertex)
  {
    std::cout << "Vertex statistics:" << std::endl;
    std::cout << "  Cut: |z| < " << m_vertexZCut << " cm" << std::endl;
    std::cout << "  Passed events: " << m_vertexPassedEvents << std::endl;
    std::cout << "  Failed events: " << m_vertexFailedEvents << std::endl;
  }

  std::cout << "Tower accounting (node " << m_inputNodeName << "):" << std::endl;
  std::cout << "  seen:                " << m_towersSeen << std::endl;
  std::cout << "  filled:              " << m_towersFilled << std::endl;
  std::cout << "  rejected isZS:       " << m_zsRejected;
  if (m_towersSeen > 0)
  {
    std::cout << "  (" << (100.0 * (double) m_zsRejected / (double) m_towersSeen) << "%)";
  }
  std::cout << std::endl;
  std::cout << "  rejected isNotInstr: " << m_notInstrRejected << std::endl;
  if (m_towersSeen > 0 && m_zsRejected == 0)
  {
    std::cout << "  WARNING: no tower was rejected as zero-suppressed. On a real sEPD run this is"
              << " wrong -- check that " << m_inputNodeName << " is a CaloTowerBuilder output"
              << " (status bits are not propagated into TOWERINFO_CALIB_SEPD)." << std::endl;
  }

  if (m_outputFile)
  {
    m_outputFile->cd();

    if (h_zs_accounting)
    {
      h_zs_accounting->SetBinContent(1, (double) m_towersSeen);
      h_zs_accounting->SetBinContent(2, (double) m_towersFilled);
      h_zs_accounting->SetBinContent(3, (double) m_zsRejected);
      h_zs_accounting->SetBinContent(4, (double) m_notInstrRejected);
      h_zs_accounting->Write();
    }

    for (TH1F *h : h_tile_adc)
    {
      if (h)
      {
        h->Write();
      }
    }

    if (h_mip_aggregate)
    {
      h_mip_aggregate->Write();
    }
    if (h_energy_vs_channel)
    {
      h_energy_vs_channel->Write();
    }
    if (h_occupancy_map)
    {
      h_occupancy_map->Write();
    }

    if (h_energy_vs_centrality)
    {
      std::cout << "h_energy_vs_centrality statistics:" << std::endl;
      std::cout << "  Entries: " << h_energy_vs_centrality->GetEntries() << std::endl;
      std::cout << "  Integral: " << h_energy_vs_centrality->Integral() << std::endl;
      h_energy_vs_centrality->Write();
    }

    if (h_energy_vs_centrality_all)
    {
      std::cout << "h_energy_vs_centrality_all statistics:" << std::endl;
      std::cout << "  Entries: " << h_energy_vs_centrality_all->GetEntries() << std::endl;
      std::cout << "  Integral: " << h_energy_vs_centrality_all->Integral() << std::endl;
      h_energy_vs_centrality_all->Write();
    }

    if (h_vertex_z)
    {
      h_vertex_z->Write();
    }
    if (h_nhits_per_event)
    {
      h_nhits_per_event->Write();
    }
    if (h_hits_north_vs_south)
    {
      h_hits_north_vs_south->Write();
    }

    if (h_trigger_bits)
    {
      std::cout << "Trigger bit statistics (top 10 most common):" << std::endl;
      std::vector<std::pair<int, double>> bit_counts;
      for (int bit = 0; bit < 64; bit++)
      {
        double count = h_trigger_bits->GetBinContent(bit + 1);
        if (count > 0)
        {
          bit_counts.emplace_back(bit, count);
        }
      }
      std::sort(bit_counts.begin(), bit_counts.end(),
                [](const auto &a, const auto &b)
                { return a.second > b.second; });
      int printed = 0;
      for (const auto &bc : bit_counts)
      {
        if (printed >= 10)
        {
          break;
        }
        std::cout << "  Bit " << bc.first << ": " << bc.second << " events" << std::endl;
        printed++;
      }
      if (bit_counts.empty())
      {
        std::cout << "  (no trigger bits fired in any event)" << std::endl;
      }
      h_trigger_bits->Write();
    }

    if (m_eventSelect)
    {
      m_eventSelect->WriteHistograms(m_outputFile);
    }
    m_outputFile->cd();
    if (!m_info.empty())
    {
      TNamed("info", m_info.c_str()).Write();
    }
    m_outputFile->Close();
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

void SEpdMipCalib::SetTriggerSelection(int triggerBit)
{
  if (triggerBit >= 0 && triggerBit < 64)
  {
    m_requireTrigger = true;
    m_triggerBit = triggerBit;
    m_triggerMask = 1ULL << static_cast<unsigned int>(triggerBit);
    std::cout << "SEpdMipCalib: Trigger selection enabled for bit " << triggerBit << std::endl;
  }
  else
  {
    m_requireTrigger = false;
    std::cout << "SEpdMipCalib: Trigger selection disabled" << std::endl;
  }
}

void SEpdMipCalib::SetTriggerSelection(const std::vector<int> &triggerBits)
{
  if (triggerBits.empty())
  {
    m_requireTrigger = false;
    m_triggerBit = -1;
    m_triggerMask = 0;
    std::cout << "SEpdMipCalib: Trigger selection disabled" << std::endl;
    return;
  }

  m_requireTrigger = true;
  m_triggerMask = 0;
  std::cout << "SEpdMipCalib: Trigger selection enabled for bits:";
  for (int bit : triggerBits)
  {
    if (bit < 0 || bit >= 64)
    {
      std::cout << " [invalid:" << bit << "]";
      continue;
    }
    m_triggerMask |= (1ULL << static_cast<unsigned int>(bit));
    std::cout << " " << bit;
  }
  m_triggerBit = triggerBits.front();
  std::cout << "  (mask=0x" << std::hex << m_triggerMask << std::dec << ")" << std::endl;
}

void SEpdMipCalib::SetCentralityRange(float min, float max)
{
  m_centralityMin = min;
  m_centralityMax = max;
  std::cout << "SEpdMipCalib: Centrality range set to " << min << "-" << max << "%" << std::endl;
}

void SEpdMipCalib::SetRequireCentrality(bool require)
{
  m_requireCentrality = require;
  std::cout << "SEpdMipCalib: Centrality requirement " << (require ? "enabled" : "disabled") << std::endl;
}

void SEpdMipCalib::SetMbdTimingCut(float cut)
{
  m_requireMbdTiming = true;
  m_mbdTimingCut = cut;
  std::cout << "SEpdMipCalib: MBD timing cut enabled, |t0| < " << cut << " ns" << std::endl;
}

bool SEpdMipCalib::GetTriggerVector(PHCompositeNode *topNode, uint64_t &triggerVector)
{
  Gl1Packet *gl1packet = findNode::getClass<Gl1Packet>(topNode, 14001);
  if (!gl1packet)
  {
    gl1packet = findNode::getClass<Gl1Packet>(topNode, "GL1Packet");
  }
  if (gl1packet)
  {
    triggerVector = gl1packet->getScaledVector();
    return true;
  }

  Event *evt = findNode::getClass<Event>(topNode, "PRDF");
  if (!evt)
  {
    return false;
  }
  Packet *pkt = evt->getPacket(14001);
  if (!pkt)
  {
    return false;
  }
  triggerVector = static_cast<uint64_t>(pkt->lValue(0, "ScaledVector"));
  delete pkt;
  return true;
}

bool SEpdMipCalib::PassEventSelection(PHCompositeNode *topNode)
{
  if (m_requireTrigger)
  {
    uint64_t triggerVector = 0;
    if (!GetTriggerVector(topNode, triggerVector))
    {
      m_skippedEvents++;
      return false;
    }

    bool triggerPassed = (triggerVector & m_triggerMask) != 0;

    if (!triggerPassed)
    {
      m_skippedEvents++;
      return false;
    }

    m_triggeredEvents++;
  }

  if (m_requireCentrality)
  {
    CentralityInfo *cent_node = findNode::getClass<CentralityInfo>(topNode, "CentralityInfo");
    if (!cent_node)
    {
      m_centralityFailedEvents++;
      return false;
    }

    if (!cent_node->has_centile(CentralityInfo::PROP::mbd_NS))
    {
      m_centralityFailedEvents++;
      return false;
    }

    float centrality = cent_node->get_centile(CentralityInfo::PROP::mbd_NS);

    if (std::isnan(centrality) || std::isinf(centrality))
    {
      m_centralityFailedEvents++;
      return false;
    }

    // centile is stored as a fraction, k/100.F; the range is in percent. Compare as fractions:
    // 100 * (k/100.F) is not always exactly k in float (53 -> 52.999996), k/100.F is.
    if (centrality < m_centralityMin / 100.F || centrality > m_centralityMax / 100.F)
    {
      m_centralityFailedEvents++;
      return false;
    }

    m_centralityPassedEvents++;
  }

  if (m_requireMbdTiming)
  {
    if (!m_mbdOut)
    {
      m_mbdTimingFailedEvents++;
      return false;
    }

    // t0 is NaN when an MBD arm has no hit: written as !(<=) so NaN fails the cut
    float mbd_t0 = m_mbdOut->get_t0();
    if (!(std::abs(mbd_t0) <= m_mbdTimingCut))
    {
      m_mbdTimingFailedEvents++;
      return false;
    }

    m_mbdTimingPassedEvents++;
  }

  if (m_requireVertex)
  {
    GlobalVertexMap *vertexmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
    if (!vertexmap)
    {
      m_vertexFailedEvents++;
      return false;
    }

    if (vertexmap->empty())
    {
      m_vertexFailedEvents++;
      return false;
    }

    GlobalVertex *vtx = vertexmap->begin()->second;
    if (!vtx)
    {
      m_vertexFailedEvents++;
      return false;
    }

    float vz = vtx->get_z();
    h_vertex_z->Fill(vz);

    if (!(std::abs(vz) <= m_vertexZCut))  // NaN fails
    {
      m_vertexFailedEvents++;
      return false;
    }

    m_vertexPassedEvents++;
  }

  return true;
}
