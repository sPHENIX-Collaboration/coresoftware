#include "SEpdMipEventSelect.h"

#include <centrality/CentralityInfo.h>

#include <ffarawobjects/Gl1Packet.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>

#include <mbd/MbdOut.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/getClass.h>

#include <TDirectory.h>
#include <TH1D.h>

#include <cmath>
#include <iostream>
#include <sstream>

SEpdMipEventSelect::SEpdMipEventSelect(const std::string &name)
  : SubsysReco(name)
{
}

SEpdMipEventSelect::~SEpdMipEventSelect()
{
  delete hNev;
  delete hCent;
  delete hCentCheck;
}

int SEpdMipEventSelect::Init(PHCompositeNode * /*topNode*/)
{
  delete hNev;
  delete hCent;
  delete hCentCheck;
  hNev = new TH1D("hNev", "events;0 read, 1 trigger, 2 centrality, 3 MBD t0, 4 vertex (selected);events", 5, 0, 5);
  hNev->SetDirectory(nullptr);
  hCent = new TH1D("hCent", "selected events;centile (%);events", 101, -0.5, 100.5);
  hCent->SetDirectory(nullptr);
  hCentCheck = new TH1D("hCentCheck", "centrality checks (should be empty);0 centile off the 0.01 grid", 1, 0, 1);
  hCentCheck->SetDirectory(nullptr);
  std::cout << Name() << ": " << Description() << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

int SEpdMipEventSelect::process_event(PHCompositeNode *topNode)
{
  const int fail = Fun4AllReturnCodes::ABORTEVENT;
  m_icent = -1;
  hNev->Fill(0);

  if (m_triggerMask != 0)
  {
    Gl1Packet *gl1 = findNode::getClass<Gl1Packet>(topNode, 14001);
    if (!gl1)
    {
      gl1 = findNode::getClass<Gl1Packet>(topNode, "GL1Packet");
    }
    if (!gl1)
    {
      if (m_warnGl1++ < 3)
      {
        std::cout << Name() << ": no GL1 packet, event rejected" << std::endl;
      }
      return fail;
    }
    if ((gl1->getScaledVector() & m_triggerMask) == 0)
    {
      return fail;
    }
  }
  hNev->Fill(1);

  CentralityInfo *cent = findNode::getClass<CentralityInfo>(topNode, "CentralityInfo");
  if (cent && cent->has_centile(CentralityInfo::PROP::mbd_NS))
  {
    const float c = cent->get_centile(CentralityInfo::PROP::mbd_NS);
    if (std::isfinite(c))
    {
      m_icent = static_cast<int>(std::lround(100.0 * static_cast<double>(c)));
      if (std::abs(100.0 * static_cast<double>(c) - m_icent) > 1e-3)
      {
        hCentCheck->Fill(0);
      }
    }
  }
  if (m_useCentrality && (m_icent < m_centLo || m_icent > m_centHi))
  {
    return fail;  // also when there is no centrality (m_icent = -1)
  }
  hNev->Fill(2);

  if (m_mbdT0Cut >= 0)
  {
    MbdOut *mbd = findNode::getClass<MbdOut>(topNode, "MbdOut");
    if (!mbd || !(std::abs(mbd->get_t0()) <= m_mbdT0Cut))
    {
      return fail;
    }
  }
  hNev->Fill(3);

  if (m_vertexZCut >= 0)
  {
    GlobalVertexMap *vmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
    if (!vmap || vmap->empty() || !vmap->begin()->second)
    {
      return fail;
    }
    if (!(std::abs(vmap->begin()->second->get_z()) <= m_vertexZCut))
    {
      return fail;
    }
  }
  hNev->Fill(4);
  hCent->Fill(m_icent);
  return Fun4AllReturnCodes::EVENT_OK;
}

int SEpdMipEventSelect::End(PHCompositeNode * /*topNode*/)
{
  std::cout << Name() << ": read " << hNev->GetBinContent(1) << ", trigger " << hNev->GetBinContent(2)
            << ", centrality " << hNev->GetBinContent(3) << ", MBD t0 " << hNev->GetBinContent(4)
            << ", vertex (selected) " << hNev->GetBinContent(5) << "; centiles off grid "
            << hCentCheck->GetBinContent(1) << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

void SEpdMipEventSelect::WriteHistograms(TDirectory *dir) const
{
  if (!dir)
  {
    return;
  }
  dir->cd();
  hNev->Write();
  hCent->Write();
  hCentCheck->Write();
}

std::string SEpdMipEventSelect::Description() const
{
  std::ostringstream s;
  s << "trigger mask 0x" << std::hex << m_triggerMask << std::dec;
  if (m_useCentrality)
  {
    s << ", centrality " << m_centLo << "-" << m_centHi << "%";
  }
  else
  {
    s << ", no centrality cut";
  }
  s << ", |MBD t0| <= " << m_mbdT0Cut << " ns, |z| <= " << m_vertexZCut << " cm";
  return s.str();
}
