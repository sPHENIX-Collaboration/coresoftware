#include "HijingCaloEtWeightReco.h"

#include "HijingCaloEtWeightInfov1.h"

#include <ffaobjects/EventHeader.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/getClass.h>

#include <TFile.h>
#include <TH1.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>

namespace
{
  const std::set<int> baryons{
      2212, 2112, 2224, 2214, 2114, 1114, 3122, 3222, 3212, 3112, 3224, 3214,
      3114, 3322, 3312, 3324, 3314, 3334, 4122, 4222, 4212, 4112, 4224, 4214,
      4114, 4232, 4312, 4324, 4314, 4332, 4334, 4412, 4422, 4414, 4424, 4432,
      4434, 4444, 5122, 5112, 5212, 5222, 5114, 5214, 5224, 5132, 5232, 5312,
      5322, 5314, 5324, 5332, 5334, 5142, 5242, 5412, 5422, 5414, 5424, 5342,
      5432, 5434, 5442, 5444, 5512, 5522, 5514, 5524, 5532, 5534, 5542, 5544,
      5554};

  constexpr double proton_mass = 0.938272;
  constexpr double eta_max = 1.1;
}  // namespace

HijingCaloEtWeightReco::HijingCaloEtWeightReco(const std::string &name)
  : SubsysReco(name)
{
}

HijingCaloEtWeightReco::~HijingCaloEtWeightReco() = default;

int HijingCaloEtWeightReco::InitRun(PHCompositeNode *topNode)
{
  std::unique_ptr<TFile> file(TFile::Open(m_weight_file.c_str(), "READ"));
  auto *hist = file && !file->IsZombie() ? file->Get<TH1>("h_truth_et_weight") : nullptr;
  if (!hist)
  {
    std::cout << Name() << ": no h_truth_et_weight in file \"" << m_weight_file << "\"" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  hist->SetDirectory(nullptr);
  m_hist.reset(hist);

  PHNodeIterator iter(topNode);
  auto *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cout << Name() << ": DST node missing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (!findNode::getClass<HijingCaloEtWeightInfo>(topNode, "HijingCaloEtWeightInfo"))
  {
    dstNode->addNode(new PHIODataNode<PHObject>(new HijingCaloEtWeightInfov1(), "HijingCaloEtWeightInfo", "PHObject"));
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int HijingCaloEtWeightReco::process_event(PHCompositeNode *topNode)
{
  auto *truthinfo = findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo");
  auto *info = findNode::getClass<HijingCaloEtWeightInfo>(topNode, "HijingCaloEtWeightInfo");
  auto *header = findNode::getClass<EventHeader>(topNode, "EventHeader");
  if (!truthinfo || !info || !header)
  {
    std::cout << Name() << ": G4TruthInfo, EventHeader or HijingCaloEtWeightInfo missing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  const int ncoll = header->get_intval("ncoll");
  if (ncoll < 0)
  {
    std::cout << Name() << ": no ncoll in EventHeader" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  const double et = get_hijing_truth_et(truthinfo);
  double weight = 1;
  if (ncoll == 0)
  {
    weight = 0;
  }
  else if (et > 0)
  {
    weight = m_hist->Interpolate(et);
  }
  info->set_truth_et(et);
  info->set_weight(weight);
  return Fun4AllReturnCodes::EVENT_OK;
}

double HijingCaloEtWeightReco::get_hijing_truth_et(PHG4TruthInfoContainer *truthinfo)
{
  double sum = 0;
  const auto range = truthinfo->GetPrimaryParticleRange();
  for (auto it = range.first; it != range.second; ++it)
  {
    const PHG4Particle *particle = it->second;
    // 0 = HIJING, others = embedded
    if (!particle || truthinfo->isEmbeded(particle->get_track_id()) != 0)
    {
      continue;
    }

    const int pid = particle->get_pid();
    const int abs_pid = std::abs(pid);
    if (abs_pid == 12 || abs_pid == 13 || abs_pid == 14 || abs_pid == 16)
    {
      continue;
    }

    const double pt = std::hypot(particle->get_px(), particle->get_py());
    const double pz = particle->get_pz();
    if (pt <= 0 || std::abs(std::asinh(pz / pt)) > eta_max)
    {
      continue;
    }

    double e = particle->get_e();
    if (baryons.contains(abs_pid))
    {
      // kinetic energy, plus 2 proton masses for antibaryons
      const double p2 = pt * pt + pz * pz;
      e -= std::sqrt(std::max(0., e * e - p2));
      if (pid < 0)
      {
        e += 2 * proton_mass;
      }
    }
    sum += e * pt / std::sqrt(pt * pt + pz * pz);
  }
  return sum;
}
