/*****************/
/* Cameron Dean  */
/*   LANL 2020   */
/* cdean@bnl.gov */
/*****************/
/*
 * Class to append reconstructed events to node tree
 */

// Ideas taken from PHRaveVertexing

#include "KFParticle_DST.h"

#include "KFParticle_Container.h"
#include "KFParticle_util.h"

#include <trackbase_historic/SvtxTrack.h>     // for SvtxTrack
#include <trackbase_historic/SvtxTrackMap.h>  // for SvtxTrackMap, SvtxTr...
#include <trackbase_historic/SvtxTrackMap_v2.h>
#include <trackbase_historic/SvtxTrack_v4.h>
#include <trackbase_historic/SvtxTrack_v5.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNode.h>  // for PHNode
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>  // for PHObject
#include <phool/getClass.h>
#include <phool/phool.h>  // for PHWHERE

#include <KFParticle.h>  // for KFParticle

#include <cstdlib>   // for exit, size_t, abs
#include <iostream>  // for operator<<, endl
#include <map>       // for map, map<>::mapped_type
#include <memory>
#include <utility>  // for pair

namespace
{
  // Base name for the DST nodes. Cant have forward slashes in DST or else you make a subdirectory on save!!!
  std::string dstBaseName(const std::string &containerName)
  {
    return KFParticle_util::replaceAll(containerName.empty() ? "reconstructedParticles" : containerName, KFParticle_util::nameReplacements);
  }

  // The two output nodes
  std::string dstTrackNodeName(const std::string &containerName) { return dstBaseName(containerName) + "_SvtxTrackMap"; }
  std::string dstParticleNodeName(const std::string &containerName) { return dstBaseName(containerName) + "_KFParticle_Container"; }
}  // namespace

int KFParticle_DST::createParticleNode(PHCompositeNode *topNode)
{
  if (!m_config.writeTrackContainer && !m_config.writeParticleContainer)
  {
    std::cout << "You have asked to put your selection on the node tree but disabled both the SvtxTrackMap and KFParticle_Container\n";
    std::cout << "Check your options" << std::endl;
    return Fun4AllReturnCodes::DONOTREGISTERSUBSYSTEM;
  }

  PHNodeIterator iter(topNode);

  PHCompositeNode *lowerNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!lowerNode)
  {
    lowerNode = new PHCompositeNode("DST");
    topNode->addNode(lowerNode);
    std::cout << "DST node added" << std::endl;
  }

  const std::string trackNodeName = dstTrackNodeName(m_config.containerName);
  const std::string particleNodeName = dstParticleNodeName(m_config.containerName);

  if (m_config.writeTrackContainer)
  {
    m_recoTrackMap = new SvtxTrackMap_v2();
    PHIODataNode<PHObject> *trackNode = new PHIODataNode<PHObject>(m_recoTrackMap, trackNodeName, "PHObject");
    lowerNode->addNode(trackNode);
    std::cout << trackNodeName << " node added" << std::endl;
  }

  if (m_config.writeParticleContainer)
  {
    m_recoParticleMap = new KFParticle_Container();
    PHIODataNode<PHObject> *particleNode = new PHIODataNode<PHObject>(m_recoParticleMap, particleNodeName, "PHObject");
    lowerNode->addNode(particleNode);
    std::cout << particleNodeName << " node added" << std::endl;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

void KFParticle_DST::fillParticleNode(PHCompositeNode *topNode, KFParticle &motherParticle,
                                      KFParticle &PV,
                                      const std::vector<KFParticle> &daughters,
                                      const std::vector<KFParticle> &intermediates)
{
  if (m_config.writeTrackContainer)
  {
    fillParticleNode_Track(topNode, motherParticle, daughters, intermediates);
  }
  if (m_config.writeParticleContainer)
  {
    fillParticleNode_Particle(topNode, motherParticle, PV, daughters, intermediates);
  }
}

void KFParticle_DST::fillParticleNode_Track(PHCompositeNode *topNode, KFParticle &motherParticle,
                                            const std::vector<KFParticle> &daughters,
                                            const std::vector<KFParticle> &intermediates)
{
  // Make keys for daughters, mothers and intermediates
  unsigned int daughterCounter = 0;
  unsigned int resonanceCounter = UINT_MAX;

  const std::string trackNodeName = dstTrackNodeName(m_config.containerName);

  m_recoTrackMap = findNode::getClass<SvtxTrackMap>(topNode, trackNodeName);
  if (!m_recoTrackMap)
  {
    std::cout << PHWHERE << "[WARNING] - can't find " << trackNodeName << ", no tracks saved" << std::endl;
    return;
  }

  // Insert track under the first free key, starting at key.
  // Key is left one step past the key that was used.
  auto insertAtFreeKey = [&](SvtxTrack *track, unsigned int &key, int count)
  {
    SvtxTrack *inserted = nullptr;
    while (!inserted)
    {
      if (!m_recoTrackMap->get(key))
      {
        inserted = m_recoTrackMap->insertWithKey(track, key);
      }
      key += count;
    }
  };

  SvtxTrackMap *originalTrackMap = KFParticle_util::getNode<SvtxTrackMap>(topNode, m_config.trackMapNode);
  const SvtxTrack *inputTrack = originalTrackMap->empty() ? nullptr : originalTrackMap->begin()->second;  // sets the track version
  insertAtFreeKey(buildSvtxTrack(motherParticle, inputTrack).get(), resonanceCounter, -1);

  if (m_config.hasIntermediates)
  {
    for (const auto &intermediate : intermediates)
    {
      insertAtFreeKey(buildSvtxTrack(intermediate, inputTrack).get(), resonanceCounter, -1);
    }
  }

  for (const auto &daughter : daughters)
  {
    if (originalTrackMap->empty())
    {
      std::cout << PHWHERE << "[WARNING] - " << m_config.trackMapNode.name << " is empty, output tracks have no cluster information" << std::endl;
      insertAtFreeKey(buildSvtxTrack(daughter, inputTrack).get(), daughterCounter, 1);
    }
    else
    {
      SvtxTrack *originalTrack = KFParticle_util::getTrack(daughter.Id(), originalTrackMap);
      if (originalTrack && !m_recoTrackMap->get(daughter.Id()))
      {
        m_recoTrackMap->insertWithKey(originalTrack, daughter.Id());
      }
    }
  }
}

void KFParticle_DST::fillParticleNode_Particle(PHCompositeNode *topNode, KFParticle &motherParticle,
                                               KFParticle &PV,
                                               std::vector<KFParticle> daughters,
                                               std::vector<KFParticle> intermediates)
{
  const std::string particleNodeName = dstParticleNodeName(m_config.containerName);

  m_recoParticleMap = findNode::getClass<KFParticle_Container>(topNode, particleNodeName);

  motherParticle.SetProductionVertex(PV);
  motherParticle.TransportToDecayVertex();

  if (m_config.hasIntermediates)
  {
    for (auto &intermediate : intermediates)
    {
      intermediate.SetProductionVertex(motherParticle);
      intermediate.TransportToDecayVertex();
    }
  }

  for (auto &daughter : daughters)
  {
    bool didntSetTrackToIntermediate = true;
    for (auto &intermediate : intermediates)
    {
      const std::vector<int> &daughterIDs = intermediate.DaughterIds();
      for (const auto &id : daughterIDs)
      {
        if (daughter.Id() == id)
        {
          didntSetTrackToIntermediate = false;
          daughter.SetProductionVertex(intermediate);
        }
      }
    }

    if (didntSetTrackToIntermediate)
    {
      daughter.SetProductionVertex(motherParticle);
    }

    m_recoParticleMap->insert(&daughter);
  }

  if (m_config.hasIntermediates)
  {
    for (auto &intermediate : intermediates)
    {
      intermediate.TransportToProductionVertex();
      m_recoParticleMap->insert(&intermediate);
    }
  }

  motherParticle.TransportToProductionVertex();
  m_recoParticleMap->insert(&motherParticle);
}

std::unique_ptr<SvtxTrack> KFParticle_DST::buildSvtxTrack(const KFParticle &particle, const SvtxTrack *inputTrack)
{
  // v5 when the input tracks are v5, otherwise v4 (also when there are no input tracks)
  std::unique_ptr<SvtxTrack> track;
  if (dynamic_cast<const SvtxTrack_v5 *>(inputTrack))
  {
    track = std::make_unique<SvtxTrack_v5>();
  }
  else
  {
    track = std::make_unique<SvtxTrack_v4>();
  }

  track->set_id(std::abs(particle.GetPDG()));
  track->set_charge((int) particle.GetQ());
  track->set_chisq(particle.GetChi2());
  track->set_ndf(particle.GetNDF());

  track->set_x(particle.GetX());
  track->set_y(particle.GetY());
  track->set_z(particle.GetZ());

  track->set_px(particle.GetPx());
  track->set_py(particle.GetPy());
  track->set_pz(particle.GetPz());

  for (int i = 0; i < 6; ++i)
  {
    for (int j = 0; j < 6; ++j)
    {
      track->set_error(i, j, particle.GetCovariance(i, j));
    }
  }

  return track;
}

void KFParticle_DST::printNode(PHCompositeNode *topNode)
{
  if (m_config.writeTrackContainer)
  {
    const std::string trackNodeName = dstTrackNodeName(m_config.containerName);
    std::cout << "----------------";
    std::cout << " KFParticle_DST: " << trackNodeName << " information ";
    std::cout << "----------------" << std::endl;
    SvtxTrackMap *trackmap = findNode::getClass<SvtxTrackMap>(topNode, trackNodeName);
    for (auto &iter : *trackmap)
    {
      SvtxTrack *track = iter.second;
      track->identify();
    }
    std::cout << "--------------------------------------------------------------------------------------------------" << std::endl;
  }

  if (m_config.writeParticleContainer)
  {
    const std::string particleNodeName = dstParticleNodeName(m_config.containerName);
    std::cout << "----------------";
    std::cout << " KFParticle_DST: " << particleNodeName << " information ";
    std::cout << "----------------" << std::endl;
    KFParticle_Container *particlemap = findNode::getClass<KFParticle_Container>(topNode, particleNodeName);
    for (auto &iter : *particlemap)
    {
      KFParticle *particle = iter.second;
      KFParticle_util::identify(*particle);
    }
    std::cout << "--------------------------------------------------------------------------------------------------" << std::endl;
  }
}
