/*
 * This file is part of KFParticle package
 * Copyright ( C ) 2007-2019 FIAS Frankfurt Institute for Advanced Studies
 *               2007-2019 Goethe University of Frankfurt
 *               2007-2019 Ivan Kisel <I.Kisel@compeng.uni-frankfurt.de>
 *               2007-2019 Maksym Zyzak
 *
 * KFParticle is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * ( at your option ) any later version.
 *
 * KFParticle is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#include "KFParticle_sPHENIX.h"
#include "KFParticle_util.h"

#include <calobase/RawTowerGeomContainer.h>
#include <globalvertex/MbdVertex.h>
#include <globalvertex/MbdVertexMap.h>
#include <globalvertex/SvtxVertexMap.h>
#include <trackbase_historic/SvtxTrackMap.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <ffaobjects/EventHeader.h>
#include <ffarawobjects/Gl1Packet.h>
#include <phool/PHNodeIterator.h>
#include <phool/getClass.h>

#include <TEntryList.h>
#include <TFile.h>
#include <TLeaf.h>
#include <TTree.h>  // for getting the TTree from the file

#include <KFParticle.h>           // for KFParticle
#include <fun4all/Fun4AllBase.h>  // for Fun4AllBase::VERBOSITY...
#include <fun4all/SubsysReco.h>   // for SubsysReco

#include <ffamodules/CDBInterface.h>  // for accessing the field map file from the CDB
#include <cctype>                     // for toupper
#include <cmath>                      // for sqrt
#include <cstdlib>                    // for size_t, exit
#include <filesystem>
#include <iostream>  // for operator<<, endl, basi...
#include <map>       // for map
#include <string>
#include <vector>

class PHCompositeNode;

/// KFParticle constructor
KFParticle_sPHENIX::KFParticle_sPHENIX()
  : KFParticle_sPHENIX("KFPARTICLE")
{
}

KFParticle_sPHENIX::KFParticle_sPHENIX(const std::string &name)
  : SubsysReco(name)
  , KFParticle_nTuple(m_config)               // binds only; m_config is constructed before any of it is read
  , KFParticle_DST(m_config)                  // same
  , KFParticle_eventReconstruction(m_config)  // same
  , m_outfile(nullptr)
{
}

int KFParticle_sPHENIX::Init(PHCompositeNode *topNode)
{
  m_config.verbosity = Verbosity();
  m_config.qaTreePath = Name() + "/DecayTree";  // one directory per module so several KFParticle modules do not clash

  if (m_config.saveOutput && !m_config.lightweightNTupleToQA && Verbosity() >= VERBOSITY_SOME)
  {
    std::cout << "Output nTuple: " << m_config.outputName << std::endl;
  }

  if (m_config.decayDescriptor.empty())
  {
    std::cout << __FILE__ << " [ERROR] - no decay descriptor set (setDecayDescriptor)" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  int returnCode = parseDecayDescriptor();

  // Per-intermediate cuts: a list shorter than the number of intermediates is padded with values that don't cut
  if (m_config.hasIntermediates)
  {
    const auto nIntermediates = static_cast<size_t>(m_config.numIntermediateStates);
    auto padToIntermediates = [this, nIntermediates](auto &list, const auto &noCut, const std::string &name)
    {
      if (list.size() >= nIntermediates)
      {
        return;
      }
      if (Verbosity() > VERBOSITY_QUIET)
      {
        std::cout << __FILE__ << " [WARNING] - " << name << " has " << list.size() << " entries for " << nIntermediates
                  << " intermediate states; the others are not cut on" << std::endl;
      }
      list.resize(nIntermediates, noCut);
    };
    constexpr float lowest = std::numeric_limits<float>::lowest();
    constexpr float highest = std::numeric_limits<float>::max();
    padToIntermediates(m_config.intermediateMassRange, std::make_pair(lowest, highest), "setIntermediateMassRange");
    padToIntermediates(m_config.intermediateMinPt, lowest, "setIntermediateMinPT");
    padToIntermediates(m_config.intermediateMinDIRA, lowest, "setIntermediateMinDIRA");
    padToIntermediates(m_config.intermediateMinFDChi2, lowest, "setIntermediateMinFDchi2");
    padToIntermediates(m_config.intermediateMaxVertexVolume, highest, "setIntermediateMaxVertexVolume");
    padToIntermediates(m_config.intermediateMinPVDCA, lowest, "intermediate PV DCA minimum");
    padToIntermediates(m_config.intermediateMaxPVDCA, highest, "intermediate PV DCA maximum");
    padToIntermediates(m_config.intermediateMinPVDCAStdDev, lowest, "intermediate PV DCA StdDev minimum");
    padToIntermediates(m_config.intermediateMaxPVDCAStdDev, highest, "intermediate PV DCA StdDev maximum");
    padToIntermediates(m_config.intermediateMinPVDCAXY, lowest, "intermediate PV DCA XY minimum");
    padToIntermediates(m_config.intermediateMaxPVDCAXY, highest, "intermediate PV DCA XY maximum");
    padToIntermediates(m_config.intermediateMinPVDCAStdDevXY, lowest, "intermediate PV DCA StdDev XY minimum");
    padToIntermediates(m_config.intermediateMaxPVDCAStdDevXY, highest, "intermediate PV DCA StdDev XY maximum");
  }

  if (m_config.usePID && !init_dEdx_fits())
  {
    std::cout << __FILE__ << " [WARNING] - dE/dx fits could not be loaded, PID selection is OFF for this run" << std::endl;
    m_config.usePID = false;
  }

  if (m_forceMixedEvent && m_bunchCrossingMatchRequested)
  {
    std::cout << __FILE__ << " [WARNING] - forceMixedEvent and requireBunchCrossingMatch are both set; making a mixed-event sample (bunch-crossing match ignored)" << std::endl;
  }

  if (m_config.bunchCrossingMode == KFParticle_Config::BunchCrossingMode::Mixed && Verbosity() >= VERBOSITY_MORE)
  {
    std::cout << __FILE__ << " [INFO] - KFParticle: You have forced to make a mixed-event sample. This overwrites any request to match bunch-crossings between tracks and primary vertices" << std::endl;
  }

  // Output nodes only for a valid configuration: Fun4All does not register a module whose Init fails
  if (returnCode == Fun4AllReturnCodes::EVENT_OK && m_config.saveDST && createParticleNode(topNode) == Fun4AllReturnCodes::ABORTRUN)
  {
    return Fun4AllReturnCodes::ABORTRUN;
  }

  return returnCode;
}

int KFParticle_sPHENIX::InitRun(PHCompositeNode *topNode)
{
  assert(topNode);

  // The nodes the reconstruction reads every event; checked once here (KFParticle runs after the modules that make them)
  const KFParticle_util::EventNodes nodes = KFParticle_util::eventNodes(topNode, m_config);
  for (const auto &node : nodes.missing)
  {
    std::cout << __FILE__ << " [ERROR] - can't find " << node << std::endl;
  }
  if (!nodes.missing.empty())
  {
    return Fun4AllReturnCodes::ABORTRUN;
  }

  getField();

  // Nodes of the optional features: warned once here, the features fill defaults when they are missing
  PHNodeIterator nodeIter(topNode);
  auto warnIfMissing = [&nodeIter](const std::string &type, const KFParticle_Config::NodeName &node)
  {
    if (nodeIter.findFirst(node.name))
    {
      return;
    }
    std::string tried = node.name;
    for (const std::string &fallback : node.fallbacks)
    {
      if (fallback == node.name)
      {
        continue;
      }
      if (nodeIter.findFirst(fallback))
      {
        if (node.name != node.fallbacks.front())  // a custom name: say which node is read instead
        {
          std::cout << __FILE__ << " [WARNING] - can't find " << type << " node " << node.name << ", using " << fallback << std::endl;
        }
        return;
      }
      tried += " or " + fallback;
    }
    std::cout << __FILE__ << " [WARNING] - can't find " << type << " node " << tried << std::endl;
  };

  const bool nTuple = m_config.saveOutput;
  const bool dEdx = m_config.usePID || (nTuple && m_config.dEdxInfo);  // nodes read by KFParticle_util::get_dEdx; without them every track gets dE/dx -1
  const bool notQuiet = Verbosity() > VERBOSITY_QUIET;                 // for nodes absent in every simulation job (GL1 etc.)

  if (dEdx || (nTuple && m_config.detectorInfo))
  {
    warnIfMissing("TrkrClusterContainer", m_config.clusterMapNode);
    warnIfMissing("ActsGeometry", m_config.actsGeometryNode);
    warnIfMissing("TrackSeedContainer", m_config.tpcSeedNode);  // read for SvtxTrack_v5 tracks
  }
  if (dEdx)
  {
    warnIfMissing("PHG4TpcGeomContainer", m_config.tpcGeometryNode);
  }
  if (nTuple && m_config.truthMatching)
  {
    warnIfMissing("SvtxPHG4ParticleMap", m_config.truthParticleMapNode);
    warnIfMissing("PHG4TruthInfoContainer", m_config.truthInfoNode);
    warnIfMissing("PHHepMCGenEventMap", m_config.hepMCEventMapNode);
    if (m_config.constrainToPrimaryVertex && m_config.dontUseGlobalVertex)  // otherwise required, checked above
    {
      warnIfMissing("GlobalVertexMap", m_config.globalVertexMapNode);
    }
  }
  if (nTuple && m_config.caloInfo)
  {
    warnIfMissing("RawClusterContainer", m_config.emcalClusterNode);
    warnIfMissing("RawTowerGeomContainer", m_config.emcalGeometryNode);
    warnIfMissing("TowerInfoContainer", m_config.emcalTowerNode);
    warnIfMissing("RawClusterContainer", m_config.ihcalClusterNode);
    warnIfMissing("RawClusterContainer", m_config.ohcalClusterNode);
    warnIfMissing("RawTowerGeomContainer", m_config.ihcalGeometryNode);
    warnIfMissing("RawTowerGeomContainer", m_config.ohcalGeometryNode);
    warnIfMissing("TowerInfoContainer", m_config.ihcalTowerNode);
    warnIfMissing("TowerInfoContainer", m_config.ohcalTowerNode);

    // get_state() needs the exact radius of the projected track state: take it from the geometry the projection used,
    // unless set in the macro; with the node missing (warned above) the config default stays
    auto useGeometryRadius = [topNode](const KFParticle_Config::NodeName &node, bool userSet, float &radius)
    {
      if (userSet)
      {
        return;
      }
      if (const auto *geometry = KFParticle_util::getNode<RawTowerGeomContainer>(topNode, node))
      {
        radius = geometry->get_radius();
      }
    };
    useGeometryRadius(m_config.emcalGeometryNode, m_config.emcalRadiusUser, m_config.emcalRadius);
    useGeometryRadius(m_config.ihcalGeometryNode, m_config.ihcalRadiusUser, m_config.ihcalRadius);
    useGeometryRadius(m_config.ohcalGeometryNode, m_config.ohcalRadiusUser, m_config.ohcalRadius);
  }
  if (nTuple && (m_config.triggerInfo || notQuiet))  // the trigger branches need it; otherwise only the BCO
  {
    warnIfMissing("Gl1Packet", m_config.gl1Node);
  }
  if (nTuple && m_config.triggerInfo)
  {
    warnIfMissing("TriggerRunInfo", m_config.triggerRunInfoNode);
  }
  if (nTuple && notQuiet)  // run/event number and silicon-seed multiplicity; defaults if missing
  {
    warnIfMissing("EventHeader", m_config.eventHeaderNode);
    warnIfMissing("TrackSeedContainer", m_config.siliconSeedNode);
  }
  if (m_config.useCentrality)
  {
    warnIfMissing("CentralityInfo", m_config.centralityNode);
  }

  return 0;
}

int KFParticle_sPHENIX::process_event(PHCompositeNode *topNode)
{
  std::vector<KFParticle> mother;
  std::vector<KFParticle> vertex_kfparticle;
  std::vector<std::vector<KFParticle>> daughters;
  std::vector<std::vector<KFParticle>> intermediates;
  int nPVs;

  // Adding BCO Matching
  auto *evtHeader = KFParticle_util::getNode<EventHeader>(topNode, m_config.eventHeaderNode);
  auto *gl1packet = KFParticle_util::getNode<Gl1Packet>(topNode, m_config.gl1Node);

  if (evtHeader && gl1packet)
  {
    const int64_t run = evtHeader->get_RunNumber();
    const int64_t evn = evtHeader->get_EvtSequence();
    m_this_event_bco = static_cast<uint64_t>(gl1packet->lValue(0, "BCO"));

    if (Verbosity() >= VERBOSITY_A_LOT)
    {
      std::cout << "Event start | run: " << run << " event: " << evn << " this_event_bco: " << m_this_event_bco << std::endl;
    }

    if (run != m_prev_runNumber || evn != m_prev_eventNumber)
    {
      if (Verbosity() >= VERBOSITY_A_LOT)
      {
        std::cout << "New event detected" << std::endl;
        std::cout << "Previous event BCO: " << m_prev_event_bco << std::endl;
      }

      m_last_event_bco = (run == m_prev_runNumber) ? m_prev_event_bco : -1;
      m_prev_event_bco = m_this_event_bco;

      m_prev_runNumber = run;
      m_prev_eventNumber = evn;

      if (Verbosity() >= VERBOSITY_A_LOT)
      {
        std::cout << "Updated values | last_event_bco: " << m_last_event_bco
                  << " stored_prev_event_bco: " << m_prev_event_bco
                  << std::endl;
      }
    }
  }
  else
  {
    if (Verbosity() >= VERBOSITY_MORE)
    {
      std::cout << __FILE__ << " [WARNING] - EventHeader or GL1 packet not found" << std::endl;
    }
    m_this_event_bco = 0;
    m_last_event_bco = 0;
    m_prev_event_bco = 0;
    m_prev_runNumber = 0;
    m_prev_eventNumber = 0;
  }
  // End BCO matching here

  SvtxTrackMap *check_trackmap = KFParticle_util::getNode<SvtxTrackMap>(topNode, m_config.trackMapNode);

  if (!check_trackmap || check_trackmap->empty())
  {
    if (Verbosity() >= VERBOSITY_SOME)
    {
      std::cout << __FILE__ << " [WARNING] - KFParticle: Event skipped as there are no tracks" << std::endl;
    }
    return Fun4AllReturnCodes::EVENT_OK;
  }
  const int multiplicity = check_trackmap->size();

  if (!m_config.useFakePrimaryVertex)
  {
    const bool noVertices = m_config.useMbdVertex
                                ? KFParticle_util::getNode<MbdVertexMap>(topNode, m_config.mbdVertexMapNode)->empty()
                                : KFParticle_util::getNode<SvtxVertexMap>(topNode, m_config.vertexMapNode)->empty();
    if (noVertices)
    {
      if (Verbosity() >= VERBOSITY_SOME)
      {
        std::cout << __FILE__ << " [WARNING] - KFParticle: Event skipped as there are no vertices" << std::endl;
      }
      return Fun4AllReturnCodes::EVENT_OK;
    }
  }

  createDecay(topNode, mother, vertex_kfparticle, daughters, intermediates, nPVs);
  if (!m_config.hasIntermediates)
  {
    intermediates = daughters;
  }
  if (!m_config.constrainToPrimaryVertex)
  {
    vertex_kfparticle = mother;
  }

  for (unsigned int i = 0; i < mother.size(); ++i)
  {
    if (m_config.saveOutput && getCandidateCounter() == 0)
    {
      if (!m_config.lightweightNTupleToQA)
      {
        m_outfile = new TFile(m_config.outputName.c_str(), "RECREATE");
      }
      initializeBranches(topNode);
    }

    incrementCandidateCounter();

    if (m_config.saveOutput)
    {
      set_event_bcos(m_this_event_bco, m_last_event_bco);  // filling nTuple for BCO Matching
      fillBranch(topNode, mother[i], vertex_kfparticle[i], daughters[i], intermediates[i]);
    }
    if (m_config.saveDST)
    {
      fillParticleNode(topNode, mother[i], vertex_kfparticle[i], daughters[i], intermediates[i]);
    }

    if (Verbosity() >= VERBOSITY_SOME)
    {
      printParticles(mother[i], vertex_kfparticle[i], daughters[i], intermediates[i], nPVs, multiplicity);
    }
    if (Verbosity() >= VERBOSITY_MORE && m_config.saveDST)
    {
      printNode(topNode);
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int KFParticle_sPHENIX::End(PHCompositeNode * /*topNode*/)
{
  std::cout << "KFParticle_sPHENIX object " << Name() << " finished. Number of candidates: " << getCandidateCounter() << std::endl;

  if (m_config.saveOutput && !m_config.lightweightNTupleToQA && getCandidateCounter() != 0)
  {
    m_outfile->Write();
    m_outfile->Close();
    delete m_outfile;
  }

  return 0;
}

void KFParticle_sPHENIX::printParticles(const KFParticle &motherParticle,
                                        const KFParticle &chosenVertex,
                                        const std::vector<KFParticle> &daughterParticles,
                                        const std::vector<KFParticle> &intermediateParticles,
                                        const int numPVs, const int numTracks) const
{
  std::cout << "\n---------------KFParticle candidate information---------------" << std::endl;

  std::cout << "Mother information:" << std::endl;
  KFParticle_util::identify(motherParticle);

  if (m_config.hasIntermediates)
  {
    std::cout << "Intermediate state information:" << std::endl;
    for (const auto &intermediateParticle : intermediateParticles)
    {
      KFParticle_util::identify(intermediateParticle);
    }
  }

  std::cout << "Final track information:" << std::endl;
  for (const auto &daughterParticle : daughterParticles)
  {
    KFParticle_util::identify(daughterParticle);
  }

  if (m_config.constrainToPrimaryVertex)
  {
    std::cout << "Primary vertex information:" << std::endl;
    std::cout << "(x,y,z) = (" << chosenVertex.GetX() << " +/- " << std::sqrt(chosenVertex.GetCovariance(0, 0)) << ", ";
    std::cout << chosenVertex.GetY() << " +/- " << std::sqrt(chosenVertex.GetCovariance(1, 1)) << ", ";
    std::cout << chosenVertex.GetZ() << " +/- " << std::sqrt(chosenVertex.GetCovariance(2, 2)) << ") cm\n"
              << std::endl;
  }

  std::cout << "The number of primary vertices is: " << numPVs << std::endl;
  std::cout << "The number of tracks in the event is: " << numTracks << std::endl;

  std::cout << "------------------------------------------------------------\n"
            << std::endl;
}

int KFParticle_sPHENIX::parseDecayDescriptor()
{
  std::string mother;
  std::string intermediate;

  std::vector<std::string> intermediates_name;
  std::vector<int> intermediates_charge;

  std::vector<std::string> daughters_name;
  std::vector<int> daughters_charge;

  int nTracks = 0;
  std::vector<int> m_nTracksFromIntermediates;

  std::string decayArrow = "->";
  std::string chargeIndicator = "^";
  std::string startIntermediate = "{";
  std::string endIntermediate = "}";
  static const std::map<std::string, int> chargeLookup = {{"+", +1}, {"-", -1}, {"0", 0}};

  // These tracks require a + or - after their name for TDatabasePDG
  std::string specialTracks[] = {"e", "mu", "pi", "K"};

  std::string manipulateDecayDescriptor = m_config.decayDescriptor;

  // Remove all white space before we begin
  size_t pos;
  while ((pos = manipulateDecayDescriptor.find(' ')) != std::string::npos)
  {
    manipulateDecayDescriptor.replace(pos, 1, "");
  }

  // Check for charge conjugate requirement
  std::string checkForCC = manipulateDecayDescriptor.substr(0, 1) + manipulateDecayDescriptor.substr(manipulateDecayDescriptor.size() - 3, 3);
  std::for_each(checkForCC.begin(), checkForCC.end(), [](char &c)
                { c = ::toupper(c); });

  // Remove the CC check if needed
  const bool chargeConjugate = checkForCC == "[]CC";
  if (chargeConjugate)
  {
    manipulateDecayDescriptor = manipulateDecayDescriptor.substr(1, manipulateDecayDescriptor.size() - 4);
  }

  // Find the initial particle
  size_t findMotherEndPoint = manipulateDecayDescriptor.find(decayArrow);
  mother = manipulateDecayDescriptor.substr(0, findMotherEndPoint);
  bool ddCanBeParsed = KFParticle_util::findParticle(mother);
  manipulateDecayDescriptor.erase(0, findMotherEndPoint + decayArrow.length());

  // Consume every "name^charge" daughter in decay, filling daughters_name/daughters_charge; returns how many were read
  auto parseDaughters = [&](std::string &decay)
  {
    int nFound = 0;
    size_t daughterLocator;
    while ((daughterLocator = decay.find(chargeIndicator)) != std::string::npos)
    {
      std::string daughter = decay.substr(0, daughterLocator);
      std::string daughterChargeString = decay.substr(daughterLocator + 1, 1);
      if (std::find(std::begin(specialTracks), std::end(specialTracks), daughter) != std::end(specialTracks))
      {
        daughter += daughterChargeString;
      }
      if (KFParticle_util::findParticle(daughter))
      {
        daughters_name.emplace_back(daughter.c_str());
        auto charge = chargeLookup.find(daughterChargeString);
        if (charge != chargeLookup.end())
        {
          daughters_charge.push_back(charge->second);
        }
        else
        {
          if (Verbosity() >= VERBOSITY_MORE)
          {
            std::cout << __FILE__ << " [WARNING] - The charge of " << daughterChargeString << " was not known" << std::endl;
          }
          ddCanBeParsed = false;
        }
      }
      else
      {
        ddCanBeParsed = false;
      }
      decay.erase(0, daughterLocator + 2);
      ++nFound;
    }
    return nFound;
  };

  // Try and find the intermediates
  while ((pos = manipulateDecayDescriptor.find(startIntermediate)) != std::string::npos)
  {
    size_t findIntermediateStartPoint = manipulateDecayDescriptor.find(startIntermediate, pos);
    size_t findIntermediateEndPoint = manipulateDecayDescriptor.find(endIntermediate, pos);
    if (findIntermediateEndPoint == std::string::npos)  // "{" with no closing "}": the rest would be read as this intermediate's daughters
    {
      ddCanBeParsed = false;
      break;
    }
    std::string intermediateDecay = manipulateDecayDescriptor.substr(pos + 1, findIntermediateEndPoint - (pos + 1));

    intermediate = intermediateDecay.substr(0, intermediateDecay.find(decayArrow));
    if (KFParticle_util::findParticle(intermediate))
    {
      intermediates_name.emplace_back(intermediate.c_str());
    }
    else
    {
      ddCanBeParsed = false;
    }

    // Now find the daughters associated to this intermediate
    intermediateDecay.erase(0, intermediateDecay.find(decayArrow) + decayArrow.length());
    const int nDaughters = parseDaughters(intermediateDecay);
    manipulateDecayDescriptor.erase(findIntermediateStartPoint, findIntermediateEndPoint + 1 - findIntermediateStartPoint);
    m_nTracksFromIntermediates.push_back(nDaughters);
    nTracks += nDaughters;
  }

  // Now find any remaining reconstructable tracks from the mother
  const int nTracksFromMother = parseDaughters(manipulateDecayDescriptor);
  nTracks += nTracksFromMother;

  // Stop here if anything could not be parsed: the name and charge lists may then be out of step with the track counts
  if (!ddCanBeParsed)
  {
    if (Verbosity() >= VERBOSITY_SOME)
    {
      std::cout << __FILE__ << " [ERROR] - KFParticle: Your decay descriptor, " << Name() << " cannot be parsed"
                << "\nExiting!" << std::endl;
    }
    return Fun4AllReturnCodes::ABORTRUN;
  }

  int trackEnd = 0;
  for (unsigned int i = 0; i < intermediates_name.size(); ++i)
  {
    int trackStart = trackEnd;
    trackEnd = m_nTracksFromIntermediates[i] + trackStart;

    int vtxCharge = 0;

    for (int j = trackStart; j < trackEnd; ++j)
    {
      vtxCharge += daughters_charge[j];
    }

    intermediates_charge.push_back(vtxCharge);
  }

  m_config.motherName = mother;
  m_config.chargeConjugate = chargeConjugate;
  m_config.numTracks = nTracks;
  m_config.daughterNames = daughters_name;
  m_config.daughterCharges = daughters_charge;
  m_config.hasIntermediates = !intermediates_name.empty();
  m_config.numIntermediateStates = static_cast<int>(intermediates_name.size());
  m_config.intermediateNames = intermediates_name;
  m_config.intermediateCharges = intermediates_charge;
  m_config.numTracksFromIntermediate = m_nTracksFromIntermediates;
  m_config.numTracksFromMother = nTracksFromMother;

  if (Verbosity() >= VERBOSITY_MORE)
  {
    std::cout << __FILE__ << " [INFO] - Your decay descriptor can be parsed" << std::endl;
  }
  return 0;
}

void KFParticle_sPHENIX::getField()
{
  // This sweeps the sPHENIX magnetic field map from some point radially then grabs the first event that passes the selection
  m_config.magFieldFile = std::filesystem::exists(m_config.magFieldFile) ? m_config.magFieldFile : CDBInterface::instance()->getUrl(m_config.magFieldFile);

  if (Verbosity() > 0)
  {
    std::cout << __FILE__ << " [INFO] - using fieldmap : " << m_config.magFieldFile << std::endl;
  }

  TFile *fin = new TFile(m_config.magFieldFile.c_str());
  TTree *fieldmap = (TTree *) fin->Get("fieldmap");

  float Bz = 0.;
  unsigned int r = 0.;
  float z = 0.;

  double arc = M_PI / 2;
  unsigned int n = 0;

  while (Bz == 0)
  {
    if (n == 4)
    {
      ++r;
    }

    if (r == 3)  // Dont go too far out radially
    {
      ++z;
    }

    n = n & 0x3U;  // Constrains n from 0 to 3
    r = r & 0x2U;

    double x = r * std::cos(n * arc);
    double y = r * std::sin(n * arc);

    std::string sweep = "x == " + std::to_string(x) + " && y == " + std::to_string(y) + " && z == " + std::to_string(z);

    fieldmap->Draw(">>elist", sweep.c_str(), "entrylist");
    TEntryList *elist = (TEntryList *) gDirectory->Get("elist");
    if (elist->GetEntry(0))
    {
      TLeaf *fieldValue = fieldmap->GetLeaf("bz");
      fieldValue->GetBranch()->GetEntry(elist->GetEntry(0));
      Bz = fieldValue->GetValue();
    }

    ++n;

    if (r == 0)  // No point in rescanning (0,0)
    {
      ++r;
      n = 0;
    }
  }
  // The actual unit of KFParticle is in kilo Gauss (kG), which is equivalent to 0.1 T, instead of Tesla (T). The positive value indicates the B field is in the +z direction
  Bz *= 10;  // Factor of 10 to convert the B field unit from kG to T
  KFParticle::SetField((double) Bz);

  fieldmap->Delete();
  fin->Close();
}
