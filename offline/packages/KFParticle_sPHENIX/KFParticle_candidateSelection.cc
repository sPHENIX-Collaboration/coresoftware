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

/*****************/
/* Cameron Dean  */
/*   LANL 2020   */
/* cdean@bnl.gov */
/*****************/

#include "KFParticle_candidateSelection.h"
#include "KFParticle_util.h"

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>
#include <globalvertex/MbdVertex.h>
#include <globalvertex/MbdVertexMap.h>
#include <globalvertex/SvtxVertex.h>
#include <globalvertex/SvtxVertexMap.h>
#include <globalvertex/Vertex.h>

#include <trackbase_historic/SvtxTrack.h>
#include <trackbase_historic/SvtxTrackMap.h>
#include <trackbase_historic/SvtxTrack_v5.h>

#include <trackbase/TrkrDefs.h>

#include <phool/getClass.h>

#include <ffamodules/CDBInterface.h>

// KFParticle stuff
#include <KFParticle.h>
#include <KFVertex.h>

#include <Rtypes.h>
#include <TFile.h>

#include <algorithm>  // for max, remove, minmax_el...
#include <cmath>      // for sqrt, pow, M_PI
#include <cstdlib>    // for abs, NULL
#include <iostream>   // for operator<<, basic_ostream
#include <iterator>   // for end
#include <limits>
#include <map>      // for _Rb_tree_iterator, map
#include <memory>   // for allocator_traits<>::va...
#include <numeric>  // for iota
#include <utility>
// DEDXSTAB (disabled, only used by the explicit dE/dx gates below)
// #include <string>
// #include <utility>
// #include <vector>

namespace
{
  using BunchCrossingMode = KFParticle_Config::BunchCrossingMode;

  // The node, or nullptr with "<type> node <name>" added to missing
  template <class T>
  T *fetchNode(PHCompositeNode *topNode, const std::string &type, const std::string &name, std::vector<std::string> &missing)
  {
    T *node = findNode::getClass<T>(topNode, name);
    if (!node)
    {
      missing.push_back(type + " node " + name);
    }
    return node;
  }

  // Same: the tracks must all come from one bunch crossing; Mixed: from more than one; Any: either
  bool crossingModeAccepts(BunchCrossingMode mode, bool sameCrossing)
  {
    return mode == BunchCrossingMode::Any || (mode == BunchCrossingMode::Same && sameCrossing) || (mode == BunchCrossingMode::Mixed && !sameCrossing);
  }

  // The tracks moved to their common vertex: a mother is built from them and set as each one's production vertex
  std::vector<KFParticle> propagateToCommonVertex(std::vector<KFParticle> tracks)
  {
    KFParticle mother;
    mother.SetConstructMethod(2);
    for (const auto &track : tracks)
    {
      mother.AddDaughter(track);
    }
    for (auto &track : tracks)
    {
      track.SetProductionVertex(mother);
    }
    return tracks;
  }
}  // namespace

/// KFParticle constructor
KFParticle_candidateSelection::KFParticle_candidateSelection(const KFParticle_Config &config)
  : m_config(config)
{
}

KFParticle_candidateSelection::EventNodes KFParticle_candidateSelection::eventNodes(PHCompositeNode *topNode) const
{
  EventNodes nodes;

  nodes.trackMap = fetchNode<SvtxTrackMap>(topNode, "SvtxTrackMap", m_config.trackMapNode.name, nodes.missing);

  if (m_config.useFakePrimaryVertex)
  {
    return nodes;
  }

  if (m_config.useMbdVertex)
  {
    nodes.dstVertices = KFParticle_util::dstVertices(fetchNode<MbdVertexMap>(topNode, "MbdVertexMap", m_config.mbdVertexMapNode.name, nodes.missing));
  }
  else
  {
    nodes.dstVertices = KFParticle_util::dstVertices(fetchNode<SvtxVertexMap>(topNode, "SvtxVertexMap", m_config.vertexMapNode.name, nodes.missing));
  }

  if (!m_config.dontUseGlobalVertex)
  {
    nodes.globalVertexMap = fetchNode<GlobalVertexMap>(topNode, "GlobalVertexMap", m_config.globalVertexMapNode.name, nodes.missing);
  }

  return nodes;
}

void KFParticle_candidateSelection::startEvent(const EventNodes &nodes)
{
  m_nodes = nodes;
  m_intermediate_crossings.clear();
  m_next_intermediate_id = -2;
  m_vertexCrossingCache.clear();
}

KFParticle KFParticle_candidateSelection::makeParticle(const SvtxTrack *track) const  /// Return a KFPTrack from track vector and covariance matrix. No mass or vertex constraints
{
  KFParticle kfp_particle;

  float f_trackParameters[6] = {track->get_x(),
                                track->get_y(),
                                track->get_z(),
                                track->get_px(),
                                track->get_py(),
                                track->get_pz()};

  float f_trackCovariance[21];
  unsigned int iterate = 0;
  for (unsigned int i = 0; i < 6; ++i)
  {
    for (unsigned int j = 0; j <= i; ++j)
    {
      f_trackCovariance[iterate] = track->get_error(i, j);
      ++iterate;
    }
  }

  kfp_particle.Create(f_trackParameters, f_trackCovariance, (Int_t) track->get_charge(), -1);
  kfp_particle.NDF() = track->get_ndf();
  kfp_particle.Chi2() = track->get_chisq();

  return kfp_particle;
}

std::vector<KFParticle> KFParticle_candidateSelection::makeAllDaughterParticles(const SvtxTrackMap *trackMap) const
{
  std::vector<KFParticle> daughterParticles;
  daughterParticles.reserve(trackMap->size());

  for (const auto &iter : *trackMap)
  {
    const SvtxTrack *track = iter.second;

    if (m_config.bunchCrossingZeroOnly && (track->get_crossing() != 0))
    {
      continue;
    }

    // Now lets check if we have the right number of tracker states
    int MVTX_states = 0;
    int INTT_states = 0;
    int TPC_states = 0;
    int TPOT_states = 0;

    // The per-detector cluster count getters only exist in SvtxTrack_v5 (not in the SvtxTrack base class)
    const auto *v5_track = dynamic_cast<const SvtxTrack_v5 *>(track);

    if (!v5_track)  // v1-v4: count the per-cluster track states
    {
      for (auto state_iter = track->begin_states();
           state_iter != track->end_states();
           ++state_iter)
      {
        SvtxTrackState *tstate = state_iter->second;
        if (tstate->get_pathlength() != 0)  // The first track state is an extrapolation so has no cluster
        {
          auto stateckey = tstate->get_cluskey();
          uint8_t id = TrkrDefs::getTrkrId(stateckey);

          switch (id)
          {
          case TrkrDefs::mvtxId:
            ++MVTX_states;
            break;
          case TrkrDefs::inttId:
            ++INTT_states;
            break;
          case TrkrDefs::tpcId:
            ++TPC_states;
            break;
          case TrkrDefs::micromegasId:
            ++TPOT_states;
            break;
          default:
            // std::cout << "Cluster key doesnt match a tracking system, could be related with projected track state to calorimeter system" << std::endl;
            break;
          }
        }
      }
    }
    else
    {
      MVTX_states = v5_track->get_nmvtx_clusters();
      INTT_states = v5_track->get_nintt_clusters();
      TPC_states = v5_track->get_ntpc_clusters();
      TPOT_states = v5_track->get_ntpot_clusters();
    }

    if (m_config.verbosity > 100)
    {
      KFParticle_util::printSelectionCheck("MVTX states", m_config.minMVTXStates, MVTX_states, 5);
      KFParticle_util::printSelectionCheck("INTT states", m_config.minINTTStates, INTT_states, 5);
      KFParticle_util::printSelectionCheck("TPC states", m_config.minTPCStates, TPC_states, 100);
      KFParticle_util::printSelectionCheck("TPOT states", m_config.minTPOTStates, TPOT_states, 5);
    }

    if (MVTX_states < m_config.minMVTXStates && !m_config.useTPCOnlyTracks)
    {
      continue;
    }
    if (INTT_states < m_config.minINTTStates && !m_config.useTPCOnlyTracks)
    {
      continue;
    }
    if (TPC_states < m_config.minTPCStates)
    {
      continue;
    }
    if (TPOT_states < m_config.minTPOTStates && !m_config.useTPCOnlyTracks)
    {
      continue;
    }
    if (m_config.useTPCOnlyTracks && (MVTX_states > 0 || INTT_states > 0))
    {
      continue;
    }

    const int trackndof = track->get_ndf();
    const float trackchi2ndof = trackndof > 0 ? track->get_chisq() / trackndof : std::numeric_limits<float>::quiet_NaN();
    if (m_config.verbosity > 11)
    {
      KFParticle_util::printSelectionCheck("Track chi^2/nDoF", 0, trackchi2ndof, m_config.trackMaxChi2nDOF);
    }
    if (!(trackchi2ndof <= m_config.trackMaxChi2nDOF))  // rejects nan
    {
      continue;
    }

    daughterParticles.push_back(makeParticle(track));  /// Turn all dst tracks in KFP tracks
    daughterParticles.back().SetId(iter.first);
  }

  return daughterParticles;
}

bool KFParticle_candidateSelection::isGoodTrack(const KFParticle &particle, const std::vector<KFParticle> &primaryVertices) const
{
  float min_PV_dca = 0;
  float min_PV_dca_stddev = 0;
  float min_PV_dca_xy = 0;
  float min_PV_dca_stddev_xy = 0;

  float pt = 0;
  float pterr = 0;
  particle.GetPt(pt, pterr);  // Both pt and pterr are passed by reference. GetPt() unhelpfully returns 0 for simulated silicon-only tracks, so we are changing to this function GetPt(p_t, sigma p_T)

  float ptchi2 = pow(pterr / pt, 2);

  // The track is good if it passes every cut below, so the cuts are tested from the cheapest to the most expensive one and the
  // function returns at the first failure. The printout needs every value, so it evaluates all of them
  const bool lazy = m_config.verbosity < 10;

  const bool ptGood = KFParticle_util::isInRange(m_config.trackMinPt, pt, m_config.trackMaxPt) &&
                      ptchi2 <= m_config.trackMaxPtChi2;
  if (lazy && !ptGood)
  {
    return false;
  }

  calcMinPV_DCA(particle, primaryVertices, min_PV_dca, min_PV_dca_stddev);
  const bool pvDCA3DGood = min_PV_dca >= m_config.trackMinPVDCA &&
                           min_PV_dca_stddev >= m_config.trackMinPVDCAStdDev;
  if (lazy && !pvDCA3DGood)
  {
    return false;
  }

  calcMinPV_DCA(particle, primaryVertices, min_PV_dca_xy, min_PV_dca_stddev_xy, false);

  bool goodTrack = ptGood && pvDCA3DGood &&
                   min_PV_dca_xy >= m_config.trackMinPVDCAXY &&
                   min_PV_dca_stddev_xy >= m_config.trackMinPVDCAStdDevXY;

  if (m_config.verbosity >= 10)
  {
    KFParticle_util::printSelectionCheck("This track", "passed", "failed", "the selection", goodTrack);
    if (m_config.verbosity >= 11)
    {
      KFParticle_util::printSelectionCheck("Track pT", m_config.trackMinPt, pt, m_config.trackMaxPt);
      KFParticle_util::printSelectionCheck("Track pT chi^2", 0, ptchi2, m_config.trackMaxPtChi2);
      KFParticle_util::printSelectionCheck("PV DCA", m_config.trackMinPVDCA, min_PV_dca, std::numeric_limits<float>::max());
      KFParticle_util::printSelectionCheck("PV DCA Std. Dev.", m_config.trackMinPVDCAStdDev, min_PV_dca_stddev, std::numeric_limits<float>::max());
      KFParticle_util::printSelectionCheck("PV DCA xy", m_config.trackMinPVDCAXY, min_PV_dca_xy, std::numeric_limits<float>::max());
      KFParticle_util::printSelectionCheck("PV DCA xy Std. Dev.", m_config.trackMinPVDCAStdDevXY, min_PV_dca_stddev_xy, std::numeric_limits<float>::max());
    }
  }

  return goodTrack;
}

bool KFParticle_candidateSelection::isTPConlyAtZeroCrossing(const KFParticle &track) const
{
  const auto *svtxTrack = KFParticle_util::getTrack(track.Id(), m_nodes.trackMap);

  if (!svtxTrack || svtxTrack->get_crossing() != 0)
  {
    return false;
  }

  // SvtxTrack_v5 keeps no seed pointers: TPC-only means no silicon clusters on the track
  if (const auto *v5 = dynamic_cast<const SvtxTrack_v5 *>(svtxTrack))
  {
    return v5->get_nmvtx_clusters() == 0 && v5->get_nintt_clusters() == 0;
  }

  // SvtxTrack_v4 and earlier carry the seed pointer
  return svtxTrack->get_silicon_seed() == nullptr;
}

void KFParticle_candidateSelection::calcMinPV_DCA(const KFParticle &track, const std::vector<KFParticle> &primaryVertices,
                                                  float &minimumPV_DCA, float &minimumPV_DCA_stddev, bool do3D) const
{
  std::vector<float> ip;
  std::vector<float> ip_significance;
  ip.reserve(primaryVertices.size());
  ip_significance.reserve(primaryVertices.size());

  // Neither of these depends on the vertex
  const bool tpcOnlyAtZeroCrossing = isTPConlyAtZeroCrossing(track);
  const std::vector<int> trackCrossings = tpcOnlyAtZeroCrossing ? std::vector<int>() : getParticleCrossings(track);

  for (const auto &PV : primaryVertices)
  {
    if (!tpcOnlyAtZeroCrossing)
    {
      if (!crossingsMatchVertex(trackCrossings, PV))
      {
        continue;
      }
    }

    float thisPV_DCA_stddev = 0;

    if (do3D)
    {
      ip.push_back(track.GetDistanceFromVertex(PV));
      thisPV_DCA_stddev = track.GetDeviationFromVertex(PV);
    }
    else
    {
      ip.push_back(std::abs(track.GetDistanceFromVertexXY(PV)));
      thisPV_DCA_stddev = track.GetDeviationFromVertexXY(PV);
    }

    thisPV_DCA_stddev = std::max(thisPV_DCA_stddev, 0.F);  // There are times where the PV_DCA_stddev calc fails
    ip_significance.push_back(thisPV_DCA_stddev);
  }

  if (ip.empty())  // Need to account for instances where the track has no associated primary vertex in its crossing. Track should always be rejected
  {
    minimumPV_DCA = std::numeric_limits<float>::quiet_NaN();
    minimumPV_DCA_stddev = std::numeric_limits<float>::quiet_NaN();
    return;
  }

  auto minmax_PV_dca = minmax_element(ip.begin(), ip.end());  // Order the PV_DCA from small to large
  minimumPV_DCA = *minmax_PV_dca.first;
  auto minmax_PV_dca_stddev = minmax_element(ip_significance.begin(), ip_significance.end());  // Order the PV_DCA chi2 from small to large
  minimumPV_DCA_stddev = *minmax_PV_dca_stddev.first;
}

std::vector<int> KFParticle_candidateSelection::getParticleCrossings(const KFParticle &particle) const
{
  if (const SvtxTrack *thisTrack = KFParticle_util::getTrack(particle.Id(), m_nodes.trackMap))
  {
    return {thisTrack->get_crossing()};
  }

  // an intermediate accepted so far in this event (ids -2, -3, ...); anything else has no crossings
  const auto entry = m_intermediate_crossings.find(particle.Id());
  return entry == m_intermediate_crossings.end() ? std::vector<int>{} : entry->second;
}

std::vector<std::vector<int>> KFParticle_candidateSelection::findTwoProngs(const std::vector<KFParticle> &daughterParticles, const std::vector<int> &goodTrackIndex, int nTracks, const std::vector<KFParticle> &primaryVertices) const
{
  std::vector<std::vector<int>> goodTracksThatMeet;

  // The crossings of each particle do not depend on the pair, so get them once instead of for every pair
  const bool checkCrossings = m_config.bunchCrossingMode != BunchCrossingMode::Any;
  std::vector<std::vector<int>> particleCrossings;
  if (checkCrossings)
  {
    particleCrossings.resize(daughterParticles.size());
    for (const auto &idx : goodTrackIndex)
    {
      particleCrossings[idx] = getParticleCrossings(daughterParticles[idx]);
    }
  }
  std::vector<int> crossings;  // reused for every pair
  crossings.reserve(16);

  for (auto i_it = goodTrackIndex.begin(); i_it != goodTrackIndex.end(); ++i_it)
  {
    for (auto j_it = i_it + 1; j_it != goodTrackIndex.end(); ++j_it)
    {
      if (checkCrossings)
      {
        crossings.clear();
        crossings.insert(crossings.end(), particleCrossings[*i_it].begin(), particleCrossings[*i_it].end());
        crossings.insert(crossings.end(), particleCrossings[*j_it].begin(), particleCrossings[*j_it].end());

        KFParticle_util::removeDuplicates(crossings);

        if (!crossingModeAccepts(m_config.bunchCrossingMode, crossings.size() == 1))
        {
          continue;
        }
      }

      const std::vector<KFParticle> dummy_tracks = propagateToCommonVertex({daughterParticles[*i_it], daughterParticles[*j_it]});

      float dca = dummy_tracks[0].GetDistanceFromParticle(dummy_tracks[1]);
      float dca_xy = std::abs(dummy_tracks[0].GetDistanceFromParticleXY(dummy_tracks[1]));

      if (m_config.verbosity >= 10)
      {
        KFParticle_util::printSelectionCheck("This track pair", "passed", "failed", "the DCA selection", (dca <= m_config.maxDaughterDCA) && (dca_xy <= m_config.maxDaughterDCAXY));
        if (m_config.verbosity >= 11)
        {
          KFParticle_util::printSelectionCheck("Pair DCA", 0., dca, m_config.maxDaughterDCA);
          KFParticle_util::printSelectionCheck("Pair DCA xy", 0., dca_xy, m_config.maxDaughterDCAXY);
        }
      }

      if (!(dca <= m_config.maxDaughterDCA && dca_xy <= m_config.maxDaughterDCAXY))
      {
        continue;
      }

      // A full two-track decay: vertex of the propagated tracks, then the track selection (needs the full reco for the DCA)
      if (nTracks == 2)
      {
        KFVertex twoParticleVertex;
        twoParticleVertex += dummy_tracks[0];
        twoParticleVertex += dummy_tracks[1];
        if (!passesSVselection(twoParticleVertex, dummy_tracks, "This track pair", primaryVertices))
        {
          continue;
        }
      }

      goodTracksThatMeet.push_back({*i_it, *j_it});
    }
  }
  return goodTracksThatMeet;
}

std::vector<std::vector<int>> KFParticle_candidateSelection::findNProngs(const std::vector<KFParticle> &daughterParticles,
                                                                         const std::vector<int> &goodTrackIndex,
                                                                         const std::vector<std::vector<int>> &goodTracksThatMeet,
                                                                         int nRequiredTracks, unsigned int nProngs, const std::vector<KFParticle> &primaryVertices) const
{
  unsigned int nGoodProngs = goodTracksThatMeet.size();

  std::vector<int> maxProngIndex;
  if (m_config.useOrderedProngCombinations)
  {
    maxProngIndex.reserve(nGoodProngs);
    for (const auto &prong : goodTracksThatMeet)
    {
      maxProngIndex.push_back(*std::max_element(prong.begin(), prong.end()));
    }
  }

  std::vector<std::vector<int>> moreProngs;  // the combinations with one more track

  // Reused for every candidate combination below (cleared each time)
  std::vector<int> combination;
  combination.reserve(nProngs);
  std::vector<KFParticle> rawTracks;
  rawTracks.reserve(nProngs);

  // In Same mode a combination whose tracks come from more than one crossing can never become a candidate: buildMother rejects it,
  // and so does every larger combination that contains it. So a track is only combined with the prongs of its own crossing, and
  // the vertex fit and DCA test below are not spent on the others. The prongs are bucketed by their crossing, in index order,
  // so the combinations are made in the same order as when every prong is tried.
  const bool sameCrossingOnly = m_config.bunchCrossingMode == BunchCrossingMode::Same;
  std::vector<std::vector<int>> particleCrossings;
  std::vector<std::vector<int>> prongCrossings;
  std::map<int, std::vector<unsigned int>> prongsOfCrossing;
  bool everyProngHasOneCrossing = true;
  if (sameCrossingOnly)
  {
    particleCrossings.resize(daughterParticles.size());
    for (const auto &idx : goodTrackIndex)
    {
      particleCrossings[idx] = getParticleCrossings(daughterParticles[idx]);
    }
    prongCrossings.resize(nGoodProngs);
    for (unsigned int p = 0; p < nGoodProngs; ++p)
    {
      for (const int id : goodTracksThatMeet[p])
      {
        prongCrossings[p].insert(prongCrossings[p].end(), particleCrossings[id].begin(), particleCrossings[id].end());
      }
      KFParticle_util::removeDuplicates(prongCrossings[p]);
      if (prongCrossings[p].size() == 1)
      {
        prongsOfCrossing[prongCrossings[p][0]].push_back(p);
      }
      else
      {
        everyProngHasOneCrossing = false;
      }
    }
  }
  std::vector<int> crossings;  // reused for the general case below

  // Tries to add the track i_it to the prong i_prongs
  auto tryCombination = [&](const int i_it, const unsigned int i_prongs)
  {
    if (m_config.useOrderedProngCombinations && i_it <= maxProngIndex[i_prongs])
    {
      return;
    }

    const auto &prong = goodTracksThatMeet[i_prongs];
    if (std::find(prong.begin(), prong.end(), i_it) != prong.end())
    {
      return;  // the track is already in this prong
    }

    // Need to propagate all tracks first
    combination.clear();
    combination.push_back(i_it);
    combination.insert(combination.end(), prong.begin(), prong.end());

    rawTracks.clear();
    for (const int id : combination)
    {
      rawTracks.push_back(daughterParticles[id]);
    }
    const std::vector<KFParticle> dummy_tracks = propagateToCommonVertex(rawTracks);

    bool dcaMet = true;
    for (unsigned int i = 1; i < combination.size(); ++i)
    {
      float dca = dummy_tracks[0].GetDistanceFromParticle(dummy_tracks[i]);
      float dca_xy = dummy_tracks[0].GetDistanceFromParticleXY(dummy_tracks[i]);

      if (m_config.verbosity >= 10)
      {
        KFParticle_util::printSelectionCheck("This track", "combined", "did not combine", "with a SV set", (dca <= m_config.maxDaughterDCA) && (dca_xy <= m_config.maxDaughterDCAXY));
        if (m_config.verbosity >= 11)
        {
          KFParticle_util::printSelectionCheck("Pair DCA", 0., dca, m_config.maxDaughterDCA);
          KFParticle_util::printSelectionCheck("Pair DCA xy", 0., dca_xy, m_config.maxDaughterDCAXY);
        }
      }

      if (dca > m_config.maxDaughterDCA || dca_xy > m_config.maxDaughterDCAXY)
      {
        dcaMet = false;
        break;  // this combination is rejected, no need to test the remaining tracks
      }
    }
    if (!dcaMet)
    {
      return;
    }

    // The last prong step (all required tracks): vertex of the raw (not propagated) tracks, then the track selection
    if ((unsigned int) nRequiredTracks == nProngs)
    {
      KFVertex particleVertex;
      for (const auto &track : rawTracks)
      {
        particleVertex += track;
      }
      if (!passesSVselection(particleVertex, dummy_tracks, "This SV combination", primaryVertices))
      {
        return;
      }
    }

    moreProngs.push_back(combination);
  };

  for (const auto &i_it : goodTrackIndex)
  {
    if (sameCrossingOnly && everyProngHasOneCrossing && particleCrossings[i_it].size() == 1)
    {
      const auto bucket = prongsOfCrossing.find(particleCrossings[i_it][0]);
      if (bucket == prongsOfCrossing.end())
      {
        continue;
      }
      for (const unsigned int i_prongs : bucket->second)
      {
        tryCombination(i_it, i_prongs);
      }
      continue;
    }

    for (unsigned int i_prongs = 0; i_prongs < nGoodProngs; ++i_prongs)
    {
      if (sameCrossingOnly)
      {
        crossings.assign(prongCrossings[i_prongs].begin(), prongCrossings[i_prongs].end());
        crossings.insert(crossings.end(), particleCrossings[i_it].begin(), particleCrossings[i_it].end());
        KFParticle_util::removeDuplicates(crossings);
        if (crossings.size() != 1)
        {
          continue;
        }
      }
      tryCombination(i_it, i_prongs);
    }
  }

  for (auto &i : moreProngs)
  {
    sort(i.begin(), i.end());
  }
  KFParticle_util::removeDuplicates(moreProngs);

  return moreProngs;
}

bool KFParticle_candidateSelection::passesSVselection(const KFVertex &vertex, const std::vector<KFParticle> &tracks,
                                                      const std::string &label, const std::vector<KFParticle> &primaryVertices) const
{
  const float vertexchi2ndof = vertex.GetChi2() / vertex.GetNDF();
  const float sv_radial_position = sqrt(pow(vertex.GetX(), 2) + pow(vertex.GetY(), 2));

  if (m_config.verbosity >= 10)
  {
    KFParticle_util::printSelectionCheck(label, "passed", "failed", "the quality and radius selection", (vertexchi2ndof <= m_config.maxVertexChi2nDOF) && (sv_radial_position >= m_config.minRadialSV));
    if (m_config.verbosity >= 11)
    {
      KFParticle_util::printSelectionCheck("SV chi^2/nDoF", 0., vertexchi2ndof, m_config.maxVertexChi2nDOF);
      KFParticle_util::printSelectionCheck("SV radius", m_config.minRadialSV, sv_radial_position, std::numeric_limits<float>::max());
    }
  }

  if (vertexchi2ndof > m_config.maxVertexChi2nDOF || sv_radial_position < m_config.minRadialSV)
  {
    return false;
  }

  return std::all_of(tracks.begin(), tracks.end(), [&](const KFParticle &track)
                     { return isGoodTrack(track, primaryVertices); });
}

std::vector<std::vector<int>> KFParticle_candidateSelection::findAllProngs(const std::vector<KFParticle> &daughterParticles, const std::vector<int> &goodTrackIndex, int nTracks, const std::vector<KFParticle> &primaryVertices) const
{
  std::vector<std::vector<int>> goodTracksThatMeet = findTwoProngs(daughterParticles, goodTrackIndex, nTracks, primaryVertices);
  for (int p = 3; p <= nTracks; ++p)
  {
    goodTracksThatMeet = findNProngs(daughterParticles, goodTrackIndex, goodTracksThatMeet, nTracks, p, primaryVertices);
  }
  return goodTracksThatMeet;
}

std::vector<std::vector<int>> KFParticle_candidateSelection::appendTracksToIntermediates(KFParticle intermediateResonances[], const std::vector<KFParticle> &daughterParticles, const std::vector<int> &goodTrackIndex, int num_remaining_tracks, const std::vector<KFParticle> &primaryVertices) const
{
  std::vector<std::vector<int>> goodTracksThatMeetIntermediates;

  // Do these tracks form a vertex together with the intermediates?
  auto combinesWithIntermediates = [&](const std::vector<int> &trackIds)
  {
    std::vector<KFParticle> v_intermediateResonances;
    v_intermediateResonances.reserve(m_config.numIntermediateStates + trackIds.size());
    v_intermediateResonances.insert(v_intermediateResonances.end(), intermediateResonances, intermediateResonances + m_config.numIntermediateStates);
    for (const int j : trackIds)
    {
      v_intermediateResonances.push_back(daughterParticles[j]);
    }
    std::vector<int> dummyTrackID(v_intermediateResonances.size());
    std::iota(dummyTrackID.begin(), dummyTrackID.end(), 0);
    return !findAllProngs(v_intermediateResonances, dummyTrackID, (int) v_intermediateResonances.size(), primaryVertices).empty();
  };

  if (num_remaining_tracks == 1)
  {
    for (const auto &i_it : goodTrackIndex)
    {
      if (combinesWithIntermediates({i_it}))
      {
        goodTracksThatMeetIntermediates.push_back({i_it});
      }
    }
  }
  else
  {
    for (const auto &i : findAllProngs(daughterParticles, goodTrackIndex, num_remaining_tracks, primaryVertices))
    {
      if (combinesWithIntermediates(i))
      {
        goodTracksThatMeetIntermediates.push_back(i);
      }
    }
  }

  return goodTracksThatMeetIntermediates;
}

std::tuple<KFParticle, bool> KFParticle_candidateSelection::buildMother(KFParticle vDaughters[], int daughterOrder[],
                                                                        bool isIntermediate, int intermediateNumber, int nTracks,
                                                                        bool constrainMass, float requiredChargeMassSum, PHCompositeNode *topNode)
{
  KFParticle mother;
  std::vector<KFParticle> inputTracks(nTracks);

  mother.SetConstructMethod(2);

  bool daughterMassCheck = true;
  int particlesWithPID[] = {11, 211, 321, 2212};
  float chargeMassSum = 0;

  for (int i = 0; i < nTracks; ++i)
  {
    // PDG mass for every daughter except an intermediate without constrainMass, which keeps its fitted mass
    const bool useTableMass = constrainMass || isIntermediate || (m_config.numTracksFromMother > 0 && i >= m_config.numIntermediateStates);
    const float daughterMass = useTableMass ? KFParticle_util::getParticleMass(daughterOrder[i]) : vDaughters[i].GetMass();
    inputTracks[i].Create(vDaughters[i].Parameters(),
                          vDaughters[i].CovarianceMatrix(),
                          (Int_t) vDaughters[i].GetQ(),
                          daughterMass);

    // Run PID check
    if (m_config.usePID)
    {
      int track_PDG_ID = (Int_t) vDaughters[i].GetQ() * daughterOrder[i];
      if (std::find(std::begin(particlesWithPID), std::end(particlesWithPID), std::abs(track_PDG_ID)) != std::end(particlesWithPID))
      {
        // A fitted intermediate (e.g. K+ -> pi+ pi+ pi-) has no dE/dx and fails the check; Init only loads the bands of the
        // decay's tracks, so its band may be missing
        if (pidMap.at(track_PDG_ID) == nullptr)
        {
          return std::make_tuple(mother, false);
        }
        float calculated_dEdx_value = KFParticle_util::get_dEdx(topNode, vDaughters[i], m_config);
        double expected_dEdx_value = get_dEdx_fitValue((Int_t) vDaughters[i].GetQ() * vDaughters[i].GetP(), track_PDG_ID);
        // DEDXSTAB (disabled: explicit dE/dx gates need the dedxStabilizer integration, not in coresoftware). To enable, replace the
        // isInRange line and the printSelectionCheck line below by the commented block here:
        /*
        double lower_dEdx_bound = (1 - m_config.dEdxBandWidth) * expected_dEdx_value;
        double upper_dEdx_bound = (1 + m_config.dEdxBandWidth) * expected_dEdx_value;
        if (m_explicitGates)
        {
          // explicit gates from the local PID file, evaluated at |p|
          const auto &gate = gateMap.at(std::abs(track_PDG_ID));
          lower_dEdx_bound = gate.first->Eval(vDaughters[i].GetP());
          upper_dEdx_bound = gate.second->Eval(vDaughters[i].GetP());
        }
        bool accept_dEdx = KFParticle_util::isInRange(lower_dEdx_bound, calculated_dEdx_value, upper_dEdx_bound);

        if (m_config.verbosity >= 11)
        {
          KFParticle_util::printSelectionCheck("dE/dx check", lower_dEdx_bound, calculated_dEdx_value, upper_dEdx_bound);
        }
        */
        bool accept_dEdx = KFParticle_util::isInRange((1 - m_config.dEdxBandWidth) * expected_dEdx_value, calculated_dEdx_value, (1 + m_config.dEdxBandWidth) * expected_dEdx_value);

        if (m_config.verbosity >= 11)
        {
          KFParticle_util::printSelectionCheck("dE/dx check", (1 - m_config.dEdxBandWidth) * expected_dEdx_value, calculated_dEdx_value, (1 + m_config.dEdxBandWidth) * expected_dEdx_value);
        }

        if (!accept_dEdx)
        {
          return std::make_tuple(mother, false);
        }
      }
    }

    mother.AddDaughter(inputTracks[i]);
    mother.AddDaughterId(vDaughters[i].Id());
    chargeMassSum += (Int_t) vDaughters[i].GetQ() * KFParticle_util::getParticleMass(daughterOrder[i]);
  }

  if (isIntermediate)
  {
    mother.SetPDG(KFParticle_util::getParticleID(m_config.intermediateNames[intermediateNumber]));
  }
  if (!isIntermediate && !m_config.motherName.empty())
  {
    mother.SetPDG(KFParticle_util::getParticleID(m_config.motherName));
  }

  const bool chargeCheck = m_config.chargeConjugate ? std::abs(chargeMassSum) == std::abs(requiredChargeMassSum)
                                                    : chargeMassSum == requiredChargeMassSum;

  for (int j = 0; j < nTracks; ++j)
  {
    if (m_config.extrapolateTracksToSV)
    {
      inputTracks[j].SetProductionVertex(mother);
    }
    if (!m_config.allowZeroMassTracks && inputTracks[j].GetMass() == 0)
    {
      daughterMassCheck = false;
    }
  }

  float calculated_mass;
  float calculated_mass_err;
  mother.GetMass(calculated_mass, calculated_mass_err);
  float calculated_pt;
  float calculated_pt_err;
  mother.GetPt(calculated_pt, calculated_pt_err);

  float min_mass = isIntermediate ? m_config.intermediateMassRange[intermediateNumber].first : m_config.motherMinMass;
  float max_mass = isIntermediate ? m_config.intermediateMassRange[intermediateNumber].second : m_config.motherMaxMass;
  float min_pt = isIntermediate ? m_config.intermediateMinPt[intermediateNumber] : m_config.motherMinPt;

  float max_vertex_volume = isIntermediate ? m_config.intermediateMaxVertexVolume[intermediateNumber] : m_config.motherMaxVertexVolume;

  bool goodCandidate = KFParticle_util::isInRange(min_mass, calculated_mass, max_mass) &&
                       calculated_pt >= min_pt &&
                       daughterMassCheck &&
                       chargeCheck &&
                       KFParticle_util::calculateEllipsoidVolume(mother) <= max_vertex_volume;

  std::vector<int> crossings;
  for (int i = 0; i < nTracks; ++i)
  {
    std::vector<int> daughterCrossings = getParticleCrossings(vDaughters[i]);
    crossings.insert(crossings.end(), daughterCrossings.begin(), daughterCrossings.end());
  }
  KFParticle_util::removeDuplicates(crossings);

  if (goodCandidate && m_config.bunchCrossingMode != BunchCrossingMode::Any)
  {
    const bool sameCrossing = crossings.size() == 1;
    if (!crossingModeAccepts(m_config.bunchCrossingMode, sameCrossing))
    {
      goodCandidate = false;
    }

    if (m_config.verbosity >= 11)
    {
      KFParticle_util::printSelectionCheck("", "All tracks are from the same BC", "Tracks are from different BC", "", sameCrossing);
    }
  }

  if (isIntermediate && goodCandidate)
  {
    mother.SetId(m_next_intermediate_id);
    m_intermediate_crossings[m_next_intermediate_id] = crossings;
    --m_next_intermediate_id;
  }

  // Check the requirements of an intermediate states against this mother and re-do goodCandidate
  if (goodCandidate && m_config.hasIntermediates && !isIntermediate)  // The decay has intermediate states and we are now looking at the mother
  {
    for (int k = 0; k < m_config.numIntermediateStates; ++k)
    {
      float intermediate_DIRA = KFParticle_util::eventDIRA(vDaughters[k], mother);
      float intermediate_FDchi2 = KFParticle_util::flightDistanceChi2(vDaughters[k], mother);
      if (intermediate_DIRA < m_config.intermediateMinDIRA[k] ||
          intermediate_FDchi2 < m_config.intermediateMinFDChi2[k])
      {
        goodCandidate = false;
      }

      // Decay length and time of the intermediate state from the decay vertex of the mother, calculated in the same
      // way as for the mother in constrainToVertex. The intermediate is refitted to the mother vertex on a temporary
      // copy (SetProductionVertex changes the particle), so neither the intermediate nor the mother is altered
      const bool cutOnIntermediateDecay = k < (int) m_config.intermediateDecayLengthRange.size() || k < (int) m_config.intermediateDecayLengthRangeXY.size() || k < (int) m_config.intermediateDecayTimeRange.size() || k < (int) m_config.intermediateDecayTimeRangeXY.size();
      if (goodCandidate && cutOnIntermediateDecay)
      {
        KFParticle intermediateCopy = vDaughters[k];
        intermediateCopy.SetProductionVertex(mother);
        intermediateCopy.TransportToDecayVertex();

        float intermediate_decayTime;
        float intermediate_decayTimeErr;
        float intermediate_decayLength;
        float intermediate_decayLengthErr;
        float intermediate_decayLength_xy;
        float intermediate_decayLengthErr_xy;

        intermediateCopy.GetLifeTime(intermediate_decayTime, intermediate_decayTimeErr);
        intermediateCopy.GetDecayLength(intermediate_decayLength, intermediate_decayLengthErr);
        intermediateCopy.GetDecayLengthXY(intermediate_decayLength_xy, intermediate_decayLengthErr_xy);
        float intermediate_decayTime_xy = intermediateCopy.GetPseudoProperDecayTime(mother, intermediateCopy.GetMass());

        intermediate_decayTime /= KFParticle_util::speedOfLight;
        intermediate_decayTime_xy /= KFParticle_util::speedOfLight;  // As for the mother, the pseudo-proper decay time is returned as a length (c*tau)

        const std::pair<float, float> noCut(-std::numeric_limits<float>::max(), std::numeric_limits<float>::max());
        auto rangeOf = [&noCut, k](const std::vector<std::pair<float, float>> &ranges)
        { return k < (int) ranges.size() ? ranges[k] : noCut; };
        const auto lengthRange = rangeOf(m_config.intermediateDecayLengthRange);
        const auto lengthRange_xy = rangeOf(m_config.intermediateDecayLengthRangeXY);
        const auto timeRange = rangeOf(m_config.intermediateDecayTimeRange);
        const auto timeRange_xy = rangeOf(m_config.intermediateDecayTimeRangeXY);

        goodCandidate = KFParticle_util::isInRange(lengthRange.first, intermediate_decayLength, lengthRange.second) &&
                        KFParticle_util::isInRange(lengthRange_xy.first, intermediate_decayLength_xy, lengthRange_xy.second) &&
                        KFParticle_util::isInRange(timeRange.first, intermediate_decayTime, timeRange.second) &&
                        KFParticle_util::isInRange(timeRange_xy.first, intermediate_decayTime_xy, timeRange_xy.second);

        if (m_config.verbosity >= 11)
        {
          KFParticle_util::printSelectionCheck("Intermediate Decay Length", lengthRange.first, intermediate_decayLength, lengthRange.second);
          KFParticle_util::printSelectionCheck("Intermediate Decay Length xy", lengthRange_xy.first, intermediate_decayLength_xy, lengthRange_xy.second);
          KFParticle_util::printSelectionCheck("Intermediate Decay Time", timeRange.first, intermediate_decayTime, timeRange.second);
          KFParticle_util::printSelectionCheck("Intermediate Decay Time xy", timeRange_xy.first, intermediate_decayTime_xy, timeRange_xy.second);
        }
      }

      if (m_config.verbosity >= 10)
      {
        KFParticle_util::printSelectionCheck("", "Accepted", "Rejected", "the intermediate selection", goodCandidate);
        if (m_config.verbosity >= 11)
        {
          KFParticle_util::printSelectionCheck("Intermediate DIRA", m_config.intermediateMinDIRA[k], intermediate_DIRA, std::numeric_limits<float>::max());
          KFParticle_util::printSelectionCheck("Intermediate FD chi^2", m_config.intermediateMinFDChi2[k], intermediate_FDchi2, std::numeric_limits<float>::max());
        }
      }
    }
  }

  if (m_config.verbosity >= 10)
  {
    KFParticle_util::printSelectionCheck("", "Accepted", "Rejected", "the mother selection", goodCandidate);
    if (m_config.verbosity >= 11)
    {
      KFParticle_util::printSelectionCheck("Vertex charge is", "right", "wrong", "", chargeCheck);
      KFParticle_util::printSelectionCheck("Invariant Mass", min_mass, calculated_mass, max_mass);
      KFParticle_util::printSelectionCheck("Mother pT", min_pt, calculated_pt, std::numeric_limits<float>::max());
      KFParticle_util::printSelectionCheck("Mother SV volume", 0., KFParticle_util::calculateEllipsoidVolume(mother), max_vertex_volume);
    }
  }
  return std::make_tuple(mother, goodCandidate);
}

bool KFParticle_candidateSelection::constrainToVertex(const KFParticle &particle, const KFParticle &vertex) const
{
  // The candidate passes if every cut below passes, and each cut is on a quantity that does not depend on the others. So the cuts are
  // tested from the cheapest quantity to the most expensive one, and the function returns at the first failure instead of
  // calculating everything first. The printout needs every value, so it evaluates all of them
  const bool lazy = m_config.verbosity < 10;
  bool goodCandidate = true;

  const float notCalculated = std::numeric_limits<float>::quiet_NaN();
  float calculated_PV_dca = notCalculated;
  float calculated_PV_dca_xy = notCalculated;
  float calculated_PV_dca_stddev = notCalculated;
  float calculated_PV_dca_stddev_xy = notCalculated;
  float calculated_dira = notCalculated;
  float calculated_dira_xy = notCalculated;
  float calculated_fdchi2 = notCalculated;
  float calculated_decayTime = notCalculated;
  float calculated_decayTime_xy = notCalculated;
  float calculated_decayLength = notCalculated;
  float calculated_decayLength_xy = notCalculated;
  float calculated_decay_time_significance = notCalculated;
  float calculated_decay_length_significance = notCalculated;
  float calculated_decay_length_xy_significance = notCalculated;

  // The vertex distances and the direction angles
  calculated_PV_dca = particle.GetDistanceFromVertex(vertex);
  goodCandidate = goodCandidate && calculated_PV_dca <= m_config.motherMaxPVDCA;
  if (lazy && !goodCandidate)
  {
    return false;
  }

  calculated_PV_dca_xy = std::abs(particle.GetDistanceFromVertexXY(vertex));
  goodCandidate = goodCandidate && calculated_PV_dca_xy <= m_config.motherMaxPVDCAXY;
  if (lazy && !goodCandidate)
  {
    return false;
  }

  calculated_dira = KFParticle_util::eventDIRA(particle, vertex);
  goodCandidate = goodCandidate && KFParticle_util::isInRange(m_config.motherMinDIRA, calculated_dira, m_config.motherMaxDIRA);
  if (lazy && !goodCandidate)
  {
    return false;
  }

  calculated_dira_xy = KFParticle_util::eventDIRA(particle, vertex, false);
  goodCandidate = goodCandidate && KFParticle_util::isInRange(m_config.motherMinDIRAXY, calculated_dira_xy, m_config.motherMaxDIRAXY);
  if (lazy && !goodCandidate)
  {
    return false;
  }

  // The significances of the vertex distances
  calculated_PV_dca_stddev = particle.GetDeviationFromVertex(vertex);
  goodCandidate = goodCandidate && calculated_PV_dca_stddev <= m_config.motherMaxPVDCAStdDev;
  if (lazy && !goodCandidate)
  {
    return false;
  }

  calculated_PV_dca_stddev_xy = particle.GetDeviationFromVertexXY(vertex);
  goodCandidate = goodCandidate && calculated_PV_dca_stddev_xy <= m_config.motherMaxPVDCAStdDevXY;
  if (lazy && !goodCandidate)
  {
    return false;
  }

  calculated_fdchi2 = KFParticle_util::flightDistanceChi2(particle, vertex);
  goodCandidate = goodCandidate && calculated_fdchi2 >= m_config.motherMinFDChi2;
  if (lazy && !goodCandidate)
  {
    return false;
  }

  // The decay length and time, which need the particle refitted to the vertex
  KFParticle particleCopy = particle;
  particleCopy.SetProductionVertex(vertex);
  particleCopy.TransportToDecayVertex();

  float calculated_decayTimeErr;
  float calculated_decayLengthErr;
  float calculated_decayLengthErr_xy;

  particleCopy.GetLifeTime(calculated_decayTime, calculated_decayTimeErr);
  particleCopy.GetDecayLength(calculated_decayLength, calculated_decayLengthErr);
  particleCopy.GetDecayLengthXY(calculated_decayLength_xy, calculated_decayLengthErr_xy);

  calculated_decayTime_xy = particleCopy.GetPseudoProperDecayTime(vertex, particleCopy.GetMass());

  calculated_decay_time_significance = calculated_decayTime / calculated_decayTimeErr;
  calculated_decay_length_significance = calculated_decayLength / calculated_decayLengthErr;
  calculated_decay_length_xy_significance = calculated_decayLength_xy / calculated_decayLengthErr_xy;

  calculated_decayTime /= KFParticle_util::speedOfLight;
  calculated_decayTime_xy /= KFParticle_util::speedOfLight;  // The pseudo-proper decay time is returned as a length (c*tau), convert it to a time like the 3D one

  goodCandidate = goodCandidate &&
                  calculated_decay_time_significance >= m_config.motherMinDecayTimeSignificance &&
                  calculated_decay_length_significance >= m_config.motherMinDecayLengthSignificance &&
                  calculated_decay_length_xy_significance >= m_config.motherMinDecayLengthSignificanceXY &&
                  KFParticle_util::isInRange(m_config.motherMinDecayTime, calculated_decayTime, m_config.motherMaxDecayTime) &&
                  KFParticle_util::isInRange(m_config.motherMinDecayTimeXY, calculated_decayTime_xy, m_config.motherMaxDecayTimeXY) &&
                  KFParticle_util::isInRange(m_config.motherMinDecayLength, calculated_decayLength, m_config.motherMaxDecayLength) &&
                  KFParticle_util::isInRange(m_config.motherMinDecayLengthXY, calculated_decayLength_xy, m_config.motherMaxDecayLengthXY);

  if (m_config.verbosity >= 10)
  {
    KFParticle_util::printSelectionCheck("", "Passed", "Failed", "the PV constraint", goodCandidate);
    if (m_config.verbosity >= 11)
    {
      KFParticle_util::printSelectionCheck("Mother DIRA", m_config.motherMinDIRA, calculated_dira, m_config.motherMaxDIRA);
      KFParticle_util::printSelectionCheck("Mother DIRA xy", m_config.motherMinDIRAXY, calculated_dira_xy, m_config.motherMaxDIRAXY);
      KFParticle_util::printSelectionCheck("Mother FD chi^2", m_config.motherMinFDChi2, calculated_fdchi2, std::numeric_limits<float>::max());
      KFParticle_util::printSelectionCheck("Mother PV DCA", 0, calculated_PV_dca, m_config.motherMaxPVDCA);
      KFParticle_util::printSelectionCheck("Mother PV DCA Std. Dev.", 0., calculated_PV_dca_stddev, m_config.motherMaxPVDCAStdDev);
      KFParticle_util::printSelectionCheck("Mother PV DCA xy", 0., calculated_PV_dca_xy, m_config.motherMaxPVDCAXY);
      KFParticle_util::printSelectionCheck("Mother PV DCA xy Std. Dev.", 0., calculated_PV_dca_stddev_xy, m_config.motherMaxPVDCAStdDevXY);
      KFParticle_util::printSelectionCheck("Mother Decay Time", m_config.motherMinDecayTime, calculated_decayTime, m_config.motherMaxDecayTime);
      KFParticle_util::printSelectionCheck("Mother Decay Time Significance", m_config.motherMinDecayTimeSignificance, calculated_decay_time_significance, std::numeric_limits<float>::max());
      KFParticle_util::printSelectionCheck("Mother Decay Time xy", m_config.motherMinDecayTimeXY, calculated_decayTime_xy, m_config.motherMaxDecayTimeXY);
      KFParticle_util::printSelectionCheck("Mother Decay Length", m_config.motherMinDecayLength, calculated_decayLength, m_config.motherMaxDecayLength);
      KFParticle_util::printSelectionCheck("Mother Decay Length Significance", m_config.motherMinDecayLengthSignificance, calculated_decay_length_significance, std::numeric_limits<float>::max());
      KFParticle_util::printSelectionCheck("Mother Decay Length xy", m_config.motherMinDecayLengthXY, calculated_decayLength_xy, m_config.motherMaxDecayLengthXY);
      KFParticle_util::printSelectionCheck("Mother Decay Length xy Significance", m_config.motherMinDecayLengthSignificanceXY, calculated_decay_length_xy_significance, std::numeric_limits<float>::max());
    }
  }
  return goodCandidate;
}

bool KFParticle_candidateSelection::passesVertexConstraint(const KFParticle &candidate, KFParticle vDaughters[], int nTracks, const KFParticle &vertex, bool isIntermediate) const
{
  if (!m_config.constrainToPrimaryVertex || isIntermediate)
  {
    return true;
  }

  if (m_config.requireTrackVertexBunchCrossingMatch && m_config.bunchCrossingMode != BunchCrossingMode::Mixed)
  {
    if (!checkTrackAndVertexMatch(vDaughters, nTracks, vertex))
    {
      return false;
    }
  }

  return constrainToVertex(candidate, vertex);
}

std::tuple<KFParticle, bool> KFParticle_candidateSelection::getCombination(KFParticle vDaughters[], int daughterOrder[], const KFParticle &vertex, bool isIntermediate, int intermediateNumber, int nTracks, bool constrainMass, float requiredChargeMassSum, PHCompositeNode *topNode)
{
  auto [candidate, isGoodCandidate] = buildMother(vDaughters, daughterOrder, isIntermediate, intermediateNumber, nTracks, constrainMass, requiredChargeMassSum, topNode);

  if (isGoodCandidate)
  {
    isGoodCandidate = passesVertexConstraint(candidate, vDaughters, nTracks, vertex, isIntermediate);
  }
  return std::make_tuple(candidate, isGoodCandidate);
}

bool KFParticle_candidateSelection::init_dEdx_fits()
{
  const std::string dedx_fitparams = m_config.useLocalPIDFile ? m_config.localPIDFilename : CDBInterface::instance()->getUrl("TPC_DEDX_FITPARAM");

  std::cout << __FILE__ << " [INFO] - opening dE/dx fits " << dedx_fitparams << std::endl;

  TFile *filefit = TFile::Open(dedx_fitparams.c_str());

  if (!filefit || !filefit->IsOpen())
  {
    std::cout << __FILE__ << " [WARNING] - can't open dE/dx fits " << dedx_fitparams << std::endl;
    return false;
  }

  if (m_config.useLocalPIDFile)
  {
    // new method is independent of charge
    filefit->GetObject("pi_band", f_pion_plus);
    filefit->GetObject("K_band", f_kaon_plus);
    filefit->GetObject("p_band", f_proton_plus);
    filefit->GetObject("pi_band", f_pion_minus);
    filefit->GetObject("K_band", f_kaon_minus);
    filefit->GetObject("p_band", f_proton_minus);
  }
  else
  {
    filefit->GetObject("f_piband", f_pion_plus);
    filefit->GetObject("f_Kband", f_kaon_plus);
    filefit->GetObject("f_pband", f_proton_plus);
    filefit->GetObject("f_piminus_band", f_pion_minus);
    filefit->GetObject("f_Kminus_band", f_kaon_minus);
    filefit->GetObject("f_pbar_band", f_proton_minus);
  }

  // Only the bands of the species in the decay are needed, for both charges: a track of either charge can be tried
  // as any of them. Electrons use the pion bands. A band of a species the decay doesn't use may be missing.
  bool needPion = false;
  bool needKaon = false;
  bool needProton = false;
  for (const std::string &name : m_config.daughterNames)
  {
    const int pdg = std::abs(KFParticle_util::getParticleID(name));
    needPion = needPion || pdg == 11 || pdg == 211;
    needKaon = needKaon || pdg == 321;
    needProton = needProton || pdg == 2212;
  }
  if ((needPion && (!f_pion_plus || !f_pion_minus)) ||
      (needKaon && (!f_kaon_plus || !f_kaon_minus)) ||
      (needProton && (!f_proton_plus || !f_proton_minus)))
  {
    std::cerr << "KFParticle: " << dedx_fitparams << " lacks a dE/dx band for a particle in the decay" << std::endl;
    return false;
  }

  // DEDXSTAB (disabled: part of the dedxStabilizer integration, not in coresoftware)
  /*
  // explicit gates (lower / upper dE/dx vs |p|) in a local PID file
  m_explicitGates = false;
  gateMap.clear();
  if (m_config.useLocalPIDFile)
  {
    bool all = true;
    for (const auto &[pdg, sp] : std::vector<std::pair<int, std::string>>{{211, "pi"}, {321, "K"}, {2212, "p"}})
    {
      TF1 *lo = nullptr;
      TF1 *hi = nullptr;
      filefit->GetObject((sp + "_lo").c_str(), lo);
      filefit->GetObject((sp + "_hi").c_str(), hi);
      const bool needed = (pdg == 211 && needPion) || (pdg == 321 && needKaon) || (pdg == 2212 && needProton);
      if (lo && hi)
      {
        gateMap[pdg] = {lo, hi};
      }
      else if (needed)
      {
        all = false;
      }
    }
    m_explicitGates = all && !gateMap.empty();
    if (m_explicitGates)
    {
      gateMap[11] = gateMap[211];  // electrons use the pion gates, as they use the pion band
      std::cout << __FILE__ << " [INFO] - explicit dE/dx gates (lower/upper vs |p|) from " << dedx_fitparams << std::endl;
    }
  }
  */

  pidMap.emplace(-11, f_pion_plus);
  pidMap.emplace(211, f_pion_plus);
  pidMap.emplace(321, f_kaon_plus);
  pidMap.emplace(2212, f_proton_plus);
  pidMap.emplace(11, f_pion_minus);
  pidMap.emplace(-211, f_pion_minus);
  pidMap.emplace(-321, f_kaon_minus);
  pidMap.emplace(-2212, f_proton_minus);

  return true;
}

double KFParticle_candidateSelection::get_dEdx_fitValue(float momentum, int PID) const
{
  return pidMap.at(PID)->Eval(momentum);
}

KFParticle_candidateSelection::VertexCrossing KFParticle_candidateSelection::findVertexCrossing(const KFParticle &vertex) const
{
  // The result depends only on the vertex and on the event, so it is kept until the next event. A NaN in the key would break the ordering of the map
  const std::tuple<int, float, float, float> key{vertex.Id(), vertex.GetX(), vertex.GetY(), vertex.GetZ()};
  const bool cacheable = !std::isnan(vertex.GetX()) && !std::isnan(vertex.GetY()) && !std::isnan(vertex.GetZ());
  if (cacheable)
  {
    const auto cached = m_vertexCrossingCache.find(key);
    if (cached != m_vertexCrossingCache.end())
    {
      return cached->second;
    }
  }

  VertexCrossing result;
  result.valid = true;

  int vertexCrossing = std::numeric_limits<int>::min();

  float obtained_vertex[3] = {0, 0, std::numeric_limits<float>::lowest()};
  float kfp_vertex[3] = {vertex.GetX(), vertex.GetY(), vertex.GetZ()};

  // True if the two positions agree to within 1e-6 cm in every coordinate
  auto vertexToleranceCheck = [](float vertexMap_pos[3], float kfp_vertex_pos[3])
  {
    constexpr float epsilon = 1e-6F;
    for (unsigned int i = 0; i < 3; ++i)
    {
      if (std::abs(vertexMap_pos[i] - kfp_vertex_pos[i]) > epsilon)
      {
        return false;
      }
    }
    return true;
  };

  // Takes the crossing of a DST vertex at the position of the KFParticle vertex (MBD: z only, x and y stay 0)
  auto matchCrossing = [&](const Vertex *dstVertex)
  {
    if (!KFParticle_util::isMbdVertex(dstVertex))
    {
      obtained_vertex[0] = dstVertex->get_x();
      obtained_vertex[1] = dstVertex->get_y();
    }
    obtained_vertex[2] = dstVertex->get_z();
    if (vertexToleranceCheck(obtained_vertex, kfp_vertex))
    {
      vertexCrossing = dstVertex->get_beam_crossing();
    }
  };

  if (m_config.dontUseGlobalVertex)
  {
    const Vertex *dstVertex = KFParticle_util::findDstVertex(m_nodes.dstVertices, vertex.Id());
    if (!dstVertex)
    {
      result.valid = false;
    }
    else
    {
      matchCrossing(dstVertex);
    }
  }
  else
  {
    const GlobalVertex *globalVertex = m_nodes.globalVertexMap->get(vertex.Id());
    GlobalVertex::VTXTYPE whichVtx = m_config.useMbdVertex ? GlobalVertex::MBD : GlobalVertex::SVTX;

    if (!globalVertex || globalVertex->find_vertexes(whichVtx) == globalVertex->end_vertexes())
    {
      result.valid = false;
    }
    else
    {
      const auto &svtxvertexvector = globalVertex->find_vertexes(whichVtx)->second;

      for (const auto &gvertex : svtxvertexvector)
      {
        const Vertex *dstVertex = KFParticle_util::findDstVertex(m_nodes.dstVertices, gvertex->get_id());
        if (!dstVertex)
        {
          continue;
        }
        matchCrossing(dstVertex);
      }
    }
  }

  result.crossing = vertexCrossing;

  if (cacheable)
  {
    m_vertexCrossingCache.emplace(key, result);
  }
  return result;
}

bool KFParticle_candidateSelection::crossingsMatchVertex(const std::vector<int> &crossings, const KFParticle &vertex) const
{
  if (m_config.useFakePrimaryVertex)  // Fake PV has no crossing and should always match to a track
  {
    return true;
  }

  const VertexCrossing vertexCrossing = findVertexCrossing(vertex);
  if (!vertexCrossing.valid)
  {
    return false;
  }

  return std::all_of(crossings.begin(), crossings.end(), [&](const int crossing)
                     { return crossing == vertexCrossing.crossing; });
}

bool KFParticle_candidateSelection::checkTrackAndVertexMatch(KFParticle vDaughters[], int nTracks, const KFParticle &vertex) const
{
  if (m_config.useFakePrimaryVertex)  // Fake PV has no crossing and should always match to a track
  {
    return true;
  }

  const VertexCrossing vertexCrossing = findVertexCrossing(vertex);
  if (!vertexCrossing.valid)
  {
    return false;
  }

  for (int i = 0; i < nTracks; ++i)
  {
    for (const int trackCrossing : getParticleCrossings(vDaughters[i]))
    {
      if (trackCrossing != vertexCrossing.crossing)
      {
        return false;  // no point checking remaining tracks
      }
    }
  }

  return true;
}
