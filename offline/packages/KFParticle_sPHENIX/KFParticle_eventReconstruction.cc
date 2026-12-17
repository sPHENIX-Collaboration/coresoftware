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

#include "KFParticle_eventReconstruction.h"
#include "KFParticle_candidateSelection.h"
#include "KFParticle_util.h"

// KFParticle stuff
#include <KFParticle.h>

#include <algorithm>
#include <cassert>
#include <cstddef>   // for size_t
#include <cstdlib>   // for std::abs(int)
#include <iterator>  // for begin, distance, end
#include <map>
#include <memory>   // for allocator_traits<>::value_type
#include <numeric>  // for iota
#include <set>
#include <string>   // for string
#include <tuple>    // for tie, tuple
#include <utility>  // for pair
#include <vector>

#include <iostream>

namespace
{
  // pi+ pdgid = 211, pi- pdgid = -211
  // e+ pdgid = -11, e- pdgid = 11
  // mu+ pdgid = -13, mu- pdgid = 13
  // tau+ pdgid = -15, tau- pdgid = 15
  const std::set<int> chargedLeptonPDGIDs = {11, 13, 15};
}  // namespace

namespace
{
  // Copy of track with the mass and PDG ID for hypothesis pid. A charged track gets q * pid
  // (sign flipped for charged leptons, so e-/mu- keep a positive PDG code); a neutral track gets pid.
  KFParticle withAssignedPID(KFParticle &track, int pid)
  {
    double mass = -1;
    int pdg = 0;
    if ((Int_t) track.GetQ() != 0)
    {
      mass = KFParticle_util::getParticleMass((Int_t) track.GetQ() * pid);
      pdg = (Int_t) track.GetQ() * pid;

      if (chargedLeptonPDGIDs.contains(std::abs(pdg)))
      {
        pdg *= -1;
      }
    }
    else
    {
      mass = KFParticle_util::getParticleMass(pid);
      pdg = pid;
    }
    KFParticle particle;
    particle.Create(track.Parameters(), track.CovarianceMatrix(), (Int_t) track.GetQ(), mass);
    particle.NDF() = track.GetNDF();
    particle.Chi2() = track.GetChi2();
    particle.SetId(track.Id());
    particle.SetPDG(pdg);
    return particle;
  }
}  // namespace

/// KFParticle constructor
KFParticle_eventReconstruction::KFParticle_eventReconstruction(const KFParticle_Config &config)
  : KFParticle_candidateSelection(config)
  , m_config(config)
{
}

void KFParticle_eventReconstruction::createDecay(PHCompositeNode *topNode, std::vector<KFParticle> &selectedMother, std::vector<KFParticle> &selectedVertex,
                                                 std::vector<std::vector<KFParticle>> &selectedDaughters,
                                                 std::vector<std::vector<KFParticle>> &selectedIntermediates,
                                                 int &nPVs)
{
  const EventNodes nodes = eventNodes(topNode);
  startEvent(nodes);

  std::vector<KFParticle> primaryVertices;
  if (m_config.useFakePrimaryVertex)
  {
    // One primary vertex at the origin with no errors
    auto createFakePV = []()
    {
      float f_vertexParameters[6] = {0};

      float f_vertexCovariance[21] = {0};

      KFParticle kfp_vertex;
      kfp_vertex.Create(f_vertexParameters, f_vertexCovariance, 0, -1);
      kfp_vertex.NDF() = 0;
      kfp_vertex.Chi2() = 0;
      kfp_vertex.SetId(0);
      return kfp_vertex;
    };
    primaryVertices.push_back(createFakePV());
  }
  else
  {
    primaryVertices = KFParticle_util::makeAllPrimaryVertices(nodes.dstVertices, nodes.globalVertexMap, m_config);
  }

  std::vector<KFParticle> daughterParticles = makeAllDaughterParticles(nodes.trackMap);

  nPVs = primaryVertices.size();

  std::vector<int> goodTrackIndex(daughterParticles.size());
  std::iota(goodTrackIndex.begin(), goodTrackIndex.end(), 0);  // every track index, 0..n-1

  if (m_config.verbosity >= 10)
  {
    KFParticle_util::printSelectionCheck("Number of daughters passing state selection", daughterParticles.size());
    KFParticle_util::printSelectionCheck("Number of daughters passing track selection", goodTrackIndex.size());
    KFParticle_util::printSelectionCheck("Number of PVs passing selection", primaryVertices.size());
  }

  if (!m_config.hasIntermediates)
  {
    // A basic n-body decay without any intermediate particles such as D's or J/psi's
    const std::vector<std::vector<int>> goodTracksThatMeet = findAllProngs(daughterParticles, goodTrackIndex, m_config.numTracks, primaryVertices);

    if (m_config.verbosity >= 10)
    {
      KFParticle_util::printSelectionCheck("Number of SVs passing selection", goodTracksThatMeet.size());
    }

    getCandidateDecay(selectedMother, selectedVertex, selectedDaughters, daughterParticles,
                      goodTracksThatMeet, primaryVertices, 0, m_config.numTracks, false, 0, true, topNode);
  }
  else
  {
    buildChain(selectedMother, selectedVertex, selectedDaughters, selectedIntermediates, daughterParticles, goodTrackIndex, primaryVertices, topNode);
  }
}

/*
 *  This function is used to build a more complicated decay with intermediate particles such as D's or J/psi's
 */
void KFParticle_eventReconstruction::buildChain(std::vector<KFParticle> &selectedMotherAdv,
                                                std::vector<KFParticle> &selectedVertexAdv,
                                                std::vector<std::vector<KFParticle>> &selectedDaughtersAdv,
                                                std::vector<std::vector<KFParticle>> &selectedIntermediatesAdv,
                                                const std::vector<KFParticle> &daughterParticlesAdv,
                                                const std::vector<int> &goodTrackIndexAdv,
                                                const std::vector<KFParticle> &primaryVerticesAdv, PHCompositeNode *topNode)
{
  int track_start = 0;
  int track_stop = m_config.numTracksFromIntermediate[0];
  std::vector<KFParticle> goodCandidates;
  std::vector<KFParticle> goodVertex;
  std::vector<std::vector<KFParticle>> goodDaughters(m_config.numTracks);
  std::vector<std::vector<KFParticle>> goodIntermediates(m_config.numIntermediateStates);
  std::vector<std::vector<KFParticle>> potentialIntermediates(m_config.numIntermediateStates);
  std::vector<std::vector<std::vector<KFParticle>>> potentialDaughters(m_config.numIntermediateStates);
  for (int i = 0; i < m_config.numIntermediateStates; ++i)
  {
    std::vector<KFParticle> vertices;
    const std::vector<std::vector<int>> goodTracksThatMeet = findAllProngs(daughterParticlesAdv, goodTrackIndexAdv, m_config.numTracksFromIntermediate[i], primaryVerticesAdv);

    if (m_config.verbosity >= 10)
    {
      KFParticle_util::printSelectionCheck("Number of SVs passing selection", goodTracksThatMeet.size());
    }

    getCandidateDecay(potentialIntermediates[i], vertices, potentialDaughters[i], daughterParticlesAdv,
                      goodTracksThatMeet, primaryVerticesAdv, track_start, track_stop, true, i, m_config.constrainIntermediateMasses, topNode);
    if (i + 1 >= m_config.numIntermediateStates)
    {
      break;
    }
    track_start = track_stop;
    track_stop += m_config.numTracksFromIntermediate[i + 1];
    if (track_stop > m_config.numTracks)
    {
      break;
    }
  }

  // No mother is possible if a required intermediate has no candidates
  if (std::any_of(potentialIntermediates.begin(), potentialIntermediates.end(),
                  [](const std::vector<KFParticle> &v)
                  { return v.empty(); }))
  {
    return;
  }

  const int num_remaining_tracks = m_config.numTracksFromMother;
  const int num_tracks_used_by_intermediates = m_config.numTracks - num_remaining_tracks;
  const int num_mother_decay_products = m_config.numIntermediateStates + num_remaining_tracks;
  assert(num_mother_decay_products > 0);

  // Sum of charge x PDG mass over the mother's decay products: buildMother's charge/species check
  float requiredChargeMassSum = 0;
  for (int n = 0; n < m_config.numIntermediateStates; ++n)
  {
    requiredChargeMassSum += m_config.intermediateCharges[n] * KFParticle_util::getParticleMass(m_config.intermediateNames[n]);
  }

  for (int i = num_tracks_used_by_intermediates; i < m_config.numTracks; ++i)
  {
    requiredChargeMassSum += m_config.daughterCharges[i] * KFParticle_util::getParticleMass(m_config.daughterNames[i]);
  }

  // PDG codes of the mother's decay products, one row per distinct assignment of its own tracks. Built the first time
  // a pairing of intermediates gets that far (the permutations grow factorially with the mother's own tracks), then reused
  auto makeUniqueCombinations = [&]()
  {
    std::vector<std::vector<int>> uniqueCombinations;
    if (num_remaining_tracks != 0)
    {
      uniqueCombinations = findUniqueDaughterCombinations(num_tracks_used_by_intermediates, m_config.numTracks);  // Unique comb of remaining trackIDs

      for (auto &uniqueCombination : uniqueCombinations)
      {
        for (const auto &element_of_intermediate : m_config.intermediateNames)
        {
          uniqueCombination.insert(begin(uniqueCombination), KFParticle_util::getParticleID(element_of_intermediate));
        }
      }
    }
    else
    {
      std::vector<int> intermediate_id;
      intermediate_id.reserve(m_config.intermediateNames.size());
      for (const auto &element_of_intermediate : m_config.intermediateNames)
      {
        intermediate_id.push_back(KFParticle_util::getParticleID(element_of_intermediate));
      }
      uniqueCombinations.push_back(intermediate_id);
    }
    return uniqueCombinations;
  };
  std::vector<std::vector<int>> uniqueCombinations;  // never empty once built

  // Next combination of one index per list, counting like an odometer (last index fastest); false after the last one
  auto nextCombination = [](std::vector<unsigned int> &indices, const std::vector<std::vector<KFParticle>> &lists)
  {
    for (std::size_t i = indices.size(); i-- > 0;)
    {
      if (++indices[i] < lists[i].size())
      {
        return true;
      }
      indices[i] = 0;
    }
    return false;
  };

  // Checks the charge and the particle species given to the final-state tracks against the decay descriptor. 'assigned'
  // holds (charge, |PDG ID|) for each final-state track, ordered as the daughters of the descriptor: the tracks of each
  // intermediate state in turn, then the tracks coming straight from the mother. Within one parent the tracks can be in
  // any order, as the PID permutations are tried per track. Either every charge is as in the descriptor or, if the
  // charge conjugate is requested, every charge is flipped. Mixing the two (e.g. Lambda0 -> p- pi+ in
  // Xi- -> Lambda0 pi-) is rejected.
  auto finalStateMatchesDecay = [this](const std::vector<std::pair<int, int>> &assigned)
  {
    if (assigned.size() != m_config.daughterNames.size() || m_config.daughterCharges.size() != m_config.daughterNames.size())
    {
      return true;  // The descriptor is not available in the form needed, do not reject anything
    }

    std::vector<unsigned int> groupSizes;
    unsigned int tracksFromIntermediates = 0;
    for (int i = 0; i < m_config.numIntermediateStates && i < (int) m_config.numTracksFromIntermediate.size(); ++i)
    {
      groupSizes.push_back(m_config.numTracksFromIntermediate[i]);
      tracksFromIntermediates += m_config.numTracksFromIntermediate[i];
    }
    if (tracksFromIntermediates < assigned.size())
    {
      groupSizes.push_back(assigned.size() - tracksFromIntermediates);
    }

    bool matchesDescriptor = true;
    bool matchesConjugate = m_config.chargeConjugate;
    unsigned int first = 0;
    for (const auto &size : groupSizes)
    {
      std::vector<std::pair<int, int>> expected;
      std::vector<std::pair<int, int>> expectedConjugate;
      std::vector<std::pair<int, int>> found;
      for (unsigned int i = first; i < first + size && i < assigned.size(); ++i)
      {
        const int absPDG = std::abs(KFParticle_util::getParticleID(m_config.daughterNames[i]));
        expected.emplace_back(m_config.daughterCharges[i], absPDG);
        expectedConjugate.emplace_back(-m_config.daughterCharges[i], absPDG);
        found.push_back(assigned[i]);
      }
      std::sort(expected.begin(), expected.end());
      std::sort(expectedConjugate.begin(), expectedConjugate.end());
      std::sort(found.begin(), found.end());

      matchesDescriptor = matchesDescriptor && (found == expected);
      matchesConjugate = matchesConjugate && (found == expectedConjugate);
      first += size;
    }

    return matchesDescriptor || matchesConjugate;
  };

  // Every combination of one candidate per intermediate (each list is non-empty, see above), the last intermediate fastest
  std::vector<unsigned int> matchIterators(m_config.numIntermediateStates, 0);
  do
  {
    std::vector<KFParticle> finalTracks = potentialDaughters[0][matchIterators[0]];
    for (int j = 1; j < m_config.numIntermediateStates; ++j)
    {
      finalTracks.insert(finalTracks.end(), potentialDaughters[j][matchIterators[j]].begin(), potentialDaughters[j][matchIterators[j]].end());
    }

    // Skip combinations where intermediates share a track
    std::vector<int> trackIds;
    trackIds.reserve(finalTracks.size());
    for (const auto &track : finalTracks)
    {
      trackIds.push_back(track.Id());
    }
    std::sort(trackIds.begin(), trackIds.end());
    if (std::adjacent_find(trackIds.begin(), trackIds.end()) != trackIds.end())
    {
      continue;
    }

    std::vector<KFParticle> motherDecayProducts(num_mother_decay_products);
    for (int i = 0; i < m_config.numIntermediateStates; ++i)
    {
      motherDecayProducts[i] = potentialIntermediates[i][matchIterators[i]];
    }

    std::vector<std::vector<int>> listOfTracksToAppend;
    if (num_remaining_tracks != 0)
    {
      // The mother's own tracks must not reuse the intermediates' tracks (track ids are unique)
      std::set<int> intermediateTrackIds;
      for (int m = 0; m < num_tracks_used_by_intermediates; ++m)
      {
        intermediateTrackIds.insert(finalTracks[m].Id());
      }
      std::vector<int> goodTrackIndexAdv_withoutIntermediates = goodTrackIndexAdv;
      std::erase_if(goodTrackIndexAdv_withoutIntermediates, [&](int index)
                    { return intermediateTrackIds.contains(daughterParticlesAdv[index].Id()); });

      listOfTracksToAppend = appendTracksToIntermediates(motherDecayProducts.data(), daughterParticlesAdv, goodTrackIndexAdv_withoutIntermediates, num_remaining_tracks, primaryVerticesAdv);
    }
    else
    {
      listOfTracksToAppend.emplace_back();  // one pass with the intermediates alone
    }

    for (auto &n_tracks : listOfTracksToAppend)
    {
      for (int n_trackID = 0; n_trackID < num_remaining_tracks; ++n_trackID)
      {
        int mDP_trackElem = m_config.numIntermediateStates + n_trackID;
        int dP_trackElem = n_tracks[n_trackID];
        motherDecayProducts[mDP_trackElem] = daughterParticlesAdv[dP_trackElem];
      }

      if (uniqueCombinations.empty())
      {
        uniqueCombinations = makeUniqueCombinations();
      }
      // With no PV constraint every vertex gives the same candidate, and selecting by mass error the first vertex that passes the
      // constraint gives the same mass error as any later one (and wins the tie), so one vertex is enough in both cases
      const bool oneVertexIsEnough = !m_config.constrainToPrimaryVertex || m_config.selectMotherByMassError;

      for (auto &uniqueCombination : uniqueCombinations)
      {
        if (primaryVerticesAdv.empty())
        {
          continue;  // no vertex, no candidate
        }

        // The mother does not depend on the vertex, so it is built once and then tested against each vertex
        auto [candidate, isGood] = buildMother(motherDecayProducts.data(), uniqueCombination.data(),
                                               false, 0, num_mother_decay_products, m_config.constrainIntermediateMasses, requiredChargeMassSum, topNode);

        if (isGood)
        {
          // The charge and species of every final-state track must match the decay descriptor. The mother
          // check only sees the intermediate states (e.g. a neutral Lambda0), so on its own it cannot tell
          // Xi- -> Lambda0 (p+ pi-) pi- from Xi- -> Lambda0 (p- pi+) pi-
          std::vector<std::pair<int, int>> assigned;  // (charge, |PDG ID|) of each final-state track
          assigned.reserve(m_config.numTracks);
          for (int k = 0; k < num_tracks_used_by_intermediates; ++k)
          {
            assigned.emplace_back((int) finalTracks[k].GetQ(), std::abs(finalTracks[k].GetPDG()));
          }
          for (int k = 0; k < num_remaining_tracks; ++k)
          {
            const int slot = m_config.numIntermediateStates + k;
            assigned.emplace_back((int) motherDecayProducts[slot].GetQ(), std::abs(uniqueCombination[slot]));
          }
          isGood = finalStateMatchesDecay(assigned);
        }

        if (!isGood)
        {
          continue;
        }

        for (const auto &i_pv : primaryVerticesAdv)
        {
          if (!passesVertexConstraint(candidate, motherDecayProducts.data(), num_mother_decay_products, i_pv, false))
          {
            continue;
          }

          goodCandidates.push_back(candidate);
          goodVertex.push_back(i_pv);  // one per candidate, as selectBestCombination indexes it alongside goodCandidates
          for (int k = 0; k < m_config.numIntermediateStates; ++k)
          {
            goodIntermediates[k].push_back(motherDecayProducts[k]);
          }
          for (int k = 0; k < num_tracks_used_by_intermediates; ++k)
          {
            goodDaughters[k].push_back(finalTracks[k]);
          }
          for (int k = 0; k < num_remaining_tracks; ++k)
          {  // Need to deal with track mass and PID assignment for extra tracks
            int trackArrayID = k + m_config.numIntermediateStates;
            goodDaughters[k + num_tracks_used_by_intermediates].push_back(withAssignedPID(motherDecayProducts[trackArrayID], uniqueCombination[trackArrayID]));
          }

          if (oneVertexIsEnough)
          {
            break;
          }
        }
      }

      if (!goodCandidates.empty())
      {
        int bestCombinationIndex = selectBestCombination(false, goodCandidates, goodVertex);

        selectedMotherAdv.push_back(goodCandidates[bestCombinationIndex]);
        if (m_config.constrainToPrimaryVertex)
        {
          selectedVertexAdv.push_back(goodVertex[bestCombinationIndex]);
        }
        std::vector<KFParticle> intermediates;
        intermediates.reserve(m_config.numIntermediateStates);
        for (int i = 0; i < m_config.numIntermediateStates; ++i)
        {
          intermediates.push_back(goodIntermediates[i][bestCombinationIndex]);
        }
        selectedIntermediatesAdv.push_back(intermediates);
        std::vector<KFParticle> particles;
        particles.reserve(m_config.numTracks);
        for (int i = 0; i < m_config.numTracks; ++i)
        {
          particles.push_back(goodDaughters[i][bestCombinationIndex]);
        }
        selectedDaughtersAdv.push_back(particles);
      }
      goodCandidates.clear();
      goodVertex.clear();
      for (auto &v : goodIntermediates)
      {
        v.clear();
      }
      for (auto &v : goodDaughters)
      {
        v.clear();
      }
    }
  } while (nextCombination(matchIterators, potentialIntermediates));
}

void KFParticle_eventReconstruction::getCandidateDecay(std::vector<KFParticle> &selectedMotherCand,
                                                       std::vector<KFParticle> &selectedVertexCand,
                                                       std::vector<std::vector<KFParticle>> &selectedDaughtersCand,
                                                       const std::vector<KFParticle> &daughterParticlesCand,
                                                       const std::vector<std::vector<int>> &goodTracksThatMeetCand,
                                                       const std::vector<KFParticle> &primaryVerticesCand,
                                                       int n_track_start, int n_track_stop,
                                                       bool isIntermediate, int intermediateNumber, bool constrainMass, PHCompositeNode *topNode)
{
  int nTracks = n_track_stop - n_track_start;
  std::vector<std::vector<int>> uniqueCombinations = findUniqueDaughterCombinations(n_track_start, n_track_stop);
  std::vector<KFParticle> goodCandidates;
  std::vector<KFParticle> goodVertex;
  std::vector<std::vector<KFParticle>> goodDaughters(nTracks);
  bool fixToPV = m_config.constrainToPrimaryVertex && !isIntermediate;

  float requiredChargeMassSum = 0;
  for (int i = n_track_start; i < n_track_stop; ++i)
  {
    requiredChargeMassSum += m_config.daughterCharges[i] * KFParticle_util::getParticleMass(m_config.daughterNames[i]);
  }

  std::vector<KFParticle> daughterTracks(nTracks);   // every element is overwritten for each combination
  for (const auto &i_comb : goodTracksThatMeetCand)  // Loop over all good track combinations
  {
    for (int i_track = 0; i_track < nTracks; ++i_track)
    {
      daughterTracks[i_track] = daughterParticlesCand[i_comb[i_track]];
    }  // Build array of the good tracks in that combination

    // With no PV constraint every vertex gives the same candidate, and selecting by mass error the first vertex that passes the
    // constraint gives the same mass error as any later one (and wins the tie), so one vertex is enough in both cases
    const bool oneVertexIsEnough = !fixToPV || m_config.selectMotherByMassError;

    for (auto &uniqueCombination : uniqueCombinations)  // Loop over unique track PID assignments
    {
      if (primaryVerticesCand.empty())
      {
        continue;  // no vertex, no candidate
      }

      int *PDGIDofFirstParticleInCombination = uniqueCombination.data();

      // The mother does not depend on the vertex, so it is built once and then tested against each vertex
      auto [candidate, isGood] = buildMother(daughterTracks.data(), PDGIDofFirstParticleInCombination,
                                             isIntermediate, intermediateNumber, nTracks, constrainMass, requiredChargeMassSum, topNode);

      if (isIntermediate && isGood)
      {
        float min_PV_dca = 0;
        float min_PV_dca_stddev = 0;
        float min_PV_dca_xy = 0;
        float min_PV_dca_stddev_xy = 0;
        calcMinPV_DCA(candidate, primaryVerticesCand, min_PV_dca, min_PV_dca_stddev);
        calcMinPV_DCA(candidate, primaryVerticesCand, min_PV_dca_xy, min_PV_dca_stddev_xy, false);
        const int n = intermediateNumber;
        isGood = KFParticle_util::isInRange(m_config.intermediateMinPVDCA[n], min_PV_dca, m_config.intermediateMaxPVDCA[n]) &&
                 KFParticle_util::isInRange(m_config.intermediateMinPVDCAStdDev[n], min_PV_dca_stddev, m_config.intermediateMaxPVDCAStdDev[n]) &&
                 KFParticle_util::isInRange(m_config.intermediateMinPVDCAXY[n], min_PV_dca_xy, m_config.intermediateMaxPVDCAXY[n]) &&
                 KFParticle_util::isInRange(m_config.intermediateMinPVDCAStdDevXY[n], min_PV_dca_stddev_xy, m_config.intermediateMaxPVDCAStdDevXY[n]);
      }

      if (!isGood)
      {
        continue;
      }

      for (const auto &pv : primaryVerticesCand)  // Loop over all PVs in the event
      {
        if (!passesVertexConstraint(candidate, daughterTracks.data(), nTracks, pv, isIntermediate))
        {
          continue;
        }

        goodCandidates.push_back(candidate);
        goodVertex.push_back(pv);
        for (int i = 0; i < nTracks; ++i)
        {
          goodDaughters[i].push_back(withAssignedPID(daughterTracks[i], PDGIDofFirstParticleInCombination[i]));
        }

        if (oneVertexIsEnough)
        {
          break;
        }
      }
    }

    if (!goodCandidates.empty())
    {
      int bestCombinationIndex = selectBestCombination(isIntermediate, goodCandidates, goodVertex);

      selectedMotherCand.push_back(goodCandidates[bestCombinationIndex]);
      if (fixToPV)
      {
        selectedVertexCand.push_back(goodVertex[bestCombinationIndex]);
      }
      std::vector<KFParticle> particles;
      particles.reserve(nTracks);
      for (int i = 0; i < nTracks; ++i)
      {
        particles.push_back(goodDaughters[i][bestCombinationIndex]);
      }
      selectedDaughtersCand.push_back(particles);

      goodCandidates.clear();
      goodVertex.clear();
      for (auto &v : goodDaughters)
      {
        v.clear();
      }
    }
  }
}

int KFParticle_eventReconstruction::selectBestCombination(bool isIntermediate,
                                                          const std::vector<KFParticle> &possibleCandidates,
                                                          const std::vector<KFParticle> &possibleVertex) const
{
  const bool byMassError = !m_config.constrainToPrimaryVertex || isIntermediate || m_config.selectMotherByMassError;
  auto score = [&](unsigned int i) -> float
  {
    if (byMassError)
    {
      return possibleCandidates[i].GetErrMass();
    }
    return m_config.use2DMatching ? possibleCandidates[i].GetDeviationFromVertexXY(possibleVertex[i])
                                  : possibleCandidates[i].GetDeviationFromVertex(possibleVertex[i]);
  };

  int bestCombinationIndex = 0;
  float bestScore = score(0);
  for (unsigned int i = 1; i < possibleCandidates.size(); ++i)
  {
    const float thisScore = score(i);
    if (thisScore < bestScore)
    {
      bestScore = thisScore;
      bestCombinationIndex = i;
    }
  }
  return bestCombinationIndex;
}

std::vector<std::vector<int>> KFParticle_eventReconstruction::findUniqueDaughterCombinations(int start, int end) const
{
  std::vector<int> vect_permutations;
  std::vector<std::vector<int>> uniqueCombinations;
  std::map<int, int> daughterMap;
  for (int i = start; i < end; i++)
  {
    daughterMap.emplace(i, std::abs(KFParticle_util::getParticleID(m_config.daughterNames[i])));
    vect_permutations.push_back(i);
  }
  int *permutations = vect_permutations.data();

  do
  {
    std::vector<int> combination;
    combination.reserve((end - start));
    for (int i = 0; i < (end - start); i++)
    {
      combination.push_back(daughterMap.find(permutations[i])->second);
    }
    uniqueCombinations.push_back(combination);
  } while (std::next_permutation(permutations, permutations + vect_permutations.size()));

  KFParticle_util::removeDuplicates(uniqueCombinations);

  return uniqueCombinations;
}
