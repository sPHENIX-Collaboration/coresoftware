/**
 * This file is part of KFParticle package
 * Copyright (C) 2007-2019 FIAS Frankfurt Institute for Advanced Studies
 *               2007-2019 Goethe University of Frankfurt
 *               2007-2019 Ivan Kisel <I.Kisel@compeng.uni-frankfurt.de>
 *               2007-2019 Maksym Zyzak
 *
 * KFParticle is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * KFParticle is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#ifndef KFPARTICLESPHENIX_KFPARTICLEEVENTRECONSTRUCTION_H
#define KFPARTICLESPHENIX_KFPARTICLEEVENTRECONSTRUCTION_H

#include "KFParticle_candidateSelection.h"

#include <KFParticle.h>

#include <utility>  // for pair
#include <vector>

class KFParticle_eventReconstruction : public KFParticle_candidateSelection
{
 public:
  /// The config is owned by KFParticle_sPHENIX and is not yet constructed when this runs: pass it on, never read it here
  explicit KFParticle_eventReconstruction(const KFParticle_Config &config);
  KFParticle_eventReconstruction(const KFParticle_Config &&) = delete;  // the config must outlive this object, so no temporary

  ~KFParticle_eventReconstruction() override = default;

  /**
   * Starts the reconstruction chain
   *
   * @param selectedMother Input a vector and it will be filled with any mother candidates
   * @param selectedVertex Input a vector and it will be filled with the production vertex associated to your mother
   * @param selectedDaughters Input a vector and it will be filled with any tracks associated to your mother
   * @param selectedIntermediates Input a vector and it will be filled with any intermediate states associated to your mother
   */
  void createDecay(const KFParticle_eventNodes &nodes, std::vector<KFParticle> &selectedMother, std::vector<KFParticle> &selectedVertex,
                   std::vector<std::vector<KFParticle>> &selectedDaughters,
                   std::vector<std::vector<KFParticle>> &selectedIntermediates,
                   int &nPVs) const;

  /// Used to reconstruct simple decays with no intermediate states
  void buildBasicChain(std::vector<KFParticle> &selectedMotherBasic,
                       std::vector<KFParticle> &selectedVertexBasic,
                       std::vector<std::vector<KFParticle>> &selectedDaughtersBasic,
                       const std::vector<KFParticle> &daughterParticlesBasic,
                       const std::vector<int> &goodTrackIndexBasic,
                       KFParticle_eventData &eventData) const;

  /// Used to reconstruct more complicated decays with intermediate states
  void buildChain(std::vector<KFParticle> &selectedMotherAdv,
                  std::vector<KFParticle> &selectedVertexAdv,
                  std::vector<std::vector<KFParticle>> &selectedDaughtersAdv,
                  std::vector<std::vector<KFParticle>> &selectedIntermediatesAdv,
                  const std::vector<KFParticle> &daughterParticlesAdv,
                  const std::vector<int> &goodTrackIndexAdv,
                  KFParticle_eventData &eventData) const;

  /// Basic building block for event reconstruction and selection
  void getCandidateDecay(std::vector<KFParticle> &selectedMotherCand,
                         std::vector<KFParticle> &selectedVertexCand,
                         std::vector<std::vector<KFParticle>> &selectedDaughtersCand,
                         const std::vector<KFParticle> &daughterParticlesCand,
                         const std::vector<std::vector<int>> &goodTracksThatMeetCand,
                         int n_track_start, int n_track_stop,
                         bool isIntermediate, int intermediateNumber, bool constrainMass, KFParticle_eventData &eventData) const;

  /// Method to chose best candidate from a selection of common SV's
  int selectBestCombination(bool isIntermediate,
                            const std::vector<KFParticle> &possibleCandidates,
                            const std::vector<KFParticle> &possibleVertex) const;

 private:
  /// Unique |PDG ID| orderings of the daughters start..end-1 of the decay descriptor
  std::vector<std::vector<int>> findUniqueDaughterCombinations(int start, int end) const;

  /// Charges and species of the final-state tracks agree with the descriptor or its charge conjugate
  bool finalStateMatchesDecay(const std::vector<std::pair<int, int>> &assigned) const;

  const KFParticle_Config &m_config;
};

#endif  // KFPARTICLESPHENIX_KFPARTICLEEVENTRECONSTRUCTION_H
