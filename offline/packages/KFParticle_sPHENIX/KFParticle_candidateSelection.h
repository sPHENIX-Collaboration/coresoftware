/*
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

#ifndef KFPARTICLESPHENIX_KFPARTICLECANDIDATESELECTION_H
#define KFPARTICLESPHENIX_KFPARTICLECANDIDATESELECTION_H

#include "KFParticle_Config.h"
#include "KFParticle_util.h"

#include <dedxfitter/bethe_bloch.h>  // included here so inline functions are defined on user end

#include <KFParticle.h>

#include <TF1.h>

#include <map>  // for map
#include <string>
#include <tuple>  // for tuple
#include <vector>

class GlobalVertexMap;
class KFVertex;
class PHCompositeNode;
class SvtxTrack;
class SvtxTrackMap;

/**
 * Track, vertex and candidate building blocks for KFParticle_eventReconstruction, which is the only class that
 * derives from this one (KFParticle_sPHENIX inherits it through KFParticle_eventReconstruction).
 *
 *   protected: what the derived classes call
 *   private:   helpers used only inside this class
 */
class KFParticle_candidateSelection
{
 public:
  /// Used by KFParticle_sPHENIX. The config is owned there and is not yet constructed when this runs:
  /// store the reference only, never read through it here.
  explicit KFParticle_candidateSelection(const KFParticle_Config &config);
  KFParticle_candidateSelection(const KFParticle_Config &&) = delete;  // the config must outlive this object, so no temporary

  virtual ~KFParticle_candidateSelection() = default;

 protected:
  /// The DST nodes the reconstruction reads, fetched each event by createDecay. InitRun checks them, so the pointers are not checked again.
  struct EventNodes
  {
    const SvtxTrackMap *trackMap{nullptr};
    KFParticle_util::DstVertices dstVertices;         // MBD or SVTX vertices by id; empty with a fake PV
    const GlobalVertexMap *globalVertexMap{nullptr};  // nullptr with dontUseGlobalVertex or a fake PV
    std::vector<std::string> missing;                 // "<class> node <name>" for each required node not found
  };
  EventNodes eventNodes(PHCompositeNode *topNode) const;

  /// Starts a new event: keeps its nodes and forgets the intermediates of the previous event
  void startEvent(const EventNodes &nodes);

  std::vector<KFParticle> makeAllDaughterParticles(const SvtxTrackMap *trackMap) const;

  void calcMinPV_DCA(const KFParticle &track, const std::vector<KFParticle> &primaryVertices, float &minimumPV_DCA, float &minimumPV_DCA_stddev, bool do3D = true) const;

  /// Every set of nTracks tracks that passes the two-prong selection and then each N-prong step up to nTracks
  std::vector<std::vector<int>> findAllProngs(const std::vector<KFParticle> &daughterParticles, const std::vector<int> &goodTrackIndex, int nTracks, const std::vector<KFParticle> &primaryVertices) const;

  std::vector<std::vector<int>> appendTracksToIntermediates(KFParticle intermediateResonances[], const std::vector<KFParticle> &daughterParticles, const std::vector<int> &goodTrackIndex, int num_remaining_tracks, const std::vector<KFParticle> &primaryVertices) const;

  std::tuple<KFParticle, bool> getCombination(KFParticle vDaughters[], int daughterOrder[], const KFParticle &vertex,
                                              bool isIntermediate, int intermediateNumber, int nTracks, bool constrainMass, float requiredChargeMassSum, PHCompositeNode *topNode);

  /// The part of getCombination that does not depend on the primary vertex: the mother built from the daughters and its mass, pT,
  /// charge, vertex volume and bunch crossing selection. A caller with several PVs can build it once and then call passesVertexConstraint for each PV
  std::tuple<KFParticle, bool> buildMother(KFParticle vDaughters[], int daughterOrder[], bool isIntermediate, int intermediateNumber, int nTracks, bool constrainMass, float requiredChargeMassSum, PHCompositeNode *topNode);

  /// The part of getCombination that depends on the primary vertex: the track-vertex bunch crossing match and the PV constraint selection.
  /// True without checks unless the decay is constrained to the PV and the candidate is not an intermediate
  bool passesVertexConstraint(const KFParticle &candidate, KFParticle vDaughters[], int nTracks, const KFParticle &vertex, bool isIntermediate) const;

  /// Loads the dE/dx bands for the PID cut; false if the file can't be opened or a band is missing
  bool init_dEdx_fits();

 private:
  KFParticle makeParticle(const SvtxTrack *track) const;

  bool isGoodTrack(const KFParticle &particle, const std::vector<KFParticle> &primaryVertices) const;

  bool isTPConlyAtZeroCrossing(const KFParticle &track) const;

  std::vector<std::vector<int>> findTwoProngs(const std::vector<KFParticle> &daughterParticles, const std::vector<int> &goodTrackIndex, int nTracks, const std::vector<KFParticle> &primaryVertices) const;

  std::vector<std::vector<int>> findNProngs(const std::vector<KFParticle> &daughterParticles,
                                            const std::vector<int> &goodTrackIndex,
                                            const std::vector<std::vector<int>> &goodTracksThatMeet,
                                            int nRequiredTracks, unsigned int nProngs, const std::vector<KFParticle> &primaryVertices) const;

  bool constrainToVertex(const KFParticle &particle, const KFParticle &vertex) const;

  double get_dEdx_fitValue(float momentum, int PID) const;

  bool checkTrackAndVertexMatch(KFParticle vDaughters[], int nTracks, const KFParticle &vertex) const;

  /// The bunch crossing of a primary vertex as found in the DST vertex maps. It depends only on the vertex and the event, so it is looked up once per event
  struct VertexCrossing
  {
    bool valid{false};  // false: the vertex has no entry in the maps, so no track can match it
    int crossing{0};
  };
  VertexCrossing findVertexCrossing(const KFParticle &vertex) const;

  /// True if every crossing in the list is the crossing of the vertex (see checkTrackAndVertexMatch)
  bool crossingsMatchVertex(const std::vector<int> &crossings, const KFParticle &vertex) const;

  std::vector<int> getParticleCrossings(const KFParticle &particle) const;

  /// Vertex quality (chi2/nDoF) and radius selection, then isGoodTrack on every track; printout at verbosity >= 10
  bool passesSVselection(const KFVertex &vertex, const std::vector<KFParticle> &tracks, const std::string &label, const std::vector<KFParticle> &primaryVertices) const;

  const KFParticle_Config &m_config;

  // The event being reconstructed, set by startEvent
  EventNodes m_nodes;
  std::map<int, std::vector<int>> m_intermediate_crossings;  // each accepted intermediate (ids -2, -3, ...): its daughters' crossings
  int m_next_intermediate_id{-2};
  mutable std::map<std::tuple<int, float, float, float>, VertexCrossing> m_vertexCrossingCache;  // by (id, x, y, z) of the PV, emptied by startEvent

  // dE/dx fit bands, loaded by init_dEdx_fits (usePID)
  TF1 *f_pion_plus{nullptr};
  TF1 *f_kaon_plus{nullptr};
  TF1 *f_proton_plus{nullptr};
  TF1 *f_pion_minus{nullptr};
  TF1 *f_kaon_minus{nullptr};
  TF1 *f_proton_minus{nullptr};

  std::map<int, TF1 *> pidMap;
  // DEDXSTAB (disabled: part of the dedxStabilizer integration, not in coresoftware)
  // explicit dE/dx gates from a local PID file ("<sp>_lo", "<sp>_hi" vs |p|, sp = pi, K, p). When a
  // file has them for every species of the decay, they are the cut as they stand: no scale, no band fraction, no floor.
  // std::map<int, std::pair<TF1 *, TF1 *>> gateMap;  // |PDG| -> (lower, upper)
  // bool m_explicitGates = false;
};

#endif  // KFPARTICLESPHENIX_KFPARTICLECANDIDATESELECTION_H
