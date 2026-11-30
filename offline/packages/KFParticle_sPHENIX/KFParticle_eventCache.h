#ifndef KFPARTICLESPHENIX_KFPARTICLEEVENTCACHE_H
#define KFPARTICLESPHENIX_KFPARTICLEEVENTCACHE_H

#include "KFParticle_util.h"

#include <KFParticle.h>

#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

struct KFParticle_Config;
class GlobalVertexMap;
class PHCompositeNode;
class SvtxTrackMap;

/**
 * The DST nodes the reconstruction reads, fetched once per event in process_event and passed to createDecay.
 * InitRun also calls fetch() once and aborts if a required node is missing, so the reconstruction does not
 * check the pointers again.
 */
struct KFParticle_eventNodes
{
  const SvtxTrackMap *trackMap{nullptr};
  KFParticle_util::DstVertices dstVertices;         // MBD or SVTX vertices by id; empty with a fake PV
  const GlobalVertexMap *globalVertexMap{nullptr};  // nullptr with dontUseGlobalVertex or a fake PV
  KFParticle_util::DedxNodes dEdx;                  // usePID only; optional, never in missing
  std::vector<std::string> missing;                 // "<class> node <name>" for each required node not found

  static KFParticle_eventNodes fetch(PHCompositeNode *topNode, const KFParticle_Config &config);
};

/**
 * Per-event facts the candidate search needs (PV and track crossings, TPC-only tracks, dE/dx), worked out once
 * from the nodes at the start of createDecay and passed down; nothing carries over to the next event.
 * Only buildMother changes it (registerIntermediate), so only it and its callers take a non-const reference.
 */
struct KFParticle_eventData
{
  /// A primary vertex together with the beam crossing of the DST vertex at its position
  struct PrimaryVertex
  {
    KFParticle vertex;
    /// nullopt: no DST vertex for this PV, no particle matches. INT_MIN: none at its position, only particles
    /// without crossings match. Unused with a fake PV, which matches every particle.
    std::optional<int> crossing;
  };

  /// Every primary vertex of the event (a single fake PV with useFakePrimaryVertex)
  std::vector<PrimaryVertex> primaryVertices;

  /// Beam crossings by id: each track has {its crossing}; each accepted intermediate (ids -2, -3, ...) has its
  /// daughters' crossings
  std::map<int, std::vector<int>> crossingsById;
  int nextIntermediateId{-2};

  /// Ids of the tracks in crossing 0 without silicon clusters (TPC-only)
  std::set<int> tpcOnlyAtZeroCrossing;

  /// usePID only: dE/dx by track id; an id not in here is not a track (-1)
  std::map<int, float> dEdxById;

  static KFParticle_eventData make(const KFParticle_eventNodes &nodes,
                                   const std::vector<KFParticle> &daughterParticles, const KFParticle_Config &config);

  /// Next intermediate id (-2, -3, ...) for an accepted intermediate; records its crossings
  static int registerIntermediate(KFParticle_eventData &eventData, const std::vector<int> &crossings);
};

#endif  // KFPARTICLESPHENIX_KFPARTICLEEVENTCACHE_H
