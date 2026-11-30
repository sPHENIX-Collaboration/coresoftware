#ifndef KFPARTICLESPHENIX_KFPARTICLEDETECTORINFO_H
#define KFPARTICLESPHENIX_KFPARTICLEDETECTORINFO_H

#include "KFParticle_Config.h"
#include "KFParticle_util.h"

#include <string>
#include <vector>

class ActsGeometry;
class PHCompositeNode;
class SvtxTrack;
class TrackSeedContainer;
class TrkrClusterContainer;
class TTree;

// Per-daughter tracking-detector information (hits, states, residuals, sensor IDs) for the nTuple
class KFParticle_detectorInfo
{
 public:
  // Binds the configuration only; it is not read until the branches are booked
  explicit KFParticle_detectorInfo(const KFParticle_Config &config)
    : m_config(config)
  {
  }
  KFParticle_detectorInfo(const KFParticle_Config &&) = delete;  // the config must outlive this object, so no temporary

  void initializeBranches(TTree *m_tree, int daughter_id, const std::string &daughter_number);

  // Once per candidate, before fill: the nodes fill reads
  void prepare(PHCompositeNode *topNode);
  void fill(SvtxTrack *track, int daughter_id);
  void clear(int nTracks);

  // Sizes the per-track buffers; call once, before initializeBranches (the branches hold their addresses)
  void resize(int nTracks);

 private:
  void initializeSubDetectorBranches(TTree *m_tree, const std::string &detectorName, int daughter_id, const std::string &daughter_number);

  const KFParticle_Config &m_config;

  ActsGeometry *m_geometry{nullptr};
  TrkrClusterContainer *m_clusterMap{nullptr};
  TrackSeedContainer *m_siliconSeeds{nullptr};
  TrackSeedContainer *m_tpcSeeds{nullptr};

  std::vector<unsigned int> detector_nHits_MVTX;
  std::vector<unsigned int> detector_nHits_INTT;
  std::vector<unsigned int> detector_nHits_TPC;
  std::vector<unsigned int> detector_nHits_TPOT;
  std::vector<unsigned int> detector_nStates_MVTX;
  std::vector<unsigned int> detector_nStates_INTT;
  std::vector<unsigned int> detector_nStates_TPC;
  std::vector<unsigned int> detector_nStates_TPOT;
  std::vector<std::vector<float>> residual_x;
  std::vector<std::vector<float>> residual_y;
  std::vector<std::vector<float>> residual_z;
  std::vector<std::vector<int>> detector_layer;
  std::vector<std::vector<int>> mvtx_staveID;
  std::vector<std::vector<int>> mvtx_chipID;
  std::vector<std::vector<int>> intt_ladderZID;
  std::vector<std::vector<int>> intt_ladderPhiID;
  std::vector<std::vector<int>> tpc_sectorID;
  std::vector<std::vector<int>> tpc_side;
};

#endif  // KFPARTICLESPHENIX_KFPARTICLEDETECTORINFO_H
