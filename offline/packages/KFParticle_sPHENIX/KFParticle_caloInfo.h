#ifndef KFPARTICLESPHENIX_KFPARTICLECALOINFO_H
#define KFPARTICLESPHENIX_KFPARTICLECALOINFO_H

#include "KFParticle_Config.h"
#include "KFParticle_util.h"

// Cluster
#include <calobase/RawClusterDefs.h>

#include <cmath>
#include <limits>
#include <string>
#include <vector>

class KFParticle;
class PHCompositeNode;
class RawClusterContainer;
class RawCluster;
class RawTowerGeomContainer;
class SvtxTrackMap;
class TowerInfoContainer;
class TTree;

// Per-daughter track-to-calorimeter matching (EMCal clusters; IHCal/OHCal towers or clusters) for the nTuple
class KFParticle_caloInfo
{
 public:
  // Binds the configuration only; it is not read until the branches are booked
  explicit KFParticle_caloInfo(const KFParticle_Config &config)
    : m_config(config)
  {
  }
  KFParticle_caloInfo(const KFParticle_Config &&) = delete;  // the config must outlive this object, so no temporary

  void initializeBranches(TTree *m_tree, int daughter_id, const std::string &daughter_number);

  // Once per candidate, before fill: the nodes fill reads
  void prepare(PHCompositeNode *topNode);
  void fill(const KFParticle &daughter, int daughter_id, bool &isTrackEMCalmatch, const KFParticle &vertex_in);

  // Sizes the per-track buffers; call once, before initializeBranches (the branches hold their addresses)
  void resize(int nTracks);

 private:
  // 3x3 and 5x5 energies around the cluster's most energetic tower, in the EMCal (cells stored with calo5x5CellInfo) or an HCal
  void Get5x5CellInfo(
    RawCluster *clus,
    RawTowerGeomContainer *geometry,
    TowerInfoContainer *towers,
    bool isEMCal,
    float &E3x3,
    float &E5x5,
    std::vector<unsigned int> &v_emcal_5x5Cell_Phi,
    std::vector<unsigned int> &v_emcal_5x5Cell_Eta,
    std::vector<float> &v_emcal_5x5Cell_E
  ) const;

  // 3x3 and 5x5 energies around a given tower (phi wraps, eta bins outside the acceptance skipped); the EMCal cells
  // are stored with calo5x5CellInfo
  void SumAroundTower(
    int center_phi,
    int center_eta,
    TowerInfoContainer *towers,
    bool isEMCal,
    float &E3x3,
    float &E5x5,
    std::vector<unsigned int> &v_emcal_5x5Cell_Phi,
    std::vector<unsigned int> &v_emcal_5x5Cell_Eta,
    std::vector<float> &v_emcal_5x5Cell_E
  ) const;

  // Wrap an azimuthal difference into [-pi, pi]
  static float PiRange(float deltaPhi) { return std::remainder(deltaPhi, 2 * M_PI); }

  const KFParticle_Config &m_config;

  // Vectors for calo info
  std::vector<float> detector_emcal_deltaphi;
  std::vector<float> detector_emcal_deltaeta;
  std::vector<float> detector_emcal_deltaz;
  std::vector<float> detector_emcal_energy_3x3;
  std::vector<float> detector_emcal_energy_5x5;
  std::vector<float> detector_emcal_cluster_energy;
  std::vector<float> detector_emcal_cluster_prob;

  std::vector<float> detector_ihcal_deltaphi;
  std::vector<float> detector_ihcal_deltaeta;
  std::vector<float> detector_ihcal_energy_3x3;
  std::vector<float> detector_ihcal_energy_5x5;
  std::vector<float> detector_ihcal_cluster_energy;
  std::vector<float> detector_ohcal_deltaphi;
  std::vector<float> detector_ohcal_deltaeta;
  std::vector<float> detector_ohcal_energy_3x3;
  std::vector<float> detector_ohcal_energy_5x5;
  std::vector<float> detector_ohcal_cluster_energy;
  // Detailed Calo Info
  std::vector<float> detector_emcal_projection_z;
  std::vector<float> detector_emcal_projection_eta;
  std::vector<float> detector_emcal_projection_phi;
  std::vector<float> detector_emcal_cluster_z;
  std::vector<float> detector_emcal_cluster_eta;
  std::vector<float> detector_emcal_cluster_phi;
  std::vector<float> detector_emcal_chi2;
  std::vector<unsigned int> detector_emcal_ntowers;
  // 5x5 grid
  std::vector<std::vector<unsigned int>> detector_emcal_5x5Cell_Phi;
  std::vector<std::vector<unsigned int>> detector_emcal_5x5Cell_Eta;
  std::vector<std::vector<float>> detector_emcal_5x5Cell_E;

  // Nodes read by fill, set by prepare
  SvtxTrackMap *m_trackMap{nullptr};
  RawTowerGeomContainer *EMCalGeo{nullptr};
  RawClusterContainer *clustersEM{nullptr};
  TowerInfoContainer *_towersEM{nullptr};
  RawTowerGeomContainer *IHCalGeo{nullptr};
  RawClusterContainer *clustersIH{nullptr};
  TowerInfoContainer *_towersIH{nullptr};
  RawTowerGeomContainer *OHCalGeo{nullptr};
  RawClusterContainer *clustersOH{nullptr};
  TowerInfoContainer *_towersOH{nullptr};

  bool m_warnedRadiusLookup{false};  // the deprecated radius lookup is reported once per job
};

#endif  // KFPARTICLESPHENIX_KFPARTICLECALOINFO_H
