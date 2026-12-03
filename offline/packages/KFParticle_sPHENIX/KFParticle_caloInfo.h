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
class RawTowerContainer;
class RawTowerGeomContainer;
class TowerInfoContainer;
class TTree;

// Per-daughter track-to-calorimeter matching (EMCal live; IHCal/OHCal branches are NaN for now) for the nTuple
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
  void fill(PHCompositeNode *topNode, const KFParticle &daughter, int daughter_id, bool &isTrackEMCalmatch, const KFParticle &vertex_in);
  void clear(int nTracks);

  // Sizes the per-track buffers; call once, before initializeBranches (the branches hold their addresses)
  void resize(int nTracks);

 private:
  void Get5x5CellInfo(
    RawClusterDefs::keytype key_in,
    float &E3x3,
    float &E5x5,
    std::vector<unsigned int> &v_emcal_5x5Cell_Phi,
    std::vector<unsigned int> &v_emcal_5x5Cell_Eta,
    std::vector<float> &v_emcal_5x5Cell_E
  );

  // Wrap an azimuthal difference into [-pi, pi]
  static float PiRange(float deltaPhi) { return std::remainder(deltaPhi, 2 * M_PI); }

  const KFParticle_Config &m_config;

  // IHCal/OHCal matching (no setters yet)
  float m_ihcal_radius_user{117};
  float m_ohcal_radius_user{177.423};
  float m_ihcal_e_low_cut{0.01};
  float m_ohcal_e_low_cut{0.01};
  float m_dphi_cut{0.15};  // |dphi| below this; placeholder, same as the EMCal high cut
  float m_dz_cut{10};      // |dz| below this; placeholder, same as the EMCal high cut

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

  // Containers for calo info
  RawTowerGeomContainer *EMCalGeo{nullptr};
  RawClusterContainer *clustersEM{nullptr};
  TowerInfoContainer *_towersEM{nullptr};
  RawTowerGeomContainer *IHCalGeo{nullptr};
  RawClusterContainer *clustersIH{nullptr};
  // RawTowerContainer *_towersIH{nullptr};  // only used by the commented-out get_e3x3/get_e5x5 calls
  RawTowerGeomContainer *OHCalGeo{nullptr};
  RawClusterContainer *clustersOH{nullptr};
  // RawTowerContainer *_towersOH{nullptr};  // only used by the commented-out get_e3x3/get_e5x5 calls
};

#endif  // KFPARTICLESPHENIX_KFPARTICLECALOINFO_H
