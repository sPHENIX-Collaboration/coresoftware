#include "KFParticle_caloInfo.h"
#include "KFParticle_util.h"

#include <trackbase_historic/SvtxTrack.h>     // for SvtxTrack, SvtxTrack::...
#include <trackbase_historic/SvtxTrackMap.h>  // for SvtxTrackMap, SvtxTrac...

#include <calobase/RawCluster.h>
#include <calobase/RawClusterContainer.h>
#include <calobase/RawClusterUtility.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoDefs.h>

#include <phool/getClass.h>  // for getClass

#include <KFParticle.h>  // for KFParticle

#include <TTree.h>    // for TTree

#include <algorithm>  // for max, find
#include <cmath>      // for pow, sqrt
#include <cstdlib>    // for NULL, abs
#include <iostream>   // for operator<<, endl, basi...
#include <iterator>   // for end, begin
#include <map>        // for _Rb_tree_iterator, map
#include <memory>     // for allocator_traits<>::va...
#include <optional>
#include <utility>    // for pair

void KFParticle_caloInfo::initializeBranches(TTree *m_tree, int daughter_id, const std::string &daughter_number)
{
  m_tree->Branch((daughter_number + "_EMCAL_DeltaPhi").c_str(), &detector_emcal_deltaphi[daughter_id]);
  m_tree->Branch((daughter_number + "_EMCAL_DeltaEta").c_str(), &detector_emcal_deltaeta[daughter_id]);
  m_tree->Branch((daughter_number + "_EMCAL_DeltaZ").c_str(), &detector_emcal_deltaz[daughter_id]);
  m_tree->Branch((daughter_number + "_EMCAL_energy_3x3").c_str(), &detector_emcal_energy_3x3[daughter_id]);
  m_tree->Branch((daughter_number + "_EMCAL_energy_5x5").c_str(), &detector_emcal_energy_5x5[daughter_id]);
  m_tree->Branch((daughter_number + "_EMCAL_energy_cluster").c_str(), &detector_emcal_cluster_energy[daughter_id]);
  m_tree->Branch((daughter_number + "_EMCAL_cluster_prob").c_str(), &detector_emcal_cluster_prob[daughter_id]);

  // Detailed calo info
  if (m_config.detailedCalorimetry)
  {
    m_tree->Branch((daughter_number + "_EMCAL_projection_z").c_str(), &detector_emcal_projection_z[daughter_id]);
    m_tree->Branch((daughter_number + "_EMCAL_projection_eta").c_str(), &detector_emcal_projection_eta[daughter_id]);
    m_tree->Branch((daughter_number + "_EMCAL_projection_phi").c_str(), &detector_emcal_projection_phi[daughter_id]);
    m_tree->Branch((daughter_number + "_EMCAL_cluster_z").c_str(), &detector_emcal_cluster_z[daughter_id]);
    m_tree->Branch((daughter_number + "_EMCAL_cluster_eta").c_str(), &detector_emcal_cluster_eta[daughter_id]);
    m_tree->Branch((daughter_number + "_EMCAL_cluster_phi").c_str(), &detector_emcal_cluster_phi[daughter_id]);
    m_tree->Branch((daughter_number + "_EMCAL_Chi2").c_str(), &detector_emcal_chi2[daughter_id]);
    m_tree->Branch((daughter_number + "_EMCAL_nTowers").c_str(), &detector_emcal_ntowers[daughter_id]);
  }

  // 5x5 cell info
  if (m_config.calo5x5CellInfo)
  {
    m_tree->Branch((daughter_number + "_EMCAL_5x5Cell_binPhi").c_str(), &detector_emcal_5x5Cell_Phi[daughter_id]);
    m_tree->Branch((daughter_number + "_EMCAL_5x5Cell_binEta").c_str(), &detector_emcal_5x5Cell_Eta[daughter_id]);
    m_tree->Branch((daughter_number + "_EMCAL_5x5Cell_E").c_str(), &detector_emcal_5x5Cell_E[daughter_id]);
  }

  // Inner and outer HCal -- not yet functional; fills with NAN by default until software is developed
  m_tree->Branch((daughter_number + "_IHCAL_DeltaPhi").c_str(), &detector_ihcal_deltaphi[daughter_id]);
  m_tree->Branch((daughter_number + "_IHCAL_DeltaEta").c_str(), &detector_ihcal_deltaeta[daughter_id]);
  m_tree->Branch((daughter_number + "_IHCAL_energy_3x3").c_str(), &detector_ihcal_energy_3x3[daughter_id]);
  m_tree->Branch((daughter_number + "_IHCAL_energy_5x5").c_str(), &detector_ihcal_energy_5x5[daughter_id]);
  m_tree->Branch((daughter_number + "_IHCAL_energy_cluster").c_str(), &detector_ihcal_cluster_energy[daughter_id]);
  m_tree->Branch((daughter_number + "_OHCAL_DeltaPhi").c_str(), &detector_ohcal_deltaphi[daughter_id]);
  m_tree->Branch((daughter_number + "_OHCAL_DeltaEta").c_str(), &detector_ohcal_deltaeta[daughter_id]);
  m_tree->Branch((daughter_number + "_OHCAL_energy_3x3").c_str(), &detector_ohcal_energy_3x3[daughter_id]);
  m_tree->Branch((daughter_number + "_OHCAL_energy_5x5").c_str(), &detector_ohcal_energy_5x5[daughter_id]);
  m_tree->Branch((daughter_number + "_OHCAL_energy_cluster").c_str(), &detector_ohcal_cluster_energy[daughter_id]);
}

/*
The following function matches tracks to calo clusters. As of 8/18/2025, this only extends to the EMCal. HCal matching is in development.
*/
void KFParticle_caloInfo::fill(PHCompositeNode *topNode, const KFParticle &daughter, int daughter_id, bool &isTrackEMCalmatch,
                               const KFParticle &vertex_in)
{

  // Get track (process_event skips events without the track map, so it exists here)
  auto *dst_trackmap = KFParticle_util::getNode<SvtxTrackMap>(topNode, m_config.trackMapNode);
  SvtxTrack *track = KFParticle_util::getTrack(daughter.Id(), dst_trackmap);

  // Calorimeter nodes, read every call; a missing one is reported once in InitRun. Matching needs the clusters,
  // the 3x3/5x5 energies the geometry and towers
  clustersEM = KFParticle_util::getNode<RawClusterContainer>(topNode, m_config.emcalClusterNode);
  EMCalGeo = KFParticle_util::getNode<RawTowerGeomContainer>(topNode, m_config.emcalGeometryNode);
  _towersEM = KFParticle_util::getNode<TowerInfoContainer>(topNode, m_config.emcalTowerNode);
  clustersIH = KFParticle_util::getNode<RawClusterContainer>(topNode, m_config.ihcalClusterNode);
  IHCalGeo = KFParticle_util::getNode<RawTowerGeomContainer>(topNode, m_config.ihcalGeometryNode);
  _towersIH = KFParticle_util::getNode<TowerInfoContainer>(topNode, m_config.ihcalTowerNode);
  clustersOH = KFParticle_util::getNode<RawClusterContainer>(topNode, m_config.ohcalClusterNode);
  OHCalGeo = KFParticle_util::getNode<RawTowerGeomContainer>(topNode, m_config.ohcalGeometryNode);
  _towersOH = KFParticle_util::getNode<TowerInfoContainer>(topNode, m_config.ohcalTowerNode);

  // Radii for track projections
  const double caloRadiusEMCal = m_config.emcalRadius;  // Use function set_emcal_radius_user(float set_variable) to set this in your Fun4All macro

  // Print out the track states with high verbosity:
  if (m_config.verbosity > 10)
  {
    SvtxTrackState *thisState = track->get_state(caloRadiusEMCal);
    if (thisState != nullptr)
    {
      thisState->identify();
      std::cout << "size states " << track->size_states() << std::endl;
      for (auto state_iter = track->begin_states();
           state_iter != track->end_states();
           ++state_iter)
      {
        SvtxTrackState *tstate = state_iter->second;
        tstate->identify();
        std::cout << "radius " << std::sqrt((tstate->get_x()) * (tstate->get_x()) + (tstate->get_y()) * (tstate->get_y())) << std::endl;
      }
      // Useful for debugging:
      // clustersEM->identify();
    }
  }

  // Track-calorimeter matching, the same for the EMCal and both HCals. The track state at the calorimeter radius and
  // the clusters are taken relative to the primary vertex; clusters above the energy cut and inside the dphi and dz
  // windows are candidates, and the closest in dr = sqrt((R*dphi)^2 + dz^2) is the match (the first of equally close
  // ones). No match if the track has no state at that radius or the cluster node is missing
  struct CaloCuts
  {
    double radius;  // radius of the track state used for the match
    float energyLow;
    float dphiLow, dphiHigh;
    float dzLow, dzHigh;
  };
  struct CaloMatch
  {
    float energy, dphi, deta, dz;
    // cluster prob (from RawClusterV1, cluster template probability for EM shower
    /* as per John H. can be used as a cut to improve electron/photon signal purity in EMCAL */
    float prob;
    float clusterZ, clusterEta, clusterPhi;  // In detector coordinates!!! Not wrt to the PV. It is wrt (0,0,0)
    unsigned int nTowers;
    float chi2;
    RawCluster *cluster;                              // used later in Get5x5CellInfo()
    float projectionZ, projectionEta, projectionPhi;  // track state in detector coordinates, not used in any calculations
  };
  auto matchCalo = [&](const std::string &name, const CaloCuts &cuts, RawClusterContainer *clusters) -> std::optional<CaloMatch>
  {
    if (m_config.verbosity > 5)
    {
      std::cout << "Starting " << name << "-track matching!" << std::endl;
    }
    SvtxTrackState *state = track->get_state(cuts.radius);
    if (state == nullptr || clusters == nullptr)
    {
      return std::nullopt;
    }

    // Vertex x,y,z for correcting position when matching
    float vx = vertex_in.GetX();
    float vy = vertex_in.GetY();
    float vz = vertex_in.GetZ();

    // Track state kinematics
    const float trackX = state->get_x() - vx;
    const float trackY = state->get_y() - vy;
    const float trackZ = state->get_z() - vz;
    const float trackPhi = std::atan2(trackY, trackX);
    const float trackEta = std::asinh(trackZ / std::sqrt((trackX * trackX) + (trackY * trackY)));

    // Same quantities as above but in detector coordinates
    const float projectionX = state->get_x();
    const float projectionY = state->get_y();
    const float projectionZ = state->get_z();
    const float projectionPhi = std::atan2(projectionY, projectionX);
    const float projectionEta = std::asinh(projectionZ / std::sqrt((projectionX * projectionX) + (projectionY * projectionY)));

    std::optional<CaloMatch> best;
    float bestDr = std::numeric_limits<float>::infinity();
    for (const auto &[key, cluster] : clusters->getClustersMap())
    {
      // Get cluster with respect to PV, not (0,0,0)
      CLHEP::Hep3Vector v_vertex;
      v_vertex.set(vx, vy, vz);
      CLHEP::Hep3Vector E_vec_cluster = RawClusterUtility::GetEVec(*cluster, v_vertex);

      // CUT -- CLUSTER ENERGY
      float cluster_energy = E_vec_cluster.mag();
      if (cluster_energy < cuts.energyLow)
      {
        continue;
      }

      // CUT -- DPHI
      float clPhi = E_vec_cluster.phi();
      float dphi = PiRange(trackPhi - clPhi);
      if (dphi > cuts.dphiHigh || dphi < cuts.dphiLow)
      {
        continue;
      }

      // CUT -- DZ
      float clZ = cluster->get_z() - vz;
      float dz = trackZ - clZ;
      if (dz > cuts.dzHigh || dz < cuts.dzLow)
      {
        continue;
      }

      // CUT -- DETA    // Currently not being used, but want to include functionality now
      float clEta = E_vec_cluster.pseudoRapidity();
      float deta = trackEta - clEta;
      // if (deta > m_deta_cut_high || deta < m_deta_cut_low) continue;

      // Calculate dr
      float tmparg = cuts.radius * dphi;
      float dr = std::sqrt((tmparg * tmparg) + (dz * dz));  // sqrt((R*dphi)^2 + (dz)^2

      // Print outs
      if (m_config.verbosity > 5)
      {
        std::cout << "**********DELTA INFORMATION************" << std::endl;
        std::cout << "dphi = " << dphi << std::endl;
        std::cout << "deta = " << deta << std::endl;
        std::cout << "dz =   " << dz << std::endl;
        std::cout << "dr =   " << dr << std::endl;
        std::cout << "****************************************" << std::endl;
      }

      if (!(dr < bestDr))
      {
        continue;
      }
      bestDr = dr;

      // Detailed Calo Info
      const float detectorcoordinates_x = cluster->get_x();
      const float detectorcoordinates_y = cluster->get_y();
      const float detectorcoordinates_z = cluster->get_z();
      const float arg = (detectorcoordinates_x * detectorcoordinates_x) + (detectorcoordinates_y * detectorcoordinates_y);
      best = CaloMatch{
          .energy = cluster_energy,
          .dphi = dphi,
          .deta = deta,
          .dz = dz,
          .prob = cluster->get_prob(),
          .clusterZ = detectorcoordinates_z,
          .clusterEta = std::asinh(detectorcoordinates_z / std::sqrt(arg)),
          .clusterPhi = std::atan2(detectorcoordinates_y, detectorcoordinates_x),
          .nTowers = static_cast<unsigned int>(cluster->getNTowers()),
          .chi2 = cluster->get_chi2(),
          .cluster = cluster,
          .projectionZ = projectionZ,
          .projectionEta = projectionEta,
          .projectionPhi = projectionPhi,
      };
    }
    if (m_config.verbosity > 5)
    {
      std::cout << name << " CLUSTERS MATCHED TO TRACK: " << (best ? "yes" : "no") << std::endl;
    }
    return best;
  };

  // EMCAL******************************************************
  const std::optional<CaloMatch> emcal = matchCalo("EMCAL",
                                                   {caloRadiusEMCal, m_config.emcalEnergyLowCut, m_config.emcalDPhiCutLow, m_config.emcalDPhiCutHigh, m_config.emcalDZCutLow, m_config.emcalDZCutHigh},
                                                   clustersEM);

  // Save values to the branches!
  // If no match:
  if (!emcal)
  {
    // Basic info
    detector_emcal_deltaz[daughter_id] = std::numeric_limits<float>::quiet_NaN();
    detector_emcal_deltaeta[daughter_id] = std::numeric_limits<float>::quiet_NaN();
    detector_emcal_deltaphi[daughter_id] = std::numeric_limits<float>::quiet_NaN();
    detector_emcal_energy_3x3[daughter_id] = std::numeric_limits<float>::quiet_NaN();
    detector_emcal_energy_5x5[daughter_id] = std::numeric_limits<float>::quiet_NaN();
    detector_emcal_cluster_energy[daughter_id] = std::numeric_limits<float>::quiet_NaN();
    detector_emcal_cluster_prob[daughter_id] = std::numeric_limits<float>::quiet_NaN();

    // Detailed Calo
    if (m_config.detailedCalorimetry)
    {
      detector_emcal_projection_z[daughter_id] = std::numeric_limits<float>::quiet_NaN();
      detector_emcal_projection_eta[daughter_id] = std::numeric_limits<float>::quiet_NaN();
      detector_emcal_projection_phi[daughter_id] = std::numeric_limits<float>::quiet_NaN();
      detector_emcal_cluster_z[daughter_id] = std::numeric_limits<float>::quiet_NaN();
      detector_emcal_cluster_eta[daughter_id] = std::numeric_limits<float>::quiet_NaN();
      detector_emcal_cluster_phi[daughter_id] = std::numeric_limits<float>::quiet_NaN();
      detector_emcal_ntowers[daughter_id] = 0;
      detector_emcal_chi2[daughter_id] = std::numeric_limits<float>::quiet_NaN();
    }

    // 5x5 cell vectors stay empty (cleared after each candidate in clear())

    isTrackEMCalmatch = false;
  }

  // If there is a match:
  else
  {
    // Grab 3x3 and 5x5 energies & cell info from around the cluster center
    // (NaN energies and no cells without the EMCal geometry or towers)
    float energy_3x3 = std::numeric_limits<float>::quiet_NaN();
    float energy_5x5 = std::numeric_limits<float>::quiet_NaN();
    std::vector<unsigned int> v_detector_emcal_5x5Cell_Phi;
    std::vector<unsigned int> v_detector_emcal_5x5Cell_Eta;
    std::vector<float> v_detector_emcal_5x5Cell_E;
    if (EMCalGeo != nullptr && _towersEM != nullptr)
    {
      Get5x5CellInfo(emcal->cluster, EMCalGeo, _towersEM, true, energy_3x3, energy_5x5,
                     v_detector_emcal_5x5Cell_Phi, v_detector_emcal_5x5Cell_Eta, v_detector_emcal_5x5Cell_E);
    }

    // Now fill the arrays
    // Basic info
    detector_emcal_deltaphi[daughter_id] = emcal->dphi;
    detector_emcal_deltaeta[daughter_id] = emcal->deta;
    detector_emcal_deltaz[daughter_id] = emcal->dz;
    detector_emcal_energy_3x3[daughter_id] = energy_3x3;
    detector_emcal_energy_5x5[daughter_id] = energy_5x5;
    detector_emcal_cluster_energy[daughter_id] = emcal->energy;
    detector_emcal_cluster_prob[daughter_id] = emcal->prob;

    // Detailed Calo
    if (m_config.detailedCalorimetry)
    {
      detector_emcal_projection_z[daughter_id] = emcal->projectionZ;
      detector_emcal_projection_eta[daughter_id] = emcal->projectionEta;
      detector_emcal_projection_phi[daughter_id] = emcal->projectionPhi;
      detector_emcal_cluster_z[daughter_id] = emcal->clusterZ;
      detector_emcal_cluster_eta[daughter_id] = emcal->clusterEta;
      detector_emcal_cluster_phi[daughter_id] = emcal->clusterPhi;
      detector_emcal_ntowers[daughter_id] = emcal->nTowers;
      detector_emcal_chi2[daughter_id] = emcal->chi2;
    }

    // 5x5 cell
    if (m_config.calo5x5CellInfo)
    {
      detector_emcal_5x5Cell_Phi[daughter_id] = v_detector_emcal_5x5Cell_Phi;
      detector_emcal_5x5Cell_Eta[daughter_id] = v_detector_emcal_5x5Cell_Eta;
      detector_emcal_5x5Cell_E[daughter_id] = v_detector_emcal_5x5Cell_E;
    }

    isTrackEMCalmatch = true;
  }

  // HCALs******************************************************
  // Same matching as the EMCal; the HCal branches store dphi, deta, the cluster energy and the 3x3/5x5 energies
  // (NaN without a match; the 3x3/5x5 energies also NaN without the geometry or towers)
  auto fillHcal = [&](const std::optional<CaloMatch> &match, RawTowerGeomContainer *geometry, TowerInfoContainer *towers,
                      float &deltaPhi, float &deltaEta, float &energy3x3, float &energy5x5, float &clusterEnergy)
  {
    deltaPhi = deltaEta = energy3x3 = energy5x5 = clusterEnergy = std::numeric_limits<float>::quiet_NaN();
    if (!match)
    {
      return;
    }
    deltaPhi = match->dphi;
    deltaEta = match->deta;
    clusterEnergy = match->energy;
    if (geometry != nullptr && towers != nullptr)
    {
      std::vector<unsigned int> unusedPhi;  // cells are only stored for the EMCal
      std::vector<unsigned int> unusedEta;
      std::vector<float> unusedE;
      Get5x5CellInfo(match->cluster, geometry, towers, false, energy3x3, energy5x5, unusedPhi, unusedEta, unusedE);
    }
  };

  fillHcal(matchCalo("IHCAL",
                     {m_config.ihcalRadius, m_config.ihcalEnergyLowCut, m_config.ihcalDPhiCutLow, m_config.ihcalDPhiCutHigh, m_config.ihcalDZCutLow, m_config.ihcalDZCutHigh},
                     clustersIH),
           IHCalGeo, _towersIH,
           detector_ihcal_deltaphi[daughter_id], detector_ihcal_deltaeta[daughter_id], detector_ihcal_energy_3x3[daughter_id],
           detector_ihcal_energy_5x5[daughter_id], detector_ihcal_cluster_energy[daughter_id]);

  fillHcal(matchCalo("OHCAL",
                     {m_config.ohcalRadius, m_config.ohcalEnergyLowCut, m_config.ohcalDPhiCutLow, m_config.ohcalDPhiCutHigh, m_config.ohcalDZCutLow, m_config.ohcalDZCutHigh},
                     clustersOH),
           OHCalGeo, _towersOH,
           detector_ohcal_deltaphi[daughter_id], detector_ohcal_deltaeta[daughter_id], detector_ohcal_energy_3x3[daughter_id],
           detector_ohcal_energy_5x5[daughter_id], detector_ohcal_cluster_energy[daughter_id]);
}

void KFParticle_caloInfo::Get5x5CellInfo(
  RawCluster *clus,
  RawTowerGeomContainer *geometry,
  TowerInfoContainer *towers,
  bool isEMCal,
  float &E3x3,
  float &E5x5,
  std::vector<unsigned int> &v_emcal_5x5Cell_Phi,
  std::vector<unsigned int> &v_emcal_5x5Cell_Eta,
  std::vector<float> &v_emcal_5x5Cell_E
  ) const {
  E5x5 = 0.0;
  E3x3 = 0.0;

  // Tower grid: EMCal 256 x 96 (phi x eta), each HCal 64 x 24
  const int nPhiBins = isEMCal ? 256 : 64;
  const int nEtaBins = isEMCal ? 96 : 24;

  // Centre tower: the most energetic tower of the cluster (phi and eta bin 0 if it has no towers)
  int center_phi = 0;
  int center_eta = 0;
  float center_energy = -std::numeric_limits<float>::infinity();
  const RawCluster::TowerConstRange clusterTowers = clus->get_towers();
  for (auto tower = clusterTowers.first; tower != clusterTowers.second; ++tower)
  {
    if (tower->second > center_energy)
    {
      RawTowerGeom *tower_geom = geometry->get_tower_geometry(tower->first);
      center_energy = tower->second;
      center_phi = geometry->get_phibin(tower_geom->get_phi());
      center_eta = geometry->get_etabin(tower_geom->get_eta());
    }
  }

  // The 5x5 towers around the centre, phi by phi: phi wraps around, eta bins outside the acceptance are skipped.
  // The inner 3x3 is summed separately
  for (int dphi = -2; dphi <= 2; ++dphi)
  {
    const auto iphi = static_cast<unsigned int>((center_phi + dphi + nPhiBins) % nPhiBins);
    for (int deta = -2; deta <= 2; ++deta)
    {
      const int ieta = center_eta + deta;
      if (ieta < 0 || ieta >= nEtaBins)
      {
        continue;
      }
      const unsigned int towerKey = isEMCal ? TowerInfoDefs::encode_emcal(static_cast<unsigned int>(ieta), iphi)
                                            : TowerInfoDefs::encode_hcal(static_cast<unsigned int>(ieta), iphi);
      const float energy = towers->get_tower_at_key(towerKey)->get_energy();
      E5x5 += energy;
      if (std::abs(dphi) <= 1 && std::abs(deta) <= 1)
      {
        E3x3 += energy;
      }
      if (isEMCal && m_config.calo5x5CellInfo)
      {
        v_emcal_5x5Cell_Phi.push_back(iphi);
        v_emcal_5x5Cell_Eta.push_back(static_cast<unsigned int>(ieta));
        v_emcal_5x5Cell_E.push_back(energy);
      }
    }
  }
}

void KFParticle_caloInfo::resize(int nTracks)
{
  // Same start values as the fixed arrays had: element 0 NaN, the rest 0 ({NaN} initialised only element 0)
  const auto n = static_cast<size_t>(nTracks);
  for (std::vector<float> *buffer : {&detector_emcal_deltaphi, &detector_emcal_deltaeta, &detector_emcal_deltaz, &detector_emcal_energy_3x3, &detector_emcal_energy_5x5, &detector_emcal_cluster_energy, &detector_emcal_cluster_prob, &detector_ihcal_deltaphi, &detector_ihcal_deltaeta, &detector_ihcal_energy_3x3, &detector_ihcal_energy_5x5, &detector_ihcal_cluster_energy, &detector_ohcal_deltaphi, &detector_ohcal_deltaeta, &detector_ohcal_energy_3x3, &detector_ohcal_energy_5x5, &detector_ohcal_cluster_energy, &detector_emcal_projection_z, &detector_emcal_projection_eta, &detector_emcal_projection_phi, &detector_emcal_cluster_z, &detector_emcal_cluster_eta, &detector_emcal_cluster_phi, &detector_emcal_chi2})
  {
    buffer->assign(n, 0);
    if (n > 0)
    {
      buffer->front() = std::numeric_limits<float>::quiet_NaN();
    }
  }
  for (std::vector<unsigned int> *buffer : {&detector_emcal_ntowers})
  {
    buffer->assign(n, 0);
  }
  for (std::vector<std::vector<unsigned int>> *buffer : {&detector_emcal_5x5Cell_Phi, &detector_emcal_5x5Cell_Eta})
  {
    buffer->assign(n, {});
  }
  for (std::vector<std::vector<float>> *buffer : {&detector_emcal_5x5Cell_E})
  {
    buffer->assign(n, {});
  }
}

void KFParticle_caloInfo::clear(int nTracks)
{
  for (int i = 0; i < nTracks; ++i)
  {
    // Detailed Calo
    if (m_config.calo5x5CellInfo)
    {
      detector_emcal_5x5Cell_Phi[i].clear();
      detector_emcal_5x5Cell_Eta[i].clear();
      detector_emcal_5x5Cell_E[i].clear();
    }
  }
}
