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

#include <TSystem.h>  // for gSystem->Exit()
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
  m_tree->Branch((daughter_number + "_OHCAL_DeltaPhi").c_str(), &detector_ohcal_deltaphi[daughter_id], (daughter_number + "_OHCAL_DeltaEta/F").c_str());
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

  // Get track map
  auto *dst_trackmap = KFParticle_util::getNode<SvtxTrackMap>(topNode, m_config.trackMapNode);
  if (!dst_trackmap)
  {
    std::cout << "KFParticle truth matching: " << m_config.trackMapNode.name << " does not exist" << std::endl;
    gSystem->Exit(1);
    exit(1);
  }

  // Get track
  SvtxTrack *track = KFParticle_util::getTrack(daughter.Id(), dst_trackmap);

  // EMCal info
  if (!clustersEM)
  {
    clustersEM = KFParticle_util::getNode<RawClusterContainer>(topNode, m_config.emcalClusterNode);
    if (!clustersEM)
    {
      std::cout << __FILE__ << "::" << __func__ << " : FATAL ERROR, cannot find cluster container " << "CLUSTERINFO_CEMC" << std::endl;
    }
  }
  if (!EMCalGeo)
  {
    EMCalGeo = KFParticle_util::getNode<RawTowerGeomContainer>(topNode, m_config.emcalGeometryNode);
    if (!EMCalGeo)
    {
      std::cout << __FILE__ << "::" << __func__ << " : FATAL ERROR, cannot find cluster container " << "TOWERGEOM_CEMC" << std::endl;
    }
  }
  if (!_towersEM)
  {
    _towersEM = KFParticle_util::getNode<TowerInfoContainer>(topNode, m_config.emcalTowerNode);
    if (!_towersEM)
    {
      std::cout << __FILE__ << "::" << __func__ << " : FATAL ERROR, cannot find cluster container " << "TOWER_CALIB_CEMC" << std::endl;
    }
  }
  if (!clustersIH)
  {
    clustersIH = KFParticle_util::getNode<RawClusterContainer>(topNode, m_config.ihcalClusterNode);
  }
  if (!IHCalGeo)
  {
    IHCalGeo = KFParticle_util::getNode<RawTowerGeomContainer>(topNode, m_config.ihcalGeometryNode);
  }
  if (!clustersOH)
  {
    clustersOH = KFParticle_util::getNode<RawClusterContainer>(topNode, m_config.ohcalClusterNode);
  }
  if (!OHCalGeo)
  {
    OHCalGeo = KFParticle_util::getNode<RawTowerGeomContainer>(topNode, m_config.ohcalGeometryNode);
  }

  // Radii for track projections
  const double caloRadiusEMCal = m_config.emcalRadius;  // Use function set_emcal_radius_user(float set_variable) to set this in your Fun4All macro

  // EMCAL******************************************************
  // Get state
  SvtxTrackState *thisState = track->get_state(caloRadiusEMCal);

  // Print out additional track states with high verbosity:
  if(m_config.verbosity > 10 && thisState != nullptr)
  {
    thisState->identify();
    std::cout << "size states " << track->size_states() << std::endl;
    for (auto state_iter = track->begin_states();
          state_iter != track->end_states();
          ++state_iter)
      {
        SvtxTrackState* tstate = state_iter->second;
        tstate->identify();
        std::cout<< "radius " << std::sqrt((tstate->get_x())*(tstate->get_x()) + (tstate->get_y())*(tstate->get_y())) << std::endl;
      }
    assert(thisState);
    // Useful for debugging:
    // clustersEM->identify();
  }

  // Projected track state info, in detector coordinates i.e. wrt (0,0,0).
  // These are to be stored in nTuple -- not used in any calculations
  float projection_z_emc = std::numeric_limits<float>::quiet_NaN();
  float projection_phi_emc = std::numeric_limits<float>::quiet_NaN();
  float projection_eta_emc = std::numeric_limits<float>::quiet_NaN();

  // The closest cluster (smallest dr = sqrt((R*dphi)^2 + dz^2)) among those passing the energy, dphi and dz cuts;
  // the first of equally close clusters wins
  struct EmcalCandidate
  {
    float energy, dphi, deta, dz;
    // cluster prob (from RawClusterV1, cluster template probability for EM shower
    /* as per John H. can be used as a cut to improve electron/photon signal purity in EMCAL */
    float prob;
    float clusterZ, clusterEta, clusterPhi;  // In detector coordinates!!! Not wrt to the PV. It is wrt (0,0,0)
    unsigned int nTowers;
    float chi2;
    RawClusterDefs::keytype key;  // used later in Get5x5CellInfo()
  };
  std::optional<EmcalCandidate> best;

  // If the state exists, start matching process
  if (thisState != nullptr){

    // Vertex x,y,z for forrecting position when matching
    float vx = vertex_in.GetX();
    float vy = vertex_in.GetY();
    float vz = vertex_in.GetZ();

    // Track state kinematics
    const float _track_x_emc = thisState->get_x() - vx;
    const float _track_y_emc = thisState->get_y() - vy;
    const float _track_z_emc = thisState->get_z() - vz;
    const float _track_phi_emc = std::atan2(_track_y_emc, _track_x_emc);
    const float _track_eta_emc = std::asinh(_track_z_emc / std::sqrt((_track_x_emc * _track_x_emc) + (_track_y_emc * _track_y_emc)));

    // Same quantities as above but in detector coordinates
    const float projection_x_emc = thisState->get_x();
    const float projection_y_emc = thisState->get_y();
    projection_z_emc = thisState->get_z();
    projection_phi_emc = std::atan2(projection_y_emc, projection_x_emc);
    projection_eta_emc = std::asinh(projection_z_emc / std::sqrt((projection_x_emc * projection_x_emc) + (projection_y_emc * projection_y_emc)));

    float bestDr = 99999;  // a cluster this far away is never chosen
    for (const auto &[key, cluster] : clustersEM->getClustersMap())
    {
      // Get cluster with respect to PV, not (0,0,0)
      CLHEP::Hep3Vector v_vertex;
      v_vertex.set(vx, vy, vz);
      CLHEP::Hep3Vector E_vec_cluster = RawClusterUtility::GetEVec(*cluster, v_vertex);

      // CUT -- CLUSTER ENERGY
      float cluster_energy = E_vec_cluster.mag();
      if (cluster_energy < m_config.emcalEnergyLowCut)
      {
        continue;
      }

      // CUT -- DPHI
      float clPhi = E_vec_cluster.phi();
      float dphi = PiRange(_track_phi_emc - clPhi);
      if (dphi > m_config.emcalDPhiCutHigh || dphi < m_config.emcalDPhiCutLow)
      {
        continue;
      }

      // CUT -- DZ
      float clZ = cluster->get_z() - vz;
      float dz = _track_z_emc - clZ;
      if (dz > m_config.emcalDZCutHigh || dz < m_config.emcalDZCutLow)
      {
        continue;
      }

      // CUT -- DETA    // Currently not being used, but want to include functionality now
      float clEta = E_vec_cluster.pseudoRapidity();
      float deta = _track_eta_emc - clEta;
      // if (deta > m_deta_cut_high || deta < m_deta_cut_low) continue;


      // Calculate dr
      float tmparg = caloRadiusEMCal * dphi;
      float dr = std::sqrt((tmparg * tmparg) + (dz * dz));  // sqrt((R*dphi)^2 + (dz)^2
      // float dr = sqrt((dphi*dphi + deta*deta)); //previous version

      // Print outs
      if(m_config.verbosity > 5)
      {
        std::cout << "**********DELTA INFORMATION************" << std::endl;
        std::cout << "dphi = " << dphi << std::endl;
        std::cout << "deta = " << deta << std::endl;
        std::cout << "dz =   " << dz <<   std::endl;
        std::cout << "dr =   " << dr <<   std::endl;
        std::cout << "****************************************" << std::endl;
      }

      if (!(dr < bestDr))
      {
        continue;
      }
      bestDr = dr;

      // Detailed Calo Info
      const float detectorcoordinates_emcal_x = cluster->get_x();
      const float detectorcoordinates_emcal_y = cluster->get_y();
      const float detectorcoordinates_emcal_z = cluster->get_z();
      const float arg = (detectorcoordinates_emcal_x * detectorcoordinates_emcal_x) + (detectorcoordinates_emcal_y * detectorcoordinates_emcal_y);
      best = EmcalCandidate{
          .energy = cluster_energy,
          .dphi = dphi,
          .deta = deta,
          .dz = dz,
          .prob = cluster->get_prob(),
          .clusterZ = detectorcoordinates_emcal_z,
          .clusterEta = std::asinh(detectorcoordinates_emcal_z / std::sqrt(arg)),
          .clusterPhi = std::atan2(detectorcoordinates_emcal_y, detectorcoordinates_emcal_x),
          .nTowers = static_cast<unsigned int>(cluster->getNTowers()),
          .chi2 = cluster->get_chi2(),
          .key = cluster->get_id(),
      };
    }
  }
  // Save values to the branches!
  // If no match:
  if (!best)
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
      detector_emcal_ntowers[daughter_id] = std::numeric_limits<unsigned int>::quiet_NaN();
      detector_emcal_chi2[daughter_id] = std::numeric_limits<float>::quiet_NaN();
    }

    // 5x5 cell
    if (m_config.calo5x5CellInfo)
    {
      // Fill with nothing -- no match found, so vectors should be empty !
    }

    isTrackEMCalmatch = false;
  }

  // If there is a match:
  else
  {
    // Grab 3x3 and 5x5 energies & cell info from around the cluster center using the cluster key
    float energy_3x3 = 0;
    float energy_5x5 = 0;
    std::vector<unsigned int> v_detector_emcal_5x5Cell_Phi;
    std::vector<unsigned int> v_detector_emcal_5x5Cell_Eta;
    std::vector<float> v_detector_emcal_5x5Cell_E;
    Get5x5CellInfo(
      best->key,
      energy_3x3,
      energy_5x5,
      v_detector_emcal_5x5Cell_Phi,
      v_detector_emcal_5x5Cell_Eta,
      v_detector_emcal_5x5Cell_E
    );

    // Now fill the arrays
    // Basic info
    detector_emcal_deltaphi[daughter_id] = best->dphi;
    detector_emcal_deltaeta[daughter_id] = best->deta;
    detector_emcal_deltaz[daughter_id] = best->dz;
    detector_emcal_energy_3x3[daughter_id] = energy_3x3;
    detector_emcal_energy_5x5[daughter_id] = energy_5x5;
    detector_emcal_cluster_energy[daughter_id] = best->energy;
    detector_emcal_cluster_prob[daughter_id] = best->prob;

    // Detailed Calo
    if (m_config.detailedCalorimetry)
    {
      detector_emcal_projection_z[daughter_id] = projection_z_emc;
      detector_emcal_projection_eta[daughter_id] = projection_eta_emc;
      detector_emcal_projection_phi[daughter_id] = projection_phi_emc;
      detector_emcal_cluster_z[daughter_id] = best->clusterZ;
      detector_emcal_cluster_eta[daughter_id] = best->clusterEta;
      detector_emcal_cluster_phi[daughter_id] = best->clusterPhi;
      detector_emcal_ntowers[daughter_id] = best->nTowers;
      detector_emcal_chi2[daughter_id] = best->chi2;
    }

    // 5x5 cell
    if(m_config.calo5x5CellInfo)
    {
      detector_emcal_5x5Cell_Phi[daughter_id] = v_detector_emcal_5x5Cell_Phi;
      detector_emcal_5x5Cell_Eta[daughter_id] = v_detector_emcal_5x5Cell_Eta;
      detector_emcal_5x5Cell_E[daughter_id] = v_detector_emcal_5x5Cell_E;
    }


    isTrackEMCalmatch = true;
  }

  // HCAL*******************************************************

  // Track-HCal matching: the closest cluster in (dphi, deta) among those above the energy cut with |dphi| and |dz|
  // below the cuts, using the track state at the calorimeter radius. NaN if the track has no state there, the cluster
  // node is missing, or no cluster passes
  struct HcalMatch
  {
    float deltaPhi = std::numeric_limits<float>::quiet_NaN();
    float deltaEta = std::numeric_limits<float>::quiet_NaN();
    float clusterEnergy = std::numeric_limits<float>::quiet_NaN();
  };
  auto matchHcal = [&](const std::string &name, float radius, float energyLowCut, RawClusterContainer *clusters)
  {
    HcalMatch match;
    if (m_config.verbosity > 5)
    {
      std::cout << "Starting " << name << "-track matching!" << std::endl;
    }

    // Track projection
    SvtxTrackState *state = track->get_state(radius);
    if (state == nullptr || clusters == nullptr)
    {
      return match;
    }
    const float trackX = state->get_x();
    const float trackY = state->get_y();
    const float trackZ = state->get_z();
    const float trackPhi = std::atan2(trackY, trackX);
    const float trackEta = std::asinh(trackZ / std::sqrt(trackX * trackX + trackY * trackY));

    struct Candidate
    {
      float phi, eta, x, y, z, dphi, deta, energy;
    };
    std::optional<Candidate> best;
    float bestDr = 99999;  // a cluster this far away is never chosen
    for (const auto &[key, hcalCluster] : clusters->getClustersMap())
    {
      // Minimum energy cut
      if (hcalCluster->get_energy() < energyLowCut)
      {
        continue;
      }
      if (m_config.verbosity > 10)
      {
        std::cout << "Found a cluster about threshhold energy!" << std::endl;
      }

      // Cluster position, with z scaled to the matching radius
      Candidate candidate{};
      candidate.x = hcalCluster->get_x();
      candidate.y = hcalCluster->get_y();
      candidate.phi = std::atan2(candidate.y, candidate.x);
      candidate.eta = std::asinh(hcalCluster->get_z() / std::sqrt(candidate.x * candidate.x + candidate.y * candidate.y));
      const float radiusScale = radius / std::sqrt(candidate.x * candidate.x + candidate.y * candidate.y);
      candidate.z = radiusScale * hcalCluster->get_z();
      // _ihcal_3x3 = get_e3x3(cluster, _towersIH, 0); //1 for ihcal
      // _ihcal_5x5 = get_e5x5(cluster, _towersIH, 0); //1 for ihcal
      // _ohcal_3x3 = get_e3x3(cluster, _towersOH, 0); //2 for ohcal
      // _ohcal_5x5 = get_e5x5(cluster, _towersOH, 0); //2 for ohcal
      candidate.energy = hcalCluster->get_energy();

      // Requirements for a possible match; the first of equally close clusters wins
      candidate.dphi = std::abs(PiRange(trackPhi - candidate.phi));
      candidate.deta = std::abs(candidate.eta - trackEta);
      const float dz = std::abs(trackZ - candidate.z);
      const float dr = std::sqrt((candidate.dphi * candidate.dphi + candidate.deta * candidate.deta));
      if (candidate.dphi < m_dphi_cut && dz < m_dz_cut && dr < bestDr)
      {
        bestDr = dr;
        best = candidate;
      }
    }

    if (best)
    {
      match.deltaPhi = best->dphi;
      match.deltaEta = best->deta;
      match.clusterEnergy = best->energy;
      if (m_config.verbosity > 5)
      {
        std::cout << "matched tracks!!!" << std::endl;
        std::cout << name << " x = " << best->x << " , y = " << best->y << " , z = " << best->z << " , phi = " << best->phi << " , eta = " << best->eta << std::endl;
        std::cout << "track projected x = " << trackX << " , y = " << trackY << " , z = " << trackZ << " , phi = " << trackPhi << " , eta = " << trackEta << std::endl;
        std::cout << "track px = " << track->get_px() << " , py = " << track->get_py() << " , pz = " << track->get_pz() << " , pt = " << track->get_pt() << " , p = " << track->get_p() << " , charge = " << track->get_charge() << std::endl;
      }
    }
    if (m_config.verbosity > 5)
    {
      std::cout << name << " CLUSTERS MATCHED TO TRACK" << std::endl;
    }
    return match;
  };

  // The 3x3 and 5x5 energies stay NaN until get_e3x3/get_e5x5 exist
  const HcalMatch ihcal = matchHcal("IHCAL", m_ihcal_radius_user, m_ihcal_e_low_cut, clustersIH);
  detector_ihcal_deltaphi[daughter_id] = ihcal.deltaPhi;
  detector_ihcal_deltaeta[daughter_id] = ihcal.deltaEta;
  detector_ihcal_energy_3x3[daughter_id] = std::numeric_limits<float>::quiet_NaN();
  detector_ihcal_energy_5x5[daughter_id] = std::numeric_limits<float>::quiet_NaN();
  detector_ihcal_cluster_energy[daughter_id] = ihcal.clusterEnergy;

  const HcalMatch ohcal = matchHcal("OHCAL", m_ohcal_radius_user, m_ohcal_e_low_cut, clustersOH);
  detector_ohcal_deltaphi[daughter_id] = ohcal.deltaPhi;
  detector_ohcal_deltaeta[daughter_id] = ohcal.deltaEta;
  detector_ohcal_energy_3x3[daughter_id] = std::numeric_limits<float>::quiet_NaN();
  detector_ohcal_energy_5x5[daughter_id] = std::numeric_limits<float>::quiet_NaN();
  detector_ohcal_cluster_energy[daughter_id] = ohcal.clusterEnergy;
}

void KFParticle_caloInfo::Get5x5CellInfo(
  RawClusterDefs::keytype key_in,
  float &E3x3,
  float &E5x5,
  std::vector<unsigned int> &v_emcal_5x5Cell_Phi,
  std::vector<unsigned int> &v_emcal_5x5Cell_Eta,
  std::vector<float> &v_emcal_5x5Cell_E
  ){
  // Make sure energy values are reset to start at 0
  E5x5 = 0.0;
  E3x3 = 0.0;

  // Get cluster from cluster key
  RawCluster *clus = clustersEM->getCluster(key_in);

  // Set up variables for looping over towers
  unsigned int center_phi = std::numeric_limits<int>::quiet_NaN();
  unsigned int center_eta = std::numeric_limits<int>::quiet_NaN();
  float center_energy = -9999;
  const RawCluster::TowerConstRange begin_end_Towers = clus->get_towers();
  RawCluster::TowerConstIterator towersIter;

  // Loop over the towers in the cluster to find the cluster center
  for (towersIter = begin_end_Towers.first; towersIter != begin_end_Towers.second; ++towersIter)
  {
    if (towersIter->second > center_energy)
    {
      // Setup for phi and eta
      RawTowerGeom *tower_geom = EMCalGeo->get_tower_geometry(towersIter->first);
      // Get energy, phi, and eta of center tower
      center_energy = towersIter->second;
      center_phi = EMCalGeo->get_phibin(tower_geom->get_phi());
      center_eta = EMCalGeo->get_etabin(tower_geom->get_eta());
    }
  }  // Now we have the center tower and can grab the 5x5 grid info

  // Vectors used in next for loops
  std::vector<unsigned int> v_phi_tmp;
  std::vector<unsigned int> v_eta_tmp;
  std::vector<float> v_Tower_E;
//   bool printthis = false;

  // Get phi bins, and account for wrap-around case
  for (int i = -2; i <= 2; i++)
  {
    // Wraparound in phi (256 EMCal phi bins)
    int phibin = (static_cast<int>(center_phi) + i + 256) % 256;
    v_phi_tmp.push_back(phibin);
  }

  // Get eta bins, and account for end of acceptance
  for (int i = -2; i <= 2; i++)
  {
    int etabin = center_eta + i;
    // End of eta acceptance case
    if (etabin < 0 || etabin > 95) {
      continue;
    }
    v_eta_tmp.push_back(etabin);
  }

  // Ranges for for-loops
  int phi_range = v_phi_tmp.size();
  int eta_range = v_eta_tmp.size();

  // for loop to fill vectors which will be stored in the KFP output nTuple
  for (int i = 0; i < phi_range; i++)
  {
    // Get ith phi bin
    const unsigned int iphi = v_phi_tmp[i];

    // Add towers to 3x3 if not first or last rows in phi
    bool addto3x3 = false;
    if(i < 4 && i > 0)
    {
      addto3x3 = true;
    }

    // Loop over eta
    for (int j = 0; j < eta_range; j++)
    {
      // Get jth eta bin
      const unsigned int jeta = v_eta_tmp[j];
      // Get key at phi and eta bin
      unsigned int towerinfo_key = TowerInfoDefs::encode_emcal(jeta, iphi);
      // Get energy
      TowerInfo *tower = _towersEM->get_tower_at_key(towerinfo_key);
      float energytmp = tower->get_energy();
      // Add to 5x5 energy float
      E5x5+=energytmp;
      v_Tower_E.push_back(energytmp);
       // Store in vectors
      if(m_config.calo5x5CellInfo)
      {
        v_emcal_5x5Cell_Phi.push_back(iphi);
        v_emcal_5x5Cell_Eta.push_back(jeta);
        v_emcal_5x5Cell_E.push_back(energytmp);
      }

      if(!addto3x3)
      {
        continue; // Skip adding to E3x3 if phi is outside 3x3 grid
      }
      int etadiff = (int) jeta-center_eta;
      if(etadiff < 2 && etadiff > -2)
      {
        E3x3+=energytmp;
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
