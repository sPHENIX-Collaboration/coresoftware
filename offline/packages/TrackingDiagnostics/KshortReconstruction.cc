#include "KshortReconstruction.h"

#include <ffaobjects/EventHeader.h>

#include <trackbase/ActsGeometry.h>
#include <trackbase/TrkrDefs.h>

#include <trackbase_historic/ActsTransformations.h>
#include <trackbase_historic/SvtxPHG4ParticleMap.h>
#include <trackbase_historic/SvtxTrackMap_v2.h>
#include <trackbase_historic/TrackAnalysisUtils.h>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>

#include <trackreco/ActsPropagator.h>

#include <globalvertex/SvtxVertexMap.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

#include <Acts/Surfaces/CylinderSurface.hpp>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wshadow"
#include <ActsExamples/EventData/Trajectories.hpp>
#pragma GCC diagnostic pop

#include <TDatabasePDG.h>
#include <TFile.h>
#include <TH1.h>
#include <TLorentzVector.h>
#include <TNtuple.h>
#include <TSystem.h>

#include <cmath>
#include <utility>

using BoundTrackParam = const Acts::BoundTrackParameters;
using BoundTrackParamResult = Acts::Result<BoundTrackParam>;
using SurfacePtr = std::shared_ptr<const Acts::Surface>;
using Trajectory = ActsExamples::Trajectories;

int KshortReconstruction::process_event(PHCompositeNode *topNode)
{
  EventHeader *evtHeader = findNode::getClass<EventHeader>(topNode, "EventHeader");

  int m_runNumber;
  int m_evtNumber;
  if (evtHeader)
  {
    m_runNumber = evtHeader->get_RunNumber();
    m_evtNumber = evtHeader->get_EvtSequence();
  }
  else
  {
    m_runNumber = m_evtNumber = -1;
  }

  // Truth matching setup. Setting IDs and getting nodes
  if (m_truth_match)
  {
    if (m_used_string)
    {
      m_mother_id = getMotherPDG();
    }

    m_truthinfo = findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo");

    if (!m_truthinfo)  // Missing truth info container. Disable truth matching
    {
      m_truth_match = false;
    }
  }

  // Loop over tracks and check for close DCA match with all other tracks
  for (auto tr1_it = m_svtxTrackMap->begin(); tr1_it != m_svtxTrackMap->end(); ++tr1_it)
  {
    auto id1 = tr1_it->first;
    auto *tr1 = tr1_it->second;

    // Truth matching. Let's see if this track came from the right mother
    if (m_truth_match)
    {
      truth_particle_1 = getTruthTrack(tr1, topNode);

      if (truth_particle_1 == nullptr)
      {
        continue;
      }

      int parent_id = truth_particle_1->get_parent_id();
      if (parent_id == 0)  // Particle is primary. Trying to access its parent returns nullptr
      {
        continue;
      }

      PHG4Particle *g4mother = m_truthinfo->GetParticle(parent_id);

      if (g4mother == nullptr || (abs(g4mother->get_pid()) != abs(m_mother_id)))  // PID check
      {
        continue;
      }

      truth_mother_id_particle_1 = g4mother->get_barcode();
    }

    if (tr1->get_quality() > _qual_cut)
    {
      continue;
    }
    if (tr1->get_pt() < track_pt_cut)
    {
      continue;
    }

    short int crossing1 = tr1->get_crossing();
    double this_dca_cut = track_dca_cut;

    TrackSeed *siliconseed1 = tr1->get_silicon_seed();  // v4 and earlier
    if (!siliconseed1)
    {
      auto silseedid1 = tr1->get_silicon_seed_id();  // v5
      if (silseedid1 != USHRT_MAX)
      {
        siliconseed1 = m_silseedMap->get(silseedid1);
      }
    }

    if (!siliconseed1)
    {
      this_dca_cut *= 5;
      if (Verbosity() > 2)
      {
        std::cout << "silicon seed not found" << std::endl;
      }
      if (_require_mvtx)
      {
        continue;
      }
    }

    std::vector<unsigned int> nstates1 = getTrackStates(tr1);
    unsigned int track1_mvtx_state_size = nstates1[0];
    unsigned int track1_intt_state_size = nstates1[1];

    unsigned int track1_silicon_cluster_size = std::numeric_limits<unsigned int>::quiet_NaN();
    if (siliconseed1)
    {
      track1_silicon_cluster_size = siliconseed1->size_cluster_keys();
    }

    std::vector<TrkrDefs::cluskey> ckeys1;
    if (siliconseed1)
    {
      ckeys1.insert(ckeys1.end(), siliconseed1->begin_cluster_keys(), siliconseed1->end_cluster_keys());
    }

    unsigned int track1_mvtx_cluster_size = 0;
    unsigned int track1_intt_cluster_size = 0;
    for (const auto &ckey : ckeys1)
    {
      auto detid = TrkrDefs::getTrkrId(ckey);
      if (detid == TrkrDefs::TrkrId::mvtxId)
      {
        track1_mvtx_cluster_size++;
      }
      else if (detid == TrkrDefs::TrkrId::inttId)
      {
        track1_intt_cluster_size++;
      }
    }

    Acts::Vector3 pos1(tr1->get_x(), tr1->get_y(), tr1->get_z());
    Acts::Vector3 mom1(tr1->get_px(), tr1->get_py(), tr1->get_pz());
    Acts::Vector3 dcaVals1 = calculateDca(tr1, mom1, pos1);
    if (fabs(dcaVals1(0)) < this_dca_cut || fabs(dcaVals1(1)) < this_dca_cut)
    {
      //	std::cout << "  tr1 failed dca cuts " << std::endl;
      continue;
    }
    // look for close DCA matches with all other such tracks
    for (auto tr2_it = std::next(tr1_it); tr2_it != m_svtxTrackMap->end(); ++tr2_it)
    {
      auto id2 = tr2_it->first;
      auto *tr2 = tr2_it->second;

      // Truth matching. Let's see if this track came from the right mother
      if (m_truth_match)
      {
        truth_particle_2 = getTruthTrack(tr2, topNode);

        if (truth_particle_2 == nullptr)
        {
          continue;
        }

        int parent_id = truth_particle_2->get_parent_id();
        if (parent_id == 0)  // Particle is primary. Trying to access its parent returns nullptr
        {
          continue;
        }
        PHG4Particle *g4mother = m_truthinfo->GetParticle(parent_id);

        if (g4mother == nullptr || (abs(g4mother->get_pid()) != abs(m_mother_id)))  // PID check
        {
          continue;
        }

        truth_mother_id_particle_2 = g4mother->get_barcode();

        // Check that the two tracks came from the same mother
        if (truth_mother_id_particle_1 != truth_mother_id_particle_2)
        {
          continue;
        }
      }

      // dca xy and dca z cut here compare to track dca cut
      Acts::Vector3 pos2(tr2->get_x(), tr2->get_y(), tr2->get_z());
      Acts::Vector3 mom2(tr2->get_px(), tr2->get_py(), tr2->get_pz());
      Acts::Vector3 dcaVals2 = calculateDca(tr2, mom2, pos2);

      if (tr2->get_quality() > _qual_cut)
      {
        continue;
      }
      if (tr2->get_pt() < track_pt_cut)
      {
        continue;
      }

      short int crossing2 = tr2->get_crossing();
      double this_dca_cut2 = track_dca_cut;

      TrackSeed *siliconseed2 = tr2->get_silicon_seed();  // v4 and earlier
      if (!siliconseed2)
      {
        auto silseedid2 = tr2->get_silicon_seed_id();  // v5
        if (silseedid2 != USHRT_MAX)
        {
          siliconseed2 = m_silseedMap->get(silseedid2);
        }
      }

      if (!siliconseed2)
      {
        this_dca_cut2 *= 5;
        if (Verbosity() > 2)
        {
          std::cout << "silicon seed not found" << std::endl;
        }
        if (_require_mvtx)
        {
          continue;
        }
      }

      std::vector<unsigned int> nstates2 = getTrackStates(tr2);
      unsigned int track2_mvtx_state_size = nstates2[0];
      unsigned int track2_intt_state_size = nstates2[1];

      unsigned int track2_silicon_cluster_size = std::numeric_limits<unsigned int>::quiet_NaN();
      if (siliconseed2)
      {
        track2_silicon_cluster_size = siliconseed2->size_cluster_keys();
      }

      std::vector<TrkrDefs::cluskey> ckeys2;
      if (siliconseed2)
      {
        ckeys2.insert(ckeys2.end(), siliconseed2->begin_cluster_keys(), siliconseed2->end_cluster_keys());
      }

      unsigned int track2_mvtx_cluster_size = 0;
      unsigned int track2_intt_cluster_size = 0;
      for (const auto &ckey : ckeys2)
      {
        auto detid = TrkrDefs::getTrkrId(ckey);
        if (detid == TrkrDefs::TrkrId::mvtxId)
        {
          track2_mvtx_cluster_size++;
        }
        else if (detid == TrkrDefs::TrkrId::inttId)
        {
          track2_intt_cluster_size++;
        }
      }

      if (fabs(dcaVals2(0)) < this_dca_cut2 || fabs(dcaVals2(1)) < this_dca_cut2)
      {
        continue;
      }

      // find pair DCA of these two tracks
      if (Verbosity() > 3)
      {
        std::cout << "Check pair DCA for tracks " << id1 << " and  " << id2 << std::endl;
      }

      if (tr1->get_charge() == tr2->get_charge())
      {
        // continue;
      }

      // declare these variables to pass into findPCAtwoTracks and fillHistogram by reference
      double pair_dca;
      Acts::Vector3 pca_rel1;
      Acts::Vector3 pca_rel2;
      double invariantMass;
      double invariantPt;
      float invariantPhi;
      float rapidity;
      float pseudorapidity;

      // Initial calculation of point of closest approach between the two tracks
      // This presently assumes straight line tracks to get a rough answer
      // Should update to use circles instead?
      findPcaTwoTracks(pos1, pos2, mom1, mom2, pca_rel1, pca_rel2, pair_dca);
      // tracks with small relative pca are k short candidates
      if (abs(pair_dca) < pair_dca_cut)
      {
        // Pair pca and dca were calculated with nominal track parameters and are approximate
        // Project tracks to this rough pca
        Eigen::Vector3d projected_pos1;
        Eigen::Vector3d projected_mom1;
        Eigen::Vector3d projected_pos2;
        Eigen::Vector3d projected_mom2;

        bool ret1 = projectTrackToPoint(tr1, pca_rel1, projected_pos1, projected_mom1);
        bool ret2 = projectTrackToPoint(tr2, pca_rel2, projected_pos2, projected_mom2);

        if (!ret1 || !ret2)
        {
          continue;
        }

        // recalculate pca starting with projected position and momentum
        double pair_dca_proj;
        Acts::Vector3 pca_rel1_proj;
        Acts::Vector3 pca_rel2_proj;
        findPcaTwoTracks(projected_pos1, projected_pos2, projected_mom1, projected_mom2, pca_rel1_proj, pca_rel2_proj, pair_dca_proj);

        // if(pair_dca_proj > pair_dca_cut) continue;

        // calculate both ways if decaymass1 and decaymass2 are different
        int ncombinations = 1;
        if (decaymass1 != decaymass2)
        {
          ncombinations = 2;
        }
        for (int icomb = 0; icomb < ncombinations; ++icomb)
        {
          float decaymassa = decaymass1;
          float decaymassb = decaymass2;
          if (icomb == 1)
          {
            decaymassa = decaymass2;
            decaymassb = decaymass1;
          }

          // invariant mass is calculated in this method
          fillHistogram(projected_mom1, projected_mom2, recomass, invariantMass, invariantPt, invariantPhi, rapidity, pseudorapidity, decaymassa, decaymassb);

          if (Verbosity() > 1)
          {
            std::cout << "Accepted Track Pair" << " id1 " << id1 << " id2 " << id2 << " crossing1 " << crossing1 << " crossing2 " << crossing2 << std::endl;
            std::cout << "  invariant mass: " << invariantMass << " decaymassa " << decaymassa << " decaymassb " << decaymassb << std::endl;
            std::cout << "  track1 dca_cut: " << this_dca_cut << " track2 dca_cut: " << this_dca_cut2 << std::endl;
            std::cout << "  dca3dxy1,dca3dz1,phi1: " << dcaVals1(0) << "  " << dcaVals1(1) << "  " << dcaVals1(2) << std::endl;
            std::cout << "  dca3dxy2,dca3dz2,phi2: " << dcaVals2(0) << "  " << dcaVals2(1) << "  " << dcaVals2(2) << std::endl;
            std::cout << "  Initial:  pca_rel1: " << pca_rel1(0) << "  " << pca_rel1(1) << "  " << pca_rel1(2) << std::endl;
            std::cout << "  Initial:  pca_rel2: " << pca_rel2(0) << "  " << pca_rel2(1) << "  " << pca_rel2(2) << std::endl;
            std::cout << "  Initial: mom1: " << mom1(0) << " " << mom1(1) << "  " << mom1(2) << std::endl;
            std::cout << "  Initial: mom2: " << mom2(0) << "  " << mom2(1) << "  " << mom2(2) << std::endl;
            std::cout << "  Proj_pca_rel:  proj_pos1: " << projected_pos1(0) << "  " << projected_pos1(1) << "  " << projected_pos1(2) << std::endl;
            std::cout << "  Proj_pca_rel:  proj_pos2: " << projected_pos2(0) << "  " << projected_pos2(1) << "  " << projected_pos2(2) << std::endl;
            std::cout << "  proj_mom1: " << projected_mom1(0) << "  " << projected_mom1(1) << "  " << projected_mom1(2) << std::endl;
            std::cout << "  proj_mom2: " << projected_mom2(0) << "  " << projected_mom2(1) << "  " << projected_mom2(2) << std::endl;
            std::cout << "  Relative PCA = " << abs(pair_dca) << " pca_cut = " << pair_dca_cut << std::endl;
            std::cout << "  charge 1: " << tr1->get_charge() << " charge2: " << tr2->get_charge() << std::endl;
            std::cout << "  found viable projection" << std::endl;
            std::cout << "  Final: pca_rel1_proj: " << pca_rel1_proj(0) << "  " << pca_rel1_proj(1) << "  " << pca_rel1_proj(2) << std::endl;
            std::cout << "  Final: pca_rel2_proj: " << pca_rel2_proj(0) << "  " << pca_rel2_proj(1) << "  " << pca_rel2_proj(2) << std::endl;
            std::cout << "  Final: mom1: " << projected_mom1(0) << "  " << projected_mom1(1) << "  " << projected_mom1(2) << std::endl;
            std::cout << "  Final: mom2: " << projected_mom2(0) << "  " << projected_mom2(1) << "  " << projected_mom2(2) << std::endl;
          }

          fillNtp(tr1, tr2, decaymassa, decaymassb, dcaVals1, dcaVals2, pca_rel1, pca_rel2, pair_dca, invariantMass, invariantPt, invariantPhi, rapidity, pseudorapidity, projected_pos1, projected_pos2, projected_mom1, projected_mom2, pca_rel1_proj, pca_rel2_proj, pair_dca_proj, track1_silicon_cluster_size, track2_silicon_cluster_size, track1_mvtx_cluster_size, track1_mvtx_state_size, track1_intt_cluster_size, track1_intt_state_size, track2_mvtx_cluster_size, track2_mvtx_state_size, track2_intt_cluster_size, track2_intt_state_size, m_runNumber, m_evtNumber);
        }

        if (m_save_tracks)
        {
          m_output_trackMap = findNode::getClass<SvtxTrackMap>(topNode, m_output_trackMap_node_name);
          m_output_trackMap->insertWithKey(tr1, tr1->get_id());
          m_output_trackMap->insertWithKey(tr2, tr2->get_id());
        }
      }
    }
  }
  return 0;
}

std::vector<unsigned int> KshortReconstruction::getTrackStates(SvtxTrack *track)
{
  std::vector<unsigned int> nstates;
  unsigned int nmapsstate = 0;
  unsigned int ninttstate = 0;
  unsigned int ntpcstate = 0;
  unsigned int nmmsstate = 0;

  // the track states from the Acts fit are fitted to fully corrected clusters, and are on the surface
  for (auto state_iter = track->begin_states();
       state_iter != track->end_states();
       ++state_iter)
  {
    SvtxTrackState *tstate = state_iter->second;
    auto stateckey = tstate->get_cluskey();

    switch (TrkrDefs::getTrkrId(stateckey))
    {
    case TrkrDefs::mvtxId:
      nmapsstate++;
      break;
    case TrkrDefs::inttId:
      ninttstate++;
      break;
    case TrkrDefs::tpcId:
      ntpcstate++;
      break;
    case TrkrDefs::micromegasId:
      nmmsstate++;
      break;
    default:
      break;
    }
  }
  nstates.push_back(nmapsstate);
  nstates.push_back(ninttstate);
  nstates.push_back(ntpcstate);
  nstates.push_back(nmmsstate);

  return nstates;
}

void KshortReconstruction::fillNtp(SvtxTrack *track1, SvtxTrack *track2, float mass1, float mass2, Acts::Vector3 dcavals1, Acts::Vector3 dcavals2, Acts::Vector3 pca_rel1, Acts::Vector3 pca_rel2, double pair_dca, double invariantMass, double invariantPt, float invariantPhi, float rapidity, float pseudorapidity, Eigen::Vector3d projected_pos1, Eigen::Vector3d projected_pos2, Eigen::Vector3d projected_mom1, Eigen::Vector3d projected_mom2, Acts::Vector3 pca_rel1_proj, Acts::Vector3 pca_rel2_proj, double pair_dca_proj, unsigned int track1_silicon_cluster_size, unsigned int track2_silicon_cluster_size, unsigned int track1_mvtx_cluster_size, unsigned int track1_mvtx_state_size, unsigned int track1_intt_cluster_size, unsigned int track1_intt_state_size, unsigned int track2_mvtx_cluster_size, unsigned int track2_mvtx_state_size, unsigned int track2_intt_cluster_size, unsigned int track2_intt_state_size, int runNumber, int eventNumber)
{
  double px1 = track1->get_px();
  double py1 = track1->get_py();
  double pz1 = track1->get_pz();

  auto *tpcSeed1 = track1->get_tpc_seed();
  if (!tpcSeed1)
  {
    auto tpcseedid1 = track1->get_tpc_seed_id();
    if (tpcseedid1 != USHRT_MAX)
    {
      tpcSeed1 = m_tpcseedMap->get(tpcseedid1);
    }
  }
  size_t tpcClusters1 = 0;
  if (tpcSeed1)
  {
    tpcClusters1 = tpcSeed1->size_cluster_keys();
  }

  double eta1 = asinh(pz1 / sqrt(pow(px1, 2) + pow(py1, 2)));

  double px2 = track2->get_px();
  double py2 = track2->get_py();
  double pz2 = track2->get_pz();

  auto *tpcSeed2 = track2->get_tpc_seed();
  if (!tpcSeed2)
  {
    auto tpcseedid2 = track2->get_tpc_seed_id();
    if (tpcseedid2 != USHRT_MAX)
    {
      tpcSeed2 = m_tpcseedMap->get(tpcseedid2);
    }
  }
  size_t tpcClusters2 = 0;
  if (tpcSeed2)
  {
    tpcClusters2 = tpcSeed2->size_cluster_keys();
  }

  double eta2 = asinh(pz2 / sqrt(pow(px2, 2) + pow(py2, 2)));

  auto vtxid = track1->get_vertex_id();

  int ntracks_vertex = 0;
  Acts::Vector3 vertex(0, 0, track1->get_z());  // fake primary vertex
  auto *svtxVertex = m_vertexMap->get(vtxid);
  int vertex_unbiased = 0;
  if (svtxVertex)
  {
    vertex(0) = svtxVertex->get_x();
    vertex(1) = svtxVertex->get_y();
    vertex(2) = svtxVertex->get_z();
    ntracks_vertex = svtxVertex->size_tracks();

    // vertex without both decay tracks, and the track DCAs relative to it
    if (m_unbiased_vertex)
    {
      vertex = unbiasedVertexPosition(svtxVertex, {track1, track2}, vertex_unbiased);
      ++m_n_unbiased_pair;
      if (vertex_unbiased < 0)
      {
        ++m_n_unbiased_pair_failed;
      }
      const Acts::Vector3 pos1(track1->get_x(), track1->get_y(), track1->get_z());
      const Acts::Vector3 mom1(track1->get_px(), track1->get_py(), track1->get_pz());
      const Acts::Vector3 pos2(track2->get_x(), track2->get_y(), track2->get_z());
      const Acts::Vector3 mom2(track2->get_px(), track2->get_py(), track2->get_pz());
      dcavals1 = dcaToPoint(mom1, pos1, vertex);
      dcavals2 = dcaToPoint(mom2, pos2, vertex);
    }
  }
  else if (m_unbiased_vertex)
  {
    // no vertex: flag the row, and give both DCAs relative to the fallback
    // vertex used for the path length
    vertex_unbiased = -2;
    ++m_n_unbiased_pair;
    ++m_n_unbiased_pair_novertex;
    const Acts::Vector3 pos1(track1->get_x(), track1->get_y(), track1->get_z());
    const Acts::Vector3 mom1(track1->get_px(), track1->get_py(), track1->get_pz());
    const Acts::Vector3 pos2(track2->get_x(), track2->get_y(), track2->get_z());
    const Acts::Vector3 mom2(track2->get_px(), track2->get_py(), track2->get_pz());
    dcavals1 = dcaToPoint(mom1, pos1, vertex);
    dcavals2 = dcaToPoint(mom2, pos2, vertex);
  }

  Acts::Vector3 pathLength = (pca_rel1 + pca_rel2) * 0.5 - vertex;
  Acts::Vector3 pathLength_proj = (pca_rel1_proj + pca_rel2_proj) * 0.5 - vertex;

  float mag_pathLength = sqrt(pow(pathLength(0), 2) + pow(pathLength(1), 2) + pow(pathLength(2), 2));
  float mag_pathLength_proj = sqrt(pow(pathLength_proj(0), 2) + pow(pathLength_proj(1), 2) + pow(pathLength_proj(2), 2));

  Acts::Vector3 projected_momentum = projected_mom1 + projected_mom2;
  float cos_theta_reco = pathLength_proj.dot(projected_momentum) / (projected_momentum.norm() * pathLength_proj.norm());

  float reco_info[] = {(float) track1->get_id(), mass1, (float) track1->get_crossing(), track1->get_x(), track1->get_y(), track1->get_z(), track1->get_px(), track1->get_py(), track1->get_pz(), (float) dcavals1(0), (float) dcavals1(1), (float) dcavals1(2), (float) pca_rel1(0), (float) pca_rel1(1), (float) pca_rel1(2), (float) eta1, (float) track1->get_charge(), (float) tpcClusters1, (float) track2->get_id(), mass2, (float) track2->get_crossing(), track2->get_x(), track2->get_y(), track2->get_z(), track2->get_px(), track2->get_py(), track2->get_pz(), (float) dcavals2(0), (float) dcavals2(1), (float) dcavals2(2), (float) pca_rel2(0), (float) pca_rel2(1), (float) pca_rel2(2), (float) eta2, (float) track2->get_charge(), (float) tpcClusters2, (float) ntracks_vertex, (float) vertex(0), (float) vertex(1), (float) vertex(2), (float) pair_dca, (float) invariantMass, (float) invariantPt, invariantPhi, (float) pathLength(0), (float) pathLength(1), (float) pathLength(2), mag_pathLength, rapidity, pseudorapidity, (float) projected_pos1(0), (float) projected_pos1(1), (float) projected_pos1(2), (float) projected_pos2(0), (float) projected_pos2(1), (float) projected_pos2(2), (float) projected_mom1(0), (float) projected_mom1(1), (float) projected_mom1(2), (float) projected_mom2(0), (float) projected_mom2(1), (float) projected_mom2(2), (float) pca_rel1_proj(0), (float) pca_rel1_proj(1), (float) pca_rel1_proj(2), (float) pca_rel2_proj(0), (float) pca_rel2_proj(1), (float) pca_rel2_proj(2), (float) pair_dca_proj, (float) pathLength_proj(0), (float) pathLength_proj(1), (float) pathLength_proj(2), mag_pathLength_proj, track1->get_quality(), track2->get_quality(), cos_theta_reco, (float) track1_silicon_cluster_size, (float) track2_silicon_cluster_size, (float) track1_mvtx_cluster_size, (float) track1_mvtx_state_size, (float) track1_intt_cluster_size, (float) track1_intt_state_size, (float) track2_mvtx_cluster_size, (float) track2_mvtx_state_size, (float) track2_intt_cluster_size, (float) track2_intt_state_size, (float) runNumber, (float) eventNumber, (float) vertex_unbiased};

  // the last entry is only booked with setUnbiasedVertex
  ntp_reco_info->Fill(reco_info);
}

/*
void KshortReconstruction::fillNtp(SvtxTrack* track1, SvtxTrack* track2, Acts::Vector3 dcavals1, Acts::Vector3 dcavals2, Acts::Vector3 pca_rel1, Acts::Vector3 pca_rel2, double pair_dca, double invariantMass, double invariantPt, float invariantPhi, float rapidity, float pseudorapidity, Eigen::Vector3d projected_pos1, Eigen::Vector3d projected_pos2, Eigen::Vector3d projected_mom1, Eigen::Vector3d projected_mom2, Acts::Vector3 pca_rel1_proj, Acts::Vector3 pca_rel2_proj, double pair_dca_proj, unsigned int track1_silicon_cluster_size, unsigned int track2_silicon_cluster_size, unsigned int track1_mvtx_cluster_size,  unsigned int track1_mvtx_state_size, unsigned int track1_intt_cluster_size,  unsigned int track1_intt_state_size, unsigned int track2_mvtx_cluster_size,  unsigned int track2_mvtx_state_size, unsigned int track2_intt_cluster_size,  unsigned int track2_intt_state_size, int runNumber, int eventNumber)
{
  double px1 = track1->get_px();
  double py1 = track1->get_py();
  double pz1 = track1->get_pz();
  auto *tpcSeed1 = track1->get_tpc_seed();
  size_t tpcClusters1 = tpcSeed1->size_cluster_keys();
  double eta1 = asinh(pz1 / sqrt(pow(px1, 2) + pow(py1, 2)));

  double px2 = track2->get_px();
  double py2 = track2->get_py();
  double pz2 = track2->get_pz();
  auto *tpcSeed2 = track2->get_tpc_seed();
  size_t tpcClusters2 = tpcSeed2->size_cluster_keys();
  double eta2 = asinh(pz2 / sqrt(pow(px2, 2) + pow(py2, 2)));

  auto vtxid = track1->get_vertex_id();

  Acts::Vector3 vertex(0, 0, track1->get_z());  // fake primary vertex
  auto *svtxVertex = m_vertexMap->get(vtxid);
  if (svtxVertex)
  {
    vertex(0) = svtxVertex->get_x();
    vertex(1) =  svtxVertex->get_y();
    vertex(2) = svtxVertex->get_z();
  }

  Acts::Vector3 pathLength = (pca_rel1 + pca_rel2) * 0.5 - vertex;
  Acts::Vector3 pathLength_proj = (pca_rel1_proj + pca_rel2_proj) * 0.5 - vertex;

  float mag_pathLength = sqrt(pow(pathLength(0), 2) + pow(pathLength(1), 2) + pow(pathLength(2), 2));
  float mag_pathLength_proj = sqrt(pow(pathLength_proj(0), 2) + pow(pathLength_proj(1), 2) + pow(pathLength_proj(2), 2));

  Acts::Vector3 projected_momentum = projected_mom1 + projected_mom2;
  float cos_theta_reco = pathLength_proj.dot(projected_momentum) / (projected_momentum.norm() * pathLength_proj.norm());


  float reco_info[] = {(float) track1->get_id(), (float) track1->get_crossing(), track1->get_x(), track1->get_y(), track1->get_z(), track1->get_px(), track1->get_py(), track1->get_pz(), (float) dcavals1(0), (float) dcavals1(1), (float) dcavals1(2), (float) pca_rel1(0), (float) pca_rel1(1), (float) pca_rel1(2), (float) eta1, (float) track1->get_charge(), (float) tpcClusters1, (float) track2->get_id(), (float) track2->get_crossing(), track2->get_x(), track2->get_y(), track2->get_z(), track2->get_px(), track2->get_py(), track2->get_pz(), (float) dcavals2(0), (float) dcavals2(1), (float) dcavals2(2), (float) pca_rel2(0), (float) pca_rel2(1), (float) pca_rel2(2), (float) eta2, (float) track2->get_charge(), (float) tpcClusters2, (float) vertex(0), (float) vertex(1), (float) vertex(2), (float) pair_dca, (float) invariantMass, (float) invariantPt, invariantPhi, (float) pathLength(0), (float) pathLength(1), (float) pathLength(2), mag_pathLength, rapidity, pseudorapidity, (float) projected_pos1(0), (float) projected_pos1(1), (float) projected_pos1(2), (float) projected_pos2(0), (float) projected_pos2(1), (float) projected_pos2(2), (float) projected_mom1(0), (float) projected_mom1(1), (float) projected_mom1(2), (float) projected_mom2(0), (float) projected_mom2(1), (float) projected_mom2(2), (float) pca_rel1_proj(0), (float) pca_rel1_proj(1), (float) pca_rel1_proj(2), (float) pca_rel2_proj(0), (float) pca_rel2_proj(1), (float) pca_rel2_proj(2), (float) pair_dca_proj, (float) pathLength_proj(0), (float) pathLength_proj(1), (float) pathLength_proj(2), mag_pathLength_proj, track1->get_quality(), track2->get_quality(), cos_theta_reco, (float) track1_silicon_cluster_size, (float) track2_silicon_cluster_size, (float) track1_mvtx_cluster_size, (float) track1_mvtx_state_size, (float) track1_intt_cluster_size,  (float) track1_intt_state_size, (float) track2_mvtx_cluster_size, (float) track2_mvtx_state_size,  (float) track2_intt_cluster_size, (float) track2_intt_state_size, (float) runNumber, (float) eventNumber};

  ntp_reco_info->Fill(reco_info);
}
*/

void KshortReconstruction::fillHistogram(Eigen::Vector3d mom1, Eigen::Vector3d mom2, TH1 *massreco, double &invariantMass, double &invariantPt, float &invariantPhi, float &rapidity, float &pseudorapidity, float &decaymassa, float &decaymassb)
{
  double E1 = sqrt(pow(mom1(0), 2) + pow(mom1(1), 2) + pow(mom1(2), 2) + pow(decaymassa, 2));
  double E2 = sqrt(pow(mom2(0), 2) + pow(mom2(1), 2) + pow(mom2(2), 2) + pow(decaymassb, 2));

  TLorentzVector v1(mom1(0), mom1(1), mom1(2), E1);
  TLorentzVector v2(mom2(0), mom2(1), mom2(2), E2);

  TLorentzVector tsum;
  tsum = v1 + v2;

  rapidity = tsum.Rapidity();
  pseudorapidity = tsum.Eta();
  invariantMass = tsum.M();
  invariantPt = tsum.Pt();
  invariantPhi = tsum.Phi();

  if (Verbosity() > 1)
  {
    std::cout << "px1: " << mom1(0) << " py1: " << mom1(1) << " pz1: " << mom1(2) << " mass " << decaymassa << " E1: " << E1 << std::endl;
    std::cout << "px2: " << mom2(0) << " py2: " << mom2(1) << " pz2: " << mom2(2) << "  mass2 " << decaymassb << " E2: " << E2 << std::endl;
    std::cout << "tsum: " << tsum(0) << " " << tsum(1) << " " << tsum(2) << " " << tsum(3) << std::endl;
    std::cout << "invariant mass: " << invariantMass << " invariant Pt: " << invariantPt << " invariantPhi: " << invariantPhi << std::endl;
  }

  if (invariantPt > invariant_pt_cut)
  {
    massreco->Fill(invariantMass);
  }
}

bool KshortReconstruction::projectTrackToPoint(SvtxTrack *track, Eigen::Vector3d PCA, Eigen::Vector3d &pos, Eigen::Vector3d &mom)
{
  bool ret = true;

  /// create perigee surface
  ActsPropagator actsPropagator(_tGeometry);
  auto perigee = actsPropagator.makeVertexSurface(PCA);  // PCA is in cm here
  auto params = actsPropagator.makeTrackParams(track, m_vertexMap);
  if (!params.ok())
  {
    return false;
  }
  auto result = actsPropagator.propagateTrack(params.value(), perigee);

  if (result.ok())
  {
    auto projectionPos = result.value().second.position(_tGeometry->geometry().getGeoContext());
    const auto momentum = result.value().second.momentum();
    pos(0) = projectionPos.x() / Acts::UnitConstants::cm;
    pos(1) = projectionPos.y() / Acts::UnitConstants::cm;
    pos(2) = projectionPos.z() / Acts::UnitConstants::cm;

    if (Verbosity() > 2)
    {
      std::cout << "                 Input PCA " << PCA << "  projection out " << pos << std::endl;
    }

    mom(0) = momentum.x();
    mom(1) = momentum.y();
    mom(2) = momentum.z();
  }
  else
  {
    pos(0) = track->get_x();
    pos(1) = track->get_y();
    pos(2) = track->get_z();

    mom(0) = track->get_px();
    mom(1) = track->get_py();
    mom(2) = track->get_pz();

    if (Verbosity() > 0)
    {
      std::cout << result.error() << std::endl;
      std::cout << result.error().message() << std::endl;
      std::cout << " Failed projection of track with: " << std::endl;
      std::cout << " x,y,z = " << track->get_x() << "  " << track->get_y() << "  " << track->get_z() << std::endl;
      std::cout << " px,py,pz = " << track->get_px() << "  " << track->get_py() << "  " << track->get_pz() << std::endl;
      std::cout << " to point (x,y,z) = " << PCA(0) / Acts::UnitConstants::cm << "  " << PCA(1) / Acts::UnitConstants::cm << "  " << PCA(2) / Acts::UnitConstants::cm << std::endl;
    }

    //    ret = false;
  }

  return ret;
}

bool KshortReconstruction::projectTrackToCylinder(SvtxTrack *track, double Radius, Eigen::Vector3d &pos, Eigen::Vector3d &mom)
{
  // Make a cylinder surface at the radius and project the track to that
  bool ret = true;
  const double eta = 2.0;
  const double theta = 2. * atan(exp(-eta));
  const double halfZ = Radius / tan(theta) * Acts::UnitConstants::cm;
  Radius *= Acts::UnitConstants::cm;

  /// Make a cylindrical surface at (0,0,0) aligned along the z axis
  auto transform = Acts::Transform3::Identity();

  std::shared_ptr<Acts::CylinderSurface> cylSurf =
      Acts::Surface::makeShared<Acts::CylinderSurface>(transform,
                                                       Radius,
                                                       halfZ);
  ActsPropagator actsPropagator(_tGeometry);
  auto params = actsPropagator.makeTrackParams(track, m_vertexMap);
  if (!params.ok())
  {
    return false;
  }

  auto result = actsPropagator.propagateTrack(params.value(), cylSurf);
  if (result.ok())
  {
    auto projectionPos = result.value().second.position(_tGeometry->geometry().getGeoContext());
    const auto momentum = result.value().second.momentum();
    pos(0) = projectionPos.x() / Acts::UnitConstants::cm;
    pos(1) = projectionPos.y() / Acts::UnitConstants::cm;
    pos(2) = projectionPos.z() / Acts::UnitConstants::cm;

    mom(0) = momentum.x();
    mom(1) = momentum.y();
    mom(2) = momentum.z();
  }
  else
  {
    ret = false;
  }

  return ret;
}

Acts::Vector3 KshortReconstruction::getVertex(SvtxTrack *track)
{
  auto vertexId = track->get_vertex_id();
  const SvtxVertex *svtxVertex = m_vertexMap->get(vertexId);
  Acts::Vector3 vertex = Acts::Vector3::Zero();
  if (svtxVertex)
  {
    vertex(0) = svtxVertex->get_x() * Acts::UnitConstants::cm;
    vertex(1) = svtxVertex->get_y() * Acts::UnitConstants::cm;
    vertex(2) = svtxVertex->get_z() * Acts::UnitConstants::cm;
  }

  return vertex;
}

void KshortReconstruction::findPcaTwoTracks(const Acts::Vector3 &pos1, const Acts::Vector3 &pos2, Acts::Vector3 mom1, Acts::Vector3 mom2, Acts::Vector3 &pca1, Acts::Vector3 &pca2, double &dca) const
{
  TLorentzVector v1;
  TLorentzVector v2;

  double px1 = mom1(0);
  double py1 = mom1(1);
  double pz1 = mom1(2);
  double px2 = mom2(0);
  double py2 = mom2(1);
  double pz2 = mom2(2);

  // calculate lorentz vector
  const Eigen::Vector3d &a1 = pos1;
  const Eigen::Vector3d &a2 = pos2;

  Eigen::Vector3d b1(px1, py1, pz1);
  Eigen::Vector3d b2(px2, py2, pz2);

  // The shortest distance between two skew lines described by
  //  a1 + c * b1
  //  a2 + d * b2
  // where a1, a2, are vectors representing points on the lines, b1, b2 are direction vectors, and c and d are scalars
  // dca = (b1 x b2) .(a2-a1) / |b1 x b2|

  // bcrossb/mag_bcrossb is a unit vector perpendicular to both direction vectors b1 and b2
  auto bcrossb = b1.cross(b2);
  auto mag_bcrossb = bcrossb.norm();
  // a2-a1 is the vector joining any arbitrary points on the two lines
  auto aminusa = a2 - a1;

  // The DCA of these two lines is the projection of a2-a1 along the direction of the perpendicular to both
  // remember that a2-a1 is longer than (or equal to) the dca by definition
  dca = 999;
  if (mag_bcrossb != 0)
  {
    dca = bcrossb.dot(aminusa) / mag_bcrossb;
  }
  else
  {
    return;  // same track, skip combination
  }

  // get the points at which the normal to the lines intersect the lines, where the lines are perpendicular

  // coderabbit suggestion
  const double b1b1 = b1.dot(b1);
  const double b2b2 = b2.dot(b2);
  const double b1b2 = b1.dot(b2);
  const double denom = b1b1 * b2b2 - b1b2 * b1b2;
  if (std::abs(denom) < 1e-12)
  {
    return;
  }
  const Eigen::Vector3d w0 = a1 - a2;
  const double c = (b1b2 * b2.dot(w0) - b2b2 * b1.dot(w0)) / denom;
  const double d = (b1b1 * b2.dot(w0) - b1b2 * b1.dot(w0)) / denom;

  // then the points of closest approach are:
  pca1 = a1 + c * b1;
  pca2 = a2 + d * b2;

  return;
}

/*
void KshortReconstruction::findPcaTwoTracks(const Acts::Vector3& pos1, const Acts::Vector3& pos2, Acts::Vector3 mom1, Acts::Vector3 mom2, Acts::Vector3& pca1, Acts::Vector3& pca2, double& dca) const
{
  TLorentzVector v1;
  TLorentzVector v2;

  double px1 = mom1(0);
  double py1 = mom1(1);
  double pz1 = mom1(2);
  double px2 = mom2(0);
  double py2 = mom2(1);
  double pz2 = mom2(2);

  Float_t E1 = sqrt(pow(px1, 2) + pow(py1, 2) + pow(pz1, 2) + pow(decaymass, 2));
  Float_t E2 = sqrt(pow(px2, 2) + pow(py2, 2) + pow(pz2, 2) + pow(decaymass, 2));

  v1.SetPxPyPzE(px1, py1, pz1, E1);
  v2.SetPxPyPzE(px2, py2, pz2, E2);

  // calculate lorentz vector
  const Eigen::Vector3d& a1 = pos1;
  const Eigen::Vector3d& a2 = pos2;

  Eigen::Vector3d b1(v1.Px(), v1.Py(), v1.Pz());
  Eigen::Vector3d b2(v2.Px(), v2.Py(), v2.Pz());

  // The shortest distance between two skew lines described by
  //  a1 + c * b1
  //  a2 + d * b2
  // where a1, a2, are vectors representing points on the lines, b1, b2 are direction vectors, and c and d are scalars
  // dca = (b1 x b2) .(a2-a1) / |b1 x b2|

  // bcrossb/mag_bcrossb is a unit vector perpendicular to both direction vectors b1 and b2
  auto bcrossb = b1.cross(b2);
  auto mag_bcrossb = bcrossb.norm();
  // a2-a1 is the vector joining any arbitrary points on the two lines
  auto aminusa = a2 - a1;

  // The DCA of these two lines is the projection of a2-a1 along the direction of the perpendicular to both
  // remember that a2-a1 is longer than (or equal to) the dca by definition
  dca = 999;
  if (mag_bcrossb != 0)
  {
    dca = bcrossb.dot(aminusa) / mag_bcrossb;
  }
  else
  {
    return;  // same track, skip combination
  }

  // get the points at which the normal to the lines intersect the lines, where the lines are perpendicular
  double X = b1.dot(b2) - (b1.dot(b1) * b2.dot(b2) / b2.dot(b1));
  double Y = (a2.dot(b2) - a1.dot(b2)) - ((a2.dot(b1) - a1.dot(b1)) * b2.dot(b2) / b2.dot(b1));
  double c = Y / X;

  double F = b1.dot(b1) / b2.dot(b1);
  double G = -(a2.dot(b1) - a1.dot(b1)) / b2.dot(b1);
  double d = (c * F) + G;

  // then the points of closest approach are:
  pca1 = a1 + c * b1;
  pca2 = a2 + d * b2;

  return;
}
*/

KshortReconstruction::KshortReconstruction(const std::string &name)
  : SubsysReco(name)
{
}

Acts::Vector3 KshortReconstruction::calculateDca(SvtxTrack *track, const Acts::Vector3 &momentum, const Acts::Vector3 &position)
{
  // For the purposes of this module, we set default values to prevent this track from being rejected if the dca calc fails
  Acts::Vector3 r = momentum.cross(Acts::Vector3(0., 0., 1.));
  float phi = std::atan2(r(1), r(0));
  Acts::Vector3 outVals(track_dca_cut * 1.1, track_dca_cut * 1.1, phi);
  auto vtxid = track->get_vertex_id();
  if (!m_vertexMap)
  {
    // std::cout << "Could not find m_vertexmap " << std::endl;
    return outVals;
  }
  auto *svtxVertex = m_vertexMap->get(vtxid);
  if (!svtxVertex)
  {
    // std::cout << "Could not find vtxid in m_vertexMap " << vtxid << std::endl;
    return outVals;
  }
  Acts::Vector3 vertex(svtxVertex->get_x(), svtxVertex->get_y(), svtxVertex->get_z());
  if (m_unbiased_vertex)
  {
    // vertex without this track
    int status = 0;
    vertex = unbiasedVertexPosition(svtxVertex, {track}, status);
    ++m_n_unbiased_track;
    if (status < 0)
    {
      ++m_n_unbiased_track_failed;
    }
  }

  outVals = dcaToPoint(momentum, position, vertex);

  if (Verbosity() > 4)
  {
    std::cout << " position: " << position << std::endl;
    std::cout << " vertex: " << vertex << std::endl;
    std::cout << " vertex subtracted-position: " << position - vertex << std::endl;
  }

  return outVals;
}

Acts::Vector3 KshortReconstruction::dcaToPoint(const Acts::Vector3 &momentum, const Acts::Vector3 &position, const Acts::Vector3 &vertex)
{
  // the phi stored in the ntuple (phi1, phi2) is unchanged
  Acts::Vector3 r = momentum.cross(Acts::Vector3(0., 0., 1.));
  float phi = std::atan2(r(1), r(0));

  // same frame as TrackAnalysisUtils::get_dca: row 0 is the transverse
  // direction perpendicular to the momentum, (py, -px) / pt, row 2 is z
  const Acts::RotationMatrix3 rot = TrackAnalysisUtils::rotationMatrixToLocal(momentum);

  Acts::Vector3 pos_R = rot * (position - vertex);
  return {pos_R(0), pos_R(2), phi};
}

Acts::Vector3 KshortReconstruction::unbiasedVertexPosition(const SvtxVertex *vertex, const std::vector<const SvtxTrack *> &tracks, int &status)
{
  const TrackAnalysisUtils::VertexFitTrackModel model{m_ivf_cov_scale, m_ivf_ms_d0, m_ivf_ms_z0,
                                                      m_ivf_fix_nonpd_cov, m_ivf_nonpd_floor};
  const auto estimate = TrackAnalysisUtils::remove_tracks_from_vertex(vertex, tracks, model);
  if (!estimate.valid)
  {
    status = -1;
    return {vertex->get_x(), vertex->get_y(), vertex->get_z()};
  }
  status = static_cast<int>(estimate.nremoved);
  return estimate.position;
}

int KshortReconstruction::InitRun(PHCompositeNode *topNode)
{
  const char *cfilepath = filepath.c_str();
  fout = new TFile(cfilepath, "recreate");

  ntp_reco_info = new TNtuple("ntp_reco_info", "decay_pairs", (std::string("id1:mass1:crossing1:x1:y1:z1:px1:py1:pz1:dca3dxy1:dca3dz1:phi1:pca_rel1_x:pca_rel1_y:pca_rel1_z:eta1:charge1:tpcClusters_1:id2:mass2:crossing2:x2:y2:z2:px2:py2:pz2:dca3dxy2:dca3dz2:phi2:pca_rel2_x:pca_rel2_y:pca_rel2_z:eta2:charge2:tpcClusters_2:ntracks_vertex:vertex_x:vertex_y:vertex_z:pair_dca:invariant_mass:invariant_pt:invariantPhi:pathlength_x:pathlength_y:pathlength_z:pathlength:rapidity:pseudorapidity:projected_pos1_x:projected_pos1_y:projected_pos1_z:projected_pos2_x:projected_pos2_y:projected_pos2_z:projected_mom1_x:projected_mom1_y:projected_mom1_z:projected_mom2_x:projected_mom2_y:projected_mom2_z:projected_pca_rel1_x:projected_pca_rel1_y:projected_pca_rel1_z:projected_pca_rel2_x:projected_pca_rel2_y:projected_pca_rel2_z:projected_pair_dca:projected_pathlength_x:projected_pathlength_y:projected_pathlength_z:projected_pathlength:quality1:quality2:cosThetaReco:track1_silicon_clusters:track2_silicon_clusters:track1_mvtx_clusters:track1_mvtx_states:track1_intt_clusters:track1_intt_states:track2_mvtx_clusters:track2_mvtx_states:track2_intt_clusters:track2_intt_states:runNumber:eventNumber") + (m_unbiased_vertex ? ":vertex_unbiased" : "")).c_str());

  recomass = new TH1D("recomass", "recomass", 1000, 0.0, 1);  // root histogram arguments: name,title,bins,minvalx,maxvalx

  int retvalue = getNodes(topNode);

  // Add new track map to save selected tracks
  if (m_save_tracks)
  {
    PHNodeIterator nodeIter(topNode);

    PHCompositeNode *dstNode = dynamic_cast<PHCompositeNode *>(nodeIter.findFirst("PHCompositeNode", "DST"));
    if (!dstNode)
    {
      dstNode = new PHCompositeNode("DST");
      topNode->addNode(dstNode);
      std::cout << "DST node added" << std::endl;
    }

    m_output_trackMap = new SvtxTrackMap_v2();
    PHIODataNode<PHObject> *outputTrackNode = new PHIODataNode<PHObject>(m_output_trackMap, m_output_trackMap_node_name, "PHObject");
    dstNode->addNode(outputTrackNode);
    if (Verbosity() > 1)
    {
      std::cout << m_output_trackMap_node_name << " node added" << std::endl;
    }
  }

  return retvalue;
}

int KshortReconstruction::End(PHCompositeNode * /**topNode*/)
{
  fout->cd();
  ntp_reco_info->Write();
  recomass->Write();
  fout->Close();

  if (m_unbiased_vertex)
  {
    std::cout << PHWHERE << " unbiased vertex: removal failed (original vertex used) for "
              << m_n_unbiased_track_failed << " of " << m_n_unbiased_track << " single-track DCAs and "
              << m_n_unbiased_pair_failed << " of " << m_n_unbiased_pair << " pairs; "
              << m_n_unbiased_pair_novertex << " pairs without a vertex" << std::endl;
  }

  return 0;
}

int KshortReconstruction::getNodes(PHCompositeNode *topNode)
{
  // m_svtxTrackMap = findNode::getClass<SvtxTrackMap>(topNode, "SvtxTrackMap");
  m_svtxTrackMap = findNode::getClass<SvtxTrackMap>(topNode, m_input_trackMap_node_name);
  if (!m_svtxTrackMap)
  {
    std::cout << PHWHERE << "No SvtxTrackMap on node tree, exiting." << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  std::cout << PHWHERE << "Using tracks ffrom node " << m_input_trackMap_node_name << std::endl;

  m_vertexMap = findNode::getClass<SvtxVertexMap>(topNode, m_vertex_map_name);
  if (!m_vertexMap)
  {
    std::cout << PHWHERE << "No vertex map " << m_vertex_map_name << " on node tree, exiting." << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  _tGeometry = findNode::getClass<ActsGeometry>(topNode, "ActsGeometry");
  if (!_tGeometry)
  {
    std::cout << PHWHERE << "Error, can't find acts tracking geometry" << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  m_silseedMap = findNode::getClass<TrackSeedContainer>(topNode, "SiliconTrackSeedContainer");
  if (!m_silseedMap)
  {
    std::cout << PHWHERE << "No silicon seed map on node tree, exiting." << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  m_tpcseedMap = findNode::getClass<TrackSeedContainer>(topNode, "TpcTrackSeedContainer");
  if (!m_tpcseedMap)
  {
    std::cout << PHWHERE << "No TPC seed map on node tree, exiting." << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int KshortReconstruction::getMotherPDG()
{
  TParticlePDG *particle = TDatabasePDG::Instance()->GetParticle(m_mother_name.c_str());
  if (!particle)
  {
    if (Verbosity() > 2)
    {
      std::cout << "Error: Unknown particle name '" << m_mother_name << "'" << std::endl;
    }
    return -1;  // or throw exception
  }
  return particle->PdgCode();
}

PHG4Particle *KshortReconstruction::getTruthTrack(SvtxTrack *thisTrack, PHCompositeNode *topNode)
{
  /*
   * There are two methods for getting the truth rack from the reco track
   * 1. (recommended) Use the reco -> truth tables (requires SvtxPHG4ParticleMap). Introduced Summer of 2022
   * 2. Get truth track via nClusters. Older method and will work with older DSTs
   */

  PHG4Particle *particle = nullptr;

  SvtxPHG4ParticleMap *dst_reco_truth_map = findNode::getClass<SvtxPHG4ParticleMap>(topNode, "SvtxPHG4ParticleMap");
  if (dst_reco_truth_map && dst_reco_truth_map->processed())
  {
    std::map<float, std::set<int>> truth_set = dst_reco_truth_map->get(thisTrack->get_id());
    if (!truth_set.empty())
    {
      std::pair<float, std::set<int>> best_weight = *truth_set.rbegin();
      int best_truth_id = *best_weight.second.rbegin();
      particle = m_truthinfo->GetParticle(best_truth_id);
    }
  }
  else
  {
    if (!m_svtx_evalstack)
    {
      m_svtx_evalstack = new SvtxEvalStack(topNode);
      trackeval = m_svtx_evalstack->get_track_eval();
      // trutheval = m_svtx_evalstack->get_truth_eval();
      // vertexeval = m_svtx_evalstack->get_vertex_eval();
    }

    m_svtx_evalstack->next_event(topNode);

    particle = trackeval->max_truth_particle_by_nclusters(thisTrack);
  }
  return particle;
}
