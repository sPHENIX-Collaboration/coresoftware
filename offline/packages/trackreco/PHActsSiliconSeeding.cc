#include "PHActsSiliconSeeding.h"

#include <trackbase/ClusterErrorPara.h>
#include <trackbase/TrackFitUtils.h>
#include <trackbase_historic/ActsTransformations.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/PHCompositeNode.h>
#include <phool/PHDataNode.h>
#include <phool/PHNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>
#include <phool/PHTimer.h>
#include <phool/getClass.h>
#include <phool/phool.h>
#include <phool/recoConsts.h>

#include <fun4allraw/MvtxRawDefs.h>

#include <cdbobjects/CDBTTree.h>
#include <ffamodules/CDBInterface.h>

#include <intt/CylinderGeomIntt.h>

#include <g4detectors/PHG4CylinderGeom.h>
#include <g4detectors/PHG4CylinderGeomContainer.h>

#include <trackbase/InttDefs.h>
#include <trackbase/MvtxDefs.h>
#include <trackbase/TrkrCluster.h>
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrClusterCrossingAssoc.h>
#include <trackbase/TrkrClusterIterationMapv1.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>
#include <trackbase_historic/TrackSeedContainer_v1.h>
#include <trackbase_historic/TrackSeedHelper.h>
#include <trackbase_historic/TrackSeed_v2.h>

#include <TDirectory.h>

#include <Acts/Definitions/Direction.hpp>
#include <Acts/EventData/SeedContainer2.hpp>
#include <Acts/EventData/SpacePointContainer2.hpp>
#include <Acts/EventData/Types.hpp>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <random>
#include <utility>

namespace
{
  template <class T>
  constexpr T square(const T &x)
  {
    return x * x;
  }

  Acts::Vector3 get_line_surface_intersection(const Surface &surf, const std::vector<float> &fitpars, const Acts::Vector3 &global, ActsGeometry *tGeometry)
  {
    Acts::Vector3 const sensorCenter = surf->center(tGeometry->geometry().getGeoContext()) * 0.1;
    Acts::Vector3 sensorNormal = -surf->normal(tGeometry->geometry().getGeoContext(), Acts::Vector3(1, 1, 1), Acts::Vector3(1, 1, 1));
    sensorNormal /= sensorNormal.norm();

    Acts::Vector3 const linePoint(0., fitpars[1], fitpars[3]);
    Acts::Vector3 tangent(1., fitpars[0], fitpars[2]);
    tangent /= tangent.norm();

    // Keep the line direction consistent with the measured cluster direction when possible.
    if ((global - linePoint).dot(tangent) < 0)
    {
      tangent = -1. * tangent;
    }

    return TrackFitUtils::get_line_plane_intersection(linePoint, tangent, sensorCenter, sensorNormal);
  }
}  // namespace

PHActsSiliconSeeding::PHActsSiliconSeeding(const std::string &name)
  : SubsysReco(name)
{
}
PHActsSiliconSeeding::~PHActsSiliconSeeding()
{
  delete m_file;
  delete m_tree;
  delete h_nInttProj;
  delete h_nMvtxHits;
  delete h_nInttHits;
  delete h_nMatchedClusters;
  delete h_nHits;
  delete h_nSeeds;
  delete h_nActsSeeds;
  delete h_nTotSeeds;
  delete h_nInputMeas;
  delete h_nInputMvtxMeas;
  delete h_nInputInttMeas;
  delete h_hits;
  delete h_zhits;
  delete h_projHits;
  delete h_zprojHits;
  delete h_resids;
}
int PHActsSiliconSeeding::Init(PHCompositeNode * /*topNode*/)
{
  configureSeedFilter();
  configureSeeder();
  configureSPGrid();

  if (Verbosity() > 5)
  {
    printSeedConfigs();

    // print the Intt cluster
    std::cout << "Intt cluster cuts: " << std::endl;
    std::cout << "  Intt cluster ADC min: " << m_inttClusterAdcMin << (m_inttClusterAdcMin == -1 ? " (no cut)" : "(alternate)") << std::endl;
    std::cout << "  Intt cluster phi size max: " << m_inttClusterPhiSizeMax << (m_inttClusterPhiSizeMax == -1 ? " (no cut)" : "(alternate)") << std::endl;
  }
  if (m_seedAnalysis)
  {
    m_file = new TFile(std::string(Name() + ".root").c_str(), "recreate");
    createHistograms();
  }

  return Fun4AllReturnCodes::EVENT_OK;
}
int PHActsSiliconSeeding::InitRun(PHCompositeNode *topNode)
{
  if (getNodes(topNode) != Fun4AllReturnCodes::EVENT_OK)
  {
    return Fun4AllReturnCodes::ABORTEVENT;
  }
  // the strobe and time bucket are relative to the GL1.The strobe is nominally 9.9 mus
  // so we check within a crossing window of 100
  auto *recoConsts = recoConsts::instance();
  int runnumber = recoConsts->get_IntFlag("RUNNUMBER");

  /// the strobe width is in microseconds. Crossings are 100 ns, so we multiply by 10
  /// e.g. 10 mus = 10,000 ns / 100 ns per crossing = 100 crossings
  float defaultStrobe = m_strobeWidth;
  m_strobeWidth = MvtxRawDefs::getStrobeLength(runnumber) * 10;
  if (std::isnan(m_strobeWidth))
  {
    m_strobeWidth = defaultStrobe * 10;
  }

  loadBeamSpot(runnumber);
  if (createNodes(topNode) != Fun4AllReturnCodes::EVENT_OK)
  {
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

bool PHActsSiliconSeeding::payloadReadable(const std::string &url)
{
  // open and close the file without changing the current ROOT directory
  TDirectory::TContext dirContext;
  std::unique_ptr<TFile> file(TFile::Open(url.c_str(), "READ"));
  return file && !file->IsZombie();
}

void PHActsSiliconSeeding::loadBeamSpot(int runnumber)
{
  if (!m_beamSpotFromCDB)
  {
    std::cout << Name() << ": run " << runnumber << " beam spot (x, y) = ("
              << m_beamSpotx << ", " << m_beamSpoty << ") cm, set in the macro" << std::endl;
    return;
  }

  // start every run from the default, so a run without a payload never keeps
  // the beam spot of the previous run
  m_beamSpotx = kDefaultBeamSpotX;
  m_beamSpoty = kDefaultBeamSpotY;
  std::string source = "default";

  const bool localFile = m_beamSpotCDBName.ends_with(".root");
  // CDBInterface::getUrl() exits the job if the CDB is not configured, so
  // a job without CDB_GLOBALTAG / TIMESTAMP keeps the default beam spot
  auto *rc = recoConsts::instance();
  const bool cdbConfigured = rc->FlagExist("CDB_GLOBALTAG") && rc->FlagExist("TIMESTAMP");

  std::string url;
  if (localFile)
  {
    url = m_beamSpotCDBName;
  }
  else if (cdbConfigured)
  {
    url = CDBInterface::instance()->getUrl(m_beamSpotCDBName);
  }

  if (!localFile && !cdbConfigured)
  {
    source = "default, CDB not configured (no CDB_GLOBALTAG / TIMESTAMP flag)";
  }
  else if (url.empty())
  {
    source = "default, no " + m_beamSpotCDBName + " payload for this run";
  }
  else if (!payloadReadable(url))
  {
    // CDBTTree::LoadCalibrations() exits the job if the file cannot be opened
    std::cout << PHWHERE << " cannot open beam-spot payload " << url
              << ", using the default beam spot" << std::endl;
    source = "default, payload " + url + " not readable";
  }
  else
  {
    CDBTTree cdbtree(url);
    cdbtree.LoadCalibrations();
    const float x = cdbtree.GetSingleFloatValue("beamspot_x");
    const float y = cdbtree.GetSingleFloatValue("beamspot_y");
    if (std::isfinite(x) && std::isfinite(y))
    {
      m_beamSpotx = x;
      m_beamSpoty = y;
      source = url;
    }
    else
    {
      std::cout << PHWHERE << " beamspot_x / beamspot_y missing in " << url
                << ", using the default beam spot" << std::endl;
      source = "default, payload without beamspot_x / beamspot_y";
    }
  }

  std::cout << Name() << ": run " << runnumber << " beam spot (x, y) = ("
            << m_beamSpotx << ", " << m_beamSpoty << ") cm from " << source << std::endl;
}

int PHActsSiliconSeeding::process_event(PHCompositeNode *topNode)
{
  if (m_nIteration > 0)
  {
    _iteration_map = findNode::getClass<TrkrClusterIterationMap>(topNode, "TrkrClusterIterationMap");
    if (!_iteration_map)
    {
      std::cerr << PHWHERE << "Cluster Iteration Map missing, aborting." << std::endl;
      return Fun4AllReturnCodes::ABORTEVENT;
    }
  }
  else
  {
    // reset seed container on first iteration
    m_seedContainer->Reset();
  }

  if (Verbosity() > 0)
  {
    std::cout << "Processing PHActsSiliconSeeding event " << m_event << std::endl;
  }

  runSeeder();

  if (Verbosity() > 0)
  {
    std::cout << "Finished PHActsSiliconSeeding process_event" << std::endl;
  }

  m_event++;

  return Fun4AllReturnCodes::EVENT_OK;
}

int PHActsSiliconSeeding::End(PHCompositeNode * /*topNode*/)
{
  if (m_seedAnalysis)
  {
    writeHistograms();
  }

  if (Verbosity() > 1)
  {
    std::cout << "There were " << m_nBadInitialFits << " bad initial circle fits" << std::endl;
    std::cout << "There were " << m_nBadUpdates << " bad second circle fits" << std::endl;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

void PHActsSiliconSeeding::runSeeder()
{
  auto eventTimer = std::make_unique<PHTimer>("eventTimer");
  eventTimer->stop();
  int circleFitTime = 0;
  int seederTime = 0;
  int spTime = 0;
  for (int strobe = m_lowStrobeIndex; strobe < m_highStrobeIndex; strobe++)
  {
    if (Verbosity() > 3)
    {
      std::cout << "Seeding for strobe " << strobe << std::endl;
    }

    eventTimer->restart();
    auto spVec = getSiliconSpacePoints(strobe);
    eventTimer->stop();
    spTime += eventTimer->get_accumulated_time();
    if (m_seedAnalysis)
    {
      h_nInputMeas->Fill(spVec.size());
    }

    /// Seeding coordinates are single precision, computed the same way
    /// the legacy Acts space point container did. The space points are
    /// already relative to the beam spot (see makeSpacePoint)
    std::vector<std::array<float, 4>> spCoords;  // x, y, z, r
    spCoords.reserve(spVec.size());
    Acts::CylindricalSpacePointGrid2 grid(m_gridCfg);
    for (std::size_t i = 0; i < spVec.size(); ++i)
    {
      const auto *sp = spVec[i];
      const float x = static_cast<float>(sp->x());
      const float y = static_cast<float>(sp->y());
      const float z = static_cast<float>(sp->z());
      const float r = std::sqrt(x * x + y * y);
      spCoords.push_back({x, y, z, r});
      grid.insert(static_cast<Acts::SpacePointIndex2>(i), std::atan2(y, x), z, r);
    }

    /// The doublet finders require the space points sorted in radius
    for (std::size_t i = 0; i < grid.numberOfBins(); ++i)
    {
      std::ranges::sort(grid.at(i), {}, [&](const Acts::SpacePointIndex2 index)
                        { return spCoords[index][3]; });
    }

    /// Copy the space points into the Acts container in grid order so
    /// that each grid bin is a contiguous range. coreToSp maps the Acts
    /// space point index back to the sPHENIX space point
    Acts::SpacePointContainer2 coreSpacePoints(
        Acts::SpacePointColumns::XY | Acts::SpacePointColumns::ZR |
        Acts::SpacePointColumns::VarianceZ | Acts::SpacePointColumns::VarianceR);
    coreSpacePoints.reserve(grid.numberOfSpacePoints());
    std::vector<const SpacePoint *> coreToSp;
    coreToSp.reserve(grid.numberOfSpacePoints());
    std::vector<Acts::SpacePointIndexRange2> gridSpacePointRanges;
    gridSpacePointRanges.reserve(grid.numberOfBins());
    for (std::size_t i = 0; i < grid.numberOfBins(); ++i)
    {
      const auto begin = static_cast<Acts::SpacePointIndex2>(coreSpacePoints.size());
      for (const Acts::SpacePointIndex2 spIndex : grid.at(i))
      {
        const auto &coords = spCoords[spIndex];
        auto newSp = coreSpacePoints.createSpacePoint();
        newSp.xy() = {coords[0], coords[1]};
        newSp.zr() = {coords[2], coords[3]};
        newSp.varianceZ() = static_cast<float>(spVec[spIndex]->varianceZ());
        newSp.varianceR() = static_cast<float>(spVec[spIndex]->varianceR());
        coreToSp.push_back(spVec[spIndex]);
      }
      const auto end = static_cast<Acts::SpacePointIndex2>(coreSpacePoints.size());
      gridSpacePointRanges.emplace_back(begin, end);
    }

    eventTimer->restart();

    /// The filter state holds the best seed quality per space point,
    /// so it must persist across all groups of a strobe
    Acts::SeedContainer2 actsSeeds;
    Acts::BroadTripletSeedFilter::State filterState;
    Acts::BroadTripletSeedFilter::Cache filterCache;
    Acts::BroadTripletSeedFilter seedFilter(m_seedFilterCfg, filterState, filterCache, Acts::getDummyLogger());

    const auto &constSpacePoints = std::as_const(coreSpacePoints);
    std::vector<Acts::SpacePointContainer2::ConstRange> bottomSpRanges;
    std::vector<Acts::SpacePointContainer2::ConstRange> topSpRanges;
    const std::pair<float, float> radiusRangeForMiddle{m_rMinMiddle, m_rMaxMiddle};
    for (const auto [bottom, middle, top] : grid.binnedGroup())
    {
      const auto middleSpRange = constSpacePoints.range(gridSpacePointRanges.at(middle));
      if (middleSpRange.empty())
      {
        continue;
      }

      bottomSpRanges.clear();
      for (const auto b : bottom)
      {
        bottomSpRanges.push_back(constSpacePoints.range(gridSpacePointRanges.at(b)));
      }
      topSpRanges.clear();
      for (const auto t : top)
      {
        topSpRanges.push_back(constSpacePoints.range(gridSpacePointRanges.at(t)));
      }

      m_seeder->createSeedsFromGroups(m_seederCache, *m_bottomDoubletFinder, *m_topDoubletFinder,
                                      *m_tripletFinder, seedFilter, coreSpacePoints,
                                      bottomSpRanges, middleSpRange, topSpRanges,
                                      radiusRangeForMiddle, actsSeeds);
    }

    std::vector<SeedTriplet> seeds;
    seeds.reserve(actsSeeds.size());
    for (const auto &actsSeed : actsSeeds)
    {
      const auto spIndices = actsSeed.spacePointIndices();
      SeedTriplet &seed = seeds.emplace_back();
      for (std::size_t spid = 0; spid < seed.sps.size(); ++spid)
      {
        seed.sps[spid] = coreToSp[spIndices[spid]];
      }
      seed.vertexZ = actsSeed.vertexZ();
    }
    eventTimer->stop();
    seederTime += eventTimer->get_accumulated_time();
    eventTimer->restart();

    if (m_streaming)
    {
      makeSvtxTracksWithTime(seeds);
    }
    else
    {
      makeSvtxTracks(seeds);
    }

    eventTimer->stop();
    circleFitTime += eventTimer->get_accumulated_time();

    for (const auto *sp : spVec)
    {
      delete sp;
    }
    spVec.clear();
  }

  if (Verbosity() > 0)
  {
    std::cout << "PHActsSiliconSeeding spacepoint time " << spTime << std::endl;
    std::cout << "PHActsSiliconSeeding Acts seed time " << seederTime << std::endl;
    std::cout << "PHActsSiliconSeeding circle fit time " << circleFitTime << std::endl;
    std::cout << "PHActsSiliconSeeding total event time " << spTime + circleFitTime + seederTime << std::endl;
  }
  return;
}

void PHActsSiliconSeeding::makeSvtxTracksWithTime(const std::vector<SeedTriplet> &seedVector)

{
  //  int numSeeds = 0;
  int numGoodSeeds = 0;
  m_seedid = -1;

  for (const auto &seed : seedVector)
  {
    //      numSeeds++;
    if (m_seedAnalysis)
    {
      clearTreeVariables();
      m_seedid++;
    }

    std::map<TrkrDefs::cluskey, Acts::Vector3> positions;
    std::vector<Acts::Vector3> clus_positions;
    const auto &sps = seed.sps;
    for (int spid = 0; spid < 3; spid++)
    {
      const auto &cluskey = sps[spid]->Id();

      auto globalPosition = m_tGeometry->getGlobalPosition(cluskey, m_clusterMap->findCluster(cluskey));
      if (m_seedAnalysis)
      {
        m_mvtxgx.push_back(globalPosition(0));
        m_mvtxgy.push_back(globalPosition(1));
        m_mvtxgz.push_back(globalPosition(2));
      }
      positions.insert(std::make_pair(cluskey, globalPosition));
      clus_positions.push_back(globalPosition);
    }
    double z = seed.vertexZ / Acts::UnitConstants::cm;

    auto fitTimer = std::make_unique<PHTimer>("trackfitTimer");
    fitTimer->stop();
    fitTimer->restart();
    auto trip_circ_fit = TrackFitUtils::circle_fit_by_taubin(clus_positions);
    const auto [posx, posy] = TrackSeedHelper::findRoot(1. / std::get<0>(trip_circ_fit), std::get<1>(trip_circ_fit), std::get<2>(trip_circ_fit));
    if (std::abs(posx) > m_maxSeedPCA || std::abs(posy) > m_maxSeedPCA)
    {
      if (Verbosity() > 1)
      {
        std::cout << "Large PCA seed " << std::endl;
      }
      m_nBadInitialFits++;
      continue;
    }

    // now we match this triplet to all possible intt clusters within the strobe
    auto matched_intt_clusters = findMatchesWithTime(positions);
    /// duplicate all possible mvtx-intt matches
    if (!matched_intt_clusters.empty())
    {
      for (auto &intt_clus_vec : matched_intt_clusters)
      {
        // make the svtxtrack seed with both mvtx + intt clusters
        auto trackSeed = std::make_unique<TrackSeed_v2>();

        for (int spid = 0; spid < 3; spid++)
        {
          const auto &cluskey = sps[spid]->Id();
          trackSeed->insert_cluster_key(cluskey);
        }
        for (auto &intt_clus : intt_clus_vec)
        {
          trackSeed->insert_cluster_key(intt_clus);
          positions.insert(std::make_pair(intt_clus, m_tGeometry->getGlobalPosition(intt_clus, m_clusterMap->findCluster(intt_clus))));
        }
        TrackSeedHelper::circleFitByTaubin(trackSeed.get(), positions, 0, 7);
        TrackSeedHelper::lineFit(trackSeed.get(), positions, 0, 2);
        trackSeed->set_phi(TrackSeedHelper::get_phi(trackSeed.get(), positions));
        trackSeed->set_Z0(zAtOriginPCA(z, *trackSeed));
        trackSeed->set_crossing(getCrossingIntt(*trackSeed));
        m_seedContainer->insert(trackSeed.get());
        numGoodSeeds++;
      }
    }
    else
    {
      /// make a single mvtx only seed
      auto trackSeed = std::make_unique<TrackSeed_v2>();
      for (int spid = 0; spid < 3; spid++)
      {
        const auto &cluskey = sps[spid]->Id();
        trackSeed->insert_cluster_key(cluskey);
      }
      TrackSeedHelper::circleFitByTaubin(trackSeed.get(), positions, 0, 7);
      TrackSeedHelper::lineFit(trackSeed.get(), positions, 0, 2);
      trackSeed->set_phi(TrackSeedHelper::get_phi(trackSeed.get(), positions));
      trackSeed->set_Z0(zAtOriginPCA(z, *trackSeed));
      trackSeed->set_crossing(SHRT_MAX);
      m_seedContainer->insert(trackSeed.get());
      numGoodSeeds++;
    }
  }

  if (Verbosity() > 1)
  {
    std::cout << "Total number of seeds found in " << seedVector.size() << " volume regions gives " << numGoodSeeds << " Acts seeds " << std::endl
              << std::endl
              << std::endl;
    m_seedContainer->identify();
    for (auto &seed : *m_seedContainer)
    {
      if (!seed)
      {
        continue;
      }
      seed->identify();
    }
  }
}
void PHActsSiliconSeeding::makeSvtxTracks(const std::vector<SeedTriplet> &seedVector)
{
  int numSeeds = 0;
  int numGoodSeeds = 0;
  m_seedid = -1;

  for (const auto &seed : seedVector)
  {
    if (m_seedAnalysis)
    {
      clearTreeVariables();
      m_seedid++;
    }

    std::vector<TrkrDefs::cluskey> cluster_keys;

    std::vector<Acts::Vector3> globalPositions;

    std::map<TrkrDefs::cluskey, Acts::Vector3> positions;
    auto trackSeed = std::make_unique<TrackSeed_v2>();

    const auto &sps = seed.sps;
    for (int spid = 0; spid < 3; spid++)
    {
      const auto &cluskey = sps[spid]->Id();
      cluster_keys.push_back(cluskey);

      trackSeed->insert_cluster_key(cluskey);
      auto globalPosition = m_tGeometry->getGlobalPosition(cluskey, m_clusterMap->findCluster(cluskey));
      globalPositions.push_back(globalPosition);
      if (m_seedAnalysis)
      {
        m_mvtxgx.push_back(globalPosition(0));
        m_mvtxgy.push_back(globalPosition(1));
        m_mvtxgz.push_back(globalPosition(2));
      }
      positions.insert(std::make_pair(cluskey, globalPosition));
      if (Verbosity() > 1)
      {
        std::cout << "Adding cluster with beam-relative x,y " << sps[spid]->x() << ", " << sps[spid]->y() << " mm in detector "
                  << (unsigned int) TrkrDefs::getTrkrId(cluskey) << " with cluskey " << cluskey << std::endl;
      }
    }
    if (m_searchInIntt)
    {
      int nintt = 0;
      for (auto &key : cluster_keys)
      {
        if (TrkrDefs::getTrkrId(key) == TrkrDefs::TrkrId::inttId)
        {
          nintt++;
        }
      }
      /// if acts found a triplet in the INTT only it is likely a bad seed
      if (nintt > 2)
      {
        continue;
      }
    }
    double z = seed.vertexZ / Acts::UnitConstants::cm;

    auto fitTimer = std::make_unique<PHTimer>("trackfitTimer");
    fitTimer->stop();
    fitTimer->restart();

    TrackSeedHelper::circleFitByTaubin(trackSeed.get(), positions, 0, 8);
    const auto position(TrackSeedHelper::get_xyz(trackSeed.get()));
    if (std::abs(position.x()) > m_maxSeedPCA || std::abs(position.y()) > m_maxSeedPCA)
    {
      if (Verbosity() > 1)
      {
        std::cout << "Large PCA seed " << std::endl;
        trackSeed->identify();
      }
      m_nBadInitialFits++;
      continue;
    }

    TrackSeedHelper::lineFit(trackSeed.get(), positions, 0, 8);
    z = trackSeed->get_Z0();
    fitTimer->stop();
    auto circlefittime = fitTimer->get_accumulated_time();
    fitTimer->restart();

    // calculate phi and assign
    auto phi = TrackSeedHelper::get_phi(trackSeed.get(), positions);
    trackSeed->set_phi(phi);

    /// Project to INTT and find matches
    const auto mvtxsize = globalPositions.size();
    auto additionalClusters = findMatches(globalPositions, cluster_keys, *trackSeed);

    /// Add possible matches to cluster list to be parsed when
    /// Svtx tracks are made
    for (unsigned int newkey = 0; newkey < additionalClusters.size(); newkey++)
    {
      trackSeed->insert_cluster_key(additionalClusters[newkey]);
      positions.insert(std::make_pair(additionalClusters[newkey], globalPositions[mvtxsize + newkey]));

      if (Verbosity() > 2)
      {
        std::cout << "adding additional intt key " << additionalClusters[newkey] << std::endl;
      }
    }

    fitTimer->stop();
    auto addClusters = fitTimer->get_accumulated_time();
    fitTimer->restart();

    //! Circle fit again to take advantage of INTT lever arm
    TrackSeedHelper::circleFitByTaubin(trackSeed.get(), positions, 0, 7);
    phi = TrackSeedHelper::get_phi(trackSeed.get(), positions);
    trackSeed->set_phi(phi);
    if (m_searchInIntt)
    {
      TrackSeedHelper::lineFit(trackSeed.get(), positions, 0, 2);
    }

    if (Verbosity() > 0)
    {
      std::cout << "find intt clusters time " << addClusters << std::endl;
    }

    if (m_searchInIntt && m_checkTiming)
    {
      bool mismatch = isTimingMismatched(*trackSeed);
      if (mismatch)
      {
        continue;
      }
    }
    numGoodSeeds++;

    /// z is the line fit intercept in global coordinates (set above), so it
    /// needs no beam spot conversion here
    trackSeed->set_Z0(z);

    if (Verbosity() > 1)
    {
      std::cout << "Silicon seed id " << m_seedContainer->size() << std::endl;
      std::cout << "seed phi, theta, eta : " << trackSeed->get_phi() << ", " << trackSeed->get_theta() << ", " << trackSeed->get_eta() << std::endl;
      trackSeed->identify();
    }

    //! try to get a crossing value based on INTT
    trackSeed->set_crossing(getCrossingIntt(*trackSeed));

    m_seedContainer->insert(trackSeed.get());

    fitTimer->stop();
    auto svtxtracktime = fitTimer->get_accumulated_time();
    if (Verbosity() > 0)
    {
      std::cout << "Intt fit time " << circlefittime << " and svtx time " << svtxtracktime << std::endl;
    }
  }

  if (m_seedAnalysis)
  {
    h_nSeeds->Fill(numGoodSeeds);
    h_nActsSeeds->Fill(numSeeds);
  }
  if (Verbosity() > 1)
  {
    std::cout << "Total number of seeds found in " << seedVector.size() << " volume regions gives " << numSeeds << " Acts seeds " << std::endl
              << std::endl
              << std::endl;
    m_seedContainer->identify();
    for (auto &seed : *m_seedContainer)
    {
      if (!seed)
      {
        continue;
      }
      seed->identify();
    }
  }

  return;
}

bool PHActsSiliconSeeding::isTimingMismatched(TrackSeed &seed) const
{
  std::set<int> mvtx_strobes;
  std::set<int> intt_crossings;

  for (auto it = seed.begin_cluster_keys(); it != seed.end_cluster_keys(); ++it)
  {
    TrkrDefs::cluskey cluskey = *it;
    const unsigned int trkrid = TrkrDefs::getTrkrId(cluskey);
    if (trkrid == TrkrDefs::TrkrId::mvtxId)
    {
      mvtx_strobes.insert(MvtxDefs::getStrobeId(cluskey));
    }
    if (trkrid == TrkrDefs::TrkrId::inttId)
    {
      intt_crossings.insert(InttDefs::getTimeBucketId(cluskey));
    }
  }

  if (mvtx_strobes.size() > 1)
  {
    return true;
  }
  if (intt_crossings.size() > 2)
  {
    return true;
  }
  if (intt_crossings.empty())
  {
    // only an mvtx seed, must be in time given we seed on a strobe by strobe basis
    return false;
  }

  int crossing1 = *intt_crossings.begin();
  int crossing2 = *intt_crossings.rbegin();
  if (abs(crossing2 - crossing1) > 2)
  {
    return true;
  }
  int mvtx_strobe = *mvtx_strobes.begin();
  int strobecrossinglow = (mvtx_strobe + m_strobeLowWindow) * m_strobeWidth;
  int strobecrossinghigh = (mvtx_strobe + m_strobeHighWindow) * m_strobeWidth;
  if (crossing1 < strobecrossinglow || crossing1 > strobecrossinghigh)
  {
    if (crossing2 < strobecrossinglow || crossing2 > strobecrossinghigh)
    {
      return true;
    }
  }

  return false;
}
short int PHActsSiliconSeeding::getCrossingIntt(TrackSeed &si_track)
{
  // If the Si track contains an INTT hit, use it to get the bunch crossing offset

  std::vector<short int> intt_crossings = getInttCrossings(si_track);
  if(intt_crossings.empty())
  {
    return SHRT_MAX;
  }
  if(intt_crossings.size() == 1)
  {
    return intt_crossings[0];
  }


  // If there are multiple INTT crossings, we can't determine a single crossing. So just randomly select one
  if (Verbosity() > 1)
  {
    std::cout << "Multiple INTT crossings found for seed, cannot determine a single crossing. Crossings: ";
    for (const auto &crossing : intt_crossings)
    {
      std::cout << crossing << " ";
    }
    std::cout << std::endl;
  }

  // if the crossings are the same, then you will still get the correct crossing

  // Seed the random generator with the seed's cluster keys, so the same
  // seed always gets the same crossing and results are reproducible
  const TrkrDefs::cluskey keySum = std::accumulate(si_track.begin_cluster_keys(), si_track.end_cluster_keys(), TrkrDefs::cluskey{0});
  std::mt19937_64 gen(keySum);
  std::bernoulli_distribution dist(0.5);
  return intt_crossings[dist(gen) ? 0 : 1];
}

std::vector<short int> PHActsSiliconSeeding::getInttCrossings(TrackSeed &si_track)
{
  std::vector<short int> intt_crossings;

  // If the Si track contains an INTT hit, use it to get the bunch crossing offset
  // loop over associated clusters to get keys for silicon cluster
  for (TrackSeed::ConstClusterKeyIter iter = si_track.begin_cluster_keys(); iter != si_track.end_cluster_keys(); ++iter)
  {
    TrkrDefs::cluskey cluster_key = *iter;
    const unsigned int trkrid = TrkrDefs::getTrkrId(cluster_key);

    if (Verbosity() > 1)
    {
      unsigned int layer = TrkrDefs::getLayer(cluster_key);

      if (trkrid == TrkrDefs::mvtxId)
      {
        TrkrCluster *cluster = m_clusterMap->findCluster(cluster_key);
        if (!cluster)
        {
          continue;
        }

        Acts::Vector3 global = m_tGeometry->getGlobalPosition(cluster_key, cluster);

        std::cout << "Checking  si Track with cluster " << cluster_key << " in layer " << layer << " position " << global(0) << "  " << global(1) << "  " << global(2) << " eta "
                  << si_track.get_eta() << std::endl;
      }
      else
      {
        std::cout << "Checking  si Track with cluster " << cluster_key << " in layer " << layer << " with eta " << si_track.get_eta() << std::endl;
      }
    }

    if (trkrid == TrkrDefs::inttId)
    {
      TrkrCluster *cluster = m_clusterMap->findCluster(cluster_key);
      if (!cluster)
      {
        continue;
      }

      unsigned int layer = TrkrDefs::getLayer(cluster_key);

      // get the bunch crossings for all hits in this cluster
      auto crossings = _cluster_crossing_map->getCrossings(cluster_key);
      for (auto iter1 = crossings.first; iter1 != crossings.second; ++iter1)
      {
        if (Verbosity() > 1)
        {
          std::cout << "                si Track with cluster " << iter1->first << " layer " << layer << " crossing " << iter1->second << std::endl;
        }
        intt_crossings.push_back(iter1->second);
      }
    }
  }

  return intt_crossings;
}

// function for INTT cluster cuts
bool PHActsSiliconSeeding::passesInttClusterCuts(const TrkrCluster &cluster) const
{
  if (m_inttClusterAdcMin > 0 && cluster.getAdc() <= static_cast<unsigned int>(m_inttClusterAdcMin))
  {
    return false;
  }
  if (m_inttClusterPhiSizeMax > 0)
  {
    int phiSize = static_cast<int>(cluster.getPhiSize());
    if (phiSize <= 0)
    {
      phiSize += std::numeric_limits<unsigned char>::max() + 1;  // unsigned char wrap-around
    }

    if (phiSize > m_inttClusterPhiSizeMax)
    {
      return false;
    }
  }
  return true;
}

std::vector<TrkrDefs::cluskey> PHActsSiliconSeeding::findMatches(std::vector<Acts::Vector3> &clusters, std::vector<TrkrDefs::cluskey> &keys, TrackSeed &seed)
{
  auto fitpars = m_zeroField ? TrackFitUtils::fitClustersZeroField(clusters, keys, true) : TrackFitUtils::fitClusters(clusters, keys, true);
  float avgtripletx = 0;
  float avgtriplety = 0;
  for (auto &pos : clusters)
  {
    avgtripletx += std::cos(getPhiFromBeamSpot(pos(1), pos(0)));
    avgtriplety += std::sin(getPhiFromBeamSpot(pos(1), pos(0)));
  }

  float avgtripletphi = std::atan2(avgtriplety, avgtripletx);

  std::vector<TrkrDefs::cluskey> dummykeys = keys;
  std::vector<Acts::Vector3> dummyclusters = clusters;

  /// Diagnostic
  if (m_seedAnalysis)
  {
    for (const auto &glob : clusters)
    {
      h_hits->Fill(glob(0), glob(1));
      h_zhits->Fill(glob(2), std::sqrt(square(glob(0)) + square(glob(1))));
      h_projHits->Fill(glob(0), glob(1));
      h_zprojHits->Fill(glob(2), sqrt(square(glob(0)) + square(glob(1))));
    }
  }

  int seedstrobe = std::numeric_limits<int>::max();
  for (auto it = seed.begin_cluster_keys(); it != seed.end_cluster_keys(); ++it)
  {
    if (TrkrDefs::getTrkrId(*it) == TrkrDefs::TrkrId::mvtxId)
    {
      // there is guaranteed only one strobe for mvtx clusters in the seed
      seedstrobe = MvtxDefs::getStrobeId(*it);
      break;
    }
  }
  std::vector<TrkrDefs::cluskey> matchedClusters;
  std::map<int, float> minResidLayer;
  std::map<int, TrkrDefs::cluskey> minResidckey;
  std::map<int, Acts::Vector3> minResidGlobPos;
  for (int i = 0; i < 7; i++)
  {
    minResidLayer.insert(std::make_pair(i, std::numeric_limits<float>::max()));
  }
  std::set<unsigned int> layersToSkip;
  for (auto it = seed.begin_cluster_keys(); it != seed.end_cluster_keys(); ++it)
  {
    auto key = *it;
    unsigned int layer = TrkrDefs::getLayer(key);
    layersToSkip.insert(layer);
  }

  int nlayers = 3;
  int layer = 0;
  for (const auto &det : {TrkrDefs::TrkrId::mvtxId, TrkrDefs::TrkrId::inttId})
  {
    if (det == TrkrDefs::TrkrId::inttId)
    {
      nlayers = 7;
      layer = 3;
    }
    while (layer < nlayers)
    {
      if (layersToSkip.contains(layer))
      {
        layer++;
        continue;
      }

      // get an estimate of the phi of the track at this layer
      // to know which hitsetkeys to look at
      float layerradius = 0;
      float x0 = 0.0;
      float y0 = 0.0;

      if (layer > 2)
      {
        layerradius = m_geomContainerIntt->GetLayerGeom(layer)->get_radius();
      }
      else
      {
        layerradius = m_geomContainerMvtx->GetLayerGeom(layer)->get_radius();
        x0 = m_mvtx_x0;
        y0 = m_mvtx_y0;
      }
      float xfitradius_moved = fitpars[1] - x0;
      float yfitradius_moved = fitpars[2] - y0;
      const auto [xplus, yplus, xminus, yminus] = TrackFitUtils::circle_circle_intersection(layerradius, fitpars[0], xfitradius_moved, yfitradius_moved);
      float xp = xplus + x0;
      float xm = xminus + x0;
      float yp = yplus + y0;
      float ym = yminus + y0;

      float approximate_phi1 = getPhiFromBeamSpot(yp, xp);
      float approximate_phi2 = getPhiFromBeamSpot(ym, xm);
      float approximatephi = approximate_phi1;
      if (std::fabs(normPhi2Pi(approximate_phi2 - avgtripletphi)) < std::fabs(normPhi2Pi(approximate_phi1 - avgtripletphi)))
      {
        approximatephi = approximate_phi2;
      }
      for (const auto &hitsetkey : m_clusterMap->getHitSetKeys(det, layer))
      {
        auto surf = m_tGeometry->maps().getSiliconSurface(hitsetkey);
        auto surfcenter = surf->center(m_tGeometry->geometry().geoContext);
        float surfphi = getPhiFromBeamSpot(surfcenter.y(), surfcenter.x());

        float dphi = normPhi2Pi(approximatephi - surfphi);
        /// Check that the projection is within some reasonable amount of the segment
        /// to reject e.g. looking at segments in the opposite hemisphere. This is about
        /// the size of one intt segment (256 * 80 micron strips in a segment)
        if (std::fabs(dphi) > 0.3)
        {
          continue;
        }
        std::vector<float> dummypars;
        /// If we added a cluster, refit the track to get a better projection
        if (dummyclusters.size() > clusters.size())
        {
          dummypars = m_zeroField ? TrackFitUtils::fitClustersZeroField(dummyclusters, dummykeys, false) : TrackFitUtils::fitClusters(dummyclusters, dummykeys, false);
        }
        auto range = m_clusterMap->getClusters(hitsetkey);
        for (auto clusIter = range.first; clusIter != range.second; ++clusIter)
        {
          const auto cluskey = clusIter->first;
          if (_iteration_map && m_nIteration > 0)
          {
            if (_iteration_map->getIteration(cluskey) > 0)
            {
              continue;  // skip clusters used in a previous iteration
            }
          }
          int newstrobe = MvtxDefs::getStrobeId(cluskey);
          auto *const cluster = clusIter->second;
          // check if the cluster passes the cuts
          if (det == TrkrDefs::TrkrId::inttId && !passesInttClusterCuts(*cluster))
          {
            continue;
          }

          auto glob = m_tGeometry->getGlobalPosition(cluskey, cluster);
          auto intersection = m_zeroField ? get_line_surface_intersection(surf, fitpars, glob, m_tGeometry) : TrackFitUtils::get_helix_surface_intersection(surf, fitpars, glob, m_tGeometry);
          if (!dummypars.empty())
          {
            intersection =
                m_zeroField ? get_line_surface_intersection(surf, dummypars, glob, m_tGeometry) : TrackFitUtils::get_helix_surface_intersection(surf, dummypars, glob, m_tGeometry);
          }
          auto local = (surf->localToGlobalTransform(m_tGeometry->geometry().getGeoContext())).inverse() * (intersection * Acts::UnitConstants::cm);
          local /= Acts::UnitConstants::cm;
          m_projgx = intersection.x();
          m_projgy = intersection.y();
          m_projgr = std::sqrt(square(intersection.x()) + square(intersection.y()));
          if (m_projgy < 0)
          {
            m_projgr *= -1;
          }
          m_projgz = intersection.z();
          m_projlx = local.x();
          m_projlz = local.y();
          /// Diagnostic
          if (m_seedAnalysis)
          {
            const auto globalP = m_tGeometry->getGlobalPosition(cluskey, cluster);
            m_clusgx = globalP.x();
            m_clusgy = globalP.y();
            m_clusgr = std::sqrt(square(globalP.x()) + square(globalP.y()));
            if (globalP.y() < 0)
            {
              m_clusgr *= -1;
            }
            m_clusgz = globalP.z();
            m_cluslx = cluster->getLocalX();
            m_cluslz = cluster->getLocalY();
            h_nInttProj->Fill(local.x() - cluster->getLocalX(), local.y() - cluster->getLocalY());
            h_hits->Fill(globalP(0), globalP(1));
            h_zhits->Fill(globalP(2), std::sqrt(square(globalP(0)) + square(globalP(1))));

            h_resids->Fill(local.y() - cluster->getLocalY(), local.x() - cluster->getLocalX());
            m_tree->Fill();
          }
          bool strobecheck = std::abs(newstrobe - seedstrobe) < 2;
          /// Z strip spacing is the entire strip, so because we use fabs
          /// we divide by two
          float rphiresid = fabs(local.x() - cluster->getLocalX());
          float zresid = fabs(local.y() - cluster->getLocalY());
          if ((det == TrkrDefs::TrkrId::mvtxId && rphiresid < m_mvtxrPhiSearchWin && zresid < m_mvtxzSearchWin && strobecheck) ||
              (det == TrkrDefs::TrkrId::inttId && rphiresid < m_inttrPhiSearchWin && zresid < m_inttzSearchWin))

          {
            if (rphiresid < minResidLayer[layer])
            {
              dummyclusters.push_back(glob);
              dummykeys.push_back(cluskey);
              minResidLayer[layer] = rphiresid;
              minResidckey[layer] = cluskey;
              minResidGlobPos[layer] = glob;
            }

            if (Verbosity() > 4)
            {
              std::cout << "Matched INTT cluster with cluskey " << cluskey << " and position " << glob.transpose() << std::endl
                        << " with projections rphi " << local.x() << " and inttclus rphi " << cluster->getLocalX() << " and proj z " << local.y() << " and inttclus z "
                        << cluster->getLocalY() << " in layer " << layer << std::endl;
            }
          }
        }
      }
      layer++;
    }
  }
  for (int ilayer = 0; ilayer < 3; ilayer++)
  {
    if (minResidLayer[ilayer] < std::numeric_limits<float>::max())
    {
      matchedClusters.push_back(minResidckey[ilayer]);
      clusters.push_back(minResidGlobPos[ilayer]);
    }
  }

  if (minResidLayer[3] < minResidLayer[4] && minResidLayer[3] < std::numeric_limits<float>::max())
  {
    matchedClusters.push_back(minResidckey[3]);
    clusters.push_back(minResidGlobPos[3]);
  }
  else if (minResidLayer[4] < std::numeric_limits<float>::max())
  {
    matchedClusters.push_back(minResidckey[4]);
    clusters.push_back(minResidGlobPos[4]);
  }

  if (minResidLayer[5] < minResidLayer[6] && minResidLayer[5] < std::numeric_limits<float>::max())
  {
    matchedClusters.push_back(minResidckey[5]);
    clusters.push_back(minResidGlobPos[5]);
  }
  else if (minResidLayer[6] < std::numeric_limits<float>::max())
  {
    matchedClusters.push_back(minResidckey[6]);
    clusters.push_back(minResidGlobPos[6]);
  }

  if (m_seedAnalysis)
  {
    h_nMatchedClusters->Fill(matchedClusters.size());
  }

  return matchedClusters;
}

std::vector<std::vector<TrkrDefs::cluskey>> PHActsSiliconSeeding::findMatchesWithTime(std::map<TrkrDefs::cluskey, Acts::Vector3> &positions)
{
  std::vector<std::vector<TrkrDefs::cluskey>> inttMatches;

  std::vector<TrkrDefs::cluskey> keys;
  std::vector<Acts::Vector3> clusters;
  for (auto &[key, pos] : positions)
  {
    keys.push_back(key);
    clusters.push_back(pos);
  }

  std::set<TrkrDefs::cluskey> layer34matches;
  std::set<TrkrDefs::cluskey> layer56matches;
  auto innerLayerMatches = iterateLayers(3, 5, keys, clusters);
  /// If we found none in layer 3-4, use the original triplet as a seed
  /// for layer 5-6
  if (Verbosity() > 1)
  {
    std::cout << "Layer 3-4 matches size " << innerLayerMatches.size() << std::endl;
  }
  if (innerLayerMatches.empty())
  {
    innerLayerMatches.push_back(keys);
  }
  for (auto &seed : innerLayerMatches)
  {
    keys.clear();
    clusters.clear();
    for (auto &key : seed)
    {
      keys.push_back(key);
      clusters.push_back(m_tGeometry->getGlobalPosition(key, m_clusterMap->findCluster(key)));
    }
    auto match = iterateLayers(5, 7, keys, clusters);
    if (Verbosity() > 1)
    {
      std::cout << "Layer 5-6 matches size " << match.size() << std::endl;
    }
    /// If we found no matches, use the original seed
    if (match.empty())
    {
      match.push_back(seed);
    }
    for (const auto &mseed : match)
    {
      inttMatches.push_back(mseed);
    }
  }

  if (Verbosity() > 2)
  {
    std::cout << "intt matches size " << inttMatches.size() << std::endl;
    std::cout << "the matches are " << std::endl;
    for (auto &matchvec : inttMatches)
    {
      std::cout << " match with " << matchvec.size() << " clusters ";
      for (auto &key : matchvec)
      {
        std::cout << key << " ";
      }
      std::cout << std::endl;
    }
  }
  return inttMatches;
}
std::vector<std::vector<TrkrDefs::cluskey>> PHActsSiliconSeeding::iterateLayers(
    const int &startLayer, const int &endLayer, const std::vector<TrkrDefs::cluskey> &keys, const std::vector<Acts::Vector3> &positions)
{
  std::vector<std::vector<TrkrDefs::cluskey>> inttMatches;
  auto dummypos = positions;
  auto fitpars = m_zeroField ? TrackFitUtils::fitClustersZeroField(dummypos, keys, true) : TrackFitUtils::fitClusters(dummypos, keys, true);
  float avgtripletx = 0;
  float avgtriplety = 0;
  for (const auto &pos : positions)
  {
    avgtripletx += std::cos(getPhiFromBeamSpot(pos(1), pos(0)));
    avgtriplety += std::sin(getPhiFromBeamSpot(pos(1), pos(0)));
  }

  float avgtripletphi = std::atan2(avgtriplety, avgtripletx);

  // move the fitted circle center the negative of the MVTX center position
  float x0 = 0.0;  // cm
  float y0 = 0.0;
  for (int layer = startLayer; layer < endLayer; ++layer)
  {
    float layerradius = m_geomContainerIntt->GetLayerGeom(layer)->get_radius();
    if (layer < 3)
    {
      x0 = m_mvtx_x0;
      y0 = m_mvtx_y0;
    }

    float xfitradius_moved = fitpars[1] - x0;
    float yfitradius_moved = fitpars[2] - y0;

    const auto [xplus, yplus, xminus, yminus] = TrackFitUtils::circle_circle_intersection(layerradius, fitpars[0], xfitradius_moved, yfitradius_moved);

    float xp = xplus + x0;
    float xm = xminus + x0;
    float yp = yplus + y0;
    float ym = yminus + y0;
    float approximate_phi1 = getPhiFromBeamSpot(yp, xp);
    float approximate_phi2 = getPhiFromBeamSpot(ym, xm);
    float approximatephi = approximate_phi1;
    if (std::fabs(normPhi2Pi(approximate_phi2 - avgtripletphi)) < std::fabs(normPhi2Pi(approximate_phi1 - avgtripletphi)))
    {
      approximatephi = approximate_phi2;
    }
    for (const auto &hitsetkey : m_clusterMap->getHitSetKeys(TrkrDefs::TrkrId::inttId, layer))
    {
      auto surf = m_tGeometry->maps().getSiliconSurface(hitsetkey);
      auto surfcenter = surf->center(m_tGeometry->geometry().geoContext);
      float surfphi = getPhiFromBeamSpot(surfcenter.y(), surfcenter.x());
      if (Verbosity() > 5)
      {
        std::cout << "approximate phis " << approximate_phi1 << " " << approximate_phi2 << " using " << approximatephi << " and surfphi " << surfphi << std::endl;
      }
      float dphi = normPhi2Pi(approximatephi - surfphi);
      /// Check that the projection is within some reasonable amount of the segment
      /// to reject e.g. looking at segments in the opposite hemisphere. This is about
      /// the size of one intt segment (256 * 80 micron strips in a segment)
      if (std::fabs(dphi) > 0.3)
      {
        if (Verbosity() > 3)
        {
          std::cout << "Skipping hitsetkey " << hitsetkey << " with dphi " << dphi << std::endl;
        }
        continue;
      }

      int timebucket = InttDefs::getTimeBucketId(hitsetkey);
     
      auto range = m_clusterMap->getClusters(hitsetkey);
      for (auto clusIter = range.first; clusIter != range.second; ++clusIter)
      {
        const auto cluskey = clusIter->first;
        if (_iteration_map && m_nIteration > 0)
        {
          if (_iteration_map->getIteration(cluskey) > 0)
          {
            continue;  // skip clusters used in a previous iteration
          }
        }

        auto *const cluster = clusIter->second;
        // check if the cluster passes the cuts
        if (!passesInttClusterCuts(*cluster))
        {
          continue;
        }

        auto glob = m_tGeometry->getGlobalPosition(cluskey, cluster);
        auto intersection = m_zeroField ? get_line_surface_intersection(surf, fitpars, glob, m_tGeometry) : TrackFitUtils::get_helix_surface_intersection(surf, fitpars, glob, m_tGeometry);
        auto local = (surf->localToGlobalTransform(m_tGeometry->geometry().getGeoContext())).inverse() * (intersection * Acts::UnitConstants::cm);
        local /= Acts::UnitConstants::cm;
        m_projgx = intersection.x();
        m_projgy = intersection.y();
        m_projgr = std::sqrt(square(intersection.x()) + square(intersection.y()));
        if (m_projgy < 0)
        {
          m_projgr *= -1;
        }
        m_projgz = intersection.z();
        m_projlx = local.x();
        m_projlz = local.y();
        if (m_seedAnalysis)
        {
          const auto globalP = m_tGeometry->getGlobalPosition(cluskey, cluster);
          m_clusgx = globalP.x();
          m_clusgy = globalP.y();
          m_clusgr = std::sqrt(square(globalP.x()) + square(globalP.y()));
          if (globalP.y() < 0)
          {
            m_clusgr *= -1;
          }
          m_clusgz = globalP.z();
          m_cluslx = cluster->getLocalX();
          m_cluslz = cluster->getLocalY();
          h_nInttProj->Fill(local.x() - cluster->getLocalX(), local.y() - cluster->getLocalY());
          h_hits->Fill(globalP(0), globalP(1));
          h_zhits->Fill(globalP(2), std::sqrt(square(globalP(0)) + square(globalP(1))));

          h_resids->Fill(local.y() - cluster->getLocalY(), local.x() - cluster->getLocalX());
          m_tree->Fill();
        }

        /// Z strip spacing is the entire strip, so because we use fabs
        /// we divide by two
        float rphiresid = fabs(local.x() - cluster->getLocalX());
        float zresid = fabs(local.y() - cluster->getLocalY());

        if (rphiresid < m_inttrPhiSearchWin && zresid < m_inttzSearchWin)

        {
          if (Verbosity() > 2)
          {
            std::cout << "matched intt cluster" << std::endl;
            std::cout << "Matched INTT cluster with cluskey " << cluskey << " and position " << glob.transpose() << std::endl
                      << " with projections rphi " << local.x() << " and inttclus rphi " << cluster->getLocalX() << " and proj z " << local.y() << " and inttclus z "
                      << cluster->getLocalY() << " in layer " << layer << " and crossing " << timebucket << std::endl;
          }
          /// make a new seed with this cluster added
          inttMatches.push_back(
              [&]()
              {
                std::vector<TrkrDefs::cluskey> skeys;
                skeys.reserve(keys.size());
                for (auto const &key : keys)
                {
                  skeys.push_back(key);
                }
                skeys.push_back(cluskey);
                return skeys;
              }());
        }
        else
        {
          if (Verbosity() > 3)
          {
            std::cout << "there are no matched intt clusters in this hitsetkey" << std::endl;
            std::cout << "residuals are " << rphiresid << ", " << zresid << std::endl;
            std::cout << "windows are " << m_inttrPhiSearchWin << ", " << m_inttzSearchWin << std::endl;
          }
        }
      }
    }
  }
  return inttMatches;
}
SpacePointPtr PHActsSiliconSeeding::makeSpacePoint(const Surface &surf, const TrkrDefs::cluskey key, TrkrCluster *clus)
{
  Acts::Vector2 localPos(clus->getLocalX() * Acts::UnitConstants::cm, clus->getLocalY() * Acts::UnitConstants::cm);
  Acts::Vector3 globalPos(0, 0, 0);
  Acts::Vector3 mom(1, 1, 1);
  globalPos = surf->localToGlobal(m_tGeometry->geometry().getGeoContext(), localPos, mom);

  /// The Acts seed finder assumes tracks come from near x = y = 0, so give it
  /// the space point transverse position relative to the beam spot. The seeds
  /// keep only the cluster keys; later fits use the global cluster positions.
  float x = globalPos.x() - m_beamSpotx * Acts::UnitConstants::cm;
  float y = globalPos.y() - m_beamSpoty * Acts::UnitConstants::cm;
  float z = globalPos.z();
  float r = std::sqrt(x * x + y * y);

  const auto cluster_errors = ClusterErrorPara::get_clusterv5_modified_error(clus, r / Acts::UnitConstants::cm, key);
  Acts::SquareMatrix2 localCov = Acts::SquareMatrix2::Zero();
  localCov(0, 0) = cluster_errors.first * Acts::UnitConstants::cm2;
  localCov(1, 1) = cluster_errors.second * Acts::UnitConstants::cm2;

  /// The space point requires only the variance of the transverse and
  /// longitudinal position. Reduce computations by transforming the
  /// covariance directly from local to r/z.
  ///
  /// compute Jacobian from global coordinates to r/z
  ///
  ///         r = sqrt(x² + y²)
  /// dr/d{x,y} = (1 / sqrt(x² + y²)) * 2 * {x,y}
  ///             = 2 * {x,y} / r
  ///       dz/dz = 1

  Acts::RotationMatrix3 rotLocalToGlobal = surf->referenceFrame(m_tGeometry->geometry().getGeoContext(), globalPos, mom);
  auto scale = 2 / std::hypot(x, y);
  Acts::ActsMatrix<2, 3> jacXyzToRhoZ = Acts::ActsMatrix<2, 3>::Zero();
  jacXyzToRhoZ(0, Acts::ePos0) = scale * x;
  jacXyzToRhoZ(0, Acts::ePos1) = scale * y;
  jacXyzToRhoZ(1, Acts::ePos2) = 1;
  // compute Jacobian from local coordinates to rho/z
  Acts::ActsMatrix<2, 2> jac = jacXyzToRhoZ * rotLocalToGlobal.block<3, 2>(Acts::ePos0, Acts::ePos0);
  // compute rho/z variance
  Acts::ActsVector<2> var = (jac * localCov * jac.transpose()).diagonal();

  /*
   * From Acts v17 to v19 the scattering uncertainty value allowed was changed.
   * This led to a decrease in efficiency. To offset this, we scale the
   * uncertainties by a tuned factor that gives the v17 performance
   * Track reconstruction is an art as much as it is a science...
   */
  SpacePointPtr spPtr(new SpacePoint{key, x, y, z, r, surf->geometryId(), var[0] * m_uncfactor, var[1] * m_uncfactor, std::nullopt});

  if (Verbosity() > 2)
  {
    std::cout << "Space point has " << x << ", " << y << ", " << z << " with local coords " << localPos.transpose() << " with rphi/z variances " << localCov(0, 0) << ", " << localCov(1, 1)
              << " and rotated variances " << var[0] << ", " << var[1] << " and cluster key " << key << " and geo id " << surf->geometryId() << std::endl;
  }

  return spPtr;
}

std::vector<const SpacePoint *> PHActsSiliconSeeding::getSiliconSpacePoints(const int strobe)
{
  std::vector<const SpacePoint *> spVec;
  unsigned int numSiliconHits = 0;
  unsigned int totNumSiliconHits = 0;
  std::vector<TrkrDefs::TrkrId> dets = {TrkrDefs::TrkrId::mvtxId};
  if (m_searchInIntt)
  {
    dets.push_back(TrkrDefs::TrkrId::inttId);
  }
  for (const auto &det : dets)
  {
    for (const auto &hitsetkey : m_clusterMap->getHitSetKeys(det))
    {
      if (det == TrkrDefs::TrkrId::mvtxId)
      {
        auto strobeId = MvtxDefs::getStrobeId(hitsetkey);
        // if (strobeId != strobe)
        if (abs(strobeId - strobe) > 1)
        {
          continue;
        }
      }
      auto range = m_clusterMap->getClusters(hitsetkey);
      for (auto clusIter = range.first; clusIter != range.second; ++clusIter)
      {
        const auto cluskey = clusIter->first;
        totNumSiliconHits++;
        if (_iteration_map && m_nIteration > 0)
        {
          if (_iteration_map->getIteration(cluskey) > 0)
          {
            continue;  // skip hits used in a previous iteration
          }
        }

        auto *const cluster = clusIter->second;
        // check if the cluster passes the cuts
        if (det == TrkrDefs::TrkrId::inttId && !passesInttClusterCuts(*cluster))
        {
          continue;
        }

        const auto hitsetkey_A = TrkrDefs::getHitSetKeyFromClusKey(cluskey);
        const auto surface = m_tGeometry->maps().getSiliconSurface(hitsetkey_A);
        if (!surface)
        {
          continue;
        }

        auto *sp = makeSpacePoint(surface, cluskey, cluster).release();
        spVec.push_back(sp);
        numSiliconHits++;
      }
    }
  }
  if (m_seedAnalysis)
  {
    h_nInputMvtxMeas->Fill(numSiliconHits);
  }

  if (Verbosity() > 1)
  {
    std::cout << "Total number of silicon hits : " << totNumSiliconHits << std::endl;
    std::cout << "Seed finding with " << numSiliconHits << " hits " << std::endl;
  }
  return spVec;
}

void PHActsSiliconSeeding::configureSPGrid()
{
  m_gridCfg.minPt = m_minSeedPt / m_gridFactor;
  m_gridCfg.rMax = m_rMax;
  m_gridCfg.zMax = m_zMax;
  m_gridCfg.zMin = m_zMin;
  m_gridCfg.deltaRMax = m_deltaRMax;
  m_gridCfg.cotThetaMax = m_cotThetaMax;
  m_gridCfg.impactMax = m_impactMax;
  m_gridCfg.phiBinDeflectionCoverage = m_numPhiNeighbors;
  m_gridCfg.bFieldInZ = m_bField;
  /// the legacy grid used 100 phi bins with no field, Seeding2 uses maxPhiBins
  if (m_bField == 0)
  {
    m_gridCfg.maxPhiBins = 100;
  }

  // vector containing the map of z bins in the top and bottom layers
  m_gridCfg.bottomBinFinder.emplace(nphineighbors, zBinNeighborsBottom, 0);
  m_gridCfg.topBinFinder.emplace(nphineighbors, zBinNeighborsTop, 0);
}

void PHActsSiliconSeeding::configureSeedFilter()
{
  m_seedFilterCfg.maxSeedsPerSpM = m_maxSeedsPerSpM;
  /// the legacy filter did not limit the number of candidates per middle
  /// space point, while Seeding2 defaults to 5
  m_seedFilterCfg.maxSeedsPerSpMConf = std::numeric_limits<std::uint32_t>::max();
  m_seedFilterCfg.maxQualitySeedsPerSpMConf = std::numeric_limits<std::uint32_t>::max();
}

void PHActsSiliconSeeding::configureSeeder()
{
  /// Doublet finders. The deltaR window between doublet space points
  /// is 5-270 mm for both bottom and top, as in the legacy seeder
  m_bottomDoubletCfg.spacePointsSortedByRadius = true;
  m_bottomDoubletCfg.deltaRMin = 5 * Acts::UnitConstants::mm;
  m_bottomDoubletCfg.deltaRMax = 270 * Acts::UnitConstants::mm;

  /// Limiting collision region in z
  m_bottomDoubletCfg.collisionRegionMin = -300. * Acts::UnitConstants::mm;
  m_bottomDoubletCfg.collisionRegionMax = 300. * Acts::UnitConstants::mm;
  m_bottomDoubletCfg.cotThetaMax = m_cotThetaMax;
  m_bottomDoubletCfg.minPt = m_minSeedPt;
  m_bottomDoubletCfg.impactMax = m_impactMax;
  m_bottomDoubletCfg.helixCutTolerance = m_helixcut;

  m_topDoubletCfg = m_bottomDoubletCfg;
  m_bottomDoubletCfg.candidateDirection = Acts::Direction::Backward();
  m_topDoubletCfg.candidateDirection = Acts::Direction::Forward();

  /// Triplet finder
  m_tripletCfg.useStripInfo = false;
  m_tripletCfg.sortedByCotTheta = true;
  m_tripletCfg.minPt = m_minSeedPt;
  m_tripletCfg.sigmaScattering = m_sigmaScattering;
  /// Average radiation length traversed per seed
  m_tripletCfg.radLengthPerSeed = 0.05;
  /// Maximum impact parameter must be smaller than rMin
  m_tripletCfg.impactMax = m_impactMax;
  m_tripletCfg.helixCutTolerance = m_helixcut;
  m_tripletCfg.toleranceParam = m_tolerance;

  m_bottomDoubletFinder = Acts::DoubletSeedFinder::create(Acts::DoubletSeedFinder::DerivedConfig(m_bottomDoubletCfg, m_bField));
  m_topDoubletFinder = Acts::DoubletSeedFinder::create(Acts::DoubletSeedFinder::DerivedConfig(m_topDoubletCfg, m_bField));

  Acts::TripletSeedFinder::DerivedConfig tripletDerivedCfg(m_tripletCfg, m_bField);
  if (!m_applyTripletScatteringCuts)
  {
    /// The legacy seeder never computed these derived quantities, so they
    /// were NaN and the min helix diameter and scattering compatibility cuts
    /// always passed. Reproduce that behavior
    tripletDerivedCfg.minHelixDiameter2 = std::numeric_limits<float>::quiet_NaN();
    tripletDerivedCfg.sigmapT2perRadius = std::numeric_limits<float>::quiet_NaN();
    tripletDerivedCfg.multipleScattering2 = std::numeric_limits<float>::quiet_NaN();
  }
  m_tripletFinder = Acts::TripletSeedFinder::create(tripletDerivedCfg);

  m_seeder = std::make_unique<Acts::TripletSeeder>();
}

int PHActsSiliconSeeding::getNodes(PHCompositeNode *topNode)
{
  _cluster_crossing_map = findNode::getClass<TrkrClusterCrossingAssoc>(topNode, "TRKR_CLUSTERCROSSINGASSOC");
  if (!_cluster_crossing_map)
  {
    std::cout << PHWHERE << " ERROR: Can't find TRKR_CLUSTERCROSSINGASSOC " << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  m_geomContainerIntt = findNode::getClass<PHG4CylinderGeomContainer>(topNode, "CYLINDERGEOM_INTT");
  if (!m_geomContainerIntt)
  {
    std::cout << PHWHERE << "CYLINDERGEOM_INTT node not found on node tree" << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  m_geomContainerMvtx = findNode::getClass<PHG4CylinderGeomContainer>(topNode, "CYLINDERGEOM_MVTX");
  if (!m_geomContainerMvtx)
  {
    std::cout << PHWHERE << "CYLINDERGEOM_MVTX node not found on node tree" << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  m_tGeometry = findNode::getClass<ActsGeometry>(topNode, "ActsGeometry");
  if (!m_tGeometry)
  {
    std::cout << PHWHERE << "No ActsGeometry on node tree. Bailing." << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  if (m_useTruthClusters)
  {
    m_clusterMap = findNode::getClass<TrkrClusterContainer>(topNode, "TRKR_CLUSTER_TRUTH");
  }
  else
  {
    m_clusterMap = findNode::getClass<TrkrClusterContainer>(topNode, "TRKR_CLUSTER");
  }

  if (!m_clusterMap)
  {
    std::cout << PHWHERE << "No cluster container on the node tree. Bailing." << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}
int PHActsSiliconSeeding::createNodes(PHCompositeNode *topNode)
{
  PHNodeIterator iter(topNode);

  PHCompositeNode *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));

  if (!dstNode)
  {
    std::cerr << "DST node is missing, quitting" << std::endl;
    throw std::runtime_error("Failed to find DST node in PHActsSiliconSeeding::createNodes");
  }

  PHNodeIterator dstIter(dstNode);
  PHCompositeNode *svtxNode = dynamic_cast<PHCompositeNode *>(dstIter.findFirst("PHCompositeNode", "SVTX"));

  if (!svtxNode)
  {
    svtxNode = new PHCompositeNode("SVTX");
    dstNode->addNode(svtxNode);
  }

  m_seedContainer = findNode::getClass<TrackSeedContainer>(topNode, _track_map_name);
  if (!m_seedContainer)
  {
    m_seedContainer = new TrackSeedContainer_v1;
    PHIODataNode<PHObject> *trackNode = new PHIODataNode<PHObject>(m_seedContainer, _track_map_name, "PHObject");
    svtxNode->addNode(trackNode);
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

void PHActsSiliconSeeding::writeHistograms()
{
  m_file->cd();
  h_nInttProj->Write();
  h_nMatchedClusters->Write();
  h_nMvtxHits->Write();
  h_nSeeds->Write();
  h_nActsSeeds->Write();
  h_nTotSeeds->Write();
  h_nInttHits->Write();
  h_nInputMeas->Write();
  h_nHits->Write();
  h_nInputMvtxMeas->Write();
  h_nInputInttMeas->Write();
  h_hits->Write();
  h_zhits->Write();
  h_projHits->Write();
  h_zprojHits->Write();
  h_resids->Write();
  m_file->Write();
  m_file->Close();
}
void PHActsSiliconSeeding::clearTreeVariables()
{
  m_mvtxgx.clear();
  m_mvtxgy.clear();
  m_mvtxgr.clear();
  m_mvtxgz.clear();
  m_projgx = NAN;
  m_projgy = NAN;
  m_projgr = NAN;
  m_projgz = NAN;
  m_projlx = NAN;
  m_projlz = NAN;
  m_clusgx = NAN;
  m_clusgy = NAN;
  m_clusgr = NAN;
  m_clusgz = NAN;
  m_cluslx = NAN;
  m_cluslz = NAN;
}
void PHActsSiliconSeeding::createHistograms()
{
  m_tree = new TTree("seeds", "seed tree");
  m_tree->Branch("seedid", &m_seedid, "m_seedid/I");
  m_tree->Branch("event", &m_event, "m_event/I");
  m_tree->Branch("projgx", &m_projgx, "m_projgx/F");
  m_tree->Branch("projgy", &m_projgy, "m_projgy/F");
  m_tree->Branch("projgr", &m_projgr, "m_projgr/F");
  m_tree->Branch("projgz", &m_projgz, "m_projgz/F");
  m_tree->Branch("projlx", &m_projlx, "m_projlx/F");
  m_tree->Branch("projlz", &m_projlz, "m_projlz/F");
  m_tree->Branch("clusgx", &m_clusgx, "m_clusgx/F");
  m_tree->Branch("clusgy", &m_clusgy, "m_clusgy/F");
  m_tree->Branch("clusgz", &m_clusgz, "m_clusgz/F");
  m_tree->Branch("clusgr", &m_clusgr, "m_clusgr/F");
  m_tree->Branch("cluslx", &m_cluslx, "m_cluslx/F");
  m_tree->Branch("cluslz", &m_cluslz, "m_cluslz/F");
  m_tree->Branch("mvtxgx", &m_mvtxgx);
  m_tree->Branch("mvtxgy", &m_mvtxgy);
  m_tree->Branch("mvtxgz", &m_mvtxgz);
  m_tree->Branch("mvtxgr", &m_mvtxgr);

  h_nMatchedClusters = new TH1F("nMatchedClusters", ";N_{matches}", 50, 0, 50);
  h_nInttProj = new TH2F("nInttProj", ";l_{0}^{proj}-l_{0}^{clus} [cm]; l_{1}^{proj}-l_{1}^{clus} [cm]", 10000, -10, 10, 10000, -50, 50);
  h_nMvtxHits = new TH1I("nMvtxHits", ";N_{MVTX}", 6, 0, 6);
  h_nInttHits = new TH1I("nInttHits", ";N_{INTT}", 80, 0, 80);
  h_nHits = new TH2I("nHits", ";N_{MVTX};N_{INTT}", 10, 0, 10, 80, 0, 80);
  h_nActsSeeds = new TH1I("nActsSeeds", ";N_{Seeds}", 400, 0, 400);
  h_nSeeds = new TH1I("nActsGoodSeeds", ";N_{Seeds}", 400, 0, 400);
  h_nTotSeeds = new TH1I("nTotSeeds", ";N_{Seeds}", 500, 0, 500);
  h_nInputMeas = new TH1I("nInputMeas", ";N_{Meas}", 2000, 0, 2000);
  h_nInputMvtxMeas = new TH1I("nInputMvtxMeas", ";N_{meas}^{mvtx}", 150, 0, 150);
  h_nInputInttMeas = new TH1I("nInputInttMeas", ";N_{meas}^{intt}", 150, 0, 150);
  h_hits = new TH2F("hits", ";x [cm]; y [cm]", 1000, -20, 20, 1000, -20, 20);
  h_zhits = new TH2F("zhits", ";z [cm]; r [cm]", 1000, -30, 30, 1000, -30, 30);
  h_projHits = new TH2F("projhits", ";x [cm]; y [cm]", 1000, -20, 20, 1000, -20, 20);
  h_zprojHits = new TH2F("zprojhits", ";z [cm]; r [cm]", 1000, -30, 30, 1000, -30, 30);
  h_resids = new TH2F("resids", ";z_{resid} [cm]; rphi_{resid} [cm]", 100, -1, 1, 100, -1, 1);
}

double PHActsSiliconSeeding::normPhi2Pi(const double phi)
{
  double returnPhi = phi;
  if (returnPhi < -M_PI)
  {
    returnPhi += 2 * M_PI;
  }
  if (returnPhi > M_PI)
  {
    returnPhi -= 2 * M_PI;
  }
  return returnPhi;
}

float PHActsSiliconSeeding::zAtOriginPCA(const float zBeam, const TrackSeed &seed) const
{
  /// The Acts seed vertex z is the z of the triplet at the beam spot, since the
  /// space points are beam relative. The seed Z0 goes with X0, Y0, the point of
  /// closest approach to x = y = 0, so move along the track by the projection of
  /// the beam spot offset on the track direction (straight line, the offset is mm)
  const float phi = seed.get_phi();
  const float cotTheta = std::sinh(seed.get_eta());
  return zBeam - (m_beamSpotx * std::cos(phi) + m_beamSpoty * std::sin(phi)) * cotTheta;
}

float PHActsSiliconSeeding::getPhiFromBeamSpot(float clusy, float clusx) const
{
  // Calculate the phi value for (clusx, clusy) relative to the beam spot (x,y) position

  float phirel = std::atan2(clusy - m_beamSpoty, clusx - m_beamSpotx);

  return phirel;
}

void PHActsSiliconSeeding::largeGridSpacing(const bool spacing)
{
  if (!spacing)
  {
    m_gridFactor = 1.;
    m_rMax = 50.;
    m_cotThetaMax = 1.335647;
    m_maxSeedPCA = 0.1;
  }
}

void PHActsSiliconSeeding::printSeedConfigs() const
{
  // helper function for when updating acts to ensure all seeding parameters
  // are actually the same as before

  std::cout << " --------------- BroadTripletSeedFilter::Config ------------------ " << std::endl;
  std::cout << "deltaInvHelixDiameter = " << m_seedFilterCfg.deltaInvHelixDiameter << std::endl
            << "impactWeightFactor = " << m_seedFilterCfg.impactWeightFactor << std::endl
            << "zOriginWeightFactor = " << m_seedFilterCfg.zOriginWeightFactor << std::endl
            << "compatSeedWeight = " << m_seedFilterCfg.compatSeedWeight << std::endl
            << "deltaRMin = " << m_seedFilterCfg.deltaRMin << std::endl
            << "maxSeedsPerSpM = " << m_seedFilterCfg.maxSeedsPerSpM << std::endl
            << "compatSeedLimit = " << m_seedFilterCfg.compatSeedLimit << std::endl
            << "seedWeightIncrement = " << m_seedFilterCfg.seedWeightIncrement << std::endl
            << "numSeedIncrement = " << m_seedFilterCfg.numSeedIncrement << std::endl
            << "maxSeedsPerSpMConf = " << m_seedFilterCfg.maxSeedsPerSpMConf << std::endl
            << "maxQualitySeedsPerSpMConf = " << m_seedFilterCfg.maxQualitySeedsPerSpMConf << std::endl;

  for (const auto *doubletFinder : {m_bottomDoubletFinder.get(), m_topDoubletFinder.get()})
  {
    const auto &cfg = doubletFinder->config();
    std::cout << " --------------- DoubletSeedFinder::Config (" << (cfg.candidateDirection == Acts::Direction::Backward() ? "bottom" : "top") << ") ------------------ " << std::endl;
    std::cout << "deltaRMin = " << cfg.deltaRMin << std::endl
              << "deltaRMax = " << cfg.deltaRMax << std::endl
              << "deltaZMin = " << cfg.deltaZMin << std::endl
              << "deltaZMax = " << cfg.deltaZMax << std::endl
              << "impactMax = " << cfg.impactMax << std::endl
              << "interactionPointCut = " << cfg.interactionPointCut << std::endl
              << "collisionRegionMin = " << cfg.collisionRegionMin << std::endl
              << "collisionRegionMax = " << cfg.collisionRegionMax << std::endl
              << "cotThetaMax = " << cfg.cotThetaMax << std::endl
              << "minPt = " << cfg.minPt << std::endl
              << "helixCutTolerance = " << cfg.helixCutTolerance << std::endl
              << "bFieldInZ = " << cfg.bFieldInZ << std::endl
              << "minHelixDiameter2 = " << cfg.minHelixDiameter2 << std::endl;
  }

  const auto &tripletCfg = m_tripletFinder->config();
  std::cout << " --------------- TripletSeedFinder::Config ------------------ " << std::endl;
  std::cout << "minPt = " << tripletCfg.minPt << std::endl
            << "sigmaScattering = " << tripletCfg.sigmaScattering << std::endl
            << "radLengthPerSeed = " << tripletCfg.radLengthPerSeed << std::endl
            << "impactMax = " << tripletCfg.impactMax << std::endl
            << "helixCutTolerance = " << tripletCfg.helixCutTolerance << std::endl
            << "toleranceParam = " << tripletCfg.toleranceParam << std::endl
            << "bFieldInZ = " << tripletCfg.bFieldInZ << std::endl
            << "highland = " << tripletCfg.highland << std::endl
            << "pTPerHelixRadius = " << tripletCfg.pTPerHelixRadius << std::endl
            << "minHelixDiameter2 = " << tripletCfg.minHelixDiameter2 << std::endl
            << "sigmapT2perRadius = " << tripletCfg.sigmapT2perRadius << std::endl
            << "multipleScattering2 = " << tripletCfg.multipleScattering2 << std::endl
            << "rMinMiddle = " << m_rMinMiddle << std::endl
            << "rMaxMiddle = " << m_rMaxMiddle << std::endl;

  std::cout << " --------------- CylindricalSpacePointGrid2::Config ------------------ " << std::endl;

  std::cout << "minpt = " << m_gridCfg.minPt << std::endl
            << "rMax = " << m_gridCfg.rMax << std::endl
            << "zMax = " << m_gridCfg.zMax << std::endl
            << "zMin = " << m_gridCfg.zMin << std::endl
            << "deltaRMax = " << m_gridCfg.deltaRMax << std::endl
            << "cotThetaMax = " << m_gridCfg.cotThetaMax << std::endl
            << "impactMax = " << m_gridCfg.impactMax << std::endl
            << "phiBinDeflectionCoverage = " << m_gridCfg.phiBinDeflectionCoverage << std::endl
            << "maxPhiBins = " << m_gridCfg.maxPhiBins << std::endl
            << "bFieldInZ = " << m_gridCfg.bFieldInZ << std::endl;
}
