#include "PHSiliconSeedMerger.h"

#include <fun4all/Fun4AllReturnCodes.h>
#include <phool/PHCompositeNode.h>
#include <phool/PHObject.h>
#include <phool/PHTimer.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <trackbase/MvtxDefs.h>
#include <trackbase/TrkrDefs.h>

#include <trackbase_historic/TrackSeed.h>
#include <trackbase_historic/TrackSeedContainer.h>

#include <algorithm>
#include <iterator>
#include <limits>
#include <map>
#include <set>
#include <unordered_map>
#include <vector>

namespace
{
  /// selected cluster keys and MVTX strobe of a single seed
  struct SeedKeys
  {
    bool valid{false};
    std::vector<TrkrDefs::cluskey> keys;  // sorted, no duplicates
    int strobe{std::numeric_limits<int>::quiet_NaN()};
  };

  /// number of keys common to two sorted, duplicate-free key lists
  std::size_t countOverlap(const std::vector<TrkrDefs::cluskey>& keys1,
                           const std::vector<TrkrDefs::cluskey>& keys2)
  {
    std::size_t noverlap = 0;
    auto iter1 = keys1.begin();
    auto iter2 = keys2.begin();
    while (iter1 != keys1.end() && iter2 != keys2.end())
    {
      if (*iter1 < *iter2)
      {
        ++iter1;
      }
      else if (*iter2 < *iter1)
      {
        ++iter2;
      }
      else
      {
        ++noverlap;
        ++iter1;
        ++iter2;
      }
    }
    return noverlap;
  }
}  // namespace

/**
 * @brief Construct a PHSiliconSeedMerger with the given subsystem name.
 *
 * Initializes the PHSiliconSeedMerger and forwards the provided subsystem
 * name to the base SubsysReco constructor.
 *
 * @param name Subsystem name used to register this module in the node tree.
 */
PHSiliconSeedMerger::PHSiliconSeedMerger(const std::string& name)
  : SubsysReco(name)
{
}

/**
 * @brief Default destructor for PHSiliconSeedMerger.
 *
 * Performs default cleanup of the merger object and its owned resources.
 */
PHSiliconSeedMerger::~PHSiliconSeedMerger() = default;

/**
 * @brief Perform module initialization (no operation required).
 *
 * This implementation does not perform any setup and always succeeds.
 *
 * @return int `EVENT_OK` indicating initialization succeeded.
 */
int PHSiliconSeedMerger::Init(PHCompositeNode* /*unused*/)
{
  return Fun4AllReturnCodes::EVENT_OK;
}

/**
 * @brief Initializes run-time resources by retrieving required nodes.
 *
 * Calls getNodes(topNode) to locate and cache containers needed for processing this run.
 *
 * @param topNode Root of the node tree from which required nodes are retrieved.
 * @return int `EVENT_OK` on success, `ABORTEVENT` or another non-zero code on failure.
 */
int PHSiliconSeedMerger::InitRun(PHCompositeNode* topNode)
{
  int ret = getNodes(topNode);
  return ret;
}

/**
 * @brief Merge overlapping silicon seed tracks by consolidating MVTX cluster keys.
 *
 * Detects seeds whose MVTX cluster key sets fully overlap (one set equals the
 * intersection) and treats one seed as a duplicate of the other. The merger
 * preserves the seed with the larger MVTX key set; if both seeds share the
 * same MVTX strobe and seed merging is enabled, the smaller seed's MVTX keys
 * are merged into the preserved seed. After consolidation, duplicate seeds are
 * erased from the silicon track container and preserved seeds are updated to
 * include any newly merged MVTX cluster keys.
 *
 * @return Fun4AllReturnCodes::EVENT_OK on successful processing.
 *
 */
int PHSiliconSeedMerger::process_event(PHCompositeNode* /*unused*/)
{
  std::multimap<unsigned int, std::set<TrkrDefs::cluskey>> matches;
  std::set<unsigned int> seedsToDelete;

  if (Verbosity() > 0)
  {
    std::cout << "Silicon seed track container has " << m_siliconTracks->size() << std::endl;
  }

  /// Collect the keys of each seed once, rather than rebuilding them for
  /// every seed pair. Seeds are not modified until after the pair loop
  const unsigned int nseeds = m_siliconTracks->size();
  std::vector<SeedKeys> seedKeys(nseeds);
  for (unsigned int trackID = 0; trackID < nseeds; ++trackID)
  {
    TrackSeed* track = m_siliconTracks->get(trackID);
    if (!track)
    {
      continue;
    }
    auto& seed = seedKeys[trackID];
    seed.valid = true;
    for (auto iter = track->begin_cluster_keys();
         iter != track->end_cluster_keys();
         ++iter)
    {
      TrkrDefs::cluskey ckey = *iter;
      auto trkrid = TrkrDefs::getTrkrId(ckey);
      if (m_mvtxOnly && trkrid == TrkrDefs::TrkrId::inttId)
      {
        continue;
      }
      if (trkrid == TrkrDefs::TrkrId::mvtxId)
      {
        seed.strobe = MvtxDefs::getStrobeId(ckey);
      }
      seed.keys.push_back(ckey);
    }
    std::sort(seed.keys.begin(), seed.keys.end());
    seed.keys.erase(std::unique(seed.keys.begin(), seed.keys.end()), seed.keys.end());
  }

  /// Index of the valid seeds by cluster key, so that the pair loop only visits seeds that share a cluster.
  /// Seeds without clusters are kept in a separate list, since they pass the duplicate test with every seed.
  std::unordered_map<TrkrDefs::cluskey, std::vector<unsigned int>> seedsByKey;
  std::vector<unsigned int> emptySeeds;
  std::vector<unsigned int> candidates;
  for (unsigned int trackID = 0; trackID < nseeds; ++trackID)
  {
    const auto& seed = seedKeys[trackID];
    if (!seed.valid)
    {
      continue;
    }
    if (seed.keys.empty())
    {
      emptySeeds.push_back(trackID);
    }
    for (const auto& key : seed.keys)
    {
      seedsByKey[key].push_back(trackID);
    }
  }

  for (unsigned int track1ID = 0; track1ID < nseeds; ++track1ID)
  {
    if (seedsToDelete.contains(track1ID))
    {
      continue;
    }
    const auto& seed1 = seedKeys[track1ID];
    if (!seed1.valid)
    {
      continue;
    }
    const auto& mvtx1Keys = seed1.keys;

    /// We can speed up the code by only iterating over the track seeds
    /// that are further in the map container from the current track,
    /// since the comparison of e.g. track 1 with track 2 doesn't need
    /// to be repeated with track 2 to track 1.
    /// The test below can only pass if the two seeds share a cluster or if one of them has no clusters.
    /// These candidates come from the index and are visited in increasing order, as in a loop over all later seeds.
    candidates.clear();
    if (mvtx1Keys.empty())
    {
      for (unsigned int track2ID = track1ID + 1; track2ID < nseeds; ++track2ID)
      {
        candidates.push_back(track2ID);
      }
    }
    else
    {
      for (const auto& key : mvtx1Keys)
      {
        for (const unsigned int id : seedsByKey[key])
        {
          if (id > track1ID)
          {
            candidates.push_back(id);
          }
        }
      }
      for (const unsigned int id : emptySeeds)
      {
        if (id > track1ID)
        {
          candidates.push_back(id);
        }
      }
      std::sort(candidates.begin(), candidates.end());
      candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());
    }
    for (const unsigned int track2ID : candidates)
    {
      const auto& seed2 = seedKeys[track2ID];
      if (!seed2.valid)
      {
        continue;
      }
      const auto& mvtx2Keys = seed2.keys;

      const std::size_t noverlap = countOverlap(mvtx1Keys, mvtx2Keys);

      /// If the intersection fully encompasses one of the tracks, it is completely duplicated
      if (noverlap == mvtx1Keys.size() || noverlap == mvtx2Keys.size())
      {
        if (Verbosity() > 2)
        {
          std::cout << "Track " << track1ID << " keys " << std::endl;
          for (const auto& key : mvtx1Keys)
          {
            std::cout << "   ckey: " << key << std::endl;
          }
          std::cout << "Track " << track2ID << " keys " << std::endl;
          for (const auto& key : mvtx2Keys)
          {
            std::cout << "   ckey: " << key << std::endl;
          }
          std::vector<TrkrDefs::cluskey> intersection;
          std::set_intersection(mvtx1Keys.begin(), mvtx1Keys.end(),
                                mvtx2Keys.begin(), mvtx2Keys.end(),
                                std::back_inserter(intersection));
          std::cout << "Intersection keys " << std::endl;
          for (const auto& key : intersection)
          {
            std::cout << "   ckey: " << key << std::endl;
          }
        }

        /// one of the tracks is encompassed in the other. Take the larger one
        const bool keepTrack1 = mvtx1Keys.size() >= mvtx2Keys.size();
        const unsigned int keepID = keepTrack1 ? track1ID : track2ID;
        const unsigned int deleteID = keepTrack1 ? track2ID : track1ID;
        const auto& keepKeys = keepTrack1 ? mvtx1Keys : mvtx2Keys;
        const auto& otherKeys = keepTrack1 ? mvtx2Keys : mvtx1Keys;

        std::set<TrkrDefs::cluskey> keysToKeep(keepKeys.begin(), keepKeys.end());
        if (seed1.strobe == seed2.strobe && m_mergeSeeds)
        {
          keysToKeep.insert(otherKeys.begin(), otherKeys.end());
        }
        matches.insert(std::make_pair(keepID, keysToKeep));
        seedsToDelete.insert(deleteID);
        if (Verbosity() > 2)
        {
          std::cout << "     will delete seed " << deleteID << std::endl;
        }
      }
    }
  }

  if (m_mergeSeeds)
  {
    for (const auto& [trackKey, mvtxKeys] : matches)
    {
      auto* track = m_siliconTracks->get(trackKey);
      if (Verbosity() > 2)
      {
        std::cout << "original track: " << std::endl;
        track->identify();
      }

      for (const auto& key : mvtxKeys)
      {
        if (track->find_cluster_key(key) == track->end_cluster_keys())
        {
          track->insert_cluster_key(key);
          if (Verbosity() > 2)
          {
            std::cout << "adding " << key << std::endl;
          }
        }
      }
    }
  }
  for (const auto& key : seedsToDelete)
  {
    if (Verbosity() > 2)
    {
      std::cout << "Erasing track " << key << std::endl;
    }
    m_siliconTracks->erase(key);
  }

  if (Verbosity() > 2)
  {
    printRemainingDuplicates();
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

/**
 * @brief Reset per-event state for the merger.
 *
 * This implementation performs no per-event cleanup and always reports success.
 *
 * @return Integer status code: `Fun4AllReturnCodes::EVENT_OK`.
 */
int PHSiliconSeedMerger::ResetEvent(PHCompositeNode* /*unused*/)
{
  return Fun4AllReturnCodes::EVENT_OK;
}

/**
 * @brief Perform end-of-run shutdown for the silicon seed merger.
 *
 * @return int EVENT_OK on successful completion.
 */
int PHSiliconSeedMerger::End(PHCompositeNode* /*unused*/)
{
  return Fun4AllReturnCodes::EVENT_OK;
}

/**
 * @brief Retrieve required nodes from the top-level node tree and validate availability.
 *
 * Locates the silicon TrackSeedContainer using m_trackMapName and stores it in
 * m_siliconTracks. If the container is not found, the function logs an error
 * message and signals an abort for the current event.
 *
 * @param topNode Root node used to search for the TrackSeedContainer.
 * @return int Fun4AllReturnCodes::EVENT_OK on success, Fun4AllReturnCodes::ABORTEVENT if the silicon TrackSeedContainer is not present.
 */
int PHSiliconSeedMerger::getNodes(PHCompositeNode* topNode)
{
  m_siliconTracks = findNode::getClass<TrackSeedContainer>(topNode, m_trackMapName);
  if (!m_siliconTracks)
  {
    std::cout << PHWHERE << "No silicon track container, can't merge seeds"
              << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

void PHSiliconSeedMerger::printRemainingDuplicates()
{
  for (unsigned int track1ID = 0;
       track1ID != m_siliconTracks->size();
       ++track1ID)
  {
    std::set<TrkrDefs::cluskey> mvtx1Keyscheck;

    TrackSeed* seed = m_siliconTracks->get(track1ID);
    if (!seed)
    {
      continue;
    }
    int strobe1 = -9999;
    for (auto iter = seed->begin_cluster_keys();
         iter != seed->end_cluster_keys();
         ++iter)
    {
      mvtx1Keyscheck.insert(*iter);
      if (TrkrDefs::getTrkrId(*iter) == TrkrDefs::mvtxId)
      {
        strobe1 = MvtxDefs::getStrobeId(*iter);
      }
    }

    for (unsigned int track2ID = 0;
         track2ID != m_siliconTracks->size();
         ++track2ID)
    {
      std::set<TrkrDefs::cluskey> mvtx2Keyscheck;
      TrackSeed* seed2 = m_siliconTracks->get(track2ID);
      if (!seed2)
      {
        continue;
      }
      int strobe2 = -9999;
      for (auto iter2 = seed2->begin_cluster_keys();
           iter2 != seed2->end_cluster_keys();
           ++iter2)
      {
        mvtx2Keyscheck.insert(*iter2);
        if (TrkrDefs::getTrkrId(*iter2) == TrkrDefs::mvtxId)
        {
          strobe2 = MvtxDefs::getStrobeId(*iter2);
        }
      }
      std::vector<TrkrDefs::cluskey> intersectioncheck;
      std::set_intersection(mvtx1Keyscheck.begin(),
                            mvtx1Keyscheck.end(),
                            mvtx2Keyscheck.begin(),
                            mvtx2Keyscheck.end(),
                            std::back_inserter(intersectioncheck));
      if (track1ID != track2ID)
      {
        if (intersectioncheck.size() == mvtx1Keyscheck.size() || intersectioncheck.size() == mvtx2Keyscheck.size())
        {
          std::cout << "After merge, still have duplicate seeds: "
                    << " seed1 ID " << track1ID << " strobe " << strobe1 << " nkeys " << mvtx1Keyscheck.size()
                    << " seed2 ID " << track2ID << " strobe " << strobe2 << " nkeys " << mvtx2Keyscheck.size()
                    << " intersection size " << intersectioncheck.size()
                    << std::endl;
          std::cout << "seed 1 keys " << std::endl;
          std::cout << "    ";
          for (const auto& key : mvtx1Keyscheck)
          {
            std::cout << key << ", ";
          }
          std::cout << std::endl;
          std::cout << "seed 2 keys " << std::endl;
          std::cout << "    ";
          for (const auto& key : mvtx2Keyscheck)
          {
            std::cout << key << ", ";
          }
          std::cout << std::endl;
        }
      }
    }
  }
}