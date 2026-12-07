#ifndef KFPARTICLESPHENIX_KFPARTICLEUTIL_H
#define KFPARTICLESPHENIX_KFPARTICLEUTIL_H

#include "KFParticle_Config.h"

#include <phool/getClass.h>

#include <algorithm>  // for remove, stable_sort
#include <array>
#include <cstddef>  // for size_t
#include <map>
#include <numeric>  // for iota
#include <string>
#include <utility>  // for move
#include <vector>

class KFParticle;
class GlobalVertexMap;
class PHCompositeNode;
class SvtxTrack;
class SvtxTrackMap;
class TrackSeed;
class TrackSeedContainer;
class TTree;
class Vertex;

// Stateless helpers shared across the package
namespace KFParticle_util
{
  // Constants

  // Speed of light in cm/ps: KFParticle decay times come out as lengths (c*tau, cm), divide by this to get ps
  inline constexpr float speedOfLight{2.99792458e-2};

  // Particle data (TDatabasePDG)

  // The particle must exist (no null check)
  int getParticleID(const std::string &particle);
  float getParticleMass(const std::string &particle);
  float getParticleMass(int PDGID);

  // False (with a message) if the name is not in TDatabasePDG
  bool findParticle(const std::string &particle);

  // Kinematics

  // Cosine of the angle between the flight direction (vertex -> particle) and the momentum
  float eventDIRA(const KFParticle &particle, const KFParticle &vertex, bool do3D = true);
  float flightDistanceChi2(const KFParticle &particle, const KFParticle &vertex);
  float calculateEllipsoidVolume(const KFParticle &particle);

  // Node and DST access

  // Track with this id, or nullptr if it is not in the map
  SvtxTrack *getTrack(unsigned int track_id, const SvtxTrackMap *trackmap);

  // Seed with this index, or nullptr for an unset or out-of-range id
  TrackSeed *findSeed(const TrackSeedContainer *container, unsigned short id);

  // TPC dE/dx of the daughter's track (looked up in the track map); -1 if the track, its TPC seed,
  // one of the cluster/geometry nodes or one of the TPC layers it reads is missing
  float get_dEdx(PHCompositeNode *topNode, const KFParticle &daughter, const KFParticle_Config &config);

  // MBD or SVTX vertices by id. MbdVertexMap and SvtxVertexMap have no common base class, but both hold
  // id -> vertex; copying the one in use into this map lets the rest of the code treat both alike.
  using DstVertices = std::map<unsigned int, const Vertex *>;

  // Copy of an MbdVertexMap or SvtxVertexMap; empty for a null map
  template <class VertexMap>
  DstVertices dstVertices(const VertexMap *vertexMap)
  {
    DstVertices vertices;
    if (vertexMap)
    {
      for (const auto &[id, vertex] : *vertexMap)
      {
        vertices.emplace(id, vertex);
      }
    }
    return vertices;
  }

  // Vertex with this id, or nullptr if it is not there
  const Vertex *findDstVertex(const DstVertices &vertices, unsigned int id);

  // The MBD measures only z. Its vertices have no x or y (MbdVertexv1 returns NaN, v2 and v3 return 0), no covariance
  // apart from the z error, and no chi2 or NDF, so they are read differently from SVTX vertices.
  bool isMbdVertex(const Vertex *vertex);

  // Every primary vertex of the event, from the MBD or SVTX vertices (config.useMbdVertex) through the
  // GlobalVertexMap (id = the global vertex id) or, with config.dontUseGlobalVertex, from dstVertices
  // directly (id = the vertex map's id). Uses only what it is given: globalVertexMap is not read with
  // dontUseGlobalVertex, and a null one otherwise gives no vertices.
  std::vector<KFParticle> makeAllPrimaryVertices(const DstVertices &dstVertices, const GlobalVertexMap *globalVertexMap,
                                                 const KFParticle_Config &config);

  // The same, fetching the vertex maps the configuration names from the node tree first
  std::vector<KFParticle> makeAllPrimaryVertices(PHCompositeNode *topNode, const KFParticle_Config &config);

  // The DST nodes the reconstruction reads, fetched by createDecay at the start of each event. InitRun also calls
  // eventNodes once and turns KFParticle off for the run if a required node is missing, so the reconstruction does not check the pointers again.
  struct EventNodes
  {
    const SvtxTrackMap *trackMap{nullptr};
    DstVertices dstVertices;                          // MBD or SVTX vertices by id; empty with a fake PV
    const GlobalVertexMap *globalVertexMap{nullptr};  // nullptr with dontUseGlobalVertex or a fake PV
    std::vector<std::string> missing;                 // "<class> node <name>" for each required node not found
  };
  EventNodes eventNodes(PHCompositeNode *topNode, const KFParticle_Config &config);

  // Beam crossing of the vertex the candidate was built with; noPVCrossing if it can't be found
  inline constexpr int noPVCrossing = -100;
  int getPVCrossing(PHCompositeNode *topNode, const KFParticle &kfpvertex, const KFParticle_Config &config);

  // The node under its configured name, else under its fallbacks in order; nullptr if none exists
  template <class T>
  T *getNode(PHCompositeNode *topNode, const KFParticle_Config::NodeName &node)
  {
    if (T *found = findNode::getClass<T>(topNode, node.name))
    {
      return found;
    }
    for (const std::string &fallback : node.fallbacks)
    {
      if (T *found = findNode::getClass<T>(topNode, fallback))
      {
        return found;
      }
    }
    return nullptr;
  }

  // Branch booking. Single values and std::vectors are booked with TTree::Branch(name, &member), which takes the leaf
  // type from the member. A fixed-size array needs an explicit leaf list: the entries of a lower-triangle covariance
  // matrix ([N]/F, buffer size N), 21 for a particle, 6 for a vertex
  void bookCovarianceBranch(TTree *tree, const std::string &name, float (*address)[21]);
  void bookCovarianceBranch(TTree *tree, const std::string &name, std::array<float, 21> *address);
  void bookCovarianceBranch(TTree *tree, const std::string &name, float (*address)[6]);

  // Generic helpers

  // Every occurrence of each one-character key replaced by its value, keys taken in map order
  std::string replaceAll(std::string text, const std::map<std::string, std::string> &replacements);

  // Characters a TTree branch name or a DST node name cannot hold ('/' would make a subdirectory), and their replacements
  inline const std::map<std::string, std::string> nameReplacements = {
      {"/", "_"}, {"(", "_"}, {")", ""}, {"+", "plus"}, {"-", "minus"}, {"*", "star"}};

  // min <= value <= max
  bool isInRange(float min, float value, float max);

  // Removes duplicates in place, keeping the first occurrence of each element and the original order.
  // O(n log n) for long vectors; short vectors (up to 16 elements) use the simple quadratic loop.
  template <typename T>
  void removeDuplicates(std::vector<T> &v)
  {
    const std::size_t n = v.size();
    if (n < 2)
    {
      return;
    }
    if (n <= 16)
    {
      auto end = v.end();
      for (auto it = v.begin(); it != end; ++it)
      {
        end = std::remove(it + 1, end, *it);
      }
      v.erase(end, v.end());
      return;
    }

    std::vector<std::size_t> idx(n);
    std::iota(idx.begin(), idx.end(), 0);
    std::stable_sort(idx.begin(), idx.end(), [&v](std::size_t a, std::size_t b)
                     { return v[a] < v[b]; });

    // In each run of equal elements the first entry of the stable sort has the smallest original position
    std::vector<char> keep(n, 0);
    for (std::size_t i = 0; i < n; ++i)
    {
      if (i == 0 || !(v[idx[i]] == v[idx[i - 1]]))
      {
        keep[idx[i]] = 1;
      }
    }

    std::size_t out = 0;
    for (std::size_t i = 0; i < n; ++i)
    {
      if (keep[i])
      {
        if (out != i)
        {
          v[out] = std::move(v[i]);
        }
        ++out;
      }
    }
    v.erase(v.begin() + out, v.end());
  }

  // Console output

  // Prints the ID, PDG ID, charge, mass, momentum and position (with errors) of a particle
  void identify(const KFParticle &particle);

  // Coloured pass/fail lines for the verbose selection printout
  void printSelectionCheck(const std::string &parameter, float min, float val, float max);
  void printSelectionCheck(const std::string &start, const std::string &accept, const std::string &reject, const std::string &end, bool equality);
  void printSelectionCheck(const std::string &info, unsigned int value);
}  // namespace KFParticle_util

#endif  // KFPARTICLESPHENIX_KFPARTICLEUTIL_H
