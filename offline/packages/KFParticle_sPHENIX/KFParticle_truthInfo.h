#ifndef KFPARTICLESPHENIX_KFPARTICLETRUTHINFO_H
#define KFPARTICLESPHENIX_KFPARTICLETRUTHINFO_H

#include "KFParticle_Config.h"
#include "KFParticle_util.h"

#include <limits>
#include <string>
#include <vector>

class GlobalVertex;
class GlobalVertexMap;
class KFParticle;
class MbdVertexMap;
class PHCompositeNode;
class PHG4Particle;
class PHG4TruthInfoContainer;
class PHG4VtxPoint;
class PHHepMCGenEvent;
class PHHepMCGenEventMap;
class SvtxEvalStack;
class SvtxPHG4ParticleMap;
class SvtxTrack;
class SvtxTrackEval;
class SvtxTruthEval;
class SvtxVertexEval;
class SvtxVertexMap;
class TTree;

namespace HepMC
{
  class GenParticle;
}

// Per-daughter truth matching (true kinematics, production vertex, true DCA, decay history) for the nTuple
class KFParticle_truthInfo
{
 public:
  // Binds the configuration only; it is not read until the branches are filled
  explicit KFParticle_truthInfo(const KFParticle_Config &config)
    : m_config(config)
  {
  }
  KFParticle_truthInfo(const KFParticle_Config &&) = delete;  // the config must outlive this object, so no temporary

  void initializeBranches(TTree *m_tree, int daughter_id, const std::string &daughter_number, bool m_constrain_to_vertex_truthMatch);

  // Once per candidate, before getTruthTrack, fill and getHepMCInfo: the nodes they read, and the evaluator stack moved to this event
  void prepare(PHCompositeNode *topNode);
  PHG4Particle *getTruthTrack(SvtxTrack *thisTrack) const;
  void fill(PHG4Particle *g4particle, int daughter_id, const KFParticle &kfvertex, bool m_constrain_to_vertex_truthMatch);
  void getHepMCInfo(PHG4Particle *g4particle, int daughter_id);
  void clear(int nTracks);

  // Sizes the per-track buffers; call once, before initializeBranches (the branches hold their addresses)
  void resize(int nTracks);

 private:
  void fillGeant4Branch(PHG4Particle *particle, int daughter_id);
  void fillHepMCBranch(HepMC::GenParticle *particle, int daughter_id);

  const KFParticle_Config &m_config;

  SvtxEvalStack *m_svtx_evalstack{nullptr};
  SvtxTrackEval *trackeval{nullptr};
  SvtxTruthEval *trutheval{nullptr};
  SvtxVertexEval *vertexeval{nullptr};

  PHG4VtxPoint *g4vertex_point{nullptr};

  MbdVertexMap *dst_mbdvertexmap{nullptr};
  SvtxVertexMap *dst_vertexmap{nullptr};
  GlobalVertexMap *m_globalvertexmap{nullptr};
  SvtxPHG4ParticleMap *m_truthParticleMap{nullptr};

  PHG4TruthInfoContainer *m_truthinfo{nullptr};
  PHHepMCGenEventMap *m_geneventmap{nullptr};
  PHHepMCGenEvent *m_genevt{nullptr};

  std::vector<float> m_true_daughter_vertex_x;
  std::vector<float> m_true_daughter_vertex_y;
  std::vector<float> m_true_daughter_vertex_z;
  std::vector<float> m_true_daughter_ip;
  std::vector<float> m_true_daughter_ip_xy;
  std::vector<float> m_true_daughter_px;
  std::vector<float> m_true_daughter_py;
  std::vector<float> m_true_daughter_pz;
  std::vector<float> m_true_daughter_p;
  std::vector<float> m_true_daughter_pt;
  std::vector<int> m_true_daughter_id;
  std::vector<float> m_true_daughter_pv_x;
  std::vector<float> m_true_daughter_pv_y;
  std::vector<float> m_true_daughter_pv_z;

  std::vector<std::vector<int>> m_true_daughter_track_history_PDG_ID;
  std::vector<std::vector<float>> m_true_daughter_track_history_PDG_mass;
  std::vector<std::vector<float>> m_true_daughter_track_history_px;
  std::vector<std::vector<float>> m_true_daughter_track_history_py;
  std::vector<std::vector<float>> m_true_daughter_track_history_pz;
  std::vector<std::vector<float>> m_true_daughter_track_history_pE;
  std::vector<std::vector<float>> m_true_daughter_track_history_pT;
};

#endif  // KFPARTICLESPHENIX_KFPARTICLETRUTHINFO_H
