#ifndef TPCHITPRUNER_H
#define TPCHITPRUNER_H

#include <fun4all/SubsysReco.h>
#include <trackbase/TrkrDefs.h>

#include <array>
#include <cstdint>
#include <map>
#include <random>
#include <string>
#include <unordered_set>

class PHCompositeNode;
class TH2D;
class TH1D;
class TNamed;
class TrkrHitSetContainer;

class TpcHitPruner : public SubsysReco
{
 public:
  explicit TpcHitPruner(const std::string &name = "TpcHitPruner");
  ~TpcHitPruner() override;
  int Init(PHCompositeNode *topNode) override;
  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;
  void set_save_occupancy(bool enable) { m_saveOccupancy = enable; }

 protected:
  void DetermineSimulationMode(PHCompositeNode *topNode);
  bool m_IsSimulation{false};

 private:
  using Mask = std::unordered_set<uint64_t>;
  using Histograms = std::array<std::array<TH2D *, 12>, 2>;
  static std::string ResolveMapFilename(int run);
  static uint64_t ChannelKey(TrkrDefs::hitsetkey key, unsigned int pad);
  static int PadsPerSector(int layer);
  bool FillOccupancy(TrkrHitSetContainer &hits, Histograms &histograms);
  std::map<uint64_t, Mask> m_masks;
  std::mt19937_64 m_rng{1};
  Histograms m_before{}, m_after{};
  TH1D *m_metadata{nullptr};
  TNamed *m_mapPath{nullptr};
  bool m_saveOccupancy{true};
  bool m_initializedRun{false};
  std::string m_payload;
  int m_run{0}, m_segment{0};
  uint64_t m_events{0}, m_removed{0};
  bool m_failed{false};
};
#endif
