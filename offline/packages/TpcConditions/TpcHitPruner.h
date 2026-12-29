#ifndef TPCHITPRUNER_H
#define TPCHITPRUNER_H

#include <fun4all/SubsysReco.h>
#include <trackbase/TrkrDefs.h>

#include <array>
#include <cstdint>
#include <map>
#include <random>
#include <string>
#include <vector>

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
  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;
  void set_save_occupancy(bool enable) { m_saveOccupancy = enable; }
  bool get_save_occupancy() const { return m_saveOccupancy; }

 protected:
  void DetermineSimulationMode(PHCompositeNode *topNode);
  bool m_IsSimulation{false};

 private:
  using Mask = std::map<TrkrDefs::hitsetkey, std::vector<unsigned int>>;
  using Histograms = std::array<std::array<TH2D *, 12>, 2>;
  int CreateOccupancyHistograms();
  static std::string ResolveMapFilename(int run);
  static int PadsPerSector(int layer);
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
