#ifndef CALORECO_PHOTONCLUSTERBUILDER_H
#define CALORECO_PHOTONCLUSTERBUILDER_H

#include <fun4all/SubsysReco.h>
#include <calobase/RawTowerDefs.h>

#include <map>
#include <memory>
#include <string>
#include <vector>

class PHCompositeNode;
class RawClusterContainer;
class RawCluster;
class TowerInfoContainer;
class RawTowerGeomContainer;
class RawTowerGeom;

namespace TMVA
{
  namespace Experimental
  {
    class RBDT;
  }
}  // namespace TMVA

// Simple builder that wraps existing RawClusters above an energy threshold
// into PhotonClusterv1 objects and stores them in a RawClusterContainer node.
class PhotonClusterBuilder : public SubsysReco
{
 public:
  explicit PhotonClusterBuilder(const std::string& name = "PhotonClusterBuilder");
  ~PhotonClusterBuilder() override = default;

  int InitRun(PHCompositeNode* topNode) override;
  int process_event(PHCompositeNode* topNode) override;

  void set_input_cluster_node(const std::string& n) { m_input_cluster_node = n; }
  void set_output_photon_node(const std::string& n) { m_output_photon_node = n; }
  void set_ET_threshold(float e) { m_min_cluster_et = e; }
  void set_shower_shape_min_tower_energy(float e) { m_shape_min_tower_E = e; }
  // Select a local model file, overriding any previously selected CDB domain.
  void set_bdt_model_file(const std::string& path)
  {
    m_bdt_model_file = path;
    m_bdt_model_cdb_domain.clear();
  }
  // Select CDB loading with the job's existing global tag and timestamp.
  // An empty domain restores file-based loading; no file fallback is used in CDB mode.
  void set_bdt_model_cdb_domain(const std::string& domain) { m_bdt_model_cdb_domain = domain; }
  void set_bdt_feature_list(const std::vector<std::string>& features) { m_bdt_feature_list = features; }
  void set_do_bdt(bool do_bdt) { m_do_bdt = do_bdt; }
  void set_do_subtracted_iso(bool do_subtracted_iso) { m_do_subtracted_iso = do_subtracted_iso; }
  void set_do_topocluster_isolation(bool do_topo_iso) { m_do_topocluster_isolation = do_topo_iso; }
  void set_topocluster_node(const std::string& n) { m_topocluster_node = n; }
  const std::vector<std::string>& get_bdt_feature_list() const { return m_bdt_feature_list; }

 private:
  struct LayerTower
  {
    double eta;
    double phi;
    float et;
  };
  struct TowerPosition
  {
    double eta;
    double phi;
    int ieta;
    int iphi;
  };
  // filled at first use in each event
  std::map<const TowerInfoContainer*, std::vector<LayerTower>> m_layer_towers;
  std::map<const TowerInfoContainer*, std::vector<TowerPosition>> m_hcal_positions;
  const std::vector<LayerTower>& get_layer_towers(TowerInfoContainer* towerContainer, RawTowerGeomContainer* geomContainer, RawTowerDefs::CalorimeterId calo_id, float vertex_z);

  void CreateNodes(PHCompositeNode* topNode);
  bool calculate_shower_shapes(RawCluster* rc, RawCluster* photon, float eta, float phi);
  void calculate_bdt_score(RawCluster* photon);
  static float resolve_bdt_feature(const RawCluster* photon, const std::string& feature, float vertex_z);
  bool calculate_topocluster_iso(float eta, float phi, float candidate_et, float& iso03, float& iso04);
  double getTowerEta(RawTowerGeom* tower_geom, double vx, double vy, double vz);
  std::vector<int> find_closest_hcal_tower(float eta, float phi, RawTowerGeomContainer* geom, TowerInfoContainer* towerContainer, float vertex_z, bool isihcal);
  double deltaR(double eta1, double phi1, double eta2, double phi2);
  float calculate_layer_et(float seed_eta, float seed_phi, float radius, TowerInfoContainer* towerContainer, RawTowerGeomContainer* geomContainer, RawTowerDefs::CalorimeterId calo_id, float vertex_z);
  bool m_do_bdt{false};
  bool m_do_subtracted_iso{false};
  bool m_do_topocluster_isolation{false};

  std::string m_input_cluster_node{"CLUSTERINFO_CEMC"};
  std::string m_output_photon_node{"PHOTONCLUSTER_CEMC"};
  std::string m_topocluster_node{"TOPOCLUSTER_ALLCALO"};
  float m_min_cluster_et{5.0f};
  float m_shape_min_tower_E{0.070f};
  std::string m_bdt_model_file{"myBDT_5.root"};
  std::string m_bdt_model_cdb_domain;
  std::vector<std::string> m_bdt_feature_list;
  float m_vertex{std::numeric_limits<float>::quiet_NaN()};
  float m_subtracted_iso_defval{-999};
  float m_topo_iso_defval{-999};

  RawClusterContainer* m_rawclusters{nullptr};
  RawClusterContainer* m_photon_container{nullptr};
  RawClusterContainer* m_topocluster_container{nullptr};
  TowerInfoContainer* m_emc_tower_container{nullptr};
  RawTowerGeomContainer* m_geomEM{nullptr};
  TowerInfoContainer* m_ihcal_tower_container{nullptr};
  RawTowerGeomContainer* m_geomIH{nullptr};
  TowerInfoContainer* m_ohcal_tower_container{nullptr};
  RawTowerGeomContainer* m_geomOH{nullptr};
  TowerInfoContainer* m_emc_sub1_tower_container{nullptr};
  TowerInfoContainer* m_ihcal_sub1_tower_container{nullptr};
  TowerInfoContainer* m_ohcal_sub1_tower_container{nullptr};
  std::unique_ptr<TMVA::Experimental::RBDT> m_bdt;
};

#endif  // CALORECO_PHOTONCLUSTERBUILDER_H
