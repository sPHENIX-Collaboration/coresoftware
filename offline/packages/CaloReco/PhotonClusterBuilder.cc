#include "PhotonClusterBuilder.h"

#include <calobase/PhotonClusterv1.h>
#include <calobase/RawCluster.h>
#include <calobase/RawClusterContainer.h>
#include <calobase/RawClusterUtility.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoDefs.h>

// Tower stuff
#include <calobase/RawTowerGeom.h>
#include <calobase/TowerInfo.h>

// for the vertex
#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>
#include <globalvertex/MbdVertex.h>
#include <globalvertex/MbdVertexMap.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>
#include <phool/getClass.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <ffamodules/CDBInterface.h>

#include <TMVA/RBDT.hxx>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <stdexcept>

namespace
{
  // Helper function to shift tower indices for wrapping in phi
  void shift_tower_index(int& ieta, int& iphi, int etadiv, int phidiv)
  {
    while (iphi < 0)
    {
      iphi += phidiv;
    }
    while (iphi >= phidiv)
    {
      iphi -= phidiv;
    }
    if (ieta < 0 || ieta >= etadiv)
    {
      ieta = -1;  // invalid
    }
  }
}  // namespace

PhotonClusterBuilder::PhotonClusterBuilder(const std::string& name)
  : SubsysReco(name)
{
}

int PhotonClusterBuilder::InitRun(PHCompositeNode* topNode)
{
  // BDT
  if (m_do_bdt)
  {
    m_bdt.reset();
    if (m_bdt_feature_list.empty())
    {
      std::cerr << Name() << ": BDT enabled without an ordered feature list" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }

    std::string model_file = m_bdt_model_file;
    if (!m_bdt_model_cdb_domain.empty())
    {
      model_file = CDBInterface::instance()->getUrl(m_bdt_model_cdb_domain);
      if (model_file.empty())
      {
        std::cerr << Name() << ": no BDT model found for CDB domain '"
                  << m_bdt_model_cdb_domain << "'" << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
      }
    }

    if (model_file.empty())
    {
      std::cerr << Name() << ": BDT model filename is empty" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    try
    {
      m_bdt = std::make_unique<TMVA::Experimental::RBDT>("myBDT", model_file);
    }
    catch (const std::exception& error)
    {
      std::cerr << Name() << ": could not load BDT model '" << model_file
                << "': " << error.what() << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    if (Verbosity() > 0)
    {
      std::cout << Name() << ": BDT model: " << model_file << std::endl;
    }
  }

  // locate input raw cluster container
  m_rawclusters = findNode::getClass<RawClusterContainer>(topNode, m_input_cluster_node);
  if (!m_rawclusters)
  {
    std::cerr << Name() << ": could not find RawClusterContainer node '" << m_input_cluster_node << "'" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_emc_tower_container = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_CEMC");
  if (!m_emc_tower_container)
  {
    std::cerr << Name() << ": could not find TowerInfoContainer node 'TOWERINFO_CALIB_CEMC'" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_geomEM = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_CEMC");
  if (!m_geomEM)
  {
    std::cerr << Name() << ": could not find RawTowerGeomContainer node 'TOWERGEOM_CEMC'" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_ihcal_tower_container = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALIN");
  if (!m_ihcal_tower_container)
  {
    std::cerr << Name() << ": could not find TowerInfoContainer node 'TOWERINFO_CALIB_HCALIN'" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_geomIH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
  if (!m_geomIH)
  {
    std::cerr << Name() << ": could not find RawTowerGeomContainer node 'TOWERGEOM_HCALIN'" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_ohcal_tower_container = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALOUT");
  if (!m_ohcal_tower_container)
  {
    std::cerr << Name() << ": could not find TowerInfoContainer node 'TOWERINFO_CALIB_HCALOUT'" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_geomOH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALOUT");
  if (!m_geomOH)
  {
    std::cerr << Name() << ": could not find RawTowerGeomContainer node 'TOWERGEOM_HCALOUT'" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  if (m_do_subtracted_iso)
  {
    m_emc_sub1_tower_container = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_CEMC_RETOWER_SUB1");
    m_ihcal_sub1_tower_container = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALIN_SUB1");
    m_ohcal_sub1_tower_container = findNode::getClass<TowerInfoContainer>(topNode, "TOWERINFO_CALIB_HCALOUT_SUB1");

    if (!m_emc_sub1_tower_container || !m_ihcal_sub1_tower_container || !m_ohcal_sub1_tower_container)
    {
      std::cout << Name() << ": subtracted isolation enabled but one or more SUB1 tower nodes are missing; "
                << "iso_sub_* values will remain at " << m_subtracted_iso_defval << std::endl;
    }
  }

  if (m_do_topocluster_isolation)
  {
    m_topocluster_container = findNode::getClass<RawClusterContainer>(topNode, m_topocluster_node);
    if (!m_topocluster_container)
    {
      std::cout << Name() << ": topo-cluster isolation enabled but node '" << m_topocluster_node
                << "' is missing; iso_topo_* values will remain at " << m_topo_iso_defval << std::endl;
    }
  }

  CreateNodes(topNode);
  return Fun4AllReturnCodes::EVENT_OK;
}

void PhotonClusterBuilder::CreateNodes(PHCompositeNode* topNode)
{
  PHNodeIterator iter(topNode);
  PHCompositeNode* dstNode = dynamic_cast<PHCompositeNode*>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    throw std::runtime_error("PhotonClusterBuilder: DST node not found");
  }
  m_photon_container = findNode::getClass<RawClusterContainer>(dstNode, m_output_photon_node);
  if (!m_photon_container)
  {
    m_photon_container = new RawClusterContainer();
    auto* photonNode = new PHIODataNode<PHObject>(m_photon_container, m_output_photon_node, "PHObject");
    dstNode->addNode(photonNode);
  }
}

int PhotonClusterBuilder::process_event(PHCompositeNode* topNode)
{
  // tower positions (vertex) and energies change with the event
  m_layer_towers.clear();
  m_hcal_positions.clear();

  if (!m_rawclusters)
  {
    m_rawclusters = findNode::getClass<RawClusterContainer>(topNode, m_input_cluster_node);
    if (!m_rawclusters)
    {
      std::cerr << Name() << ": missing RawClusterContainer '" << m_input_cluster_node << "'" << std::endl;
      return Fun4AllReturnCodes::ABORTEVENT;
    }
  }

  // init with NaN
  m_vertex = std::numeric_limits<float>::quiet_NaN();
  // assume we need vertex for photon shower shape for now
  // in the future we need to change the vertex to MBD tracking combined
  MbdVertexMap* vertexmap = findNode::getClass<MbdVertexMap>(topNode, "MbdVertexMap");

  if (!vertexmap)
  {
    std::cout << "GlobalVertexMap node is missing" << std::endl;
    return Fun4AllReturnCodes::EVENT_OK;
  }
  if (vertexmap && !vertexmap->empty())
  {
    MbdVertex* vtx = vertexmap->begin()->second;
    if (vtx)
    {
      m_vertex = vtx->get_z();

      if (m_vertex != m_vertex)
      {
        return Fun4AllReturnCodes::EVENT_OK;
      }
    }
    else
    {
      return Fun4AllReturnCodes::EVENT_OK;
    }
  }
  else
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }

  // iterate over clusters via map to have access to keys if needed
  const auto& rcmap = m_rawclusters->getClustersMap();
  for (const auto& kv : rcmap)
  {
    RawCluster* rc = kv.second;
    if (!rc)
    {
      continue;
    }

    CLHEP::Hep3Vector vertex_vec(0, 0, m_vertex);



    float eta = RawClusterUtility::GetPseudorapidity(*rc, vertex_vec);
    float phi = RawClusterUtility::GetAzimuthAngle(*rc, vertex_vec);
    float E = rc->get_energy();
    float ET = E / std::cosh(eta);
    if (ET < m_min_cluster_et)
    {
      continue;
    }

    RawCluster* photon = new PhotonClusterv1(*rc);

    const bool shower_shapes_valid = calculate_shower_shapes(rc, photon, eta, phi);
    //this is defensive coding, if do bdt is set false the bdt object should be nullptr
    //and this method will simply pass
    if (m_do_bdt)
    {
      photon->set_shower_shape_parameter("bdt_score", -1.0F);
      if (shower_shapes_valid)
      {
        calculate_bdt_score(photon);
      }
    }

    m_photon_container->AddCluster(photon);
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

void PhotonClusterBuilder::calculate_bdt_score(RawCluster* photon)
{
  if (!m_bdt)
  {
    return;
  }

  std::vector<float> x;
  for (const auto& feature : m_bdt_feature_list)
  {
    x.push_back(resolve_bdt_feature(photon, feature, m_vertex));
    //check if the thing we pushed back is NaN
    if (std::isnan(x.back()))
    {
      std::cerr << "PhotonClusterBuilder - feature name: " << feature << " is NaN" << std::endl;
    }
  }

  float bdt_score = -1;  // default value

  bdt_score = m_bdt->Compute(x)[0];

  photon->set_shower_shape_parameter("bdt_score", bdt_score);
}

bool PhotonClusterBuilder::calculate_shower_shapes(RawCluster* rc, RawCluster* photon, float cluster_eta, float cluster_phi)
{
  if (m_do_topocluster_isolation)
  {
    photon->set_shower_shape_parameter("iso_topo_03", m_topo_iso_defval);
    photon->set_shower_shape_parameter("iso_topo_04", m_topo_iso_defval);
    photon->set_shower_shape_parameter("iso_topo_valid", 0.0F);
  }

  std::vector<float> showershape = rc->get_shower_shapes(m_shape_min_tower_E);
  if (showershape.empty())
  {
    return false;
  }

  std::pair<int, int> leadtowerindex = rc->get_lead_tower();
  int lead_ieta = leadtowerindex.first;
  int lead_iphi = leadtowerindex.second;

  float avg_eta = showershape[4] + 0.5F;
  float avg_phi = showershape[5] + 0.5F;


  int maxieta = std::floor(avg_eta);
  int maxiphi = std::floor(avg_phi);

  //if (maxieta < 3 || maxieta > 92)
  //{
  //  return;
  //}

  // for detamax, dphimax, nsaturated
  int detamax = 0;
  int dphimax = 0;
  int nsaturated = 0;
  float clusteravgtime = 0;
  float cluster_total_e = 0;
  const RawCluster::TowerMap& tower_map = rc->get_towermap();
  std::set<unsigned int> towers_in_cluster;
  for (auto tower_iter : tower_map)
  {
    RawTowerDefs::keytype tower_key = tower_iter.first;
    int ieta = RawTowerDefs::decode_index1(tower_key);
    int iphi = RawTowerDefs::decode_index2(tower_key);


    unsigned int towerinfokey = TowerInfoDefs::encode_emcal(ieta, iphi);
    towers_in_cluster.insert(towerinfokey);
    TowerInfo* towerinfo = m_emc_tower_container->get_tower_at_key(towerinfokey);
    if (towerinfo)
    {
      clusteravgtime += towerinfo->get_time() * towerinfo->get_energy();
      cluster_total_e += towerinfo->get_energy();
      if (towerinfo->get_isSaturated())
      {
        nsaturated++;
      }
    }

    int totalphibins = 256;
    auto dphiwrap = [totalphibins](int towerphi, int maxiphi_arg)
    {
      int idphi = towerphi - maxiphi_arg;
      if (idphi > totalphibins / 2)
      {
        idphi -= totalphibins;
      }
      if (idphi < -totalphibins / 2)
      {
        idphi += totalphibins;
      }
      return idphi;
    };

    int deta = ieta - lead_ieta;
    int dphi_val = dphiwrap(iphi, lead_iphi);

    detamax = std::max(std::abs(deta), detamax);
    dphimax = std::max(std::abs(dphi_val), dphimax);
  }

  if (cluster_total_e > 0)
  {
    clusteravgtime /= cluster_total_e;
  }
  else
  {
    std::cout << "cluster_total_e is 0(this should not happen!!!), setting clusteravgtime to NaN" << std::endl;
    clusteravgtime = std::numeric_limits<float>::quiet_NaN();
  }

  float E77[7][7] = {{0.0F}};
  int E77_ownership[7][7] = {{0}};

  for (int ieta = maxieta - 3; ieta < maxieta + 4; ieta++)
  {
    for (int iphi = maxiphi - 3; iphi < maxiphi + 4; iphi++)
    {
      //this is defensive coding, if ieta is out of range, set the energy to 0
      //even without this, the requirement for towerinfo object will take care of it
      if (ieta < 0 || ieta > 95)
      {
        E77[ieta - maxieta + 3][iphi - maxiphi + 3] = 0.0F;
        E77_ownership[ieta - maxieta + 3][iphi - maxiphi + 3] = 0;
        continue;
      }

      int temp_ieta = ieta;
      int temp_iphi = iphi;
      shift_tower_index(temp_ieta, temp_iphi, 96, 256);
      if (temp_ieta < 0)
      {
        continue;
      }

      unsigned int towerinfokey = TowerInfoDefs::encode_emcal(temp_ieta, temp_iphi);

      if (towers_in_cluster.contains(towerinfokey))
      {
        E77_ownership[ieta - maxieta + 3][iphi - maxiphi + 3] = 1;
      }

      TowerInfo* towerinfo = m_emc_tower_container->get_tower_at_key(towerinfokey);
      if (towerinfo && towerinfo->get_isGood())
      {
        float energy = towerinfo->get_energy();
        if (energy > m_shape_min_tower_E)
        {
          E77[ieta - maxieta + 3][iphi - maxiphi + 3] = energy;
        }
      }
    }
  }

  float e11 = E77[3][3];
  float e33 = 0;
  float e55 = 0;
  float e77 = 0;
  float e13 = 0;
  float e15 = 0;
  float e17 = 0;
  float e31 = 0;
  float e51 = 0;
  float e71 = 0;
  float e35 = 0;
  float e37 = 0;
  float e53 = 0;
  float e73 = 0;
  float e57 = 0;
  float e75 = 0;
  float weta = 0;
  float wphi = 0;
  float weta_cog = 0;
  float wphi_cog = 0;
  float weta_cogx = 0;
  float wphi_cogx = 0;
  float Eetaphi = 0;
  float shift_eta = avg_eta - std::floor(avg_eta) - 0.5;
  float shift_phi = avg_phi - std::floor(avg_phi) - 0.5;
  float cog_eta = 3 + shift_eta;
  float cog_phi = 3 + shift_phi;

  float w32 = 0;
  float e32 = 0;
  float w52 = 0;
  float e52 = 0;
  float w72 = 0;
  float e72 = 0;
  float detacog = std::abs(maxieta - avg_eta);
  float dphicog = std::abs(maxiphi - avg_phi);
  float drad = std::sqrt(dphicog * dphicog + detacog * detacog);


  int signphi = (avg_phi - std::floor(avg_phi)) > 0.5 ? 1 : -1;

  for (int i = 0; i < 7; i++)
  {
    for (int j = 0; j < 7; j++)
    {
      int di = std::abs(i - 3);
      int dj = std::abs(j - 3);
      float di_float = i - cog_eta;
      float dj_float = j - cog_phi;

      if (E77_ownership[i][j] == 1)
      {
        weta += E77[i][j] * di * di;
        wphi += E77[i][j] * dj * dj;
        weta_cog += E77[i][j] * di_float * di_float;
        wphi_cog += E77[i][j] * dj_float * dj_float;
        Eetaphi += E77[i][j];
        if (i != 3 || j != 3)
        {
          weta_cogx += E77[i][j] * di_float * di_float;
          wphi_cogx += E77[i][j] * dj_float * dj_float;
        }
      }

      e77 += E77[i][j];
      if (di <= 1 && (dj == 0 || j == (3 + signphi)))
      {
        w32 += E77[i][j] * (i - 3) * (i - 3);
        e32 += E77[i][j];
      }
      if (di <= 2 && (dj == 0 || j == (3 + signphi)))
      {
        w52 += E77[i][j] * (i - 3) * (i - 3);
        e52 += E77[i][j];
      }
      if (di <= 3 && (dj == 0 || j == (3 + signphi)))
      {
        w72 += E77[i][j] * (i - 3) * (i - 3);
        e72 += E77[i][j];
      }

      if (di <= 0 && dj <= 1)
      {
        e13 += E77[i][j];
      }
      if (di <= 0 && dj <= 2)
      {
        e15 += E77[i][j];
      }
      if (di <= 0 && dj <= 3)
      {
        e17 += E77[i][j];
      }
      if (di <= 1 && dj <= 0)
      {
        e31 += E77[i][j];
      }
      if (di <= 2 && dj <= 0)
      {
        e51 += E77[i][j];
      }
      if (di <= 3 && dj <= 0)
      {
        e71 += E77[i][j];
      }
      if (di <= 1 && dj <= 1)
      {
        e33 += E77[i][j];
      }
      if (di <= 1 && dj <= 2)
      {
        e35 += E77[i][j];
      }
      if (di <= 1 && dj <= 3)
      {
        e37 += E77[i][j];
      }
      if (di <= 2 && dj <= 1)
      {
        e53 += E77[i][j];
      }
      if (di <= 3 && dj <= 1)
      {
        e73 += E77[i][j];
      }
      if (di <= 2 && dj <= 2)
      {
        e55 += E77[i][j];
      }
      if (di <= 2 && dj <= 3)
      {
        e57 += E77[i][j];
      }
      if (di <= 3 && dj <= 2)
      {
        e75 += E77[i][j];
      }
    }
  }

  if (Eetaphi > 0)
  {
    weta /= Eetaphi;
    wphi /= Eetaphi;
    weta_cog /= Eetaphi;
    wphi_cog /= Eetaphi;
    weta_cogx /= Eetaphi;
    wphi_cogx /= Eetaphi;
  }
  if (e32 > 0)
  {
    w32 /= e32;
  }
  if (e52 > 0)
  {
    w52 /= e52;
  }
  if (e72 > 0)
  {
    w72 /= e72;
  }

  photon->set_shower_shape_parameter("et1", showershape[0]);
  photon->set_shower_shape_parameter("et2", showershape[1]);
  photon->set_shower_shape_parameter("et3", showershape[2]);
  photon->set_shower_shape_parameter("et4", showershape[3]);
  photon->set_shower_shape_parameter("e11", e11);
  photon->set_shower_shape_parameter("e22", showershape[8] + showershape[9] + showershape[10] + showershape[11]);
  photon->set_shower_shape_parameter("e33", e33);
  photon->set_shower_shape_parameter("e55", e55);
  photon->set_shower_shape_parameter("e77", e77);
  photon->set_shower_shape_parameter("e13", e13);
  photon->set_shower_shape_parameter("e15", e15);
  photon->set_shower_shape_parameter("e17", e17);
  photon->set_shower_shape_parameter("e31", e31);
  photon->set_shower_shape_parameter("e51", e51);
  photon->set_shower_shape_parameter("e71", e71);
  photon->set_shower_shape_parameter("e35", e35);
  photon->set_shower_shape_parameter("e37", e37);
  photon->set_shower_shape_parameter("e53", e53);
  photon->set_shower_shape_parameter("e73", e73);
  photon->set_shower_shape_parameter("e57", e57);
  photon->set_shower_shape_parameter("e75", e75);
  photon->set_shower_shape_parameter("weta", weta);
  photon->set_shower_shape_parameter("wphi", wphi);
  photon->set_shower_shape_parameter("weta_cog", weta_cog);
  photon->set_shower_shape_parameter("wphi_cog", wphi_cog);
  photon->set_shower_shape_parameter("weta_cogx", weta_cogx);
  photon->set_shower_shape_parameter("wphi_cogx", wphi_cogx);
  photon->set_shower_shape_parameter("detamax", detamax);
  photon->set_shower_shape_parameter("dphimax", dphimax);
  photon->set_shower_shape_parameter("nsaturated", nsaturated);
  photon->set_shower_shape_parameter("e32", e32);
  photon->set_shower_shape_parameter("e52", e52);
  photon->set_shower_shape_parameter("e72", e72);
  photon->set_shower_shape_parameter("w32", w32);
  photon->set_shower_shape_parameter("w52", w52);
  photon->set_shower_shape_parameter("w72", w72);
  photon->set_shower_shape_parameter("cluster_eta", cluster_eta);
  photon->set_shower_shape_parameter("cluster_phi", cluster_phi);
  photon->set_shower_shape_parameter("cluster_ietacent", showershape[4]);
  photon->set_shower_shape_parameter("cluster_iphicent", showershape[5]);
  photon->set_shower_shape_parameter("mean_time", clusteravgtime);
  photon->set_shower_shape_parameter("detacog", detacog);
  photon->set_shower_shape_parameter("dphicog", dphicog);
  photon->set_shower_shape_parameter("drad", drad);

  // HCAL info
  std::vector<int> ihcal_tower = find_closest_hcal_tower(cluster_eta, cluster_phi, m_geomIH, m_ihcal_tower_container, 0.0, true);
  std::vector<int> ohcal_tower = find_closest_hcal_tower(cluster_eta, cluster_phi, m_geomOH, m_ohcal_tower_container, 0.0, false);

  float ihcal_et = 0;
  float ohcal_et = 0;
  float ihcal_et22 = 0;
  float ohcal_et22 = 0;
  float ihcal_et33 = 0;
  float ohcal_et33 = 0;

  int ihcal_ieta = ihcal_tower[0];
  int ihcal_iphi = ihcal_tower[1];
  float ihcalEt33[3][3] = {{0.0F}};

  int ohcal_ieta = ohcal_tower[0];
  int ohcal_iphi = ohcal_tower[1];
  float ohcalEt33[3][3] = {{0.0F}};

  for (int ieta_h = ihcal_ieta - 1; ieta_h <= ihcal_ieta + 1; ieta_h++)
  {
    for (int iphi_h = ihcal_iphi - 1; iphi_h <= ihcal_iphi + 1; iphi_h++)
    {
      int temp_ieta = ieta_h;
      int temp_iphi = iphi_h;
      shift_tower_index(temp_ieta, temp_iphi, 24, 64);
      if (temp_ieta < 0)
      {
        continue;
      }

      unsigned int towerinfokey = TowerInfoDefs::encode_hcal(temp_ieta, temp_iphi);
      TowerInfo* towerinfo = m_ihcal_tower_container->get_tower_at_key(towerinfokey);
      if (towerinfo && towerinfo->get_isGood())
      {
        const RawTowerDefs::keytype key = RawTowerDefs::encode_towerid(RawTowerDefs::CalorimeterId::HCALIN, temp_ieta, temp_iphi);
        RawTowerGeom* tower_geom = m_geomIH->get_tower_geometry(key);
        if (tower_geom)
        {
          float energy = towerinfo->get_energy();
          float eta = getTowerEta(tower_geom, 0, 0, 0);
          float sintheta = 1.0 / std::cosh(eta);
          float Et = energy * sintheta;
          ihcalEt33[ieta_h - ihcal_ieta + 1][iphi_h - ihcal_iphi + 1] = Et;
        }
      }
    }
  }

  for (int ieta_h = ohcal_ieta - 1; ieta_h <= ohcal_ieta + 1; ieta_h++)
  {
    for (int iphi_h = ohcal_iphi - 1; iphi_h <= ohcal_iphi + 1; iphi_h++)
    {
      int temp_ieta = ieta_h;
      int temp_iphi = iphi_h;
      shift_tower_index(temp_ieta, temp_iphi, 24, 64);
      if (temp_ieta < 0)
      {
        continue;
      }

      unsigned int towerinfokey = TowerInfoDefs::encode_hcal(temp_ieta, temp_iphi);
      TowerInfo* towerinfo = m_ohcal_tower_container->get_tower_at_key(towerinfokey);
      if (towerinfo && towerinfo->get_isGood())
      {
        const RawTowerDefs::keytype key = RawTowerDefs::encode_towerid(RawTowerDefs::CalorimeterId::HCALOUT, temp_ieta, temp_iphi);
        RawTowerGeom* tower_geom = m_geomOH->get_tower_geometry(key);
        if (tower_geom)
        {
          float energy = towerinfo->get_energy();
          float eta = getTowerEta(tower_geom, 0, 0, 0);
          float sintheta = 1.0 / std::cosh(eta);
          float Et = energy * sintheta;
          ohcalEt33[ieta_h - ohcal_ieta + 1][iphi_h - ohcal_iphi + 1] = Et;
        }
      }
    }
  }

  ihcal_et = ihcalEt33[1][1];
  ohcal_et = ohcalEt33[1][1];

  for (int i = 0; i < 3; i++)
  {
    for (int j = 0; j < 3; j++)
    {
      ihcal_et33 += ihcalEt33[i][j];
      ohcal_et33 += ohcalEt33[i][j];
      if (i == 1 || j == 1 + ihcal_tower[2])
      {
        if (j == 1 || i == 1 + ihcal_tower[3])
        {
          ihcal_et22 += ihcalEt33[i][j];
        }
      }
      if (i == 1 || j == 1 + ohcal_tower[2])
      {
        if (j == 1 || i == 1 + ohcal_tower[3])
        {
          ohcal_et22 += ohcalEt33[i][j];
        }
      }
    }
  }

  photon->set_shower_shape_parameter("ihcal_et", ihcal_et);
  photon->set_shower_shape_parameter("ohcal_et", ohcal_et);
  photon->set_shower_shape_parameter("ihcal_et22", ihcal_et22);
  photon->set_shower_shape_parameter("ohcal_et22", ohcal_et22);
  photon->set_shower_shape_parameter("ihcal_et33", ihcal_et33);
  photon->set_shower_shape_parameter("ohcal_et33", ohcal_et33);
  photon->set_shower_shape_parameter("ihcal_ieta", ihcal_ieta);
  photon->set_shower_shape_parameter("ihcal_iphi", ihcal_iphi);
  photon->set_shower_shape_parameter("ohcal_ieta", ohcal_ieta);
  photon->set_shower_shape_parameter("ohcal_iphi", ohcal_iphi);

  float E = photon->get_energy();
  float ET = E / std::cosh(cluster_eta);
  photon->set_shower_shape_parameter("cluster_pt", ET);

  auto compute_layer_iso = [&](RawTowerDefs::CalorimeterId calo_id, float radius)
  {
    TowerInfoContainer* container = nullptr;
    RawTowerGeomContainer* geom = nullptr;
    if (calo_id == RawTowerDefs::CalorimeterId::CEMC)
    {
      container = m_emc_tower_container;
      geom = m_geomEM;
    }
    else if (calo_id == RawTowerDefs::CalorimeterId::HCALIN)
    {
      container = m_ihcal_tower_container;
      geom = m_geomIH;
    }
    else
    {
      container = m_ohcal_tower_container;
      geom = m_geomOH;
    }
    return calculate_layer_et(cluster_eta, cluster_phi, radius, container, geom, calo_id, m_vertex);
  };

  const float emcal_et_04 = compute_layer_iso(RawTowerDefs::CalorimeterId::CEMC, 0.4);
  const float ihcal_et_04 = compute_layer_iso(RawTowerDefs::CalorimeterId::HCALIN, 0.4);
  const float ohcal_et_04 = compute_layer_iso(RawTowerDefs::CalorimeterId::HCALOUT, 0.4);

  const float emcal_et_03 = compute_layer_iso(RawTowerDefs::CalorimeterId::CEMC, 0.3);
  const float ihcal_et_03 = compute_layer_iso(RawTowerDefs::CalorimeterId::HCALIN, 0.3);
  const float ohcal_et_03 = compute_layer_iso(RawTowerDefs::CalorimeterId::HCALOUT, 0.3);

  const float emcal_et_02 = compute_layer_iso(RawTowerDefs::CalorimeterId::CEMC, 0.2);
  const float emcal_et_01 = compute_layer_iso(RawTowerDefs::CalorimeterId::CEMC, 0.1);
  const float emcal_et_005 = compute_layer_iso(RawTowerDefs::CalorimeterId::CEMC, 0.05);

  photon->set_shower_shape_parameter("iso_04_emcal", emcal_et_04 - ET);
  photon->set_shower_shape_parameter("iso_04_hcalin", ihcal_et_04);
  photon->set_shower_shape_parameter("iso_04_hcalout", ohcal_et_04);

  photon->set_shower_shape_parameter("iso_03_emcal", emcal_et_03 - ET);
  photon->set_shower_shape_parameter("iso_03_hcalin", ihcal_et_03);
  photon->set_shower_shape_parameter("iso_03_hcalout", ohcal_et_03);
  photon->set_shower_shape_parameter("iso_02_emcal", emcal_et_02 - ET);
  photon->set_shower_shape_parameter("iso_01_emcal", emcal_et_01 - ET);
  photon->set_shower_shape_parameter("iso_005_emcal", emcal_et_005 - ET);

  photon->set_shower_shape_parameter("iso_sub_04_emcal", m_subtracted_iso_defval);
  photon->set_shower_shape_parameter("iso_sub_04_hcalin", m_subtracted_iso_defval);
  photon->set_shower_shape_parameter("iso_sub_04_hcalout", m_subtracted_iso_defval);
  photon->set_shower_shape_parameter("iso_sub_03_emcal", m_subtracted_iso_defval);
  photon->set_shower_shape_parameter("iso_sub_03_hcalin", m_subtracted_iso_defval);
  photon->set_shower_shape_parameter("iso_sub_03_hcalout", m_subtracted_iso_defval);
  photon->set_shower_shape_parameter("iso_sub_02_emcal", m_subtracted_iso_defval);
  photon->set_shower_shape_parameter("iso_sub_01_emcal", m_subtracted_iso_defval);
  photon->set_shower_shape_parameter("iso_sub_005_emcal", m_subtracted_iso_defval);

  if (m_do_subtracted_iso && m_emc_sub1_tower_container && m_ihcal_sub1_tower_container && m_ohcal_sub1_tower_container)
  {
    const float sub_emcal_et_04 = calculate_layer_et(cluster_eta, cluster_phi, 0.4, m_emc_sub1_tower_container, m_geomIH, RawTowerDefs::CalorimeterId::HCALIN, m_vertex);
    const float sub_ihcal_et_04 = calculate_layer_et(cluster_eta, cluster_phi, 0.4, m_ihcal_sub1_tower_container, m_geomIH, RawTowerDefs::CalorimeterId::HCALIN, m_vertex);
    const float sub_ohcal_et_04 = calculate_layer_et(cluster_eta, cluster_phi, 0.4, m_ohcal_sub1_tower_container, m_geomOH, RawTowerDefs::CalorimeterId::HCALOUT, m_vertex);

    const float sub_emcal_et_03 = calculate_layer_et(cluster_eta, cluster_phi, 0.3, m_emc_sub1_tower_container, m_geomIH, RawTowerDefs::CalorimeterId::HCALIN, m_vertex);
    const float sub_ihcal_et_03 = calculate_layer_et(cluster_eta, cluster_phi, 0.3, m_ihcal_sub1_tower_container, m_geomIH, RawTowerDefs::CalorimeterId::HCALIN, m_vertex);
    const float sub_ohcal_et_03 = calculate_layer_et(cluster_eta, cluster_phi, 0.3, m_ohcal_sub1_tower_container, m_geomOH, RawTowerDefs::CalorimeterId::HCALOUT, m_vertex);

    const float sub_emcal_et_02 = calculate_layer_et(cluster_eta, cluster_phi, 0.2, m_emc_sub1_tower_container, m_geomIH, RawTowerDefs::CalorimeterId::HCALIN, m_vertex);
    const float sub_emcal_et_01 = calculate_layer_et(cluster_eta, cluster_phi, 0.1, m_emc_sub1_tower_container, m_geomIH, RawTowerDefs::CalorimeterId::HCALIN, m_vertex);
    const float sub_emcal_et_005 = calculate_layer_et(cluster_eta, cluster_phi, 0.05, m_emc_sub1_tower_container, m_geomIH, RawTowerDefs::CalorimeterId::HCALIN, m_vertex);

    photon->set_shower_shape_parameter("iso_sub_04_emcal", sub_emcal_et_04 - ET);
    photon->set_shower_shape_parameter("iso_sub_04_hcalin", sub_ihcal_et_04);
    photon->set_shower_shape_parameter("iso_sub_04_hcalout", sub_ohcal_et_04);
    photon->set_shower_shape_parameter("iso_sub_03_emcal", sub_emcal_et_03 - ET);
    photon->set_shower_shape_parameter("iso_sub_03_hcalin", sub_ihcal_et_03);
    photon->set_shower_shape_parameter("iso_sub_03_hcalout", sub_ohcal_et_03);
    photon->set_shower_shape_parameter("iso_sub_02_emcal", sub_emcal_et_02 - ET);
    photon->set_shower_shape_parameter("iso_sub_01_emcal", sub_emcal_et_01 - ET);
    photon->set_shower_shape_parameter("iso_sub_005_emcal", sub_emcal_et_005 - ET);
  }

  if (m_do_topocluster_isolation)
  {
    if (m_topocluster_container && maxieta >= 0 && maxieta < 96)
    {
      const int cog_iphi = (maxiphi % 256 + 256) % 256;
      const auto cog_key = RawTowerDefs::encode_towerid(RawTowerDefs::CalorimeterId::CEMC, maxieta, cog_iphi);
      RawTowerGeom* cog_tower = m_geomEM->get_tower_geometry(cog_key);
      if (cog_tower)
      {
        const float iso_axis_eta = getTowerEta(cog_tower, 0, 0, m_vertex);
        const float iso_axis_phi = cog_tower->get_phi();
        if (std::isfinite(iso_axis_eta) && std::isfinite(iso_axis_phi))
        {
          float iso03 = m_topo_iso_defval;
          float iso04 = m_topo_iso_defval;
          if (calculate_topocluster_iso(iso_axis_eta, iso_axis_phi, ET, iso03, iso04))
          {
            photon->set_shower_shape_parameter("iso_topo_03", iso03);
            photon->set_shower_shape_parameter("iso_topo_04", iso04);
            photon->set_shower_shape_parameter("iso_topo_valid", 1.0F);
          }
        }
      }
    }
  }
  return true;
}

double PhotonClusterBuilder::getTowerEta(RawTowerGeom* tower_geom, double vx, double vy, double vz)
{
  if (!tower_geom)
  {
    return -9999;
  }
  if (vx == 0 && vy == 0 && vz == 0)
  {
    return tower_geom->get_eta();
  }

  double radius = sqrt((tower_geom->get_center_x() - vx) * (tower_geom->get_center_x() - vx) + (tower_geom->get_center_y() - vy) * (tower_geom->get_center_y() - vy));
  double theta = atan2(radius, tower_geom->get_center_z() - vz);
  return -log(tan(theta / 2.));
}

std::vector<int> PhotonClusterBuilder::find_closest_hcal_tower(float eta, float phi, RawTowerGeomContainer* geom, TowerInfoContainer* towerContainer, float vertex_z, bool isihcal)
{
  int matchedieta = -1;
  int matchediphi = -1;
  double matchedeta = -999;
  double matchedphi = -999;

  if (!geom || !towerContainer)
  {
    return {-1, -1, 0, 0};
  }

  const auto [it, is_new] = m_hcal_positions.try_emplace(towerContainer);
  auto& positions = it->second;
  if (is_new)
  {
    const unsigned int ntowers = towerContainer->size();
    for (unsigned int channel = 0; channel < ntowers; channel++)
    {
      if (!towerContainer->get_tower_at_channel(channel))
      {
        continue;
      }
      unsigned int towerkey = towerContainer->encode_key(channel);
      int ieta = towerContainer->getTowerEtaBin(towerkey);
      int iphi = towerContainer->getTowerPhiBin(towerkey);
      RawTowerGeom* tower_geom = geom->get_tower_geometry(RawTowerDefs::encode_towerid(isihcal ? RawTowerDefs::CalorimeterId::HCALIN : RawTowerDefs::CalorimeterId::HCALOUT, ieta, iphi));
      if (!tower_geom)
      {
        continue;
      }
      positions.push_back({getTowerEta(tower_geom, 0, 0, vertex_z), tower_geom->get_phi(), ieta, iphi});
    }
  }

  float minR = 999;
  for (const auto& tower : positions)
  {
    double dR_val = deltaR(eta, phi, tower.eta, tower.phi);
    if (dR_val < minR)
    {
      minR = dR_val;
      matchedieta = tower.ieta;
      matchediphi = tower.iphi;
      matchedeta = tower.eta;
      matchedphi = tower.phi;
    }
  }

  float deta = eta - matchedeta;
  float dphi_val = phi - matchedphi;
  if (dphi_val > M_PI)
  {
    dphi_val -= 2 * M_PI;
  }
  if (dphi_val < -M_PI)
  {
    dphi_val += 2 * M_PI;
  }

  int dphisign = (dphi_val > 0) ? 1 : -1;
  int detasign = (deta > 0) ? 1 : -1;

  return {matchedieta, matchediphi, detasign, dphisign};
}

float PhotonClusterBuilder::calculate_layer_et(float seed_eta, float seed_phi, float radius, TowerInfoContainer* towerContainer, RawTowerGeomContainer* geomContainer, RawTowerDefs::CalorimeterId calo_id, float vertex_z)
{
  if (!towerContainer || !geomContainer)
  {
    return std::numeric_limits<float>::quiet_NaN();
  }

  float layer_et = 0.0;
  for (const auto& tower : get_layer_towers(towerContainer, geomContainer, calo_id, vertex_z))
  {
    // deltaR cannot be smaller than the eta difference
    if (std::abs(seed_eta - tower.eta) > radius + 1e-6 || deltaR(seed_eta, seed_phi, tower.eta, tower.phi) >= radius)
    {
      continue;
    }
    layer_et += tower.et;
  }

  return layer_et;
}

// Good towers above threshold of one layer, with their position seen from the vertex. Filled once per event, used for all clusters and cones.
const std::vector<PhotonClusterBuilder::LayerTower>& PhotonClusterBuilder::get_layer_towers(TowerInfoContainer* towerContainer, RawTowerGeomContainer* geomContainer, RawTowerDefs::CalorimeterId calo_id, float vertex_z)
{
  const auto [it, is_new] = m_layer_towers.try_emplace(towerContainer);
  auto& towers = it->second;
  if (!is_new)
  {
    return towers;
  }

  const unsigned int ntowers = towerContainer->size();
  for (unsigned int channel = 0; channel < ntowers; ++channel)
  {
    TowerInfo* tower = towerContainer->get_tower_at_channel(channel);
    if (!tower || !tower->get_isGood())
    {
      continue;
    }
    const float energy = tower->get_energy();
    if (energy <= m_shape_min_tower_E)
    {
      continue;
    }

    unsigned int towerkey = towerContainer->encode_key(channel);
    int ieta = towerContainer->getTowerEtaBin(towerkey);
    int iphi = towerContainer->getTowerPhiBin(towerkey);
    RawTowerGeom* tower_geom = geomContainer->get_tower_geometry(RawTowerDefs::encode_towerid(calo_id, ieta, iphi));
    if (!tower_geom)
    {
      continue;
    }

    const double tower_eta = getTowerEta(tower_geom, 0, 0, vertex_z);
    const float et = energy / std::cosh(tower_eta);
    towers.push_back({tower_eta, tower_geom->get_phi(), et});
  }
  return towers;
}

bool PhotonClusterBuilder::calculate_topocluster_iso(float eta, float phi, float candidate_et, float& iso03, float& iso04)
{
  if (!m_topocluster_container || !std::isfinite(eta) || !std::isfinite(phi) || !std::isfinite(candidate_et) || !std::isfinite(m_vertex))
  {
    return false;
  }

  float sum03 = 0.0F;
  float sum04 = 0.0F;
  const CLHEP::Hep3Vector vertex(0, 0, m_vertex);
  const auto range = m_topocluster_container->getClusters();
  for (auto it = range.first; it != range.second; ++it)
  {
    const RawCluster* topo = it->second;
    if (!topo || !topo->isValid())
    {
      return false;
    }

    const float topo_eta = RawClusterUtility::GetPseudorapidity(*topo, vertex);
    const float topo_phi = RawClusterUtility::GetAzimuthAngle(*topo, vertex);
    const float topo_energy = topo->get_energy();
    const float topo_cosh_eta = std::cosh(topo_eta);
    if (!std::isfinite(topo_eta) || !std::isfinite(topo_phi) || !std::isfinite(topo_energy) || !std::isfinite(topo_cosh_eta) || topo_cosh_eta <= 0.0F)
    {
      return false;
    }
    const float topo_et = topo_energy / topo_cosh_eta;  // signed, as in PPG12
    const float dr = deltaR(eta, phi, topo_eta, topo_phi);
    if (!std::isfinite(topo_et) || !std::isfinite(dr))
    {
      return false;
    }
    if (dr < 0.4F)
    {
      sum04 += topo_et;
      if (dr < 0.3F)
      {
        sum03 += topo_et;
      }
      if (!std::isfinite(sum03) || !std::isfinite(sum04))
      {
        return false;
      }
    }
  }

  sum03 -= candidate_et;
  sum04 -= candidate_et;
  if (!std::isfinite(sum03) || !std::isfinite(sum04))
  {
    return false;
  }

  iso03 = sum03;
  iso04 = sum04;
  return true;
}

float PhotonClusterBuilder::resolve_bdt_feature(const RawCluster* photon,
                                                const std::string& feature,
                                                float vertex_z)
{
  if (!photon)
  {
    return std::numeric_limits<float>::quiet_NaN();
  }

  // Exact stored keys are authoritative. In particular, lower-case
  // cluster_* kinematics must not be rewritten before this lookup.
  const auto& shower_shapes = photon->get_all_shower_shapes();
  const auto exact = shower_shapes.find(feature);
  if (exact != shower_shapes.end())
  {
    return exact->second;
  }

  if (feature == "vertex_z" || feature == "vertexz")
  {
    return vertex_z;
  }
  if (feature == "ET" || feature == "cluster_Et" || feature == "cluster_et")
  {
    const float eta = photon->get_shower_shape_parameter("cluster_eta");
    const float et = photon->get_energy() / std::cosh(eta);
    return std::isfinite(et) ? et : std::numeric_limits<float>::quiet_NaN();
  }
  if (feature == "cluster_Eta")
  {
    return photon->get_shower_shape_parameter("cluster_eta");
  }
  if (feature == "cluster_Phi")
  {
    return photon->get_shower_shape_parameter("cluster_phi");
  }

  const std::string delim = "_over_";
  const auto pos = feature.find(delim);
  if (pos != std::string::npos)
  {
    const std::string numerator_name = feature.substr(0, pos);
    const std::string denominator_name = feature.substr(pos + delim.size());
    const float numerator = resolve_bdt_feature(photon, numerator_name, vertex_z);
    const float denominator = resolve_bdt_feature(photon, denominator_name, vertex_z);
    return (denominator > 0) ? (numerator / denominator) : 0.0F;
  }

  if (feature.rfind("cluster_", 0) == 0)
  {
    return photon->get_shower_shape_parameter(feature.substr(8));
  }

  return photon->get_shower_shape_parameter(feature);
}

double PhotonClusterBuilder::deltaR(double eta1, double phi1, double eta2, double phi2)
{
  double dphi = phi1 - phi2;
  while (dphi > M_PI)
  {
    dphi -= 2 * M_PI;
  }
  while (dphi <= -M_PI)
  {
    dphi += 2 * M_PI;
  }
  return sqrt(pow(eta1 - eta2, 2) + pow(dphi, 2));
}
