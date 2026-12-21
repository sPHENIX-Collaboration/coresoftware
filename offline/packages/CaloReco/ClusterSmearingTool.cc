#include "ClusterSmearingTool.h"

#include <calobase/RawCluster.h>
#include <calobase/RawClusterContainer.h>

#include <cdbobjects/CDBTTree.h>  // for CDBTTree

#include <ffamodules/CDBInterface.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/SubsysReco.h>  // for SubsysReco

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>    // for PHIODataNode
#include <phool/PHNode.h>          // for PHNode
#include <phool/PHNodeIterator.h>  // for PHNodeIterator
#include <phool/PHObject.h>        // for PHObject
#include <phool/PHRandomSeed.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <gsl/gsl_randist.h>

#include <TSystem.h>

#include <algorithm>  // for max, any_of
#include <cmath>
#include <exception>  // for exception
#include <iostream>   // for operator<<, basic_ostream
#include <limits>
#include <numbers>
#include <stdexcept>  // for runtime_error

//____________________________________________________________________________..
ClusterSmearingTool::ClusterSmearingTool(const std::string &name)
  : SubsysReco(name)
{
  if (Verbosity() > 0)
  {
    std::cout << "ClusterSmearingTool::ClusterSmearingTool(const std::string &name) Calling ctor" << std::endl;
  }
}

void ClusterSmearingTool::add_variation(const std::string &name, const std::string &nodeName)
{
  if (std::any_of(m_variations.begin(), m_variations.end(), [&name](const Variation &v)
                  { return v.name == name; }))
  {
    std::cout << Name() << "::add_variation: variation " << name << " exists already, ignored" << std::endl;
    return;
  }
  Variation var;
  var.name = name;
  var.nodeName = nodeName;  // empty: <input node>_<name>, set in CreateNodeTree
  m_variations.push_back(var);
}

void ClusterSmearingTool::add_systematicVariations()
{
  for (const char *name : {"resUp", "resDown", "scaleUp", "scaleDown"})
  {
    add_variation(name);
  }
}

//____________________________________________________________________________..
int ClusterSmearingTool::InitRun(PHCompositeNode *topNode)
{
  if (!m_overrideSeed)
  {
    m_seed = PHRandomSeed();
  }
  m_rng.reset(gsl_rng_alloc(gsl_rng_mt19937));
  gsl_rng_set(m_rng.get(), m_seed);

  try
  {
    LoadCalib();
    CreateNodeTree(topNode);
  }
  catch (std::exception &e)
  {
    std::cout << e.what() << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  if (Verbosity() > 0)
  {
    std::cout << Name() << "::InitRun: seed " << m_seed
              << ", input node " << m_inputNodeName
              << ", output node " << (m_writeNewNode ? m_outputNodeName : m_inputNodeName + " (in place)");
    for (const auto &var : m_variations)
    {
      std::cout << ", " << var.name << " -> " << var.nodeName;
    }
    std::cout << std::endl;
  }
  if (Verbosity() > 3)
  {
    topNode->print();
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

ClusterSmearingTool::SmearParameters ClusterSmearingTool::ReadParameters(CDBTTree &cdbttree, const std::string &suffix, const SmearParameters &fallback)
{
  // a missing field reads as NaN and is taken from the fallback
  auto get = [&cdbttree, &suffix](const std::string &field, float def)
  {
    const float val = cdbttree.GetSingleFloatValue(field + suffix);
    return std::isfinite(val) ? val : def;
  };
  SmearParameters pars;
  pars.A = get("smearE_A", fallback.A);
  pars.B = get("smearE_B", fallback.B);
  pars.C = get("smearE_C", fallback.C);
  pars.D = get("smearPos_D", fallback.D);
  pars.F = get("smearPos_F", fallback.F);
  pars.scale = get("scale", fallback.scale);
  return pars;
}

void ClusterSmearingTool::PrintParameters(const std::string &label, const SmearParameters &pars)
{
  std::cout << "ClusterSmearingTool::InitRun: " << label << ": sigma_E/E = " << pars.A << "/E (+) " << pars.B << "/sqrt(E) (+) " << pars.C
            << ", sigma_pos = " << pars.D << "/sqrt(E) (+) " << pars.F << ", scale " << pars.scale << std::endl;
}

void ClusterSmearingTool::LoadCalib()
{
  // reset per run, a previous run may have had no calibration
  m_doSmearing = true;

  std::string calibdir;
  if (m_giveDirectURL)
  {
    calibdir = m_directURL;
    std::cout << "ClusterSmearingTool::InitRun: Using setted url " << calibdir << std::endl;
  }
  else
  {
    calibdir = CDBInterface::instance()->getUrl(m_calibName);
  }

  if (calibdir.empty())
  {
    if (m_doAbortMissingCalib)
    {
      std::cout << "ClusterSmearingTool::InitRun: No smearing parameters found for " << m_calibName << " and abort mode is set. Exiting." << std::endl;
      gSystem->Exit(1);
    }
    std::cout << "ClusterSmearingTool::InitRun: No smearing parameters found for " << m_calibName << ", clusters will NOT be smeared" << std::endl;
    m_doSmearing = false;
    return;
  }

  CDBTTree cdbttree(calibdir);
  // the nominal smearing parameters are required, only the scale defaults to 1
  const float nan = std::numeric_limits<float>::quiet_NaN();
  m_nominal = ReadParameters(cdbttree, "", {nan, nan, nan, nan, nan, 1});
  if (!std::isfinite(m_nominal.A) || !std::isfinite(m_nominal.B) || !std::isfinite(m_nominal.C) ||
      !std::isfinite(m_nominal.D) || !std::isfinite(m_nominal.F))
  {
    std::cout << "ClusterSmearingTool::InitRun: missing smearing parameter in " << calibdir << std::endl;
    throw std::runtime_error("Failed to read smearing parameters in ClusterSmearingTool::LoadCalib");
  }
  PrintParameters("nominal", m_nominal);

  for (auto &var : m_variations)
  {
    var.pars = ReadParameters(cdbttree, "_" + var.name, m_nominal);
    PrintParameters(var.name, var.pars);
  }
}

//____________________________________________________________________________..
int ClusterSmearingTool::process_event(PHCompositeNode *topNode)
{
  RawClusterContainer *_input_clusters = findNode::getClass<RawClusterContainer>(topNode, m_inputNodeName);
  if (!_input_clusters)
  {
    std::cout << Name() << "::process_event: " << m_inputNodeName << " node missing, abort event" << std::endl;
    return Fun4AllReturnCodes::ABORTEVENT;
  }

  // copies of the unsmeared input for the variations, made before the nominal may smear the input in place
  std::vector<RawClusterContainer *> _var_clusters;
  for (const auto &var : m_variations)
  {
    RawClusterContainer *clusters = findNode::getClass<RawClusterContainer>(topNode, var.nodeName);
    if (!clusters)
    {
      std::cout << Name() << "::process_event: " << var.nodeName << " node missing, abort run" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    CopyClusters(_input_clusters, clusters);
    _var_clusters.push_back(clusters);
  }

  RawClusterContainer *_smear_clusters = _input_clusters;
  if (m_writeNewNode)
  {
    _smear_clusters = findNode::getClass<RawClusterContainer>(topNode, m_outputNodeName);
    if (!_smear_clusters)
    {
      std::cout << Name() << "::process_event: " << m_outputNodeName << " node missing, abort run" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    CopyClusters(_input_clusters, _smear_clusters);
  }

  if (!m_doSmearing)
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }

  float vtx_z = 0;
  if (m_useVertex)
  {
    GlobalVertexMap *vertexmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
    if (vertexmap && !vertexmap->empty())
    {
      GlobalVertex *vtx = vertexmap->begin()->second;
      if (vtx)
      {
        vtx_z = vtx->get_z();
      }
    }
  }

  for (const auto &[key, cluster] : _smear_clusters->getClustersMap())
  {
    // the same random numbers for the nominal and every variation of this cluster
    ClusterRandoms rnd;
    rnd.energy = static_cast<float>(gsl_ran_ugaussian(m_rng.get()));
    rnd.eta = static_cast<float>(gsl_ran_ugaussian(m_rng.get()));
    rnd.phi = static_cast<float>(gsl_ran_ugaussian(m_rng.get()));

    for (size_t ivar = 0; ivar < m_variations.size(); ++ivar)
    {
      if (RawCluster *varCluster = _var_clusters[ivar]->getCluster(key))
      {
        SmearCluster(varCluster, m_variations[ivar].pars, rnd, vtx_z);
      }
    }
    SmearCluster(cluster, m_nominal, rnd, vtx_z);
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

void ClusterSmearingTool::CopyClusters(const RawClusterContainer *from, RawClusterContainer *to)
{
  to->Reset();
  // keep the cluster keys identical to the input node
  for (const auto &[key, cluster] : from->getClustersMap())
  {
    RawCluster *clone = dynamic_cast<RawCluster *>(cluster->CloneMe());
    if (!clone)
    {
      std::cout << "ClusterSmearingTool::CopyClusters: could not clone cluster " << key << std::endl;
      continue;
    }
    to->getClustersMap()[key] = clone;
  }
}

void ClusterSmearingTool::SmearCluster(RawCluster *cluster, const SmearParameters &pars, const ClusterRandoms &rnd, float vtx_z) const
{
  const float E = cluster->get_energy();
  if (!(E > 0))
  {
    return;
  }
  const float sqrtE = std::sqrt(E);

  if (m_doEnergySmearing)
  {
    const float termA = pars.A / E;
    const float termB = pars.B / sqrtE;
    const float sigmaE = std::sqrt(termA * termA + termB * termB + pars.C * pars.C);
    const float Efac = pars.scale * std::max(0.0F, 1.0F + sigmaE * rnd.energy);
    cluster->set_energy(E * Efac);
    cluster->set_ecore(cluster->get_ecore() * Efac);
  }

  if (m_doPositionSmearing)
  {
    const float termD = pars.D / sqrtE;
    const float sigmaPos = std::sqrt(termD * termD + pars.F * pars.F);
    const float deta = sigmaPos * rnd.eta;
    const float dphi = sigmaPos * rnd.phi;

    // eta is smeared relative to the vertex, the cluster radius is kept fixed
    const float r = cluster->get_r();
    if (r > 0)
    {
      const float eta = std::asinh((cluster->get_z() - vtx_z) / r);
      cluster->set_z(vtx_z + r * std::sinh(eta + deta));
    }

    float phi = cluster->get_phi() + dphi;
    while (phi > std::numbers::pi_v<float>)
    {
      phi -= 2 * std::numbers::pi_v<float>;
    }
    while (phi <= -std::numbers::pi_v<float>)
    {
      phi += 2 * std::numbers::pi_v<float>;
    }
    cluster->set_phi(phi);
  }
}

void ClusterSmearingTool::CreateNodeTree(PHCompositeNode *topNode)
{
  if (m_writeNewNode && m_outputNodeName == m_inputNodeName)
  {
    std::cout << Name() << "::CreateNodeTree: output node name " << m_outputNodeName
              << " is the same as the input node name, smearing in place" << std::endl;
    m_writeNewNode = false;
  }

  std::vector<std::string> nodeNames;
  if (m_writeNewNode)
  {
    nodeNames.push_back(m_outputNodeName);
  }
  for (auto &var : m_variations)
  {
    if (var.nodeName.empty())
    {
      var.nodeName = m_inputNodeName + "_" + var.name;
    }
    if (var.nodeName == m_inputNodeName || (m_writeNewNode && var.nodeName == m_outputNodeName))
    {
      throw std::runtime_error("ClusterSmearingTool::CreateNodeTree: node of variation " + var.name + " is the input or the nominal output node");
    }
    nodeNames.push_back(var.nodeName);
  }
  if (nodeNames.empty())
  {
    return;
  }

  PHNodeIterator iter(topNode);
  PHCompositeNode *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cerr << Name() << "::" << m_detector << "::" << __PRETTY_FUNCTION__
              << "DST Node missing, doing nothing." << std::endl;
    throw std::runtime_error("Failed to find DST node in ClusterSmearingTool::CreateNodeTree");
  }

  PHCompositeNode *DetNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", m_detector));
  if (!DetNode)
  {
    DetNode = new PHCompositeNode(m_detector);
    dstNode->addNode(DetNode);
  }

  for (const auto &nodeName : nodeNames)
  {
    RawClusterContainer *_smear_clusters = findNode::getClass<RawClusterContainer>(dstNode, nodeName);
    if (!_smear_clusters)
    {
      _smear_clusters = new RawClusterContainer();
      PHIODataNode<PHObject> *clusterNode = new PHIODataNode<PHObject>(_smear_clusters, nodeName, "PHObject");
      DetNode->addNode(clusterNode);
    }
  }
}
