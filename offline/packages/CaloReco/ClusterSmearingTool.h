// Tell emacs that this is a C++ source
//  -*- C++ -*-.
#ifndef CALORECO_CLUSTERSMEARINGTOOL_H
#define CALORECO_CLUSTERSMEARINGTOOL_H

#include <fun4all/SubsysReco.h>

#include <gsl/gsl_rng.h>

#include <memory>  // for unique_ptr
#include <string>
#include <vector>

class CDBTTree;
class PHCompositeNode;
class RawCluster;
class RawClusterContainer;

/**
 * Applies additional energy and position smearing and an energy scale to (MC)
 * clusters so that the resolution and the scale match data. The model is
 *
 *   E'            = s * E * (1 + sigma_E/E * z)
 *   sigma_E / E   = A/E (+) B/sqrt(E) (+) C
 *   sigma_pos     = D/sqrt(E) (+) F        (applied to both eta and phi)
 *
 * where (+) denotes addition in quadrature, E is the cluster energy in GeV and
 * z a standard normal random number.
 *
 * The nominal parameters are read from the CDB (calib name CEMC_ClusterSmearing
 * by default) or from a file given with set_directURL(): smearE_A, smearE_B,
 * smearE_C, smearPos_D, smearPos_F and the optional scale (1 if absent).
 *
 * By default the nominal smearing modifies the clusters of the input node in
 * place. Calling set_outputNodeName() instead writes smeared copies into a new
 * node and leaves the input node untouched.
 *
 * Systematic variations (add_variation(), add_systematicVariations()) write
 * smeared copies of the input clusters into their own nodes, named
 * <input node>_<variation> by default. A variation reads the same parameters
 * with the suffix _<variation> (smearE_A_resUp, ..., scale_resUp), so it can
 * change the resolution and the scale at the same time; a parameter missing
 * for a variation is taken from the nominal. The nominal and all variations
 * use the same random numbers for a given cluster, so the variations are fully
 * correlated with the nominal.
 */
class ClusterSmearingTool : public SubsysReco
{
 public:
  explicit ClusterSmearingTool(const std::string &name = "ClusterSmearingTool");

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  void CreateNodeTree(PHCompositeNode *topNode);

  void setCalibName(const std::string &name)
  {
    m_calibName = name;
    return;
  }

  void set_directURL(const std::string &url)
  {
    m_giveDirectURL = true;
    m_directURL = url;
  }

  void set_inputNodeName(const std::string &name)
  {
    m_inputNodeName = name;
    return;
  }

  // write smeared clusters to a new node instead of editing the input in place
  void set_outputNodeName(const std::string &name)
  {
    m_outputNodeName = name;
    m_writeNewNode = true;
    return;
  }

  // systematic variation written to its own node (default <input node>_<name>)
  void add_variation(const std::string &name, const std::string &nodeName = "");

  // the four standard variations: resUp, resDown, scaleUp, scaleDown
  void add_systematicVariations();

  void set_seed(unsigned int seed)
  {
    m_seed = seed;
    m_overrideSeed = true;
  }

  void set_doEnergySmearing(bool doit) { m_doEnergySmearing = doit; }
  void set_doPositionSmearing(bool doit) { m_doPositionSmearing = doit; }

  // eta smearing is done relative to the event vertex (GlobalVertexMap) when available
  void set_useVertex(bool use) { m_useVertex = use; }

  void set_doAbortMissingCalib(bool doAbort = true)
  {
    m_doAbortMissingCalib = doAbort;
    return;
  }

  float get_A() const { return m_nominal.A; }
  float get_B() const { return m_nominal.B; }
  float get_C() const { return m_nominal.C; }
  float get_D() const { return m_nominal.D; }
  float get_F() const { return m_nominal.F; }
  float get_scale() const { return m_nominal.scale; }

 private:
  struct SmearParameters
  {
    float A{0};
    float B{0};
    float C{0};
    float D{0};
    float F{0};
    float scale{1};
  };

  struct Variation
  {
    std::string name;
    std::string nodeName;
    SmearParameters pars;
  };

  // standard normal random numbers of one cluster, shared by the nominal and the variations
  struct ClusterRandoms
  {
    float energy{0};
    float eta{0};
    float phi{0};
  };

  void LoadCalib();
  static SmearParameters ReadParameters(CDBTTree &cdbttree, const std::string &suffix, const SmearParameters &fallback);
  static void PrintParameters(const std::string &label, const SmearParameters &pars);
  void SmearCluster(RawCluster *cluster, const SmearParameters &pars, const ClusterRandoms &rnd, float vtx_z) const;
  static void CopyClusters(const RawClusterContainer *from, RawClusterContainer *to);

  std::string m_detector{"CEMC"};
  std::string m_calibName{"CEMC_ClusterSmearing"};
  std::string m_inputNodeName{"CLUSTERINFO_CEMC"};
  std::string m_outputNodeName;
  bool m_writeNewNode{false};

  bool m_giveDirectURL{false};
  std::string m_directURL;

  bool m_doAbortMissingCalib{true};
  bool m_doSmearing{true};
  bool m_doEnergySmearing{true};
  bool m_doPositionSmearing{true};
  bool m_useVertex{true};

  unsigned int m_seed{0};
  bool m_overrideSeed{false};

  // smearing parameters, see class description
  SmearParameters m_nominal;
  std::vector<Variation> m_variations;

  class Deleter
  {
   public:
    void operator()(gsl_rng *rng) const { gsl_rng_free(rng); }
  };
  std::unique_ptr<gsl_rng, Deleter> m_rng;
};

#endif  // CALORECO_CLUSTERSMEARINGTOOL_H
