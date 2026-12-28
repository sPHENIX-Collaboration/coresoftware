// this is the new containers version
// it uses the same MapToPadPlane as the old containers version

#include "PHG4TpcElectronDrift.h"
#include "PHG4TpcDistortion.h"
#include "PHG4TpcPadPlane.h"  // for PHG4TpcPadPlane
#include "TpcClusterBuilder.h"
#include "TpcPrimaryIonizationModel.h"

#include <tpcforwardtransport/PHGarfieldForwardMap.h>

#include <trackbase/ClusHitsVerbosev1.h>
#include <trackbase/TpcDefs.h>
#include <trackbase/TrkrCluster.h>
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrClusterContainerv4.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase/TrkrHit.h>  // for TrkrHit
#include <trackbase/TrkrHitSet.h>
#include <trackbase/TrkrHitSetContainerv1.h>
#include <trackbase/TrkrHitTruthAssoc.h>  // for TrkrHitTruthA...
#include <trackbase/TrkrHitTruthAssocv1.h>
#include <trackbase/TrkrHitv2.h>

#include <g4tracking/TrkrTruthTrackContainerv1.h>
#include <g4tracking/TrkrTruthTrackv1.h>

#include <g4detectors/PHG4TpcGeom.h>
#include <g4detectors/PHG4TpcGeomContainer.h>

#include <g4main/PHG4Hit.h>
#include <g4main/PHG4HitContainer.h>
#include <g4main/PHG4Particlev3.h>
#include <g4main/PHG4TruthInfoContainer.h>

#include <phparameter/PHParameterInterface.h>  // for PHParameterIn...
#include <phparameter/PHParameters.h>
#include <phparameter/PHParametersContainer.h>

#include <pdbcalbase/PdbParameterMapContainer.h>

#include <phfield/PHFieldConfig.h>
#include <phfield/PHFieldUtility.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/Fun4AllServer.h>
#include <fun4all/SubsysReco.h>  // for SubsysReco

#include <phool/PHCompositeNode.h>
#include <phool/PHDataNode.h>  // for PHDataNode
#include <phool/PHIODataNode.h>
#include <phool/PHNode.h>  // for PHNode
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>  // for PHObject
#include <phool/PHRandomSeed.h>
#include <phool/getClass.h>
#include <phool/phool.h>  // for PHWHERE

#include <TFile.h>
#include <TH1.h>
#include <TH2.h>
#include <TNtuple.h>
#include <TSystem.h>

#include <gsl/gsl_randist.h>
#include <gsl/gsl_rng.h>  // for gsl_rng_alloc

#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>    // for sqrt, abs, NAN
#include <cstdlib>  // for exit
#include <exception>
#include <format>
#include <iostream>
#include <map>      // for _Rb_tree_cons...
#include <utility>  // for pair

namespace
{
  template <class T>
  constexpr T square(const T &x)
  {
    return x * x;
  }
}  // namespace

PHG4TpcElectronDrift::PHG4TpcElectronDrift(const std::string &name)
  : SubsysReco(name)
  , PHParameterInterface(name)
  , temp_hitsetcontainer(new TrkrHitSetContainerv1)
  , single_hitsetcontainer(new TrkrHitSetContainerv1)
{
  InitializeParameters();
  RandomGenerator.reset(gsl_rng_alloc(gsl_rng_mt19937));
  set_seed(PHRandomSeed());
}

PHG4TpcElectronDrift::~PHG4TpcElectronDrift() = default;

//_____________________________________________________________
int PHG4TpcElectronDrift::Init(PHCompositeNode *topNode)
{
  padplane->Init(topNode);
  event_num = 0;
  m_garfield_policy_discarded_queries = 0;
  m_garfield_policy_discarded_electrons = 0;
  return Fun4AllReturnCodes::EVENT_OK;
}

//_____________________________________________________________
int PHG4TpcElectronDrift::InitRun(PHCompositeNode *topNode)
{
  PHNodeIterator iter(topNode);

  // Looking for the DST node
  PHCompositeNode *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cout << PHWHERE << "DST Node missing, doing nothing." << std::endl;
    exit(1);
  }
  auto *runNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "RUN"));
  auto *parNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "PAR"));
  const std::string paramnodename = "G4CELLPARAM_" + detector;
  const std::string geonodename = "G4CELLPAR_" + detector;
  const std::string tpcgeonodename = "G4GEO_" + detector;
  hitnodename = "G4HIT_" + detector;
  PHG4HitContainer *g4hit = findNode::getClass<PHG4HitContainer>(topNode, hitnodename);
  if (!g4hit)
  {
    std::cout << Name() << " Could not locate G4HIT node " << hitnodename << std::endl;
    topNode->print();
    gSystem->Exit(1);
    exit(1);
  }
  // new containers
  hitsetcontainer = findNode::getClass<TrkrHitSetContainer>(topNode, "TRKR_HITSET");
  if (!hitsetcontainer)
  {
    PHNodeIterator dstiter(dstNode);
    auto *DetNode = dynamic_cast<PHCompositeNode *>(dstiter.findFirst("PHCompositeNode", "TRKR"));
    if (!DetNode)
    {
      DetNode = new PHCompositeNode("TRKR");
      dstNode->addNode(DetNode);
    }

    hitsetcontainer = new TrkrHitSetContainerv1;
    auto *newNode = new PHIODataNode<PHObject>(hitsetcontainer, "TRKR_HITSET", "PHObject");
    DetNode->addNode(newNode);
  }

  hittruthassoc = findNode::getClass<TrkrHitTruthAssoc>(topNode, "TRKR_HITTRUTHASSOC");
  if (!hittruthassoc)
  {
    PHNodeIterator dstiter(dstNode);
    auto *DetNode = dynamic_cast<PHCompositeNode *>(dstiter.findFirst("PHCompositeNode", "TRKR"));
    if (!DetNode)
    {
      DetNode = new PHCompositeNode("TRKR");
      dstNode->addNode(DetNode);
    }

    hittruthassoc = new TrkrHitTruthAssocv1;
    auto *newNode = new PHIODataNode<PHObject>(hittruthassoc, "TRKR_HITTRUTHASSOC", "PHObject");
    DetNode->addNode(newNode);
  }

  truthtracks = findNode::getClass<TrkrTruthTrackContainer>(topNode, "TRKR_TRUTHTRACKCONTAINER");
  if (!truthtracks)
  {
    PHNodeIterator dstiter(dstNode);
    auto *DetNode = dynamic_cast<PHCompositeNode *>(dstiter.findFirst("PHCompositeNode", "TRKR"));
    if (!DetNode)
    {
      DetNode = new PHCompositeNode("TRKR");
      dstNode->addNode(DetNode);
    }

    truthtracks = new TrkrTruthTrackContainerv1();
    auto *newNode = new PHIODataNode<PHObject>(truthtracks, "TRKR_TRUTHTRACKCONTAINER", "PHObject");
    DetNode->addNode(newNode);
  }

  truthclustercontainer = findNode::getClass<TrkrClusterContainer>(topNode, "TRKR_TRUTHCLUSTERCONTAINER");
  if (!truthclustercontainer)
  {
    PHNodeIterator dstiter(dstNode);
    auto *DetNode = dynamic_cast<PHCompositeNode *>(dstiter.findFirst("PHCompositeNode", "TRKR"));
    if (!DetNode)
    {
      DetNode = new PHCompositeNode("TRKR");
      dstNode->addNode(DetNode);
    }

    truthclustercontainer = new TrkrClusterContainerv4;
    auto *newNode = new PHIODataNode<PHObject>(truthclustercontainer, "TRKR_TRUTHCLUSTERCONTAINER", "PHObject");
    DetNode->addNode(newNode);
  }

  seggeonodename = "TPCGEOMCONTAINER";  // + detector;
  seggeo = findNode::getClass<PHG4TpcGeomContainer>(topNode, seggeonodename);
  assert(seggeo);

    // the z geometry is the same for all layers
  PHG4TpcGeom *layergeom = seggeo->GetLayerCellGeom(20);
  // from top of GEM stack to top of GEM stack
  tpc_length = 2 * (layergeom->get_max_driftlength() + layergeom->get_CM_halfwidth());
  
  UpdateParametersWithMacro();
  PHNodeIterator runIter(runNode);
  auto *RunDetNode = dynamic_cast<PHCompositeNode *>(runIter.findFirst("PHCompositeNode", detector));
  if (!RunDetNode)
  {
    RunDetNode = new PHCompositeNode(detector);
    runNode->addNode(RunDetNode);
  }
  SaveToNodeTree(RunDetNode, paramnodename);

  // save this to the parNode for use
  PHNodeIterator parIter(parNode);
  auto *ParDetNode = dynamic_cast<PHCompositeNode *>(parIter.findFirst("PHCompositeNode", detector));
  if (!ParDetNode)
  {
    ParDetNode = new PHCompositeNode(detector);
    parNode->addNode(ParDetNode);
  }
  PutOnParNode(ParDetNode, geonodename);

  // find Tpc Geo
  PHNodeIterator tpcpariter(ParDetNode);
  auto *tpcparams = findNode::getClass<PHParametersContainer>(ParDetNode, tpcgeonodename);
  if (!tpcparams)
  {
    const std::string runparamname = "G4GEOPARAM_" + detector;
    auto *tpcpdbparams = findNode::getClass<PdbParameterMapContainer>(RunDetNode, runparamname);
    if (tpcpdbparams)
    {
      tpcparams = new PHParametersContainer(detector);
      if (Verbosity())
      {
        tpcpdbparams->print();
      }
      tpcparams->CreateAndFillFrom(tpcpdbparams, detector);
      ParDetNode->addNode(new PHDataNode<PHParametersContainer>(tpcparams, tpcgeonodename));
    }
    else
    {
      std::cout << "PHG4TpcElectronDrift::InitRun - failed to find " << runparamname << " in order to initialize " << tpcgeonodename << ". Aborting run ..." << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
  }
  assert(tpcparams);

  if (Verbosity())
  {
    tpcparams->Print();
  }
  const PHParameters *tpcparam = tpcparams->GetParameters(0);
  assert(tpcparam);

  if (m_distortionMap &&
      m_distortionMap->application_mode() == PHG4TpcDistortion::ApplicationMode::GarfieldFullTransport &&
      !check_garfield_configuration(runNode, *layergeom, *tpcparam))
  {
    return Fun4AllReturnCodes::ABORTRUN;
  }

  diffusion_long = get_double_param("diffusion_long");
  added_smear_sigma_long = get_double_param("added_smear_long");
  diffusion_trans = get_double_param("diffusion_trans");
  if (zero_bfield)
  {
    diffusion_trans *= zero_bfield_diffusion_factor;
  }
  added_smear_sigma_trans = get_double_param("added_smear_trans");

  // Data on gasses @20 C and 760 Torr from the following source:
  // http://www.slac.stanford.edu/pubs/icfa/summer98/paper3/paper3.pdf
  // diffusion and drift velocity for 400kV for NeCF4 50/50 from calculations:
  // http://skipper.physics.sunysb.edu/~prakhar/tpc/HTML_Gases/split.html

  double Ne_dEdx = 1.56;  // keV/cm
  double Ne_NTotal = 43;  // Number/cm
  double Ne_frac = tpcparam->get_double_param("Ne_frac");

  double Ar_dEdx = 2.44;  // keV/cm
  double Ar_NTotal = 94;  // Number/cm
  double Ar_frac = tpcparam->get_double_param("Ar_frac");

  double CF4_dEdx = 7;      // keV/cm
  double CF4_NTotal = 100;  // Number/cm
  double CF4_frac = tpcparam->get_double_param("CF4_frac");

  double N2_dEdx = 2.127;  // keV/cm https://pdg.lbl.gov/2024/AtomicNuclearProperties/HTML/nitrogen_gas.html
  double N2_NTotal = 25;   // Number/cm (probably not right but has a very small impact)
  double N2_frac = tpcparam->get_double_param("N2_frac");

  double isobutane_dEdx = 5.93;   // keV/cm
  double isobutane_NTotal = 195;  // Number/cm
  double isobutane_frac = tpcparam->get_double_param("isobutane_frac");

  m_use_primary_cluster_ionization =
      tpcparam->exist_int_param("use_primary_cluster_ionization") &&
      tpcparam->get_int_param("use_primary_cluster_ionization") != 0;
  m_primaryIonizationModel.reset();
  if (m_use_primary_cluster_ionization)
  {
    // For the electron/positron energy-based fallback of the opt-in model,
    // use the internally consistent stopping powers and total ionization
    // yields in Table 1 of arXiv:1008.3736. Keep the established values above
    // unchanged when the optional model is disabled.
    CF4_dEdx = 6.38;         // keV/cm
    CF4_NTotal = 120;        // Number/cm
    isobutane_dEdx = 5.67;   // keV/cm
    isobutane_NTotal = 220;  // Number/cm

    constexpr double fraction_tolerance = 1.e-12;
    if (!std::isfinite(Ne_frac) || !std::isfinite(N2_frac) ||
        std::abs(Ne_frac) > fraction_tolerance ||
        std::abs(N2_frac) > fraction_tolerance)
    {
      std::cerr
          << Name()
          << ": the optional primary-cluster ionization model supports only "
             "Ar/CF4/iC4H10 mixtures; Ne_frac="
          << Ne_frac << " and N2_frac=" << N2_frac << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }

    try
    {
      m_primaryIonizationModel =
          std::make_unique<TpcPrimaryIonizationModel>(
              TpcPrimaryIonizationModel::GasFractions{
                  Ar_frac, CF4_frac, isobutane_frac});
    }
    catch (const std::exception &error)
    {
      std::cerr << Name()
                << ": failed to configure the optional primary-cluster "
                   "ionization model: "
                << error.what() << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }

    if (Verbosity() > 0)
    {
      std::cout
          << Name()
          << ": using path-length primary-cluster ionization for "
             "non-electron charged particles; electrons and positrons use "
             "the energy-deposit response; "
          << m_primaryIonizationModel->primary_clusters_per_cm()
          << " primary clusters/cm, mean cluster size "
          << m_primaryIonizationModel->mean_cluster_size() << std::endl;
    }
  }

  if (m_use_PDG_gas_params)
  {
    Ne_dEdx = 1.446;
    Ne_NTotal = 40;

    Ar_dEdx = 2.525;
    Ar_NTotal = 97;

    CF4_dEdx = 6.382;
    CF4_NTotal = 120;
  }

  double Tpc_NTot = (Ne_NTotal * Ne_frac) + (Ar_NTotal * Ar_frac) + (CF4_NTotal * CF4_frac) + (N2_NTotal * N2_frac) + (isobutane_NTotal * isobutane_frac);

  double Tpc_dEdx = (Ne_dEdx * Ne_frac) + (Ar_dEdx * Ar_frac) + (CF4_dEdx * CF4_frac) + (N2_dEdx * N2_frac) + (isobutane_dEdx * isobutane_frac);

  electrons_per_gev = (Tpc_NTot / Tpc_dEdx) * 1e6;

  // min_time to max_time is the time window for accepting drifted electrons after the trigger
  min_time = 0.0;
  max_time = layergeom->get_max_driftlength() / layergeom->get_drift_velocity_sim() + layergeom->get_extended_readout_time();
  if (m_distortionMap && m_distortionMap->application_mode() == PHG4TpcDistortion::ApplicationMode::GarfieldFullTransport)
  {
    max_time = std::max(max_time, m_distortionMap->garfield_lut_metadata().maximum_drift_time_ns + layergeom->get_extended_readout_time());
    // The drift cutoff is inclusive, while the pad-plane upper edge is exclusive.
    const double first = layergeom->get_zmin();
    const double step = layergeom->get_zstep();
    const int bins = layergeom->get_zbins();
    const double end = first + bins * step;
    if (!std::isfinite(max_time) || max_time < min_time || !std::isfinite(first) || first > min_time ||
        !std::isfinite(end) || step <= 0. || bins <= 0 || max_time >= end)
    {
      std::cerr << Name() << ": Garfield arrival window [" << min_time << ", " << max_time
                << "] ns exceeds or is incompatible with pad-plane coverage [" << first << ", " << end << ") ns" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
  }
  min_active_radius = get_double_param("min_active_radius");
  max_active_radius = get_double_param("max_active_radius");

  if (Verbosity() > 0)
  {
    std::cout << PHWHERE << " drift velocity " << layergeom->get_drift_velocity_sim() << " extended_readout_time " << layergeom->get_extended_readout_time() << " max time cutoff " << max_time << std::endl;
  }

  auto *se = Fun4AllServer::instance();
  dlong = new TH1F("difflong", "longitudinal diffusion", 100, diffusion_long - diffusion_long / 2., diffusion_long + diffusion_long / 2.);
  se->registerHisto(dlong);
  dtrans = new TH1F("difftrans", "transversal diffusion", 100, diffusion_trans - diffusion_trans / 2., diffusion_trans + diffusion_trans / 2.);
  se->registerHisto(dtrans);

  do_ElectronDriftQAHistos = false;  // Whether or not to produce an ElectronDriftQA.root file with useful info
  if (do_ElectronDriftQAHistos)
  {
    hitmapstart = new TH2F("hitmapstart", "g4hit starting X-Y locations", 1560, -78, 78, 1560, -78, 78);
    hitmapend = new TH2F("hitmapend", "g4hit final X-Y locations", 1560, -78, 78, 1560, -78, 78);
    hitmapstart_z = new TH2F("hitmapstart_z", "g4hit starting Z-R locations", 2000, -tpc_length / 2.0, tpc_length / 2.0, 780, 0, 78);
    hitmapend_z = new TH2F("hitmapend_z", "g4hit final Z-R locations", 2000, -tpc_length / 2.0, tpc_length / 2.0, 780, 0, 78);
    z_startmap = new TH2F("z_startmap", "g4hit starting Z vs. R locations", 2000, -tpc_length / 2.0, tpc_length / 2.0, 780, 0, 78);
    deltaphi = new TH2F("deltaphi", "Total delta phi; phi (rad);#Delta phi (rad)", 600, -M_PI, M_PI, 1000, -.2, .2);
    deltaRphinodiff = new TH2F("deltaRphinodiff", "Tangential displacement, no diffusion; r (cm);r_{start}#Delta phi (cm)", 600, 20, 80, 1000, -3, 5);
    deltaphivsRnodiff = new TH2F("deltaphivsRnodiff", "Total delta phi vs. R; phi (rad);#Delta phi (rad)", 600, 20, 80, 1000, -.2, .2);
    deltaz = new TH2F("deltaz", "Mean time-derived delta z; z (cm);#Delta z (cm)", 1000, -tpc_length / 2.0, tpc_length / 2.0, 1000, -5, 5);
    deltaphinodiff = new TH2F("deltaphinodiff", "Total delta phi (no diffusion, only SC distortion); phi (rad);#Delta phi (rad)", 600, -M_PI, M_PI, 1000, -.2, .2);
    deltaphinodist = new TH2F("deltaphinodist", "Total delta phi (no SC distortion, only diffusion); phi (rad);#Delta phi (rad)", 600, -M_PI, M_PI, 1000, -.2, .2);
    deltar = new TH2F("deltar", "Total Delta r; r (cm);#Delta r (cm)", 580, 20, 78, 1000, -3, 5);
    deltarnodiff = new TH2F("deltarnodiff", "Delta r (no diffusion, only SC distortion); r (cm);#Delta r (cm)", 580, 20, 78, 1000, -2, 5);
    deltarnodist = new TH2F("deltarnodist", "Delta r (no SC distortion, only diffusion); r (cm);#Delta r (cm)", 580, 20, 78, 1000, -2, 5);
    ratioElectronsRR = new TH1F("ratioElectronsRR", "Fraction of generated electrons surviving transport, before timing and pad cuts", 1561, -0.0325, 1.0465);
  }

  if (Verbosity())
  {
    // eval tree only when verbosity is on
    m_outf.reset(new TFile("nt_out.root", "recreate"));
    nt = new TNtuple("nt", "electron drift stuff", "hit:ts:tb:tsig:rad:zstart:zfinal");
    nthit = new TNtuple("nthit", "TrkrHit collecting", "layer:phipad:zbin:neffelectrons");
    ntfinalhit = new TNtuple("ntfinalhit", "TrkrHit collecting", "layer:phipad:zbin:neffelectrons");
    ntpad = new TNtuple("ntpad", "electron by electron pad centroid", "layer:phigem:phiclus:zgem:zclus");
    se->registerHisto(nt);
    se->registerHisto(nthit);
    se->registerHisto(ntpad);
  }

  padplane->InitRun(topNode);

  // print all layers radii
  if (Verbosity())
  {
    const auto range = seggeo->get_begin_end();
    std::cout << "PHG4TpcElectronDrift::InitRun - layers: " << std::distance(range.first, range.second) << std::endl;
    int counter = 0;
    for (auto layeriter = range.first; layeriter != range.second; ++layeriter)
    {
      const auto radius = layeriter->second->get_radius();
      std::cout << std::format("{:.3f} ", radius);
      if (++counter == 8)
      {
        counter = 0;
        std::cout << std::endl;
      }
    }
    std::cout << std::endl;
  }

  if (record_ClusHitsVerbose)
  {
    // get the node
    mClusHitsVerbose = findNode::getClass<ClusHitsVerbosev1>(topNode, "Trkr_TruthClusHitsVerbose");
    if (!mClusHitsVerbose)
    {
      PHNodeIterator dstiter(dstNode);
      auto *DetNode = dynamic_cast<PHCompositeNode *>(dstiter.findFirst("PHCompositeNode", "TRKR"));
      if (!DetNode)
      {
        DetNode = new PHCompositeNode("TRKR");
        dstNode->addNode(DetNode);
      }
      mClusHitsVerbose = new ClusHitsVerbosev1();
      auto *newNode = new PHIODataNode<PHObject>(mClusHitsVerbose, "Trkr_TruthClusHitsVerbose", "PHObject");
      DetNode->addNode(newNode);
    }
  }

  /*
  Acts::Vector3 test_env(10.0, 40.0, 80.0);
  std::cout << " test_env " << test_env.x() << "  " << test_env.y() << "  " << test_env.z() << std::endl;
  Acts::Vector3 test_glob = m_tGeometry-> transformTpcEnvelopeToWorld(test_env);
  std::cout << " test_glob " << test_glob.x() << "  " << test_glob.y() << "  " << test_glob.z() << std::endl;
  Acts::Vector3 test_env_check = m_tGeometry-> transformTpcWorldToEnvelope(test_glob);
  std::cout << " test_env_check " << test_env_check.x() << "  " << test_env_check.y() << "  " << test_env_check.z() << std::endl;  
  */
  return Fun4AllReturnCodes::EVENT_OK;
}

bool PHG4TpcElectronDrift::check_garfield_configuration(
    PHCompositeNode *runNode, const PHG4TpcGeom &geometry, const PHParameters &parameters) const
{
  const double reference_velocity = geometry.get_drift_velocity_sim();
  if (!m_distortionMap->is_initialized() ||
      !std::isfinite(m_garfield_max_nominal_time_mismatch) || m_garfield_max_nominal_time_mismatch < 0.0 ||
      !std::isfinite(reference_velocity) || reference_velocity <= 0.0)
  {
    std::cerr << Name() << ": invalid forward-LUT initialization or timing configuration" << std::endl;
    return false;
  }

  const auto &metadata = m_distortionMap->garfield_lut_metadata();
  const double inner_radius = parameters.get_double_param("gas_inner_radius");
  const double outer_radius = parameters.get_double_param("gas_outer_radius");
  if (!(inner_radius > 0.0 && outer_radius > inner_radius) || metadata.zero_magnetic_field != zero_bfield)
  {
    std::cerr << Name() << ": invalid gas radii or mismatched zero-field setting" << std::endl;
    return false;
  }

  struct GeometryCheck
  {
    const char *name;
    double expected;
    double actual;
  };
  const GeometryCheck checks[] = {
      {"gas inner radius", metadata.gas_inner_radius_cm, inner_radius},
      {"gas outer radius", metadata.gas_outer_radius_cm, outer_radius},
      {"CM half-width", metadata.central_membrane_half_width_cm, geometry.get_CM_halfwidth()},
      {"readout |z|", metadata.readout_abs_z_cm, tpc_length / 2.0},
      {"TPC placement x", metadata.tpc_place_x_cm, geometry.get_place_x()},
      {"TPC placement y", metadata.tpc_place_y_cm, geometry.get_place_y()},
      {"TPC placement z", metadata.tpc_place_z_cm, geometry.get_place_z()},
      {"TPC rotation x", metadata.tpc_rotation_x_rad, geometry.get_rot_x()},
      {"TPC rotation y", metadata.tpc_rotation_y_rad, geometry.get_rot_y()},
      {"TPC rotation z", metadata.tpc_rotation_z_rad, geometry.get_rot_z()},
      {"TPC length (parameter/geometry)", parameters.get_double_param("tpc_length"), tpc_length},
      {"CM half-width (parameter/geometry)", 0.5 * parameters.get_double_param("window_thickness"), geometry.get_CM_halfwidth()}};
  for (const auto &check : checks)
  {
    if (!std::isfinite(check.expected) || !std::isfinite(check.actual) ||
        std::abs(check.expected - check.actual) > 1.0e-6)
    {
      std::cerr << Name() << ": Garfield LUT geometry mismatch: " << check.name
                << " (expected " << check.expected << ", runtime " << check.actual << ")" << std::endl;
      return false;
    }
  }

  const double velocity_mismatch =
      std::abs(metadata.nominal_phg4_drift_velocity_cm_per_ns - reference_velocity) / reference_velocity;
  if (velocity_mismatch > m_garfield_max_nominal_time_mismatch)
  {
    std::cerr << Name() << ": WARNING: LUT reference drift velocity "
              << metadata.nominal_phg4_drift_velocity_cm_per_ns
              << " cm/ns differs from simulation reference velocity " << reference_velocity
              << " cm/ns (fractional mismatch " << velocity_mismatch
              << ", warning threshold " << m_garfield_max_nominal_time_mismatch << ")" << std::endl;
  }

  const auto *field = runNode ? findNode::getClass<PHFieldConfig>(runNode, PHFieldUtility::GetDSTConfigNodeName()) : nullptr;
  if (metadata.zero_magnetic_field)
  {
    // The drift flag controls diffusion independently of the Geant field.
    const auto type = field ? field->get_field_config() : PHFieldConfig::kFieldInvalid;
    const bool uniform_zero = type == PHFieldConfig::kFieldUniform &&
                              field->get_field_mag_x() == 0. && field->get_field_mag_y() == 0. && field->get_field_mag_z() == 0.;
    const bool scaled_zero = (type == PHFieldConfig::Field3DCartesian || type == PHFieldConfig::FieldInterpolated ||
                              type == PHFieldConfig::kField2D || type == PHFieldConfig::kField3DCylindrical) &&
                             field->isValid() && field->get_magfield_rescale() == 0.;
    if (!uniform_zero && !scaled_zero)
    {
      std::cerr << Name() << ": zero-field Garfield LUT requires an explicitly zero simulation field" << std::endl;
      return false;
    }
    return true;
  }
  if (!field || (field->get_field_config() != PHFieldConfig::Field3DCartesian && field->get_field_config() != PHFieldConfig::FieldInterpolated) ||
      !std::isfinite(field->get_magfield_rescale()))
  {
    std::cerr << Name() << ": a nonzero-B Garfield LUT requires an active Cartesian or interpolated Cartesian PHField map" << std::endl;
    return false;
  }
  const double scale = field->get_magfield_rescale();
  if (std::abs(scale - metadata.magnetic_field_scale) >
      1.0e-6 * std::max({1.0, std::abs(scale), std::abs(metadata.magnetic_field_scale)}))
  {
    std::cerr << Name() << ": Garfield LUT magnetic-field scale " << metadata.magnetic_field_scale
              << " does not match the active simulation scale " << scale << std::endl;
    return false;
  }

  const std::string digest = PHGarfieldForwardMap::PayloadMd5(field->get_filename());
  if (digest.empty() || digest != metadata.magnetic_field_map_md5)
  {
    std::cerr << Name() << ": WARNING: magnetic-field payload identity could not be confirmed"
              << " (LUT: " << metadata.magnetic_field_map << "; simulation: " << field->get_filename()
              << "). Different files may describe equivalent fields; verify that they agree in the TPC gas volume." << std::endl;
  }
  return true;
}

int PHG4TpcElectronDrift::process_event(PHCompositeNode *topNode)
{
  truth_track = nullptr;  // track to which truth clusters are built

  m_tGeometry = findNode::getClass<ActsGeometry>(topNode, "ActsGeometry");
  if (!m_tGeometry)
  {
    std::cout << PHWHERE << "ActsGeometry not found on node tree. Exiting" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  PHG4TpcGeom *layergeom = seggeo->GetLayerCellGeom(20);
  const bool use_forward_transport = m_distortionMap &&
                                     m_distortionMap->application_mode() == PHG4TpcDistortion::ApplicationMode::GarfieldFullTransport;

  if (truth_clusterer.needs_input_nodes())
  {
    truth_clusterer.set_input_nodes(truthclustercontainer, m_tGeometry,
                                    seggeo, mClusHitsVerbose);
  }

  static constexpr unsigned int print_layer = 18;

  // tells m_distortionMap which event to look at
  if (m_distortionMap)
  {
    m_distortionMap->load_event(event_num);
  }

  // g4hits
  auto *g4hit = findNode::getClass<PHG4HitContainer>(topNode, hitnodename);
  if (!g4hit)
  {
    std::cout << "Could not locate g4 hit node " << hitnodename << std::endl;
    gSystem->Exit(1);
  }
  PHG4TruthInfoContainer *truthinfo =
      findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo");

  PHG4HitContainer::ConstRange hit_begin_end = g4hit->getHits();
  //  int count_electrons = 0;

  //  double ecollectedhits = 0.0;
  //  int ncollectedhits = 0;
  double ihit = 0;
  unsigned int dump_interval = 5000;  // dump temp_hitsetcontainer to the node tree after this many g4hits
  unsigned int dump_counter = 0;

  const auto abort_event = [this]()
  {
    temp_hitsetcontainer->Reset();
    single_hitsetcontainer->Reset();
    truth_clusterer.discard_event();
    truth_track = nullptr;
    return Fun4AllReturnCodes::ABORTRUN;
  };

  const auto flush_temp_hitsets = [&]()
  {
    const auto temp_hitset_range = temp_hitsetcontainer->getHitSets(TrkrDefs::TrkrId::tpcId);
    if (temp_hitset_range.first == temp_hitset_range.second)
    {
      return;
    }

    double eg4hit = 0.0;
    for (auto temp_hitset_iter = temp_hitset_range.first;
         temp_hitset_iter != temp_hitset_range.second;
         ++temp_hitset_iter)
    {
      const auto node_hitsetkey = temp_hitset_iter->first;
      const auto layer = TrkrDefs::getLayer(node_hitsetkey);
      const auto sector = TpcDefs::getSectorId(node_hitsetkey);
      const auto side = TpcDefs::getSide(node_hitsetkey);
      if (Verbosity() > 100)
      {
        std::cout << "PHG4TpcElectronDrift: temp_hitset with key: " << node_hitsetkey << " in layer " << layer
                  << " with sector " << sector << " side " << side << std::endl;
      }

      auto node_hitsetit = hitsetcontainer->findOrAddHitSet(node_hitsetkey);
      const auto temp_hit_range = temp_hitset_iter->second->getHits();
      for (auto temp_hit_iter = temp_hit_range.first;
           temp_hit_iter != temp_hit_range.second;
           ++temp_hit_iter)
      {
        const auto temp_hitkey = temp_hit_iter->first;
        auto *temp_tpchit = temp_hit_iter->second;
        if (Verbosity() > 10 && layer == print_layer)
        {
          std::cout << "      temp_hitkey " << temp_hitkey << " layer " << layer << " pad " << TpcDefs::getPad(temp_hitkey)
                    << " z bin " << TpcDefs::getTBin(temp_hitkey)
                    << "  energy " << temp_tpchit->getEnergy() << " eg4hit " << eg4hit << std::endl;
          eg4hit += temp_tpchit->getEnergy();
        }

        auto *node_hit = node_hitsetit->second->getHit(temp_hitkey);
        if (!node_hit)
        {
          node_hit = new TrkrHitv2();
          node_hitsetit->second->addHitSpecificKey(temp_hitkey, node_hit);
        }
        node_hit->addEnergy(temp_tpchit->getEnergy());
      }

      if (Verbosity() > 100 && layer == print_layer)
      {
        std::cout << "  ihit " << ihit << " collected energy = " << eg4hit << std::endl;
      }
    }

    temp_hitsetcontainer->Reset();
  };

  int trkid = -1;

  PHG4Hit *prior_g4hit = nullptr;  // used to check for jumps in g4hits;
  // if there is a big jump (such as crossing into the INTT area or out of the TPC)
  // then cluster the truth clusters before adding a new hit. This prevents
  // clustering loopers in the same HitSetKey surfaces in multiple passes
  for (auto hiter = hit_begin_end.first; hiter != hit_begin_end.second; ++hiter)
  {
    dump_counter++;

    const double t0 = std::fmax(hiter->second->get_t(0), hiter->second->get_t(1));
    if (t0 > max_time)
    {
      continue;
    }

    int trkid_new = hiter->second->get_trkid();
    if (trkid != trkid_new)
    {  // starting a new track
      prior_g4hit = nullptr;
      if (truth_track)
      {
        truth_clusterer.cluster_hits(truth_track);
      }
      trkid = trkid_new;

      if (Verbosity() > 1000)
      {
        std::cout << " New track : " << trkid << " is embed? : ";
      }

      if (truthinfo->isEmbeded(trkid))
      {
        truth_track = truthtracks->getTruthTrack(trkid, truthinfo);
        truth_clusterer.b_collect_hits = true;
        if (Verbosity() > 1000)
        {
          std::cout << " YES embedded" << std::endl;
        }
      }
      else
      {
        truth_track = nullptr;
        truth_clusterer.b_collect_hits = false;
        if (Verbosity() > 1000)
        {
          std::cout << " NOT embedded" << std::endl;
        }
      }
    }

    // see if there is a jump in x or y relative to previous PHG4Hit
    if (truth_clusterer.b_collect_hits)
    {
      if (prior_g4hit)
      {
        // if the g4hits jump in x or y by > max_g4hit_jump, cluster the truth tracks
        if (std::abs(prior_g4hit->get_x(0) - hiter->second->get_x(0)) > max_g4hitstep || std::abs(prior_g4hit->get_y(0) - hiter->second->get_y(0)) > max_g4hitstep)
        {
          if (truth_track)
          {
            truth_clusterer.cluster_hits(truth_track);
          }
        }
      }
      prior_g4hit = hiter->second;
    }

    // for very high occupancy events, accessing the TrkrHitsets on the node tree
    // for every drifted electron seems to be very slow
    // Instead, use a temporary map to accumulate the charge from all
    // drifted electrons, then copy to the node tree later

    const double eion = hiter->second->get_eion();
    unsigned int n_ionization_sources = 0;
    unsigned int n_electrons = 0;
    double primary_cluster_mean = 0.0;
    bool use_primary_clusters_for_hit = false;

    if (m_use_primary_cluster_ionization)
    {
      const double path_length_cm = hiter->second->get_path_length();
      if (!std::isfinite(path_length_cm))
      {
        std::cerr
            << Name() << ": G4 hit " << hiter->first
            << " has no path_length property, but the persisted TPC geometry "
               "requests primary-cluster ionization. Regenerate the G4-hit "
               "input with the same ionization model."
            << std::endl;
        return abort_event();
      }

      if (path_length_cm > 0.0)
      {
        use_primary_clusters_for_hit = true;
        primary_cluster_mean =
            m_primaryIonizationModel->mean_primary_clusters(path_length_cm);
        n_ionization_sources =
            gsl_ran_poisson(RandomGenerator.get(), primary_cluster_mean);
      }
      else
      {
        // A zero path explicitly requests the established energy-deposit
        // response. This is used for electrons and positrons, as well as for
        // any other step for which path-based primary clustering is not
        // applicable. Geantinos and zero-ionization steps produce no charge.
        if (!(eion > 0.0))
        {
          continue;
        }
        n_electrons =
            gsl_ran_poisson(RandomGenerator.get(), eion * electrons_per_gev);
        n_ionization_sources = n_electrons;
      }
    }
    else
    {
      n_electrons =
          gsl_ran_poisson(RandomGenerator.get(), eion * electrons_per_gev);
      n_ionization_sources = n_electrons;
    }
    //    count_electrons += n_electrons;

    if (Verbosity() > 100)
    {
      std::cout << "  new hit with t0, " << t0 << " g4hitid " << hiter->first
                << " eion " << eion
                << " n_ionization_sources " << n_ionization_sources;
      if (use_primary_clusters_for_hit)
      {
        std::cout << " primary_cluster_mean " << primary_cluster_mean;
      }
      else
      {
        std::cout << " n_electrons " << n_electrons;
      }
      std::cout
          << " entry z " << hiter->second->get_z(0) << " exit z "
          << hiter->second->get_z(1) << " avg z"
          << (hiter->second->get_z(0) + hiter->second->get_z(1)) / 2.0
          << std::endl;
    }

    if (n_ionization_sources == 0)
    {
      continue;
    }

    if (Verbosity() > 100)
    {
      std::cout << std::endl
                << "electron drift: g4hit " << hiter->first
                << " created ionization sources: " << n_ionization_sources;
      if (!use_primary_clusters_for_hit)
      {
        std::cout << " from " << eion * 1000000 << " keV";
      }
      std::cout << std::endl;
      std::cout << " entry x,y,z = " << hiter->second->get_x(0) << "  "
                << hiter->second->get_y(0) << "  " << hiter->second->get_z(0)
                << " radius " << sqrt(pow(hiter->second->get_x(0), 2) + pow(hiter->second->get_y(0), 2)) << std::endl;
      std::cout << " exit x,y,z = " << hiter->second->get_x(1) << "  "
                << hiter->second->get_y(1) << "  " << hiter->second->get_z(1)
                << " radius " << sqrt(pow(hiter->second->get_x(1), 2) + pow(hiter->second->get_y(1), 2)) << std::endl;
    }

    int notReachingReadout = 0;
    //    int notInAcceptance = 0;
    unsigned int ionization_source = 0;
    unsigned int cluster_electrons_remaining = 0;
    double f = 0.0;
    PHG4TpcDistortion::GarfieldTransportSample transport;
    auto transport_status = PHG4TpcDistortion::GarfieldTransportQueryStatus::Invalid;
    bool transport_cached = false;
    for (unsigned int i = 0;
         ionization_source < n_ionization_sources ||
         cluster_electrons_remaining > 0;
         ++i)
    {
      if (cluster_electrons_remaining == 0)
      {
        transport_cached = false;
        unsigned int cluster_size = 1;
        if (use_primary_clusters_for_hit)
        {
          const double cluster_size_random =
              gsl_ran_flat(RandomGenerator.get(), 0.0, 1.0);
          cluster_size = m_primaryIonizationModel->sample_cluster_size(
              cluster_size_random);
          n_electrons += cluster_size;
        }

        // Choose one creation point uniformly along the stored step chord.
        // Every electron in this primary cluster shares this f value.
        f = gsl_ran_flat(RandomGenerator.get(), 0.0, 1.0);
        cluster_electrons_remaining = cluster_size;
        ++ionization_source;
      }
      --cluster_electrons_remaining;

      const double x_start_glob = hiter->second->get_x(0) + f * (hiter->second->get_x(1) - hiter->second->get_x(0));
      const double y_start_glob = hiter->second->get_y(0) + f * (hiter->second->get_y(1) - hiter->second->get_y(0));
      const double z_start_glob = hiter->second->get_z(0) + f * (hiter->second->get_z(1) - hiter->second->get_z(0));
      const double t_start = hiter->second->get_t(0) + f * (hiter->second->get_t(1) - hiter->second->get_t(0));

      Acts::Vector3 start_glob(x_start_glob, y_start_glob, z_start_glob);
      Acts::Vector3 start = m_tGeometry->transformTpcWorldToEnvelope(start_glob); // we drift in tpc envelope coords, where E is in the z direction

      const double x_start = start.x();
      const double y_start = start.y();
      const double z_start = start.z();
      /*
      std::cout << " xg " << x_start_glob << " x " << x_start
		<<" yg " << y_start_glob << " y " << y_start
		<<" zg " << z_start_glob << " z " << z_start << std::endl;
      */
      unsigned int side = 0;
      if (z_start > 0)
      {
        side = 1;
      }

      const double radstart = std::sqrt(square(x_start) + square(y_start));
      const double phistart = std::atan2(y_start, x_start);
      if (use_forward_transport)
      {
        // Electrons in one primary cluster share the undiffused source point.
        if (!transport_cached)
        {
          transport_status = m_distortionMap->query_garfield_transport(radstart, phistart, z_start, transport);
          transport_cached = true;
          if (transport_status == PHG4TpcDistortion::GarfieldTransportQueryStatus::DiscardedByLutPolicy)
          {
            ++m_garfield_policy_discarded_queries;
          }
        }
        if (transport_status == PHG4TpcDistortion::GarfieldTransportQueryStatus::OutsideDriftVolume)
        {
          ++notReachingReadout;
          continue;
        }
        if (transport_status == PHG4TpcDistortion::GarfieldTransportQueryStatus::DiscardedByLutPolicy)
        {
          // Every electron sharing this source is skipped, while its cached
          // transport decision is counted only once.
          ++m_garfield_policy_discarded_electrons;
          ++notReachingReadout;
          continue;
        }
        if (transport_status != PHG4TpcDistortion::GarfieldTransportQueryStatus::Success)
        {
          std::cerr << Name() << ": invalid Garfield forward-LUT query at "
                    << radstart << ", " << phistart << ", " << z_start << std::endl;
          return abort_event();
        }
        if (transport.reach != PHG4TpcDistortion::ReachCellClass::AllReach)
        {
          // Physical losses and unresolved mixed cells do not interpolate.
          ++notReachingReadout;
          continue;
        }
      }

      // The diffusion coefficient specifies the Gaussian width in each
      // transverse axis. A Gaussian radius at a random angle would give
      // x and y widths smaller by sqrt(2), with non-Gaussian distributions.
      const double transverse_sigma = diffusion_trans * std::sqrt(tpc_length / 2. - std::abs(z_start));
      const double diffusion_x = gsl_ran_gaussian(RandomGenerator.get(), transverse_sigma);
      const double diffusion_y = gsl_ran_gaussian(RandomGenerator.get(), transverse_sigma);
      const double added_smear_x = gsl_ran_gaussian(RandomGenerator.get(), added_smear_sigma_trans);
      const double added_smear_y = gsl_ran_gaussian(RandomGenerator.get(), added_smear_sigma_trans);

      const double t_path = use_forward_transport
                                ? transport.drift_time_ns
                                : (tpc_length / 2. - std::abs(z_start)) / layergeom->get_drift_velocity_sim();
      const double t_sigma = diffusion_long * sqrt(tpc_length / 2. - std::abs(z_start)) / layergeom->get_drift_velocity_sim();
      const double rantime =
          gsl_ran_gaussian(RandomGenerator.get(), t_sigma) +
	gsl_ran_gaussian(RandomGenerator.get(), added_smear_sigma_long) / layergeom->get_drift_velocity_sim();
      double t_final = t_start + t_path + rantime;

      if (t_final < min_time || t_final > max_time || (use_forward_transport && !std::isfinite(t_final)))
      {
        continue;
      }

      double z_final;
      if (z_start < 0)
      {
        z_final = -tpc_length / 2. + t_final * layergeom->get_drift_velocity_sim();
      }
      else
      {
        z_final = tpc_length / 2. - t_final * layergeom->get_drift_velocity_sim();
      }

      double mean_x = x_start;
      double mean_y = y_start;
      double r_distortion = 0.0;
      double phi_distortion = 0.0;
      double z_distortion = 0.0;
      if (use_forward_transport)
      {
        r_distortion = transport.delta_r_cm;
        phi_distortion = transport.delta_rphi_cm / radstart;
        const double endpoint_radius = radstart + r_distortion;
        const double endpoint_phi = phistart + phi_distortion;
        mean_x = endpoint_radius * std::cos(endpoint_phi);
        mean_y = endpoint_radius * std::sin(endpoint_phi);
        if (do_ElectronDriftQAHistos)
        {
          // Mean time-derived z shift, excluding creation time and diffusion.
          const double nominal_time = (tpc_length / 2.0 - std::abs(z_start)) / layergeom->get_drift_velocity_sim();
          z_distortion = (z_start < 0.0 ? 1.0 : -1.0) * (t_path - nominal_time) * layergeom->get_drift_velocity_sim();
        }
      }

      // Apply the same per-electron diffusion and smearing to either mean endpoint.
      double x_final = mean_x + diffusion_x + added_smear_x;
      double y_final = mean_y + diffusion_y + added_smear_y;
      double rad_final = std::sqrt(square(x_final) + square(y_final));
      double phi_final = std::atan2(y_final, x_final);

      if (do_ElectronDriftQAHistos)
      {
        z_startmap->Fill(z_start, radstart);
        // Isolate diffusion and smearing from either distortion model.
        const double x_diffused = x_start + diffusion_x + added_smear_x;
        const double y_diffused = y_start + diffusion_y + added_smear_y;
        deltaphinodist->Fill(phistart, std::remainder(std::atan2(y_diffused, x_diffused) - phistart, 2. * M_PI));
        deltarnodist->Fill(radstart, std::sqrt(square(x_diffused) + square(y_diffused)) - radstart);
      }

      if (m_distortionMap && !use_forward_transport)
      {
        // zhangcanyu
        const double reaches = m_distortionMap->get_reaches_readout(radstart, phistart, z_start);
        if (reaches < thresholdforreachesreadout)
        {
          notReachingReadout++;
          continue;
        }

        r_distortion = m_distortionMap->get_r_distortion(radstart, phistart, z_start);
        phi_distortion = m_distortionMap->get_rphi_distortion(radstart, phistart, z_start) / radstart;
        z_distortion = m_distortionMap->get_z_distortion(radstart, phistart, z_start);

        rad_final += r_distortion;
        phi_final += phi_distortion;
        z_final += z_distortion;
        if (z_start < 0)
        {
          t_final = (z_final + tpc_length / 2.0) / layergeom->get_drift_velocity_sim();
        }
        else
        {
          t_final = (tpc_length / 2.0 - z_final) / layergeom->get_drift_velocity_sim();
        }

        x_final = rad_final * std::cos(phi_final);
        y_final = rad_final * std::sin(phi_final);

        //	if(i < 1)
        //{std::cout << " electron " << i << " r_distortion " << r_distortion << " phi_distortion " << phi_distortion << " rad_final " << rad_final << " phi_final " << phi_final << " r*dphi distortion " << rad_final * phi_distortion << " z_distortion " << z_distortion << std::endl;}
      }

      if (do_ElectronDriftQAHistos && m_distortionMap)
      {
        deltarnodiff->Fill(radstart, r_distortion);
        deltaphinodiff->Fill(phistart, phi_distortion);
        deltaphivsRnodiff->Fill(radstart, phi_distortion);
        deltaRphinodiff->Fill(radstart, radstart * phi_distortion);
        hitmapstart->Fill(x_start, y_start);
        hitmapend->Fill(x_final, y_final);
        hitmapstart_z->Fill(z_start, radstart);
        hitmapend_z->Fill(z_final, rad_final);
        deltar->Fill(radstart, rad_final - radstart);
        deltaphi->Fill(phistart, std::remainder(phi_final - phistart, 2.0 * M_PI));
        deltaz->Fill(z_start, z_distortion);
      }

      // remove electrons outside of our acceptance. Careful though, electrons from just inside 30 cm can contribute in the 1st active layer readout, so leave a little margin
      if (rad_final < min_active_radius - 2.0 || rad_final > max_active_radius + 1.0)
      {
        //        notInAcceptance++;
        continue;
      }

      if (Verbosity() > 1000)
      //      if(i < 1)
      {
        std::cout << "electron " << i << " g4hitid " << hiter->first << " f " << f << std::endl;
        std::cout << "radstart " << radstart << " x_start: " << x_start
                  << ", y_start: " << y_start
                  << ",z_start: " << z_start
                  << " t_start " << t_start
                  << " t_path " << t_path
                  << " t_sigma " << t_sigma
                  << " rantime " << rantime
                  << std::endl;

        std::cout << "       rad_final " << rad_final << " x_final " << x_final
                  << " y_final " << y_final
                  << " z_final " << z_final << " t_final " << t_final
                  << " zdiff " << z_final - z_start << std::endl;
      }

      if (Verbosity() > 0)
      {
        assert(nt);
        nt->Fill(ihit, t_start, t_final, t_sigma, rad_final, z_start, z_final);
      }
      padplane->MapToPadPlane(truth_clusterer, single_hitsetcontainer.get(),
                              temp_hitsetcontainer.get(), hittruthassoc, x_final, y_final, t_final,
                              side, hiter, ntpad, nthit);
    }  // end loop over electrons for this g4hit

    if (do_ElectronDriftQAHistos)
    {
      ratioElectronsRR->Fill((double) (n_electrons - notReachingReadout) / n_electrons);
    }

    TrkrHitSetContainer::ConstRange single_hitset_range = single_hitsetcontainer->getHitSets(TrkrDefs::TrkrId::tpcId);
    for (TrkrHitSetContainer::ConstIterator single_hitset_iter = single_hitset_range.first;
         single_hitset_iter != single_hitset_range.second;
         ++single_hitset_iter)
    {
      // we have an itrator to one TrkrHitSet for the Tpc from the single_hitsetcontainer
      TrkrDefs::hitsetkey node_hitsetkey = single_hitset_iter->first;
      const unsigned int layer = TrkrDefs::getLayer(node_hitsetkey);
      const int sector = TpcDefs::getSectorId(node_hitsetkey);
      const int side = TpcDefs::getSide(node_hitsetkey);

      if (Verbosity() > 8)
      {
        std::cout << " hitsetkey " << node_hitsetkey << " layer " << layer << " sector " << sector << " side " << side << std::endl;
      }
      // get all of the hits from the single hitset
      TrkrHitSet::ConstRange single_hit_range = single_hitset_iter->second->getHits();
      for (TrkrHitSet::ConstIterator single_hit_iter = single_hit_range.first;
           single_hit_iter != single_hit_range.second;
           ++single_hit_iter)
      {
        TrkrDefs::hitkey single_hitkey = single_hit_iter->first;

        // Add the hit-g4hit association
        // no need to check for duplicates, since the hit is new
        hittruthassoc->addAssoc(node_hitsetkey, single_hitkey, hiter->first);
        if (Verbosity() > 100)
        {
          std::cout << "        adding assoc for node_hitsetkey " << node_hitsetkey << " single_hitkey " << single_hitkey << " g4hitkey " << hiter->first << std::endl;
        }
      }
    }

    if (dump_counter >= dump_interval)
    {
      flush_temp_hitsets();
      dump_counter = 0;
    }

    ++ihit;

    single_hitsetcontainer->Reset();

  }  // end loop over g4hits

  // A hit near the end of the event can be followed only by G4 hits rejected
  // by an early-continue condition above. Flush unconditionally so accepted
  // charge is neither dropped nor carried into the next event.
  flush_temp_hitsets();

  if (truth_track)
  {
    truth_clusterer.cluster_hits(truth_track);
  }
  truth_clusterer.clear_hitsetkey_cnt();

  if (Verbosity() > 20)
  {
    std::cout << "From PHG4TpcElectronDrift: hitsetcontainer printout at end:" << std::endl;
    // We want all hitsets for the Tpc
    TrkrHitSetContainer::ConstRange hitset_range = hitsetcontainer->getHitSets(TrkrDefs::TrkrId::tpcId);
    for (TrkrHitSetContainer::ConstIterator hitset_iter = hitset_range.first;
         hitset_iter != hitset_range.second;
         ++hitset_iter)
    {
      // we have an itrator to one TrkrHitSet for the Tpc from the trkrHitSetContainer
      TrkrDefs::hitsetkey hitsetkey = hitset_iter->first;
      const unsigned int layer = TrkrDefs::getLayer(hitsetkey);
      if (layer != print_layer)
      {
        continue;
      }
      const int sector = TpcDefs::getSectorId(hitsetkey);
      const int side = TpcDefs::getSide(hitsetkey);

      std::cout << "PHG4TpcElectronDrift: hitset with key: " << hitsetkey << " in layer " << layer << " with sector " << sector << " side " << side << std::endl;

      // get all of the hits from this hitset
      TrkrHitSet *hitset = hitset_iter->second;
      TrkrHitSet::ConstRange hit_range = hitset->getHits();
      for (TrkrHitSet::ConstIterator hit_iter = hit_range.first;
           hit_iter != hit_range.second;
           ++hit_iter)
      {
        TrkrDefs::hitkey hitkey = hit_iter->first;
        TrkrHit *tpchit = hit_iter->second;
        std::cout << "      hitkey " << hitkey << " pad " << TpcDefs::getPad(hitkey) << " z bin " << TpcDefs::getTBin(hitkey)
                  << "  energy " << tpchit->getEnergy() << std::endl;
      }
    }
  }

  if (Verbosity() > 1000)
  {
    std::cout << "From PHG4TpcElectronDrift: hittruthassoc dump:" << std::endl;
    hittruthassoc->identify();

    hittruthassoc->identify();
  }

  ++event_num;  // if doing more than one event, event_num will be incremented.

  if (Verbosity() > 500)
  {
    std::cout << " TruthTrackContainer results at end of event in PHG4TpcElectronDrift::process_event " << std::endl;
    truthtracks->identify();
  }

  if (Verbosity() > 800)
  {
    truth_clusterer.print(truthtracks);
    truth_clusterer.print_file(truthtracks, "drift_clusters.txt");
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int PHG4TpcElectronDrift::End(PHCompositeNode * /*topNode*/)
{
  if (m_distortionMap && m_distortionMap->application_mode() == PHG4TpcDistortion::ApplicationMode::GarfieldFullTransport)
  {
    m_distortionMap->print_garfield_transport_summary(std::cout);
    std::cout << Name() << ": Garfield policy-discarded queries=" << m_garfield_policy_discarded_queries
              << " electrons=" << m_garfield_policy_discarded_electrons << std::endl;
  }
  if (Verbosity() > 0)
  {
    assert(m_outf);
    assert(nt);
    assert(ntpad);
    assert(nthit);
    assert(ntfinalhit);

    m_outf->cd();
    nt->Write();
    ntpad->Write();
    nthit->Write();
    ntfinalhit->Write();
    m_outf->Close();
  }
  if (do_ElectronDriftQAHistos)
  {
    EDrift_outf.reset(new TFile("ElectronDriftQA.root", "recreate"));
    EDrift_outf->cd();
    deltar->Write();
    deltaphi->Write();
    deltaz->Write();
    deltarnodist->Write();
    deltaphinodist->Write();
    deltarnodiff->Write();
    deltaphinodiff->Write();
    deltaRphinodiff->Write();
    deltaphivsRnodiff->Write();
    hitmapstart->Write();
    hitmapend->Write();
    hitmapstart_z->Write();
    hitmapend_z->Write();
    z_startmap->Write();
    ratioElectronsRR->Write();
    EDrift_outf->Close();
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

void PHG4TpcElectronDrift::set_seed(const unsigned int seed)
{
  gsl_rng_set(RandomGenerator.get(), seed);
}

void PHG4TpcElectronDrift::SetDefaultParameters()
{
  // longitudinal diffusion for 50:50 Ne:CF4 is 0.012, transverse is 0.004, drift velocity is 0.008
  // longitudinal diffusion for 60:40 Ar:CF4 is 0.012, transverse is 0.004, drift velocity is 0.008 (chosen to be the same at 50/50 Ne:CF4)
  // longitudinal diffusion for 65:25:10 Ar:CF4:N2 is 0.013613, transverse is 0.005487, drift velocity is 0.006965
  // longitudinal diffusion for 75:20:05 Ar:CF4:i-C4H10 is 0.014596, transverse is 0.005313, drift velocity is 0.007550

  set_default_double_param("diffusion_long", 0.014596);   // cm/SQRT(cm)
  set_default_double_param("diffusion_trans", 0.005313);  // cm/SQRT(cm)
  set_default_double_param("Ne_frac", 0.00);
  set_default_double_param("Ar_frac", 0.75);
  set_default_double_param("CF4_frac", 0.20);
  set_default_double_param("N2_frac", 0.00);
  set_default_double_param("isobutane_frac", 0.05);
  set_default_double_param("min_active_radius", 30.);        // cm
  set_default_double_param("max_active_radius", 78.);        // cm

  // These are purely fudge factors, used to increase the resolution to 150 microns and 500 microns, respectively
  // override them from the macro to get a different resolution
  set_default_double_param("added_smear_trans", 0.0);  // cm (used to be 0.085 before sims got better)
  set_default_double_param("added_smear_long", 0.0);   // cm (used to be 0.105 before sims got better)

  return;
}

void PHG4TpcElectronDrift::setTpcDistortion(PHG4TpcDistortion *distortionMap)
{
  m_distortionMap.reset(distortionMap);
}

void PHG4TpcElectronDrift::registerPadPlane(PHG4TpcPadPlane *inpadplane)
{
  if (Verbosity())
  {
    std::cout << "Registering padplane " << std::endl;
  }
  padplane.reset(inpadplane);
  padplane->Detector(Detector());
  padplane->UpdateInternalParameters();
  if (Verbosity())
  {
    std::cout << "padplane registered and parameters updated" << std::endl;
  }

  return;
}

void PHG4TpcElectronDrift::set_flag_threshold_distortion(bool setflag, float setthreshold)
{
  std::cout << std::format("The logical status of threshold is now {}! and the value is set to {}", setflag, setthreshold)
            << std::endl
            << std::endl
            << std::endl;
  do_getReachReadout = setflag;
  thresholdforreachesreadout = setthreshold;
}
