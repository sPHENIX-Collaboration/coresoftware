#ifndef KFPARTICLESPHENIX_KFPARTICLECONFIG_H
#define KFPARTICLESPHENIX_KFPARTICLECONFIG_H

#include <limits>
#include <string>
#include <utility>
#include <vector>

// Configuration for KFParticle, as plain read-only data.
// KFParticle_sPHENIX owns the only writable instance (a private member, set through its setters).
// Every other class holds a private const reference to it, so there the fields can be read but not written.
struct KFParticle_Config
{
  int verbosity = 0;  // copy of SubsysReco::Verbosity(), taken in KFParticle_sPHENIX::Init

  // Decay definition: decayDescriptor is set by the user; the rest is filled from it by parseDecayDescriptor in Init.
  std::string decayDescriptor;
  std::string motherName;
  bool hasIntermediates = false;
  int numTracks = 0;
  int numIntermediateStates = 0;
  std::vector<int> numTracksFromIntermediate;  // one entry per intermediate
  int numTracksFromMother = 0;                 // final-state tracks not from an intermediate
  std::vector<std::string> intermediateNames;  // one entry per intermediate
  std::vector<int> intermediateCharges;        // parallel to intermediateNames
  std::vector<std::string> daughterNames;      // one entry per final-state track
  std::vector<int> daughterCharges;            // parallel to daughterNames
  bool chargeConjugate = false;

  // DST output
  bool saveDST = false;
  bool writeTrackContainer = true;
  bool writeParticleContainer = true;
  std::string containerName;

  // PID (dE/dx)
  bool usePID = false;
  bool useLocalPIDFile = false;
  std::string localPIDFilename;
  float dEdxBandWidth = 0.2;  // accepted fraction around the expected dE/dx

  // nTuple output
  bool saveOutput = true;
  std::string outputName = "outputData.root";
  bool lightweightNTuple = false;        // reduced set of branches
  bool lightweightNTupleToQA = false;    // reduced nTuple registered with the QA histogram manager instead of a file
  std::string qaTreePath = "DecayTree";  // its name (dir/name) there; KFParticle_sPHENIX::Init sets "<module name>/DecayTree"
  bool truthMatching = false;
  bool triggerInfo = false;
  bool detectorInfo = false;
  bool detailedTracking = true;  // residuals, layers and sensor IDs, when detectorInfo is on
  bool caloInfo = false;
  bool detailedCalorimetry = false;     // EMCal projection and cluster position, chi2, nTowers, when caloInfo is on
  bool calo5x5CellInfo = false;         // towers in the 5x5 cell around the matched EMCal cluster, when caloInfo is on
  bool requireTrackEMCalMatch = false;  // only fill candidates whose tracks all match an EMCal cluster
  bool allPVInfo = false;
  bool useCentrality = false;
  bool dEdxInfo = false;

  // Input node: the name to read and, if it is missing, the fallbacks to try in order. Read through KFParticle_util::getNode
  struct NodeName
  {
    std::string name;
    std::vector<std::string> fallbacks;
  };

  // Input nodes and primary vertex source. Required, no fallback: InitRun aborts if one is missing (a fake PV needs only the track map)
  NodeName trackMapNode{"SvtxTrackMap", {}};  // also the map the DST output copies tracks from
  NodeName vertexMapNode{"SvtxVertexMap", {}};
  NodeName mbdVertexMapNode{"MbdVertexMap", {}};        // with useMbdVertex
  NodeName globalVertexMapNode{"GlobalVertexMap", {}};  // unless dontUseGlobalVertex
  bool useMbdVertex = false;                            // MBD vertex instead of the silicon (SVTX) vertex
  bool dontUseGlobalVertex = false;                     // read the MBD or SVTX vertex map directly instead of the GlobalVertexMap

  // Nodes read by the optional features (dE/dx, truth, detector, calo and trigger info, event info, centrality).
  // Fallbacks start with the node's default name. InitRun warns once if a node is missing, or if a custom name is
  // missing and a fallback is read instead.
  NodeName clusterMapNode{"TRKR_CLUSTER", {"TRKR_CLUSTER", "TRKR_CLUSTER_SEED"}};
  NodeName actsGeometryNode{"ActsGeometry", {"ActsGeometry"}};
  NodeName tpcGeometryNode{"TPCGEOMCONTAINER", {"TPCGEOMCONTAINER"}};
  NodeName siliconSeedNode{"SiliconTrackSeedContainer", {"SiliconTrackSeedContainer"}};
  NodeName tpcSeedNode{"TpcTrackSeedContainer", {"TpcTrackSeedContainer"}};
  NodeName truthParticleMapNode{"SvtxPHG4ParticleMap", {"SvtxPHG4ParticleMap"}};
  NodeName truthInfoNode{"G4TruthInfo", {"G4TruthInfo"}};
  NodeName hepMCEventMapNode{"PHHepMCGenEventMap", {"PHHepMCGenEventMap"}};
  NodeName gl1Node{"GL1RAWHIT", {"GL1RAWHIT", "GL1Packet"}};
  NodeName triggerRunInfoNode{"TriggerRunInfo", {"TriggerRunInfo"}};
  NodeName eventHeaderNode{"EventHeader", {"EventHeader"}};
  NodeName centralityNode{"CentralityInfo", {"CentralityInfo"}};
  NodeName emcalClusterNode{"CLUSTERINFO_CEMC", {"CLUSTERINFO_CEMC"}};
  NodeName emcalGeometryNode{"TOWERGEOM_CEMC", {"TOWERGEOM_CEMC"}};
  NodeName emcalTowerNode{"TOWERINFO_CALIB_CEMC", {"TOWERINFO_CALIB_CEMC"}};
  NodeName ihcalClusterNode{"CLUSTER_HCALIN", {"CLUSTER_HCALIN"}};
  NodeName ihcalGeometryNode{"TOWERGEOM_HCALIN", {"TOWERGEOM_HCALIN"}};
  NodeName ihcalTowerNode{"TOWERINFO_CALIB_HCALIN", {"TOWERINFO_CALIB_HCALIN"}};
  NodeName ohcalClusterNode{"CLUSTER_HCALOUT", {"CLUSTER_HCALOUT"}};
  NodeName ohcalGeometryNode{"TOWERGEOM_HCALOUT", {"TOWERGEOM_HCALOUT"}};
  NodeName ohcalTowerNode{"TOWERINFO_CALIB_HCALOUT", {"TOWERINFO_CALIB_HCALOUT"}};

  // Track selection (KFParticle_candidateSelection::isGoodTrack and the track-quality check before it)
  float trackMinPt = 0;
  float trackMaxPt = 5e3;
  float trackMaxPtChi2 = std::numeric_limits<float>::max();
  float trackMinPVDCAXY = -100;      // minimum over the PVs in the track's bunch crossing
  float trackMinPVDCAStdDevXY = -1;  // XY significance
  float trackMinPVDCA = -1;
  float trackMinPVDCAStdDev = -1;  // 3D: chi2 units (9 = 3 sigma)
  float trackMaxChi2nDOF = 100;
  int minMVTXStates = 3;  // track states, although the setters say hits
  int minINTTStates = 1;
  int minTPCStates = 20;
  int minTPOTStates = 0;
  bool useTPCOnlyTracks = false;  // skip the MVTX/INTT/TPOT minimums and reject tracks with MVTX or INTT states

  // Vertex combination: applied to every track pair and N-prong vertex (findTwoProngs, findNProngs)
  float maxDaughterDCA = 0.5;
  float maxDaughterDCAXY = 1;
  float maxVertexChi2nDOF = 20;
  float minRadialSV = -1;

  // Mother selection (buildMother, constrainToVertex); the intermediates have their own vectors
  float motherMinMass = 0;  // with the default 0-0 window nothing passes: a decay needs a mass range
  float motherMaxMass = 0;
  float motherMinPt = 0;
  float motherMaxVertexVolume = std::numeric_limits<float>::max();
  float motherMinDecayTime = -std::numeric_limits<float>::max();  // [ps]
  float motherMaxDecayTime = std::numeric_limits<float>::max();
  float motherMinDecayTimeXY = -1000;
  float motherMaxDecayTimeXY = std::numeric_limits<float>::max();
  float motherMinDecayLength = -std::numeric_limits<float>::max();  // [cm]
  float motherMaxDecayLength = std::numeric_limits<float>::max();
  float motherMinDecayLengthXY = -1000;
  float motherMaxDecayLengthXY = std::numeric_limits<float>::max();
  float motherMinDecayTimeSignificance = -1;
  float motherMinDecayLengthSignificance = -1;
  float motherMinDecayLengthSignificanceXY = -1;
  float motherMinFDChi2 = 0;
  float motherMinDIRA = -1.01;  // just outside [-1, 1], so every value passes by default
  float motherMaxDIRA = 1.01;
  float motherMinDIRAXY = -1;
  float motherMaxDIRAXY = 1;
  float motherMaxPVDCA = std::numeric_limits<float>::max();
  float motherMaxPVDCAStdDev = std::numeric_limits<float>::max();  // 3D: chi2 units (9 = 3 sigma)
  float motherMaxPVDCAXY = std::numeric_limits<float>::max();
  float motherMaxPVDCAStdDevXY = std::numeric_limits<float>::max();

  // Intermediate selection: one entry per intermediate, in decay-descriptor order. The min pT setter replaces the list;
  // the mass range, min DIRA, min FD chi2, max vertex volume and PV DCA setters append (one call per intermediate works).
  // Init pads a list shorter than the number of intermediates with values that don't cut, so the [intermediate]
  // reads are in range.
  std::vector<std::pair<float, float>> intermediateMassRange;
  std::vector<float> intermediateMinPt;
  std::vector<float> intermediateMinDIRA;
  std::vector<float> intermediateMinFDChi2;
  std::vector<float> intermediateMaxVertexVolume;
  // (min, max) decay length [cm] / decay time [ps] from the mother decay vertex; replaces.
  // Size-checked: an intermediate with no entry is not cut on
  std::vector<std::pair<float, float>> intermediateDecayLengthRange;
  std::vector<std::pair<float, float>> intermediateDecayLengthRangeXY;
  std::vector<std::pair<float, float>> intermediateDecayTimeRange;
  std::vector<std::pair<float, float>> intermediateDecayTimeRangeXY;
  // PV DCA windows, read by getCandidateDecay
  std::vector<float> intermediateMinPVDCA;
  std::vector<float> intermediateMaxPVDCA;
  std::vector<float> intermediateMinPVDCAStdDev;  // 3D: chi2 units (9 = 3 sigma)
  std::vector<float> intermediateMaxPVDCAStdDev;
  std::vector<float> intermediateMinPVDCAXY;
  std::vector<float> intermediateMaxPVDCAXY;
  std::vector<float> intermediateMinPVDCAStdDevXY;
  std::vector<float> intermediateMaxPVDCAStdDevXY;
  bool constrainIntermediateMasses = false;  // build the mother with each intermediate at its PDG mass instead of its fitted mass

  // Vertexing and candidate selection
  bool constrainToPrimaryVertex = false;
  bool selectMotherByMassError = true;      // best candidate = smallest mass error; false = closest to its PV (only with the PV constraint, mother only)
  bool useFakePrimaryVertex = false;        // use one fake PV (createFakePV) instead of the vertex map
  bool extrapolateTracksToSV = true;        // set each daughter's production vertex to the candidate's decay vertex
  bool allowZeroMassTracks = false;         // otherwise a daughter with mass 0 fails the candidate
  bool use2DMatching = false;               // best-candidate PV association uses the XY deviation (selectBestCombination)
  bool bunchCrossingZeroOnly = false;       // only tracks with crossing 0
  bool useOrderedProngCombinations = true;  // see the setter for the speed/acceptance trade-off
  // Bunch-crossing requirement between the tracks of a combination (findTwoProngs, buildMother)
  enum class BunchCrossingMode
  {
    Any,   // no requirement
    Same,  // all tracks from the same crossing
    Mixed  // tracks from different crossings (mixed-event sample)
  };
  BunchCrossingMode bunchCrossingMode = BunchCrossingMode::Same;
  bool requireTrackVertexBunchCrossingMatch = false;  // tracks and PV from the same crossing (with the PV constraint); ignored in Mixed mode

  // Magnetic field
  std::string magFieldFile = "FIELDMAP_TRACKING";  // file path or CDB tag; getField() replaces a tag with the resolved path

  // Track state at each calorimeter: the one PHActsTrackProjection named (CEMC, HCALIN, HCALOUT), whatever radius it
  // used, else the state at the radius below. Off: by the radius only (the old lookup).
  // DEPRECATED: the radius lookup (off, and the fallback for unnamed states) will be removed at a later date
  bool caloStateByName = true;

  // Track-EMCal matching
  // Radius of the track state, used in dr = sqrt((R*dphi)^2 + dz^2) and to find the state when it has no name
  // (productions from before PHActsTrackProjection named its calorimeter states) or caloStateByName is off
  float emcalRadius = 100.70;
  float emcalEnergyLowCut = 0.2;  // minimum cluster energy
  float emcalDPhiCutLow = -0.15;
  float emcalDPhiCutHigh = 0.15;
  float emcalDZCutLow = -10;
  float emcalDZCutHigh = 10;

  // Track-HCal matching. TowerScan: the tower the track points at, then its 4 side neighbours, then the 4 diagonal
  // ones; the energy cut is the tower threshold and the dphi/dz windows are not used. Cluster: the EMCal method
  // (kept to compare with); its dphi and dz windows are not tuned for the HCals yet (same values as the EMCal ones)
  enum class HcalMatchMethod
  {
    TowerScan,
    Cluster
  };
  HcalMatchMethod hcalMatchMethod = HcalMatchMethod::TowerScan;
  float ihcalRadius = 115;  // as emcalRadius (115 is the CaloGeomMapping value)
  float ihcalEnergyLowCut = 0.01;
  float ihcalDPhiCutLow = -0.15;
  float ihcalDPhiCutHigh = 0.15;
  float ihcalDZCutLow = -10;
  float ihcalDZCutHigh = 10;
  float ohcalRadius = 177.423;  // as emcalRadius
  float ohcalEnergyLowCut = 0.01;
  float ohcalDPhiCutLow = -0.15;
  float ohcalDPhiCutHigh = 0.15;
  float ohcalDZCutLow = -10;
  float ohcalDZCutHigh = 10;
};

#endif  // KFPARTICLESPHENIX_KFPARTICLECONFIG_H
