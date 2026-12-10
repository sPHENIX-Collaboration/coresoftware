#include "Tpc_PolyClusterizer.h"

#include "IdealPadMap.h"
#include "TpcCrossingDecision.h"
#include "TpcCrossingDecisionContainer.h"
#include "Tpc_AssembledTrack.h"
#include "Tpc_AssembledTrackContainer.h"
#include "Tpc_PolyClusterContainerv1.h"
#include "Tpc_PolyClusterv1.h"

#include "TpcClusterdxMapv1.h"

#include <cdbobjects/CDBTTree.h>
#include <fun4all/Fun4AllReturnCodes.h>

#include <ffamodules/CDBInterface.h>
#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>
#include <phool/RunnumberRange.h>
#include <phool/getClass.h>
#include <phool/recoConsts.h>

#include <trackbase/TpcDefs.h>
#include <trackbase/TrkrDefs.h>
#include <trackbase/TrkrHit.h>
#include <trackbase/TrkrHitSet.h>
#include <trackbase/TrkrHitSetContainer.h>

#include <tpcconditions/TpcConditions.h>

#include <g4detectors/PHG4CylinderGeom.h>  // for PHG4CylinderGeom
#include <g4detectors/PHG4CylinderGeomContainer.h>
#include <g4detectors/PHG4TpcGeom.h>
#include <g4detectors/PHG4TpcGeomContainer.h>
#include <trackbase/ActsGeometry.h>

#include <TPolyLine3D.h>
#include <phgarfield/PHGarfield.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <vector>
#include <format>

namespace
{
  constexpr unsigned int FirstLayer = 7;
  constexpr unsigned int LastLayer = 54;
  constexpr unsigned int NLayers = LastLayer - FirstLayer + 1;
  constexpr unsigned int NSides = 2;
  constexpr unsigned int NSectors = 12;
  constexpr double PhiConsistencyTolerance = 1.0e-10;

  constexpr const char* CdbEField2D = "Tpc_PolySeeding_EField";
  constexpr const char* CdbEField3DSide0 = "Tpc_PolySeeding_EField3D_Side0";
  constexpr const char* CdbEField3DSide1 = "Tpc_PolySeeding_EField3D_Side1";
  constexpr const char* CdbModuleFrames3DSide0 = "Tpc_PolySeeding_ModuleFrames3D_Side0";
  constexpr const char* CdbModuleFrames3DSide1 = "Tpc_PolySeeding_ModuleFrames3D_Side1";
  constexpr const char* CdbKEff = "Tpc_PolyClusterizer_kEff";

  double wrap_phi(double phi)
  {
    while (phi > M_PI)
    {
      phi -= 2.0 * M_PI;
    }
    while (phi <= -M_PI)
    {
      phi += 2.0 * M_PI;
    }
    return phi;
  }

  double unwrap_phi_near(double phi, const double reference)
  {
    while (phi - reference > M_PI)
    {
      phi -= 2.0 * M_PI;
    }
    while (phi - reference <= -M_PI)
    {
      phi += 2.0 * M_PI;
    }
    return phi;
  }

  double clamp_unit(const double value)
  {
    return std::max(0.0, std::min(1.0, value));
  }

  double square(const double value)
  {
    return value * value;
  }

  double phi_sample_fraction(const unsigned int sample)
  {
    if (Tpc_PolyClusterizer::NPhiSamples <= 1U)
    {
      return 0.0;
    }
    return static_cast<double>(sample) / static_cast<double>(Tpc_PolyClusterizer::NPhiSamples - 1U);
  }
}  // namespace

Tpc_PolyClusterizer::Tpc_PolyClusterizer(const std::string& name)
  : SubsysReco(name)
  , m_inputNodeName("TPC_ASSEMBLEDTRACKS")
  , m_outputNodeName("TPC_POLYCLUSTERS")
{
}

Tpc_PolyClusterizer::~Tpc_PolyClusterizer()
{
  delete m_idealPadMap;
  m_idealPadMap = nullptr;
}

bool Tpc_PolyClusterizer::load_cdb_inputs()
{
  auto resolve_file = [this](const std::string& payload, std::string& filename, const bool manual_override) -> bool
  {
    if (manual_override)
    {
      std::cout << Name() << "::load_cdb_inputs - manual override for " << payload << ": " << filename << std::endl;

      if (filename.empty())
      {
        std::cout << Name() << "::load_cdb_inputs - manual filename is empty for " << payload << std::endl;
        return false;
      }

      return true;
    }

    filename = CDBInterface::instance()->getUrl(payload);

    if (filename.empty())
    {
      std::cout << Name() << "::load_cdb_inputs - CDB payload not found: " << payload << std::endl;
      return false;
    }

    std::cout << Name() << "::load_cdb_inputs - loaded " << payload << " from CDB: " << filename << std::endl;
    return true;
  };

  bool ok = true;

  if (m_use2DElectricFieldMap)
  {
    if (!resolve_file(CdbEField2D, m_electricFieldMap, m_electricFieldMapOverride))
    {
      ok = false;
    }
  }
  else
  {
    if (!resolve_file(CdbEField3DSide0, m_field3DSide0, m_field3DSide0Override))
    {
      ok = false;
    }
    if (!resolve_file(CdbEField3DSide1, m_field3DSide1, m_field3DSide1Override))
    {
      ok = false;
    }
  }
  if (!resolve_file(CdbModuleFrames3DSide0, m_framesSide0, m_framesSide0Override))
  {
    ok = false;
  }
  if (!resolve_file(CdbModuleFrames3DSide1, m_framesSide1, m_framesSide1Override))
  {
    ok = false;
  }

  // Read kEff unless both sides were explicitly set from the macro.
  if (!m_kEffSide0Override || !m_kEffSide1Override)
  {
    std::string kefffile;

    if (m_field3DCoefficientFileOverride)
    {
      kefffile = m_field3DCoefficientFile;
      std::cout << Name() << "::load_cdb_inputs - manual kEff coefficient file: " << kefffile << std::endl;
    }
    else
    {
      kefffile = CDBInterface::instance()->getUrl(CdbKEff);
      std::cout << Name() << "::load_cdb_inputs - kEff coefficient file from CDB: " << kefffile << std::endl;
    }

    if (kefffile.empty())
    {
      std::cout << Name() << "::load_cdb_inputs - kEff coefficient file is empty" << std::endl;
      ok = false;
    }
    else
    {
      auto keffcdbtree = std::make_unique<CDBTTree>(kefffile);
      keffcdbtree->LoadCalibrations();

      if (!m_kEffSide0Override)
      {
        m_kEffSide0 = keffcdbtree->GetSingleFloatValue("keffside0");
      }
      if (!m_kEffSide1Override)
      {
        m_kEffSide1 = keffcdbtree->GetSingleFloatValue("keffside1");
      }
    }
  }

  auto keff_source = [this](bool side_override)
  {
    if (side_override)
    {
      return " [manual value]";
    }
    if (m_field3DCoefficientFileOverride)
    {
      return " [manual file]";
    }
    return " [CDB]";
  };

  if (m_useBCOkEffs)
  {
    if (!m_conditions)
    {
      std::cout << Name()
                << "::load_cdb_inputs - WARNING: TpcConditions node not found; "
                << "using unscaled kEff"
                << std::endl;
    }
    else if (!m_conditions->get_ConditionsAvailable())
    {
      std::cout << Name()
                << "::load_cdb_inputs - WARNING: TpcConditions are not available; "
                << "using unscaled kEff"
                << std::endl;
    }
    else
    {
      const double averageSR1 = m_conditions->get_AverageLoadSR1();
      const double averageNR1 = m_conditions->get_AverageLoadNR1();

      std::cout << Name() << "::load_cdb_inputs"
                << " - SR1=" << m_conditions->get_LoadSR1()
                << " avgSR1=" << averageSR1
                << " NR1=" << m_conditions->get_LoadNR1()
                << " avgNR1=" << averageNR1
                << std::endl;
      if (averageSR1 != 0.0 && averageNR1 != 0.0)
      {
        m_kEffSide0 *= m_conditions->get_LoadSR1() / averageSR1;
        m_kEffSide1 *= m_conditions->get_LoadNR1() / averageNR1;
      }
      else
      {
        std::cout << Name() << "::load_cdb_inputs - warning: average SR1 or NR1 is zero, cannot apply BC correction" << std::endl;
      }
    }
  }

  std::cout << Name() << "::load_cdb_inputs - final kEff values: side0 = " << m_kEffSide0 << keff_source(m_kEffSide0Override)
            << ", side1 = " << m_kEffSide1 << keff_source(m_kEffSide1Override) << std::endl;
  return ok;
}

int Tpc_PolyClusterizer::InitRun(PHCompositeNode* topNode)
{
  if (getNodes(topNode) != Fun4AllReturnCodes::EVENT_OK)
  {
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (createNodes(topNode) != Fun4AllReturnCodes::EVENT_OK)
  {
    return Fun4AllReturnCodes::ABORTRUN;
  }

  if(m_useGainCorrectionMap)
    {
      std::cout << "::InitRun Using gain calibration factors from CDB" << std::endl;
      std::string gaincalib = CDBInterface::instance()->getUrl(gaincalibname);
      gain_cdbttree = new CDBTTree(gaincalib);
    }

  Cluster_dx = findNode::getClass<TpcClusterdxMap>(topNode, m_ClusterdxMapName);

  Cluster_dx = findNode::getClass<TpcClusterdxMap>(topNode, m_ClusterdxMapName);
  if (!Cluster_dx)
    {
      std::cerr << Name() << "::InitRun - no " << m_ClusterdxMapName << " node" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
  std::cout << Name() << "::InitRun - Cluster_dx=" << static_cast<void*>(Cluster_dx) << std::endl;

  delete m_idealPadMap;
  m_idealPadMap = new IdealPadMap();
  if (m_idealPadMap->load_from_cdb(Verbosity()) != 0 || !m_idealPadMap->is_loaded())
  {
    std::cerr << Name() << "::InitRun - failed to load IdealPadMap" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // get layer geometry for layer 20.
  auto* layergeom = m_geomContainerTpc->GetLayerCellGeom(20);
  if (!layergeom)
  {
    std::cout << Name() << "::InitRun - missing TPC geometry for layer 20"
              << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  if (!m_usePHGarfieldDefaults && use_survey_geometry)
  {
    // apply survey geometry
    const double rot_x = layergeom->get_rot_x();
    const double rot_y = layergeom->get_rot_y();
    const double rot_z = layergeom->get_rot_z();

    const double place_x = layergeom->get_place_x();
    const double place_y = layergeom->get_place_y();
    const double place_z = layergeom->get_place_z();

    m_tpcMove = {place_x, place_y, place_z};
    m_tpcRotations = {{{rot_x, rot_y, rot_z}, {0.0, 0.0, 0.0}}};
  }

  // update m_startZSouth and m_startZNorth, based on TPC geometry
  m_startZSouth = -(layergeom->get_max_driftlength() + layergeom->get_CM_halfwidth());
  m_startZNorth = layergeom->get_max_driftlength() + layergeom->get_CM_halfwidth();

  // printout
  std::cout << Name() << "::InitRun - m_startZSouth: " << m_startZSouth << " cm" << std::endl;
  std::cout << Name() << "::InitRun - m_startZNorth: " << m_startZNorth << " cm" << std::endl;

  if (!m_usePHGarfieldDefaults)
  {
    if (!load_cdb_inputs())
    {
      std::cout << Name() << "::InitRun - failed to load CDB inputs" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
  }

  m_garfield = nullptr;
  m_ownedGarfield.reset();

  if (m_usePHGarfieldDefaults)
  {
    // Default: use the shared PHGarfield from the node tree, unchanged.
    m_garfield = findNode::getClass<PHGarfield>(topNode, "PHGarfield");
    if (!m_garfield)
    {
      std::cerr << Name() << "::InitRun - PHGarfield node not found. "
                << "Register PHGarfield as a subsystem before " << Name() << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }

    std::cout << Name() << "::InitRun - using shared PHGarfield "
              << static_cast<const void*>(m_garfield)
              << ", nominal field " << m_garfield->GetCMVoltageDefault()
              << " V/cm" << std::endl;

    // The shared instance is not modified here; module-level Garfield setters are ignored.
    if (m_kEffSide0Override || m_kEffSide1Override || m_cmVoltageDefaultOverride ||
        m_electricFieldMapOverride || m_field3DSide0Override || m_field3DSide1Override ||
        m_framesSide0Override || m_framesSide1Override || m_frameChargeScaleOverride ||
        m_tpcGeometryOverride || m_fieldCageVoltageOverride || m_useBCOkEffsOverride ||
        m_useSurveyGeometryOverride || m_field3DCoefficientFileOverride || m_isNonDistortedMC)
    {
      std::cout << Name() << "::InitRun - WARNING: PolyClusterizer Garfield setters are IGNORED "
                << "when using the shared PHGarfield. Configure PHGarfield in the macro, "
                << "or call setUsePHGarfieldDefaults(false) for a private instance." << std::endl;
    }
  }
  else
  {
    // Expert mode: private, fully reconfigured instance (old behavior).
    std::cout << Name()
              << "::InitRun - using PolyClusterizer/manual PHGarfield configuration (private instance)"
              << std::endl;

    m_ownedGarfield = std::make_unique<PHGarfield>(
        Name() + "_PHGarfield", "", m_kEffSide0, m_kEffSide1);

    m_ownedGarfield->SetUseSurveyGeometry(false);
    m_ownedGarfield->SetPublishToNodeTree(false);  // owned here, never shared
    configure_garfield(m_ownedGarfield.get());

    if (m_isNonDistortedMC)
    {
      std::cout << Name()
                << "::InitRun - configuring private PHGarfield for non-distorted MC"
                << std::endl;
      m_ownedGarfield->SetIsNonDistortedMC(true);
    }

    if (m_ownedGarfield->InitRun(topNode) != Fun4AllReturnCodes::EVENT_OK)
    {
      std::cerr << Name() << "::InitRun - PHGarfield InitRun failed" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }

    m_garfield = m_ownedGarfield.get();
  }
  // Non-distorted MC: t0, sampling clock and pedestal of the simulation, unless set in the macro.
  if (m_garfield->GetIsNonDistortedMC())
  {
    if (!m_t0Override)
    {
      m_t0 = m_garfield->GetNonDistortedMCT0Tbins();
    }
    if (!m_tpcAdcClockOverride && layergeom->get_adc_clock() > 0.0)
    {
      m_tpcAdcClock = layergeom->get_adc_clock();
    }
    if (!m_pedestalOverride)
    {
      m_pedestal = kSimPedestalAdc;
    }
    std::cout << Name() << "::InitRun - non-distorted MC: t0=" << m_t0 << " tbins"
              << (m_t0Override ? " [macro]" : "")
              << ", ADC clock=" << m_tpcAdcClock << " ns"
              << (m_tpcAdcClockOverride ? " [macro]" : "") << std::endl;
  }
  std::cout << Name() << "::InitRun - pedestal=" << m_pedestal << " ADC"
            << (m_pedestalOverride ? " [macro]" : "") << std::endl;

  // Per-side run dt0 (time bins), read once.
  m_deltaT0Tbins = {{m_garfield->GetDeltaT0Tbins(0), m_garfield->GetDeltaT0Tbins(1)}};
  std::cout << Name() << "::InitRun - t0 side0=" << t0_for_side(0)
            << " side1=" << t0_for_side(1) << " tbins" << std::endl;

  if (!build_drift_lookup())
  {
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_event = 0;
  return Fun4AllReturnCodes::EVENT_OK;
}

void Tpc_PolyClusterizer::reconfigure_garfield(PHGarfield* garfield) const
{
  if (!garfield)
  {
    return;
  }

  if (garfield->GetCMVoltageDefault() != m_cmVoltageDefault)
  {
    std::cout << Name() << "::reconfigure_garfield - CM voltage "
              << garfield->GetCMVoltageDefault() << " -> "
              << m_cmVoltageDefault << " V/cm" << std::endl;
    garfield->SetCMVoltageDefault(m_cmVoltageDefault);
  }

  if (garfield->GetUseSurveyGeometry() != use_survey_geometry)
  {
    std::cout << Name() << "::reconfigure_garfield - survey geometry "
              << garfield->GetUseSurveyGeometry() << " -> "
              << use_survey_geometry << std::endl;
    garfield->SetUseSurveyGeometry(use_survey_geometry);
  }

  if (garfield->GetUseBCOkEffs() != m_useBCOkEffs)
  {
    std::cout << Name() << "::reconfigure_garfield - BCO/current correction "
              << garfield->GetUseBCOkEffs() << " -> "
              << m_useBCOkEffs << std::endl;
    garfield->SetUseBCOkEffs(m_useBCOkEffs);
  }

  if (garfield->GetUse2DElectricFieldMap() != m_use2DElectricFieldMap)
  {
    std::cout << Name() << "::reconfigure_garfield - use 2D electric-field map "
              << garfield->GetUse2DElectricFieldMap() << " -> "
              << m_use2DElectricFieldMap << std::endl;
    garfield->SetUse2DElectricFieldMap(m_use2DElectricFieldMap);
  }

  if (m_field3DCoefficientFileOverride)
  {
    std::cout << Name() << "::reconfigure_garfield - manual kEff coefficient file: "
              << m_field3DCoefficientFile << std::endl;
    garfield->SetField3DCoefficientFile(m_field3DCoefficientFile);
  }

  if (m_electricFieldMapOverride)
  {
    std::cout << Name() << "::reconfigure_garfield - manual 2D electric-field map: "
              << m_electricFieldMap << std::endl;
    garfield->SetElectricFieldMap(m_electricFieldMap);
  }

  if (m_kEffSide0Override)
  {
    std::cout << Name() << "::reconfigure_garfield - manual kEff side0: "
              << m_kEffSide0 << std::endl;
    garfield->SetSpaceChargeScaleSide0(m_kEffSide0);
  }

  if (m_kEffSide1Override)
  {
    std::cout << Name() << "::reconfigure_garfield - manual kEff side1: "
              << m_kEffSide1 << std::endl;
    garfield->SetSpaceChargeScaleSide1(m_kEffSide1);
  }

  if (m_field3DSide0Override)
  {
    std::cout << Name() << "::reconfigure_garfield - manual 3D field map side0: "
              << m_field3DSide0 << std::endl;
    garfield->SetElectricFieldMap3DSide0(m_field3DSide0);
  }

  if (m_field3DSide1Override)
  {
    std::cout << Name() << "::reconfigure_garfield - manual 3D field map side1: "
              << m_field3DSide1 << std::endl;
    garfield->SetElectricFieldMap3DSide1(m_field3DSide1);
  }

  if (m_framesSide0Override)
  {
    std::cout << Name() << "::reconfigure_garfield - manual frame map side0: "
              << m_framesSide0 << std::endl;
    garfield->SetFrameElectricFieldMap3DSide0(m_framesSide0);
  }

  if (m_framesSide1Override)
  {
    std::cout << Name() << "::reconfigure_garfield - manual frame map side1: "
              << m_framesSide1 << std::endl;
    garfield->SetFrameElectricFieldMap3DSide1(m_framesSide1);
  }

  if (m_frameChargeScaleOverride)
  {
    std::cout << Name() << "::reconfigure_garfield - manual frame charge scale: "
              << m_frameChargeScale << std::endl;
    garfield->SetFrameChargeScale(m_frameChargeScale);
  }

  if (m_tpcGeometryOverride)
  {
    std::cout << Name() << "::reconfigure_garfield - manual TPC translation: "
              << "(" << m_tpcMove[0] << ", "
              << m_tpcMove[1] << ", "
              << m_tpcMove[2] << ") cm" << std::endl;

    garfield->MoveTpc(m_tpcMove[0], m_tpcMove[1], m_tpcMove[2]);

    for (std::size_t i = 0; i < m_tpcRotations.size(); ++i)
    {
      const auto& rotation = m_tpcRotations[i];

      std::cout << Name() << "::reconfigure_garfield - manual TPC rotation "
                << i << ": ("
                << rotation[0] << ", "
                << rotation[1] << ", "
                << rotation[2] << ") rad" << std::endl;

      garfield->RotateTpc(rotation[0], rotation[1], rotation[2]);
    }
  }

  if (m_fieldCageVoltageOverride)
  {
    std::cout << Name() << "::reconfigure_garfield - manual field-cage offsets:"
              << " IFC South=" << m_fieldCageVoltageOffsets[0]
              << " V, IFC North=" << m_fieldCageVoltageOffsets[1]
              << " V, OFC South=" << m_fieldCageVoltageOffsets[2]
              << " V, OFC North=" << m_fieldCageVoltageOffsets[3]
              << " V" << std::endl;

    garfield->SetUseIFCVoltageDistortion(true);
    garfield->SetUseOFCVoltageDistortion(true);
    garfield->SetFieldCageVoltageOffsets(
        m_fieldCageVoltageOffsets[0],
        m_fieldCageVoltageOffsets[1],
        m_fieldCageVoltageOffsets[2],
        m_fieldCageVoltageOffsets[3]);
  }
}

void Tpc_PolyClusterizer::configure_garfield(PHGarfield* garfield) const
{
  if (!garfield)
  {
    return;
  }

  if (m_use2DElectricFieldMap)
  {
    garfield->SetElectricFieldMap(m_electricFieldMap);
  }
  else
  {
    garfield->SetElectricFieldMap3D(m_field3DSide0, m_field3DSide1);
  }

  garfield->SetFrameElectricFieldMap3D(m_framesSide0, m_framesSide1);

  garfield->SetFrameChargeScale(m_frameChargeScale);

  recoConsts* rc = recoConsts::instance();
  int runnumber = rc->get_IntFlag("RUNNUMBER");

  if (runnumber > RunnumberRange::RUN3AUAU_IFC_V_CHANGE)
  {
    garfield->SetUseIFCVoltageDistortion(true);
    garfield->SetUseOFCVoltageDistortion(true);

    garfield->SetFieldCageVoltageOffsets(m_fieldCageVoltageOffsets[0], m_fieldCageVoltageOffsets[1], m_fieldCageVoltageOffsets[2], m_fieldCageVoltageOffsets[3]);

    std::cout << Name() << "::configure_garfield - using IFC and OFC voltage distortion with offsets: "
              << "IFC South = " << m_fieldCageVoltageOffsets[0] << " V, "
              << "IFC North = " << m_fieldCageVoltageOffsets[1] << " V, "
              << "OFC South = " << m_fieldCageVoltageOffsets[2] << " V, "
              << "OFC North = " << m_fieldCageVoltageOffsets[3] << " V"
              << std::endl;
  }
  else
  {
    std::cout << Name() << "::configure_garfield - not using IFC and OFC voltage distortion for run number " << runnumber << std::endl;
  }

  garfield->MoveTpc(m_tpcMove[0], m_tpcMove[1], m_tpcMove[2]);
  for (const auto& rotation : m_tpcRotations)
  {
    garfield->RotateTpc(rotation[0], rotation[1], rotation[2]);
  }
  garfield->SetCMVoltageDefault(m_cmVoltageDefault);
}

int Tpc_PolyClusterizer::getNodes(PHCompositeNode* topNode)
{
  m_assembledTracks = findNode::getClass<Tpc_AssembledTrackContainer>(topNode, m_inputNodeName);
  if (!m_assembledTracks)
  {
    std::cerr << Name() << "::getNodes - missing " << m_inputNodeName << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_hits = findNode::getClass<TrkrHitSetContainer>(topNode, "TRKR_HITSET");
  if (!m_hits)
  {
    std::cerr << Name() << "::getNodes - missing TRKR_HITSET" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_crossingDecisions = findNode::getClass<TpcCrossingDecisionContainer>(topNode, m_crossingDecisionNodeName);
  if (!m_crossingDecisions)
  {
    std::cerr << Name() << "::getNodes - missing " << m_crossingDecisionNodeName << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  m_geomContainerTpc = findNode::getClass<PHG4TpcGeomContainer>(topNode, "TPCGEOMCONTAINER");
  if (!m_geomContainerTpc)
  {
    std::cerr << Name() << "::getNodes - missing TPCGEOMCONTAINER" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  if (!m_usePHGarfieldDefaults && m_useBCOkEffs)
  {
    m_conditions = findNode::getClass<TpcConditions>(topNode, "TpcConditions");
    if (!m_conditions)
    {
      std::cout << Name()
                << "::getNodes - WARNING: TpcConditions node not found; "
                << "continuing with unscaled kEff"
                << std::endl;
    }
    else if (!m_conditions->get_ConditionsAvailable())
    {
      std::cout << Name()
                << "::getNodes - WARNING: TpcConditions are not available; "
                << "continuing with unscaled kEff"
                << std::endl;
    }
  }

  return Fun4AllReturnCodes::EVENT_OK;
}

int Tpc_PolyClusterizer::createNodes(PHCompositeNode* topNode)
{
  PHNodeIterator iter(topNode);
  PHCompositeNode* dstNode = dynamic_cast<PHCompositeNode*>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    dstNode = new PHCompositeNode("DST");
    topNode->addNode(dstNode);
  }

  m_clusters = findNode::getClass<Tpc_PolyClusterContainer>(topNode, m_outputNodeName);
  if (!m_clusters)
  {
    m_clusters = new Tpc_PolyClusterContainerv1();
    PHIODataNode<PHObject>* node = new PHIODataNode<PHObject>(m_clusters, m_outputNodeName, "PHObject");
    dstNode->addNode(node);
    std::cout << Name() << "::createNodes - created " << m_outputNodeName << " node" << std::endl;
  }

  PHCompositeNode *runNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "RUN"));
  if (!runNode)
    {
      runNode = new PHCompositeNode("RUN");
      topNode->addNode(runNode);
    }

  TpcClusterdxMap *clusterdxmap = findNode::getClass<TpcClusterdxMap>(runNode, m_ClusterdxMapName);
  if (!clusterdxmap)
    {
      clusterdxmap = new TpcClusterdxMapv1();
      PHIODataNode<PHObject> *newNode = new PHIODataNode<PHObject>(clusterdxmap, m_ClusterdxMapName, "PHObject");
      runNode->addNode(newNode);
    }

  return Fun4AllReturnCodes::EVENT_OK;
}

unsigned int Tpc_PolyClusterizer::drift_lookup_index(const unsigned int layer_index,
                                                     const unsigned int side,
                                                     const unsigned int sector,
                                                     const unsigned int sample)
{
  return (((layer_index * NSides + side) * NSectors + sector) * NPhiSamples + sample);
}

unsigned int Tpc_PolyClusterizer::dx_index(const unsigned int layer_index,
                                                     const unsigned int side,
                                                     const unsigned int sector,
						     const unsigned int z)
{
  return ((layer_index * NSides + side) * NSectors + sector) * nZBins + z;
}

bool Tpc_PolyClusterizer::build_drift_lookup()
{
  if (!m_idealPadMap || !m_garfield)
  {
    return false;
  }
  if (m_reverseDriftStepNs <= 0.0 || !std::isfinite(m_reverseDriftStepNs))
  {
    return false;
  }

  for (DriftPolyline& polyline : m_driftLookup)
  {
    polyline.phi = 0.0;
    polyline.points.clear();
  }

  unsigned int nbuilt = 0;
  for (unsigned int layer = FirstLayer; layer <= LastLayer; ++layer)
  {
    const unsigned int layer_index = layer - FirstLayer;
    const double radius = m_idealPadMap->get_radius(layer);
    const unsigned int pads_per_sector = m_idealPadMap->get_pads_per_sector_for_layer(layer);

    const double th = m_idealPadMap->get_layer_thickness(layer);
    const double r_in = radius-0.5*th;
    const double r_out = radius+0.5*th;
    
    if (!std::isfinite(radius) || pads_per_sector == 0U)
    {
      std::cerr << Name() << "::build_drift_lookup - invalid geometry for layer " << layer << std::endl;
      return false;
    }

    for (unsigned int side = 0; side < NSides; ++side)
    {
      const double z0 = (side == 0U) ? m_startZSouth : m_startZNorth;
      for (unsigned int sector = 0; sector < NSectors; ++sector)
      {
        for (unsigned int sample = 0; sample < NPhiSamples; ++sample)
        {
          const unsigned int local_phibin = static_cast<unsigned int>(std::llround(
              phi_sample_fraction(sample) * static_cast<double>(pads_per_sector - 1U)));
          const unsigned int global_pad = sector * pads_per_sector + local_phibin;
          const double phi_local = m_idealPadMap->get_phi(side, sector, layer, local_phibin);
          const double phi_global = m_idealPadMap->get_phi(side, layer, global_pad);
          if (!std::isfinite(phi_local) || !std::isfinite(phi_global))
          {
            std::cerr << Name() << "::build_drift_lookup - invalid phi for layer " << layer
                      << " side " << side
                      << " sector " << sector
                      << " local_phibin " << local_phibin
                      << " global_pad " << global_pad
                      << " phi_local " << phi_local
                      << " phi_global " << phi_global << std::endl;
            return false;
          }

          const double phi_difference = wrap_phi(phi_global - phi_local);
          if (std::abs(phi_difference) > PhiConsistencyTolerance)
          {
            std::cerr << Name() << "::build_drift_lookup - inconsistent IdealPadMap phi overloads"
                      << " layer " << layer
                      << " side " << side
                      << " sector " << sector
                      << " local_phibin " << local_phibin
                      << " global_pad " << global_pad
                      << " phi_local " << phi_local
                      << " phi_global " << phi_global
                      << " phi_difference " << phi_difference << std::endl;
            return false;
          }

          const double phi = phi_local;
          const double x0 = radius * std::cos(phi);
          const double y0 = radius * std::sin(phi);
          TPolyLine3D* drift = m_garfield->ReverseDrift(x0, y0, z0, m_reverseDriftStepNs, nullptr, m_reverseDriftSubsteps);
          if (!drift || drift->GetN() <= 0)
          {
            delete drift;
            std::cerr << Name() << "::build_drift_lookup - ReverseDrift failed for layer " << layer
                      << " side " << side << " sector " << sector << " sample " << sample << std::endl;
            return false;
          }

          const int npoints = drift->GetN();
          const Float_t* xyz = drift->GetP();
	  
          if (!xyz || npoints <= 0)
          {
            delete drift;
            std::cerr << Name() << "::build_drift_lookup - empty drift points for layer " << layer
                      << " side " << side << " sector " << sector << " sample " << sample << std::endl;
            return false;
          }

          DriftPolyline& polyline = m_driftLookup[drift_lookup_index(layer_index, side, sector, sample)];
          polyline.phi = phi;
          polyline.points.resize(static_cast<std::size_t>(npoints));
          for (int ipoint = 0; ipoint < npoints; ++ipoint)
          {
            const int idx = 3 * ipoint;
            DriftPoint& point = polyline.points[static_cast<std::size_t>(ipoint)];
            const double output_r = std::hypot(static_cast<double>(xyz[idx]), static_cast<double>(xyz[idx + 1]));
            const double output_phi = unwrap_phi_near(std::atan2(static_cast<double>(xyz[idx + 1]), static_cast<double>(xyz[idx])), phi);
            point.delta_r = static_cast<float>(output_r - radius);
            point.delta_phi = static_cast<float>(output_phi - phi);
            point.z = xyz[idx + 2];
          }
	  
          delete drift;
          ++nbuilt;
        }

	 const unsigned int local_phibin_dx = static_cast<unsigned int>(std::llround(0.5 * static_cast<double>(pads_per_sector - 1U)));
          const unsigned int global_pad_dx = sector * pads_per_sector + local_phibin_dx;
          const double phi_local_dx = m_idealPadMap->get_phi(side, sector, layer, local_phibin_dx);
          const double phi_global_dx = m_idealPadMap->get_phi(side, layer, global_pad_dx);
          if (!std::isfinite(phi_local_dx) || !std::isfinite(phi_global_dx))
          {
            std::cerr << Name() << "::build_drift_lookup - invalid phi for center of layer " << layer
                      << " side " << side
                      << " sector " << sector
                      << " local_phibin_dx " << local_phibin_dx
                      << " global_pad_dx " << global_pad_dx
                      << " phi_local_dx " << phi_local_dx
                      << " phi_global_dx " << phi_global_dx << std::endl;
            return false;
          }

          const double phi_diff_dx = wrap_phi(phi_global_dx - phi_local_dx);
          if (std::abs(phi_diff_dx) > PhiConsistencyTolerance)
          {
            std::cerr << Name() << "::build_drift_lookup - inconsistent IdealPadMap phi overloads"
                      << " layer " << layer
                      << " side " << side
                      << " sector " << sector
                      << " local_phibin_dx " << local_phibin_dx
                      << " global_pad_dx " << global_pad_dx
                      << " phi_local_dx " << phi_local_dx
                      << " phi_global_dx " << phi_global_dx
                      << " phi_diff_dx " << phi_diff_dx << std::endl;
            return false;
          }

          const double phi = phi_local_dx;

	  const double x0_in = r_in * std::cos(phi);
          const double y0_in = r_in * std::sin(phi);
	  TPolyLine3D* drift_in = m_garfield->ReverseDrift(x0_in, y0_in, z0, m_reverseDriftStepNs);

	  const double x0_out = r_out * std::cos(phi);
          const double y0_out = r_out * std::sin(phi);
	  TPolyLine3D* drift_out = m_garfield->ReverseDrift(x0_out, y0_out, z0, m_reverseDriftStepNs);

	  if (!drift_in || drift_in->GetN() <= 0)
          {
            delete drift_in;
            std::cerr << Name() << "::build_drift_lookup - ReverseDrift of inner layer radius failed for layer " << layer
                      << " side " << side << " sector " << sector << std::endl;
            return false;
          }

	  if (!drift_out || drift_out->GetN() <= 0)
          {
            delete drift_out;
            std::cerr << Name() << "::build_drift_lookup - ReverseDrift of outer layer radius failed for layer " << layer
                      << " side " << side << " sector " << sector << std::endl;
            return false;
          }

	  const int npoints_in = drift_in->GetN();
          const Float_t* xyz_in = drift_in->GetP();

	  const int npoints_out = drift_out->GetN();
          const Float_t* xyz_out = drift_out->GetP();

	  if (!xyz_in || npoints_in <= 0)
          {
            delete drift_in;
            std::cerr << Name() << "::build_drift_lookup - empty drift points of inner layer for layer " << layer
                      << " side " << side << " sector " << sector << std::endl;
            return false;
          }

	  if (!xyz_out || npoints_out <= 0)
          {
            delete drift_out;
            std::cerr << Name() << "::build_drift_lookup - empty drift points of outer layer for layer " << layer
                      << " side " << side << " sector " << sector << std::endl;
            return false;
          }

	  const int N_in = drift_in->GetN();
	  const float* p_in = drift_in->GetP();
	  std::vector<double> zs_in(N_in), rs_in(N_in);
	  for (int i = 0; i < N_in; ++i)
	    {
	      zs_in[i] = std::abs(static_cast<double>(p_in[3 * i + 2]));
	      rs_in[i] = std::hypot(static_cast<double>(p_in[3 * i + 0]),static_cast<double>(p_in[3 * i + 1]));
	    }
	  std::reverse(zs_in.begin(), zs_in.end());
	  std::reverse(rs_in.begin(), rs_in.end());

	  const int N_out = drift_out->GetN();
	  const float* p_out = drift_out->GetP();
	  std::vector<double> zs_out(N_out), rs_out(N_out);
	  for (int i = 0; i < N_out; ++i)
	    {
	      zs_out[i] = std::abs(static_cast<double>(p_out[3 * i + 2]));
	      rs_out[i] = std::hypot(static_cast<double>(p_out[3 * i + 0]),static_cast<double>(p_out[3 * i + 1]));
	    }
	  std::reverse(zs_out.begin(), zs_out.end());
	  std::reverse(rs_out.begin(), rs_out.end());
	  
	  for (unsigned int zbin = 0; zbin < TpcClusterdxMap::NZBins; ++zbin)
	    {
	      const double zq = TpcClusterdxMap::z_for_bin(zbin);
	      const auto it_in = std::upper_bound(zs_in.begin(), zs_in.end(), zq);
	      const auto it_out = std::upper_bound(zs_out.begin(), zs_out.end(), zq);
	      size_t j_in = static_cast<size_t>(std::distance(zs_in.begin(), it_in));
	      size_t j_out = static_cast<size_t>(std::distance(zs_out.begin(), it_out));
	      if (j_in == 0) j_in = 1;
	      if (j_in >= zs_in.size()) j_in = zs_in.size() - 1;
	      if (j_out == 0) j_out = 1;
	      if (j_out >= zs_out.size()) j_out = zs_out.size() - 1;
	      const double t_in = (zq - zs_in[j_in - 1]) / (zs_in[j_in] - zs_in[j_in - 1]);
	      const double t_out = (zq - zs_out[j_out - 1]) / (zs_out[j_out] - zs_out[j_out - 1]);
	      double rIn = rs_in[j_in - 1] + t_in * (rs_in[j_in] - rs_in[j_in - 1]);
	      double rOut = rs_out[j_out - 1] + t_out * (rs_out[j_out] - rs_out[j_out - 1]);
	      Cluster_dx->set_dx(layer, side, sector, zbin, rOut - rIn);
	    }
	  delete drift_in;
	  delete drift_out;
      }
    }
  }

  for (unsigned int layer = FirstLayer; layer <= LastLayer; ++layer)
  {
    const unsigned int layer_index = layer - FirstLayer;
    const double radius = m_idealPadMap->get_radius(layer);
    for (unsigned int side = 0; side < NSides; ++side)
    {
      const DriftPolyline& reference = m_driftLookup[drift_lookup_index(layer_index, side, 0, 0)];
      bool symmetry_ok = !reference.points.empty() && std::isfinite(radius);
      unsigned int length_mismatches = 0;
      double max_delta_r = 0.0;
      double max_delta_phi_arc = 0.0;
      double max_delta_z = 0.0;

      for (unsigned int sector = 0; sector < NSectors; ++sector)
      {
        for (unsigned int sample = 0; sample < NPhiSamples; ++sample)
        {
          const DriftPolyline& polyline = m_driftLookup[drift_lookup_index(layer_index, side, sector, sample)];
          if (polyline.points.size() != reference.points.size())
          {
            ++length_mismatches;
            symmetry_ok = false;
          }

          const std::size_t npoints = std::min(reference.points.size(), polyline.points.size());
          for (std::size_t ipoint = 0; ipoint < npoints; ++ipoint)
          {
            const DriftPoint& ref_point = reference.points[ipoint];
            const DriftPoint& point = polyline.points[ipoint];
            max_delta_r = std::max(max_delta_r, std::abs(static_cast<double>(point.delta_r - ref_point.delta_r)));
            max_delta_phi_arc = std::max(max_delta_phi_arc,
                                         std::abs(radius * wrap_phi(static_cast<double>(point.delta_phi - ref_point.delta_phi))));
            max_delta_z = std::max(max_delta_z, std::abs(static_cast<double>(point.z - ref_point.z)));
          }
        }
      }

      if (max_delta_r > 0.001 ||
          max_delta_phi_arc > 0.001 ||
          max_delta_z > 0.001)
      {
        symmetry_ok = false;
      }
      if (Verbosity() > 0)
      {
        std::cout << Name() << "::build_drift_lookup - phi symmetry "
                  << (symmetry_ok ? "holds" : "broken")
                  << " layer=" << layer
                  << " side=" << side
                  << " max_dr=" << max_delta_r
                  << " max_r_dphi=" << max_delta_phi_arc
                  << " max_dz=" << max_delta_z
                  << " length_mismatches=" << length_mismatches << std::endl;
      }
    }
  }

  if (Verbosity() > 0)
  {
    std::cout << Name() << "::build_drift_lookup - built " << nbuilt << " drift polylines" << std::endl;
  }
  return nbuilt == NLayers * NSides * NSectors * NPhiSamples;
}

bool Tpc_PolyClusterizer::sample_drift_lookup(const unsigned int layer,
                                              const unsigned int side,
                                              const unsigned int pad,
                                              const unsigned int tbin,
                                              const short crossing,
                                              double& x,
                                              double& y,
                                              double& z) const
{
  if (!m_idealPadMap)
  {
    return false;
  }
  if (layer < FirstLayer || layer > LastLayer)
  {
    return false;
  }
  if (side >= NSides)
  {
    return false;
  }
  if (m_reverseDriftStepNs <= 0.0 || !std::isfinite(m_reverseDriftStepNs))
  {
    return false;
  }

  const unsigned int pads_per_sector = m_idealPadMap->get_pads_per_sector_for_layer(layer);
  if (pads_per_sector == 0U)
  {
    return false;
  }

  const unsigned int sector = pad / pads_per_sector;
  if (sector >= NSectors)
  {
    return false;
  }

  const double hit_radius = m_idealPadMap->get_radius(layer);
  const double hit_phi = m_idealPadMap->get_phi(side, layer, pad);
  if (!std::isfinite(hit_radius) || !std::isfinite(hit_phi))
  {
    return false;
  }

  const double target_time_ns = (static_cast<double>(tbin) - t0_for_side(side)) * m_tpcAdcClock - static_cast<double>(crossing) * m_crossingPeriodNs;
  if (target_time_ns <= 0.0 || !std::isfinite(target_time_ns))
  {
    return false;
  }

  const unsigned int layer_index = layer - FirstLayer;
  std::array<const DriftPolyline*, NPhiSamples> samples{};
  std::array<double, NPhiSamples> sample_phi{};
  for (unsigned int sample = 0; sample < NPhiSamples; ++sample)
  {
    samples[sample] = &m_driftLookup[drift_lookup_index(layer_index, side, sector, sample)];
    if (samples[sample]->points.empty())
    {
      return false;
    }
    sample_phi[sample] = samples[sample]->phi;
    if (sample > 0U)
    {
      sample_phi[sample] = unwrap_phi_near(sample_phi[sample], sample_phi[sample - 1U]);
    }
  }

  const double unwrapped_hit_phi = unwrap_phi_near(hit_phi, sample_phi[NPhiSamples / 2U]);
  const bool increasing = sample_phi[NPhiSamples - 1U] >= sample_phi[0];

  bool bracket_found = false;
  unsigned int sample0 = 0;
  unsigned int sample1 = 0;
  double phi_fraction = 0.0;
  if ((increasing && unwrapped_hit_phi <= sample_phi[0]) || (!increasing && unwrapped_hit_phi >= sample_phi[0]))
  {
    sample0 = 0;
    sample1 = 0;
    bracket_found = true;
  }
  else if ((increasing && unwrapped_hit_phi >= sample_phi[NPhiSamples - 1U]) ||
           (!increasing && unwrapped_hit_phi <= sample_phi[NPhiSamples - 1U]))
  {
    sample0 = NPhiSamples - 1U;
    sample1 = NPhiSamples - 1U;
    bracket_found = true;
  }
  else
  {
    for (unsigned int sample = 0; sample + 1U < NPhiSamples; ++sample)
    {
      const bool in_interval = increasing ? (unwrapped_hit_phi >= sample_phi[sample] && unwrapped_hit_phi <= sample_phi[sample + 1U]) : (unwrapped_hit_phi <= sample_phi[sample] && unwrapped_hit_phi >= sample_phi[sample + 1U]);
      if (!in_interval)
      {
        continue;
      }

      sample0 = sample;
      sample1 = sample + 1U;
      const double denom = sample_phi[sample1] - sample_phi[sample0];
      phi_fraction = (denom != 0.0) ? clamp_unit((unwrapped_hit_phi - sample_phi[sample0]) / denom) : 0.0;
      bracket_found = true;
      break;
    }
  }

  if (!bracket_found)
  {
    std::cerr << Name() << "::sample_drift_lookup - failed to bracket hit phi"
              << " layer " << layer
              << " side " << side
              << " sector " << sector
              << " pad " << pad
              << " hit_phi " << hit_phi
              << " unwrapped_hit_phi " << unwrapped_hit_phi
              << " sample_phi";
    for (unsigned int sample = 0; sample < NPhiSamples; ++sample)
    {
      std::cerr << " " << sample_phi[sample];
    }
    std::cerr << std::endl;
    return false;
  }

  auto sample_time = [this, target_time_ns](const DriftPolyline& polyline,
                                            double& delta_r,
                                            double& delta_phi,
                                            double& point_z) -> bool
  {
    const int npoints = static_cast<int>(polyline.points.size());
    if (npoints <= 0)
    {
      return false;
    }

    const double max_time_ns = static_cast<double>(npoints - 1) * m_reverseDriftStepNs;
    if (target_time_ns > max_time_ns)
    {
      return false;
    }

    const double fbin = target_time_ns / m_reverseDriftStepNs;
    const int i0 = std::min(static_cast<int>(std::floor(fbin)), npoints - 1);
    const int i1 = std::min(i0 + 1, npoints - 1);
    const double frac = fbin - static_cast<double>(i0);

    const DriftPoint& p0 = polyline.points[static_cast<std::size_t>(i0)];
    const DriftPoint& p1 = polyline.points[static_cast<std::size_t>(i1)];
    const double dphi0 = static_cast<double>(p0.delta_phi);
    const double dphi1 = unwrap_phi_near(static_cast<double>(p1.delta_phi), dphi0);
    delta_r = static_cast<double>(p0.delta_r) + frac * static_cast<double>(p1.delta_r - p0.delta_r);
    delta_phi = dphi0 + frac * (dphi1 - dphi0);
    point_z = static_cast<double>(p0.z) + frac * static_cast<double>(p1.z - p0.z);
    return std::isfinite(delta_r) && std::isfinite(delta_phi) && std::isfinite(point_z);
  };

  double delta_r0 = 0.0;
  double delta_phi0 = 0.0;
  double z0 = 0.0;
  const bool valid0 = sample_time(*samples[sample0], delta_r0, delta_phi0, z0);

  double delta_r1 = 0.0;
  double delta_phi1 = 0.0;
  double z1 = 0.0;
  const bool same_sample = sample0 == sample1;
  const bool valid1 = same_sample ? valid0 : sample_time(*samples[sample1], delta_r1, delta_phi1, z1);
  if (same_sample)
  {
    delta_r1 = delta_r0;
    delta_phi1 = delta_phi0;
    z1 = z0;
  }

  if (!valid0 && !valid1)
  {
    return false;
  }

  double delta_r = 0.0;
  double delta_phi = 0.0;
  if (valid0 && valid1 && !same_sample)
  {
    delta_r = delta_r0 + phi_fraction * (delta_r1 - delta_r0);
    const double unwrapped_delta_phi1 = unwrap_phi_near(delta_phi1, delta_phi0);
    delta_phi = delta_phi0 + phi_fraction * (unwrapped_delta_phi1 - delta_phi0);
    z = z0 + phi_fraction * (z1 - z0);
  }
  else if (valid0)
  {
    delta_r = delta_r0;
    delta_phi = delta_phi0;
    z = z0;
  }
  else
  {
    delta_r = delta_r1;
    delta_phi = delta_phi1;
    z = z1;
  }

  const double radius = hit_radius + delta_r;
  const double output_phi = unwrapped_hit_phi + delta_phi;
  x = radius * std::cos(output_phi);
  y = radius * std::sin(output_phi);
  return std::isfinite(x) && std::isfinite(y) && std::isfinite(z);
}

bool Tpc_PolyClusterizer::make_xyz_point(TrkrDefs::hitsetkey hsk,
                                         TrkrDefs::hitkey hk,
                                         const short crossing,
                                         Point& p) const
{
  if (!m_hits || !m_idealPadMap)
  {
    return false;
  }

  TrkrHitSet* hitset = m_hits->findHitSet(hsk);
  if (!hitset)
  {
    return false;
  }
  TrkrHit* hit = hitset->getHit(hk);
  if (!hit)
  {
    return false;
  }

  const unsigned int layer = TrkrDefs::getLayer(hsk);
  const unsigned int hit_side = TpcDefs::getSide(hsk);
  const unsigned int pad = TpcDefs::getPad(hk);
  const unsigned int tbin = TpcDefs::getTBin(hk);
  // pedestal subtracted; a hit at or below pedestal gets zero weight in the centroid
  const double adc = std::max(0.0, static_cast<double>(hit->getAdc()) - m_pedestal);

  double x = 0.0;
  double y = 0.0;
  double z = 0.0;
  if (!sample_drift_lookup(layer, hit_side, pad, tbin, crossing, x, y, z))
  {
    return false;
  }

  p.hitsetkey = hsk;
  p.hitkey = hk;
  p.layer = layer;
  p.side = hit_side;
  p.pad = pad;
  p.tbin = tbin;
  p.adc = adc;
  p.x = x;
  p.y = y;
  p.z = z;
  return true;
}

Tpc_PolyClusterizer::ClusterParameters
Tpc_PolyClusterizer::make_cluster_parameters(const std::vector<Point>& points,
                                             const Centroid& centroid,
                                             const int side) const
{
  ClusterParameters params;
  if (points.empty() || !centroid.ok || !m_idealPadMap)
  {
    return params;
  }

  std::set<unsigned int> pads;
  std::set<unsigned int> tbins;
  std::map<unsigned int, double> adc_by_pad;
  for (const Point& p : points)
  {
    params.adc += p.adc;
    pads.insert(p.pad);
    tbins.insert(p.tbin);
    adc_by_pad[p.pad] += p.adc;
  }

  params.phi_width = static_cast<unsigned int>(pads.size());
  params.time_width = static_cast<unsigned int>(tbins.size());

  unsigned int max_adc_pad = 0;
  double max_adc = -std::numeric_limits<double>::max();
  for (const auto& pad_adc : adc_by_pad)
  {
    if (pad_adc.second > max_adc)
    {
      max_adc = pad_adc.second;
      max_adc_pad = pad_adc.first;
    }
  }

  const unsigned int total_phibins = m_idealPadMap->get_total_phibins(centroid.layer);
  const double pad_phi_width = total_phibins > 0U ? 2.0 * M_PI / static_cast<double>(total_phibins) : 0.0;
  const double cluster_phi = std::atan2(centroid.y, centroid.x);
  const double max_adc_phi = m_idealPadMap->get_phi(static_cast<unsigned int>(side), centroid.layer, max_adc_pad);
  if (pad_phi_width > 0.0 && std::isfinite(cluster_phi) && std::isfinite(max_adc_phi))
  {
    params.phase = wrap_phi(cluster_phi - max_adc_phi) / pad_phi_width;
  }

  return params;
}

Tpc_PolyClusterizer::Centroid
Tpc_PolyClusterizer::make_centroid(const std::vector<Point>& points)
{
  Centroid c;
  if (points.empty())
  {
    return c;
  }

  // ADC-weighted centroid; hits with ADC <= 0 get zero weight.
  // Guard: if no hit has positive ADC, use equal weights.
  double sw = 0.0;
  for (const Point& p : points)
  {
    sw += std::max(p.adc, 0.0);
  }
  const bool use_adc = sw > 0.0;
  if (!use_adc)
  {
    sw = static_cast<double>(points.size());
  }
  auto weight = [use_adc](const Point& p)
  { return use_adc ? std::max(p.adc, 0.0) : 1.0; };

  double sx = 0.0;
  double sy = 0.0;
  double sz = 0.0;
  for (const Point& p : points)
  {
    const double w = weight(p);
    sx += w * p.x;
    sy += w * p.y;
    sz += w * p.z;
  }

  c.x = sx / sw;
  c.y = sy / sw;
  c.z = sz / sw;

  double sxx = 0.0;
  double syy = 0.0;
  double szz = 0.0;
  for (const Point& p : points)
  {
    const double w = weight(p);
    const double dx = p.x - c.x;
    const double dy = p.y - c.y;
    const double dz = p.z - c.z;
    sxx += w * dx * dx;
    syy += w * dy * dy;
    szz += w * dz * dz;
  }

  c.rms_x = std::sqrt(sxx / sw);
  c.rms_y = std::sqrt(syy / sw);
  c.rms_z = std::sqrt(szz / sw);
  c.layer = points.front().layer;
  c.ok = std::isfinite(c.x) && std::isfinite(c.y) && std::isfinite(c.z);
  return c;
}

int Tpc_PolyClusterizer::process_event(PHCompositeNode* topNode)
{
  if (!m_assembledTracks || !m_clusters || !m_crossingDecisions || !m_garfield)
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }

  ActsGeometry* tGeometry = findNode::getClass<ActsGeometry>(topNode, "ActsGeometry");
  if (!tGeometry)
  {
    std::cerr << Name() << "::process_event - missing ActsGeometry, using RMS fallback for errors" << std::endl;
  }
  m_clusters->Reset();

  const unsigned int nassembled = m_assembledTracks->size();
  unsigned int nclusters = 0;
  std::map<TrkrDefs::hitsetkey, unsigned int> next_cluster_index_by_hitset;
  unsigned int nmissing_decision = 0;
  unsigned int nskipped_tier = 0;
  unsigned int nempty_points = 0;

  for (int side = 0; side < 2; ++side)
  {
    for (unsigned int sector = 0; sector < 12; ++sector)
    {
      for (unsigned int iassembled = 0; iassembled < nassembled; ++iassembled)
      {
        const Tpc_AssembledTrack* assembled = m_assembledTracks->get_track(iassembled);
        if (!assembled)
        {
          continue;
        }
        if (assembled->get_side() != side)
        {
          continue;
        }
        if (assembled->get_first_sector() % 12U != sector)
        {
          continue;
        }
        const TpcCrossingDecision* crossing_decision = m_crossingDecisions->get_decision(assembled->get_track_id());
        if (!crossing_decision)
        {
          ++nmissing_decision;
          continue;
        }
        const unsigned char selected_tier = crossing_decision->get_selected_tier();
        if (selected_tier > m_maxAcceptedTier)
        {
          ++nskipped_tier;
          continue;
        }
        const short selected_crossing = crossing_decision->get_selected_crossing();

        std::map<TrkrDefs::hitsetkey, std::vector<Point>> points_by_hitset;
        for (unsigned int ih = 0; ih < assembled->size_hit_indices(); ++ih)
        {
          const Tpc_AssembledTrack::HitIndex hi = assembled->get_hit_index(ih);
          if (TpcDefs::getSide(hi.first) != static_cast<unsigned int>(side))
          {
            continue;
          }

          Point p;
          if (make_xyz_point(hi.first, hi.second, selected_crossing, p))
          {
            points_by_hitset[p.hitsetkey].push_back(p);
          }
        }
        if (points_by_hitset.empty())
        {
          ++nempty_points;
          continue;
        }

        for (const auto& hitset_points : points_by_hitset)
        {
          const TrkrDefs::hitsetkey cluster_hitsetkey = hitset_points.first;
          const std::vector<Point>& points = hitset_points.second;
          const Centroid centroid = make_centroid(points);
          if (!centroid.ok)
          {
            continue;
          }

          const unsigned int cluster_index = next_cluster_index_by_hitset[cluster_hitsetkey]++;
          const TrkrDefs::cluskey trkr_cluster_key = TrkrDefs::genClusKey(cluster_hitsetkey, cluster_index);

          Tpc_PolyClusterv1* out = new Tpc_PolyClusterv1();
          out->set_event(m_event);
          out->set_cluster_id(m_clusters->size());
          out->set_source_assembled_track_id(assembled->get_track_id());
          out->set_trkr_cluster_key(trkr_cluster_key);
          out->set_side(side);
          out->set_centroid_x(centroid.x);
          out->set_centroid_y(centroid.y);
          out->set_centroid_z(centroid.z);

          double phi_error = std::hypot(centroid.rms_x, centroid.rms_y);
          double z_error = std::fabs(centroid.rms_z);
          PHG4TpcGeom* layergeom = m_geomContainerTpc ? m_geomContainerTpc->GetLayerCellGeom(centroid.layer) : nullptr;
          if (layergeom && tGeometry)
          {
            double adc_sum = 0.0;
            double iphi_sum = 0.0;
            double iphi2_sum = 0.0;
            double t_sum = 0.0;
            double t2_sum = 0.0;
            int phibinhi = -1;
            int phibinlo = std::numeric_limits<int>::max();
            int tbinhi = -1;
            int tbinlo = std::numeric_limits<int>::max();

            for (const Point& p : points)
            {
              if (p.adc <= 0.0)
              {
                continue;
              }

              const int iphi = static_cast<int>(p.pad);
              const int it = static_cast<int>(p.tbin);
              if (it >= layergeom->get_zbins())
              {
                continue;
              }
              const double adc = p.adc;
              phibinhi = std::max(iphi, phibinhi);
              phibinlo = std::min(iphi, phibinlo);
              tbinhi = std::max(it, tbinhi);
              tbinlo = std::min(it, tbinlo);

              iphi_sum += static_cast<double>(iphi) * adc;
              iphi2_sum += square(static_cast<double>(iphi)) * adc;

              const double t = layergeom->get_zcenter(it);
              t_sum += t * adc;
              t2_sum += square(t) * adc;
              adc_sum += adc;
            }

            const double drift_velocity = tGeometry->get_drift_velocity();
            if (adc_sum > 0.0 && std::isfinite(drift_velocity))
            {
              const double radius = layergeom->get_radius();
              const double clusiphi = iphi_sum / adc_sum;
              const double clust = t_sum / adc_sum;
              const double phi_cov = std::max(0.0, (iphi2_sum / adc_sum - square(clusiphi)) * square(layergeom->get_phistep()));
              const double t_cov = std::max(0.0, t2_sum / adc_sum - square(clust));
              const double phi_err_square = (phibinhi == phibinlo) ? 9.0 * (square(radius * layergeom->get_phistep()) / 12.0) : square(radius) * phi_cov / (adc_sum * 0.14);
              const double t_err_square = (tbinhi == tbinlo) ? 9.0 * (square(layergeom->get_zstep()) / 12.0) : t_cov / (adc_sum * 0.14);

              if (phi_err_square >= 0.0 && std::isfinite(phi_err_square))
              {
                phi_error = std::sqrt(phi_err_square);
              }
              const double z_err_square = t_err_square * square(drift_velocity);
              if (z_err_square >= 0.0 && std::isfinite(z_err_square))
              {
                z_error = std::sqrt(z_err_square);
              }
            }
          }

          out->set_rms_x(phi_error);
          out->set_rms_y(0.0);
          out->set_rms_z(z_error);

          const ClusterParameters params = make_cluster_parameters(points, centroid, static_cast<int>(points.front().side));

	  int zpoints = 40;
	  int zbin = (zpoints*centroid.z)/200+zpoints/2;
	  
	  std::string varname = std::format("sec{}layer{}zbin{}",sector,centroid.layer-7,zbin);

	  double adc_corr = params.adc;
	  
	  if(m_useGainCorrectionMap) adc_corr = params.adc*gain_cdbttree->GetDoubleValue(side,varname);
	  
          out->set_adc(adc_corr);
          out->set_phi_width(params.phi_width);
          out->set_time_width(params.time_width);
          out->set_phase(params.phase);
          for (const Point& p : points)
          {
            out->add_hit(p.hitsetkey, p.hitkey, p.x, p.y, p.z);
          }
          if (out->size_hits() == 0)
          {
            delete out;
            continue;
          }
          m_clusters->add_cluster(out);
          ++nclusters;
        }
      }
    }
  }

  if (Verbosity() > 0)
  {
    std::cout << Name() << "::process_event - event " << m_event
              << " assembled_tracks=" << nassembled
              << " poly_clusters=" << m_clusters->size()
              << " layer_clusters=" << nclusters
              << " missing_decisions=" << nmissing_decision
              << " skipped_tier=" << nskipped_tier
              << " empty_points=" << nempty_points << std::endl;
  }

  ++m_event;
  return Fun4AllReturnCodes::EVENT_OK;
}
