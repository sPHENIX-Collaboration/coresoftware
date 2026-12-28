#include "ActsAlignmentStates.h"
#include "ActsPropagator.h"

#include <phool/getClass.h>
#include <phool/PHCompositeNode.h>

#include <trackbase/ActsGeometry.h>
#include <trackbase/ActsSourceLink.h>
#include <trackbase/TpcDefs.h>
#include <trackbase/TrkrCluster.h>
#include <trackbase/TrkrClusterContainer.h>
#include <trackbase/TrkrDefs.h>

#include <trackbase_historic/SvtxAlignmentState.h>
#include <trackbase_historic/SvtxAlignmentStateMap.h>
#include <trackbase_historic/SvtxAlignmentState_v1.h>
#include <trackbase_historic/SvtxTrack.h>

#include <Acts/Definitions/Units.hpp>
#include <Acts/EventData/MeasurementHelpers.hpp>
#include <Acts/EventData/MultiTrajectory.hpp>
#include <Acts/EventData/MultiTrajectoryHelpers.hpp>
#include <Acts/Surfaces/Surface.hpp>

namespace
{
  template <class T>
  constexpr T square(const T& x)
  {
    return x * x;
  }
  template <class T>
  constexpr T get_r(const T& x, const T& y)
  {
    return std::sqrt(square(x) + square(y));
  }
}  // namespace

//_________________________________________________________________
void ActsAlignmentStates::loadNodes( PHCompositeNode* topNode )
{
  // load all nodes relevant to global position wrapper
  m_globalPositionWrapper.loadNodes(topNode);

  // geometry
  m_tGeometry = findNode::getClass<ActsGeometry>(topNode, "ActsGeometry");

  // cluster container
  m_clusterMap = findNode::getClass<TrkrClusterContainer>(topNode, m_clusterContainerName);
  if (!m_clusterMap)
  {
    std::cout << "ActsAlignmentStates::loadNodes - ERROR: cluster container "
              << m_clusterContainerName
              << " not found, alignment states will not be filled" << std::endl;
  }

  // state map
  m_alignmentStateMap = findNode::getClass<SvtxAlignmentStateMap>(topNode, m_alignmentStateMapName);

}

//_________________________________________________________________
void ActsAlignmentStates::fillAlignmentStateMap(
  const ActsTrackFittingAlgorithm::TrackContainer& tracks,
  const std::vector<Acts::TrackIndexType>& tips,
  SvtxTrack* track,
  const ActsTrackFittingAlgorithm::MeasurementContainer& measurements)
{
  // no cluster container: cannot build states (error printed once in loadNodes)
  if (!m_clusterMap)
  {
    return;
  }

  const auto& mj = tracks.trackStateContainer();
  const auto& trackTip = tips.front();
  const auto crossing = track->get_silicon_seed()->get_crossing();

  ActsPropagator propagator(m_tGeometry);
  std::istringstream stringline(m_fieldMap);
  double fieldstrength = std::numeric_limits<double>::quiet_NaN();
  stringline >> fieldstrength;
  if (!stringline.fail())
  {
    propagator.constField();
    propagator.setConstFieldValue(fieldstrength);
  }

  SvtxAlignmentStateMap::StateVec statevec;
  if (m_verbosity > 2)
  {
    std::cout << "Beginning alignment state creation for track "
              << track->get_id() << std::endl;
  }

  std::vector<Acts::BoundIndices> indices{Acts::eBoundLoc0, Acts::eBoundLoc1, Acts::eBoundPhi, Acts::eBoundTheta, Acts::eBoundQOverP, Acts::eBoundTime};

  auto *silseed = track->get_silicon_seed();
  int nmaps = 0;
  int nintt = 0;
  for (auto iter = silseed->begin_cluster_keys();
       iter != silseed->end_cluster_keys();
       ++iter)
  {
    TrkrDefs::cluskey ckey = *iter;
    if (TrkrDefs::getTrkrId(ckey) == TrkrDefs::TrkrId::mvtxId)
    {
      nmaps++;
    }
    if (TrkrDefs::getTrkrId(ckey) == TrkrDefs::TrkrId::inttId)
    {
      nintt++;
    }
  }

  if (nmaps < 2 || nintt < 2)
  {
    return;
  }

  //! make sure the track was fully fit through the mvtx
  SvtxTrackState* firststate = (*std::next(track->begin_states(), 1)).second;
  if (get_r(firststate->get_x(), firststate->get_y()) > 5.)
  {
    return;
  }

  mj.visitBackwards(trackTip, [&](const auto& state)
                    {
    /// Collect only track states which were used in smoothing of KF and are measurements
    if (! state.hasSmoothed() ||
        ! state.typeFlags().isMeasurement())
    {
      return true;
    }

    const auto& surface = state.referenceSurface();
    auto sl = state.getUncalibratedSourceLink().template get<ActsSourceLink>();
    auto ckey = sl.cluskey();
    Acts::Vector2 localMeas = Acts::Vector2::Zero();
    /// get the local measurement that acts used
    const auto measurement = measurements.getMeasurement(sl.index());
    localMeas(0) = measurement.parameters()[0];
    localMeas(1) = measurement.parameters()[1];

    if (m_verbosity > 2)
    {
      std::cout << "sl index and ckey " << sl.index() << ", "
        << sl.cluskey() << " with local position "
        << localMeas.transpose() << std::endl;
    }

    auto clus = m_clusterMap->findCluster(ckey);
    if (!clus)
    {
      if (m_verbosity > 0)
      {
        std::cout << "ActsAlignmentStates - cluster " << ckey
                  << " not in " << m_clusterContainerName
                  << ", skipping this state" << std::endl;
      }
      return true;
    }

    // local state vector
    const auto H = state.projectorSubspaceHelper().fullProjector().topLeftCorner(
        state.calibratedSize(), Acts::eBoundSize);
    const Acts::Vector2 localState = H * state.smoothed();

    // Local residual between measurement and smoothed Acts state
    const Acts::Vector2 localResidual = localMeas - localState;

    // get cluster global position, in acts units
    const Acts::Vector3 clusGlobal = m_globalPositionWrapper.getGlobalPositionDistortionCorrected(ckey, clus, crossing)*Acts::UnitConstants::cm;

    const Acts::FreeVector globalStateParams = Acts::transformBoundToFreeParameters(surface, m_tGeometry->geometry().getGeoContext(), state.smoothed());
    const Acts::Vector3 stateGlobal = globalStateParams.segment<3>(Acts::eFreePos0);

    const Acts::Vector3 clus_sigma =
    {
      clus->getRPhiError() / sqrt(2) * Acts::UnitConstants::cm,
      clus->getRPhiError() / sqrt(2) * Acts::UnitConstants::cm,
      clus->getZError() * Acts::UnitConstants::cm
    };

    if (m_verbosity > 2)
    {
      std::cout << "clus global is " << clusGlobal.transpose() << std::endl
                << "state global is " << stateGlobal.transpose() << std::endl;
      std::cout << "   clus errors are " << clus_sigma.transpose() << std::endl;
      std::cout << "   clus loc is " << localMeas.transpose() << std::endl;
      std::cout << "   state loc is " << localState << std::endl;
      std::cout << "   local residual is " << localResidual.transpose() << std::endl;
    }

    // Get the derivative of alignment (global) parameters w.r.t. measurement or residual
    /// The local bound parameters still have access to global phi/theta
  
    const double phi = state.smoothed()[Acts::eBoundPhi];
    const double theta = state.smoothed()[Acts::eBoundTheta];

    Acts::Vector3 tangent = Acts::makeDirectionFromPhiTheta(phi,theta);

    // opposite convention for coordinates in Acts
    tangent *= -1;

    if(m_verbosity > 2)
    {
      std::cout << "tangent vector to track state is " << tangent.transpose() << std::endl;
    }

    const auto projxy = get_projectionXY(surface, tangent);

    const Acts::Vector3 sensorCenter = surface.center(m_tGeometry->geometry().getGeoContext());
    const Acts::Vector3 OM = stateGlobal - sensorCenter;

    const auto globDeriv = makeGlobalDerivatives(OM, projxy);

    if(m_verbosity > 2)
      {
	std::cout << "   global deriv calcs" << std::endl
		  << "stateGlobal: " << stateGlobal.transpose()
		  << ", sensor center " << sensorCenter.transpose() << std::endl
		  << ", OM " << OM.transpose() << std::endl << "   projxy "
		  << projxy.first.transpose() << ", "
		  << projxy.second.transpose() << std::endl
		  << "global derivatives " << std::endl << globDeriv << std::endl;
      }

    //! this is the derivative of the state wrt to Acts track parameters
    //! e.g. (d_0, z_0, phi, theta, q/p, t)
      //auto localDeriv = H * state.jacobian();
      auto localDeriv = makeLocalDerivatives(H);
      SvtxAlignmentState::ActsTrackParamsVector localmeaserrpsuedo = SvtxAlignmentState::ActsTrackParamsVector::Zero();
      auto localDerivPsuedo = makeLocalDerivativesPsuedo(state, localmeaserrpsuedo);
      if (m_verbosity > 2)
      {
	      std::cout << "local deriv " << std::endl << localDeriv << std::endl;
      }

    auto svtxstate = std::make_unique<SvtxAlignmentState_v1>();

    svtxstate->set_residual(localResidual);
    svtxstate->set_local_derivative_matrix(localDeriv);
    svtxstate->set_local_derivative_psuedo_matrix(localDerivPsuedo);
    svtxstate->set_local_psuedo_measurement_err(localmeaserrpsuedo);
    svtxstate->set_global_derivative_matrix(globDeriv);
    svtxstate->set_cluster_key(ckey);

    statevec.push_back(svtxstate.release());
    return true; });

  if (m_verbosity > 2)
  {
    std::cout << "Inserting track " << track->get_id() << " with nstates "
              << statevec.size() << std::endl;
  }

  m_alignmentStateMap->insertWithKey(track->get_id(), statevec);

  return;
}

SvtxAlignmentState::GlobalMatrix
ActsAlignmentStates::makeGlobalDerivatives(const Acts::Vector3& OM,
                                           const std::pair<Acts::Vector3, Acts::Vector3>& projxy)
{
  SvtxAlignmentState::GlobalMatrix globalder = SvtxAlignmentState::GlobalMatrix::Zero();
  Acts::SquareMatrix3 unit = Acts::SquareMatrix3::Identity();

  //! x residual rotations
  globalder(0, 0) = ((unit.col(0)).cross(OM)).dot(projxy.first);
  globalder(0, 1) = ((unit.col(1)).cross(OM)).dot(projxy.first);
  globalder(0, 2) = ((unit.col(2)).cross(OM)).dot(projxy.first);
  //! x residual translations
  globalder(0, 3) = unit.col(0).dot(projxy.first);
  globalder(0, 4) = unit.col(1).dot(projxy.first);
  globalder(0, 5) = unit.col(2).dot(projxy.first);

  //! y residual rotations
  globalder(1, 0) = ((unit.col(0)).cross(OM)).dot(projxy.second);
  globalder(1, 1) = ((unit.col(1)).cross(OM)).dot(projxy.second);
  globalder(1, 2) = ((unit.col(2)).cross(OM)).dot(projxy.second);
  //! y residual translations
  globalder(1, 3) = unit.col(0).dot(projxy.second);
  globalder(1, 4) = unit.col(1).dot(projxy.second);
  globalder(1, 5) = unit.col(2).dot(projxy.second);

  return globalder;
}

SvtxAlignmentState::LocalMatrix
ActsAlignmentStates::makeLocalDerivatives(const auto& H)
{
  SvtxAlignmentState::LocalMatrix localder = SvtxAlignmentState::LocalMatrix::Zero();
  //std::cout<< "H is " << std::endl << H << std::endl;
  for (int i = 0; i < SvtxAlignmentState::NRES; ++i)
  {
    for (int j = 0; j < SvtxAlignmentState::NLOC; ++j)
    {
      localder(i, j) = H(i, j);
    }
  }
  return localder;
}

SvtxAlignmentState::LocalMatrixPsuedo
ActsAlignmentStates::makeLocalDerivativesPsuedo(const auto& state, SvtxAlignmentState::ActsTrackParamsVector& localmeaserrpsuedo)
{
  SvtxAlignmentState::LocalMatrixPsuedo localderpsuedo = SvtxAlignmentState::LocalMatrixPsuedo::Zero();
  localmeaserrpsuedo.setZero();
  Acts::ActsDynamicMatrix updatedCovariance{SvtxAlignmentState::NLOC,
                                        SvtxAlignmentState::NLOC};
  Acts::ActsDynamicMatrix updatedProjection{SvtxAlignmentState::NRES,
                                        SvtxAlignmentState::NLOC};

  const auto H = state.projectorSubspaceHelper().fullProjector().topLeftCorner(
                                      state.calibratedSize(), Acts::eBoundSize);

  for (int internalTPindex = 0; internalTPindex < SvtxAlignmentState::NLOC; ++internalTPindex)
  {        
    updatedProjection.col(internalTPindex) = H.col(internalTPindex);
    for (int internalTPindex2 = 0; internalTPindex2 < SvtxAlignmentState::NLOC; ++internalTPindex2)
    {
      updatedCovariance(internalTPindex, internalTPindex2) = state.covariance()(internalTPindex, internalTPindex2);
    }
  }

  const Acts::ActsDynamicMatrix weightMatMeasurements =
      updatedProjection.transpose() * state.effectiveCalibratedCovariance().inverse() *
      updatedProjection;

  const Acts::ActsDynamicMatrix regularisedCov =
      regulariseCovariance(updatedCovariance, -1, -1, 1.e-9);

  const Acts::ActsDynamicMatrix correlationTerm =
      getInverseComplement(regularisedCov, weightMatMeasurements);

  
  Eigen::SelfAdjointEigenSolver<Acts::ActsDynamicMatrix> eigenSolver(
      correlationTerm);
  if (eigenSolver.info() != Eigen::Success) {
    std::cout << " FAILED to find decompose correlation term" << std::endl;
    return localderpsuedo;
  }
  const Acts::ActsDynamicVector& eigenVals = eigenSolver.eigenvalues();
  const Acts::ActsDynamicMatrix& eigenVecs = eigenSolver.eigenvectors();

  /// convert each EV to a pseudo-measurement. Row iMeas is the local
  /// derivative of pseudo-measurement iMeas (its eigenvector), as read
  /// row by row into Mille; skipped (non-positive) EVs keep a sigma of 0,
  /// which Mille drops.
  for (long iMeas = 0; iMeas < eigenVecs.rows();
       ++iMeas) {  // fill the local derivatives from the current eigenvector
    // skip negative EV
    if (eigenVals(iMeas) <= 0) {
      continue;
    }
    localmeaserrpsuedo(iMeas) = 1./std::sqrt(eigenVals(iMeas));
    for (std::size_t iPar = 0; iPar < SvtxAlignmentState::NLOC; ++iPar) {
      localderpsuedo(iMeas, iPar) = eigenVecs(iPar, iMeas);
    }
  }

  return localderpsuedo;
}

//______________________________________________________
std::pair<Acts::Vector3, Acts::Vector3> ActsAlignmentStates::get_projectionXY(const Acts::Surface& surface, const Acts::Vector3& tangent)
{
  Acts::Vector3 projx = Acts::Vector3::Zero();
  Acts::Vector3 projy = Acts::Vector3::Zero();

  // get the plane of the surface
  Acts::Vector3 sensorCenter = surface.center(m_tGeometry->geometry().getGeoContext());
  // sensorNormal is the Z vector
  Acts::Vector3 Z = -surface.normal(m_tGeometry->geometry().getGeoContext(),
    Acts::Vector3(1,1,1), Acts::Vector3(1,1,1));

  // get surface X and Y unit vectors in global frame
  // transform Xlocal = 1.0 to global, subtract the surface center, normalize to 1
  Acts::Vector3 xloc(1.0, 0.0, 0.0);
  Acts::Vector3 xglob = surface.localToGlobalTransform(m_tGeometry->geometry().getGeoContext()) * xloc;

  Acts::Vector3 yloc(0.0, 1.0, 0.0);
  Acts::Vector3 yglob = surface.localToGlobalTransform(m_tGeometry->geometry().getGeoContext()) * yloc;

  Acts::Vector3 X = (xglob - sensorCenter) / (xglob - sensorCenter).norm();
  Acts::Vector3 Y = (yglob - sensorCenter) / (yglob - sensorCenter).norm();

  projx = X - (tangent.dot(X) / tangent.dot(Z)) * Z;
  projy = Y - (tangent.dot(Y) / tangent.dot(Z)) * Z;
  if (m_verbosity > 2)
  {
    std::cout << "projxy " << projx.transpose() << ", " << projy.transpose() << std::endl;
  }

  return std::make_pair(projx, projy);
}

Acts::ActsDynamicMatrix ActsAlignmentStates::regulariseCovariance(const Acts::ActsDynamicMatrix& inputCov,
                                                 double conditionCutOff,
                                                 double removeHugeLeading,
                                                 double stabilisationDiag)
{
  Acts::ActsDynamicMatrix out =
      Acts::ActsDynamicMatrix::Zero(inputCov.rows(), inputCov.cols());

  /// optionally add a tiny diagonal matrix for additional stabilisation
  Acts::ActsDynamicMatrix regularisation =
      Acts::ActsDynamicMatrix::Zero(inputCov.rows(), inputCov.cols());
  if (stabilisationDiag > 0) {
    regularisation = stabilisationDiag * Acts::ActsDynamicMatrix::Identity(
                                             inputCov.rows(), inputCov.cols());
  }
  auto eigensolver = Eigen::SelfAdjointEigenSolver<Acts::ActsDynamicMatrix>(
      inputCov + regularisation);

  if (eigensolver.info() != Eigen::Success) {
    std::cout << " FAILED to find eigenvec" << std::endl;
    return out;
  }
  auto eigenVals = eigensolver.eigenvalues();
  auto eigenVecs = eigensolver.eigenvectors();

  std::size_t maxIndex = eigenVals.size() - 1;
  double lambdaMax = eigenVals(eigenVals.size() - 1);
  // check for a huge leading eigenvalue - this happens when the time coordinate
  // is unconstrained
  if (removeHugeLeading > 0 &&
      lambdaMax > removeHugeLeading * eigenVals(maxIndex - 1)) {
    --maxIndex;
    lambdaMax = eigenVals(maxIndex);
  }
  double lambdaMin = eigenVals(0);
  if (conditionCutOff > 0) {
    lambdaMin = conditionCutOff * lambdaMax;
  }
  // clamp the EV to the permitted interval
  for (Eigen::Index i = 0; i < eigenVals.size(); ++i) {
    out(i, i) = std::clamp(eigenVals(i), lambdaMin, lambdaMax);
  }
  // then return the regularised matrix as V D V^T
  out = out * eigenVecs.transpose();
  out = eigenVecs * out;
  return out;
}

Acts::ActsDynamicMatrix ActsAlignmentStates::getInverseComplement(const Acts::ActsDynamicMatrix& target,
                                           const Acts::ActsDynamicMatrix& existing_sol)
{
  Acts::ActsDynamicMatrix Rhs =
      Acts::ActsDynamicMatrix::Identity(target.rows(), target.cols()) -
      target * existing_sol;
  // call decomposition from Eigen (prefer over llt for semi-def. matrices)
  auto LDLT = target.ldlt();
  Acts::ActsDynamicMatrix solution = LDLT.solve(Rhs);
  // finally, symmetrise to correct for floating point effects
  solution = 0.5 * (solution + solution.transpose());
  return solution;
}