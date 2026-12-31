#ifndef TRACKRECO_ACTSTRANSFORMATIONS_H
#define TRACKRECO_ACTSTRANSFORMATIONS_H

#include "SvtxTrack.h"

#include <trackbase/ActsGeometry.h>
#include <trackbase/ActsTrackFittingAlgorithm.h>
#include <trackbase/TrkrDefs.h>

/// Acts includes to create all necessary definitions
#include <Acts/Definitions/Algebra.hpp>
#include <Acts/EventData/VectorMultiTrajectory.hpp>
#include <Acts/Utilities/BinnedArray.hpp>
#include <Acts/Utilities/Logger.hpp>

/// std (and the like) includes
#include <cmath>
#include <iostream>
#include <memory>
#include <utility>

// forward declarations
class SvtxTrack;
class SvtxTrackState;
class TrkrCluster;

/**
 * This is a helper class for rotating track covariance matrices to and from
 * the basis that Acts expects. The covariance matrix is nominally given in the
 * global basis (x,y,z,px,py,pz). Acts expects the covariance matrix in a local
 * basis with respect to the given reference point that is provided as an
 * option to the KalmanFitter.
 */
class ActsTransformations
{
 public:
  ActsTransformations() = default;

  /// Rotates an SvtxTrack covariance matrix from (x,y,z,px,py,pz) global
  /// cartesian coordinates to (d0, z0, phi, theta, q/p, time) coordinates for
  /// Acts. The track fitter performs the fitting with respect to the nominal
  /// origin of sPHENIX, so we rotate accordingly
  Acts::BoundSquareMatrix rotateSvtxTrackCovToActs(const SvtxTrack*) const;

  /// Rotates an SvtxTrack state covariance matrix from (x,y,z,px,py,pz) global
  /// cartesian coordinates to (d0, z0, phi, theta, q/p, time) coordinates for
  /// Acts. The track fitter performs the fitting with respect to the nominal
  /// origin of sPHENIX, so we rotate accordingly
  Acts::BoundSquareMatrix rotateSvtxTrackCovToActs(const SvtxTrackState*, const int charge) const;

  /// Rotates an Acts covariance matrix from (d0, z0, phi, theta, q/p, time) local curvilinear coordinates
  /// to global cartesian coordinates (x,y,z,px,py,pz) coordinates
  Acts::BoundSquareMatrix rotateActsCovToSvtxTrack(const ActsTrackFittingAlgorithm::TrackParameters&) const;

  /// Eigen decomposition of the correlation matrix of a bound covariance, to
  /// diagnose and repair a covariance that is not positive definite (the
  /// parameters span many orders of magnitude, so the eigenvalues of the
  /// covariance itself are not comparable)
  struct BoundCorrelationEigen
  {
    bool valid = false;    //< false if a variance is not positive or the eigensolver failed
    int badVariance = -1;  //< first parameter whose variance is not positive, -1 if none
    Acts::BoundVector sigma = Acts::BoundVector::Zero();
    Acts::BoundSquareMatrix correlation = Acts::BoundSquareMatrix::Zero();
    Acts::BoundVector eigenvalues = Acts::BoundVector::Zero();              //< increasing
    Acts::BoundSquareMatrix eigenvectors = Acts::BoundSquareMatrix::Zero();  //< in the columns
  };
  BoundCorrelationEigen boundCorrelationEigen(const Acts::BoundSquareMatrix& cov) const;

  /// Repair of a covariance that is not positive definite, as done by
  /// PHActsIterativeVertexFinder::setFixNonPDCovariance: the correlation
  /// eigenvalues below eigenvalueFloor are raised to it, the unit diagonal is
  /// restored, and the matrix is scaled back with the original sigmas, so
  /// every variance is unchanged and only the correlations move. eig is
  /// boundCorrelationEigen of the covariance. Returns false, and leaves cov
  /// unchanged, if eig is not valid or the result is not positive definite.
  /// maxCorrelationChange, if given, is set to the largest change of a
  /// correlation coefficient
  bool repairBoundCovariance(const BoundCorrelationEigen& eig, double eigenvalueFloor,
                             Acts::BoundSquareMatrix& cov, double* maxCorrelationChange = nullptr) const;

  void setVerbosity(int verbosity) { m_verbosity = verbosity; }

  void printMatrix(const std::string& message, const Acts::BoundSquareMatrix& matrix) const;

  /// Calculate the DCA for a given Acts fitted track parameters and
  /// vertex
  void calculateDCA(
    const ActsTrackFittingAlgorithm::TrackParameters& param,
    const Acts::Vector3& vertex,
    Acts::BoundSquareMatrix cov,
    Acts::GeometryContext& geoCtxt,
    float& dca3Dxy,
    float& dca3Dz,
    float& dca3DxyCov,
    float& dca3DzCov) const;

  //___________________________________________________________________________________________________________
  void fillSvtxTrackStates(
    const Acts::VectorMultiTrajectory& traj,
    const size_t& trackTip,
    SvtxTrack* svtxTrack,
    const Acts::GeometryContext& geoContext
    ) const;

  //___________________________________________________________________________________________________________
  void addTrackState(
    SvtxTrack* track,
    TrkrDefs::cluskey key,
    float pathlength,
    const Acts::BoundTrackParameters& params,
    const Acts::GeometryContext& geoContext ) const;

 private:
  int m_verbosity = 0;
};

#endif
