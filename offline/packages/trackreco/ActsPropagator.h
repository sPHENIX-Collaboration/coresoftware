
#ifndef ACTSPROPAGATOR_H
#define ACTSPROPAGATOR_H

#include <trackbase/ActsGeometry.h>

#include <Acts/Definitions/Algebra.hpp>
#include <Acts/EventData/BoundTrackParameters.hpp>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#include <Acts/Propagator/EigenStepper.hpp>
#pragma GCC diagnostic pop
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#include <Acts/Propagator/Propagator.hpp>
#pragma GCC diagnostic pop
#include <Acts/Propagator/Navigator.hpp>

#include <Acts/Utilities/Result.hpp>

#include <trackbase/ActsGeometry.h>

class SvtxTrack;
class SvtxVertex;
class SvtxVertexMap;
class SvtxTrackState;

class ActsPropagator
{
 public:
  using BoundTrackParam = Acts::BoundTrackParameters;
  using BoundTrackParamResult = Acts::Result<BoundTrackParam>;
  using BoundTrackParamPair = std::pair<float, BoundTrackParam>;
  using BTPPairResult = Acts::Result<BoundTrackParamPair>;
  using SurfacePtr = std::shared_ptr<const Acts::Surface>;
  using Stepper = Acts::EigenStepper<>;

  using FastPropagator = Acts::Propagator<Stepper>;
  using SphenixPropagator = Acts::Propagator<Stepper, Acts::Navigator>;

  // default constructor
  ActsPropagator() = default;

  // constructor with gemotry pointer
  ActsPropagator(ActsGeometry* geometry)
    : m_geometry(geometry)
  {}

  /// Helper functions for creating needed input for track propagation
  /// functions below
  SurfacePtr makeVertexSurface(const SvtxVertex* vertex);

  SurfacePtr makeVertexSurface(const Acts::Vector3& vertex);

  BoundTrackParamResult makeTrackParams(SvtxTrack* track, SvtxVertexMap* vertexMap);

  BoundTrackParamResult makeTrackParams(SvtxTrackState* state,
					int trackCharge,
					SurfacePtr surf);

  /// The return type is an Acts::Result of a std::pair, where the pair is
  /// a path length and the track parameters at the surface in units of mm
  /// and GeV. For an example of how to unpack this, see
  /// PHActsTrackProjection::propagateTrack and
  /// PHActsTrackProjection::updateSvtxTrack
  BTPPairResult propagateTrack(const Acts::BoundTrackParameters&, const unsigned int /*layer*/, Acts::Direction = Acts::Direction::Positive());

  BTPPairResult propagateTrack(const Acts::BoundTrackParameters&, const SurfacePtr&);

  /// The following function takes the track parameters at the vertex and
  /// propagates them in isolation to the requested surface, i.e. it does
  /// NOT stop at each layer in the sPHENIX detector on the way to the
  /// target surface
  BTPPairResult propagateTrackFast(const Acts::BoundTrackParameters&, const SurfacePtr&);

  /// get acts volume and layer from sphenix layer. Returns true on success
  bool checkLayer(
    const unsigned int sphenixlayer,
    unsigned int& actsvolume,
    unsigned int& actslayer) const;

  /// get sphenix layer from acts volume and layer from sphenix layer. Returns true on success
  /** this is the opposite transformation as checkLayer */
  static bool checkSphenixLayer( const unsigned int /*actsvolume*/, const unsigned int /*actslayer*/, unsigned int& /*sphenixlayer*/ );

  void verbosity(int verb) { m_verbosity = verb; }
  void setConstFieldValue(float field) { m_fieldval = field; }
  void constField() { m_constField = true; }
  void setOverstepLimit(const double overstep) { m_overstepLimit = overstep; }

  // create propagator
  SphenixPropagator makePropagator( Acts::Logging::Level = Acts::Logging::FATAL);

  // create propagator
  FastPropagator makeFastPropagator();

 private:
  void printTrackParams(const Acts::BoundTrackParameters& params);

  int m_verbosity = 0;

  bool m_constField = false;

  ActsGeometry* m_geometry = nullptr;

  float m_fieldval = 1.4 * Acts::UnitConstants::T;

  /// Default Acts limit
  float m_overstepLimit = 0.01 * Acts::UnitConstants::cm;  // sphenix units cm
};

#endif
