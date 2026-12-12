// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/quest/io/STEPReader.hpp"
#include "axom/quest/interface/internal/QuestHelpers.hpp"

#ifndef AXOM_USE_OPENCASCADE
  #error STEPReader should only be included when Axom is configured with opencascade
#endif

#include "axom/slic.hpp"
#include "axom/fmt.hpp"
#include "axom/core/utilities/Units.hpp"

#include "opencascade/BRep_Tool.hxx"
#include "opencascade/BRepBuilderAPI_MakeFace.hxx"
#include "opencascade/BRepBuilderAPI_NurbsConvert.hxx"
#include "opencascade/BRepBuilderAPI_Copy.hxx"
#include "opencascade/BRepTools_NurbsConvertModification.hxx"
#include "opencascade/BndLib_Add2dCurve.hxx"
#include "opencascade/Bnd_Box2d.hxx"
#include "opencascade/BRepCheck_Analyzer.hxx"
#include "opencascade/BRepCheck_Face.hxx"
#include "opencascade/BRepMesh_IncrementalMesh.hxx"
#include "opencascade/BRepTools.hxx"
#include "opencascade/BRepTools_WireExplorer.hxx"
#include "opencascade/BRepBndLib.hxx"
#include "opencascade/Geom_BSplineSurface.hxx"
#include "opencascade/Geom_BSplineCurve.hxx"
#include "opencascade/Geom_Circle.hxx"
#include "opencascade/Geom_Ellipse.hxx"
#include "opencascade/Geom_Line.hxx"
#include "opencascade/GeomConvert.hxx"
#include "opencascade/GeomAdaptor_Curve.hxx"
#include "opencascade/GeomAdaptor_Surface.hxx"
#include "opencascade/ProjLib_ProjectedCurve.hxx"
#include "opencascade/ProjLib_ComputeApproxOnPolarSurface.hxx"
#include "opencascade/GeomAPI_ProjectPointOnCurve.hxx"
#include "opencascade/Geom_RectangularTrimmedSurface.hxx"
#include "opencascade/Geom_Surface.hxx"
#include "opencascade/Geom2d_BSplineCurve.hxx"
#include "opencascade/Geom2d_Curve.hxx"
#include "opencascade/Geom2d_TrimmedCurve.hxx"
#include "opencascade/Geom2dConvert.hxx"
#include "opencascade/Interface_Static.hxx"
#include "opencascade/Poly_Triangulation.hxx"
#include "opencascade/Precision.hxx"
#include "opencascade/Standard_ConstructionError.hxx"
#include "opencascade/STEPControl_Reader.hxx"
#include "opencascade/TopExp_Explorer.hxx"
#include "opencascade/TopLoc_Location.hxx"
#include "opencascade/TopoDS_Edge.hxx"
#include "opencascade/TopoDS_Face.hxx"
#include "opencascade/TopoDS_Shape.hxx"
#include "opencascade/TopoDS_Wire.hxx"
#include "opencascade/TopoDS.hxx"
#include "opencascade/TopTools_MapOfShape.hxx"
#include "opencascade/gp.hxx"
#include "opencascade/gp_Vec2d.hxx"
#include "opencascade/TColgp_Array1OfPnt2d.hxx"
#include "opencascade/TColgp_Array2OfPnt.hxx"
#include "opencascade/TColStd_Array1OfInteger.hxx"
#include "opencascade/TColStd_Array1OfReal.hxx"
#include "opencascade/TColStd_Array2OfReal.hxx"

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <utility>
#include <vector>

namespace axom::quest
{
namespace internal
{
namespace
{
constexpr int CurveDim = 2;
constexpr int SpaceDim = 3;
using NCurve = axom::primal::NURBSCurve<double, CurveDim>;

using NPatch = axom::primal::NURBSPatch<double, SpaceDim>;
using NPatchArray = axom::Array<NPatch>;

using PointType = axom::primal::Point<double, CurveDim>;
using PointType3D = axom::primal::Point<double, SpaceDim>;
using BBox2D = axom::primal::BoundingBox<double, CurveDim>;
using BBox3D = axom::primal::BoundingBox<double, SpaceDim>;

// Open Cascade's tolerances are in physical space. A small 3D gap can still be large in UV.
constexpr double UVTolerance = 1e-7;

// Copy Open Cascade knot sequences w/ repeated knots for multiplicity to an axom::Array
axom::Array<double> copyKnotSequence(const TColStd_Array1OfReal& knots)
{
  return axom::Array<double>(axom::ArrayView<const double>(&knots.First(), knots.Length()));
}

/// Bounds of the curve itself, rather than its control polygon.
BBox2D pcurveBounds(const opencascade::handle<Geom2d_BSplineCurve>& curve)
{
  Bnd_Box2d box;
  BndLib_Add2dCurve::AddOptimal(curve,
                                curve->FirstParameter(),
                                curve->LastParameter(),
                                Precision::PConfusion(),
                                box);
  if(box.IsVoid())
  {
    return BBox2D();
  }
  box.SetGap(0.);
  PointType lo, hi;
  box.Get(lo[0], lo[1], hi[0], hi[1]);
  return BBox2D(lo, hi);
}

// A control-point box is cheaper when only deciding whether to try interval projection.
BBox2D pcurveControlBounds(const opencascade::handle<Geom2d_BSplineCurve>& curve)
{
  BBox2D bounds;
  for(int i = 1; i <= curve->NbPoles(); ++i)
  {
    const auto p = curve->Pole(i);
    bounds.addPoint(PointType {p.X(), p.Y()});
  }
  return bounds;
}

bool spansMultiplePeriods(const opencascade::handle<Geom_BSplineSurface>& surface,
                          const BBox2D& bounds)
{
  const auto extent = bounds.range();
  return (surface->IsUPeriodic() && extent[0] > surface->UPeriod() + Precision::PConfusion()) ||
    (surface->IsVPeriodic() && extent[1] > surface->VPeriod() + Precision::PConfusion());
}

opencascade::handle<Geom2d_BSplineCurve> trimPcurve(const opencascade::handle<Geom2d_Curve>& curve,
                                                    double first,
                                                    double last)
{
  const opencascade::handle<Geom2d_TrimmedCurve> trimmed =
    new Geom2d_TrimmedCurve(curve, first, last, true, false);
  const auto spline = opencascade::handle<Geom2d_BSplineCurve>::DownCast(trimmed->BasisCurve());
  if(!spline.IsNull())
  {
    // The trimmed curve owns this copy. Retain Open Cascade's default tolerance for ordinary
    // ranges, but keep the endpoint tolerance neighborhoods disjoint on short ranges.
    const double tolerance = std::min(Precision::PConfusion(),
                                      0.25 * (trimmed->LastParameter() - trimmed->FirstParameter()));
    spline->Segment(trimmed->FirstParameter(), trimmed->LastParameter(), tolerance);
    return spline;
  }
  return Geom2dConvert::CurveToBSplineCurve(trimmed);
}

/// Sample parameters in [\a first, \a last], including every knot span in \a knots,
/// even when a span is short.
axom::Array<double> sampleParameters(double first, double last, axom::ArrayView<const double> knots)
{
  constexpr int numSamples = 1001;
  constexpr int samplesPerSpan = 21;
  axom::Array<double> samples(numSamples);
  axom::numerics::linspace(first, last, samples.data(), numSamples);
  for(int i = 0; i + 1 < knots.size(); ++i)
  {
    const double a = std::max(first, knots[i]);
    const double b = std::min(last, knots[i + 1]);
    if(b > a)
    {
      double spanSamples[samplesPerSpan];
      axom::numerics::linspace(a, b, spanSamples, samplesPerSpan);
      samples.append(axom::ArrayView<double>(spanSamples, samplesPerSpan));
    }
  }
  return samples;
}

axom::Array<double> pcurveSamples(const opencascade::handle<Geom2d_BSplineCurve>& curve)
{
  const auto& knots = curve->KnotSequence();
  return sampleParameters(curve->FirstParameter(),
                          curve->LastParameter(),
                          axom::ArrayView<const double>(&knots.First(), knots.Length()));
}

/// Tolerance for accepting a pcurve of \a edge on \a face, in physical space.
double pcurveTolerance(const TopoDS_Edge& edge, const TopoDS_Face& face)
{
  return std::max({Precision::Confusion(), BRep_Tool::Tolerance(face), BRep_Tool::Tolerance(edge)});
}

/// Returns the whole-period translation that moves \a from nearest to \a to.
gp_Vec2d periodShift(const gp_Pnt2d& from,
                     const gp_Pnt2d& to,
                     const opencascade::handle<Geom_BSplineSurface>& surface)
{
  const double du = surface->IsUPeriodic()
    ? std::round((to.X() - from.X()) / surface->UPeriod()) * surface->UPeriod()
    : 0.;
  const double dv = surface->IsVPeriodic()
    ? std::round((to.Y() - from.Y()) / surface->VPeriod()) * surface->VPeriod()
    : 0.;
  return gp_Vec2d(du, dv);
}

void alignPeriodicPcurve(const opencascade::handle<Geom2d_BSplineCurve>& curve,
                         const gp_Pnt2d& start,
                         const opencascade::handle<Geom_BSplineSurface>& surface)
{
  curve->Translate(periodShift(curve->Value(curve->FirstParameter()), start, surface));
}

// Join nonrational C1 pieces without rescaling their original knot parameters.
opencascade::handle<Geom2d_BSplineCurve> joinPcurveIntervals(
  axom::ArrayView<const opencascade::handle<Geom2d_BSplineCurve>> pieces,
  int degree,
  double last)
{
  int numPoles = 1, numKnots = 1;
  for(auto& piece : pieces)
  {
    piece->IncreaseDegree(degree);
    numPoles += piece->NbPoles() - 1;
    numKnots += piece->NbKnots() - 1;
  }
  TColgp_Array1OfPnt2d poles(1, numPoles);
  TColStd_Array1OfReal knots(1, numKnots);
  TColStd_Array1OfInteger multiplicities(1, numKnots);
  int pole = 1, knot = 1;
  for(const auto& piece : pieces)
  {
    for(int i = pole == 1 ? 1 : 2; i <= piece->NbPoles(); ++i)
    {
      poles(pole++) = piece->Pole(i);
    }
    for(int i = 1; i < piece->NbKnots(); ++i)
    {
      knots(knot) = piece->Knot(i);
      multiplicities(knot) = knot > 1 && i == 1 ? degree : piece->Multiplicity(i);
      ++knot;
    }
  }
  knots(knot) = last;
  multiplicities(knot) = degree + 1;
  return new Geom2d_BSplineCurve(poles, knots, multiplicities, degree);
}

/// A 3D edge curve restricted to its topological parameter interval.
struct EdgeCurve
{
  explicit EdgeCurve(const TopoDS_Edge& edge) { curve = BRep_Tool::Curve(edge, first, last); }

  opencascade::handle<Geom_Curve> curve;
  double first {}, last {};
};

/// Project and validate pcurves against one source edge and one periodic surface.
/// Existing pcurves may use different parameters; new projections must match the source edge.
class PeriodicPcurveProjector
{
public:
  PeriodicPcurveProjector(const EdgeCurve& source,
                          const opencascade::handle<Geom_BSplineSurface>& surface,
                          double tolerance)
    : m_source(source)
    , m_surface(surface)
    , m_tolerance(tolerance)
  { }

  opencascade::handle<Geom2d_BSplineCurve> project(const gp_Pnt2d& oldStart,
                                                   bool retryIntervals = false) const
  {
    // Bound the projection search by the source tolerance used to accept the pcurve.
    // Open Cascade defaults to a much larger distance and can spend time fitting invalid guesses.
    ProjLib_ProjectedCurve projection;
    projection.Load(new GeomAdaptor_Surface(m_surface));
    projection.Load(std::max(1e-10, m_tolerance * .05));
    projection.SetMaxDist(m_tolerance);
    projection.Perform(new GeomAdaptor_Curve(m_source.curve, m_source.first, m_source.last));
    const auto projected = projection.BSpline();
    if(projected.IsNull())
    {
      return {};
    }
    auto candidate = trimPcurve(projected, m_source.first, m_source.last);
    alignPeriodicPcurve(candidate, oldStart, m_surface);
    if(matchesSource(candidate))
    {
      return candidate;
    }
    if(retryIntervals && m_source.curve->IsKind(STANDARD_TYPE(Geom_BSplineCurve)))
    {
      candidate = projectIntervals(oldStart);
      if(!candidate.IsNull() && matchesSource(candidate))
      {
        return candidate;
      }
    }
    return {};
  }

  // Keep the converted pcurve unless a replacement passes the source tolerance.
  opencascade::handle<Geom2d_BSplineCurve> refine(
    const opencascade::handle<Geom2d_BSplineCurve>& curve) const
  {
    try
    {
      if(!needsRefinement(curve))
      {
        return curve;
      }
      // A control-point box suffices to identify possible multi-period trims.
      // The interval fit still has to pass the source tolerance check.
      const bool retryIntervals = spansMultiplePeriods(m_surface, pcurveControlBounds(curve));
      const auto candidate = project(curve->Value(curve->FirstParameter()), retryIntervals);
      if(!candidate.IsNull())
      {
        return candidate;
      }
    }
    catch(const Standard_Failure&)
    {
      // Keep the converted pcurve if projection fails.
    }
    return curve;
  }

private:
  gp_Pnt pointOnSurface(const opencascade::handle<Geom2d_BSplineCurve>& curve, double t) const
  {
    const auto uv = curve->Value(t);
    return m_surface->Value(uv.X(), uv.Y());
  }

  bool needsRefinement(const opencascade::handle<Geom2d_BSplineCurve>& curve) const
  {
    double error = 0.;
    const auto start = m_source.curve->Value(m_source.first),
               end = m_source.curve->Value(m_source.last);
    for(double t : pcurveSamples(curve))
    {
      const auto xyz = pointOnSurface(curve, t);
      // A nearby point on the source edge bounds the nearest-point distance.
      if(t >= m_source.first && t <= m_source.last &&
         xyz.Distance(m_source.curve->Value(t)) <= m_tolerance)
      {
        continue;
      }
      // Without an interior foot point, the nearest point on the edge is an endpoint.
      // This happens for samples beyond the ends of short edges, so keep measuring.
      double distance = std::min(xyz.Distance(start), xyz.Distance(end));
      GeomAPI_ProjectPointOnCurve projection(xyz, m_source.curve, m_source.first, m_source.last);
      if(projection.NbPoints() > 0)
      {
        distance = std::min(distance, projection.LowerDistance());
      }
      error = std::max(error, distance);
      // Further samples cannot change the decision to try refining this pcurve.
      if(error > m_tolerance)
      {
        break;
      }
    }
    error = std::max({error,
                      pointOnSurface(curve, curve->FirstParameter()).Distance(start),
                      pointOnSurface(curve, curve->LastParameter()).Distance(end)});
    return !(error <= m_tolerance);
  }

  // Projection preserves the source parameterization, so compare at matching parameters.
  bool matchesSource(const opencascade::handle<Geom2d_BSplineCurve>& candidate) const
  {
    for(double t : pcurveSamples(candidate))
    {
      if(!(pointOnSurface(candidate, t).Distance(m_source.curve->Value(t)) <= m_tolerance))
      {
        return false;
      }
    }
    return true;
  }

  // Open Cascade joins C1 intervals with at most a one-period shift.
  // Multi-period trims need the full integer shift at each join to preserve their winding.
  // The first interval starts in the period of \a oldStart.
  opencascade::handle<Geom2d_BSplineCurve> projectIntervals(const gp_Pnt2d& oldStart) const
  {
    const GeomAdaptor_Curve adaptor(m_source.curve, m_source.first, m_source.last);
    const int numIntervals = adaptor.NbIntervals(GeomAbs_C1);
    // A single interval has no periodic joins to repair.
    if(numIntervals <= 1)
    {
      return {};
    }
    TColStd_Array1OfReal intervals(1, numIntervals + 1);
    adaptor.Intervals(intervals, GeomAbs_C1);
    const opencascade::handle<GeomAdaptor_Surface> surfaceAdaptor =
      new GeomAdaptor_Surface(m_surface);
    axom::Array<opencascade::handle<Geom2d_BSplineCurve>> pieces;
    int degree = 0;
    for(int i = intervals.Lower(); i < intervals.Upper(); ++i)
    {
      ProjLib_ComputeApproxOnPolarSurface projection;
      // The higher-level projector floors its fitting tolerance at Precision::Confusion().
      // Use a tighter fit here, but retain the source tolerance for search and acceptance.
      projection.SetTolerance(std::max(1e-10, m_tolerance * .05));
      projection.SetMaxDist(m_tolerance);
      projection.Perform(new GeomAdaptor_Curve(m_source.curve, intervals(i), intervals(i + 1)),
                         surfaceAdaptor);
      const auto projected = projection.BSpline();
      if(projected.IsNull() || projected->IsRational())
      {
        return {};
      }
      auto piece = trimPcurve(projected, intervals(i), intervals(i + 1));
      const auto& start =
        pieces.empty() ? oldStart : pieces.back()->Value(pieces.back()->LastParameter());
      alignPeriodicPcurve(piece, start, m_surface);
      degree = std::max(degree, piece->Degree());
      pieces.push_back(piece);
    }

    return joinPcurveIntervals(pieces.view(), degree, m_source.last);
  }

  EdgeCurve m_source;
  opencascade::handle<Geom_BSplineSurface> m_surface;
  double m_tolerance;
};

opencascade::handle<Geom2d_BSplineCurve> refinePeriodicPcurve(
  const opencascade::handle<Geom2d_BSplineCurve>& curve,
  const opencascade::handle<Geom_BSplineSurface>& surface,
  const TopoDS_Edge& sourceEdge,
  const TopoDS_Face& sourceFace)
{
  if(BRep_Tool::Degenerated(sourceEdge))
  {
    return curve;
  }
  const EdgeCurve original(sourceEdge);
  if(original.curve.IsNull())
  {
    return curve;
  }
  return PeriodicPcurveProjector(original, surface, pcurveTolerance(sourceEdge, sourceFace)).refine(curve);
}

/// True when conversion closed a periodic direction of \a source but dropped its periodic basis.
bool lostPeriodicity(const opencascade::handle<Geom_Surface>& source,
                     const opencascade::handle<Geom_BSplineSurface>& spline,
                     bool uDirection)
{
  return uDirection ? source->IsUPeriodic() && spline->IsUClosed() && !spline->IsUPeriodic()
                    : source->IsVPeriodic() && spline->IsVClosed() && !spline->IsVPeriodic();
}

/// True when \a trimmed spans one period of its basis, from seam to seam,
/// in every periodic direction.
bool spansFullPeriods(const opencascade::handle<Geom_RectangularTrimmedSurface>& trimmed)
{
  if(trimmed.IsNull())
  {
    return false;
  }
  const auto basis = trimmed->BasisSurface();
  const bool uPeriodic = basis->IsUPeriodic(), vPeriodic = basis->IsVPeriodic();
  double u0, u1, v0, v1, seamU, seamV, unused;
  trimmed->Bounds(u0, u1, v0, v1);
  basis->Bounds(seamU, unused, seamV, unused);
  const auto spansPeriod = [](double first, double last, double seam, double period) {
    return std::abs(first - seam) <= Precision::PConfusion() &&
      std::abs(last - first - period) <= Precision::PConfusion();
  };
  return (uPeriodic || vPeriodic) && (!uPeriodic || spansPeriod(u0, u1, seamU, basis->UPeriod())) &&
    (!vPeriodic || spansPeriod(v0, v1, seamV, basis->VPeriod()));
}

/// True when \a source_face lies on a full-period trim of a spline surface.
/// convertFullPeriodSurface copies the spline basis without changing its parameterization,
/// so the source pcurves remain valid.
bool isFullPeriodSplineTrim(const TopoDS_Face& source_face)
{
  TopLoc_Location location;
  const auto trimmed = opencascade::handle<Geom_RectangularTrimmedSurface>::DownCast(
    BRep_Tool::Surface(source_face, location));
  return spansFullPeriods(trimmed) &&
    trimmed->BasisSurface()->IsKind(STANDARD_TYPE(Geom_BSplineSurface));
}

/// Converts a trimmed surface that spans full periods of its basis.
/// Returns null for any other surface.
///
/// STEP import can place trim bounds about 1e-10 from a seam. Segmenting there
/// can leave a degenerate span that makes Open Cascade throw or crash.
/// Convert over the basis's native period to avoid segmenting at those bounds.
opencascade::handle<Geom_BSplineSurface> convertFullPeriodSurface(
  const TopoDS_Face& face,
  const opencascade::handle<Geom_RectangularTrimmedSurface>& trimmed)
{
  if(!spansFullPeriods(trimmed))
  {
    return {};
  }
  const auto basis = trimmed->BasisSurface();
  const bool uPeriodic = basis->IsUPeriodic(), vPeriodic = basis->IsVPeriodic();
  double u0, u1, v0, v1;
  trimmed->Bounds(u0, u1, v0, v1);

  // The wrapper does not reparameterize its basis, so a spline basis needs no conversion.
  if(basis->IsKind(STANDARD_TYPE(Geom_BSplineSurface)))
  {
    return opencascade::handle<Geom_BSplineSurface>::DownCast(basis->Copy());
  }
  if(uPeriodic && vPeriodic)
  {
    return GeomConvert::SurfaceToBSplineSurface(basis);
  }
  // Restrict the nonperiodic direction to the face, as Open Cascade does.
  double faceU0, faceU1, faceV0, faceV1;
  BRepTools::UVBounds(face, faceU0, faceU1, faceV0, faceV1);
  double first = uPeriodic ? std::max(v0, faceV0) : std::max(u0, faceU0);
  double last = uPeriodic ? std::min(v1, faceV1) : std::min(u1, faceU1);
  // A face with no extent in that direction keeps the trim's own bounds.
  if(last - first <= Precision::PConfusion())
  {
    first = uPeriodic ? v0 : u0;
    last = uPeriodic ? v1 : u1;
  }
  const opencascade::handle<Geom_Surface> strip =
    new Geom_RectangularTrimmedSurface(basis, first, last, !uPeriodic);
  return GeomConvert::SurfaceToBSplineSurface(strip);
}

// NewCurve2d supplies pcurves for the converted shape used by getTriangleMesh.
// These must match the converted 3D edge's parameterization.
// For circles, ellipses and lines on wrapped periodic faces, it first tries direct projection.
// For spline curves on spline surfaces, it reuses the source pcurve.
// Otherwise it uses Open Cascade's conversion.
//
// collectPcurves supplies trims for Axom's patches, which need only the pcurve's geometric image.
// For full-period spline trims, it uses the source pcurve. Otherwise it uses the converted pcurve.
// On analytic periodic surfaces and trimmed periodic splines, it checks that pcurve
// against the source edge tolerance.
// If that fails, it tries projecting the source edge onto the converted surface.
// For trims spanning multiple periods, it may retry the projection per C1 interval.
// If no projection passes the tolerance check, it keeps the selected pcurve.
// These projections use the source edge's parameterization, so they cannot replace
// the pcurves in the converted shape.

// Open Cascade can convert an analytic periodic surface to a closed, nonperiodic spline.
// Preserve its periodic basis so pcurve projection can cross the seam.
class PeriodicNurbsModification : public BRepTools_NurbsConvertModification
{
public:
  Standard_Boolean NewSurface(const TopoDS_Face& face,
                              opencascade::handle<Geom_Surface>& surface,
                              TopLoc_Location& location,
                              Standard_Real& tolerance,
                              Standard_Boolean& reverseWires,
                              Standard_Boolean& reverseFace) override
  {
    auto source = BRep_Tool::Surface(face, location);
    // A trimmed wrapper can hide the periodic basis even for a full-period face.
    const auto trimmed = opencascade::handle<Geom_RectangularTrimmedSurface>::DownCast(source);
    auto spline = convertFullPeriodSurface(face, trimmed);
    if(!spline.IsNull())
    {
      surface = spline;
      tolerance = BRep_Tool::Tolerance(face);
      reverseWires = reverseFace = false;
    }
    else
    {
      const bool changed = BRepTools_NurbsConvertModification::NewSurface(face,
                                                                          surface,
                                                                          location,
                                                                          tolerance,
                                                                          reverseWires,
                                                                          reverseFace);
      if(!changed)
      {
        return false;
      }
      spline = opencascade::handle<Geom_BSplineSurface>::DownCast(surface);
      if(spline.IsNull())
      {
        return changed;
      }
    }
    if(!trimmed.IsNull())
    {
      source = trimmed->BasisSurface();
    }
    if(lostPeriodicity(source, spline, true) || lostPeriodicity(source, spline, false))
    {
      // The face's UV bounds can fall outside its basis, which makes the restriction throw.
      // Open Cascade's own conversion still gives a usable surface.
      try
      {
        surface = restorePeriodicity(face, source, spline, !trimmed.IsNull());
        m_periodicFaces.Add(face);
      }
      catch(const Standard_Failure&)
      {
        surface = spline;
        SLIC_WARNING_ROOT(
          "Could not preserve a periodic STEP surface; using Open Cascade's default conversion.");
      }
    }
    return true;
  }

  Standard_Boolean NewCurve2d(const TopoDS_Edge& edge,
                              const TopoDS_Face& face,
                              const TopoDS_Edge& newEdge,
                              const TopoDS_Face& newFace,
                              opencascade::handle<Geom2d_Curve>& curve,
                              Standard_Real& tolerance) override
  {
    double first, last;
    const auto source = BRep_Tool::Surface(face);
    const auto curve3d = BRep_Tool::Curve(edge, first, last);
    // Try direct projection for circles, ellipses and lines on wrapped periodic surfaces.
    // Open Cascade's seeded polar-surface approximation is expensive for these curves.
    if(m_periodicFaces.Contains(face) &&
       source->IsKind(STANDARD_TYPE(Geom_RectangularTrimmedSurface)) && !curve3d.IsNull() &&
       (curve3d->IsKind(STANDARD_TYPE(Geom_Circle)) ||
        curve3d->IsKind(STANDARD_TYPE(Geom_Ellipse)) || curve3d->IsKind(STANDARD_TYPE(Geom_Line))))
    {
      const double sourceTolerance = pcurveTolerance(edge, face);
      const auto projected = projectAnalyticPcurve(edge, face, newEdge, newFace, sourceTolerance);
      if(!projected.IsNull())
      {
        curve = projected;
        tolerance = sourceTolerance;
        return true;
      }
    }
    // Open Cascade leaves spline surfaces and 3D spline curves unchanged.
    // Reuse their pcurves to avoid projection errors at seams.
    if(source->IsKind(STANDARD_TYPE(Geom_BSplineSurface)) && !curve3d.IsNull() &&
       curve3d->IsKind(STANDARD_TYPE(Geom_BSplineCurve)))
    {
      const auto original = BRep_Tool::CurveOnSurface(edge, face, first, last);
      if(!original.IsNull())
      {
        curve = trimPcurve(original, first, last);
        tolerance = BRep_Tool::Tolerance(edge);
        return true;
      }
    }
    return BRepTools_NurbsConvertModification::NewCurve2d(edge, face, newEdge, newFace, curve, tolerance);
  }

private:
  // Wrapped surfaces must retain the converted parameterization. Unwrapped
  // analytic surfaces can be converted from a basis trimmed only in nonperiodic directions.
  static opencascade::handle<Geom_BSplineSurface> restorePeriodicity(
    const TopoDS_Face& face,
    const opencascade::handle<Geom_Surface>& source,
    const opencascade::handle<Geom_BSplineSurface>& spline,
    bool wrapped)
  {
    if(wrapped)
    {
      // Keep the converted surface's parameterization when restoring periodicity.
      const auto periodic = opencascade::handle<Geom_BSplineSurface>::DownCast(spline->Copy());
      if(lostPeriodicity(source, periodic, true))
      {
        periodic->SetUPeriodic();
      }
      if(lostPeriodicity(source, periodic, false))
      {
        periodic->SetVPeriodic();
      }
      return periodic;
    }
    else
    {
      double u0, u1, v0, v1;
      BRepTools::UVBounds(face, u0, u1, v0, v1);
      opencascade::handle<Geom_Surface> basis = source;
      if(source->IsUPeriodic() && !source->IsVPeriodic())
      {
        basis = new Geom_RectangularTrimmedSurface(source, v0, v1, false);
      }
      if(source->IsVPeriodic() && !source->IsUPeriodic())
      {
        basis = new Geom_RectangularTrimmedSurface(source, u0, u1, true);
      }
      return GeomConvert::SurfaceToBSplineSurface(basis);
    }
  }

  static opencascade::handle<Geom2d_BSplineCurve> projectAnalyticPcurve(const TopoDS_Edge& edge,
                                                                        const TopoDS_Face& face,
                                                                        const TopoDS_Edge& newEdge,
                                                                        const TopoDS_Face& newFace,
                                                                        double sourceTolerance)
  {
    try
    {
      const auto convertedSurface =
        opencascade::handle<Geom_BSplineSurface>::DownCast(BRep_Tool::Surface(newFace));
      const EdgeCurve convertedCurve(newEdge);
      double pf, pl;
      const auto seed = BRep_Tool::CurveOnSurface(edge, face, pf, pl);
      if(!convertedSurface.IsNull() && !convertedCurve.curve.IsNull() && !seed.IsNull())
      {
        const PeriodicPcurveProjector projector(convertedCurve, convertedSurface, sourceTolerance);
        const auto projected = projector.project(seed->Value(pf));
        // A projection that crosses multiple periods needs Open Cascade's guided conversion.
        if(!projected.IsNull() && !spansMultiplePeriods(convertedSurface, pcurveBounds(projected)))
        {
          return projected;
        }
      }
    }
    catch(const Standard_Failure&)
    {
      // The caller falls back to Open Cascade's conversion.
    }
    return {};
  }

  TopTools_MapOfShape m_periodicFaces;
};

class PeriodicNurbsConverter : public BRepBuilderAPI_NurbsConvert
{
public:
  explicit PeriodicNurbsConverter(const TopoDS_Shape& shape)
  {
    myModification = new PeriodicNurbsModification;
    Perform(shape);
  }
};

/// Own both conversion histories so source faces and edge occurrences remain traceable.
/// The copy keeps Open Cascade's conversion from modifying the source geometry.
class NurbsConversion
{
public:
  explicit NurbsConversion(const TopoDS_Shape& source)
    : m_copy(source, true, false)
    , m_converter(m_copy.Shape())
  { }

  const TopoDS_Shape& shape() { return m_converter.Shape(); }

  TopoDS_Shape convertedShape(const TopoDS_Shape& source) const
  {
    return m_converter.ModifiedShape(m_copy.ModifiedShape(source));
  }

private:
  BRepBuilderAPI_Copy m_copy;
  PeriodicNurbsConverter m_converter;
};

/// Metadata for one source face. Faces that could not be converted keep the defaults.
struct PatchData
{
  bool converted {false};
  bool wasOriginallyPeriodic_u {false};
  bool wasOriginallyPeriodic_v {false};
  axom::Array<bool> trimmingCurves_originallyPeriodic;
  axom::Array<int> trimmingCurves_wireIds;
};

/// One oriented edge occurrence, restricted and repaired on the converted surface.
/// Seam edges can contribute two occurrences with distinct pcurves.
struct PreparedPcurve
{
  opencascade::handle<Geom2d_BSplineCurve> curve;
  int wireIndex;
  int edgeIndex;
  bool reversed;
  bool originallyPeriodic;

  /// Endpoints in wire traversal order.
  gp_Pnt2d start() const
  {
    return curve->Value(reversed ? curve->LastParameter() : curve->FirstParameter());
  }
  gp_Pnt2d end() const
  {
    return curve->Value(reversed ? curve->FirstParameter() : curve->LastParameter());
  }
};

/// Whether pcurves on \a surface need checking against their source edges.
/// Open Cascade reparameterizes analytic periodic surfaces and rebuilds their pcurves.
/// Source spline surfaces keep their parameterization and pcurves.
bool needsPcurveRepair(const opencascade::handle<Geom_BSplineSurface>& surface,
                       const TopoDS_Face& source_face)
{
  TopLoc_Location sourceLocation;
  return (surface->IsUPeriodic() || surface->IsVPeriodic()) &&
    !BRep_Tool::Surface(source_face, sourceLocation)->IsKind(STANDARD_TYPE(Geom_BSplineSurface));
}

/// Collects a face's trimming pcurves on its converted \a surface.
/// When \a repair is true, tries to replace pcurves that exceed the source edge tolerance.
axom::Array<PreparedPcurve> collectPcurves(int patchIndex,
                                           TopoDS_Face source_face,
                                           TopoDS_Face face,
                                           const opencascade::handle<Geom_BSplineSurface>& surface,
                                           const NurbsConversion& conversion,
                                           bool repair)
{
  source_face.Orientation(TopAbs_FORWARD);
  face.Orientation(TopAbs_FORWARD);
  const bool useSourcePcurves = isFullPeriodSplineTrim(source_face);
  axom::Array<PreparedPcurve> curves;
  int wireIndex = 0;
  for(TopExp_Explorer wireExp(source_face, TopAbs_WIRE); wireExp.More(); wireExp.Next(), ++wireIndex)
  {
    const auto& wire = TopoDS::Wire(wireExp.Current());
    int expected_edges = 0;
    for(TopExp_Explorer edgeExp(wire, TopAbs_EDGE); edgeExp.More(); edgeExp.Next())
    {
      ++expected_edges;
    }

    // A converted wire's UV chart can hide a seam occurrence from WireExplorer.
    // Traverse the source wire to retain both occurrences.
    int edgeIndex = 0;
    BRepTools_WireExplorer edgeExp(wire, source_face);
    for(; edgeExp.More(); edgeExp.Next(), ++edgeIndex)
    {
      const auto& source_edge = edgeExp.Current();
      auto edge = TopoDS::Edge(conversion.convertedShape(source_edge));
      edge.Orientation(source_edge.Orientation());
      const bool reversed = edge.Orientation() == TopAbs_REVERSED;
      double first, last;
      // Reuse source pcurves on full-period spline trims. Open Cascade's fitted pcurves
      // can leave the UV domain. The repair below still checks against the source edge.
      const auto pcurve = useSourcePcurves
        ? BRep_Tool::CurveOnSurface(source_edge, source_face, first, last)
        : BRep_Tool::CurveOnSurface(edge, face, first, last);
      if(pcurve.IsNull())
      {
        SLIC_WARNING_ROOT(axom::fmt::format(
          "[Patch {} Wire {} Edge {}] Missing pcurve; the exported boundary is incomplete.",
          patchIndex,
          wireIndex,
          edgeIndex));
        continue;
      }

      // Trim to the edge's interval without shifting periodic parameters.
      auto spline = trimPcurve(pcurve, first, last);
      if(repair)
      {
        spline = refinePeriodicPcurve(spline, surface, source_edge, source_face);
      }
      curves.push_back({spline, wireIndex, edgeIndex, reversed, pcurve->IsPeriodic()});
    }
    SLIC_WARNING_ROOT_IF(
      edgeIndex != expected_edges,
      axom::fmt::format("[Patch {} Wire {}] Source traversal visited {} of {} "
                        "edge occurrences; the exported boundary may be incomplete.",
                        patchIndex,
                        wireIndex,
                        edgeIndex,
                        expected_edges));
  }
  return curves;
}

/// Shifts each pcurve by whole periods to meet the previous edge in its wire.
/// Repaired pcurves can lie in different periods.
void unwrapLoops(axom::ArrayView<const PreparedPcurve> curves,
                 const opencascade::handle<Geom_BSplineSurface>& surface)
{
  for(int i = 1; i < curves.size(); ++i)
  {
    if(curves[i].wireIndex == curves[i - 1].wireIndex)
    {
      curves[i].curve->Translate(periodShift(curves[i].start(), curves[i - 1].end(), surface));
    }
  }
}

/// Reverse the traversal of each wire without changing the order of the wires.
void reverseWireTraversal(axom::ArrayView<PreparedPcurve> curves)
{
  for(axom::IndexType first = 0; first < curves.size();)
  {
    auto last = first + 1;
    while(last < curves.size() && curves[last].wireIndex == curves[first].wireIndex)
    {
      ++last;
    }
    std::reverse(curves.begin() + first, curves.begin() + last);
    first = last;
  }
}

BBox2D surfaceBounds(const opencascade::handle<Geom_BSplineSurface>& surface)
{
  PointType lo, hi;
  surface->Bounds(lo[0], hi[0], lo[1], hi[1]);
  return BBox2D(lo, hi);
}

BBox2D parameterBounds(const NPatch& patch)
{
  return BBox2D(PointType {patch.getMinKnot_u(), patch.getMinKnot_v()},
                PointType {patch.getMaxKnot_u(), patch.getMaxKnot_v()});
}

/// Chooses u/v bounds that enclose the trims, keeping the native period if it fits.
/// Otherwise, centers a period on the trims or expands the bounds to span them.
/// Nonperiodic directions keep their native bounds.
BBox2D chooseWindow(const opencascade::handle<Geom_BSplineSurface>& surface,
                    axom::ArrayView<const PreparedPcurve> curves,
                    int patchIndex)
{
  const auto bounds = surfaceBounds(surface);
  if(!surface->IsUPeriodic() && !surface->IsVPeriodic())
  {
    return bounds;
  }
  BBox2D trimBounds;
  for(const auto& c : curves)
  {
    trimBounds.addBox(pcurveBounds(c.curve));
  }
  if(!trimBounds.isValid())
  {
    return bounds;
  }
  const auto& trimMin = trimBounds.getMin();
  const auto& trimMax = trimBounds.getMax();
  auto lo = bounds.getMin(), hi = bounds.getMax();
  for(int dim = 0; dim < CurveDim; ++dim)
  {
    if(!(dim == 0 ? surface->IsUPeriodic() : surface->IsVPeriodic()))
    {
      continue;
    }
    const double period = dim == 0 ? surface->UPeriod() : surface->VPeriod();
    if(!std::isfinite(trimMin[dim]) || !std::isfinite(trimMax[dim]))
    {
      SLIC_WARNING_ROOT(
        axom::fmt::format("[Patch {}] Trims have nonfinite bounds; "
                          "keeping the native domain. Trims may extend outside the patch.",
                          patchIndex));
      continue;
    }
    if(trimMax[dim] - trimMin[dim] > period + UVTolerance)
    {
      lo[dim] = trimMin[dim];
      hi[dim] = trimMax[dim];
      continue;
    }
    if(trimMin[dim] < lo[dim] - UVTolerance || trimMax[dim] > hi[dim] + UVTolerance)
    {
      lo[dim] = (trimMin[dim] + trimMax[dim] - period) * .5;
    }
    hi[dim] = lo[dim] + period;
  }
  return BBox2D(lo, hi);
}

// Number of native periods needed to cover an unwrapped chart.
int periodCopies(double span, double period, int poles, int knots)
{
  const double copies = std::max(1., std::ceil((span - Precision::PConfusion()) / period));
  if(copies > std::numeric_limits<int>::max() / std::max(poles, knots))
  {
    throw Standard_ConstructionError("Periodic STEP domain is too large to expand");
  }
  return static_cast<int>(copies);
}

/// Open Cascade stores distinct knots separately from their multiplicities.
struct SplineKnots
{
  TColStd_Array1OfReal values;
  TColStd_Array1OfInteger multiplicities;
};

SplineKnots repeatKnots(const TColStd_Array1OfReal& knots,
                        const TColStd_Array1OfInteger& mults,
                        int copies)
{
  const int size = knots.Length() - 1;
  const double period = knots.Last() - knots.First();
  TColStd_Array1OfReal repeated(1, copies * size + 1);
  TColStd_Array1OfInteger multiplicities(1, repeated.Length());
  for(int n = 0; n < copies; ++n)
  {
    for(int i = 1; i <= size; ++i)
    {
      repeated(n * size + i) = knots(i) + n * period;
      multiplicities(n * size + i) = mults(i);
    }
  }
  repeated.ChangeLast() = knots.Last() + (copies - 1) * period;
  multiplicities.ChangeLast() = mults.Last();
  return {repeated, multiplicities};
}

// Segment accepts at most one period. Repeat the poles, weights and knots
// so it can clamp the full trim domain without changing the parameterization.
opencascade::handle<Geom_BSplineSurface> repeatPeriods(
  const opencascade::handle<Geom_BSplineSurface>& surface,
  const BBox2D& bounds)
{
  const auto span = bounds.range();
  const int nu = surface->IsUPeriodic()
    ? periodCopies(span[0], surface->UPeriod(), surface->NbUPoles(), surface->NbUKnots())
    : 1;
  const int nv = surface->IsVPeriodic()
    ? periodCopies(span[1], surface->VPeriod(), surface->NbVPoles(), surface->NbVKnots())
    : 1;
  if(nu == 1 && nv == 1)
  {
    return opencascade::handle<Geom_BSplineSurface>::DownCast(surface->Copy());
  }

  const auto [uknots, umults] = repeatKnots(surface->UKnots(), surface->UMultiplicities(), nu);
  const auto [vknots, vmults] = repeatKnots(surface->VKnots(), surface->VMultiplicities(), nv);
  TColgp_Array2OfPnt poles(1, nu * surface->NbUPoles(), 1, nv * surface->NbVPoles());
  TColStd_Array2OfReal weights(1, poles.ColLength(), 1, poles.RowLength());
  for(int i = 1; i <= poles.ColLength(); ++i)
  {
    for(int j = 1; j <= poles.RowLength(); ++j)
    {
      const int u = (i - 1) % surface->NbUPoles() + 1;
      const int v = (j - 1) % surface->NbVPoles() + 1;
      poles(i, j) = surface->Pole(u, v);
      weights(i, j) = surface->Weight(u, v);
    }
  }
  return new Geom_BSplineSurface(poles,
                                 weights,
                                 uknots,
                                 vknots,
                                 umults,
                                 vmults,
                                 surface->UDegree(),
                                 surface->VDegree(),
                                 surface->IsUPeriodic(),
                                 surface->IsVPeriodic());
}

/// Cuts a periodic direction of \a surface open at \a start, taken modulo the period.
/// The direction becomes nonperiodic and spans one period. Its end knots are not yet clamped.
void openPeriodicDirection(const opencascade::handle<Geom_BSplineSurface>& surface,
                           bool uDirection,
                           double start)
{
  const double first = uDirection ? surface->UKnot(1) : surface->VKnot(1);
  const double period = uDirection ? surface->UPeriod() : surface->VPeriod();
  const double origin = start - std::floor((start - first) / period) * period;
  // A start within tolerance of a knot reuses that knot.
  if(uDirection)
  {
    surface->InsertUKnot(origin, 1, Precision::PConfusion(), false);
  }
  else
  {
    surface->InsertVKnot(origin, 1, Precision::PConfusion(), false);
  }
  const int numKnots = uDirection ? surface->NbUKnots() : surface->NbVKnots();
  int index = 1;
  for(int k = 2; k <= numKnots; ++k)
  {
    const auto distance = [&](int i) {
      return std::abs((uDirection ? surface->UKnot(i) : surface->VKnot(i)) - origin);
    };
    if(distance(k) < distance(index))
    {
      index = k;
    }
  }
  // The last knot is the first one, a period later.
  index = index == numKnots ? 1 : index;
  if(uDirection)
  {
    surface->SetUOrigin(index);
    surface->SetUNotPeriodic();
  }
  else
  {
    surface->SetVOrigin(index);
    surface->SetVNotPeriodic();
  }
}

/// Returns a clamped (nonperiodic) copy of a periodic \a surface restricted to \a bounds.
/// Its knots use the same UV coordinates as the trims.
opencascade::handle<Geom_BSplineSurface> clampToBounds(
  const opencascade::handle<Geom_BSplineSurface>& surface,
  const BBox2D& bounds)
{
  const auto& lo = bounds.getMin();
  const auto& hi = bounds.getMax();
  const auto clamped = repeatPeriods(surface, bounds);
  // Geom_BSplineSurface::Segment can also open a periodic surface, but for some knot
  // layouts it reads past its pole array and returns poles that change from run to run.
  if(clamped->IsUPeriodic())
  {
    openPeriodicDirection(clamped, true, lo[0]);
  }
  if(clamped->IsVPeriodic())
  {
    openPeriodicDirection(clamped, false, lo[1]);
  }

  // Opening keeps the native knot values, which can sit whole periods from the requested
  // domain. Shift the knots so they use the same UV coordinates as the trims.
  const auto shift = lo - surfaceBounds(clamped).getMin();
  TColStd_Array1OfReal uknots(1, clamped->NbUKnots());
  TColStd_Array1OfReal vknots(1, clamped->NbVKnots());
  clamped->UKnots(uknots);
  clamped->VKnots(vknots);
  for(int i = 1; i <= uknots.Length(); ++i)
  {
    uknots(i) += shift[0];
  }
  for(int i = 1; i <= vknots.Length(); ++i)
  {
    vknots(i) += shift[1];
  }
  clamped->SetUKnots(uknots);
  clamped->SetVKnots(vknots);

  // Segmenting the opened surface clamps its end knots. A window that spans
  // several periods can also end partway through the last one.
  const auto opened = surfaceBounds(clamped).getMax();
  clamped->Segment(lo[0], std::min(hi[0], opened[0]), lo[1], std::min(hi[1], opened[1]));
  return clamped;
}

/// True when the knots of \a surface end with full multiplicity in both directions.
/// Axom's NURBSPatch requires this; Open Cascade does not.
bool hasClampedKnots(const opencascade::handle<Geom_BSplineSurface>& surface)
{
  return surface->UMultiplicity(1) == surface->UDegree() + 1 &&
    surface->UMultiplicity(surface->NbUKnots()) == surface->UDegree() + 1 &&
    surface->VMultiplicity(1) == surface->VDegree() + 1 &&
    surface->VMultiplicity(surface->NbVKnots()) == surface->VDegree() + 1;
}

/// Clamps a periodic \a surface to \a bounds and retries with
/// its native domain on failure. Clamps a nonperiodic surface to its own domain
/// when its end knots lack full multiplicity, and otherwise returns it unchanged.
opencascade::handle<Geom_BSplineSurface> clampToWindow(
  const opencascade::handle<Geom_BSplineSurface>& surface,
  const BBox2D& bounds,
  int patchIndex)
{
  if(!surface->IsUPeriodic() && !surface->IsVPeriodic())
  {
    if(hasClampedKnots(surface))
    {
      return surface;
    }
    const auto clamped = opencascade::handle<Geom_BSplineSurface>::DownCast(surface->Copy());
    const auto& lo = bounds.getMin();
    const auto& hi = bounds.getMax();
    clamped->Segment(lo[0], hi[0], lo[1], hi[1]);
    return clamped;
  }
  try
  {
    return clampToBounds(surface, bounds);
  }
  catch(const Standard_Failure&)
  {
    SLIC_WARNING_ROOT(
      axom::fmt::format("[Patch {}] Could not clamp the periodic surface to the requested bounds; "
                        "retrying its native domain. Trims may extend outside the patch.",
                        patchIndex));
    return clampToBounds(surface, surfaceBounds(surface));
  }
}

// Largest overshoot of the trims, as a fraction of the patch's range, that extendToTrims repairs.
constexpr double MaxExtensionFraction = 1e-3;

/// Returns a copy of the clamped, nonperiodic \a surface whose domain is \a domain,
/// which contains the surface's own. The copy agrees with \a surface on its domain.
/// Beyond an end, it continues the polynomial of the end span.
opencascade::handle<Geom_BSplineSurface> extendDomain(
  const opencascade::handle<Geom_BSplineSurface>& surface,
  const BBox2D& domain)
{
  const int numPoles[2] = {surface->NbUPoles(), surface->NbVPoles()};
  const int degree[2] = {surface->UDegree(), surface->VDegree()};
  // Work in homogeneous coordinates so rational surfaces extend exactly too.
  using Homogeneous = std::array<double, 4>;
  axom::Array<Homogeneous, 2> poles(numPoles[0], numPoles[1]);
  for(int i = 0; i < numPoles[0]; ++i)
  {
    for(int j = 0; j < numPoles[1]; ++j)
    {
      const auto pole = surface->Pole(i + 1, j + 1);
      const double w = surface->Weight(i + 1, j + 1);
      poles(i, j) = {w * pole.X(), w * pole.Y(), w * pole.Z(), w};
    }
  }
  axom::Array<double> flatKnots[2] = {copyKnotSequence(surface->UKnotSequence()),
                                      copyKnotSequence(surface->VKnotSequence())};

  for(int dim = 0; dim < 2; ++dim)
  {
    const int p = degree[dim], n = numPoles[dim];
    auto& knots = flatKnots[dim];
    for(bool atEnd : {false, true})
    {
      const double oldKnot = atEnd ? knots[n + p] : knots[0];
      const double newKnot = atEnd ? domain.getMax()[dim] : domain.getMin()[dim];
      if(atEnd ? newKnot <= oldKnot : newKnot >= oldKnot)
      {
        continue;
      }
      // Each pole is the blossom of the end span at p consecutive knots. Replace the end knot
      // by the new one, one argument at a time. Only the p poles nearest the end change.
      for(int line = 0; line < numPoles[1 - dim]; ++line)
      {
        const auto pole = [&](int k) -> Homogeneous& {
          const int index = atEnd ? n - 1 - k : k;
          return dim == 0 ? poles(index, line) : poles(line, index);
        };
        for(int round = 0; round < p; ++round)
        {
          for(int k = 0; k < p - round; ++k)
          {
            const double otherKnot = atEnd ? knots[n - 1 - k] : knots[p + k + 1];
            const double t = (newKnot - oldKnot) / (otherKnot - oldKnot);
            for(int c = 0; c < 4; ++c)
            {
              pole(k)[c] = (1. - t) * pole(k)[c] + t * pole(k + 1)[c];
            }
          }
        }
      }
      for(int k = 0; k <= p; ++k)
      {
        knots[atEnd ? n + p - k : k] = newKnot;
      }
    }
  }

  TColgp_Array2OfPnt newPoles(1, numPoles[0], 1, numPoles[1]);
  TColStd_Array2OfReal newWeights(1, numPoles[0], 1, numPoles[1]);
  for(int i = 0; i < numPoles[0]; ++i)
  {
    for(int j = 0; j < numPoles[1]; ++j)
    {
      const auto& h = poles(i, j);
      // Even a small extension can make a rational control weight nonpositive.
      const double w = h[3];
      if(!std::isfinite(w) || w <= gp::Resolution())
      {
        throw Standard_ConstructionError("Invalid weight after STEP surface extension");
      }
      const gp_Pnt pole(h[0] / w, h[1] / w, h[2] / w);
      if(!std::isfinite(pole.X()) || !std::isfinite(pole.Y()) || !std::isfinite(pole.Z()))
      {
        throw Standard_ConstructionError("Nonfinite pole after STEP surface extension");
      }
      newPoles(i + 1, j + 1) = pole;
      newWeights(i + 1, j + 1) = w;
    }
  }
  TColStd_Array1OfReal uknots = surface->UKnots(), vknots = surface->VKnots();
  uknots.ChangeFirst() = flatKnots[0].front();
  uknots.ChangeLast() = flatKnots[0].back();
  vknots.ChangeFirst() = flatKnots[1].front();
  vknots.ChangeLast() = flatKnots[1].back();
  return new Geom_BSplineSurface(newPoles,
                                 newWeights,
                                 uknots,
                                 vknots,
                                 surface->UMultiplicities(),
                                 surface->VMultiplicities(),
                                 degree[0],
                                 degree[1]);
}

/// Grows the clamped \a surface to enclose trims that overshoot its domain slightly.
/// Some STEP faces reach past their surface by about 1e-4 of its range.
/// Larger overshoots are left alone, for validation to report.
opencascade::handle<Geom_BSplineSurface> extendToTrims(
  const opencascade::handle<Geom_BSplineSurface>& surface,
  axom::ArrayView<const PreparedPcurve> curves)
{
  const auto bounds = surfaceBounds(surface);
  // Control points bound their curve, so this cheap test settles most patches.
  BBox2D controlBounds;
  for(const auto& c : curves)
  {
    controlBounds.addBox(pcurveControlBounds(c.curve));
  }
  auto tolerantBounds = bounds;
  tolerantBounds.expand(UVTolerance);
  if(!controlBounds.isValid() || tolerantBounds.contains(controlBounds))
  {
    return surface;
  }
  // Sample the trims as validateTrims does, so the two agree on what lies outside.
  BBox2D trimBounds;
  for(const auto& c : curves)
  {
    for(double t : pcurveSamples(c.curve))
    {
      const auto uv = c.curve->Value(t);
      trimBounds.addPoint(PointType {uv.X(), uv.Y()});
    }
  }
  auto lo = bounds.getMin(), hi = bounds.getMax();
  bool extend = false;
  for(int dim = 0; dim < CurveDim; ++dim)
  {
    const double limit = MaxExtensionFraction * (hi[dim] - lo[dim]);
    const double below = lo[dim] - trimBounds.getMin()[dim];
    const double above = trimBounds.getMax()[dim] - hi[dim];
    if(below > UVTolerance && below <= limit)
    {
      lo[dim] -= below;
      extend = true;
    }
    if(above > UVTolerance && above <= limit)
    {
      hi[dim] += above;
      extend = true;
    }
  }
  return extend ? extendDomain(surface, BBox2D(lo, hi)) : surface;
}

/// Converts a non-periodic Open Cascade surface to an axom::primal::NURBSPatch
NPatch toAxomPatch(const opencascade::handle<Geom_BSplineSurface>& surface)
{
  SLIC_ERROR_IF(surface->IsUPeriodic() || surface->IsVPeriodic(),
                "Axom's NURBSPatch only supports non-periodic patches");

  const int nu = surface->NbUPoles(), nv = surface->NbVPoles();
  axom::Array<PointType3D, 2> points(axom::ArrayOptions::Uninitialized {}, nu, nv);
  for(int i = 0; i < nu; ++i)
  {
    for(int j = 0; j < nv; ++j)
    {
      const auto& pole = surface->Pole(i + 1, j + 1);
      points(i, j) = PointType3D {pole.X(), pole.Y(), pole.Z()};
    }
  }

  const auto uknots = copyKnotSequence(surface->UKnotSequence());
  const auto vknots = copyKnotSequence(surface->VKnotSequence());
  if(!surface->IsURational() && !surface->IsVRational())
  {
    return NPatch(points, uknots, vknots);
  }

  axom::Array<double, 2> weights(axom::ArrayOptions::Uninitialized {}, nu, nv);
  for(int i = 0; i < nu; ++i)
  {
    for(int j = 0; j < nv; ++j)
    {
      weights(i, j) = surface->Weight(i + 1, j + 1);
    }
  }
  return NPatch(points, weights, uknots, vknots);
}

/// Sum of squared distances between \a surface and \a other on a uniform
/// \a numSamples x \a numSamples grid over the domain of \a surface.
double sampledSquaredDistance(const opencascade::handle<Geom_BSplineSurface>& surface,
                              const opencascade::handle<Geom_BSplineSurface>& other,
                              int numSamples)
{
  double u0, u1, v0, v1;
  surface->Bounds(u0, u1, v0, v1);
  axom::Array<double> us(numSamples), vs(numSamples);
  axom::numerics::linspace(u0, u1, us.data(), numSamples);
  axom::numerics::linspace(v0, v1, vs.data(), numSamples);

  double sum = 0.;
  for(double u : us)
  {
    for(double v : vs)
    {
      sum += surface->Value(u, v).SquareDistance(other->Value(u, v));
    }
  }
  return sum;
}

/// Converts a non-periodic Open Cascade pcurve to an axom::primal::NURBSCurve
NCurve toAxomCurve(const opencascade::handle<Geom2d_BSplineCurve>& curve)
{
  SLIC_ERROR_IF(curve->IsPeriodic(), "Axom's NURBSCurve only supports non-periodic curves");

  axom::Array<PointType> points(axom::ArrayOptions::Uninitialized {}, curve->NbPoles());
  for(int i = 0; i < curve->NbPoles(); ++i)
  {
    const auto& pole = curve->Pole(i + 1);
    points[i] = PointType {pole.X(), pole.Y()};
  }

  const auto knots = copyKnotSequence(curve->KnotSequence());
  if(!curve->IsRational())
  {
    return NCurve(points, knots);
  }

  axom::Array<double> weights(axom::ArrayOptions::Uninitialized {}, curve->NbPoles());
  for(int i = 0; i < curve->NbPoles(); ++i)
  {
    weights[i] = curve->Weight(i + 1);
  }
  return NCurve(points, weights, knots);
}

}  // namespace

/**
 * Class to read in a STEP file representing trimmed NURBS meshes using Open Cascade
 * and convert the patches and trimming curves to Axom's NURBSPatch and NURBSCurve primitives.
 *
 * Implementation note: Since Axom's primitives do not support periodic knots,
 * we must convert the Open Cascade analogues to an open/clamped representation, when necessary.
 */
class StepFileProcessor
{
private:
  /// Add the prepared trims in the converted surface's UV chart.
  void addTrimmingCurves(int patchIndex,
                         NPatch& patch,
                         PatchData& patchData,
                         axom::ArrayView<const PreparedPcurve> curves)
  {
    SLIC_INFO_ROOT_IF(m_verbose,
                      axom::fmt::format("[Patch {}]: BBox in parametric space: {}",
                                        patchIndex,
                                        parameterBounds(patch)));
    for(const auto& prepared : curves)
    {
      auto curve = toAxomCurve(prepared.curve);
      SLIC_ASSERT(curve.isValidNURBS());
      SLIC_ASSERT(curve.getDegree() == prepared.curve->Degree());
      if(prepared.reversed)
      {
        curve.reverseOrientation();
      }
      patch.addTrimmingCurve(curve);
      patchData.trimmingCurves_originallyPeriodic.push_back(prepared.originallyPeriodic);
      patchData.trimmingCurves_wireIds.push_back(prepared.wireIndex);
      SLIC_INFO_ROOT_IF(m_verbose,
                        axom::fmt::format("[Patch {} Wire {} Edge {}] Added curve: {}",
                                          patchIndex,
                                          prepared.wireIndex,
                                          prepared.edgeIndex,
                                          curve));
    }
  }

  /// Check the exported trims of one patch in UV space.
  static void validateTrims(int patchIndex, const NPatch& patch, axom::ArrayView<const int> wireIds)
  {
    auto bounds = parameterBounds(patch);
    bounds.expand(UVTolerance);

    // A control point outside the domain doesn't necessarily put the curve outside it.
    // Sample the curve itself to avoid false positives.
    auto isInside = [&](const NCurve& curve) {
      const auto samples =
        sampleParameters(curve.getMinKnot(), curve.getMaxKnot(), curve.getKnots().getArray());
      return std::all_of(samples.begin(), samples.end(), [&](double t) {
        return bounds.contains(curve.evaluate(t));
      });
    };

    const auto& curves = patch.getTrimmingCurves();
    bool outside = false;
    // Extraction appends each wire's trimming curves contiguously.
    // Close each group separately so holes are not joined to the outer boundary.
    for(int wireBegin = 0, wireEnd = 0; wireBegin < curves.size(); wireBegin = wireEnd)
    {
      while(wireEnd < curves.size() && wireIds[wireEnd] == wireIds[wireBegin])
      {
        ++wireEnd;
      }

      double maxSquaredGap = 0.;
      for(int i = wireBegin; i < wireEnd; ++i)
      {
        const auto& curve = curves[i];
        const auto& next = curves[i + 1 == wireEnd ? wireBegin : i + 1];
        outside = outside || !isInside(curve);
        maxSquaredGap = std::max(maxSquaredGap,
                                 axom::primal::squared_distance(curve.evaluate(curve.getMaxKnot()),
                                                                next.evaluate(next.getMinKnot())));
      }
      SLIC_WARNING_ROOT_IF(
        maxSquaredGap > UVTolerance * UVTolerance,
        axom::fmt::format("[Patch {} Wire {}] Exported trimming wire has a UV endpoint gap of {}.",
                          patchIndex,
                          wireIds[wireBegin],
                          std::sqrt(maxSquaredGap)));
    }
    SLIC_WARNING_ROOT_IF(
      outside,
      axom::fmt::format("[Patch {}] Sampled trimming curves leave the exported UV domain.",
                        patchIndex));
  }

public:
  StepFileProcessor(const std::string& filename, bool verbose = false) : m_verbose(verbose)
  {
    m_shape = loadStepFile(filename);
  }

  bool isLoaded() const { return !m_shape.IsNull(); }

  const TopoDS_Shape& getShape() const { return m_shape; }

  int numPatchesInFile() const
  {
    int count = 0;
    for(TopExp_Explorer ex(m_shape, TopAbs_FACE); ex.More(); ex.Next())
    {
      ++count;
    }
    return count;
  }

  /// Converts each source face and its trims to a NURBSPatch.
  /// When \a validate is true, also checks the exported trims in UV space.
  void extractPatches(NPatchArray& patches, bool validate)
  {
    patches.resize(m_source_faces.size());
    m_patchData.resize(m_source_faces.size());

    for(int patchIndex = 0; patchIndex < m_source_faces.size(); ++patchIndex)
    {
      SLIC_DEBUG_ROOT_IF(m_verbose, "*** Processing patch " << patchIndex);
      const auto& source_face = m_source_faces[patchIndex];
      const auto face = TopoDS::Face(m_conversion->convertedShape(source_face));

      const opencascade::handle<Geom_Surface> surface = BRep_Tool::Surface(face);
      const auto splineSurface = opencascade::handle<Geom_BSplineSurface>::DownCast(surface);
      if(splineSurface.IsNull())
      {
        const std::string surfaceType = surface->DynamicType()->Name();
        SLIC_WARNING_ROOT(fmt::format("Skipping patch {} with non-BSpline surface type: '{}'",
                                      patchIndex,
                                      surfaceType));
        continue;
      }

      // Keep the surface periodic while collecting trims so they can cross its seams.
      // Then clamp it to bounds that enclose the trims. Axom's patches cannot be periodic.
      axom::Array<PreparedPcurve> curves;
      opencascade::handle<Geom_BSplineSurface> clamped;
      try
      {
        const bool repair = needsPcurveRepair(splineSurface, source_face);
        curves = collectPcurves(patchIndex, source_face, face, splineSurface, *m_conversion, repair);
        if(repair)
        {
          unwrapLoops(curves.view(), splineSurface);
        }
        const auto window = chooseWindow(splineSurface, curves.view(), patchIndex);
        clamped = clampToWindow(splineSurface, window, patchIndex);
      }
      catch(const Standard_Failure& failure)
      {
        SLIC_WARNING_ROOT(
          axom::fmt::format("Skipping patch {}: could not convert its surface or trims ({})",
                            patchIndex,
                            failure.GetMessageString()));
        continue;
      }

      // Extension is optional. Keep the clamped surface and its trims if it fails.
      try
      {
        clamped = extendToTrims(clamped, curves.view());
      }
      catch(const Standard_Failure& failure)
      {
        SLIC_WARNING_ROOT(
          axom::fmt::format("[Patch {}] Could not extend the surface to its trims ({}). "
                            "Keeping the clamped surface.",
                            patchIndex,
                            failure.GetMessageString()));
      }

      auto& patch = patches[patchIndex];
      patch = toAxomPatch(clamped);

      PatchData& patchData = m_patchData[patchIndex];
      patchData.converted = true;
      patchData.wasOriginallyPeriodic_u = splineSurface->IsUPeriodic();
      patchData.wasOriginallyPeriodic_v = splineSurface->IsVPeriodic();

      if(patchData.wasOriginallyPeriodic_u || patchData.wasOriginallyPeriodic_v)
      {
        // Clamping keeps the parameterization, so compare at matching parameters.
        const double distance = sampledSquaredDistance(clamped, splineSurface, 25);
        SLIC_WARNING_ROOT_IF(distance > 1e-8,
                             axom::fmt::format("[Patch {}] Patch geometry was not within "
                                               "threshold after clamping (sum of squared "
                                               "distances {}).\n Patch data: {}.",
                                               patchIndex,
                                               distance,
                                               patch));
      }
      // Use the source occurrence's orientation. reverseOrientation_u() reverses
      // each trim's direction but leaves the array order unchanged.
      // Reverse each wire before export so its curves and metadata stay in traversal order.
      const bool reverseFace = source_face.Orientation() != TopAbs_FORWARD;
      if(reverseFace)
      {
        reverseWireTraversal(curves.view());
      }
      addTrimmingCurves(patchIndex, patch, patchData, curves.view());
      if(reverseFace)
      {
        patch.reverseOrientation_u();
      }
      if(validate)
      {
        validateTrims(patchIndex, patch, patchData.trimmingCurves_wireIds.view());
      }
    }
  }

  void validateBRep()
  {
    // lambda to return a string with all the (error) status problems in an entity
    auto printStatusList = [](const std::string& prefix, const BRepCheck_ListOfStatus& statusList) {
      auto statusToString = [](BRepCheck_Status st) -> std::string {
        // clang-format off
          switch(st)
          {
          case BRepCheck_NoError: return "NoError";
          case BRepCheck_InvalidPointOnCurve: return "InvalidPointOnCurve";
          case BRepCheck_InvalidPointOnCurveOnSurface: return "InvalidPointOnCurveOnSurface";
          case BRepCheck_InvalidPointOnSurface: return "InvalidPointOnSurface";
          case BRepCheck_No3DCurve: return "No3DCurve";
          case BRepCheck_Multiple3DCurve: return "Multiple3DCurve";
          case BRepCheck_Invalid3DCurve: return "Invalid3DCurve";
          case BRepCheck_NoCurveOnSurface: return "NoCurveOnSurface";
          case BRepCheck_InvalidCurveOnSurface: return "InvalidCurveOnSurface";
          case BRepCheck_InvalidCurveOnClosedSurface: return "InvalidCurveOnClosedSurface";
          case BRepCheck_InvalidSameRangeFlag: return "InvalidSameRangeFlag";
          case BRepCheck_InvalidSameParameterFlag: return "InvalidSameParameterFlag";
          case BRepCheck_InvalidDegeneratedFlag: return "InvalidDegeneratedFlag";
          case BRepCheck_FreeEdge: return "FreeEdge";
          case BRepCheck_InvalidMultiConnexity: return "InvalidMultiConnexity";
          case BRepCheck_InvalidRange: return "InvalidRange";
          case BRepCheck_EmptyWire: return "EmptyWire";
          case BRepCheck_RedundantEdge: return "RedundantEdge";
          case BRepCheck_SelfIntersectingWire: return "SelfIntersectingWire";
          case BRepCheck_NoSurface: return "NoFace";
          case BRepCheck_InvalidWire: return "InvalidWire";
          case BRepCheck_RedundantWire: return "RedundantWire";
          case BRepCheck_IntersectingWires: return "IntersectingWires";
          case BRepCheck_InvalidImbricationOfWires: return "InvalidImbricationOfWires";
          case BRepCheck_EmptyShell: return "EmptyShell";
          case BRepCheck_RedundantFace: return "RedundantFace";
          case BRepCheck_InvalidImbricationOfShells: return "InvalidImbricationOfShells";
          case BRepCheck_UnorientableShape: return "UnorientableShape";
          case BRepCheck_NotClosed: return "NotClosed";
          case BRepCheck_NotConnected: return "NotConnected";
          case BRepCheck_SubshapeNotInShape: return "SubshapeNotInShape";
          case BRepCheck_BadOrientation: return "BadOrientation";
          case BRepCheck_BadOrientationOfSubshape: return "BadOrientationOfSubshape";
          case BRepCheck_InvalidPolygonOnTriangulation: return "InvalidPolygonOnTriangulation";
          case BRepCheck_InvalidToleranceValue: return "InvalidToleranceValue";
          case BRepCheck_EnclosedRegion: return "EnclosedRegion";
          case BRepCheck_CheckFail: return "CheckFail";
          default: return "UnknownStatus";
          }
        // clang-format on
      };

      std::stringstream sstr;
      for(BRepCheck_ListIteratorOfListOfStatus it(statusList); it.More(); it.Next())
      {
        if(const BRepCheck_Status st = it.Value(); st != BRepCheck_NoError)
        {
          sstr << axom::fmt::format("  - {} ({})\n", static_cast<int>(st), statusToString(st));
        }
      }
      if(!sstr.str().empty())
      {
        SLIC_INFO_ROOT(prefix << "\n" << sstr.str());
      }
    };

    // Diagnose each face
    int patchIndex = 0;
    for(TopExp_Explorer ex(m_shape, TopAbs_FACE); ex.More(); ex.Next(), ++patchIndex)
    {
      const TopoDS_Face& F = TopoDS::Face(ex.Current());

      // Use BRepCheck_Analyzer to validate the face
      BRepCheck_Analyzer analyzer(F, true);

      const bool face_is_valid = analyzer.IsValid(F);
      if(face_is_valid)
      {
        continue;
      }

      printStatusList(axom::fmt::format("[Patch {} analyzer status]", patchIndex),
                      analyzer.Result(F)->Status());

      BRepCheck_Face fc(F);
      fc.Blind();  // run full tests
      printStatusList(axom::fmt::format("[Patch {} face check]", patchIndex), fc.Status());

      // Validate wires and edges of face F
      int wireIdx = 0;
      for(TopExp_Explorer wireExp(F, TopAbs_WIRE); wireExp.More(); wireExp.Next(), ++wireIdx)
      {
        const TopoDS_Wire& W = TopoDS::Wire(wireExp.Current());
        printStatusList(axom::fmt::format("[Patch {} Wire{} wire check]", patchIndex, wireIdx),
                        analyzer.Result(W)->Status());

        int edgeIdx = 0;
        for(TopExp_Explorer edgeExp(W, TopAbs_EDGE); edgeExp.More(); edgeExp.Next(), ++edgeIdx)
        {
          const TopoDS_Edge& E = TopoDS::Edge(edgeExp.Current());
          if(!analyzer.IsValid(E))
          {
            printStatusList(axom::fmt::format("[Patch {} Wire {} Edge {} analyzer status]",
                                              patchIndex,
                                              wireIdx,
                                              edgeIdx),
                            analyzer.Result(E)->Status());
          }
        }
      }
    }
  }

  axom::ArrayView<const PatchData> getPatchData() const { return m_patchData.view(); }

  std::string getFileUnits() const { return m_fileUnits; }

private:
  /// Loads the step file \a filename from disk
  /// Uses the units from \a filename
  TopoDS_Shape loadStepFile(const std::string& filename)
  {
    STEPControl_Reader reader;

    IFSelect_ReturnStatus status = reader.ReadFile(filename.c_str());
    if(status != IFSelect_RetDone)
    {
      std::cerr << "Error: Cannot read the file." << std::endl;
      return TopoDS_Shape();
    }

    // adjust the units, as needed
    TColStd_SequenceOfAsciiString anUnitLengthNames;
    TColStd_SequenceOfAsciiString anUnitAngleNames;
    TColStd_SequenceOfAsciiString anUnitSolidAngleNames;
    reader.FileUnits(anUnitLengthNames, anUnitAngleNames, anUnitSolidAngleNames);
    if(anUnitLengthNames.Size() > 0)
    {
      const auto fileUnits = axom::utilities::getLengthUnit(anUnitLengthNames(1).ToCString());
      m_fileUnits = axom::utilities::getLengthUnitName(fileUnits);
      const auto defaultUnit =
        axom::utilities::getLengthUnit(Interface_Static::CVal("xstep.cascade.unit"));
      const double lengthUnit = axom::utilities::getConversionFactor(fileUnits, defaultUnit);
      reader.SetSystemLengthUnit(lengthUnit);
    }

    Standard_Integer numRoots = reader.NbRootsForTransfer();
    reader.TransferRoots();
    TopoDS_Shape shape = reader.OneShape();
    if(shape.IsNull())
    {
      std::cerr << "Error: No shape found in the file." << std::endl;
      return TopoDS_Shape();
    }

    // Keep the source faces for traversal. Convert a copy to preserve their geometry.
    for(TopExp_Explorer faceExp(shape, TopAbs_FACE); faceExp.More(); faceExp.Next())
    {
      m_source_faces.push_back(TopoDS::Face(faceExp.Current()));
    }
    TopoDS_Shape nurbsShape;
    try
    {
      m_conversion = std::make_unique<NurbsConversion>(shape);
      nurbsShape = m_conversion->shape();
    }
    catch(const Standard_Failure& failure)
    {
      std::cerr << "Error: Conversion to NURBS failed: " << failure.GetMessageString() << std::endl;
      return TopoDS_Shape();
    }

    if(nurbsShape.IsNull())
    {
      std::cerr << "Error: Conversion to NURBS failed." << std::endl;
      return TopoDS_Shape();
    }

    SLIC_INFO_ROOT_IF(m_verbose,
                      axom::fmt::format("Successfully read the STEP file with {} roots", numRoots));

    return nurbsShape;
  }

private:
  TopoDS_Shape m_shape;
  bool m_verbose {false};

  std::string m_fileUnits {"mm"};

  axom::Array<PatchData> m_patchData;
  axom::Array<TopoDS_Face> m_source_faces;
  std::unique_ptr<NurbsConversion> m_conversion;
};

/// Triangulate the BRep or its untrimmed supports into a Mint mesh with source patch IDs.
class PatchTriangulator
{
public:
  PatchTriangulator(const TopoDS_Shape& shape,
                    double deflection,
                    double angularDeflection,
                    bool deflectionIsRelative)
    : m_shape(shape)
    , m_deflection(deflection)
    , m_angularDeflection(angularDeflection)
    , m_deflectionIsRelative(deflectionIsRelative)
  {
    BRepTools::Clean(shape);
    BRepMesh_IncrementalMesh mesh(m_shape, m_deflection, m_deflectionIsRelative, m_angularDeflection);

    if(!mesh.IsDone())
    {
      throw std::runtime_error("Mesh generation failed.");
    }
  }

  void triangulatePatches(axom::mint::UnstructuredMesh<axom::mint::SINGLE_SHAPE>& output_mesh,
                          bool trimmed)
  {
    axom::Array<int> patch_id;

    int patchIndex = 0;
    for(TopExp_Explorer faceExp(m_shape, TopAbs_FACE); faceExp.More(); faceExp.Next(), ++patchIndex)
    {
      TopoDS_Face face = TopoDS::Face(faceExp.Current());
      const bool isReversed = (face.Orientation() != TopAbs_FORWARD);

      if(!trimmed)
      {
        const auto surface = BRep_Tool::Surface(face);
        double u1, u2, v1, v2;
        surface->Bounds(u1, u2, v1, v2);
        const opencascade::handle<Geom_RectangularTrimmedSurface> untrimmed_surface =
          new Geom_RectangularTrimmedSurface(surface, u1, u2, v1, v2);
        const auto orientation = face.Orientation();
        face = BRepBuilderAPI_MakeFace(untrimmed_surface, Precision::Confusion());
        face.Orientation(orientation);
        BRepMesh_IncrementalMesh mesh(face, m_deflection, m_deflectionIsRelative, m_angularDeflection);
      }

      TopLoc_Location loc;
      opencascade::handle<Poly_Triangulation> triangulation = BRep_Tool::Triangulation(face, loc);

      if(triangulation.IsNull())
      {
        SLIC_WARNING_ROOT(
          axom::fmt::format("Error: Triangulation could not be generated for {}patch {}",
                            trimmed ? "" : "untrimmed ",
                            patchIndex));
        if(trimmed)
        {
          continue;
        }
        break;
      }

      const int numTriangles = triangulation->NbTriangles();
      auto trsf = loc.Transformation();

      for(int i = 1; i <= numTriangles; ++i)
      {
        Poly_Triangle triangle = triangulation->Triangle(i);
        int n1, n2, n3;
        triangle.Get(n1, n2, n3);

        gp_Pnt p1 = triangulation->Node(n1).Transformed(trsf);
        gp_Pnt p2 = triangulation->Node(n2).Transformed(trsf);
        gp_Pnt p3 = triangulation->Node(n3).Transformed(trsf);

        // Ensure triangle orientation matches the oriented face normal.
        if(isReversed)
        {
          axom::utilities::swap(p2, p3);
        }

        axom::IndexType v1 = output_mesh.appendNode(p1.X(), p1.Y(), p1.Z());
        axom::IndexType v2 = output_mesh.appendNode(p2.X(), p2.Y(), p2.Z());
        axom::IndexType v3 = output_mesh.appendNode(p3.X(), p3.Y(), p3.Z());

        axom::IndexType cell[3] = {v1, v2, v3};
        output_mesh.appendCell(cell);
        patch_id.push_back(patchIndex);
      }
    }

    // Add a field to store the patch index for each cell
    auto* patchIndexField = output_mesh.createField<int>("patch_index", axom::mint::CELL_CENTERED);

    for(axom::IndexType i = 0; i < output_mesh.getNumberOfCells(); ++i)
    {
      patchIndexField[i] = patch_id[i];
    }
  }

private:
  TopoDS_Shape m_shape;
  double m_deflection;
  double m_angularDeflection;
  bool m_deflectionIsRelative;
};

}  // namespace internal

std::string STEPReader::getFileUnits() const
{
  return m_stepProcessor && m_stepProcessor->isLoaded() ? m_stepProcessor->getFileUnits() : "";
}

axom::ArrayView<const int> STEPReader::getTrimmingCurveWireIds(int patchArrayIndex) const
{
  if(patchArrayIndex < 0 || patchArrayIndex >= static_cast<int>(m_trimmingCurveWireIds.size()))
  {
    return {};
  }

  return m_trimmingCurveWireIds[patchArrayIndex].view();
}

std::string STEPReader::getBRepStats() const
{
  // early return if the step file has not been loaded
  // (or, e.g. for the derived PSTEPReader class, if it's not loaded on this rank)
  if(!m_stepProcessor || !m_stepProcessor->isLoaded())
  {
    return "";
  }

  // Helper struct for simple stats over a collection of integers
  struct AccumStatistics
  {
    int min;
    int max;
    double mean;
    double stddev;
  };

  // Lambda to generate AccumStatistics for a list of integers
  auto computeStatistics = [](const std::vector<int>& data) -> AccumStatistics {
    if(data.empty())
    {
      return {};
    }

    const auto [min, max] = std::ranges::minmax(data);
    const double sum = std::accumulate(data.begin(), data.end(), 0.0);
    const double sumSquared =
      std::accumulate(data.begin(), data.end(), 0.0, [](double a, double b) { return a + b * b; });
    const double mean = sum / data.size();
    return {min, max, mean, std::sqrt(sumSquared / data.size() - mean * mean)};
  };

  axom::fmt::memory_buffer out;

  axom::fmt::format_to(std::back_inserter(out), "Details about loaded mesh:\n");

  // summarize the number of patches and trimming curves
  {
    int totalTrimmingCurves = 0;
    for(const auto& patch : m_patches)
    {
      totalTrimmingCurves += patch.getNumTrimmingCurves();
    }

    axom::fmt::format_to(std::back_inserter(out),
                         " - Mesh has {} patches with a total of {} trimming curves\n",
                         m_patches.size(),
                         totalTrimmingCurves);
  }

  // compute and print the bounding box of the mesh in physical space
  {
    internal::BBox3D meshBBox;
    for(const auto& patch : m_patches)
    {
      meshBBox.addBox(patch.boundingBox());
    }

    axom::fmt::format_to(std::back_inserter(out),
                         " - Bounding box of the mesh in physical space (in {}): {}\n",
                         this->getFileUnits(),
                         meshBBox);
  }

  // compute a histogram of the patch degrees w/ some additional info
  {
    struct Counts
    {
      int total {0};
      int rational {0};
      int periodic_u {0};
      int periodic_v {0};
    };

    std::map<std::pair<int, int>, Counts> patchDegrees;
    const auto patchData = m_stepProcessor->getPatchData();
    for(int i = 0; i < patchData.size(); ++i)
    {
      const auto& value = patchData[i];
      if(!value.converted)
      {
        continue;
      }
      const auto& patch = m_patches[i];
      auto& c = patchDegrees[{patch.getDegree_u(), patch.getDegree_v()}];
      c.total++;
      if(patch.isRational())
      {
        c.rational++;
      }
      if(value.wasOriginallyPeriodic_u)
      {
        c.periodic_u++;
      }
      if(value.wasOriginallyPeriodic_v)
      {
        c.periodic_v++;
      }
    }

    axom::fmt::format_to(std::back_inserter(out), " - Patch degree histogram:\n");
    for(const auto& [degs, counts] : patchDegrees)
    {
      axom::fmt::format_to(
        std::back_inserter(out),
        "   - Degree (u={}, v={}): {} patches ({} rational{}{})\n",
        degs.first,   // degree u
        degs.second,  // degree v
        counts.total,
        counts.rational,
        counts.periodic_u > 0 ? axom::fmt::format("; {} originally periodic in u", counts.periodic_u)
                              : "",
        counts.periodic_v > 0 ? axom::fmt::format("; {} originally periodic in v", counts.periodic_v)
                              : "");
    }
  }

  // Compute statistics on the number of spans per patch
  {
    std::vector<int> uSpansPerPatch;
    std::vector<int> vSpansPerPatch;
    for(const auto& patch : m_patches)
    {
      uSpansPerPatch.push_back(patch.getKnots_u().getNumKnotSpans());
      vSpansPerPatch.push_back(patch.getKnots_v().getNumKnotSpans());
    }

    AccumStatistics uSpansStats = computeStatistics(uSpansPerPatch);
    AccumStatistics vSpansStats = computeStatistics(vSpansPerPatch);

    axom::fmt::format_to(std::back_inserter(out),
                         " - Number of u-spans per patch:  min: {}, max: {}, "
                         "mean: {:.2f} (stdev: {:.2f})\n",
                         uSpansStats.min,
                         uSpansStats.max,
                         uSpansStats.mean,
                         uSpansStats.stddev);

    axom::fmt::format_to(std::back_inserter(out),
                         " - Number of v-spans per patch:  min: {}, max: {}, "
                         "mean: {:.2f} (stdev: {:.2f})\n",
                         vSpansStats.min,
                         vSpansStats.max,
                         vSpansStats.mean,
                         vSpansStats.stddev);
  }

  // Compute statistics on the number of trimming curves per patch
  {
    std::vector<int> trimmingCurvesPerPatch;
    for(const auto& patch : m_patches)
    {
      trimmingCurvesPerPatch.push_back(patch.getNumTrimmingCurves());
    }

    AccumStatistics trimmingCurvesStats = computeStatistics(trimmingCurvesPerPatch);

    axom::fmt::format_to(std::back_inserter(out),
                         " - Number of trimming curves per patch:  min: {}, "
                         "max: {}, mean: {:.2f} (stdev: {:.2f})\n",
                         trimmingCurvesStats.min,
                         trimmingCurvesStats.max,
                         trimmingCurvesStats.mean,
                         trimmingCurvesStats.stddev);
  }

  // Compute statistics on the degrees of the trimming curves in the mesh
  {
    struct Counts
    {
      int total {0};
      int rational {0};
      int periodic {0};
    };

    std::map<int, Counts> curveDegreeCounts;
    std::vector<int> curveDegreeList;
    const auto patchData = m_stepProcessor->getPatchData();
    for(int i = 0; i < patchData.size(); ++i)
    {
      const auto& value = patchData[i];
      const auto& patch = m_patches[i];

      int idx = 0;
      for(const auto& curve : patch.getTrimmingCurves())
      {
        const int degree = curve.getDegree();
        auto& c = curveDegreeCounts[degree];
        c.total++;
        if(curve.isRational())
        {
          c.rational++;
        }
        if(value.trimmingCurves_originallyPeriodic[idx])
        {
          c.periodic++;
        }

        curveDegreeList.push_back(degree);
        ++idx;
      }
    }

    AccumStatistics curveDegreeStats = computeStatistics(curveDegreeList);

    // Output the results for curve orders
    axom::fmt::format_to(std::back_inserter(out), " - Mesh trimming curve degree histogram:\n");
    for(const auto& [deg, counts] : curveDegreeCounts)
    {
      axom::fmt::format_to(
        std::back_inserter(out),
        "   - Degree {}: {} curves ({} rational{})\n",
        deg,
        counts.total,
        counts.rational,
        counts.periodic > 0 ? axom::fmt::format("; {} originally periodic", counts.periodic) : "");
    }

    axom::fmt::format_to(std::back_inserter(out),
                         "   - Average trimming curve order: {:.2f} (stdev: {:.2f})\n",
                         curveDegreeStats.mean,
                         curveDegreeStats.stddev);
  }

  // Compute statistics on the number of spans in the trimming curves
  {
    std::vector<int> spansPerCurve;
    for(const auto& patch : m_patches)
    {
      for(const auto& curve : patch.getTrimmingCurves())
      {
        spansPerCurve.push_back(curve.getKnots().getNumKnotSpans());
      }
    }

    AccumStatistics spansStats = computeStatistics(spansPerCurve);

    axom::fmt::format_to(std::back_inserter(out),
                         " - Number of spans per trimming curve:  min: {}, "
                         "max: {}, mean: {:.2f} (stdev: {:.2f})\n",
                         spansStats.min,
                         spansStats.max,
                         spansStats.mean,
                         spansStats.stddev);
  }

  return axom::fmt::to_string(out);
}

axom::primal::BoundingBox<double, 3> STEPReader::getBRepBoundingBox(bool useTriangulation) const
{
  if(!m_stepProcessor || !m_stepProcessor->isLoaded())
  {
    SLIC_WARNING_ROOT("Cannot compute bounding box until calling STEPReader::read()");
    return axom::primal::BoundingBox<double, 3> {};
  }

  const auto shape = m_stepProcessor->getShape();

  Bnd_Box box;
  box.SetVoid();

  BRepBndLib::Add(shape, box, useTriangulation);
  box.SetGap(0.0);

  Standard_Real xmin, ymin, zmin, xmax, ymax, zmax;
  box.Get(xmin, ymin, zmin, xmax, ymax, zmax);

  return axom::primal::BoundingBox<double, 3> {axom::primal::Point<double, 3> {xmin, ymin, zmin},
                                               axom::primal::Point<double, 3> {xmax, ymax, zmax}};
}

// Define these where StepFileProcessor is complete so unique_ptr can destroy it.
STEPReader::STEPReader() = default;
STEPReader::~STEPReader() = default;

void STEPReader::clear()
{
  m_stepProcessor.reset();
  m_patches.clear();
  m_patchIds.clear();
  m_trimmingCurveWireIds.clear();
  m_patchOriginallyPeriodic_u.clear();
  m_patchOriginallyPeriodic_v.clear();
}

bool STEPReader::patchWasOriginallyPeriodic_u(int patchArrayIndex) const
{
  SLIC_ASSERT(patchArrayIndex >= 0 && patchArrayIndex < m_patchOriginallyPeriodic_u.size());
  return m_patchOriginallyPeriodic_u[patchArrayIndex] != 0;
}

bool STEPReader::patchWasOriginallyPeriodic_v(int patchArrayIndex) const
{
  SLIC_ASSERT(patchArrayIndex >= 0 && patchArrayIndex < m_patchOriginallyPeriodic_v.size());
  return m_patchOriginallyPeriodic_v[patchArrayIndex] != 0;
}

int STEPReader::read(bool validate_model)
{
  clear();
  m_stepProcessor = std::make_unique<internal::StepFileProcessor>(m_fileName, m_verbosity);
  if(!m_stepProcessor->isLoaded())
  {
    return 1;
  }

  if(validate_model)
  {
    m_stepProcessor->validateBRep();
  }

  m_stepProcessor->extractPatches(m_patches, validate_model);

  // Record stable ids that match the input STEP enumeration,
  // even if consumers later filter/skip patches or trimming curves.
  m_patchIds.resize(m_patches.size());
  m_trimmingCurveWireIds.resize(m_patches.size());
  m_patchOriginallyPeriodic_u.resize(m_patches.size());
  m_patchOriginallyPeriodic_u.fill(0);
  m_patchOriginallyPeriodic_v.resize(m_patches.size());
  m_patchOriginallyPeriodic_v.fill(0);

  const auto patchData = m_stepProcessor->getPatchData();
  for(int patchArrayIndex = 0; patchArrayIndex < m_patches.size(); ++patchArrayIndex)
  {
    // Current implementation preserves patch array index == input face index.
    // Keep this explicit mapping in case future logic filters patches.
    m_patchIds[patchArrayIndex] = patchArrayIndex;

    const auto& data = patchData[patchArrayIndex];
    m_trimmingCurveWireIds[patchArrayIndex] = data.trimmingCurves_wireIds;
    m_patchOriginallyPeriodic_u[patchArrayIndex] = data.wasOriginallyPeriodic_u ? 1 : 0;
    m_patchOriginallyPeriodic_v[patchArrayIndex] = data.wasOriginallyPeriodic_v ? 1 : 0;
  }

  return 0;
}

int STEPReader::getTriangleMesh(axom::mint::UnstructuredMesh<axom::mint::SINGLE_SHAPE>* mesh,
                                double linear_deflection,
                                double angular_deflection,
                                bool is_relative,
                                bool trimmed)
{
  if(!m_stepProcessor || !m_stepProcessor->isLoaded())
  {
    SLIC_WARNING_ROOT("Cannot triangulate model until calling STEPReader::read()");
    return 1;
  }

  if(!mesh)
  {
    SLIC_WARNING_ROOT("Passed in mesh instance was null. Skipping triangulation");
    return 1;
  }

  internal::PatchTriangulator patchTriangulator(m_stepProcessor->getShape(),
                                                linear_deflection,
                                                angular_deflection,
                                                is_relative);

  patchTriangulator.triangulatePatches(*mesh, trimmed);

  return 0;
}

}  // namespace axom::quest
