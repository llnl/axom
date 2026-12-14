// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/quest/io/internal/STEPReaderConversion.hpp"

#include "axom/core/numerics/matvecops.hpp"
#include "axom/fmt.hpp"
#include "axom/slic.hpp"

#include "opencascade/BRep_Tool.hxx"
#include "opencascade/BRepAdaptor_Curve.hxx"
#include "opencascade/BRepTools_NurbsConvertModification.hxx"
#include "opencascade/BRepTools.hxx"
#include "opencascade/BRepTools_WireExplorer.hxx"
#include "opencascade/Geom_BSplineSurface.hxx"
#include "opencascade/Geom_BSplineCurve.hxx"
#include "opencascade/Geom_Curve.hxx"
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
#include "opencascade/Precision.hxx"
#include "opencascade/Standard_Failure.hxx"
#include "opencascade/TopExp_Explorer.hxx"
#include "opencascade/TopLoc_Location.hxx"
#include "opencascade/TopoDS_Edge.hxx"
#include "opencascade/TopoDS_Wire.hxx"
#include "opencascade/TopoDS.hxx"
#include "opencascade/TopTools_MapOfShape.hxx"
#include "opencascade/gp_Vec2d.hxx"
#include "opencascade/TColgp_Array1OfPnt2d.hxx"
#include "opencascade/TColStd_Array1OfInteger.hxx"
#include "opencascade/TColStd_Array1OfReal.hxx"

#include <algorithm>
#include <cmath>

namespace axom::quest::internal
{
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

namespace
{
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

/// Check how closely a pcurve follows its source edge on a periodic surface.
/// Existing pcurves can use different parameters. New projections must match
/// the source edge at the same parameter values.
class PeriodicPcurveProjector
{
  using Pcurve = opencascade::handle<Geom2d_BSplineCurve>;

public:
  PeriodicPcurveProjector(const EdgeCurve& source,
                          const opencascade::handle<Geom_BSplineSurface>& surface,
                          double tolerance)
    : m_source(source)
    , m_surface(surface)
    , m_tolerance(tolerance)
  { }

  // Keep the current pcurve unless a replacement meets the source tolerance.
  Pcurve refine(const Pcurve& curve, const TopoDS_Edge& edge, const TopoDS_Face& face) const
  {
    try
    {
      if(!needsRefinement(curve))
      {
        return curve;
      }
      const auto start = curve->Value(curve->FirstParameter());
      const bool isSpline = m_source.curve->IsKind(STANDARD_TYPE(Geom_BSplineCurve));
      const bool retryIntervals =
        isSpline && spansMultiplePeriods(m_surface, pcurveControlBounds(curve));
      const auto candidate = project(start, retryIntervals);
      if(!candidate.IsNull())
      {
        return candidate;
      }

      // A fitted 3D spline can miss its own face by more than the edge tolerance.
      // In that case, project the source pcurve evaluated on its original face.
      if(isSpline && BRep_Tool::SameParameter(edge))
      {
        const auto onFace = projectCurve(new BRepAdaptor_Curve(edge, face), start);
        if(!onFace.IsNull() && matchesEndpoints(onFace))
        {
          return onFace;
        }
      }
      return curve;
    }
    catch(const Standard_Failure&)
    {
      return curve;
    }
  }

  Pcurve project(const gp_Pnt2d& oldStart, bool retryIntervals = false) const
  {
    const opencascade::handle<GeomAdaptor_Curve> source =
      new GeomAdaptor_Curve(m_source.curve, m_source.first, m_source.last);
    const auto candidate = projectCurve(source, oldStart);
    if(candidate.IsNull() && retryIntervals)
    {
      return validatedProjection(projectIntervals(oldStart), *source);
    }
    return candidate;
  }

private:
  Pcurve projectCurve(const opencascade::handle<Adaptor3d_Curve>& source, const gp_Pnt2d& oldStart) const
  {
    // Bound the projection search by the source tolerance used to accept the pcurve.
    // Open Cascade defaults to a much larger distance and can spend time fitting invalid guesses.
    ProjLib_ProjectedCurve projection;
    projection.Load(new GeomAdaptor_Surface(m_surface));
    projection.Load(std::max(1e-10, m_tolerance * .05));
    projection.SetMaxDist(m_tolerance);
    projection.Perform(source);
    const auto projected = projection.BSpline();
    if(projected.IsNull())
    {
      return {};
    }

    const auto whole = trimPcurve(projected, source->FirstParameter(), source->LastParameter());
    alignPeriodicPcurve(whole, oldStart, m_surface);
    return validatedProjection(whole, *source);
  }

  gp_Pnt pointOnSurface(const Pcurve& curve, double t) const
  {
    const auto uv = curve->Value(t);
    return m_surface->Value(uv.X(), uv.Y());
  }

  bool matchesEndpoints(const Pcurve& curve) const
  {
    // Endpoints must match in order even when the parameterizations differ.
    const auto start = m_source.curve->Value(m_source.first);
    const auto end = m_source.curve->Value(m_source.last);
    return pointOnSurface(curve, curve->FirstParameter()).IsEqual(start, m_tolerance) &&
      pointOnSurface(curve, curve->LastParameter()).IsEqual(end, m_tolerance);
  }

  bool needsRefinement(const Pcurve& curve) const
  {
    if(!matchesEndpoints(curve))
    {
      return true;
    }

    const auto start = m_source.curve->Value(m_source.first);
    const auto end = m_source.curve->Value(m_source.last);
    for(double t : pcurveSamples(curve))
    {
      const auto xyz = pointOnSurface(curve, t);
      // Any nearby point on the edge avoids a nearest-point search.
      const bool matchesAtParameter = t >= m_source.first && t <= m_source.last &&
        xyz.IsEqual(m_source.curve->Value(t), m_tolerance);
      if(matchesAtParameter || xyz.IsEqual(start, m_tolerance) || xyz.IsEqual(end, m_tolerance))
      {
        continue;
      }
      // Both endpoints are too far away, so only an interior projection can match.
      GeomAPI_ProjectPointOnCurve projection(xyz, m_source.curve, m_source.first, m_source.last);
      if(projection.NbPoints() == 0 || projection.LowerDistance() > m_tolerance)
      {
        return true;
      }
    }
    return false;
  }

  // Projection preserves the source parameterization, so compare at matching parameters.
  Pcurve validatedProjection(const Pcurve& candidate, const Adaptor3d_Curve& source) const
  {
    if(candidate.IsNull())
    {
      return {};
    }
    for(double t : pcurveSamples(candidate))
    {
      if(!pointOnSurface(candidate, t).IsEqual(source.Value(t), m_tolerance))
      {
        return {};
      }
    }
    return candidate;
  }

  // Open Cascade joins C1 intervals with at most a one-period shift.
  // Multi-period trims need the full integer shift at each join to preserve their winding.
  // The first interval starts in the period of \a oldStart.
  Pcurve projectIntervals(const gp_Pnt2d& oldStart) const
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
    axom::Array<Pcurve> pieces;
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
  const PeriodicPcurveProjector projector(original, surface, pcurveTolerance(sourceEdge, sourceFace));
  return projector.refine(curve, sourceEdge, sourceFace);
}

/// True when conversion closed a periodic direction of \a source but dropped its periodic basis.
bool lostPeriodicity(const opencascade::handle<Geom_Surface>& source,
                     const opencascade::handle<Geom_BSplineSurface>& spline,
                     bool uDirection)
{
  return uDirection ? source->IsUPeriodic() && spline->IsUClosed() && !spline->IsUPeriodic()
                    : source->IsVPeriodic() && spline->IsVClosed() && !spline->IsVPeriodic();
}

/// True when \a trimmed spans one period of its basis, from seam to seam, in every periodic direction.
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

/// True when \a source is a full-period trim of a spline surface.
/// convertFullPeriodSurface copies the spline basis without changing its parameterization,
/// so the source pcurves remain valid.
bool isFullPeriodSplineTrim(const opencascade::handle<Geom_Surface>& source)
{
  const auto trimmed = opencascade::handle<Geom_RectangularTrimmedSurface>::DownCast(source);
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

// Open Cascade can turn a periodic surface into a closed, nonperiodic spline.
// Preserve the periodic basis so pcurve projection can cross the seam.
//
// NewCurve2d supplies pcurves for triangulation. Each pcurve must match the
// converted 3D edge at every parameter value. Axom trims only need to trace
// the same path, so collectPcurves can project the source edge even when
// conversion changed its parameterization. Keep those repairs out of the BRep.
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

/// Keep each wire's first pcurve in place and align successive edges by whole periods.
void unwrapWires(axom::ArrayView<const PreparedPcurve> curves,
                 const opencascade::handle<Geom_BSplineSurface>& surface)
{
  for(int i = 1; i < curves.size(); ++i)
  {
    if(curves[i].wireIndex != curves[i - 1].wireIndex)
    {
      continue;
    }
    const auto shift = periodShift(curves[i].start(), curves[i - 1].end(), surface);
    if(shift.SquareMagnitude() > 0.)
    {
      curves[i].curve->Translate(shift);
    }
  }
}

}  // namespace

NurbsConversion::PeriodicNurbsConverter::PeriodicNurbsConverter(const TopoDS_Shape& shape)
{
  myModification = new PeriodicNurbsModification;
  Perform(shape);
}

NurbsConversion::NurbsConversion(const TopoDS_Shape& source)
  : m_copy(source, true, false)
  , m_converter(m_copy.Shape())
{ }

TopoDS_Shape NurbsConversion::convertedShape(const TopoDS_Shape& source) const
{
  return m_converter.ModifiedShape(m_copy.ModifiedShape(source));
}

axom::Array<PreparedPcurve> NurbsConversion::collectPcurves(
  int patchIndex,
  TopoDS_Face source_face,
  TopoDS_Face face,
  const opencascade::handle<Geom_BSplineSurface>& surface) const
{
  source_face.Orientation(TopAbs_FORWARD);
  face.Orientation(TopAbs_FORWARD);

  TopLoc_Location location;
  const auto& source = BRep_Tool::Surface(source_face, location);
  const bool useSourcePcurves = isFullPeriodSplineTrim(source);
  const bool periodic = surface->IsUPeriodic() || surface->IsVPeriodic();
  // Native spline surfaces keep their parameterization through conversion.
  const bool refine = periodic && !source->IsKind(STANDARD_TYPE(Geom_BSplineSurface));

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
      auto edge = TopoDS::Edge(convertedShape(source_edge));
      edge.Orientation(source_edge.Orientation());
      const bool reversed = edge.Orientation() == TopAbs_REVERSED;
      double first, last;
      // Reuse source pcurves on full-period spline trims. Open Cascade's fitted pcurves
      // can leave the UV domain. Refinement still checks against the source edge.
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
      if(refine)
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

  // Even pcurves that match their 3D edges can occupy different periods in UV.
  if(periodic)
  {
    unwrapWires(curves.view(), surface);
  }
  return curves;
}

}  // namespace axom::quest::internal
