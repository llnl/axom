// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/quest/io/internal/STEPReaderSurface.hpp"

#include "axom/fmt.hpp"
#include "axom/slic.hpp"

#include "opencascade/BndLib_Add2dCurve.hxx"
#include "opencascade/Bnd_Box2d.hxx"
#include "opencascade/Precision.hxx"
#include "opencascade/Standard_ConstructionError.hxx"
#include "opencascade/Standard_Failure.hxx"
#include "opencascade/TColgp_Array2OfPnt.hxx"
#include "opencascade/TColStd_Array1OfInteger.hxx"
#include "opencascade/TColStd_Array2OfReal.hxx"
#include "opencascade/gp.hxx"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>

namespace axom::quest::internal
{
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
  BBox2D::PointType lo, hi;
  box.Get(lo[0], lo[1], hi[0], hi[1]);
  return BBox2D(lo, hi);
}

BBox2D pcurveControlBounds(const opencascade::handle<Geom2d_BSplineCurve>& curve)
{
  BBox2D bounds;
  for(int i = 1; i <= curve->NbPoles(); ++i)
  {
    const auto p = curve->Pole(i);
    bounds.addPoint(BBox2D::PointType {p.X(), p.Y()});
  }
  return bounds;
}

namespace
{
BBox2D surfaceBounds(const opencascade::handle<Geom_BSplineSurface>& surface)
{
  BBox2D::PointType lo, hi;
  surface->Bounds(lo[0], hi[0], lo[1], hi[1]);
  return BBox2D(lo, hi);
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
  auto tolerantBounds = bounds;
  tolerantBounds.expand(UVTolerance);

  // A curve stays inside its control polygon's box. For possible overshoots,
  // bound the curve itself so we include extrema between validation samples.
  BBox2D trimBounds;
  for(const auto& c : curves)
  {
    if(!tolerantBounds.contains(pcurveControlBounds(c.curve)))
    {
      trimBounds.addBox(pcurveBounds(c.curve));
    }
  }
  if(!trimBounds.isValid())
  {
    return surface;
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

}  // namespace

opencascade::handle<Geom_BSplineSurface> prepareSurface(
  const opencascade::handle<Geom_BSplineSurface>& surface,
  axom::ArrayView<const PreparedPcurve> curves,
  int patchIndex)
{
  const auto window = chooseWindow(surface, curves, patchIndex);
  const auto clamped = clampToWindow(surface, window, patchIndex);
  try
  {
    return extendToTrims(clamped, curves);
  }
  catch(const Standard_Failure& failure)
  {
    SLIC_WARNING_ROOT(
      axom::fmt::format("[Patch {}] Could not extend the surface to its trims ({}). "
                        "Keeping the clamped surface.",
                        patchIndex,
                        failure.GetMessageString()));
    return clamped;
  }
}

}  // namespace axom::quest::internal
