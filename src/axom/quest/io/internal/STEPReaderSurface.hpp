// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core/Array.hpp"
#include "axom/primal/geometry/BoundingBox.hpp"

#include "opencascade/Geom2d_BSplineCurve.hxx"
#include "opencascade/Geom_BSplineSurface.hxx"
#include "opencascade/TColStd_Array1OfReal.hxx"

namespace axom::quest::internal
{
constexpr int CurveDim = 2;
using BBox2D = axom::primal::BoundingBox<double, CurveDim>;

// Open Cascade's tolerances are in physical space. A small 3D gap can still be large in UV.
constexpr double UVTolerance = 1e-7;

/// Copy the knot sequence, including repeated knots for multiplicity.
inline axom::Array<double> copyKnotSequence(const TColStd_Array1OfReal& knots)
{
  return axom::Array<double>(axom::ArrayView<const double>(&knots.First(), knots.Length()));
}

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

/// Bounds of the curve itself, rather than its control polygon.
BBox2D pcurveBounds(const opencascade::handle<Geom2d_BSplineCurve>& curve);

/// Cheap conservative bounds for deciding which curves need closer inspection.
BBox2D pcurveControlBounds(const opencascade::handle<Geom2d_BSplineCurve>& curve);

/// Open and clamp the surface in the trims' UV coordinates. If a small domain
/// extension fails, keep the clamped surface and its original parameterization.
opencascade::handle<Geom_BSplineSurface> prepareSurface(
  const opencascade::handle<Geom_BSplineSurface>& surface,
  axom::ArrayView<const PreparedPcurve> curves,
  int patchIndex);

}  // namespace axom::quest::internal
