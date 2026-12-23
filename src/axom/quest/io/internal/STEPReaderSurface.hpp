// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/*!
 * \file STEPReaderSurface.hpp
 *
 * \brief Prepares Open Cascade spline surfaces and their pcurves for export to Axom's NURBSPatch
 */

#include "axom/core/Array.hpp"

#include "opencascade/Geom2d_BSplineCurve.hxx"
#include "opencascade/Geom_BSplineSurface.hxx"
#include "opencascade/TColStd_Array1OfReal.hxx"

namespace axom::quest::internal
{
/// Copy the knot sequence, including repeated knots for multiplicity.
inline axom::Array<double> copyKnotSequence(const TColStd_Array1OfReal& knots)
{
  return axom::Array<double>(axom::ArrayView<const double>(&knots.First(), knots.Length()));
}

/// The clamped pcurve of one edge occurrence on a face.
/// A seam edge occurs twice in its wire, with a different pcurve each time.
struct PreparedPcurve
{
  opencascade::handle<Geom2d_BSplineCurve> curve;
  int wireIndex;
  int edgeIndex;
  bool reversed;  ///< True if the wire traverses the edge against the curve's parameterization
  bool originallyPeriodic;
};

/// Returns a clamped (nonperiodic) copy of a periodic \a surface over its native domain.
/// The copy keeps the parameterization. Nonperiodic surfaces are returned as they are.
opencascade::handle<Geom_BSplineSurface> prepareSurface(
  const opencascade::handle<Geom_BSplineSurface>& surface);

}  // namespace axom::quest::internal
