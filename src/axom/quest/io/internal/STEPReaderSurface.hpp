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
 *
 * \sa STEPReaderConversion.hpp for the terminology
 */

#include "axom/core/Array.hpp"

#include "opencascade/Geom2d_BSplineCurve.hxx"
#include "opencascade/Geom_BSplineSurface.hxx"
#include "opencascade/Precision.hxx"
#include "opencascade/TColStd_Array1OfReal.hxx"

#include <algorithm>

namespace axom::quest::internal
{
/// Copy the knot sequence, including repeated knots for multiplicity.
inline axom::Array<double> copyKnotSequence(const TColStd_Array1OfReal& knots)
{
  // Use the same allocator as the control points and the knots received over MPI.
  const axom::ArrayView<const double> view(&knots.First(), knots.Length());
  return axom::Array<double>(view, axom::getDefaultAllocatorID());
}

/// Returns the tolerance for restricting a spline to the parameters [\a first, \a last] with Segment().
/// Segment() uses the nearest knot within this tolerance, since either end can differ from a knot
/// by roundoff. Its default would merge the ends of an interval that is even shorter.
inline double segmentTolerance(double first, double last)
{
  return std::min(Precision::PConfusion(), 0.25 * (last - first));
}

/// The restricted, clamped pcurve of one edge occurrence, before it is oriented as a trimming curve.
struct PreparedPcurve
{
  opencascade::handle<Geom2d_BSplineCurve> curve;
  int wireIndex;  ///< Position of the wire in its face
  int edgeIndex;  ///< Position of the edge occurrence in the wire's traversal
  bool reversed;  ///< True if the wire traverses the edge against the curve's parameterization
  bool originallyPeriodic;  ///< True if the pcurve was periodic before it was restricted
};

/// Returns a clamped copy of a periodic \a surface with the same parameter space and parameterization.
/// Nonperiodic surfaces are returned as they are.
opencascade::handle<Geom_BSplineSurface> prepareSurface(
  const opencascade::handle<Geom_BSplineSurface>& surface);

}  // namespace axom::quest::internal
