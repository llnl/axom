// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/*!
 * \file quest_step_reader_geometry.hpp
 *
 * \brief Builds Open Cascade geometry for the STEP reader tests
 */

#include "opencascade/Geom_BSplineSurface.hxx"
#include "opencascade/Geom_CylindricalSurface.hxx"
#include "opencascade/Geom_RectangularTrimmedSurface.hxx"
#include "opencascade/GeomConvert.hxx"
#include "opencascade/gp_Ax3.hxx"

#include <numbers>

namespace axom::quest::testing::step
{
constexpr double period = 2 * std::numbers::pi;

/// Returns a cylinder of radius 2 about the z-axis as a spline surface that is periodic in u.
/// Its v parameter is the height, from 0 to \a height.
inline opencascade::handle<Geom_BSplineSurface> makeSplineCylinder(double height)
{
  return GeomConvert::SurfaceToBSplineSurface(
    new Geom_RectangularTrimmedSurface(new Geom_CylindricalSurface(gp_Ax3(), 2.), 0., period, 0., height));
}

}  // namespace axom::quest::testing::step
