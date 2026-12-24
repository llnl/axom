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

#include "opencascade/BRep_Builder.hxx"
#include "opencascade/BRepBuilderAPI_MakeEdge.hxx"
#include "opencascade/BRepBuilderAPI_MakeFace.hxx"
#include "opencascade/BRepBuilderAPI_MakeWire.hxx"
#include "opencascade/BRepLib.hxx"
#include "opencascade/BRepPrimAPI_MakeBox.hxx"
#include "opencascade/Geom_BSplineSurface.hxx"
#include "opencascade/Geom_ConicalSurface.hxx"
#include "opencascade/Geom_CylindricalSurface.hxx"
#include "opencascade/Geom_Plane.hxx"
#include "opencascade/Geom_RectangularTrimmedSurface.hxx"
#include "opencascade/Geom2d_BSplineCurve.hxx"
#include "opencascade/GeomConvert.hxx"
#include "opencascade/gp_Ax3.hxx"
#include "opencascade/gp_Pnt.hxx"
#include "opencascade/gp_Pnt2d.hxx"
#include "opencascade/gp_Trsf.hxx"
#include "opencascade/gp_Vec.hxx"
#include "opencascade/Poly_Triangle.hxx"
#include "opencascade/Poly_Triangulation.hxx"
#include "opencascade/TColgp_Array1OfPnt2d.hxx"
#include "opencascade/TColStd_Array1OfInteger.hxx"
#include "opencascade/TColStd_Array1OfReal.hxx"
#include "opencascade/TopLoc_Location.hxx"
#include "opencascade/TopoDS_Compound.hxx"
#include "opencascade/TopoDS_Face.hxx"
#include "opencascade/TopoDS_Shape.hxx"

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

/// Returns a line segment from \a a to \a b as a spline curve over the interval [\a first, \a last].
inline opencascade::handle<Geom2d_BSplineCurve> makeLinearPcurve(const gp_Pnt2d& a,
                                                                 const gp_Pnt2d& b,
                                                                 double first,
                                                                 double last)
{
  TColgp_Array1OfPnt2d poles(1, 2);
  poles(1) = a;
  poles(2) = b;
  TColStd_Array1OfReal knots(1, 2);
  knots(1) = first;
  knots(2) = last;
  TColStd_Array1OfInteger multiplicities(1, 2);
  multiplicities.Init(2);
  return new Geom2d_BSplineCurve(poles, knots, multiplicities, 1);
}

/// Returns the unit square in the xy-plane, as a face on a surface with parameter space [-2, 3]^2.
/// Each edge interval is [0, \a length], but its pcurve covers [-\a length, 2 * \a length]
/// and extends past both ends of the edge. The length does not affect the shape of the face.
/// The pcurves are splines, since a STEP file keeps the parts of a spline outside the edge interval.
inline TopoDS_Face makeExtendedPcurveFace(double length = 1.)
{
  const auto surface = GeomConvert::SurfaceToBSplineSurface(
    new Geom_RectangularTrimmedSurface(new Geom_Plane(gp_Ax3()), -2., 3., -2., 3.));
  const gp_Pnt2d corners[] = {{0., 0.}, {1., 0.}, {1., 1.}, {0., 1.}};
  BRepBuilderAPI_MakeWire wire;
  for(int i = 0; i < 4; ++i)
  {
    const gp_XY a = corners[i].XY();
    const gp_XY b = corners[(i + 1) % 4].XY();
    const auto pcurve = makeLinearPcurve(2. * a - b, 2. * b - a, -length, 2. * length);
    wire.Add(BRepBuilderAPI_MakeEdge(pcurve, surface, 0., length).Edge());
  }
  const auto face = BRepBuilderAPI_MakeFace(surface, wire.Wire()).Face();
  BRepLib::BuildCurves3d(face);
  return face;
}

/// Returns a full turn of a tiny cone that starts at u = 0.5. Converting it to NURBS moves the seam edge
/// by about 0.04 in u, but not the ends of the smaller circle. The gap this leaves between their pcurves
/// is within Open Cascade's tolerance in physical space, since the cone is so small.
inline TopoDS_Face makeTinyCone()
{
  constexpr double radius = 1e-3;
  const opencascade::handle<Geom_ConicalSurface> surface =
    new Geom_ConicalSurface(gp_Ax3(), 0.5, radius);
  return BRepBuilderAPI_MakeFace(surface, 0.5, 0.5 + period, 0., radius, 1e-7).Face();
}

/// Returns a face with a triangulation of the unit square, but no surface and no wires.
inline TopoDS_Face makeFaceWithoutSurface()
{
  const opencascade::handle<Poly_Triangulation> triangulation = new Poly_Triangulation(4, 2, false);
  triangulation->SetNode(1, gp_Pnt(0., 0., 0.));
  triangulation->SetNode(2, gp_Pnt(1., 0., 0.));
  triangulation->SetNode(3, gp_Pnt(1., 1., 0.));
  triangulation->SetNode(4, gp_Pnt(0., 1., 0.));
  triangulation->SetTriangle(1, Poly_Triangle(1, 2, 3));
  triangulation->SetTriangle(2, Poly_Triangle(1, 3, 4));

  TopoDS_Face face;
  BRep_Builder().MakeFace(face, triangulation);
  return face;
}

/// Returns an assembly with two copies of a box, the second one moved by \a offset in x.
inline TopoDS_Compound makePlacedBoxes(double offset)
{
  const TopoDS_Shape box = BRepPrimAPI_MakeBox(1., 2., 3.).Shape();
  gp_Trsf translation;
  translation.SetTranslation(gp_Vec(offset, 0., 0.));

  TopoDS_Compound compound;
  BRep_Builder builder;
  builder.MakeCompound(compound);
  builder.Add(compound, box);
  builder.Add(compound, box.Located(TopLoc_Location(translation)));
  return compound;
}

}  // namespace axom::quest::testing::step
