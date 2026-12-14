// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core.hpp"
#include "axom/primal.hpp"

#include "gtest/gtest.h"

#include "opencascade/TopoDS.hxx"
#include "opencascade/TopoDS_Wire.hxx"
#include "opencascade/BRep_Builder.hxx"
#include "opencascade/BRepBuilderAPI_MakeEdge.hxx"
#include "opencascade/BRepBuilderAPI_MakeFace.hxx"
#include "opencascade/BRepBuilderAPI_MakeWire.hxx"
#include "opencascade/BRepBuilderAPI_MakeVertex.hxx"
#include "opencascade/BRepLib.hxx"
#include "opencascade/Geom_BSplineSurface.hxx"
#include "opencascade/Geom_BSplineCurve.hxx"
#include "opencascade/Geom_CylindricalSurface.hxx"
#include "opencascade/Geom_Circle.hxx"
#include "opencascade/Geom_ConicalSurface.hxx"
#include "opencascade/Geom_ToroidalSurface.hxx"
#include "opencascade/Geom_Ellipse.hxx"
#include "opencascade/Geom_Plane.hxx"
#include "opencascade/Geom_RectangularTrimmedSurface.hxx"
#include "opencascade/Geom2d_BSplineCurve.hxx"
#include "opencascade/Geom2d_Line.hxx"
#include "opencascade/GeomConvert.hxx"
#include "opencascade/GeomProjLib.hxx"
#include "opencascade/TColgp_Array1OfPnt2d.hxx"
#include "opencascade/TColgp_Array1OfPnt.hxx"
#include "opencascade/TColgp_Array2OfPnt.hxx"
#include "opencascade/TColStd_Array1OfInteger.hxx"
#include "opencascade/TColStd_Array1OfReal.hxx"
#include "opencascade/TopoDS_Edge.hxx"
#include "opencascade/TopoDS_Face.hxx"
#include "opencascade/TopoDS_Vertex.hxx"
#include "opencascade/gp_Dir2d.hxx"
#include "opencascade/gp_Ax2.hxx"
#include "opencascade/gp_Ax3.hxx"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <utility>

namespace axom::quest::testing::step
{
constexpr double period = 2 * std::numbers::pi;

inline Handle(Geom_BSplineSurface) makeSplineCylinder(double height)
{
  return GeomConvert::SurfaceToBSplineSurface(
    new Geom_RectangularTrimmedSurface(new Geom_CylindricalSurface(gp_Ax3(), 2.), 0., period, 0., height));
}

inline Handle(Geom2d_BSplineCurve)
  makeLinearPcurve(const gp_Pnt2d& a, const gp_Pnt2d& b, double first, double last)
{
  TColgp_Array1OfPnt2d poles(1, 2);
  poles(1) = a;
  poles(2) = b;
  TColStd_Array1OfReal knots(1, 2);
  knots(1) = first;
  knots(2) = last;
  TColStd_Array1OfInteger mults(1, 2);
  mults.Init(2);
  return new Geom2d_BSplineCurve(poles, knots, mults, 1);
}

// Both rectangles straddle the cylinder seam. Start the clockwise hole opposite
// the outer wire's start, more than half a period away in the periodic direction.
inline TopoDS_Face makeCylinderWithSeamCrossingHole(bool periodic_u)
{
  const auto surface = makeSplineCylinder(2.);
  if(!periodic_u)
  {
    surface->ExchangeUV();
  }
  auto face = periodic_u
    ? BRepBuilderAPI_MakeFace(surface, period - 2.5, period + 2.5, 0.25, 1.75, 1e-7).Face()
    : BRepBuilderAPI_MakeFace(surface, 0.25, 1.75, period - 2.5, period + 2.5, 1e-7).Face();

  // Rotate the UV rectangle to keep the hole clockwise when V is periodic.
  const auto uv = [periodic_u](double offset, double height) {
    return periodic_u ? gp_Pnt2d(period + offset, height) : gp_Pnt2d(height, period - offset);
  };
  const gp_Pnt2d corners[] = {uv(1., .75), uv(-1., .75), uv(-1., 1.25), uv(1., 1.25)};
  BRepBuilderAPI_MakeWire hole;
  for(int i = 0; i < 4; ++i)
  {
    const auto curve = makeLinearPcurve(corners[i], corners[(i + 1) % 4], 0., 1.);
    hole.Add(BRepBuilderAPI_MakeEdge(curve, surface, 0., 1.).Edge());
  }
  BRep_Builder().Add(face, hole.Wire());
  return face;
}

// Every edge uses [0,parameterSpan], but its stored pcurve has unused tails on both sides.
// B-spline pcurves keep their unused tails through the STEP round trip.
inline TopoDS_Face makeRestrictedPcurveFace(double parameterSpan = 1.)
{
  Handle(Geom_BSplineSurface) surface = GeomConvert::SurfaceToBSplineSurface(
    new Geom_RectangularTrimmedSurface(new Geom_Plane(gp_Ax3()), -2., 3., -2., 3.));
  const double corners[5][2] = {{0., 0.}, {1., 0.}, {1., 1.}, {0., 1.}, {0., 0.}};
  BRepBuilderAPI_MakeWire wire;
  for(int i = 0; i < 4; ++i)
  {
    const auto& a = corners[i];
    const auto& b = corners[i + 1];
    const auto curve = makeLinearPcurve(gp_Pnt2d(2 * a[0] - b[0], 2 * a[1] - b[1]),
                                        gp_Pnt2d(2 * b[0] - a[0], 2 * b[1] - a[1]),
                                        -parameterSpan,
                                        2. * parameterSpan);
    wire.Add(BRepBuilderAPI_MakeEdge(curve, surface, 0., parameterSpan).Edge());
  }
  TopoDS_Face face = BRepBuilderAPI_MakeFace(surface, wire.Wire(), true).Face();
  BRepLib::BuildCurves3d(face);
  return face;
}

inline TopoDS_Face makeWrappedCylinder(double radius, axom::ArrayView<const double> rimKnots)
{
  const int rimSegments = static_cast<int>(rimKnots.size()) - 1;
  const double cut = rimKnots[0];
  Handle(Geom_CylindricalSurface) surface = new Geom_CylindricalSurface(gp_Ax3(), radius);
  BRep_Builder builder;
  TopoDS_Face face;
  builder.MakeFace(face, surface, 1e-7);
  // Two closed rims make STEP import insert a seam and a trimmed-surface wrapper.
  // Shift their origins so the converted pcurves need repair across the seam.
  for(double v : {0.1, 0.9})
  {
    // Split one rim to exercise both full circles and circular arcs.
    const int segments = v > 0.5 ? rimSegments : 1;
    BRepBuilderAPI_MakeWire makeWire;
    for(int i = 0; i < segments; ++i)
    {
      const double first = v > 0.5 ? rimKnots[i] : cut;
      const double last = v > 0.5 ? rimKnots[i + 1] : cut + period;
      auto edge = BRepBuilderAPI_MakeEdge(surface->VIso(v), first, last).Edge();
      builder.UpdateEdge(edge, new Geom2d_Line(gp_Pnt2d(0., v), gp_Dir2d(1., 0.)), face, 1e-7);
      builder.Range(edge, face, first, last);
      makeWire.Add(edge);
    }
    auto wire = makeWire.Wire();
    if(v > 0.5)
    {
      wire.Reverse();
    }
    builder.Add(face, wire);
  }
  return face;
}

inline void makeCylinderWithAnalyticRims(int ellipseSegments, TopoDS_Face& face)
{
  constexpr double cut = 0.37;
  constexpr double radius = 0.02;
  Handle(Geom_CylindricalSurface) surface = new Geom_CylindricalSurface(gp_Ax3(), radius);
  BRep_Builder builder;
  builder.MakeFace(face, surface, 1e-7);
  // Supply pcurves on the analytic cylinder for the STEP writer.
  // The reader must project these 3D edges onto its converted NURBS surface.
  auto addEdge = [&](BRepBuilderAPI_MakeWire& wire,
                     const opencascade::handle<Geom_Curve>& curve,
                     double first,
                     double last,
                     bool reverse = false) {
    double tolerance = 1e-9;
    const auto pcurve = GeomProjLib::Curve2d(curve, first, last, surface, tolerance);
    ASSERT_FALSE(pcurve.IsNull());
    auto edge = BRepBuilderAPI_MakeEdge(curve, first, last).Edge();
    builder.UpdateEdge(edge, pcurve, face, 1e-7);
    builder.Range(edge, face, first, last);
    if(reverse)
    {
      edge.Reverse();
    }
    wire.Add(edge);
  };
  BRepBuilderAPI_MakeWire bottom, top;
  ASSERT_NO_FATAL_FAILURE(addEdge(bottom, surface->VIso(0.1), cut, cut + period));
  if(ellipseSegments == 0)
  {
    // The two height changes retain ordinary Geom_Line edges after import;
    // an automatically inserted seam uses a spline instead.
    ASSERT_NO_FATAL_FAILURE(addEdge(top, surface->VIso(1.), cut, 1.7));
    ASSERT_NO_FATAL_FAILURE(addEdge(top, surface->UIso(1.7), 0.7, 1., true));
    ASSERT_NO_FATAL_FAILURE(addEdge(top, surface->VIso(0.7), 1.7, 4.5));
    ASSERT_NO_FATAL_FAILURE(addEdge(top, surface->UIso(4.5), 0.7, 1.));
    ASSERT_NO_FATAL_FAILURE(addEdge(top, surface->VIso(1.), 4.5, cut + period));
  }
  else
  {
    // Intersect the cylinder with z = 0.3 + slope*x to get an elliptical rim.
    constexpr double slope = 0.25;
    const gp_Ax2 axes(gp_Pnt(0., 0., 0.3), gp_Dir(-slope, 0., 1.), gp_Dir(1., 0., slope));
    Handle(Geom_Ellipse) ellipse =
      new Geom_Ellipse(axes, radius * std::sqrt(1 + slope * slope), radius);
    for(int i = 0; i < ellipseSegments; ++i)
    {
      ASSERT_NO_FATAL_FAILURE(addEdge(top,
                                      ellipse,
                                      cut + i * period / ellipseSegments,
                                      cut + (i + 1) * period / ellipseSegments));
    }
  }
  builder.Add(face, bottom.Wire());
  builder.Add(face, top.Wire().Reversed());
}

// Return the winding strip and its source edge count.
inline std::pair<TopoDS_Face, int> makeMultiTurnStrip(bool periodic_u,
                                                      bool periodic_v,
                                                      bool rational,
                                                      double turns,
                                                      double start)
{
  auto surface = makeSplineCylinder(turns + 1.);
  if(periodic_u && periodic_v)
  {
    surface = GeomConvert::SurfaceToBSplineSurface(new Geom_ToroidalSurface(gp_Ax3(), 3., 1.));
  }
  if(!rational)
  {
    for(int i = 1; i <= surface->NbUPoles(); ++i)
    {
      for(int j = 1; j <= surface->NbVPoles(); ++j)
      {
        surface->SetWeight(i, j, 1.);
      }
    }
  }
  // A narrow curving strip winds through several periods without overlapping itself.
  // Wrapping its UV coordinates into one period would split the wire at each seam.
  const double rise = periodic_u && periodic_v ? turns * period * 1.25 : turns;
  axom::Array<primal::Point<double, 2>> corners = {{start, 0.25},
                                                   {start + turns * period, rise + 0.25},
                                                   {start + turns * period, rise + 0.5},
                                                   {start, 0.5}};
  if(!periodic_u)
  {
    surface->ExchangeUV();
    for(auto& corner : corners)
    {
      std::swap(corner[0], corner[1]);
    }
    std::reverse(corners.begin(), corners.end());
  }
  BRepBuilderAPI_MakeWire wire;
  int numEdges = 0;
  // Short source edges keep Open Cascade's 3D curve approximation accurate over many turns.
  for(int i = 0; i < corners.size(); ++i)
  {
    const auto& a = corners[i];
    const auto& b = corners[(i + 1) % corners.size()];
    const int dim = periodic_u ? 0 : 1;
    const int segments =
      std::max(1, static_cast<int>(std::ceil(std::abs(b[dim] - a[dim]) / (period / 2))));
    numEdges += segments;
    for(int j = 0; j < segments; ++j)
    {
      const auto first = a + (b - a) * (static_cast<double>(j) / segments);
      const auto last = a + (b - a) * (static_cast<double>(j + 1) / segments);
      const auto curve =
        makeLinearPcurve(gp_Pnt2d(first[0], first[1]), gp_Pnt2d(last[0], last[1]), 0., 1.);
      wire.Add(BRepBuilderAPI_MakeEdge(curve, surface, 0., 1.).Edge());
    }
  }
  return {BRepBuilderAPI_MakeFace(surface, wire.Wire(), true).Face(), numEdges};
}

// Rational quadratic arcs keep each spiral exactly on the cylinder. The height
// rises at each pole, giving the projected pcurve several C1 intervals to join.
inline TopoDS_Face makeSpiralCylinderFace(int spans, double radius = .02, double start = 0.)
{
  constexpr double angle = std::numbers::pi / 2;
  Handle(Geom_CylindricalSurface) surface = new Geom_CylindricalSurface(gp_Ax3(), radius);
  BRep_Builder builder;
  TopoDS_Face face;
  builder.MakeFace(face, surface, 1e-7);
  auto spiral = [&](double offset) {
    TColgp_Array1OfPnt poles(1, 2 * spans + 1);
    TColStd_Array1OfReal weights(1, poles.Length()), knots(1, spans + 1);
    TColStd_Array1OfInteger mults(1, knots.Length());
    for(int i = 0; i < poles.Length(); ++i)
    {
      const double weight = i % 2 ? std::cos(angle / 2) : 1.;
      const double a = start + offset + i * angle / 2;
      poles(i + 1) = gp_Pnt(radius * std::cos(a) / weight, radius * std::sin(a) / weight, i * .001);
      weights(i + 1) = weight;
    }
    for(int i = 0; i < knots.Length(); ++i)
    {
      knots(i + 1) = .046875 + .890625 * i / spans;
      mults(i + 1) = i == 0 || i == spans ? 3 : 2;
    }
    return Handle(Geom_BSplineCurve)(new Geom_BSplineCurve(poles, weights, knots, mults, 2));
  };
  const auto lower = spiral(0.), upper = spiral(.37);
  BRepBuilderAPI_MakeWire wire;
  auto addEdge = [&](const Handle(Geom_Curve) & curve, double first, double last, bool reverse) {
    double tolerance = 1e-10;
    const auto pcurve = GeomProjLib::Curve2d(curve, first, last, surface, tolerance);
    EXPECT_FALSE(pcurve.IsNull());
    auto edge = BRepBuilderAPI_MakeEdge(curve, first, last).Edge();
    builder.UpdateEdge(edge, pcurve, face, 1e-7);
    builder.Range(edge, face, first, last);
    if(reverse)
    {
      edge.Reverse();
    }
    wire.Add(edge);
  };
  addEdge(lower, lower->FirstParameter(), lower->LastParameter(), false);
  addEdge(surface->VIso(spans * .002), start + spans * angle, start + spans * angle + .37, false);
  addEdge(upper, upper->FirstParameter(), upper->LastParameter(), true);
  addEdge(surface->VIso(0.), start, start + .37, true);
  builder.Add(face, wire.Wire());
  return face;
}

inline void makeConeWithSplitRims(TopoDS_Face& face)
{
  Handle(Geom_ConicalSurface) surface = new Geom_ConicalSurface(gp_Ax3(), 0.35, 3.);
  const double cut = -0.2 * period;
  BRep_Builder builder;
  builder.MakeFace(face, surface, 1e-7);
  const auto bottom = BRepBuilderAPI_MakeVertex(surface->Value(cut, 0.5)).Vertex();
  const auto top = BRepBuilderAPI_MakeVertex(surface->Value(cut, 2.5)).Vertex();
  auto seam = BRepBuilderAPI_MakeEdge(surface->UIso(cut), bottom, top, 0.5, 2.5).Edge();
  builder.UpdateEdge(seam,
                     new Geom2d_Line(gp_Pnt2d(cut + period, 0.), gp_Dir2d(0., 1.)),
                     new Geom2d_Line(gp_Pnt2d(cut, 0.), gp_Dir2d(0., 1.)),
                     face,
                     1e-7);
  builder.Range(seam, face, 0.5, 2.5);

  // Split each rim at its circle's origin and reuse both seam occurrences.
  auto splitRim = [&](double v, const TopoDS_Vertex& vertex) {
    const auto circle = surface->VIso(v);
    const auto marker = BRepBuilderAPI_MakeVertex(surface->Value(0., v)).Vertex();
    const double split = cut + period;
    std::array<TopoDS_Edge, 2> edges {
      BRepBuilderAPI_MakeEdge(circle, vertex, marker, split, period).Edge(),
      BRepBuilderAPI_MakeEdge(circle, marker, vertex, 0., split).Edge()};
    builder.UpdateEdge(edges[0], new Geom2d_Line(gp_Pnt2d(-period, v), gp_Dir2d(1., 0.)), face, 1e-7);
    builder.Range(edges[0], face, split, period);
    builder.UpdateEdge(edges[1], new Geom2d_Line(gp_Pnt2d(0., v), gp_Dir2d(1., 0.)), face, 1e-7);
    builder.Range(edges[1], face, 0., split);
    return edges;
  };
  const auto lower = splitRim(0.5, bottom);
  const auto upper = splitRim(2.5, top);
  BRepBuilderAPI_MakeWire wire;
  wire.Add(lower[0]);
  wire.Add(lower[1]);
  wire.Add(seam);
  wire.Add(TopoDS::Edge(upper[1].Reversed()));
  wire.Add(TopoDS::Edge(upper[0].Reversed()));
  wire.Add(TopoDS::Edge(seam.Reversed()));
  ASSERT_TRUE(wire.IsDone());
  builder.Add(face, wire.Wire());
}

inline void makeConicalRing(double bottomStart, TopoDS_Face& face)
{
  constexpr double semiAngle = 0.96;
  Handle(Geom_ConicalSurface) surface = new Geom_ConicalSurface(gp_Ax3(), semiAngle, 1.75);
  BRep_Builder builder;
  builder.MakeFace(face, surface, 1e-7);
  for(double v : {0., -0.25 / std::cos(semiAngle)})
  {
    const auto iso = Handle(Geom_Circle)::DownCast(surface->VIso(v));
    gp_Ax2 axes = iso->Position();
    axes.Rotate(axes.Axis(), v == 0. ? 0.25 * period : bottomStart);
    Handle(Geom_Circle) circle = new Geom_Circle(axes, iso->Radius());
    auto edge = BRepBuilderAPI_MakeEdge(circle, 0., period).Edge();
    double tolerance = 1e-9;
    const auto pcurve = GeomProjLib::Curve2d(circle, 0., period, surface, tolerance);
    ASSERT_FALSE(pcurve.IsNull());
    builder.UpdateEdge(edge, pcurve, face, 1e-7);
    auto wire = BRepBuilderAPI_MakeWire(edge).Wire();
    if(v == 0.)
    {
      wire.Reverse();
    }
    builder.Add(face, wire);
  }
}

// S(u,v) = (0.004u,v,0) on [0,1]^2. A UV gap of 2e-5 is only 8e-8 in 3D.
// The physical gap stays within Open Cascade's vertex tolerance
// while the UV gap exceeds the diagnostic threshold.
inline TopoDS_Face makeTrimDiagnosticFace(double topControlV,
                                          double gap,
                                          bool addHole = false,
                                          double topLeftV = .8)
{
  TColgp_Array2OfPnt poles(1, 2, 1, 2);
  for(int i = 1; i <= 2; ++i)
  {
    for(int j = 1; j <= 2; ++j)
    {
      poles(i, j) = gp_Pnt(0.004 * (i - 1), j - 1, 0.);
    }
  }
  TColStd_Array1OfReal knots(1, 2);
  knots(1) = 0.;
  knots(2) = 1.;
  TColStd_Array1OfInteger mults(1, 2);
  mults(1) = mults(2) = 2;
  Handle(Geom_BSplineSurface) surface =
    new Geom_BSplineSurface(poles, knots, knots, mults, mults, 1, 1);
  BRep_Builder builder;
  TopoDS_Face face;
  builder.MakeFace(face, surface, 1e-7);
  auto makeWire = [&](double lo, double hi, double midV, double leftV, double gapUV) {
    const std::array<gp_Pnt2d, 4> corners {gp_Pnt2d(lo, lo),
                                           gp_Pnt2d(hi, lo),
                                           gp_Pnt2d(hi, hi),
                                           gp_Pnt2d(lo, leftV)};
    std::array<TopoDS_Vertex, 4> vertices;
    for(int i = 0; i < 4; ++i)
    {
      vertices[i] =
        BRepBuilderAPI_MakeVertex(surface->Value(corners[i].X(), corners[i].Y())).Vertex();
      builder.UpdateVertex(vertices[i], 1e-7);
    }
    TopoDS_Wire wire;
    builder.MakeWire(wire);
    for(int i = 0; i < 4; ++i)
    {
      const int degree = i == 2 ? 2 : 1;
      TColgp_Array1OfPnt2d uv(1, degree + 1);
      uv(1) = corners[i];
      uv(degree + 1) = corners[(i + 1) % 4];
      if(i == 1)
      {
        uv(1).SetX(uv(1).X() + gapUV);
      }
      if(degree == 2)
      {
        uv(2) = gp_Pnt2d((lo + hi) * .5, midV);
      }
      // This affine surface maps the pcurve poles to an exact 3D curve with
      // the same parameterization, so SameRange and SameParameter hold below.
      TColgp_Array1OfPnt xyz(1, degree + 1);
      for(int j = 1; j <= degree + 1; ++j)
      {
        xyz(j) = surface->Value(uv(j).X(), uv(j).Y());
      }
      mults(1) = mults(2) = degree + 1;
      Handle(Geom2d_BSplineCurve) pcurve = new Geom2d_BSplineCurve(uv, knots, mults, degree);
      Handle(Geom_BSplineCurve) spaceCurve = new Geom_BSplineCurve(xyz, knots, mults, degree);
      auto edge =
        BRepBuilderAPI_MakeEdge(spaceCurve, vertices[i], vertices[(i + 1) % 4], 0., 1.).Edge();
      builder.UpdateEdge(edge, pcurve, face, 1e-7);
      builder.Range(edge, face, 0., 1.);
      builder.SameRange(edge, true);
      builder.SameParameter(edge, true);
      builder.Add(wire, edge);
    }
    wire.Closed(true);
    return wire;
  };
  builder.Add(face, makeWire(.2, .8, topControlV, topLeftV, addHole ? 0. : gap));
  if(addHole)
  {
    builder.Add(face, makeWire(.35, .65, .65, .65, gap).Reversed());
  }
  return face;
}

}  // namespace axom::quest::testing::step
