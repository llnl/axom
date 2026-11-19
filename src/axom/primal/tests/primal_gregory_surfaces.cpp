// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*!
 * \file primal_gregory_surfaces.cpp
 * \brief This file tests primal's Gregory surface functionality
 */

#include "gtest/gtest.h"

#include "axom/core/StackArray.hpp"
#include "axom/slic.hpp"
#include "axom/slic/interface/slic.hpp"

#include "axom/primal/geometry/BezierPatch.hpp"
#include "axom/primal/geometry/BezierTriangle.hpp"
#include "axom/primal/geometry/GregoryPatch.hpp"
#include "axom/primal/geometry/GregoryTriangle.hpp"
#include "axom/primal/geometry/Triangle.hpp"

#include <sstream>

namespace primal = axom::primal;

namespace
{
using CoordType = double;
using GregoryPatchType = primal::GregoryPatch<CoordType>;
using BezierPatchType = primal::BezierPatch<CoordType, 3>;
using GregoryTriangleType = primal::GregoryTriangle<CoordType>;
using BezierTriangleType = primal::BezierTriangle<CoordType, 3>;
using PointType = GregoryPatchType::PointType;
using VectorType = GregoryPatchType::VectorType;
using PatchCoordsVec = GregoryPatchType::CoordsVec;
using TriangleCoordsVec = GregoryTriangleType::CoordsVec;

BezierPatchType make_sample_bezier_patch()
{
  // clang-format off
  PointType bezierControlPoints[16] = {
    PointType {0, 0, 0}, PointType {0, 2,  1}, PointType {0, 4, -1}, PointType {0, 6, 0},
    PointType {2, 0, 1}, PointType {2, 2,  3}, PointType {2, 4,  2}, PointType {2, 6, 1},
    PointType {4, 0, 0}, PointType {4, 2,  2}, PointType {4, 4,  3}, PointType {4, 6, 0},
    PointType {6, 0, 0}, PointType {6, 2, -1}, PointType {6, 4,  1}, PointType {6, 6, 0}};
  // clang-format on

  return BezierPatchType(bezierControlPoints, 3, 3);
}

BezierTriangleType make_sample_bezier_triangle()
{
  BezierTriangleType bTri(4);

  for(int i = 0; i <= bTri.getOrder(); ++i)
  {
    for(int j = 0; j <= bTri.getOrder() - i; ++j)
    {
      const auto ii = static_cast<CoordType>(i);
      const auto jj = static_cast<CoordType>(j);
      bTri(i, j) = PointType {ii + 0.25 * jj, jj - 0.1 * ii, 0.5 * ii * ii - 0.25 * jj + ii * jj};
    }
  }

  return bTri;
}

void check_patch_control_points(const GregoryPatchType& patch, const PatchCoordsVec& expected)
{
  for(int i = 0; i < GregoryPatchType::NPTS; ++i)
  {
    EXPECT_EQ(patch.getControlPoints()[i], expected[i]);
  }
}

void check_triangle_control_points(const GregoryTriangleType& triangle,
                                   const TriangleCoordsVec& expected)
{
  for(int i = 0; i < GregoryTriangleType::NPTS; ++i)
  {
    EXPECT_EQ(triangle.getControlPoints()[i], expected[i]);
  }
}

}  // namespace

//------------------------------------------------------------------------------
TEST(primal_gregorypatch, array_constructors)
{
  SLIC_INFO("Testing Gregory patch point array constructors");

  auto controlPoints = GregoryPatchType(make_sample_bezier_patch()).getControlPoints();
  const auto constControlPoints = controlPoints;

  {
    SCOPED_TRACE("Testing C-array constructor");
    GregoryPatchType patch(controlPoints.data());
    check_patch_control_points(patch, controlPoints);
  }

  {
    SCOPED_TRACE("Testing const C-array constructor");
    GregoryPatchType patch(constControlPoints.data());
    check_patch_control_points(patch, controlPoints);
  }

  {
    SCOPED_TRACE("Testing StackArray constructor");
    GregoryPatchType patch(controlPoints);
    check_patch_control_points(patch, controlPoints);
  }

  {
    SCOPED_TRACE("Testing ArrayView constructor");
    axom::ArrayView<PointType> view(controlPoints.data(), GregoryPatchType::NPTS);
    GregoryPatchType patch(view);
    check_patch_control_points(patch, controlPoints);
  }

  {
    SCOPED_TRACE("Testing const ArrayView constructor");
    axom::ArrayView<const PointType> view(constControlPoints.data(), GregoryPatchType::NPTS);
    GregoryPatchType patch(view);
    check_patch_control_points(patch, controlPoints);
  }
}

//------------------------------------------------------------------------------
TEST(primal_gregorypatch, corner_vector_constructor)
{
  SLIC_INFO("Testing Gregory patch corner and vector constructor");

  constexpr CoordType eps = 1e-12;
  const axom::StackArray<PointType, 4> corners = {
    PointType {0.0, 0.0, 0.0},
    PointType {2.0, 0.0, 0.2},
    PointType {2.0, 1.0, 0.5},
    PointType {0.0, 1.0, -0.2},
  };
  const axom::StackArray<VectorType, 4> normals = {
    VectorType {0.1, -0.2, 1.0},
    VectorType {-0.2, 0.1, 1.0},
    VectorType {0.1, 0.2, 1.0},
    VectorType {-0.1, -0.1, 1.0},
  };
  const axom::StackArray<PointType, 3> expected = {
    PointType {0.513413161974574, 0.509641339460992, -0.0236091294272693},
    PointType {1.21790965604773, 0.307819676781947, 0.118988027108825},
    PointType {1.02108651891162, 0.519192716424158, 0.127029550961066},
  };
  const axom::StackArray<axom::StackArray<CoordType, 2>, 3> params = {
    axom::StackArray<CoordType, 2> {0.25, 0.5},
    axom::StackArray<CoordType, 2> {0.6, 0.3},
    axom::StackArray<CoordType, 2> {0.5, 0.5},
  };

  const GregoryPatchType patch(axom::ArrayView<const PointType>(corners.data(), 4),
                               axom::ArrayView<const VectorType>(normals.data(), 4));
  for(int i = 0; i < 4; ++i)
  {
    EXPECT_EQ(patch.getCorner(i), corners[i]);
  }
  EXPECT_TRUE(patch.evaluate(0.0, 0.0).isNearlyEqual(corners[0], eps));
  EXPECT_TRUE(patch.evaluate(1.0, 0.0).isNearlyEqual(corners[1], eps));
  EXPECT_TRUE(patch.evaluate(1.0, 1.0).isNearlyEqual(corners[2], eps));
  EXPECT_TRUE(patch.evaluate(0.0, 1.0).isNearlyEqual(corners[3], eps));
  for(int i = 0; i < 3; ++i)
  {
    EXPECT_TRUE(patch.evaluate(params[i][0], params[i][1]).isNearlyEqual(expected[i], eps));
  }

  // The construction uses normal directions, not normal magnitudes,
  //  so the result should be the same regardles of normal scaling
  axom::StackArray<VectorType, 4> scaled_normals = normals;
  const CoordType scales[] = {2.0, 0.5, 3.0, 5.0};
  for(int i = 0; i < 4; ++i)
  {
    scaled_normals[i] *= scales[i];
  }
  const GregoryPatchType scaled_patch(axom::ArrayView<const PointType>(corners.data(), 4),
                                      axom::ArrayView<const VectorType>(scaled_normals.data(), 4));
  for(int i = 0; i < 3; ++i)
  {
    EXPECT_TRUE(scaled_patch.evaluate(params[i][0], params[i][1]).isNearlyEqual(expected[i], eps));
  }
}

//------------------------------------------------------------------------------
TEST(primal_gregorypatch, evaluate)
{
  SLIC_INFO("Testing Gregory patch evaluation");

  const BezierPatchType bPatch = make_sample_bezier_patch();
  const GregoryPatchType gPatch(bPatch);

  // A Gregory patch built from a Bezier patch reproduces its sampled geometry.
  const double uValues[] = {0.0, 0.1, 0.25, 0.3, 0.5, 0.7, 0.75, 0.8, 1.0};
  const double vValues[] = {0.0, 0.1, 0.25, 0.3, 0.5, 0.7, 0.75, 0.8, 1.0};

  for(double u : uValues)
  {
    for(double v : vValues)
    {
      const PointType gregoryPoint = gPatch.evaluate(u, v);
      const PointType bezierPoint = bPatch.evaluate(u, v);
      for(int dim = 0; dim < 3; ++dim)
      {
        EXPECT_NEAR(gregoryPoint[dim], bezierPoint[dim], 1e-12);
      }
    }
  }
}

TEST(primal_gregorypatch, to_bezier_patch)
{
  PatchCoordsVec controls = GregoryPatchType(make_sample_bezier_patch()).getControlPoints();
  controls[12][2] += 0.4;
  controls[17][0] -= 0.2;

  // Perturb the Gregory tangents to get a non-trivial rational conversion.
  const GregoryPatchType gregory(controls);
  const BezierPatchType bezier = gregory.toBezierPatch();
  ASSERT_EQ(bezier.getOrder_u(), 7);
  ASSERT_EQ(bezier.getOrder_v(), 7);
  ASSERT_TRUE(bezier.isValidBezier());
  EXPECT_TRUE(make_sample_bezier_patch().isValidBezier());
  BezierPatchType positive_corner = bezier;
  positive_corner.setWeight(0, 0, 1.0);
  EXPECT_TRUE(positive_corner.isValidBezier());

  const int weight_row[8] = {0, 630, 1155, 1449, 1449, 1155, 630, 0};
  // Converted boundary weights have the expected zero-corner profile.
  for(int j = 0; j <= 7; ++j)
  {
    EXPECT_NEAR(bezier.getWeight(0, j), weight_row[j] / 2205.0, 1e-14);
  }

  const double params[] = {0.0, 1e-5, 0.17, 0.43, 0.76, 1.0};
  // The rational patch matches Gregory evaluation across the domain.
  for(double u : params)
  {
    for(double v : params)
    {
      const PointType expected = gregory.evaluate(u, v);
      const PointType actual = bezier.evaluate(u, v);
      for(int d = 0; d < 3; ++d)
      {
        EXPECT_NEAR(actual[d], expected[d], 1e-10);
      }
    }
  }

  const double corners[4][2] = {{0, 0}, {1, 0}, {1, 1}, {0, 1}};
  // Both representations use the same first-derivative corner convention.
  for(const auto& corner : corners)
  {
    PointType g_eval, b_eval;
    VectorType g_du, g_dv, b_du, b_dv;
    gregory.evaluateFirstDerivatives(corner[0], corner[1], g_eval, g_du, g_dv);
    bezier.evaluateFirstDerivatives(corner[0], corner[1], b_eval, b_du, b_dv);
    for(int d = 0; d < 3; ++d)
    {
      EXPECT_NEAR(b_du[d], g_du[d], 1e-10);
      EXPECT_NEAR(b_dv[d], g_dv[d], 1e-10);
    }
  }

  for(double edge_param : {0.0, 1.0})
  {
    const auto edge_u = bezier.isocurve_u(edge_param);
    const auto edge_v = bezier.isocurve_v(edge_param);
    EXPECT_TRUE(edge_u.isValidBezier());
    EXPECT_TRUE(edge_v.isValidBezier());
    EXPECT_EQ(edge_u[0], bezier.evaluate(edge_param, 0.0));
    EXPECT_EQ(edge_u[bezier.getOrder_v()], bezier.evaluate(edge_param, 1.0));
    EXPECT_EQ(edge_v[0], bezier.evaluate(0.0, edge_param));
    EXPECT_EQ(edge_v[bezier.getOrder_u()], bezier.evaluate(1.0, edge_param));
  }
}

TEST(primal_gregorypatch, zero_weight_corner_split_at_boundary)
{
  const BezierPatchType bezier = GregoryPatchType(make_sample_bezier_patch()).toBezierPatch();
  const BezierPatchType invalid;
  BezierPatchType first, second;

  bezier.split_u(0.0, first, second);
  EXPECT_EQ(first, invalid);
  EXPECT_EQ(second, bezier);

  bezier.split_u(-0.1, first, second);
  EXPECT_EQ(first, invalid);
  EXPECT_EQ(second, bezier);

  bezier.split_u(1.0, first, second);
  EXPECT_EQ(first, bezier);
  EXPECT_EQ(second, invalid);

  bezier.split_v(0.0, first, second);
  EXPECT_EQ(first, invalid);
  EXPECT_EQ(second, bezier);

  bezier.split_v(1.0, first, second);
  EXPECT_EQ(first, bezier);
  EXPECT_EQ(second, invalid);

  bezier.split_v(1.1, first, second);
  EXPECT_EQ(first, bezier);
  EXPECT_EQ(second, invalid);
}

//------------------------------------------------------------------------------
TEST(primal_gregorypatch, derivatives)
{
  SLIC_INFO("Testing Gregory patch derivative evaluation");

  const BezierPatchType bPatch = make_sample_bezier_patch();
  const GregoryPatchType gPatch(bPatch);

  const double u = 0.25;
  const double v = 0.75;

  PointType gEval, bEval;
  VectorType gDu, gDv, bDu, bDv;
  VectorType gDuDu, gDvDv, gDuDv, bDuDu, bDvDv, bDuDv;

  gPatch.evaluateSecondDerivatives(u, v, gEval, gDu, gDv, gDuDu, gDvDv, gDuDv);
  bPatch.evaluateSecondDerivatives(u, v, bEval, bDu, bDv, bDuDu, bDvDv, bDuDv);

  // A Gregory patch made from Bezier data retains all first and second derivatives.
  for(int dim = 0; dim < 3; ++dim)
  {
    EXPECT_NEAR(gEval[dim], bEval[dim], 1e-12);
    EXPECT_NEAR(gPatch.du(u, v)[dim], bDu[dim], 1e-12);
    EXPECT_NEAR(gPatch.dv(u, v)[dim], bDv[dim], 1e-12);
    EXPECT_NEAR(gPatch.dudu(u, v)[dim], bDuDu[dim], 1e-12);
    EXPECT_NEAR(gPatch.dvdv(u, v)[dim], bDvDv[dim], 1e-12);
    EXPECT_NEAR(gPatch.dudv(u, v)[dim], bDuDv[dim], 1e-12);
    EXPECT_NEAR(gDu[dim], bDu[dim], 1e-12);
    EXPECT_NEAR(gDv[dim], bDv[dim], 1e-12);
    EXPECT_NEAR(gDuDu[dim], bDuDu[dim], 1e-12);
    EXPECT_NEAR(gDvDv[dim], bDvDv[dim], 1e-12);
    EXPECT_NEAR(gDuDv[dim], bDuDv[dim], 1e-12);
  }
}

TEST(primal_gregorypatch, corner_mixed_derivative_convention)
{
  const GregoryPatchType base(make_sample_bezier_patch());
  GregoryPatchType changed = base;
  changed.getTangent(0, 0)[2] += 2.0;

  PointType base_eval, changed_eval;
  VectorType base_du, base_dv, base_du_du, base_dv_dv, base_du_dv;
  VectorType changed_du, changed_dv, changed_du_du, changed_dv_dv, changed_du_dv;
  base.evaluateSecondDerivatives(0.0, 0.0, base_eval, base_du, base_dv, base_du_du, base_dv_dv, base_du_dv);
  changed.evaluateSecondDerivatives(0.0,
                                    0.0,
                                    changed_eval,
                                    changed_du,
                                    changed_dv,
                                    changed_du_du,
                                    changed_dv_dv,
                                    changed_du_dv);

  EXPECT_EQ(changed_eval, base_eval);
  for(int d = 0; d < 3; ++d)
  {
    EXPECT_NEAR(changed_du[d], base_du[d], 1e-12);
    EXPECT_NEAR(changed_dv[d], base_dv[d], 1e-12);
    EXPECT_NEAR(changed_du_du[d], base_du_du[d], 1e-12);
    EXPECT_NEAR(changed_dv_dv[d], base_dv_dv[d], 1e-12);
  }
  // B_1^3(u) B_1^3(v) contributes 9*u*v; midpoint Q shifts by half of 2.
  EXPECT_NEAR(changed_du_dv[2] - base_du_dv[2], 9.0, 1e-12);
}

//------------------------------------------------------------------------------
TEST(primal_gregorypatch, bounding_box)
{
  SLIC_INFO("Testing Gregory patch bounding box");

  const auto controlPoints = GregoryPatchType(make_sample_bezier_patch()).getControlPoints();
  GregoryPatchType patch(controlPoints);
  const auto bbox = patch.boundingBox();
  const auto obb = patch.orientedBoundingBox();

  for(int i = 0; i < GregoryPatchType::NPTS; ++i)
  {
    EXPECT_TRUE(bbox.contains(controlPoints[i]));
    EXPECT_TRUE(obb.contains(controlPoints[i]));
  }
}

//------------------------------------------------------------------------------
TEST(primal_gregorytriangle, array_constructors)
{
  SLIC_INFO("Testing Gregory triangle point array constructors");

  auto controlPoints = GregoryTriangleType(make_sample_bezier_triangle()).getControlPoints();
  const auto constControlPoints = controlPoints;

  {
    SCOPED_TRACE("Testing C-array constructor");
    GregoryTriangleType triangle(controlPoints.data());
    check_triangle_control_points(triangle, controlPoints);
  }

  {
    SCOPED_TRACE("Testing const C-array constructor");
    GregoryTriangleType triangle(constControlPoints.data());
    check_triangle_control_points(triangle, controlPoints);
  }

  {
    SCOPED_TRACE("Testing StackArray constructor");
    GregoryTriangleType triangle(controlPoints);
    check_triangle_control_points(triangle, controlPoints);
  }

  {
    SCOPED_TRACE("Testing ArrayView constructor");
    axom::ArrayView<PointType> view(controlPoints.data(), GregoryTriangleType::NPTS);
    GregoryTriangleType triangle(view);
    check_triangle_control_points(triangle, controlPoints);
  }

  {
    SCOPED_TRACE("Testing const ArrayView constructor");
    axom::ArrayView<const PointType> view(constControlPoints.data(), GregoryTriangleType::NPTS);
    GregoryTriangleType triangle(view);
    check_triangle_control_points(triangle, controlPoints);
  }
}

//------------------------------------------------------------------------------
TEST(primal_gregorytriangle, counterclockwise_control_net)
{
  const BezierTriangleType bezier = make_sample_bezier_triangle();
  const TriangleCoordsVec expected = {bezier(0, 0),
                                      bezier(4, 0),
                                      bezier(0, 4),
                                      bezier(3, 1),
                                      bezier(2, 2),
                                      bezier(1, 3),
                                      bezier(0, 3),
                                      bezier(0, 2),
                                      bezier(0, 1),
                                      bezier(1, 0),
                                      bezier(2, 0),
                                      bezier(3, 0),
                                      bezier(2, 1),
                                      bezier(1, 2),
                                      bezier(1, 2),
                                      bezier(1, 1),
                                      bezier(1, 1),
                                      bezier(2, 1)};

  const GregoryTriangleType triangle(bezier);
  check_triangle_control_points(triangle, expected);

  const GregoryTriangleType from_array(expected);
  const CoordType params[3][2] = {{0.0, 0.0}, {0.2, 0.3}, {1.0, 0.0}};
  for(const auto& param : params)
  {
    EXPECT_TRUE(from_array.evaluate(param[0], param[1])
                  .isNearlyEqual(bezier.evaluate(param[0], param[1]), 1e-12));
  }
}

//------------------------------------------------------------------------------
TEST(primal_gregorytriangle, corner_vector_constructor)
{
  SLIC_INFO("Testing Gregory triangle corner and vector constructor");

  constexpr CoordType eps = 1e-12;
  const axom::StackArray<PointType, 3> corners = {
    PointType {0.0, 0.0, 0.0},
    PointType {2.0, 0.0, 0.2},
    PointType {0.0, 1.0, -0.3},
  };
  const axom::StackArray<VectorType, 3> normals = {
    VectorType {0.1, -0.2, 1.0},
    VectorType {-0.2, 0.1, 1.0},
    VectorType {0.2, 0.1, 1.0},
  };
  const axom::StackArray<axom::StackArray<CoordType, 2>, 3> params = {
    axom::StackArray<CoordType, 2> {0.2, 0.3},
    axom::StackArray<CoordType, 2> {0.5, 0.2},
    axom::StackArray<CoordType, 2> {1.0 / 3.0, 1.0 / 3.0},
  };

  const GregoryTriangleType triangle(axom::ArrayView<const PointType>(corners.data(), 3),
                                     axom::ArrayView<const VectorType>(normals.data(), 3));
  EXPECT_TRUE(triangle.evaluate(0.0, 0.0).isNearlyEqual(corners[0], eps));
  EXPECT_TRUE(triangle.evaluate(1.0, 0.0).isNearlyEqual(corners[1], eps));
  EXPECT_TRUE(triangle.evaluate(0.0, 1.0).isNearlyEqual(corners[2], eps));

  EXPECT_EQ(triangle.getCorner(0), corners[0]);
  EXPECT_EQ(triangle.getCorner(1), corners[1]);
  EXPECT_EQ(triangle.getCorner(2), corners[2]);
  EXPECT_EQ(triangle.getBoundaryPoint(0, 0), corners[1]);
  EXPECT_EQ(triangle.getBoundaryPoint(0, 4), corners[2]);
  EXPECT_EQ(triangle.getBoundaryPoint(1, 0), corners[2]);
  EXPECT_EQ(triangle.getBoundaryPoint(1, 4), corners[0]);
  EXPECT_EQ(triangle.getBoundaryPoint(2, 0), corners[0]);
  EXPECT_EQ(triangle.getBoundaryPoint(2, 4), corners[1]);
  // The construction uses normal directions, not normal magnitudes,
  //  so the result should be the same regardles of normal scaling
  axom::StackArray<VectorType, 3> scaled_normals = normals;
  const CoordType scales[] = {2.0, 0.5, 3.0};
  for(int i = 0; i < 3; ++i)
  {
    scaled_normals[i] *= scales[i];
  }
  const GregoryTriangleType scaled_triangle(
    axom::ArrayView<const PointType>(corners.data(), 3),
    axom::ArrayView<const VectorType>(scaled_normals.data(), 3));
  for(int i = 0; i < 3; ++i)
  {
    EXPECT_TRUE(scaled_triangle.evaluate(params[i][0], params[i][1])
                  .isNearlyEqual(triangle.evaluate(params[i][0], params[i][1]), eps));
  }
}

TEST(primal_gregorytriangle, vertex_winding_matches_surface_normal)
{
  BezierTriangleType planar(4);
  for(int i = 0; i <= 4; ++i)
  {
    for(int j = 0; j <= 4 - i; ++j)
    {
      planar(i, j) = PointType {i / 4.0, j / 4.0, 0.0};
    }
  }

  const GregoryTriangleType surface(planar);
  // The vertex triangle and the surface derivative use the same orientation.
  const primal::Triangle<double, 3> vertices(surface.getVertex(0),
                                             surface.getVertex(1),
                                             surface.getVertex(2));
  const auto triangle_normal = vertices.normal();
  EXPECT_GT(triangle_normal.dot(surface.normal(0.25, 0.25)), 0.0);
  EXPECT_GT(triangle_normal.dot(surface.normal(0.0, 0.0)), 0.0);
  EXPECT_GT(triangle_normal.dot(planar.normal(0.25, 0.25)), 0.0);
}

//------------------------------------------------------------------------------
TEST(primal_gregorytriangle, evaluate)
{
  SLIC_INFO("Testing Gregory triangle evaluation");

  const BezierTriangleType bTri = make_sample_bezier_triangle();
  const GregoryTriangleType gTri(bTri);

  // Boundary and interior samples reproduce the source Bezier triangle.
  const CoordType tValues[] = {0.0, 0.1, 0.25, 0.3, 0.5, 0.7, 0.75, 0.8, 1.0};
  for(CoordType u = 0.0; u <= 1.0; u += 0.25)
  {
    for(const CoordType v : tValues)
    {
      if(u + v <= 1.0)
      {
        const PointType gregoryPoint = gTri.evaluate(u, v);
        const PointType bezierPoint = bTri.evaluate(u, v);
        for(int dim = 0; dim < 3; ++dim)
        {
          EXPECT_NEAR(gregoryPoint[dim], bezierPoint[dim], 1e-12);
        }
      }
    }
  }
}

TEST(primal_gregorytriangle, to_bezier_triangle)
{
  TriangleCoordsVec controls = GregoryTriangleType(make_sample_bezier_triangle()).getControlPoints();
  controls[12][2] += 0.3;
  controls[16][0] -= 0.2;
  // Perturbed tangent points test conversion beyond a polynomial triangle.
  const GregoryTriangleType gregory(controls);
  const BezierTriangleType bezier = gregory.toBezierTriangle();
  ASSERT_EQ(bezier.getOrder(), 7);
  ASSERT_TRUE(bezier.isValidBezier());
  EXPECT_TRUE(make_sample_bezier_triangle().isValidBezier());
  BezierTriangleType positive_corner = bezier;
  positive_corner.setWeight(0, 0, 1.0);
  EXPECT_TRUE(positive_corner.isValidBezier());

  const int weight_row[8] = {0, 15, 25, 30, 30, 25, 15, 0};
  // Each boundary row reaches zero only at its vertices.
  for(int j = 0; j <= 7; ++j)
  {
    EXPECT_NEAR(bezier.getWeight(0, j), weight_row[j] / 105.0, 1e-14);
  }

  const double params[7][2] =
    {{0, 0}, {1, 0}, {0, 1}, {0.1, 0.2}, {0.33, 0.27}, {1e-5, 1e-5}, {0.75, 0.2}};
  // Rational conversion agrees with Gregory evaluation at vertices and inside.
  for(const auto& p : params)
  {
    const PointType expected = gregory.evaluate(p[0], p[1]);
    const PointType actual = bezier.evaluate(p[0], p[1]);
    for(int d = 0; d < 3; ++d)
    {
      EXPECT_NEAR(actual[d], expected[d], 1e-10);
    }
  }

  const double vertices[3][2] = {{0, 0}, {1, 0}, {0, 1}};
  for(const auto& vertex : vertices)
  {
    PointType g_eval, b_eval;
    VectorType g_du, g_dv, b_du, b_dv;
    gregory.evaluateFirstDerivatives(vertex[0], vertex[1], g_eval, g_du, g_dv);
    bezier.evaluateFirstDerivatives(vertex[0], vertex[1], b_eval, b_du, b_dv);
    for(int d = 0; d < 3; ++d)
    {
      EXPECT_NEAR(b_du[d], g_du[d], 1e-10);
      EXPECT_NEAR(b_dv[d], g_dv[d], 1e-10);
    }
  }

  EXPECT_TRUE(bezier.getEdge(0).isValidBezier());
  EXPECT_TRUE(bezier.getEdge(1).isValidBezier());
  EXPECT_TRUE(bezier.getEdge(2).isValidBezier());
  BezierTriangleType t0, t1, t2, t3;
  // All four pieces remain valid after splitting zero-weight vertices.
  bezier.uniformSplit(t0, t1, t2, t3);
  EXPECT_TRUE(t0.isValidBezier());
  EXPECT_TRUE(t1.isValidBezier());
  EXPECT_TRUE(t2.isValidBezier());
  EXPECT_TRUE(t3.isValidBezier());

  BezierTriangleType resized = bezier;
  resized.setOrder(1);
  EXPECT_FALSE(resized.isValidBezier());

  BezierTriangleType invalid = bezier;
  invalid.getWeights()[1] = 0.0;
  EXPECT_FALSE(invalid.isValidBezier());  // Adjacent to a zero-weight vertex.
  invalid = bezier;
  invalid.getWeights()[2] = 0.0;
  EXPECT_TRUE(invalid.isValidBezier());  // Other nonvertex zeros are allowed.
  invalid = bezier;
  invalid.getWeights()[1] = -1.0;
  EXPECT_FALSE(invalid.isValidBezier());
}

//------------------------------------------------------------------------------
TEST(primal_gregorytriangle, derivatives)
{
  SLIC_INFO("Testing Gregory triangle derivative evaluation");

  const BezierTriangleType bTri = make_sample_bezier_triangle();
  const GregoryTriangleType gTri(bTri);

  const CoordType u = 0.25;
  const CoordType v = 0.35;

  PointType gEval, bEval;
  VectorType gDu, gDv, bDu, bDv;
  VectorType gDuDu, gDvDv, gDuDv, bDuDu, bDvDv, bDuDv;

  gTri.evaluateSecondDerivatives(u, v, gEval, gDu, gDv, gDuDu, gDvDv, gDuDv);
  bTri.evaluateSecondDerivatives(u, v, bEval, bDu, bDv, bDuDu, bDvDv, bDuDv);

  // Polynomial Gregory construction preserves both first and second derivatives.
  for(int dim = 0; dim < 3; ++dim)
  {
    EXPECT_NEAR(gEval[dim], bEval[dim], 1e-12);
    EXPECT_NEAR(gTri.du(u, v)[dim], bDu[dim], 1e-12);
    EXPECT_NEAR(gTri.dv(u, v)[dim], bDv[dim], 1e-12);
    EXPECT_NEAR(gTri.dudu(u, v)[dim], bDuDu[dim], 1e-12);
    EXPECT_NEAR(gTri.dvdv(u, v)[dim], bDvDv[dim], 1e-12);
    EXPECT_NEAR(gTri.dudv(u, v)[dim], bDuDv[dim], 1e-12);
    EXPECT_NEAR(gDu[dim], bDu[dim], 1e-12);
    EXPECT_NEAR(gDv[dim], bDv[dim], 1e-12);
    EXPECT_NEAR(gDuDu[dim], bDuDu[dim], 1e-12);
    EXPECT_NEAR(gDvDv[dim], bDvDv[dim], 1e-12);
    EXPECT_NEAR(gDuDv[dim], bDuDv[dim], 1e-12);
  }
}

TEST(primal_gregorytriangle, corner_second_derivative_convention)
{
  const GregoryTriangleType base(make_sample_bezier_triangle());

  // Each tangent pair has an undefined blend at one vertex. Raising one tangent
  // by 2 raises the midpoint by 1; the expected Hessian changes follow from
  // the corresponding quartic interior Bernstein basis.
  const CoordType corners[3][2] = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};
  const int tangent_edges[3] = {2, 0, 1};
  const CoordType expected_dudu[3] = {0.0, 0.0, -24.0};
  const CoordType expected_dvdv[3] = {0.0, -24.0, 0.0};
  const CoordType expected_dudv[3] = {12.0, -12.0, -12.0};

  for(int corner = 0; corner < 3; ++corner)
  {
    GregoryTriangleType changed = base;
    changed.getTangent(tangent_edges[corner], 0)[2] += 2.0;

    PointType base_eval, changed_eval;
    VectorType base_du, base_dv, base_dudu, base_dvdv, base_dudv;
    VectorType changed_du, changed_dv, changed_dudu, changed_dvdv, changed_dudv;
    base.evaluateSecondDerivatives(corners[corner][0],
                                   corners[corner][1],
                                   base_eval,
                                   base_du,
                                   base_dv,
                                   base_dudu,
                                   base_dvdv,
                                   base_dudv);
    changed.evaluateSecondDerivatives(corners[corner][0],
                                      corners[corner][1],
                                      changed_eval,
                                      changed_du,
                                      changed_dv,
                                      changed_dudu,
                                      changed_dvdv,
                                      changed_dudv);

    EXPECT_EQ(changed_eval, base_eval);
    for(int d = 0; d < 3; ++d)
    {
      const CoordType z_scale = (d == 2) ? 1.0 : 0.0;
      EXPECT_NEAR(changed_du[d] - base_du[d], 0.0, 1e-12);
      EXPECT_NEAR(changed_dv[d] - base_dv[d], 0.0, 1e-12);
      EXPECT_NEAR(changed_dudu[d] - base_dudu[d], z_scale * expected_dudu[corner], 1e-12);
      EXPECT_NEAR(changed_dvdv[d] - base_dvdv[d], z_scale * expected_dvdv[corner], 1e-12);
      EXPECT_NEAR(changed_dudv[d] - base_dudv[d], z_scale * expected_dudv[corner], 1e-12);
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_gregorytriangle, finite_difference_first_derivatives)
{
  SLIC_INFO("Testing Gregory triangle first derivatives with finite differences");

  constexpr CoordType h = 1e-7;
  constexpr CoordType tol = 5e-5;

  const axom::StackArray<PointType, 3> corners = {
    PointType {0.0, 0.0, 0.0},
    PointType {1.0, 0.0, 0.2},
    PointType {0.0, 1.0, -0.1},
  };

  const axom::StackArray<VectorType, 3> normals = {
    VectorType {0.0, 0.0, 1.0},
    VectorType {0.0, 0.0, 1.0},
    VectorType {0.0, 0.0, 1.0},
  };

  GregoryTriangleType triangle(axom::ArrayView<const PointType>(corners.data(), 3),
                               axom::ArrayView<const VectorType>(normals.data(), 3));

  const CoordType u0 = 0.21;
  const CoordType v0 = 0.27;

  PointType eval;
  VectorType Du, Dv;
  triangle.evaluateFirstDerivatives(u0, v0, eval, Du, Dv);

  const PointType fp_u = triangle.evaluate(u0 + h, v0);
  const PointType fm_u = triangle.evaluate(u0 - h, v0);
  const PointType fp_v = triangle.evaluate(u0, v0 + h);
  const PointType fm_v = triangle.evaluate(u0, v0 - h);

  const VectorType Du_fd(fm_u, fp_u);
  const VectorType Dv_fd(fm_v, fp_v);

  for(int d = 0; d < 3; ++d)
  {
    EXPECT_NEAR(Du[d], Du_fd[d] / (2 * h), tol);
    EXPECT_NEAR(Dv[d], Dv_fd[d] / (2 * h), tol);
  }
}

//------------------------------------------------------------------------------
TEST(primal_gregorytriangle, finite_difference_second_derivatives)
{
  SLIC_INFO("Testing Gregory triangle second derivatives with finite differences");

  constexpr CoordType h = 1e-5;
  constexpr CoordType tol = 1e-4;

  const axom::StackArray<PointType, 3> corners = {
    PointType {0.0, 0.0, 0.0},
    PointType {1.2, 0.1, 0.3},
    PointType {-0.1, 1.1, -0.2},
  };

  const axom::StackArray<VectorType, 3> normals = {
    VectorType {0.0, 0.0, 1.0},
    VectorType {0.2, 0.1, 1.0},
    VectorType {-0.1, 0.2, 1.0},
  };

  GregoryTriangleType triangle(axom::ArrayView<const PointType>(corners.data(), 3),
                               axom::ArrayView<const VectorType>(normals.data(), 3));

  const CoordType u0 = 0.23;
  const CoordType v0 = 0.31;

  PointType eval;
  VectorType Du, Dv, DuDu, DvDv, DuDv;
  triangle.evaluateSecondDerivatives(u0, v0, eval, Du, Dv, DuDu, DvDv, DuDv);

  PointType eval_pu, eval_mu, eval_pv, eval_mv;
  VectorType Du_pu, Dv_pu, Du_mu, Dv_mu;
  VectorType Du_pv, Dv_pv, Du_mv, Dv_mv;
  triangle.evaluateFirstDerivatives(u0 + h, v0, eval_pu, Du_pu, Dv_pu);
  triangle.evaluateFirstDerivatives(u0 - h, v0, eval_mu, Du_mu, Dv_mu);
  triangle.evaluateFirstDerivatives(u0, v0 + h, eval_pv, Du_pv, Dv_pv);
  triangle.evaluateFirstDerivatives(u0, v0 - h, eval_mv, Du_mv, Dv_mv);

  for(int d = 0; d < 3; ++d)
  {
    EXPECT_NEAR(triangle.dudu(u0, v0)[d], DuDu[d], tol);
    EXPECT_NEAR(triangle.dvdv(u0, v0)[d], DvDv[d], tol);
    EXPECT_NEAR(triangle.dudv(u0, v0)[d], DuDv[d], tol);

    EXPECT_NEAR(DuDu[d], (Du_pu[d] - Du_mu[d]) / (2 * h), tol);
    EXPECT_NEAR(DvDv[d], (Dv_pv[d] - Dv_mv[d]) / (2 * h), tol);
    EXPECT_NEAR(DuDv[d], (Du_pv[d] - Du_mv[d]) / (2 * h), tol);
    EXPECT_NEAR(DuDv[d], (Dv_pu[d] - Dv_mu[d]) / (2 * h), tol);
  }
}

//------------------------------------------------------------------------------
TEST(primal_gregorytriangle, bounding_box)
{
  SLIC_INFO("Testing Gregory triangle bounding box");

  const auto controlPoints = GregoryTriangleType(make_sample_bezier_triangle()).getControlPoints();
  GregoryTriangleType triangle(controlPoints);
  const auto bbox = triangle.boundingBox();
  const auto obb = triangle.orientedBoundingBox();

  // Both boxes must contain every stored Gregory control point.
  for(int i = 0; i < GregoryTriangleType::NPTS; ++i)
  {
    EXPECT_TRUE(bbox.contains(controlPoints[i]));
    EXPECT_TRUE(obb.contains(controlPoints[i]));
  }
}
