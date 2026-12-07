// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*! 
 * \file primal_nurbs_patch.cpp
 * \brief This file tests primal's NURBS patch functionality
 */

#include "gtest/gtest.h"

#include "axom/slic.hpp"
#include "axom/fmt.hpp"

#include "axom/primal/geometry/BezierCurve.hpp"
#include "axom/primal/geometry/BezierPatch.hpp"
#include "axom/primal/geometry/NURBSPatch.hpp"
#include "axom/primal/operators/squared_distance.hpp"

#include "axom/core/numerics/matvecops.hpp"

#include <cmath>

namespace primal = axom::primal;

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, sizing_constructors)
{
  constexpr int DIM = 3;
  using CoordType = double;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  auto check_patch =
    [=](const NURBSPatchType& nPatch, int deg_u, int deg_v, int npts_u, int npts_v, bool expect_empty) {
      EXPECT_EQ(!expect_empty, nPatch.getKnots_u().isValid());
      EXPECT_EQ(!expect_empty, nPatch.getKnots_v().isValid());
      EXPECT_EQ(!expect_empty, nPatch.isValidNURBS());

      EXPECT_EQ(deg_u, nPatch.getDegree_u());
      EXPECT_EQ(deg_v, nPatch.getDegree_v());

      EXPECT_EQ(deg_u + 1, nPatch.getOrder_u());
      EXPECT_EQ(deg_v + 1, nPatch.getOrder_v());

      EXPECT_EQ(npts_u, nPatch.getControlPoints().shape()[0]);
      EXPECT_EQ(npts_v, nPatch.getControlPoints().shape()[1]);
      EXPECT_EQ(npts_u * npts_v, nPatch.getControlPoints().size());

      EXPECT_EQ(npts_u + deg_u + 1, nPatch.getKnots_u().getArray().size());
      EXPECT_EQ(npts_v + deg_v + 1, nPatch.getKnots_v().getArray().size());

      EXPECT_FALSE(nPatch.isRational());
    };

  {
    SCOPED_TRACE("Default NURBS Patch constructor ");
    NURBSPatchType nPatch;
    check_patch(nPatch, -1, -1, 0, 0, true);
  }

  {
    SCOPED_TRACE("Empty NURBS Patch constructor ");
    NURBSPatchType nPatch(-1, -1);
    check_patch(nPatch, -1, -1, 0, 0, true);
  }

  for(int deg_u = 0; deg_u < 5; ++deg_u)
  {
    for(int deg_v = 0; deg_v < 5; ++deg_v)
    {
      {
        SCOPED_TRACE(
          axom::fmt::format("NURBS Patch constructor with deg_u={}, deg_v={}", deg_u, deg_v));
        NURBSPatchType patch = NURBSPatchType(deg_u, deg_v);
        check_patch(patch, deg_u, deg_v, deg_u + 1, deg_v + 1, false);
      }

      for(int npts_u = deg_u + 1; npts_u < deg_u + 5; ++npts_u)
      {
        for(int npts_v = deg_v + 1; npts_v < deg_v + 5; ++npts_v)
        {
          SCOPED_TRACE(axom::fmt::format(
            "NURBS Patch constructor with npts_u={}, npts_v={}, deg_u={}, deg_v={}",
            npts_u,
            npts_v,
            deg_u,
            deg_v));
          NURBSPatchType nPatch(npts_u, npts_v, deg_u, deg_v);
          check_patch(nPatch, deg_u, deg_v, npts_u, npts_v, false);
        }
      }
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, bezier_constructors)
{
  constexpr int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  constexpr int ord_u = 2;
  constexpr int ord_v = 3;

  // clang-format off
  axom::Array<PointType> controlPoints {
    PointType {0.0, 0.0, 0.0}, PointType {0.0, 1.0,  1.0}, PointType {0.0, 2.0,  2.0},
    PointType {1.0, 0.0, 3.0}, PointType {1.0, 1.0,  4.0}, PointType {1.0, 2.0,  5.0},
    PointType {2.0, 0.0, 6.0}, PointType {2.0, 1.0,  7.0}, PointType {2.0, 2.0,  8.0},
    PointType {3.0, 0.0, 9.0}, PointType {3.0, 1.0, 10.0}, PointType {3.0, 2.0, 11.0}};

  axom::Array<double> weights { 0.009,  1.019,  2.029, 
                                3.109,  4.119,  5.129, 
                                6.209,  7.219,  8.229, 
                                9.309, 10.319, 11.329};
  // clang-format on

  primal::BezierPatch<double, DIM> nBez(controlPoints, ord_u, ord_v);
  EXPECT_FALSE(nBez.isRational());

  primal::BezierPatch<double, DIM> rBez(controlPoints, weights, ord_u, ord_v);
  EXPECT_TRUE(rBez.isRational());

  for(const auto& bez : {nBez, rBez})
  {
    NURBSPatchType patch(bez);
    EXPECT_TRUE(patch.isValidNURBS());
    EXPECT_EQ(patch.isRational(), bez.isRational());

    EXPECT_EQ(ord_u, patch.getDegree_u());
    EXPECT_EQ(ord_v, patch.getDegree_v());
    EXPECT_EQ(ord_u + 1, patch.getOrder_u());
    EXPECT_EQ(ord_v + 1, patch.getOrder_v());
    EXPECT_EQ(ord_u + 1, patch.getNumControlPoints_u());
    EXPECT_EQ(ord_v + 1, patch.getNumControlPoints_v());
    EXPECT_EQ(controlPoints.size(), patch.getControlPoints().size());
    EXPECT_EQ(bez.getControlPoints().size(), patch.getControlPoints().size());

    for(int p = 0; p < ord_u + 1; ++p)
    {
      for(int q = 0; q < ord_v + 1; ++q)
      {
        EXPECT_EQ(patch(p, q), bez(p, q));
        if(patch.isRational())
        {
          EXPECT_EQ(patch.getWeight(p, q), bez.getWeight(p, q));
        }
      }
    }

    constexpr int nkts_u = 2 * (ord_u + 1);
    constexpr int nkts_v = 2 * (ord_v + 1);

    EXPECT_EQ(nkts_u, patch.getNumKnots_u());
    EXPECT_EQ(nkts_v, patch.getNumKnots_v());

    for(int k_u = 0; k_u < ord_u + 1; ++k_u)
    {
      patch.getKnots_u()[k_u] = 0.;
      patch.getKnots_u()[nkts_u - k_u - 1] = 1.;
    }

    for(int k_v = 0; k_v < ord_v + 1; ++k_v)
    {
      patch.getKnots_v()[k_v] = 0.;
      patch.getKnots_v()[nkts_v - k_v - 1] = 1.;
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, knotless_array_constructors)
{
  constexpr int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  SLIC_INFO("Testing point array constructor");

  constexpr int degree_u = 2;
  constexpr int degree_v = 1;

  constexpr int npts_u = 3;
  constexpr int npts_v = 4;

  // clang-format off
  // Construct from C-style arrays
  PointType controlPoints[12] = {
    PointType {0.0, 0.0, 0.0}, PointType {0.0, 1.0,  1.0}, PointType {0.0, 2.0, 2.0},
    PointType {1.0, 0.0, 3.0}, PointType {1.0, 1.0,  4.0}, PointType {1.0, 2.0, 5.0},
    PointType {2.0, 0.0, 6.0}, PointType {2.0, 1.0,  7.0}, PointType {2.0, 2.0, 8.0},
    PointType {3.0, 0.0, 9.0}, PointType {3.0, 1.0, 10.0}, PointType {3.0, 2.0, 11.0}};

  CoordType weights[12] = { 0.009,  1.019,  2.029, 
                            3.109,  4.119,  5.129, 
                            6.209,  7.219,  8.229, 
                            9.309, 10.319, 11.329};
  // clang-format on

  auto check_patch = [=](const NURBSPatchType& patch,
                         int deg_u,
                         int deg_v,
                         int expected_npts_u,
                         int expected_npts_v,
                         bool expect_rational) {
    EXPECT_EQ(deg_u, patch.getDegree_u());
    EXPECT_EQ(deg_v, patch.getDegree_v());

    EXPECT_EQ(expected_npts_u, patch.getControlPoints().shape()[0]);
    EXPECT_EQ(expected_npts_v, patch.getControlPoints().shape()[1]);
    EXPECT_EQ(expected_npts_u * expected_npts_v, patch.getControlPoints().size());

    EXPECT_EQ(expected_npts_u + deg_u + 1, patch.getKnots_u().getArray().size());
    EXPECT_EQ(expected_npts_v + deg_v + 1, patch.getKnots_v().getArray().size());

    if(expect_rational)
    {
      EXPECT_EQ(npts_u, patch.getWeights().shape()[0]);
      EXPECT_EQ(npts_v, patch.getWeights().shape()[1]);
      EXPECT_EQ(npts_u * npts_v, patch.getWeights().size());
    }
    else
    {
      EXPECT_TRUE(patch.getWeights().empty());
    }

    int idx = 0;
    for(int u = 0; u < npts_u; ++u)
    {
      for(int v = 0; v < npts_v; ++v, ++idx)
      {
        EXPECT_EQ(patch(u, v), controlPoints[idx]);
        if(expect_rational)
        {
          EXPECT_EQ(patch.getWeight(u, v), weights[idx]);
        }
      }
    }
  };

  // test C-array constructors
  {
    NURBSPatchType nPatch(controlPoints, npts_u, npts_v, degree_u, degree_v);
    check_patch(nPatch, degree_u, degree_v, npts_u, npts_v, false);

    NURBSPatchType wPatch(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);
    check_patch(wPatch, degree_u, degree_v, npts_u, npts_v, true);
  }

  // test 1D axom::Array constructors
  {
    axom::Array<PointType> cp;
    cp.assign(std::begin(controlPoints), std::end(controlPoints));

    axom::Array<double> w;
    w.assign(std::begin(weights), std::end(weights));

    NURBSPatchType nPatch(cp, npts_u, npts_v, degree_u, degree_v);
    check_patch(nPatch, degree_u, degree_v, npts_u, npts_v, false);

    NURBSPatchType wPatch(cp, w, npts_u, npts_v, degree_u, degree_v);
    check_patch(wPatch, degree_u, degree_v, npts_u, npts_v, true);
  }

  // test 2D axom::Array constructors
  {
    axom::Array<PointType, 2> controlPointsArray2D(npts_u, npts_v);
    axom::Array<double, 2> weightsArray2D(npts_u, npts_v);

    int idx = 0;
    for(int p = 0; p < npts_u; ++p)
    {
      for(int q = 0; q < npts_v; ++q, ++idx)
      {
        controlPointsArray2D(p, q) = controlPoints[idx];
        weightsArray2D(p, q) = weights[idx];
      }
    }

    NURBSPatchType nPatch(controlPointsArray2D, degree_u, degree_v);
    check_patch(nPatch, degree_u, degree_v, npts_u, npts_v, false);

    NURBSPatchType wPatch(controlPointsArray2D, weightsArray2D, degree_u, degree_v);
    check_patch(wPatch, degree_u, degree_v, npts_u, npts_v, true);

    NURBSPatchType nPatch_vw(controlPointsArray2D.view(), degree_u, degree_v);
    check_patch(nPatch_vw, degree_u, degree_v, npts_u, npts_v, false);

    NURBSPatchType wPatch_vw(controlPointsArray2D.view(), weightsArray2D.view(), degree_u, degree_v);
    check_patch(wPatch_vw, degree_u, degree_v, npts_u, npts_v, true);
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, knot_array_constructor)
{
  constexpr int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;
  using KnotVectorType = primal::KnotVector<CoordType>;

  SLIC_INFO("Testing knot array constructor");

  constexpr int degree_u = 1;
  constexpr int degree_v = 1;

  constexpr int npts_u = 3;
  constexpr int npts_v = 3;

  // clang-format off
  PointType controlPoints[npts_u * npts_v] = {
    PointType {0.0, 0.0, 1.0}, PointType {0.0, 1.0,  0.0}, PointType {0.0, 2.0, 0.0},
    PointType {1.0, 0.0, 0.0}, PointType {1.0, 1.0, -1.0}, PointType {1.0, 2.0, 0.0},
    PointType {2.0, 0.0, 0.0}, PointType {2.0, 1.0,  0.0}, PointType {2.0, 2.0, 1.0}};

  CoordType weights[npts_u * npts_v] = {1.0, 2.0, 3.0, 
                                        2.0, 3.0, 4.0, 
                                        3.0, 4.0, 5.0};
  // clang-format on

  double knots_u[npts_u + degree_u + 1] = {0.0, 0.0, 0.5, 1.0, 1.0};
  double knots_v[npts_v + degree_v + 1] = {0.0, 0.0, 0.5, 1.0, 1.0};

  auto check_patch = [=](const NURBSPatchType& patch,
                         int deg_u,
                         int deg_v,
                         int expected_npts_u,
                         int expected_npts_v,
                         bool expect_rational) {
    EXPECT_EQ(deg_u, patch.getDegree_u());
    EXPECT_EQ(deg_v, patch.getDegree_v());

    EXPECT_EQ(expected_npts_u, patch.getControlPoints().shape()[0]);
    EXPECT_EQ(expected_npts_v, patch.getControlPoints().shape()[1]);
    EXPECT_EQ(expected_npts_u * expected_npts_v, patch.getControlPoints().size());

    EXPECT_EQ(expected_npts_u + deg_u + 1, patch.getKnots_u().getArray().size());
    EXPECT_EQ(expected_npts_v + deg_v + 1, patch.getKnots_v().getArray().size());

    if(expect_rational)
    {
      EXPECT_EQ(npts_u, patch.getWeights().shape()[0]);
      EXPECT_EQ(npts_v, patch.getWeights().shape()[1]);
      EXPECT_EQ(npts_u * npts_v, patch.getWeights().size());
    }
    else
    {
      EXPECT_TRUE(patch.getWeights().empty());
    }

    int idx = 0;
    for(int u = 0; u < npts_u; ++u)
    {
      for(int v = 0; v < npts_v; ++v, ++idx)
      {
        EXPECT_EQ(patch(u, v), controlPoints[idx]);
        if(expect_rational)
        {
          EXPECT_EQ(patch.getWeight(u, v), weights[idx]);
        }
      }
    }
  };

  // test from C-style arrays
  {
    NURBSPatchType nPatch(controlPoints,
                          npts_u,
                          npts_v,
                          knots_u,
                          npts_u + degree_u + 1,
                          knots_v,
                          npts_v + degree_v + 1);
    check_patch(nPatch, degree_u, degree_v, npts_u, npts_v, false);

    NURBSPatchType wPatch(controlPoints,
                          weights,
                          npts_u,
                          npts_v,
                          knots_u,
                          npts_u + degree_u + 1,
                          knots_v,
                          npts_v + degree_v + 1);
    check_patch(wPatch, degree_u, degree_v, npts_u, npts_v, true);
  }

  // test with 1D axom::Arrays
  {
    axom::Array<PointType> cp_arr;
    cp_arr.assign(std::begin(controlPoints), std::end(controlPoints));
    axom::Array<double> w_arr;
    w_arr.assign(std::begin(weights), std::end(weights));

    axom::Array<double> knot_arr_u;
    knot_arr_u.assign(std::begin(knots_u), std::end(knots_u));
    axom::Array<double> knot_arr_v;
    knot_arr_v.assign(std::begin(knots_v), std::end(knots_v));

    KnotVectorType knotvec_u(knot_arr_u, degree_u);
    KnotVectorType knotvec_v(knot_arr_v, degree_v);

    {
      SCOPED_TRACE("Testing 1D array constructors with 1D array of knots");

      NURBSPatchType nPatch(cp_arr, npts_u, npts_v, knot_arr_u, knot_arr_v);
      check_patch(nPatch, degree_u, degree_v, npts_u, npts_v, false);

      NURBSPatchType wPatch(cp_arr, w_arr, npts_u, npts_v, knot_arr_u, knot_arr_v);
      check_patch(wPatch, degree_u, degree_v, npts_u, npts_v, true);
    }
    {
      SCOPED_TRACE("Testing 1D array constructors with KnotVectors");

      NURBSPatchType nPatch(cp_arr, npts_u, npts_v, knotvec_u, knotvec_v);
      check_patch(nPatch, degree_u, degree_v, npts_u, npts_v, false);

      NURBSPatchType wPatch(cp_arr, w_arr, npts_u, npts_v, knotvec_u, knotvec_v);
      check_patch(wPatch, degree_u, degree_v, npts_u, npts_v, true);
    }
  }

  // test with 2D axom::Arrays
  {
    axom::Array<PointType, 2> cp_arr_2D(npts_u, npts_v);
    axom::Array<double, 2> w_arr_2D(npts_u, npts_v);

    int idx = 0;
    for(int p = 0; p < npts_u; ++p)
    {
      for(int q = 0; q < npts_v; ++q, ++idx)
      {
        cp_arr_2D(p, q) = controlPoints[idx];
        w_arr_2D(p, q) = weights[idx];
      }
    }

    axom::Array<double> knot_arr_u;
    knot_arr_u.assign(std::begin(knots_u), std::end(knots_u));
    axom::Array<double> knot_arr_v;
    knot_arr_v.assign(std::begin(knots_v), std::end(knots_v));

    KnotVectorType knotvec_u(knot_arr_u, degree_u);
    KnotVectorType knotvec_v(knot_arr_v, degree_v);

    {
      SCOPED_TRACE("Testing 2D array constructors with 1D array of knots");
      NURBSPatchType nPatch(cp_arr_2D, knot_arr_u, knot_arr_v);
      check_patch(nPatch, degree_u, degree_v, npts_u, npts_v, false);

      NURBSPatchType wPatch(cp_arr_2D, w_arr_2D, knot_arr_u, knot_arr_v);
      check_patch(wPatch, degree_u, degree_v, npts_u, npts_v, true);
    }

    {
      SCOPED_TRACE("Testing 2D array constructors with KnotVector");
      NURBSPatchType nPatch(cp_arr_2D, knotvec_u, knotvec_v);
      check_patch(nPatch, degree_u, degree_v, npts_u, npts_v, false);

      NURBSPatchType wPatch(cp_arr_2D, w_arr_2D, knotvec_u, knotvec_v);
      check_patch(wPatch, degree_u, degree_v, npts_u, npts_v, true);
    }

    {
      SCOPED_TRACE("Testing 2D ArrayView constructors with KnotVector");
      NURBSPatchType nPatch(cp_arr_2D.view(), knotvec_u, knotvec_v);
      check_patch(nPatch, degree_u, degree_v, npts_u, npts_v, false);

      NURBSPatchType wPatch(cp_arr_2D.view(), w_arr_2D.view(), knotvec_u, knotvec_v);
      check_patch(wPatch, degree_u, degree_v, npts_u, npts_v, true);
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, set_degree)
{
  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  SLIC_INFO("Test adding control points to an empty NURBS patch");

  NURBSPatchType nPatch;
  EXPECT_EQ(nPatch.getDegree_u(), -1);
  EXPECT_EQ(nPatch.getDegree_v(), -1);

  const int degree_u = 1;
  const int degree_v = 1;

  const int npts_u = 3;
  const int npts_v = 3;

  nPatch.setNumControlPoints(npts_u, npts_v);
  nPatch.setDegree(degree_u, degree_v);

  EXPECT_EQ(nPatch.getNumControlPoints_u(), npts_u);
  EXPECT_EQ(nPatch.getNumControlPoints_v(), npts_v);

  EXPECT_EQ(nPatch.getDegree_u(), degree_u);
  EXPECT_EQ(nPatch.getDegree_v(), degree_v);

  EXPECT_EQ(nPatch.getNumKnots_u(), degree_u + npts_u + 1);
  EXPECT_EQ(nPatch.getNumKnots_v(), degree_v + npts_v + 1);

  // clang-format off
  PointType controlPoints[9] = {
    PointType {0.0, 0.0, 1.0}, PointType {0.0, 1.0,  0.0}, PointType {0.0, 2.0, 0.0},
    PointType {1.0, 0.0, 0.0}, PointType {1.0, 1.0, -1.0}, PointType {1.0, 2.0, 0.0},
    PointType {2.0, 0.0, 0.0}, PointType {2.0, 1.0,  0.0}, PointType {2.0, 2.0, 1.0}};

  nPatch(0, 0) = controlPoints[0]; nPatch(0, 1) = controlPoints[1]; nPatch(0, 2) = controlPoints[2];
  nPatch(1, 0) = controlPoints[3]; nPatch(1, 1) = controlPoints[4]; nPatch(1, 2) = controlPoints[5];
  nPatch(2, 0) = controlPoints[6]; nPatch(2, 1) = controlPoints[7]; nPatch(2, 2) = controlPoints[8];
  // clang-format on

  for(int p = 0; p < npts_u; ++p)
  {
    for(int q = 0; q < npts_v; ++q)
    {
      auto& pt = nPatch(p, q);
      for(int i = 0; i < DIM; ++i)
      {
        EXPECT_DOUBLE_EQ(controlPoints[p * npts_u + q][i], pt[i]);
      }
    }
  }

  nPatch.clear();
  EXPECT_EQ(nPatch.getDegree_u(), -1);
  EXPECT_EQ(nPatch.getDegree_v(), -1);
  EXPECT_FALSE(nPatch.isRational());

  nPatch.setParameters(npts_u, npts_v, degree_u, degree_v);
  nPatch.makeRational();
  EXPECT_TRUE(nPatch.isRational());

  nPatch.setWeight(0, 0, 2.0);
  EXPECT_DOUBLE_EQ(2.0, nPatch.getWeight(0, 0));
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, isocurve_evaluate)
{
  SLIC_INFO("Testing NURBS Patch isocurve evaluation");
  // Test that the isocurves of a NURBS patch are correct,
  //  which we will use to test other evaluation routines

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  const int degree_u = 3;
  const int degree_v = 2;

  const int npts_u = 4;
  const int npts_v = 5;

  // clang-format off
  PointType controlPoints[4 * 5] = {
    PointType {0, 0, 0}, PointType {0, 4,  0}, PointType {0, 8, -3}, PointType {0, 12, 0}, PointType {0, 16, 0},
    PointType {2, 0, 6}, PointType {2, 4,  0}, PointType {2, 8,  0}, PointType {2, 12, 0}, PointType {2, 16, 0},
    PointType {4, 0, 0}, PointType {4, 4,  0}, PointType {4, 8,  3}, PointType {4, 12, 0}, PointType {4, 16, 0},
    PointType {6, 0, 0}, PointType {6, 4, -3}, PointType {6, 8,  0}, PointType {6, 12, 0}, PointType {6, 16, 0}};
  
  double weights[4 * 5] = {
    1.0, 2.0, 3.0, 2.0, 1.0,
    2.0, 3.0, 4.0, 3.0, 2.0,
    3.0, 4.0, 5.0, 4.0, 3.0,
    4.0, 5.0, 6.0, 5.0, 4.0};
  // clang-format on

  NURBSPatchType nPatch(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);

  // Test isocurves formed at u/v = 0, 0.5, 0.7
  double isocurve_params[3] = {0.0, 0.5, 0.7};

  // clang-format off
  PointType isocurves_u[3][5] = {
    {PointType {0, 0, 0}, PointType {0, 4, 0}, PointType {0, 8, -3}, PointType {0, 12, 0}, PointType {0, 16, 0}},
    {PointType {3.6, 0, 1.8}, PointType {24./7., 4, -15./28.}, PointType {10./3., 8, 1}, PointType {24./7., 12, 0}, PointType {3.6, 16, 0}},
    {PointType {714./155., 0, 567./775.}, PointType {924./205., 4, -1029./820.}, PointType {378./85., 8, 531./425.}, PointType {924./205., 12, 0}, PointType {714./155., 16, 0}}
    };

  double weights_u[3][5] = {
    {1.0, 2.0, 3.0, 2.0, 1.0},
    {2.5, 3.5, 4.5, 3.5, 2.5},
    {3.1, 4.1, 5.1, 4.1, 3.1}
    };

  PointType isocurves_v[3][4] = {
    {PointType {0, 0, 0}, PointType {2, 0, 6}, PointType {4, 0, 0}, PointType {6, 0, 0}},
    {PointType {0, 8, -27./11.}, PointType {2, 8, 0}, PointType {4, 8, 45./19.}, PointType {6, 8, -15./46.}},
    {PointType {0, 4784./479., -729./479.}, PointType {2, 6868./679., 0}, PointType {4, 5968./586., 810./586.}, PointType {6, 11036./1079., 0}}
    };
  
  double weights_v[3][4] = {
    {1.0, 2.0, 3.0, 4.0},
    {2.75, 3.75, 4.75, 5.75},
    {2.395, 3.395, 4.395, 5.395}
    };
  // clang-format on

  for(int i = 0; i < 3; ++i)
  {
    auto isocurve_u = nPatch.isocurve_u(isocurve_params[i]);
    auto isocurve_v = nPatch.isocurve_v(isocurve_params[i]);

    for(int j = 0; j < 5; ++j)
    {
      auto pt_u = isocurve_u[j];
      auto weight_u = isocurve_u.getWeight(j);

      EXPECT_NEAR(weight_u, weights_u[i][j], 1e-10);
      for(int k = 0; k < DIM; ++k)
      {
        EXPECT_NEAR(pt_u[k], isocurves_u[i][j][k], 1e-10);
      }
    }

    for(int j = 0; j < 4; ++j)
    {
      auto pt_v = isocurve_v[j];
      auto weight_v = isocurve_v.getWeight(j);

      EXPECT_NEAR(weight_v, weights_v[i][j], 1e-10);
      for(int k = 0; k < DIM; ++k)
      {
        EXPECT_NEAR(pt_v[k], isocurves_v[i][j][k], 1e-10);
      }
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, float_knot_array_constructor_and_isocurves)
{
  constexpr int DIM = 3;
  using CoordType = float;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  constexpr axom::IndexType npts_u = 3;
  constexpr axom::IndexType npts_v = 2;
  constexpr int degree_u = 2;
  constexpr int degree_v = 1;

  PointType controlPoints[npts_u * npts_v] = {PointType {0.f, 0.f, 0.f},
                                              PointType {0.f, 1.f, 1.f},
                                              PointType {1.f, 0.f, 0.f},
                                              PointType {1.f, 1.f, 1.f},
                                              PointType {2.f, 0.f, 0.f},
                                              PointType {2.f, 1.f, 1.f}};
  CoordType weights[npts_u * npts_v] = {1.f, 2.f, 2.f, 3.f, 1.f, 2.f};
  CoordType knots_u[npts_u + degree_u + 1] = {0.f, 0.f, 0.f, 1.f, 1.f, 1.f};
  CoordType knots_v[npts_v + degree_v + 1] = {0.f, 0.f, 1.f, 1.f};

  NURBSPatchType patch(controlPoints,
                       weights,
                       npts_u,
                       npts_v,
                       knots_u,
                       static_cast<int>(npts_u + degree_u + 1),
                       knots_v,
                       static_cast<int>(npts_v + degree_v + 1));

  ASSERT_TRUE(patch.isValidNURBS());
  ASSERT_TRUE(patch.isRational());
  EXPECT_EQ(patch.getDegree_u(), degree_u);
  EXPECT_EQ(patch.getDegree_v(), degree_v);

  const CoordType u = 0.5f;
  const CoordType v = 0.25f;
  const auto surface_pt = patch.evaluate(u, v);
  const auto isocurve_u_pt = patch.isocurve_u(u).evaluate(v);
  const auto isocurve_v_pt = patch.isocurve_v(v).evaluate(u);

  for(int dim = 0; dim < DIM; ++dim)
  {
    EXPECT_NEAR(surface_pt[dim], isocurve_u_pt[dim], 1.e-5f);
    EXPECT_NEAR(surface_pt[dim], isocurve_v_pt[dim], 1.e-5f);
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, surface_evaluate)
{
  SLIC_INFO("Testing NURBS Patch surface evaluation");

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  const int npts_u = 5;
  const int npts_v = 4;

  const int degree_u = 3;
  const int degree_v = 2;

  // clang-format off
  PointType controlPoints[5 * 4] = {
    PointType {0, 0, 0}, PointType {0, 4,  0}, PointType {0, 8, -3}, PointType {0, 12, 0},
    PointType {2, 0, 6}, PointType {2, 4,  0}, PointType {2, 8,  0}, PointType {2, 12, 0},
    PointType {4, 0, 0}, PointType {4, 4,  0}, PointType {4, 8,  3}, PointType {4, 12, 0},
    PointType {6, 0, 0}, PointType {6, 4, -3}, PointType {6, 8,  0}, PointType {6, 12, 0},
    PointType {8, 0, 0}, PointType {8, 4,  0}, PointType {8, 8,  0}, PointType {8, 12, 0}};

  double weights[5 * 4] = {
    1.0, 2.0, 3.0, 2.0,
    2.0, 3.0, 4.0, 3.0,
    3.0, 4.0, 5.0, 4.0,
    4.0, 5.0, 6.0, 5.0,
    5.0, 6.0, 7.0, 6.0};
  // clang-format on

  NURBSPatchType nPatch(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);

  // isocurve_u should *fix* a value of u, returning a curve parameterized by v
  EXPECT_EQ(nPatch.isocurve_u(0.5).getDegree(), degree_v);
  EXPECT_EQ(nPatch.isocurve(0.5, 0).getDegree(), degree_v);

  // isocurve_v should *fix* a value of v, returning a curve parameterized by u
  EXPECT_EQ(nPatch.isocurve_v(0.5).getDegree(), degree_u);
  EXPECT_EQ(nPatch.isocurve(0.5, 1).getDegree(), degree_u);

  // Loop over the parameter space of the surface,
  //  and check that `evalaute` matches the results of the two isocurve methods

  constexpr int npts = 11;
  double u_pts[npts], v_pts[npts];
  axom::numerics::linspace(0.0, 1.0, u_pts, npts);
  axom::numerics::linspace(0.0, 1.0, v_pts, npts);

  for(auto u : u_pts)
  {
    for(auto v : v_pts)
    {
      auto pt = nPatch.evaluate(u, v);
      auto pt_u = nPatch.isocurve_u(u).evaluate(v);
      auto pt_v = nPatch.isocurve_v(v).evaluate(u);

      for(int N = 0; N < DIM; ++N)
      {
        EXPECT_NEAR(pt[N], pt_u[N], 1e-10);
        EXPECT_NEAR(pt[N], pt_v[N], 1e-10);
        EXPECT_NEAR(pt_u[N], pt_v[N], 1e-10);
      }
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, first_second_derivatives)
{
  SLIC_INFO("Testing NURBS Patch derivative evaluation");

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using VectorType = primal::Vector<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  const int npts_u = 5;
  const int npts_v = 4;

  const int degree_u = 3;
  const int degree_v = 2;

  // clang-format off
  PointType controlPoints[5 * 4] = {
    PointType {0, 0, 0}, PointType {0, 4,  0}, PointType {0, 8, -3}, PointType {0, 12, 0},
    PointType {2, 0, 6}, PointType {2, 4,  0}, PointType {2, 8,  0}, PointType {2, 12, 0},
    PointType {4, 0, 0}, PointType {4, 4,  0}, PointType {4, 8,  3}, PointType {4, 12, 0},
    PointType {6, 0, 0}, PointType {6, 4, -3}, PointType {6, 8,  0}, PointType {6, 12, 0},
    PointType {8, 0, 0}, PointType {8, 4,  0}, PointType {8, 8,  0}, PointType {8, 12, 0}};

  double weights[5 * 4] = {
    1.0, 2.0, 3.0, 2.0,
    2.0, 3.0, 4.0, 3.0,
    3.0, 4.0, 5.0, 4.0,
    4.0, 5.0, 6.0, 5.0,
    5.0, 6.0, 7.0, 6.0};
  // clang-format on

  NURBSPatchType nPatch(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);

  // Loop over the parameter space of the surface,
  //  and check that `evalauteDerivatives` matches the results of the two isocurve methods
  constexpr int npts = 11;
  double u_pts[npts], v_pts[npts];
  axom::numerics::linspace(0.0, 1.0, u_pts, npts);
  axom::numerics::linspace(0.0, 1.0, v_pts, npts);

  for(auto u : u_pts)
  {
    for(auto v : v_pts)
    {
      axom::Array<VectorType, 2> ders_1;
      axom::Array<VectorType, 2> ders_2;
      nPatch.evaluateDerivatives(u, v, 1, ders_1);
      nPatch.evaluateDerivatives(u, v, 2, ders_2);

      for(int N = 0; N < DIM; ++N)
      {
        EXPECT_NEAR(ders_1[0][0][N], ders_2[0][0][N], 1e-10);
        EXPECT_NEAR(ders_1[1][0][N], ders_2[1][0][N], 1e-10);
        EXPECT_NEAR(ders_1[0][1][N], ders_2[0][1][N], 1e-10);
      }

      auto pt = nPatch.evaluate(u, v);
      auto pt_u = nPatch.isocurve_v(v).dt(u);
      auto pt_v = nPatch.isocurve_u(u).dt(v);
      auto pt_uu = nPatch.isocurve_v(v).dtdt(u);
      auto pt_vv = nPatch.isocurve_u(u).dtdt(v);

      for(int N = 0; N < DIM; ++N)
      {
        EXPECT_NEAR(pt[N], ders_2[0][0][N], 1e-10);
        EXPECT_NEAR(pt_u[N], ders_2[1][0][N], 1e-10);
        EXPECT_NEAR(pt_v[N], ders_2[0][1][N], 1e-10);
        EXPECT_NEAR(pt_uu[N], ders_2[2][0][N], 1e-10);
        EXPECT_NEAR(pt_vv[N], ders_2[0][2][N], 1e-10);
      }
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, linear_derivatives_mixed_partial)
{
  constexpr int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using VectorType = primal::Vector<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  // Construct a simple polynomial surface that is exactly representable by
  // a (quadratic) Bezier patch:
  //
  //   S(u,v) = ( u, v, u*v )
  //
  // so that the mixed partial is constant:
  //   S_uv(u,v) = (0, 0, 1)
  constexpr int deg_u = 2;
  constexpr int deg_v = 2;

  NURBSPatchType patch(deg_u, deg_v);

  const CoordType ctrl_u[deg_u + 1] = {0.0, 0.5, 1.0};
  const CoordType ctrl_v[deg_v + 1] = {0.0, 0.5, 1.0};

  for(int i = 0; i <= deg_u; ++i)
  {
    for(int j = 0; j <= deg_v; ++j)
    {
      patch(i, j) = PointType {ctrl_u[i], ctrl_v[j], ctrl_u[i] * ctrl_v[j]};
    }
  }

  constexpr CoordType u = 0.25;
  constexpr CoordType v = 0.75;

  PointType eval;
  VectorType Du, Dv, DuDv;
  patch.evaluateLinearDerivatives(u, v, eval, Du, Dv, DuDv);

  {
    constexpr CoordType eps = 1e-12;

    EXPECT_NEAR(eval[0], u, eps);
    EXPECT_NEAR(eval[1], v, eps);
    EXPECT_NEAR(eval[2], u * v, eps);

    EXPECT_NEAR(Du[0], 1.0, eps);
    EXPECT_NEAR(Du[1], 0.0, eps);
    EXPECT_NEAR(Du[2], v, eps);

    EXPECT_NEAR(Dv[0], 0.0, eps);
    EXPECT_NEAR(Dv[1], 1.0, eps);
    EXPECT_NEAR(Dv[2], u, eps);

    EXPECT_NEAR(DuDv[0], 0.0, eps);
    EXPECT_NEAR(DuDv[1], 0.0, eps);
    EXPECT_NEAR(DuDv[2], 1.0, eps);
  }

  // Validate the mixed partial with finite differences: d/ dv (S_u).
  {
    constexpr CoordType eps = 1e-6;
    PointType eval_plus, eval_minus;
    VectorType Du_plus, Dv_plus, Du_minus, Dv_minus;
    patch.evaluateFirstDerivatives(u, v + eps, eval_plus, Du_plus, Dv_plus);
    patch.evaluateFirstDerivatives(u, v - eps, eval_minus, Du_minus, Dv_minus);

    for(int n = 0; n < DIM; ++n)
    {
      const CoordType dudv_fd = (Du_plus[n] - Du_minus[n]) / (2.0 * eps);
      EXPECT_NEAR(dudv_fd, DuDv[n], 1e-6);
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, knot_insertion)
{
  SLIC_INFO("Testing NURBS Patch knot insertion");

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  const int npts_u = 5;
  const int npts_v = 4;

  const int degree_u = 3;
  const int degree_v = 2;

  // clang-format off
  PointType controlPoints[5 * 4] = {
    PointType {0, 0, 0}, PointType {0, 4,  0}, PointType {0, 8, -3}, PointType {0, 12, 0},
    PointType {2, 0, 6}, PointType {2, 4,  0}, PointType {2, 8,  0}, PointType {2, 12, 0},
    PointType {4, 0, 0}, PointType {4, 4,  0}, PointType {4, 8,  3}, PointType {4, 12, 0},
    PointType {6, 0, 0}, PointType {6, 4, -3}, PointType {6, 8,  0}, PointType {6, 12, 0},
    PointType {8, 0, 0}, PointType {8, 4,  0}, PointType {8, 8,  0}, PointType {8, 12, 0}};

  double weights[5 * 4] = {
    1.0, 2.0, 3.0, 2.0,
    2.0, 3.0, 4.0, 3.0,
    3.0, 4.0, 5.0, 4.0,
    4.0, 5.0, 6.0, 5.0,
    5.0, 6.0, 7.0, 6.0};
  // clang-format on

  NURBSPatchType nPatch(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);

  NURBSPatchType nPatchExtraKnots(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);

  // Insert knots in the u direction
  nPatchExtraKnots.insertKnot_u(0.3, 2);
  nPatchExtraKnots.insertKnot_u(0.5, 1);
  nPatchExtraKnots.insertKnot_u(0.7, 3);

  // Insert a knot in the v direction
  nPatchExtraKnots.insertKnot_v(0.4, 1);
  nPatchExtraKnots.insertKnot_v(0.6, 2);
  nPatchExtraKnots.insertKnot_v(0.8, 3);

  constexpr int npts = 11;
  double u_pts[npts], v_pts[npts];
  axom::numerics::linspace(0.0, 1.0, u_pts, npts);
  axom::numerics::linspace(0.0, 1.0, v_pts, npts);

  for(auto u : u_pts)
  {
    for(auto v : v_pts)
    {
      auto pt1 = nPatch.evaluate(u, v);
      auto pt2 = nPatchExtraKnots.evaluate(u, v);

      for(int N = 0; N < DIM; ++N)
      {
        EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
      }
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, patch_split)
{
  SLIC_INFO("Testing NURBS Patch splitting");

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  const int npts_u = 5;
  const int npts_v = 4;

  const int degree_u = 3;
  const int degree_v = 2;

  // clang-format off
  PointType controlPoints[5 * 4] = {
    PointType {0, 0, 0}, PointType {0, 4,  0}, PointType {0, 8, -3}, PointType {0, 12, 0},
    PointType {2, 0, 6}, PointType {2, 4,  0}, PointType {2, 8,  0}, PointType {2, 12, 0},
    PointType {4, 0, 0}, PointType {4, 4,  0}, PointType {4, 8,  3}, PointType {4, 12, 0},
    PointType {6, 0, 0}, PointType {6, 4, -3}, PointType {6, 8,  0}, PointType {6, 12, 0},
    PointType {8, 0, 0}, PointType {8, 4,  0}, PointType {8, 8,  0}, PointType {8, 12, 0}};

  double weights[5 * 4] = {
    1.0, 2.0, 3.0, 2.0,
    2.0, 3.0, 4.0, 3.0,
    3.0, 4.0, 5.0, 4.0,
    4.0, 5.0, 6.0, 5.0,
    5.0, 6.0, 7.0, 6.0};
  // clang-format on

  NURBSPatchType nPatch(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);

  NURBSPatchType subpatch1, subpatch2;

  constexpr int npts = 11;
  double u_pts[npts], v_pts[npts];
  axom::numerics::linspace(0.0, 1.0, u_pts, npts);
  axom::numerics::linspace(0.0, 1.0, v_pts, npts);

  double split_vals[3] = {0.3, 0.5, 0.7};
  for(double val : split_vals)
  {
    nPatch.split_u(val, subpatch1, subpatch2);

    for(auto u : u_pts)
    {
      for(auto v : v_pts)
      {
        auto pt1 = nPatch.evaluate(u, v);

        if(u <= val)
        {
          auto pt2 = subpatch1.evaluate(u, v);
          for(int N = 0; N < DIM; ++N)
          {
            EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
          }
        }
        else
        {
          auto pt2 = subpatch2.evaluate(u, v);
          for(int N = 0; N < DIM; ++N)
          {
            EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
          }
        }
      }
    }

    nPatch.split_v(val, subpatch1, subpatch2);

    for(auto u : u_pts)
    {
      for(auto v : v_pts)
      {
        auto pt1 = nPatch.evaluate(u, v);

        if(v <= val)
        {
          auto pt2 = subpatch1.evaluate(u, v);
          for(int N = 0; N < DIM; ++N)
          {
            EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
          }
        }
        else
        {
          auto pt2 = subpatch2.evaluate(u, v);
          for(int N = 0; N < DIM; ++N)
          {
            EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
          }
        }
      }
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, patch_clip)
{
  SLIC_INFO("Testing NURBS Patch clipping");

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  const int npts_u = 5;
  const int npts_v = 4;

  const int degree_u = 3;
  const int degree_v = 2;

  // clang-format off
  PointType controlPoints[5 * 4] = {
    PointType {0, 0, 0}, PointType {0, 4,  0}, PointType {0, 8, -3}, PointType {0, 12, 0},
    PointType {2, 0, 6}, PointType {2, 4,  0}, PointType {2, 8,  0}, PointType {2, 12, 0},
    PointType {4, 0, 0}, PointType {4, 4,  0}, PointType {4, 8,  3}, PointType {4, 12, 0},
    PointType {6, 0, 0}, PointType {6, 4, -3}, PointType {6, 8,  0}, PointType {6, 12, 0},
    PointType {8, 0, 0}, PointType {8, 4,  0}, PointType {8, 8,  0}, PointType {8, 12, 0}};

  double weights[5 * 4] = {
    1.0, 2.0, 3.0, 2.0,
    2.0, 3.0, 4.0, 3.0,
    3.0, 4.0, 5.0, 4.0,
    4.0, 5.0, 6.0, 5.0,
    5.0, 6.0, 7.0, 6.0};
  // clang-format on

  NURBSPatchType nPatch(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);
  NURBSPatchType subPatch(nPatch);

  // Clip the patch to the region 0.3 <= u <= 0.7, 0.4 <= v <= 0.6
  subPatch.clip(0.3, 0.7, 0.4, 0.6);

  EXPECT_NEAR(subPatch.getMinKnot_u(), 0.3, 1e-10);
  EXPECT_NEAR(subPatch.getMaxKnot_u(), 0.7, 1e-10);
  EXPECT_NEAR(subPatch.getMinKnot_v(), 0.4, 1e-10);
  EXPECT_NEAR(subPatch.getMaxKnot_v(), 0.6, 1e-10);

  constexpr int npts = 11;
  double u_pts[npts], v_pts[npts];
  axom::numerics::linspace(0.3, 0.7, u_pts, npts);
  axom::numerics::linspace(0.4, 0.6, v_pts, npts);

  for(auto u : u_pts)
  {
    for(auto v : v_pts)
    {
      auto pt1 = nPatch.evaluate(u, v);
      auto pt2 = subPatch.evaluate(u, v);

      for(int N = 0; N < DIM; ++N)
      {
        EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
      }
    }
  }
}
//------------------------------------------------------------------------------
TEST(primal_nurbspatch, nurbs_parameter_space_scaling)
{
  SLIC_INFO("Testing NURBS Patch parameter space expansion");

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  const int npts_u = 5;
  const int npts_v = 4;

  const int degree_u = 3;
  const int degree_v = 2;

  // clang-format off
  PointType controlPoints[5 * 4] = {
    PointType {0, 0, 0}, PointType {0, 4,  0}, PointType {0, 8, -3}, PointType {0, 12, 0},
    PointType {2, 0, 3}, PointType {2, 4,  0}, PointType {2, 8,  0}, PointType {2, 12, 0},
    PointType {4, 0, 0}, PointType {4, 4,  0}, PointType {4, 8,  3}, PointType {4, 12, 0},
    PointType {6, 0, 0}, PointType {6, 4, -3}, PointType {6, 8,  0}, PointType {6, 12, 0},
    PointType {8, 0, 0}, PointType {8, 4,  0}, PointType {8, 8,  0}, PointType {8, 12, 0}};

  double weights[5 * 4] = {
    1.0, 2.0, 3.0, 2.0,
    2.0, 3.0, 4.0, 3.0,
    3.0, 4.0, 5.0, 4.0,
    4.0, 5.0, 6.0, 5.0,
    5.0, 6.0, 7.0, 6.0};
  // clang-format on

  NURBSPatchType nPatchUntrimmed(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);
  NURBSPatchType nPatchTrimmed(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);
  nPatchTrimmed.addTrimmingCurve(
    primal::NURBSCurve<CoordType, 2>::make_circular_arc_nurbs(0.0, 2.0 * M_PI, 0.5, 0.5, 0.25));

  NURBSPatchType supPatchOriginallyUntrimmed(nPatchUntrimmed);
  NURBSPatchType supPatchUntrimmed(nPatchUntrimmed);
  NURBSPatchType supPatchTrimmed(nPatchTrimmed);

  // Expand the parameter space of the patch
  constexpr double scaleFactor = 1.05;

  // All patches have the same geometry, but different trimming curves
  constexpr bool removeTrimmingCurves = true;
  supPatchOriginallyUntrimmed.scaleParameterSpace(scaleFactor);
  supPatchUntrimmed.scaleParameterSpace(scaleFactor, removeTrimmingCurves);
  supPatchTrimmed.scaleParameterSpace(scaleFactor);

  // Both should be trimmed after this procedure UNLESS the flag is set
  EXPECT_TRUE(supPatchOriginallyUntrimmed.isTrimmed());
  EXPECT_FALSE(supPatchUntrimmed.isTrimmed());
  EXPECT_TRUE(supPatchTrimmed.isTrimmed());

  double min_u = nPatchUntrimmed.getMinKnot_u();
  double max_u = nPatchUntrimmed.getMaxKnot_u();

  double min_v = nPatchUntrimmed.getMinKnot_v();
  double max_v = nPatchUntrimmed.getMaxKnot_v();

  // Check the parameter space of the superpatches' knots
  for(auto& the_patch : {supPatchOriginallyUntrimmed, supPatchUntrimmed, supPatchTrimmed})
  {
    EXPECT_NEAR(the_patch.getMinKnot_u(), min_u - (scaleFactor - 1.0), 1e-10);
    EXPECT_NEAR(the_patch.getMaxKnot_u(), max_u + (scaleFactor - 1.0), 1e-10);
    EXPECT_NEAR(the_patch.getMinKnot_v(), min_v - (scaleFactor - 1.0), 1e-10);
    EXPECT_NEAR(the_patch.getMaxKnot_v(), max_v + (scaleFactor - 1.0), 1e-10);
  }

  // Check that the patches are equal in the original parameter space
  constexpr int npts = 15;
  double u_pts[npts], v_pts[npts];
  axom::numerics::linspace(min_u - (scaleFactor - 1.0), max_u + (scaleFactor - 1.0), u_pts, npts);
  axom::numerics::linspace(min_v - (scaleFactor - 1.0), max_v + (scaleFactor - 1.0), v_pts, npts);

  for(auto u : u_pts)
  {
    for(auto v : v_pts)
    {
      auto orig_pt = nPatchUntrimmed.evaluate(axom::utilities::clampVal(u, min_u, max_u),
                                              axom::utilities::clampVal(v, min_v, max_v));

      auto ext_pt1 = supPatchOriginallyUntrimmed.evaluate(u, v);
      auto ext_pt2 = supPatchUntrimmed.evaluate(u, v);
      auto ext_pt3 = supPatchTrimmed.evaluate(u, v);

      // If the point is in the original parameter space, the two patches should be equal
      if((u >= min_u) && (u <= max_u) && (v >= min_v) && (v <= max_v))
      {
        for(int N = 0; N < DIM; ++N)
        {
          EXPECT_NEAR(orig_pt[N], ext_pt1[N], 1e-10);
          EXPECT_NEAR(orig_pt[N], ext_pt2[N], 1e-10);
          EXPECT_NEAR(orig_pt[N], ext_pt3[N], 1e-10);
        }

        // Visibility on the original parameters should be unchanged after the patch is extended
        EXPECT_EQ(nPatchTrimmed.isVisible(u, v), supPatchTrimmed.isVisible(u, v));
        EXPECT_TRUE(supPatchOriginallyUntrimmed.isVisible(u, v));
        EXPECT_TRUE(supPatchUntrimmed.isVisible(u, v));
      }

      // If not, the points should be "nearby"
      else
      {
        // Check that the points are within a certain distance of each other
        EXPECT_LT(squared_distance(orig_pt, ext_pt1), 6.0 * 6.0);
        EXPECT_LT(squared_distance(orig_pt, ext_pt2), 6.0 * 6.0);
        EXPECT_LT(squared_distance(orig_pt, ext_pt3), 6.0 * 6.0);

        // Only the flagged patch should be visible in the extended parameters
        EXPECT_TRUE(supPatchUntrimmed.isVisible(u, v));
        EXPECT_FALSE(supPatchTrimmed.isVisible(u, v));
        EXPECT_FALSE(supPatchOriginallyUntrimmed.isVisible(u, v));
      }
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, is_trivially_trimmed_predicate)
{
  constexpr int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;
  using TrimmingCurveType = primal::NURBSCurve<CoordType, 2>;

  constexpr double tol = 1e-12;

  // Simple bilinear patch geometry.
  PointType controlPoints[2 * 2] = {PointType {0.0, 0.0, 0.0},
                                    PointType {0.0, 1.0, 0.0},
                                    PointType {1.0, 0.0, 0.0},
                                    PointType {1.0, 1.0, 0.0}};
  NURBSPatchType patch(controlPoints, 2, 2, 1, 1);

  // Untrimmed patch -> not trivially trimmed
  EXPECT_FALSE(patch.isTriviallyTrimmed(tol));

  // Wrong number of curves -> not trivially trimmed
  {
    NURBSPatchType p = patch;
    TrimmingCurveType c(2, 1);
    c[0] = primal::Point<CoordType, 2> {0.0, 0.0};
    c[1] = primal::Point<CoordType, 2> {1.0, 0.0};
    p.addTrimmingCurve(c);
    EXPECT_FALSE(p.isTriviallyTrimmed(tol));
  }

  // Add four axis-aligned linear trimming curves
  {
    NURBSPatchType p = patch;

    TrimmingCurveType c0(2, 1);
    c0[0] = primal::Point<CoordType, 2> {0.0, 0.0};
    c0[1] = primal::Point<CoordType, 2> {1.0, 0.0};

    TrimmingCurveType c1(2, 1);
    c1[0] = primal::Point<CoordType, 2> {1.0, 0.0};
    c1[1] = primal::Point<CoordType, 2> {1.0, 1.0};

    TrimmingCurveType c2(2, 1);
    c2[0] = primal::Point<CoordType, 2> {1.0, 1.0};
    c2[1] = primal::Point<CoordType, 2> {0.0, 1.0};

    TrimmingCurveType c3(2, 1);
    c3[0] = primal::Point<CoordType, 2> {0.0, 1.0};
    c3[1] = primal::Point<CoordType, 2> {0.0, 0.0};

    p.addTrimmingCurve(c0);
    p.addTrimmingCurve(c1);
    p.addTrimmingCurve(c2);
    p.addTrimmingCurve(c3);

    EXPECT_TRUE(p.isTriviallyTrimmed(tol));
  }

  // Trivially-trimmed helper generates a trivially-trimmed patch
  {
    NURBSPatchType p = patch;
    p.makeTriviallyTrimmed();
    EXPECT_TRUE(p.isTriviallyTrimmed(tol));
  }

  // Marked-trimmed patch with no curves -> not trivially trimmed
  {
    NURBSPatchType p = patch;
    p.makeTriviallyTrimmed();
    p.clearTrimmingCurves();
    EXPECT_FALSE(p.isTriviallyTrimmed(tol));
  }

  // Fuzzy boundary matching should succeed within tolerance
  {
    constexpr double loose_tol = 1e-10;  // sqrt(loose_tol) ~ 1e-5
    constexpr double eps = 1e-6;

    NURBSPatchType p = patch;

    TrimmingCurveType c0(2, 1);
    c0[0] = primal::Point<CoordType, 2> {0.0 + eps, 0.0 + eps};
    c0[1] = primal::Point<CoordType, 2> {1.0 - eps, 0.0 + eps};

    TrimmingCurveType c1(2, 1);
    c1[0] = primal::Point<CoordType, 2> {1.0 - eps, 0.0 + eps};
    c1[1] = primal::Point<CoordType, 2> {1.0 - eps, 1.0 - eps};

    TrimmingCurveType c2(2, 1);
    c2[0] = primal::Point<CoordType, 2> {1.0 - eps, 1.0 - eps};
    c2[1] = primal::Point<CoordType, 2> {0.0 + eps, 1.0 - eps};

    TrimmingCurveType c3(2, 1);
    c3[0] = primal::Point<CoordType, 2> {0.0 + eps, 1.0 - eps};
    c3[1] = primal::Point<CoordType, 2> {0.0 + eps, 0.0 + eps};

    p.addTrimmingCurve(c0);
    p.addTrimmingCurve(c1);
    p.addTrimmingCurve(c2);
    p.addTrimmingCurve(c3);

    EXPECT_TRUE(p.isTriviallyTrimmed(loose_tol));
  }

  // Four boundary curves, but horizontal directions match -> not trivially trimmed
  {
    NURBSPatchType p = patch;

    TrimmingCurveType c0(2, 1);
    c0[0] = primal::Point<CoordType, 2> {0.0, 0.0};
    c0[1] = primal::Point<CoordType, 2> {1.0, 0.0};

    TrimmingCurveType c1(2, 1);
    c1[0] = primal::Point<CoordType, 2> {1.0, 0.0};
    c1[1] = primal::Point<CoordType, 2> {1.0, 1.0};

    // Top edge also left-to-right (same direction as bottom)
    TrimmingCurveType c2(2, 1);
    c2[0] = primal::Point<CoordType, 2> {0.0, 1.0};
    c2[1] = primal::Point<CoordType, 2> {1.0, 1.0};

    TrimmingCurveType c3(2, 1);
    c3[0] = primal::Point<CoordType, 2> {0.0, 1.0};
    c3[1] = primal::Point<CoordType, 2> {0.0, 0.0};

    p.addTrimmingCurve(c0);
    p.addTrimmingCurve(c1);
    p.addTrimmingCurve(c2);
    p.addTrimmingCurve(c3);

    EXPECT_FALSE(p.isTriviallyTrimmed(tol));
  }

  // Four axis-aligned linear curves, but not aligned to patch boundaries -> not trivially trimmed
  {
    NURBSPatchType p = patch;

    TrimmingCurveType c0(2, 1);
    c0[0] = primal::Point<CoordType, 2> {0.1, 0.0};
    c0[1] = primal::Point<CoordType, 2> {0.9, 0.0};

    TrimmingCurveType c1(2, 1);
    c1[0] = primal::Point<CoordType, 2> {0.9, 0.0};
    c1[1] = primal::Point<CoordType, 2> {0.9, 1.0};

    TrimmingCurveType c2(2, 1);
    c2[0] = primal::Point<CoordType, 2> {0.9, 1.0};
    c2[1] = primal::Point<CoordType, 2> {0.1, 1.0};

    TrimmingCurveType c3(2, 1);
    c3[0] = primal::Point<CoordType, 2> {0.1, 1.0};
    c3[1] = primal::Point<CoordType, 2> {0.1, 0.0};

    p.addTrimmingCurve(c0);
    p.addTrimmingCurve(c1);
    p.addTrimmingCurve(c2);
    p.addTrimmingCurve(c3);

    EXPECT_FALSE(p.isTriviallyTrimmed(tol));
  }

  // Four curves, but one is diagonal -> not trivially trimmed
  {
    NURBSPatchType p = patch;

    TrimmingCurveType c0(2, 1);
    c0[0] = primal::Point<CoordType, 2> {0.0, 0.0};
    c0[1] = primal::Point<CoordType, 2> {1.0, 1.0};

    TrimmingCurveType c1(2, 1);
    c1[0] = primal::Point<CoordType, 2> {1.0, 1.0};
    c1[1] = primal::Point<CoordType, 2> {0.0, 1.0};

    TrimmingCurveType c2(2, 1);
    c2[0] = primal::Point<CoordType, 2> {0.0, 1.0};
    c2[1] = primal::Point<CoordType, 2> {0.0, 0.0};

    TrimmingCurveType c3(2, 1);
    c3[0] = primal::Point<CoordType, 2> {0.0, 0.0};
    c3[1] = primal::Point<CoordType, 2> {1.0, 0.0};

    p.addTrimmingCurve(c0);
    p.addTrimmingCurve(c1);
    p.addTrimmingCurve(c2);
    p.addTrimmingCurve(c3);

    EXPECT_FALSE(p.isTriviallyTrimmed(tol));
  }

  // Four curves, but one is non-linear -> not trivially trimmed
  {
    NURBSPatchType p = patch;

    TrimmingCurveType c0(3, 2);
    c0[0] = primal::Point<CoordType, 2> {0.0, 0.0};
    c0[1] = primal::Point<CoordType, 2> {0.5, 1e-3};
    c0[2] = primal::Point<CoordType, 2> {1.0, 0.0};

    TrimmingCurveType c1(2, 1);
    c1[0] = primal::Point<CoordType, 2> {1.0, 0.0};
    c1[1] = primal::Point<CoordType, 2> {1.0, 1.0};

    TrimmingCurveType c2(2, 1);
    c2[0] = primal::Point<CoordType, 2> {1.0, 1.0};
    c2[1] = primal::Point<CoordType, 2> {0.0, 1.0};

    TrimmingCurveType c3(2, 1);
    c3[0] = primal::Point<CoordType, 2> {0.0, 1.0};
    c3[1] = primal::Point<CoordType, 2> {0.0, 0.0};

    p.addTrimmingCurve(c0);
    p.addTrimmingCurve(c1);
    p.addTrimmingCurve(c2);
    p.addTrimmingCurve(c3);

    EXPECT_FALSE(p.isTriviallyTrimmed(tol));
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, is_invisible_predicate)
{
  constexpr int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;
  using TrimmingCurveType = primal::NURBSCurve<CoordType, 2>;

  // Simple bilinear patch geometry.
  PointType controlPoints[2 * 2] = {PointType {0.0, 0.0, 0.0},
                                    PointType {0.0, 1.0, 0.0},
                                    PointType {1.0, 0.0, 0.0},
                                    PointType {1.0, 1.0, 0.0}};
  NURBSPatchType patch(controlPoints, 2, 2, 1, 1);

  // Untrimmed with no curves is not considered invisible.
  EXPECT_FALSE(patch.isTrimmed());
  EXPECT_EQ(patch.getNumTrimmingCurves(), 0);
  EXPECT_FALSE(patch.isInvisible());

  // Trivially trimmed patch has curves and is not invisible.
  {
    NURBSPatchType p = patch;
    p.makeTriviallyTrimmed();
    EXPECT_TRUE(p.isTrimmed());
    EXPECT_EQ(p.getNumTrimmingCurves(), 4);
    EXPECT_FALSE(p.isInvisible());
  }

  // Marked trimmed but no curves is invisible.
  {
    NURBSPatchType p = patch;
    p.makeTriviallyTrimmed();
    p.clearTrimmingCurves();
    EXPECT_TRUE(p.isTrimmed());
    EXPECT_EQ(p.getNumTrimmingCurves(), 0);
    EXPECT_TRUE(p.isInvisible());
  }

  // Setting trimming curves to an empty set marks trimmed and is invisible.
  {
    NURBSPatchType p = patch;
    typename NURBSPatchType::TrimmingCurveVec empty_curves;
    p.setTrimmingCurves(empty_curves);
    EXPECT_TRUE(p.isTrimmed());
    EXPECT_EQ(p.getNumTrimmingCurves(), 0);
    EXPECT_TRUE(p.isInvisible());
  }

  // Adding any trimming curve makes it not invisible.
  {
    NURBSPatchType p = patch;
    typename NURBSPatchType::TrimmingCurveVec empty_curves;
    p.setTrimmingCurves(empty_curves);

    TrimmingCurveType c(2, 1);
    c[0] = primal::Point<CoordType, 2> {0.0, 0.0};
    c[1] = primal::Point<CoordType, 2> {1.0, 0.0};
    p.addTrimmingCurve(c);

    EXPECT_TRUE(p.isTrimmed());
    EXPECT_EQ(p.getNumTrimmingCurves(), 1);
    EXPECT_FALSE(p.isInvisible());
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, bezier_extraction)
{
  SLIC_INFO("Testing NURBS Patch Bezier extraction");

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  const int npts_u = 5;
  const int npts_v = 4;

  const int degree_u = 4;
  const int degree_v = 3;

  // clang-format off
  PointType controlPoints[5 * 4] = {
    PointType {0, 0, 0}, PointType {0, 4,  0}, PointType {0, 8, -3}, PointType {0, 12, 0},
    PointType {2, 0, 6}, PointType {2, 4,  0}, PointType {2, 8,  0}, PointType {2, 12, 0},
    PointType {4, 0, 0}, PointType {4, 4,  0}, PointType {4, 8,  3}, PointType {4, 12, 0},
    PointType {6, 0, 0}, PointType {6, 4, -3}, PointType {6, 8,  0}, PointType {6, 12, 0},
    PointType {8, 0, 0}, PointType {8, 4,  0}, PointType {8, 8,  0}, PointType {8, 12, 0}};

  double weights[5 * 4] = {
    1.0, 2.0, 3.0, 2.0,
    2.0, 3.0, 4.0, 3.0,
    3.0, 4.0, 5.0, 4.0,
    4.0, 5.0, 6.0, 5.0,
    5.0, 6.0, 7.0, 6.0};
  // clang-format on

  NURBSPatchType nPatch(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);

  // Do knot insertion, which determines where the Bezier splitting happens
  nPatch.insertKnot_u(0.33, 3);
  nPatch.insertKnot_u(0.66, 1);
  nPatch.insertKnot_u(0.77, 2);

  nPatch.insertKnot_v(0.25, 2);
  nPatch.insertKnot_v(0.5, 1);
  nPatch.insertKnot_v(0.75, 3);

  auto bezier_list = nPatch.extractBezier();

  EXPECT_EQ(bezier_list.size(), 16);

  constexpr int npts = 11;
  double u_pts[npts], v_pts[npts];

  double u_ranges[5] = {0, 0.33, 0.66, 0.77, 1};
  double v_ranges[5] = {0, 0.25, 0.5, 0.75, 1};

  // bezier_list is ordered lexicographically by v, then u
  for(int i = 0; i < 4; ++i)
  {
    for(int j = 0; j < 4; ++j)
    {
      auto& bPatch = bezier_list[i * 4 + j];

      // Loop over the parameter space of each Bezier patch
      axom::numerics::linspace(u_ranges[i], u_ranges[i + 1], u_pts, npts);
      axom::numerics::linspace(v_ranges[j], v_ranges[j + 1], v_pts, npts);

      for(auto u : u_pts)
      {
        for(auto v : v_pts)
        {
          auto pt1 = nPatch.evaluate(u, v);
          auto pt2 = bPatch.evaluate((u - u_ranges[i]) / (u_ranges[i + 1] - u_ranges[i]),
                                     (v - v_ranges[j]) / (v_ranges[j + 1] - v_ranges[j]));

          for(int N = 0; N < DIM; ++N)
          {
            EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
          }
        }
      }
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, evaluation_degenerate)
{
  SLIC_INFO("Testing NURBS patch evaluation with one degenerate axis");
  // Should reduce to a Bezier curve along the nonempty dimension

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSCurveType = primal::NURBSCurve<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  const int degree = 3;
  PointType data[degree + 1] = {PointType {0.6, 1.2, 1.0},
                                PointType {1.3, 1.6, 1.8},
                                PointType {2.9, 2.4, 2.3},
                                PointType {3.2, 3.5, 3.0}};

  NURBSCurveType nCurve(data, degree + 1, degree);
  NURBSPatchType nPatch(data, degree + 1, 1, degree, 0);

  constexpr int npts = 11;
  double t_pts[npts];
  axom::numerics::linspace(0.0, 1.0, t_pts, npts);

  for(auto t : t_pts)
  {
    for(int N = 0; N < DIM; ++N)
    {
      EXPECT_NEAR(nCurve.evaluate(t)[N], nPatch.evaluate(t, 0)[N], 1e-10);
      EXPECT_NEAR(nCurve.evaluate(t)[N], nPatch.evaluate(t, 0.5)[N], 1e-10);
      EXPECT_NEAR(nCurve.evaluate(t)[N], nPatch.evaluate(t, 1.0)[N], 1e-10);
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, extract_degenerate)
{
  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  SLIC_INFO("Testing Bezier extraction on degenerate surface (order 0)");

  const int npts_u = 3;
  const int npts_v = 3;

  // Construct from C-style arrays
  PointType controlPoints[9] = {PointType {0.0, 0.0, 1.0},
                                PointType {0.0, 1.0, 0.0},
                                PointType {0.0, 2.0, 0.0},
                                PointType {1.0, 0.0, 0.0},
                                PointType {1.0, 1.0, -1.0},
                                PointType {1.0, 2.0, 0.0},
                                PointType {2.0, 0.0, 0.0},
                                PointType {2.0, 1.0, 0.0},
                                PointType {2.0, 2.0, 1.0}};

  CoordType weights[9] = {1.0, 2.0, 3.0, 2.0, 3.0, 4.0, 3.0, 4.0, 5.0};

  constexpr int npts = 11;
  double u_pts[npts], v_pts[npts];

  double u_ranges[5];
  double v_ranges[5];

  for(int degree_v = 1; degree_v <= 2; ++degree_v)
  {
    // Degenerate in u, full in v (degrees 1, 2)
    NURBSPatchType nPatch_u(controlPoints, weights, npts_u, npts_v, 0, degree_v);
    auto bezier_list_u = nPatch_u.extractBezier();

    const auto u_spans = nPatch_u.getKnots_u().getNumKnotSpans();
    const auto v_spans = nPatch_u.getKnots_v().getNumKnotSpans();

    EXPECT_EQ(bezier_list_u.size(), npts_u * v_spans);

    axom::numerics::linspace(0.0, 1.0, u_ranges, static_cast<int>(u_spans + 1));
    axom::numerics::linspace(0.0, 1.0, v_ranges, static_cast<int>(v_spans + 1));

    // bezier_list is ordered lexicographically by v, then u
    for(int i = 0; i < u_spans; ++i)
    {
      for(int j = 0; j < v_spans; ++j)
      {
        auto& bPatch = bezier_list_u[i * (v_spans) + j];

        // Loop over the parameter space of each Bezier patch
        axom::numerics::linspace(u_ranges[i], u_ranges[i + 1], u_pts, npts);
        axom::numerics::linspace(v_ranges[j], v_ranges[j + 1], v_pts, npts);

        // Order 0 degree curves are discontinuous, so don't check
        //  the boundaries in parameter space
        for(int ui = 1; ui < npts - 1; ++ui)
        {
          for(int vi = 1; vi < npts - 1; ++vi)
          {
            auto pt1 = nPatch_u.evaluate(u_pts[ui], v_pts[vi]);
            auto pt2 = bPatch.evaluate((u_pts[ui] - u_ranges[i]) / (u_ranges[i + 1] - u_ranges[i]),
                                       (v_pts[vi] - v_ranges[j]) / (v_ranges[j + 1] - v_ranges[j]));

            for(int N = 0; N < DIM; ++N)
            {
              EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
            }
          }
        }
      }
    }
  }

  for(int degree_u = 1; degree_u <= 2; ++degree_u)
  {
    // Degenerate in v, full in u (degree 1, 2)
    NURBSPatchType nPatch_v(controlPoints, weights, npts_u, npts_v, degree_u, 0);
    auto bezier_list_v = nPatch_v.extractBezier();

    const auto u_spans = nPatch_v.getKnots_u().getNumKnotSpans();
    const auto v_spans = nPatch_v.getKnots_v().getNumKnotSpans();

    EXPECT_EQ(bezier_list_v.size(), npts_v * u_spans);

    axom::numerics::linspace(0.0, 1.0, u_ranges, static_cast<int>(u_spans + 1));
    axom::numerics::linspace(0.0, 1.0, v_ranges, static_cast<int>(v_spans + 1));

    // bezier_list is ordered lexicographically by v, then u
    for(int i = 0; i < u_spans; ++i)
    {
      for(int j = 0; j < v_spans; ++j)
      {
        auto& bPatch = bezier_list_v[i * (v_spans) + j];

        // Loop over the parameter space of each Bezier patch
        axom::numerics::linspace(u_ranges[i], u_ranges[i + 1], u_pts, npts);
        axom::numerics::linspace(v_ranges[j], v_ranges[j + 1], v_pts, npts);

        // Order 0 degree curves are discontinuous, so don't check
        //  the boundaries in parameter space
        for(int ui = 1; ui < npts - 1; ++ui)
        {
          for(int vi = 1; vi < npts - 1; ++vi)
          {
            auto pt1 = nPatch_v.evaluate(u_pts[ui], v_pts[vi]);
            auto pt2 = bPatch.evaluate((u_pts[ui] - u_ranges[i]) / (u_ranges[i + 1] - u_ranges[i]),
                                       (v_pts[vi] - v_ranges[j]) / (v_ranges[j + 1] - v_ranges[j]));

            for(int N = 0; N < DIM; ++N)
            {
              EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
            }
          }
        }
      }
    }
  }

  // Degenerate in both u and v
  NURBSPatchType nPatch_uv(controlPoints, npts_u, npts_v, 0, 0);
  auto bezier_list_uv = nPatch_uv.extractBezier();

  EXPECT_EQ(bezier_list_uv.size(), npts_u * npts_v);

  axom::numerics::linspace(0.0, 1.0, u_pts, npts);
  axom::numerics::linspace(0.0, 1.0, v_pts, npts);

  for(auto u : u_pts)
  {
    for(auto v : v_pts)
    {
      auto pt1 = nPatch_uv.evaluate(u, v);

      if(u < 1.0 / 3.0 && v < 1.0 / 3.0)
      {
        auto pt2 = bezier_list_uv[0].evaluate(u, v);
        for(int N = 0; N < DIM; ++N)
        {
          EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
        }
      }
      else if(u < 1.0 / 3.0 && 1.0 / 3.0 < v && v < 2.0 / 3.0)
      {
        auto pt2 = bezier_list_uv[1].evaluate(u, v);
        for(int N = 0; N < DIM; ++N)
        {
          EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
        }
      }
      else if(u < 1.0 / 3.0 && v > 2.0 / 3.0)
      {
        auto pt2 = bezier_list_uv[2].evaluate(u, v);
        for(int N = 0; N < DIM; ++N)
        {
          EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
        }
      }
      else if(1.0 / 3.0 < u && u < 2.0 / 3.0 && v < 1.0 / 3.0)
      {
        auto pt2 = bezier_list_uv[3].evaluate(u, v);
        for(int N = 0; N < DIM; ++N)
        {
          EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
        }
      }
      else if(1.0 / 3.0 < u && u < 2.0 / 3.0 && 1.0 / 3.0 < v && v < 2.0 / 3.0)
      {
        auto pt2 = bezier_list_uv[4].evaluate(u, v);
        for(int N = 0; N < DIM; ++N)
        {
          EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
        }
      }
      else if(1.0 / 3.0 < u && u < 2.0 / 3.0 && v > 2.0 / 3.0)
      {
        auto pt2 = bezier_list_uv[5].evaluate(u, v);
        for(int N = 0; N < DIM; ++N)
        {
          EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
        }
      }
      else if(u > 2.0 / 3.0 && v < 1.0 / 3.0)
      {
        auto pt2 = bezier_list_uv[6].evaluate(u, v);
        for(int N = 0; N < DIM; ++N)
        {
          EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
        }
      }
      else if(u > 2.0 / 3.0 && 1.0 / 3.0 < v && v < 2.0 / 3.0)
      {
        auto pt2 = bezier_list_uv[7].evaluate(u, v);
        for(int N = 0; N < DIM; ++N)
        {
          EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
        }
      }
      else
      {
        auto pt2 = bezier_list_uv[8].evaluate(u, v);
        for(int N = 0; N < DIM; ++N)
        {
          EXPECT_NEAR(pt1[N], pt2[N], 1e-10);
        }
      }
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, reverse_orientation)
{
  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  const int npts_u = 5;
  const int npts_v = 4;

  const int degree_u = 4;
  const int degree_v = 3;

  // clang-format off
  PointType controlPoints[5 * 4] = {
    PointType {0, 0, 0}, PointType {0, 4,  0}, PointType {0, 8, -3}, PointType {0, 12, 0},
    PointType {2, 0, 6}, PointType {2, 4,  0}, PointType {2, 8,  0}, PointType {2, 12, 0},
    PointType {4, 0, 0}, PointType {4, 4,  0}, PointType {4, 8,  3}, PointType {4, 12, 0},
    PointType {6, 0, 0}, PointType {6, 4, -3}, PointType {6, 8,  0}, PointType {6, 12, 0},
    PointType {8, 0, 0}, PointType {8, 4,  0}, PointType {8, 8,  0}, PointType {8, 12, 0}};

  double weights[5 * 4] = {
    1.0, 2.0, 3.0, 2.0,
    2.0, 3.0, 4.0, 3.0,
    3.0, 4.0, 5.0, 4.0,
    4.0, 5.0, 6.0, 5.0,
    5.0, 6.0, 7.0, 6.0};
  // clang-format on

  NURBSPatchType original(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);

  // Add some knots to the patch in the u and v directions to make it more interesting
  original.insertKnot_u(0.3, 2);
  original.insertKnot_u(0.5, 1);

  original.insertKnot_v(0.4, 1);
  original.insertKnot_v(0.6, 2);

  double min_u = 1.0, max_u = 2.0;
  double min_v = -1.0, max_v = 0.5;

  original.rescale_u(min_u, max_u);
  original.rescale_v(min_v, max_v);

  NURBSPatchType reversed(original);

  // Reverse along the u-axis
  reversed.reverseOrientation(0);

  constexpr int npts = 11;
  double u_pts[npts], v_pts[npts];
  axom::numerics::linspace(min_u, max_u, u_pts, npts);
  axom::numerics::linspace(min_v, max_v, v_pts, npts);

  for(auto u : u_pts)
  {
    for(auto v : v_pts)
    {
      PointType o_pt = original.evaluate(u, v);
      PointType r_pt = reversed.evaluate(min_u + max_u - u, v);

      for(int N = 0; N < DIM; ++N)
      {
        EXPECT_NEAR(o_pt[N], r_pt[N], 1e-10);
      }
    }
  }

  // Reverse along the u-axis again, should return to original
  reversed.reverseOrientation(0);
  for(auto u : u_pts)
  {
    for(auto v : v_pts)
    {
      PointType o_pt = original.evaluate(u, v);
      PointType r_pt = reversed.evaluate(u, v);

      for(int N = 0; N < DIM; ++N)
      {
        EXPECT_NEAR(o_pt[N], r_pt[N], 1e-10);
      }
    }
  }

  // Reverse along the v-axis
  reversed.reverseOrientation(1);
  for(auto u : u_pts)
  {
    for(auto v : v_pts)
    {
      PointType o_pt = original.evaluate(u, v);
      PointType r_pt = reversed.evaluate(u, min_v + max_v - v);

      for(int N = 0; N < DIM; ++N)
      {
        EXPECT_NEAR(o_pt[N], r_pt[N], 1e-10);
      }
    }
  }

  // Reverse along the u-axis again
  reversed.reverseOrientation(0);
  for(auto u : u_pts)
  {
    for(auto v : v_pts)
    {
      PointType o_pt = original.evaluate(u, v);
      PointType r_pt = reversed.evaluate(min_u + max_u - u, min_v + max_v - v);

      for(int N = 0; N < DIM; ++N)
      {
        EXPECT_NEAR(o_pt[N], r_pt[N], 1e-10);
      }
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_nurbspatch, swap_axes)
{
  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using NURBSPatchType = primal::NURBSPatch<CoordType, DIM>;

  const int npts_u = 5;
  const int npts_v = 4;

  const int degree_u = 4;
  const int degree_v = 3;

  // clang-format off
  PointType controlPoints[5 * 4] = {
    PointType {0, 0, 0}, PointType {0, 4,  0}, PointType {0, 8, -3}, PointType {0, 12, 0},
    PointType {2, 0, 6}, PointType {2, 4,  0}, PointType {2, 8,  0}, PointType {2, 12, 0},
    PointType {4, 0, 0}, PointType {4, 4,  0}, PointType {4, 8,  3}, PointType {4, 12, 0},
    PointType {6, 0, 0}, PointType {6, 4, -3}, PointType {6, 8,  0}, PointType {6, 12, 0},
    PointType {8, 0, 0}, PointType {8, 4,  0}, PointType {8, 8,  0}, PointType {8, 12, 0}};

  double weights[5 * 4] = {
    1.0, 2.0, 3.0, 2.0,
    2.0, 3.0, 4.0, 3.0,
    3.0, 4.0, 5.0, 4.0,
    4.0, 5.0, 6.0, 5.0,
    5.0, 6.0, 7.0, 6.0};
  // clang-format on

  NURBSPatchType original(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);
  NURBSPatchType swapped(controlPoints, weights, npts_u, npts_v, degree_u, degree_v);

  // Swap the u and v axes
  swapped.swapAxes();

  constexpr int npts = 11;
  double u_pts[npts], v_pts[npts];
  axom::numerics::linspace(0.0, 1.0, u_pts, npts);
  axom::numerics::linspace(0.0, 1.0, v_pts, npts);

  for(auto u : u_pts)
  {
    for(auto v : v_pts)
    {
      PointType o_pt = original.evaluate(u, v);
      PointType s_pt = swapped.evaluate(v, u);

      for(int N = 0; N < DIM; ++N)
      {
        EXPECT_NEAR(o_pt[N], s_pt[N], 1e-10);
      }
    }
  }
}

int main(int argc, char* argv[])
{
  int result = 0;

  ::testing::InitGoogleTest(&argc, argv);

  axom::slic::SimpleLogger logger;

  result = RUN_ALL_TESTS();

  return result;
}

TEST(primal_nurbspatch, zero_weight_bezier_conversion)
{
  using Point = primal::Point<double, 3>;
  using Vector = primal::Vector<double, 3>;
  using Bezier = primal::BezierPatch<double, 3>;
  using Patch = primal::NURBSPatch<double, 3>;
  Bezier bezier(2, 2);
  for(int i = 0; i <= 2; ++i)
    for(int j = 0; j <= 2; ++j) bezier(i, j) = Point {double(i), double(j), double(i + j)};
  bezier(0, 0) = bezier(1, 0) = bezier(0, 1) = Point {0., 0., 0.};
  bezier.makeRational();
  bezier.setWeight(0, 0, 0.);
  bezier.setWeight(1, 1, 0.);
  ASSERT_TRUE(bezier.isValidBezier());
  Patch patch(bezier);
  ASSERT_TRUE(patch.isValidNURBS());
  const auto pieces = patch.extractBezier();
  ASSERT_EQ(pieces.size(), 1);
  EXPECT_TRUE(pieces[0].isValidBezier());
  for(double u : {0., 0.3, 1.})
    for(double v : {0., 0.6, 1.})
      for(int k = 0; k < 3; ++k)
        EXPECT_NEAR(patch.evaluate(u, v)[k], bezier.evaluate(u, v)[k], 1e-12);

  Point value;
  Vector du, dv, duu, dvv, duv;
  patch.evaluateSecondDerivatives(0., 0., value, du, dv, duu, dvv, duv);
  for(int k = 0; k < 3; ++k)
  {
    EXPECT_NEAR(du[k], bezier.du(0., 0.)[k], 1e-12);
    EXPECT_NEAR(dv[k], bezier.dv(0., 0.)[k], 1e-12);
    EXPECT_NEAR(duu[k], bezier.dudu(0., 0.)[k], 1e-12);
    EXPECT_NEAR(dvv[k], bezier.dvdv(0., 0.)[k], 1e-12);
    EXPECT_TRUE(std::isnan(duv[k]));
  }
  EXPECT_TRUE(patch.isocurve_u(0.).isValidNURBS());
  EXPECT_TRUE(patch.isocurve_v(0.).isValidNURBS());
  patch.insertKnot_u(0.5);
  patch.insertKnot_v(0.5);
  EXPECT_TRUE(patch.isValidNURBS());
  for(const auto& piece : patch.extractBezier()) EXPECT_TRUE(piece.isValidBezier());
  EXPECT_NEAR(patch.evaluate(0.3, 0.6)[2], bezier.evaluate(0.3, 0.6)[2], 1e-12);
}

TEST(primal_nurbspatch, zero_weight_repeated_interior_knot)
{
  using Point = primal::Point<double, 3>;
  using Patch = primal::NURBSPatch<double, 3>;
  Patch patch(5, 3, 2, 2);
  for(int i = 0; i < 5; ++i)
    for(int j = 0; j < 3; ++j) patch(i, j) = Point {double(i), double(j), double(i + j)};
  patch(1, 0) = patch(2, 0) = patch(3, 0) = patch(2, 1) = Point {0., 0., 0.};
  patch.makeRational();
  patch.setWeight(2, 0, 0.);
  const axom::Array<double> knots_u {0., 0., 0., 2., 2., 5., 5., 5.};
  const axom::Array<double> knots_v {0., 0., 0., 4., 4., 4.};
  patch.setKnots_u(knots_u, 2);
  patch.setKnots_v(knots_v, 2);
  ASSERT_TRUE(patch.isValidNURBS());
  const auto pieces = patch.extractBezier();
  ASSERT_EQ(pieces.size(), 2);
  EXPECT_TRUE(pieces[0].isValidBezier());
  EXPECT_TRUE(pieces[1].isValidBezier());
  EXPECT_EQ(patch.evaluate(2., 0.), patch(2, 0));
  for(int k = 0; k < 3; ++k)
  {
    EXPECT_NEAR(patch.du(2., 0.)[k], pieces[1].du(0., 0.)[k] / 3., 1e-12);
    EXPECT_NEAR(patch.dv(2., 0.)[k], pieces[1].dv(0., 0.)[k] / 4., 1e-12);
  }
  EXPECT_TRUE(patch.isocurve_u(2.).isValidNURBS());
  EXPECT_TRUE(patch.isocurve_v(0.).isValidNURBS());
  patch(3, 0)[0] = 1.;
  EXPECT_FALSE(patch.isValidNURBS());
}

TEST(primal_nurbspatch, zero_weight_with_degenerate_axis)
{
  using Point = primal::Point<double, 3>;
  using Bezier = primal::BezierPatch<double, 3>;
  using Patch = primal::NURBSPatch<double, 3>;
  for(bool swap : {false, true})
  {
    Bezier bezier(swap ? 2 : 0, swap ? 0 : 2);
    for(int i = 0; i < 3; ++i) bezier(swap ? i : 0, swap ? 0 : i) = Point {double(i), 1., 2.};
    bezier.makeRational();
    bezier.setWeight(swap ? 1 : 0, swap ? 0 : 1, 0.);
    ASSERT_TRUE(bezier.isValidBezier());
    Patch patch(bezier);
    ASSERT_TRUE(patch.isValidNURBS());
    const auto pieces = patch.extractBezier();
    ASSERT_EQ(pieces.size(), 1);
    EXPECT_TRUE(pieces[0].isValidBezier());
    for(double t : {0., 0.3, 1.})
      EXPECT_NEAR(patch.evaluate(swap ? t : 0., swap ? 0. : t)[0],
                  bezier.evaluate(swap ? t : 0., swap ? 0. : t)[0],
                  1e-12);
  }
}

TEST(primal_nurbspatch, zero_weight_at_knot_intersection_and_split)
{
  using Point = primal::Point<double, 3>;
  using Patch = primal::NURBSPatch<double, 3>;
  Patch patch(5, 5, 2, 2);
  for(int i = 0; i < 5; ++i)
    for(int j = 0; j < 5; ++j) patch(i, j) = Point {double(i), double(j), double(i - j)};
  const Point vertex {0.1, 0.2, 0.3};
  patch(2, 2) = patch(1, 2) = patch(3, 2) = patch(2, 1) = patch(2, 3) = vertex;
  patch.makeRational();
  patch.setWeight(2, 2, 0.);
  patch.setWeight(1, 2, 0.7);
  patch.setWeight(3, 2, 1.3);
  patch.setWeight(2, 1, 0.9);
  patch.setWeight(2, 3, 1.1);
  const axom::Array<double> knots {0., 0., 0., 2., 2., 5., 5., 5.};
  patch.setKnots_u(knots, 2);
  patch.setKnots_v(knots, 2);
  ASSERT_TRUE(patch.isValidNURBS());
  EXPECT_EQ(patch.evaluate(2., 2.), vertex);
  for(const auto& piece : patch.extractBezier()) EXPECT_TRUE(piece.isValidBezier());
  EXPECT_TRUE(patch.isocurve_u(2.).isValidNURBS());
  EXPECT_TRUE(patch.isocurve_v(2.).isValidNURBS());
  Patch left, right;
  ASSERT_TRUE(patch.split_u(2., left, right));
  EXPECT_TRUE(left.isValidNURBS());
  EXPECT_TRUE(right.isValidNURBS());
  Patch lower, upper;
  ASSERT_TRUE(right.split_v(2., lower, upper));
  EXPECT_TRUE(lower.isValidNURBS());
  EXPECT_TRUE(upper.isValidNURBS());
  EXPECT_EQ(upper.evaluate(2., 2.), vertex);
  patch.insertKnot_u(0.7, 2);
  patch.insertKnot_v(3.7, 2);
  ASSERT_TRUE(patch.isValidNURBS());
  for(const auto& piece : patch.extractBezier()) EXPECT_TRUE(piece.isValidBezier());
  EXPECT_EQ(patch.evaluate(2., 2.), vertex);
}

TEST(primal_nurbspatch, zero_weight_parameter_space_expansion_is_unchanged)
{
  using Point = primal::Point<double, 3>;
  using Patch = primal::NURBSPatch<double, 3>;
  Patch patch(2, 2);
  patch(0, 0) = patch(0, 1) = patch(1, 0) = Point {0., 0., 0.};
  patch(1, 1) = Point {1., 1., 1.};
  patch(0, 2) = Point {0., 2., 0.};
  patch(1, 2) = Point {1., 2., 0.};
  patch(2, 0) = Point {2., 0., 0.};
  patch(2, 1) = Point {2., 1., 0.};
  patch(2, 2) = Point {2., 2., 0.};
  patch.makeRational();
  patch.setWeight(0, 0, 0.);
  ASSERT_TRUE(patch.isValidNURBS());
  const Patch original = patch;
  patch.expandParameterSpace(0.1, 0.1);
  EXPECT_EQ(patch.getMinKnot_u(), original.getMinKnot_u());
  EXPECT_EQ(patch.getMaxKnot_v(), original.getMaxKnot_v());
  EXPECT_EQ(patch.evaluate(0.4, 0.5), original.evaluate(0.4, 0.5));
  EXPECT_FALSE(patch.isTrimmed());
}

TEST(primal_nurbspatch, zero_interior_weight_parameter_space_expansion)
{
  using Point = primal::Point<double, 3>;
  using Patch = primal::NURBSPatch<double, 3>;
  Patch patch(2, 2);
  for(int i = 0; i < 3; ++i)
    for(int j = 0; j < 3; ++j) patch(i, j) = Point {double(i), double(j), double(i + j)};
  patch.makeRational();
  patch.setWeight(1, 1, 0.);
  ASSERT_TRUE(patch.isValidNURBS());
  const auto expected = patch.evaluate(0.4, 0.6);
  patch.expandParameterSpace(0.1, 0.1, true);
  ASSERT_TRUE(patch.isValidNURBS());
  EXPECT_LT(patch.getMinKnot_u(), 0.);
  EXPECT_GT(patch.getMaxKnot_v(), 1.);
  for(int k = 0; k < 3; ++k) EXPECT_NEAR(patch.evaluate(0.4, 0.6)[k], expected[k], 1e-12);
}

TEST(primal_nurbspatch, zero_weight_insertion_skips_partially_repeated_knots)
{
  using Point = primal::Point<double, 3>;
  using Patch = primal::NURBSPatch<double, 3>;

  // The middle v knot interpolates a grid line, but the cubic u knots do
  // not. Insertion must not repair the zero control at their intersection.
  for(int multiplicity : {1, 2})
  {
    Patch patch(4 + multiplicity, 3, 3, 1);
    for(int i = 0; i < 4 + multiplicity; ++i)
    {
      for(int j = 0; j < 3; ++j)
      {
        patch(i, j) = Point {double(i), double(j), double(i * j)};
      }
    }
    patch(1, 1) = Point {20., -5., 3.};
    patch(2, 1) = Point {30., -6., 3.};
    patch.makeRational();
    patch.setWeight(1, 1, 0.);
    patch.setWeight(2, 1, 0.);
    const axom::Array<double> knots_u = multiplicity == 1
      ? axom::Array<double> {0., 0., 0., 0., 0.5, 1., 1., 1., 1.}
      : axom::Array<double> {0., 0., 0., 0., 0.5, 0.5, 1., 1., 1., 1.};
    const axom::Array<double> knots_v {0., 0., 0.5, 1., 1.};
    patch.setKnots_u(knots_u, 3);
    patch.setKnots_v(knots_v, 1);
    ASSERT_TRUE(patch.isValidNURBS());

    Patch inserted = patch;
    inserted.insertKnot_u(multiplicity == 1 ? 0.25 : 0.75);
    ASSERT_TRUE(inserted.isValidNURBS());
    EXPECT_EQ(inserted.getWeight(2, 1), 0.);
    for(double u : {0., 0.1, 0.25, 0.5, 0.75, 0.9, 1.})
    {
      for(double v : {0., 0.5, 1.})
      {
        for(int k = 0; k < 3; ++k)
        {
          EXPECT_NEAR(inserted.evaluate(u, v)[k], patch.evaluate(u, v)[k], 1e-12);
        }
      }
    }
  }
}

TEST(primal_nurbspatch, zero_weight_high_order_derivatives_on_nonuniform_spans)
{
  using Point = primal::Point<double, 3>;
  using Vector = primal::Vector<double, 3>;
  using Patch = primal::NURBSPatch<double, 3>;

  const Point corner {0.1, 0.2, 0.3};
  auto check_derivatives =
    [&](const Patch& patch, double u, double v, double width_u, double width_v, int sign) {
      EXPECT_EQ(patch.evaluate(u, v), corner);
      Point eval;
      Vector du, dv;
      patch.evaluateFirstDerivatives(u, v, eval, du, dv);
      EXPECT_EQ(eval, corner);
      EXPECT_NEAR(du[0], sign / (2. * width_u), 1e-12);
      EXPECT_NEAR(dv[1], sign / width_v, 1e-12);

      axom::Array<Vector, 2> derivatives;
      patch.evaluateDerivatives(u, v, 6, derivatives);
      EXPECT_EQ(Point(derivatives(0, 0).array()), corner);
      double expected_u = 1.;
      double expected_v = 1.;
      for(int k = 1; k <= 6; ++k)
      {
        expected_u *= double(sign * k) / (2. * width_u);
        expected_v *= double(sign * k) / (2. * width_v);
        EXPECT_NEAR(derivatives(k, 0)[0], expected_u, 1e-12);
        EXPECT_NEAR(derivatives(0, k)[1], 2. * expected_v, 1e-12);
      }
      EXPECT_TRUE(std::isnan(derivatives(1, 1)[0]));
      EXPECT_TRUE(std::isnan(derivatives(6, 1)[0]));

      patch.evaluateDerivatives(u, v, 6, derivatives, true);
      EXPECT_TRUE(std::isnan(derivatives(1, 1)[0]));
      EXPECT_EQ(derivatives(6, 1), Vector(0.));
    };

  Patch patch(3, 3, 2, 2);
  for(int i = 0; i < 3; ++i)
  {
    for(int j = 0; j < 3; ++j)
    {
      patch(i, j) = Point {double(i), double(j), double(i + j)};
    }
  }
  patch(0, 0) = patch(1, 0) = patch(0, 1) = corner;
  patch(2, 0) = Point {1.1, 0.2, 0.3};
  patch(0, 2) = Point {0.1, 2.2, 0.3};
  patch.makeRational();
  patch.setWeight(0, 0, 0.);
  patch.setKnots_u(axom::Array<double> {2., 2., 2., 5., 5., 5.}, 2);
  patch.setKnots_v(axom::Array<double> {4., 4., 4., 8., 8., 8.}, 2);
  ASSERT_TRUE(patch.isValidNURBS());
  check_derivatives(patch, 2., 4., 3., 4., 1);

  patch.reverseOrientation_u();
  patch.reverseOrientation_v();
  ASSERT_TRUE(patch.isValidNURBS());
  check_derivatives(patch, 5., 8., 3., 4., -1);

  // At intersecting full-multiplicity knots, use the right-hand span in
  // each direction and keep derivatives in the original knot coordinates.
  Patch joined(5, 5, 2, 2);
  for(int i = 0; i < 5; ++i)
  {
    for(int j = 0; j < 5; ++j)
    {
      joined(i, j) = Point {double(i), double(j), double(i + j)};
    }
  }
  joined(1, 2) = joined(2, 1) = joined(2, 2) = joined(3, 2) = joined(2, 3) = corner;
  joined(4, 2) = Point {1.1, 0.2, 0.3};
  joined(2, 4) = Point {0.1, 2.2, 0.3};
  joined.makeRational();
  joined.setWeight(2, 2, 0.);
  joined.setKnots_u(axom::Array<double> {0., 0., 0., 2., 2., 5., 5., 5.}, 2);
  joined.setKnots_v(axom::Array<double> {0., 0., 0., 4., 4., 8., 8., 8.}, 2);
  ASSERT_TRUE(joined.isValidNURBS());
  check_derivatives(joined, 2., 4., 3., 4., 1);
}

TEST(primal_nurbspatch, knot_insertion_with_zero_and_nonrational_weights)
{
  using Point = primal::Point<double, 3>;
  using Patch = primal::NURBSPatch<double, 3>;

  for(int mode : {0, 1, 2})
  {
    Patch patch(3, 3);
    for(int i = 0; i < 4; ++i)
    {
      for(int j = 0; j < 4; ++j)
      {
        patch(i, j) = Point {double(i), double(j), 0.1 * i * j};
      }
    }
    if(mode != 0)
    {
      patch.makeRational();
      for(int i = 0; i < 4; ++i)
      {
        for(int j = 0; j < 4; ++j)
        {
          patch.setWeight(i, j, 1. + 0.1 * (i + j));
        }
      }
    }
    if(mode == 2)
    {
      for(int i : {1, 2})
      {
        for(int j : {1, 2})
        {
          patch.setWeight(i, j, 0.);
        }
      }
    }
    ASSERT_TRUE(patch.isValidNURBS());
    Patch inserted = patch;
    inserted.insertKnot_u(0.37);
    inserted.insertKnot_v(0.43);
    ASSERT_TRUE(inserted.isValidNURBS());
    for(double u : {0., 0.2, 0.37, 0.7, 1.})
    {
      for(double v : {0., 0.3, 0.43, 0.8, 1.})
      {
        for(int n = 0; n < 3; ++n)
        {
          EXPECT_NEAR(inserted.evaluate(u, v)[n], patch.evaluate(u, v)[n], 1e-12);
        }
      }
    }
  }
}

TEST(primal_nurbspatch, isocurve_with_degree_zero_axis_and_zero_weight)
{
  using Point = primal::Point<double, 3>;
  using Patch = primal::NURBSPatch<double, 3>;

  Patch patch(2, 3, 0, 2);
  for(int i = 0; i < 2; ++i)
  {
    for(int j = 0; j < 3; ++j)
    {
      patch(i, j) = Point {double(i), double(j), double(i + j)};
    }
  }
  patch.makeRational();
  patch.setWeight(0, 1, 0.);
  ASSERT_TRUE(patch.isValidNURBS());
  for(double u : {0., 0.25, 0.5, 0.75, 1.})
  {
    const auto curve = patch.isocurve_u(u);
    ASSERT_TRUE(curve.isValidNURBS());
    for(double v : {0., 0.3, 1.})
    {
      for(int n = 0; n < 3; ++n)
      {
        EXPECT_NEAR(curve.evaluate(v)[n], patch.evaluate(u, v)[n], 1e-12);
      }
    }
  }
}

TEST(primal_nurbspatch, isocurves_with_zero_weight_interior_controls)
{
  using Point = primal::Point<double, 3>;
  using Patch = primal::NURBSPatch<double, 3>;

  // The zero row and column give each isocurve an inactive interior control.
  // Positive boundary controls keep the surface and both isocurves valid.
  Patch patch(4, 4, 2, 3);
  for(int i = 0; i < 4; ++i)
  {
    for(int j = 0; j < 4; ++j)
    {
      patch(i, j) = Point {double(i), double(j), double(i * j)};
    }
  }
  patch.makeRational();
  for(int i = 0; i < 4; ++i)
  {
    patch.setWeight(i, 1, 0.);
    patch.setWeight(1, i, 0.);
  }
  patch.setKnots_u(axom::Array<double> {0., 0., 0., 0.5, 1., 1., 1.}, 2);
  ASSERT_TRUE(patch.isValidNURBS());

  for(double u : {0.25, 0.5, 0.75})
  {
    const auto curve = patch.isocurve_u(u);
    ASSERT_TRUE(curve.isValidNURBS());
    EXPECT_EQ(curve.getWeight(1), 0.);
    EXPECT_TRUE(patch.boundingBox().contains(curve[1]));
    for(int n = 0; n < 3; ++n)
    {
      EXPECT_TRUE(std::isfinite(curve[1][n]));
    }
    for(double v : {0.15, 0.37, 0.7})
    {
      for(int n = 0; n < 3; ++n)
      {
        EXPECT_NEAR(curve.evaluate(v)[n], patch.evaluate(u, v)[n], 1e-12);
      }
    }
  }

  for(double v : {0.15, 0.37, 0.7})
  {
    const auto curve = patch.isocurve_v(v);
    ASSERT_TRUE(curve.isValidNURBS());
    EXPECT_EQ(curve.getWeight(1), 0.);
    EXPECT_TRUE(patch.boundingBox().contains(curve[1]));
    for(int n = 0; n < 3; ++n)
    {
      EXPECT_TRUE(std::isfinite(curve[1][n]));
    }
    for(double u : {0.25, 0.5, 0.75})
    {
      for(int n = 0; n < 3; ++n)
      {
        EXPECT_NEAR(curve.evaluate(u)[n], patch.evaluate(u, v)[n], 1e-12);
      }
    }
  }
}
