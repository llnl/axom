// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*! 
 * \file primal_bezier_curve.cpp
 * \brief This file tests primal's Bezier curve functionality
 */

#include "gtest/gtest.h"

#include "axom/slic.hpp"

#include "axom/primal/geometry/BezierCurve.hpp"
#include "axom/primal/operators/curvature.hpp"
#include "axom/primal/operators/squared_distance.hpp"

#include <cmath>
#include <limits>

namespace primal = axom::primal;

//------------------------------------------------------------------------------
TEST(primal_beziercurve, sizing_constructors)
{
  constexpr int DIM = 3;
  using CoordType = double;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;
  using CoordsVec = BezierCurveType::CoordsVec;

  // Testing default BezierCurve constructor w/ ord -1
  {
    BezierCurveType bCurve;

    constexpr int expOrder = -1;
    EXPECT_EQ(expOrder, bCurve.getOrder());
    EXPECT_EQ(expOrder + 1, bCurve.getControlPoints().size());
    EXPECT_EQ(expOrder + 1, bCurve.getNumControlPoints());
    EXPECT_EQ(CoordsVec(), bCurve.getControlPoints());
    EXPECT_FALSE(bCurve.isRational());
  }

  // Testing BezierCurve constructor w/ different orders
  for(int ord = -1; ord < 4; ++ord)
  {
    BezierCurveType bCurve(ord);
    EXPECT_EQ(ord, bCurve.getOrder());
    EXPECT_EQ(ord + 1, bCurve.getNumControlPoints());
    EXPECT_EQ(ord + 1, static_cast<int>(bCurve.getControlPoints().size()));
    EXPECT_FALSE(bCurve.isRational());
  }
}

//----------------------------------------------------------------------------------
TEST(primal_beziercurve, point_array_constructors_polynomial)
{
  constexpr int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;
  using CoordsVec = typename BezierCurveType::CoordsVec;

  constexpr int order = 1;
  PointType controlPoints[2] = {PointType {0.6, 1.2, 1.0}, PointType {0.0, 1.6, 1.8}};
  CoordsVec pt_array {controlPoints[0], controlPoints[1]};

  auto checkCurve = [&](const BezierCurveType& bCurve) {
    EXPECT_EQ(order, bCurve.getOrder());
    for(int p = 0; p <= bCurve.getOrder(); ++p)
    {
      EXPECT_EQ(controlPoints[p], bCurve[p]);
    }
    EXPECT_FALSE(bCurve.isRational());
  };

  // test constructor from C-array
  {
    BezierCurveType bCurve(controlPoints, order);
    checkCurve(bCurve);
  }

  // test constructor from ArrayView generated from C-array
  {
    BezierCurveType bCurve(axom::ArrayView<PointType>(controlPoints, order + 1), order);
    checkCurve(bCurve);
  }

  // test constructor from axom Array
  {
    BezierCurveType bCurve(pt_array, order);
    checkCurve(bCurve);
  }

  // test constructor from ArrayView generated from axom Array
  {
    BezierCurveType bCurve(pt_array.view(), order);
    checkCurve(bCurve);
  }
}

//----------------------------------------------------------------------------------
TEST(primal_beziercurve, point_array_constructors_rational)
{
  constexpr int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;
  using CoordsVec = typename BezierCurveType::CoordsVec;
  using WeightsVec = typename BezierCurveType::WeightsVec;

  constexpr int order = 2;
  PointType controlPoints[3] = {PointType {0.6, 1.2, 1.0},
                                PointType {0.0, 1.6, 1.8},
                                PointType {2.0, 2.6, 2.8}};
  double weights[3] = {1., .5, 1.};

  CoordsVec pts {controlPoints[0], controlPoints[1], controlPoints[2]};
  WeightsVec wts {weights[0], weights[1], weights[2]};

  auto checkCurve = [&](const BezierCurveType& bCurve) {
    EXPECT_EQ(order, bCurve.getOrder());
    for(int p = 0; p <= bCurve.getOrder(); ++p)
    {
      EXPECT_EQ(controlPoints[p], bCurve[p]);
      EXPECT_EQ(weights[p], bCurve.getWeight(p));
    }
    EXPECT_TRUE(bCurve.isRational());
  };

  // test constructor from C-array
  {
    BezierCurveType bCurve(controlPoints, weights, order);
    checkCurve(bCurve);
  }

  // test constructor from ArrayViews over the C-arrays
  {
    BezierCurveType bCurve(axom::ArrayView<PointType>(controlPoints, order + 1),
                           axom::ArrayView<double>(weights, order + 1),
                           order);
    checkCurve(bCurve);
  }

  // test constructor from axom Arrays
  {
    BezierCurveType bCurve(pts, wts, order);
    checkCurve(bCurve);
  }

  // test constructor from ArrayViews over the axom arrays
  {
    BezierCurveType bCurve(pts.view(), wts.view(), order);
    checkCurve(bCurve);
  }
}

//----------------------------------------------------------------------------------
TEST(primal_beziercurve, set_order)
{
  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

  SLIC_INFO("Test adding control points to empty Bezier curve");

  BezierCurveType bCurve;
  EXPECT_EQ(-1, bCurve.getOrder());
  EXPECT_EQ(0, bCurve.getNumControlPoints());

  const int order = 1;
  PointType controlPoints[2] = {PointType {0.6, 1.2, 1.0}, PointType {0.0, 1.6, 1.8}};

  bCurve.setOrder(order);
  EXPECT_EQ(order, bCurve.getOrder());
  EXPECT_EQ(order + 1, bCurve.getNumControlPoints());

  bCurve[0] = controlPoints[0];
  bCurve[1] = controlPoints[1];

  for(int p = 0; p <= bCurve.getOrder(); ++p)
  {
    EXPECT_EQ(controlPoints[p], bCurve[p]);
  }

  bCurve.clear();
  EXPECT_EQ(-1, bCurve.getOrder());
  EXPECT_EQ(0, bCurve.getNumControlPoints());
  EXPECT_FALSE(bCurve.isRational());
}

//------------------------------------------------------------------------------
TEST(primal_beziercurve, evaluate)
{
  SLIC_INFO("Testing Bezier evaluation");

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

  const int max_order = 3;
  PointType data[max_order + 1] = {PointType {0.6, 1.2, 1.0},
                                   PointType {1.3, 1.6, 1.8},
                                   PointType {2.9, 2.4, 2.3},
                                   PointType {3.2, 3.5, 3.0}};

  // clang-format off
  PointType exp_vals[4][3] = {{PointType {0.6, 1.2, 1.0}, PointType {  0.6,    1.2,    1.0}, PointType {0.6, 1.2, 1.0}},
                              {PointType {0.6, 1.2, 1.0}, PointType { 0.95,    1.4,    1.4}, PointType {1.3, 1.6, 1.8}},
                              {PointType {0.6, 1.2, 1.0}, PointType {1.525,    1.7,  1.725}, PointType {2.9, 2.4, 2.3}},
                              {PointType {0.6, 1.2, 1.0}, PointType { 2.05, 2.0875, 2.0375}, PointType {3.2, 3.5, 3.0}}};
  // clang-format on

  // Test evaluation at various orders, using the first `ord`
  //  points in `data` as control points.
  for(int ord = 0; ord <= max_order; ++ord)
  {
    BezierCurveType curve(data, ord);

    PointType calc_start = curve.evaluate(0.0);
    PointType calc_mid = curve.evaluate(0.5);
    PointType calc_end = curve.evaluate(1.0);

    for(int i = 0; i < DIM; ++i)
    {
      EXPECT_NEAR(calc_start[i], exp_vals[ord][0][i], 1e-15);
      EXPECT_NEAR(calc_mid[i], exp_vals[ord][1][i], 1e-15);
      EXPECT_NEAR(calc_end[i], exp_vals[ord][2][i], 1e-15);
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_beziercurve, degree_elevate_preserves_geometry)
{
  using CoordType = double;
  constexpr int DIM = 3;
  using PointType = primal::Point<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

  constexpr CoordType eps = 1e-12;

  PointType data[4] = {PointType {0.6, 1.2, 1.0},
                       PointType {1.3, 1.6, 1.8},
                       PointType {2.9, 2.4, 2.3},
                       PointType {3.2, 3.5, 3.0}};

  BezierCurveType poly(data, 3);
  CoordType weights[4] = {1.0, 0.5, 2.0, 1.25};
  BezierCurveType rat(data, weights, 3);

  auto check_preserve = [&](BezierCurveType curve, int target_degree) {
    const CoordType ts[] = {0.0, 0.1, 0.3, 0.7, 1.0};
    axom::Array<PointType> before;
    before.reserve(5);
    for(CoordType t : ts)
    {
      before.push_back(curve.evaluate(t));
    }

    curve.degreeElevate(target_degree);
    EXPECT_EQ(target_degree, curve.getOrder());
    for(int k = 0; k < 5; ++k)
    {
      const PointType after = curve.evaluate(ts[k]);
      EXPECT_NEAR(after[0], before[k][0], eps);
      EXPECT_NEAR(after[1], before[k][1], eps);
      EXPECT_NEAR(after[2], before[k][2], eps);
    }
  };

  check_preserve(poly, 4);
  check_preserve(poly, 5);
  check_preserve(rat, 4);
  check_preserve(rat, 5);

  poly.degreeElevate(2);
  EXPECT_EQ(3, poly.getOrder());
}

//------------------------------------------------------------------------------
TEST(primal_beziercurve_, first_derivatives)
{
  SLIC_INFO("Testing Bezier derivative calculation");

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using VectorType = primal::Vector<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

  const int max_order = 3;
  PointType data[max_order + 1] = {PointType {0.6, 1.2, 1.0},
                                   PointType {1.3, 1.6, 1.8},
                                   PointType {2.9, 2.4, 2.3},
                                   PointType {3.2, 3.5, 3.0}};

  // clang-format off
  VectorType exp_vals[4][3] = {{VectorType {0.0, 0.0, 0.0}, VectorType { 0.0,   0.0,   0.0}, VectorType {0.0, 0.0, 0.0}},
                               {VectorType {0.7, 0.4, 0.8}, VectorType { 0.7,   0.4,   0.8}, VectorType {0.7, 0.4, 0.8}},
                               {VectorType {1.4, 0.8, 1.6}, VectorType { 2.3,   1.2,   1.3}, VectorType {3.2, 1.6, 1.0}},
                               {VectorType {2.1, 1.2, 2.4}, VectorType {3.15, 2.325, 1.875}, VectorType {0.9, 3.3, 2.1}}};
  // clang-format on

  // Test derivative calculation at various orders, using the first `ord`
  //  points in `data` as control points.
  for(int ord = 0; ord <= max_order; ++ord)
  {
    BezierCurveType curve(data, ord);

    VectorType calc_start = curve.dt(0.0);
    VectorType calc_mid = curve.dt(0.5);
    VectorType calc_end = curve.dt(1.0);

    for(int i = 0; i < DIM; ++i)
    {
      EXPECT_NEAR(calc_start[i], exp_vals[ord][0][i], 1e-15);
      EXPECT_NEAR(calc_mid[i], exp_vals[ord][1][i], 1e-15);
      EXPECT_NEAR(calc_end[i], exp_vals[ord][2][i], 1e-15);
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_beziercurve_, second_derivative)
{
  SLIC_INFO("Testing Bezier second derivative calculation");

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using VectorType = primal::Vector<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

  const int max_order = 3;
  PointType data[max_order + 1] = {PointType {0.6, 1.2, 1.0},
                                   PointType {1.3, 1.6, 1.8},
                                   PointType {2.9, 2.4, 2.3},
                                   PointType {3.2, 3.5, 3.0}};

  // clang-format off
  VectorType exp_vals[4][3] = {{VectorType {0.0, 0.0,  0.0}, VectorType { 0.0, 0.0,  0.0}, VectorType { 0.0, 0.0,  0.0}},
                               {VectorType {0.0, 0.0,  0.0}, VectorType { 0.0, 0.0,  0.0}, VectorType { 0.0, 0.0,  0.0}},
                               {VectorType {1.8, 0.8, -0.6}, VectorType { 1.8, 0.8, -0.6}, VectorType { 1.8, 0.8, -0.6}},
                               {VectorType {5.4, 2.4, -1.8}, VectorType {-1.2, 2.1, -0.3}, VectorType {-7.8, 1.8,  1.2}}};
  // clang-format on

  // Test evaluation at various orders, using the first `ord`
  //  points in `data` as control points.
  for(int ord = 0; ord <= max_order; ++ord)
  {
    BezierCurveType curve(data, ord);

    VectorType calc_start = curve.dtdt(0.0);
    VectorType calc_mid = curve.dtdt(0.5);
    VectorType calc_end = curve.dtdt(1.0);

    for(int i = 0; i < DIM; ++i)
    {
      EXPECT_NEAR(calc_start[i], exp_vals[ord][0][i], 1e-14);
      EXPECT_NEAR(calc_mid[i], exp_vals[ord][1][i], 1e-14);
      EXPECT_NEAR(calc_end[i], exp_vals[ord][2][i], 1e-14);
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_beziercurve_, batch_derivatives)
{
  SLIC_INFO("Testing Bezier batched derivative calculations");

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using VectorType = primal::Vector<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

  const int max_order = 3;
  PointType data[max_order + 1] = {PointType {0.6, 1.2, 1.0},
                                   PointType {1.3, 1.6, 1.8},
                                   PointType {2.9, 2.4, 2.3},
                                   PointType {3.2, 3.5, 3.0}};

  const double t = 0.6;
  PointType batch1_val, batch2_val;
  VectorType batch1_dt, batch2_dt, batch2_dtdt;

  // Test the derivative calculations on various orders
  for(int ord = 0; ord <= max_order; ++ord)
  {
    BezierCurveType curve(data, ord);

    curve.evaluateFirstDerivative(t, batch1_val, batch1_dt);
    curve.evaluateSecondDerivative(t, batch2_val, batch2_dt, batch2_dtdt);
    for(int i = 0; i < DIM; ++i)
    {
      EXPECT_NEAR(curve.evaluate(t)[i], batch1_val[i], 1e-15);
      EXPECT_NEAR(curve.dt(t)[i], batch1_dt[i], 1e-15);

      EXPECT_NEAR(curve.evaluate(t)[i], batch2_val[i], 1e-15);
      EXPECT_NEAR(curve.dt(t)[i], batch2_dt[i], 1e-15);
      EXPECT_NEAR(curve.dtdt(t)[i], batch2_dtdt[i], 1e-15);
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_beziercurve, curvature)
{
  constexpr int DIM = 2;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

  PointType controlPoints[3] = {PointType {0.0, 0.0}, PointType {0.5, 0.5}, PointType {1.0, 0.0}};
  BezierCurveType curve(controlPoints, 2);

  for(const CoordType t : {0.25, 0.5, 0.75})
  {
    const CoordType denom = 1. + (2. * t - 1.) * (2. * t - 1.);
    const CoordType expectedCurvature = -2. / std::pow(denom, 1.5);
    const CoordType expectedCurvatureDerivative = 12. * (2. * t - 1.) / std::pow(denom, 2.5);

    EXPECT_NEAR(curve.curvature(t), expectedCurvature, 1e-14);
    EXPECT_NEAR(curve.curvatureDerivative(t), expectedCurvatureDerivative, 1e-14);
  }
}

//------------------------------------------------------------------------------
TEST(primal_curvature_operator, curvature_derivative_2d)
{
  using VectorType = primal::Vector<double, 2>;

  const VectorType D1 {1.0, 1.0};
  const VectorType D2 {0.0, 2.0};
  const VectorType D3 {0.0, 0.0};

  EXPECT_NEAR(primal::curvatureDerivative(D1, D2, D3), -3.0 / std::sqrt(2.0), 1e-14);

  // For (t, t^3), signed curvature crosses zero with slope 6 at t = 0.
  const VectorType tangent {1.0, 0.0};
  const VectorType zero {0.0, 0.0};
  const VectorType third {0.0, 6.0};
  EXPECT_EQ(6.0, primal::curvatureDerivative(tangent, zero, third));
}

//------------------------------------------------------------------------------
TEST(primal_curvature_operator, curvature_derivative_3d)
{
  using VectorType = primal::Vector<double, 3>;

  const VectorType D1 {1.0, 1.0, 0.0};
  const VectorType D2 {0.0, -2.0, 0.0};
  const VectorType D3 {0.0, 0.0, 0.0};

  EXPECT_NEAR(primal::curvatureDerivative(D1, D2, D3), 3.0 / std::sqrt(2.0), 1e-14);
}

//------------------------------------------------------------------------------
TEST(primal_curvature_operator, curvature_derivative_3d_underflow)
{
  auto check = [](auto h) {
    using T = decltype(h);
    using VectorType = primal::Vector<T, 3>;

    // With unit speed and perpendicular acceleration, curvature is |h|.
    // Its derivative is the component of D3 along the acceleration.
    const VectorType D1 {1, 0, 0};
    const VectorType D2 {0, h, 0};
    const VectorType D3 {0, 6, 0};
    EXPECT_EQ(std::abs(h), primal::curvature(D1, D2));
    EXPECT_EQ(h > 0 ? 6 : -6, primal::curvatureDerivative(D1, D2, D3));

    // If D3 equals D2, the unnormalized dot product also underflows.
    EXPECT_EQ(std::abs(h), primal::curvatureDerivative(D1, D2, D2));
  };

  // Each value is representable, but its square rounds to zero.
  check(1e-24f);
  check(-1e-24f);
  check(1e-200);
  check(-1e-200);

  // A subnormal squared norm also loses precision. The acceleration direction
  // is (0, 3/5, 4/5), so the projection of D3 onto it is 4.
  using Vec = primal::Vector<float, 3>;
  const Vec D1 {1, 0, 0};
  const Vec D2 {0, 3e-22f, 4e-22f};
  const Vec D3 {0, 0, 5};
  EXPECT_FLOAT_EQ(5e-22f, primal::curvature(D1, D2));
  EXPECT_FLOAT_EQ(4.f, primal::curvatureDerivative(D1, D2, D3));

  // The norm of (0, -s, s) rounds to s, so dividing by it gives a
  // direction of length sqrt(2) instead of a unit direction.
  auto check_subnormal = [](auto s) {
    using T = decltype(s);
    using VectorType = primal::Vector<T, 3>;
    const VectorType D1 {1, 0, 0};
    const VectorType D2 {0, s, s};
    const VectorType D3 {0, 1, 1};
    EXPECT_NEAR(std::sqrt(T(2)),
                primal::curvatureDerivative(D1, D2, D3),
                4 * std::numeric_limits<T>::epsilon());
  };
  check_subnormal(std::numeric_limits<float>::denorm_min());
  check_subnormal(std::numeric_limits<double>::denorm_min());
}

//------------------------------------------------------------------------------
TEST(primal_curvature_operator, curvature_derivative_3d_isolated_zeros)
{
  using VectorType = primal::Vector<double, 3>;

  // For (t, t^3, 0), curvature behaves like 6 |t| near zero.
  // Even very small nonzero curvatures must retain the two distinct slopes.
  auto cubic = [](double t) {
    const VectorType D1 {1.0, 3 * t * t, 0.0};
    const VectorType D2 {0.0, 6 * t, 0.0};
    const VectorType D3 {0.0, 6.0, 0.0};
    return primal::curvatureDerivative(D1, D2, D3);
  };
  EXPECT_NEAR(-6.0, cubic(-1e-18), 1e-14);
  EXPECT_EQ(0.0, cubic(0.0));  // By convention at the cusp.
  EXPECT_NEAR(6.0, cubic(1e-18), 1e-14);

  // For (t, t^4, 0), curvature behaves like 12 t^2 and is smooth at zero.
  auto quartic = [](double t) {
    const VectorType D1 {1.0, 4 * t * t * t, 0.0};
    const VectorType D2 {0.0, 12 * t * t, 0.0};
    const VectorType D3 {0.0, 24 * t, 0.0};
    return primal::curvatureDerivative(D1, D2, D3);
  };
  EXPECT_NEAR(-24e-6, quartic(-1e-6), 1e-14);
  EXPECT_EQ(0.0, quartic(0.0));
  EXPECT_NEAR(24e-6, quartic(1e-6), 1e-14);
}

//------------------------------------------------------------------------------
TEST(primal_beziercurve, curvature_derivative_3d_straight)
{
  using PointType = primal::Point<double, 3>;
  using BezierCurveType = primal::BezierCurve<double, 3>;

  // The curve (2t + t^2, 0, 0) has parallel, nonzero first and second derivatives.
  const PointType data[] = {PointType {0.0, 0.0, 0.0},
                            PointType {1.0, 0.0, 0.0},
                            PointType {3.0, 0.0, 0.0}};
  const BezierCurveType curve(data, 2);

  // In a general direction the cross product may be nonzero due to roundoff.
  const PointType oblique[] = {PointType {0.0, 0.0, 0.0},
                               PointType {0.3, 0.7, -1.1},
                               PointType {0.9, 2.1, -3.3}};
  const BezierCurveType obliqueCurve(oblique, 2);

  for(double t : {0.0, 0.3, 0.5, 1.0})
  {
    EXPECT_EQ(0.0, curve.curvature(t));
    EXPECT_EQ(0.0, curve.curvatureDerivative(t));
    EXPECT_NEAR(0.0, obliqueCurve.curvature(t), 1e-14);
    EXPECT_NEAR(0.0, obliqueCurve.curvatureDerivative(t), 1e-13);
  }
}

//------------------------------------------------------------------------------
TEST(primal_curvature_operator, curvature_derivative_3d_wavy_curve)
{
  using CoordType = double;
  using VectorType = primal::Vector<CoordType, 3>;

  constexpr CoordType radius = 1.0;
  constexpr CoordType amplitude = 0.5;
  constexpr CoordType frequency = 20.0;

  auto D1 = [=](CoordType theta) {
    return VectorType {-radius * std::sin(theta),
                       radius * std::cos(theta),
                       -amplitude * frequency * std::sin(frequency * theta)};
  };

  auto D2 = [=](CoordType theta) {
    return VectorType {-radius * std::cos(theta),
                       -radius * std::sin(theta),
                       -amplitude * frequency * frequency * std::cos(frequency * theta)};
  };

  auto D3 = [=](CoordType theta) {
    return VectorType {radius * std::sin(theta),
                       -radius * std::cos(theta),
                       amplitude * frequency * frequency * frequency * std::sin(frequency * theta)};
  };

  auto curvatureFromTheta = [&](CoordType theta) {
    const auto d1 = D1(theta);
    const auto d2 = D2(theta);
    return VectorType::cross_product(d1, d2).norm() / std::pow(d1.norm(), 3.0);
  };

  constexpr CoordType h = 1.e-7;
  for(const CoordType theta : {0.13, 0.41, 0.77, 1.19})
  {
    const auto d1 = D1(theta);
    const auto d2 = D2(theta);
    const auto d3 = D3(theta);

    const CoordType curvatureExpected = curvatureFromTheta(theta);
    const CoordType curvatureDerivativeExpected =
      (curvatureFromTheta(theta + h) - curvatureFromTheta(theta - h)) / (2.0 * h);

    EXPECT_NEAR(primal::curvature(d1, d2), curvatureExpected, 1e-12);
    EXPECT_NEAR(primal::curvatureDerivative(d1, d2, d3), curvatureDerivativeExpected, 1e-5);
  }
}

//------------------------------------------------------------------------------
TEST(primal_beziercurve, curvature_reverse_orientation)
{
  constexpr int DIM = 2;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

  PointType controlPoints[3] = {PointType {0.0, 0.0}, PointType {0.5, 0.5}, PointType {1.0, 0.0}};
  BezierCurveType curve(controlPoints, 2);
  BezierCurveType reversed(curve);
  reversed.reverseOrientation();

  for(const CoordType t : {0.0, 0.25, 0.5, 0.75, 1.0})
  {
    EXPECT_NEAR(curve.curvature(t), -reversed.curvature(1.0 - t), 1e-14);
    EXPECT_NEAR(curve.curvatureDerivative(t), reversed.curvatureDerivative(1.0 - t), 1e-14);
  }
}

//------------------------------------------------------------------------------
TEST(primal_beziercurve, split_cubic)
{
  SLIC_INFO("Testing Bezier splitting of a cubic");

  const int DIM = 3;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

  const int order = 3;
  PointType data[order + 1] = {PointType {0.6, 1.2, 1.0},
                               PointType {1.3, 1.6, 1.8},
                               PointType {2.9, 2.4, 2.3},
                               PointType {3.2, 3.5, 3.0}};
  BezierCurveType b2Curve(data, order);

  BezierCurveType b3Curve(order);  // Checks split with order constructor
  BezierCurveType b4Curve;         // Checks split with default constructor
  b2Curve.split(.5, b3Curve, b4Curve);

  // clang-format off
  PointType b3Coords[4] = {PointType {  0.6,    1.2,    1.0}, 
                           PointType {  .95,    1.4,    1.4},
                           PointType {1.525,    1.7,  1.725}, 
                           PointType { 2.05, 2.0875, 2.0375}};
                           
                           
  PointType b4Coords[4] = {PointType{  2.05, 2.0875, 2.0375},
                           PointType{ 2.575,  2.475,   2.35},
                           PointType{  3.05,   2.95,   2.65},
                           PointType{   3.2,    3.5,    3.0}};
  // clang-format on        

  BezierCurveType b3True(b3Coords, 3);
  BezierCurveType b4True(b4Coords, 3);
  for(int i = 0; i < DIM; ++i)
  {
    for(int p = 0; p <= order; ++p)
    {
      EXPECT_DOUBLE_EQ(b3Curve[p][i], b3True[p][i]);
      EXPECT_DOUBLE_EQ(b4Curve[p][i], b4True[p][i]);
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_beziercurve, split_point)
{
  SLIC_INFO("Testing Bezier splitting for order 0");

  const int DIM = 2;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

  // Test order-0
  {
    const int order = 0;
    PointType data[order + 1] = {PointType::make_point(0.6, 1.2)};
    BezierCurveType b(data, order);

    BezierCurveType c1, c2;
    b.split(0.5, c1, c2);

    for(int i = 0; i < DIM; ++i)
    {
      EXPECT_DOUBLE_EQ(data[0][i], c1[0][i]);
      EXPECT_DOUBLE_EQ(data[0][i], c2[0][i]);
    }
  }
}

TEST(primal_beziercurve, split_linear)
{
  SLIC_INFO("Testing Bezier splitting for order 1");

  const int DIM = 2;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

  const int order = 1;
  PointType data[order + 1] = {PointType {-1, -5}, PointType {1, 5}};
  BezierCurveType b(data, order);

  {
    BezierCurveType c1, c2;
    b.split(0.5, c1, c2);

    EXPECT_DOUBLE_EQ(-1., c1[0][0]);
    EXPECT_DOUBLE_EQ(-5., c1[0][1]);
    EXPECT_DOUBLE_EQ(0., c1[1][0]);
    EXPECT_DOUBLE_EQ(0., c1[1][1]);

    EXPECT_DOUBLE_EQ(0., c2[0][0]);
    EXPECT_DOUBLE_EQ(0., c2[0][1]);
    EXPECT_DOUBLE_EQ(1., c2[1][0]);
    EXPECT_DOUBLE_EQ(5., c2[1][1]);
  }

  {
    BezierCurveType c1, c2;
    const double t = 0.25;
    b.split(0.25, c1, c2);

    PointType interp = PointType::lerp(data[0], data[1], t);

    for(int i = 0; i < DIM; ++i)
    {
      EXPECT_DOUBLE_EQ(data[0][i], c1[0][i]);
      EXPECT_DOUBLE_EQ(interp[i], c1[1][i]);

      EXPECT_DOUBLE_EQ(interp[i], c2[0][i]);
      EXPECT_DOUBLE_EQ(data[1][i], c2[1][i]);
    }
  }
}

TEST(primal_beziercurve, split_quadratic)
{
  SLIC_INFO("Testing Bezier splitting for order 2");

  const int DIM = 2;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

  const double t = .42;
  const int order = 2;

  // Control points for the three levels of the quadratic de Casteljau algorithm
  PointType lev0[3] = {PointType {1.1, 1.1},
                       PointType {5.5, 5.5},
                       PointType {9.9, 2.2}};

  PointType lev1[2] = {PointType::lerp(lev0[0], lev0[1], t),
                       PointType::lerp(lev0[1], lev0[2], t)};

  PointType lev2[1] = {PointType::lerp(lev1[0], lev1[1], t)};

  BezierCurveType b(lev0, order);

  // Define expected control points for curves 1 and 2
  BezierCurveType expC1(order);
  expC1[0] = lev0[0];
  expC1[1] = lev1[0];
  expC1[2] = lev2[0];

  BezierCurveType expC2(order);
  expC2[0] = lev2[0];
  expC2[1] = lev1[1];
  expC2[2] = lev0[2];

  // Split the curve
  BezierCurveType c1, c2;
  b.split(t, c1, c2);

  SLIC_INFO(""                                          //
            << "Original quadratic: " << b              //
            << "\nCurves after splitting at t = " << t  //
            << "\n\t c1: " << c1                        //
            << "\n\t c2: " << c2);

  // Check values
  for(int p = 0; p <= order; ++p)
  {
    for(int i = 0; i < DIM; ++i)
    {
      EXPECT_DOUBLE_EQ(expC1[p][i], c1[p][i]);
      EXPECT_DOUBLE_EQ(expC2[p][i], c2[p][i]);
    }
  }
}

TEST(primal_beziercurve, split_reused_outputs)
{
  using Curve = primal::BezierCurve<double, 2>;
  using PointType = Curve::PointType;

  const PointType points[] = {PointType {0, 0}, PointType {1, 2}, PointType {2, 0}};
  const double weights[] = {1, 5, 1};
  const Curve polynomial(points, 2);
  const Curve rational(points, weights, 2);

  // Map the child's unit interval back to its interval on the parent.
  auto check_child = [](const Curve& parent, const Curve& child, double t0, double t1) {
    EXPECT_EQ(parent.isRational(), child.isRational());
    for(double s : {0.0, 0.25, 0.5, 0.75, 1.0})
    {
      const PointType expected = parent.evaluate(t0 + s * (t1 - t0));
      const PointType actual = child.evaluate(s);
      for(int i = 0; i < 2; ++i)
      {
        EXPECT_NEAR(expected[i], actual[i], 1e-14);
      }
    }
  };

  constexpr double t = 0.25;
  Curve left = rational;
  Curve right = rational;
  polynomial.split(t, left, right);
  check_child(polynomial, left, 0.0, t);
  check_child(polynomial, right, t, 1.0);

  rational.split(t, left, right);
  check_child(rational, left, 0.0, t);
  check_child(rational, right, t, 1.0);

  // The input curve can also serve as the first output.
  left = polynomial;
  left.split(t, left, right);
  check_child(polynomial, left, 0.0, t);
  check_child(polynomial, right, t, 1.0);
}

//------------------------------------------------------------------------------
TEST(primal_beziercurve, isLinear)
{
  SLIC_INFO("Testing isLinear() on Bezier curves");

  const int DIM = 2;
  using CoordType = double;
  using PointType = primal::Point<CoordType, DIM>;
  using VectorType = primal::Vector<CoordType, DIM>;
  using SegmentType = primal::Segment<CoordType, DIM>;
  using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

  // order 0 -- always true
  {
    const int order = 0;
    auto curve = BezierCurveType(order);
    EXPECT_TRUE(curve.isLinear());

    curve[0] = PointType::make_point(1., 1.);
    EXPECT_TRUE(curve.isLinear());
  }

  // order 1 -- always true
  {
    const int order = 1;
    auto curve = BezierCurveType(order);
    EXPECT_TRUE(curve.isLinear());

    curve[0] = PointType {1., 1.8};
    curve[1] = PointType {-12., 3.5};
    EXPECT_TRUE(curve.isLinear());
  }

  // order 2
  {
    const int order = 2;
    auto curve = BezierCurveType(order);
    EXPECT_TRUE(curve.isLinear());

    // straight line
    curve[0] = PointType {1, 1};
    curve[1] = PointType {2, 2};
    curve[2] = PointType {3, 3};
    EXPECT_TRUE(curve.isLinear());

    // move middle point and check linearity with different tolerances
    VectorType v(curve[2], curve[0]);
    auto normal = VectorType {-v[1], v[0]};
    curve[1].array() += 0.005 * normal.array();
    SLIC_INFO("Updated curve: " << curve);

    SegmentType s(curve[2], curve[0]);
    SLIC_INFO("Sq dist: " << primal::squared_distance(curve[1], s));

    // linear for a coarse tolerance
    {
      const double tol = 0.1;
      const double tol_sq = tol * tol;
      EXPECT_TRUE(curve.isLinear(tol_sq));
    }

    // non-linear for a finer tolerance
    {
      const double tol = 0.01;
      const double tol_sq = tol * tol;
      EXPECT_FALSE(curve.isLinear(tol_sq));
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_beziercurve, isLinear_squared_tolerance_per_point)
{
  using PointType = primal::Point<double, 2>;
  using BezierCurveType = primal::BezierCurve<double, 2>;

  // Each interior point is exactly at the squared tolerance in both modes.
  // Summing the squared distances would give three times the tolerance.
  constexpr double height = 0.125;
  constexpr double tol = height * height;
  const PointType data[] = {PointType {0., 0.},
                            PointType {1., height},
                            PointType {2., height},
                            PointType {3., height},
                            PointType {4., 0.}};
  BezierCurveType curve(data, 4);
  EXPECT_TRUE(curve.isLinear(tol));
  EXPECT_TRUE(curve.isLinear(tol, true));

  const primal::Segment<double, 2> segment(data[0], data[4]);
  for(double t : {0.1, 0.3, 0.5, 0.7, 0.9})
  {
    EXPECT_LE(primal::squared_distance(curve.evaluate(t), segment), tol);
  }

  // One point beyond the tolerance suffices to reject the curve.
  curve[2][1] = 2 * height;
  EXPECT_FALSE(curve.isLinear(tol));
  EXPECT_FALSE(curve.isLinear(tol, true));
}

//------------------------------------------------------------------------------
TEST(primal_beziercurve, reverseOrientation)
{
  SLIC_INFO("Testing reverseOrientation() on Bezier curves");

  {
    const int DIM = 2;
    using CoordType = double;
    using PointType = primal::Point<CoordType, DIM>;
    using BezierCurveType = primal::BezierCurve<CoordType, DIM>;

    // test different orders
    for(int order = 0; order <= 10; ++order)
    {
      // control points for curve monotonically increase
      axom::Array<PointType> pts(order + 1);
      for(int i = 0; i <= order; ++i)
      {
        pts[i] = PointType(i);
      }
      BezierCurveType curve(pts.data(), order);

      for(int i = 1; i <= order; ++i)
      {
        EXPECT_GT(curve[i][0], curve[i - 1][0]);
      }

      // create a reversed curve and check that it monotonically decreases
      BezierCurveType reversed = curve;
      reversed.reverseOrientation();

      for(int i = 1; i <= order; ++i)
      {
        EXPECT_LT(reversed[i][0], reversed[i - 1][0]);
      }

      // Check that the control points are actually reversed
      for(int i = 0; i <= order; ++i)
      {
        EXPECT_EQ(curve[i], reversed[order - i]);
      }

      // check that reversing again reverts to the original
      BezierCurveType reversedAgain = reversed;
      reversedAgain.reverseOrientation();
      EXPECT_EQ(curve, reversedAgain);
    }
  }
}

//------------------------------------------------------------------------------

int main(int argc, char* argv[])
{
  int result = 0;

  ::testing::InitGoogleTest(&argc, argv);

  axom::slic::SimpleLogger logger;

  result = RUN_ALL_TESTS();

  return result;
}
