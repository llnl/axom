// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*! 
 * \file primal_knot_vector.cpp
 * \brief This file tests primal's knot vector functionality
 */

#include "gtest/gtest.h"

#include "axom/slic.hpp"

#include "axom/core.hpp"
#include "axom/primal/geometry/KnotVector.hpp"

#include <cmath>
#include <limits>

namespace primal = axom::primal;

//------------------------------------------------------------------------------
TEST(primal_knotvector, default_constructor)
{
  primal::KnotVector<double> kvector;

  constexpr axom::IndexType zero {0};

  EXPECT_EQ(-1, kvector.getDegree());
  EXPECT_EQ(zero, kvector.getNumControlPoints());
  EXPECT_EQ(zero, kvector.getNumKnots());
  EXPECT_EQ(zero, kvector.getNumKnotSpans());
  EXPECT_FALSE(kvector.isValid());
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, degree_constructor)
{
  constexpr int degree = 2;
  constexpr int npts = 5;
  primal::KnotVector<double> kvector(npts, degree);
  EXPECT_TRUE(kvector.isValid());

  // Check size of knot vector
  EXPECT_EQ(degree, kvector.getDegree());
  EXPECT_EQ(npts, kvector.getNumControlPoints());
  EXPECT_EQ(npts + degree + 1, kvector.getNumKnots());

  // Check for monotonicity
  for(int i = 0; i < kvector.getNumKnots() - 1; ++i)
  {
    EXPECT_LE(kvector[i], kvector[i + 1]);
  }

  // Check for clamped-ness
  for(int i = 0; i <= degree; ++i)
  {
    EXPECT_DOUBLE_EQ(kvector[i], 0.0);
    EXPECT_DOUBLE_EQ(kvector[kvector.getNumKnots() - 1 - i], 1.0);
  }
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, array_constructors)
{
  constexpr int degree = 2;

  constexpr int nkts = 9;
  double knots[] = {0.0, 0.0, 0.0, 0.2, 0.5, 0.8, 1.0, 1.0, 1.0};
  constexpr int npts = nkts - degree - 1;
  constexpr int nspans = 4;

  axom::Array<double> knot_arr;
  knot_arr.assign(std::begin(knots), std::end(knots));

  // lambda to check validity of KnotVector instances
  auto check_knot_vector = [=](const primal::KnotVector<double>& kv) {
    EXPECT_TRUE(kv.isValid());

    // Check sizeof knot vector
    EXPECT_EQ(degree, kv.getDegree());
    EXPECT_EQ(npts, kv.getNumControlPoints());
    EXPECT_EQ(npts + degree + 1, kv.getNumKnots());
    EXPECT_EQ(nspans, kv.getNumKnotSpans());

    // Check for array access
    for(int i = 0; i < degree; ++i)
    {
      EXPECT_DOUBLE_EQ(kv[i], knots[i]);
      EXPECT_DOUBLE_EQ(kv.getArray()[i], knots[i]);
    }
  };

  // test C-array constructor
  {
    primal::KnotVector<double> kvector(knots, nkts, degree);
    check_knot_vector(kvector);
  }

  // test ArrayView from C-array constructor
  {
    axom::ArrayView<double> knots_v(knots, nkts);
    primal::KnotVector<double> kvector(knots_v, degree);
    check_knot_vector(kvector);
  }

  // test Array constructor
  {
    primal::KnotVector<double> kvector(knot_arr, degree);
    check_knot_vector(kvector);
  }

  // test ArrayView from axom::Array
  {
    primal::KnotVector<double> kvector(knot_arr.view(), degree);
    check_knot_vector(kvector);
  }
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, set_degree)
{
  primal::KnotVector<double> kvector;

  // Change the degree of the knot vector
  EXPECT_EQ(-1, kvector.getDegree());
  EXPECT_EQ(0, kvector.getNumControlPoints());
  EXPECT_EQ(0, kvector.getNumKnots());

  // Will increase the number of implied control points
  kvector.setDegree(4);
  EXPECT_EQ(4, kvector.getDegree());
  EXPECT_EQ(10, kvector.getNumKnots());

  // Will not change the number of implied control points
  kvector.setDegree(3);
  EXPECT_EQ(3, kvector.getDegree());
  EXPECT_EQ(9, kvector.getNumKnots());

  // Will not change the number of implied control points
  kvector.setDegree(4);
  EXPECT_EQ(4, kvector.getDegree());
  EXPECT_EQ(10, kvector.getNumKnots());

  // Will again increase the number of implied control points
  kvector.setDegree(5);
  EXPECT_EQ(5, kvector.getDegree());
  EXPECT_EQ(12, kvector.getNumKnots());

  // Increasing the degree resets to a single span even if fewer points are needed.
  kvector.setDegree(2);
  EXPECT_EQ(6, kvector.getNumControlPoints());
  EXPECT_EQ(4, kvector.getNumKnotSpans());
  kvector.setDegree(3);
  EXPECT_EQ(4, kvector.getNumControlPoints());
  EXPECT_EQ(1, kvector.getNumKnotSpans());

  // Reset everything
  kvector.clear();
  EXPECT_EQ(-1, kvector.getDegree());
  EXPECT_EQ(0, kvector.getNumControlPoints());
  EXPECT_EQ(0, kvector.getNumKnots());
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, make_uniform)
{
  primal::KnotVector<double> kvector;

  const int degree = 2;
  const int npts = 10;

  // Make a uniform knot vector
  kvector.makeUniform(npts, degree);

  // Check size of knot vector
  EXPECT_EQ(degree, kvector.getDegree());
  EXPECT_EQ(npts, kvector.getNumControlPoints());
  EXPECT_EQ(npts + degree + 1, kvector.getNumKnots());

  // Check for clamped-ness
  for(int i = 0; i <= degree; ++i)
  {
    EXPECT_DOUBLE_EQ(kvector[i], 0.0);
    EXPECT_DOUBLE_EQ(kvector[kvector.getNumKnots() - 1 - i], 1.0);
  }

  // Check for uniformity
  for(int i = degree; i < npts - 1; ++i)
  {
    EXPECT_DOUBLE_EQ(kvector[i + 1] - kvector[i], kvector[i + 2] - kvector[i + 1]);
  }
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, find_knot_span)
{
  primal::KnotVector<double> kvector;

  const int degree = 3;

  // clang-format off
  axom::Array<double> knots {0.0, 0.0, 0.0, 0.0, 
                             0.2, 
                             0.3, 0.3, 
                             0.5, 
                             0.8, 0.8, 0.8, 
                             0.9, 
                             1.0, 1.0, 1.0, 1.0};
  // clang-format on

  kvector = primal::KnotVector<double>(knots, degree);

  // Check for the number of knot spans
  EXPECT_EQ(6, kvector.getNumKnotSpans());

  // Check for knot spans
  EXPECT_EQ(3, kvector.findSpan(0.0));
  EXPECT_EQ(3, kvector.findSpan(0.1));
  EXPECT_EQ(4, kvector.findSpan(0.2));
  EXPECT_EQ(6, kvector.findSpan(0.4));
  EXPECT_EQ(10, kvector.findSpan(0.85));
  EXPECT_EQ(11, kvector.findSpan(0.9));
  EXPECT_EQ(11, kvector.findSpan(1.0));

  // Check for knot spans with multiplicity
  int multiplicity;
  EXPECT_EQ(3, kvector.findSpan(0.0, multiplicity));
  EXPECT_EQ(multiplicity, 4);
  EXPECT_EQ(3, kvector.findSpan(0.1, multiplicity));
  EXPECT_EQ(multiplicity, 0);
  EXPECT_EQ(4, kvector.findSpan(0.2, multiplicity));
  EXPECT_EQ(multiplicity, 1);
  EXPECT_EQ(6, kvector.findSpan(0.3, multiplicity));
  EXPECT_EQ(multiplicity, 2);
  EXPECT_EQ(10, kvector.findSpan(0.8, multiplicity));
  EXPECT_EQ(multiplicity, 3);
  EXPECT_EQ(11, kvector.findSpan(1.0, multiplicity));
  EXPECT_EQ(multiplicity, 4);
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, normalize)
{
  const int degree = 2;
  axom::Array<double> knots {-1, -1, -1, 0, 1, 2, 2, 4, 4, 4};

  primal::KnotVector<double> kvector(knots, degree);
  primal::KnotVector<double> kvector_norm(knots, degree);
  kvector_norm.normalize();

  // Check that both vectors are valid
  EXPECT_TRUE(kvector.isValid());
  EXPECT_TRUE(kvector_norm.isValid());

  // Check for the number of knot spans
  EXPECT_EQ(4, kvector.getNumKnotSpans());
  EXPECT_EQ(4, kvector_norm.getNumKnotSpans());

  // Check that the knot vectors are equivalent
  for(double t = 0.0; t <= 1.0; t += 0.1)
  {
    auto basis = kvector.calculateBasisFunctions(5.0 * t - 1.0);
    auto basis_norm = kvector_norm.calculateBasisFunctions(t);

    for(int i = 0; i < basis.size(); ++i)
    {
      EXPECT_NEAR(basis[i], basis_norm[i], 1e-10);
    }
  }

  // Check rescaling the knot vector
  kvector_norm.rescale(-1.0, 4.0);
  for(int i = 0; i < kvector.getNumKnots(); ++i)
  {
    EXPECT_DOUBLE_EQ(kvector[i], kvector_norm[i]);
  }
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, rescale_to_current_endpoints)
{
  // Mapping the interior knot through [0, 1] underflows to zero.
  // Rescaling to the current endpoints must leave every knot unchanged.
  const axom::Array<double> knots {0., 0., 1.e-150, 1.e200, 1.e200};
  primal::KnotVector<double> kv(knots, 1);
  EXPECT_FALSE(kv.rescale(0., 1.e200));
  EXPECT_EQ(knots, kv.getArray());

  // Affinely mapped knots that stay distinct are not reported as separated.
  primal::KnotVector<double> distinct(axom::Array<double> {0., 0., 0.25, 1., 1.}, 1);
  EXPECT_FALSE(distinct.rescale(0., 2.));
  EXPECT_EQ((axom::Array<double> {0., 0., 0.5, 2., 2.}), distinct.getArray());
  EXPECT_FALSE(distinct.reverse());
  EXPECT_EQ((axom::Array<double> {0., 0., 1.5, 2., 2.}), distinct.getArray());
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, rescale_colliding_knots)
{
  using KnotVector = primal::KnotVector<double>;

  // The first two distinct interior knots round to the lower endpoint.
  // The double knot must move as a unit.
  const axom::Array<double> knots {0., 0., 0., 1e-18, 1e-18, 2e-18, 1., 1., 1.};
  KnotVector kv(knots, 2);
  EXPECT_TRUE(kv.rescale(1., 2.));
  ASSERT_TRUE(kv.isValid());
  const double first = std::nextafter(1., 2.);
  EXPECT_EQ(1., kv.getMinKnot());
  EXPECT_EQ(first, kv[3]);
  EXPECT_EQ(first, kv[4]);
  EXPECT_EQ(std::nextafter(first, 2.), kv[5]);
  EXPECT_EQ(2., kv.getMaxKnot());
  EXPECT_EQ(3, kv.getNumKnotSpans());
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, normalize_colliding_knots)
{
  // Both interior knots round to 0.5 after shifting the domain by one.
  const axom::Array<double> knots {-1., -1., 0., 1e-18, 1., 1.};
  primal::KnotVector<double> kv(knots, 1);
  kv.normalize();
  ASSERT_TRUE(kv.isValid());
  EXPECT_EQ(0.5, kv[2]);
  EXPECT_EQ(std::nextafter(0.5, 1.), kv[3]);
  EXPECT_EQ(3, kv.getNumKnotSpans());
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, rescale_narrow_interval)
{
  // There are exactly two representable values between a and b.
  // Both interior knots round onto b and must be placed from right to left.
  const float a = 1.f;
  const float x = std::nextafter(a, 2.f);
  const float y = std::nextafter(x, 2.f);
  const float b = std::nextafter(y, 2.f);
  const axom::Array<float> knots {0.f, 0.9f, 0.95f, 1.f};
  primal::KnotVector<float> kv(knots, 0);
  kv.rescale(a, b);
  ASSERT_TRUE(kv.isValid());
  EXPECT_EQ((axom::Array<float> {a, x, y, b}), kv.getArray());
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, normalize_large_interval)
{
  // The length of this interval overflows even though its endpoints are finite.
  const double max = std::numeric_limits<double>::max();
  const axom::Array<double> knots {-max, -max / 2, 0., max / 2, max};
  primal::KnotVector<double> kv(knots, 0);
  kv.normalize();
  ASSERT_TRUE(kv.isValid());
  EXPECT_EQ((axom::Array<double> {0., 0.25, 0.5, 0.75, 1.}), kv.getArray());
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, derivative_basis_workspace_matches_reference)
{
  {
    const int degree = 1;
    axom::Array<double> knots {0.0, 0.0, 0.5, 1.0, 1.0};
    primal::KnotVector<double> kv(knots, degree);

    primal::KnotVector<double>::DerivativeBasisWorkspace workspace;

    for(const double t : {0.25, 0.75})
    {
      const auto span = kv.findSpan(t);

      const auto ref = kv.derivativeBasisFunctionsBySpan(span, t, 1);
      const auto view = kv.derivativeBasisFunctionsBySpan(span, t, 1, workspace);

      ASSERT_EQ(ref.size(), 2);
      ASSERT_EQ(ref[0].size(), degree + 1);
      ASSERT_EQ(ref[1].size(), degree + 1);

      for(int j = 0; j <= degree; ++j)
      {
        EXPECT_NEAR(view[0][j], ref[0][j], 1e-14);
        EXPECT_NEAR(view[1][j], ref[1][j], 1e-14);
      }
    }
  }

  {
    const int degree = 2;
    axom::Array<double> knots {0.0, 0.0, 0.0, 0.4, 1.0, 1.0, 1.0};
    primal::KnotVector<double> kv(knots, degree);

    primal::KnotVector<double>::DerivativeBasisWorkspace workspace;

    for(const double t : {0.2, 0.7})
    {
      const auto span = kv.findSpan(t);

      const auto ref = kv.derivativeBasisFunctionsBySpan(span, t, 1);
      const auto view = kv.derivativeBasisFunctionsBySpan(span, t, 1, workspace);

      ASSERT_EQ(ref.size(), 2);
      ASSERT_EQ(ref[0].size(), degree + 1);
      ASSERT_EQ(ref[1].size(), degree + 1);

      for(int j = 0; j <= degree; ++j)
      {
        EXPECT_NEAR(view[0][j], ref[0][j], 1e-14);
        EXPECT_NEAR(view[1][j], ref[1][j], 1e-14);
      }
    }
  }
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, insert_knot)
{
  const int degree = 3;

  // clang-format off
  axom::Array<double> knots {0.0, 0.0, 0.0, 0.0, 
                             0.2, 
                             0.3, 0.3, 
                             0.5, 
                             0.8, 0.8, 0.8, 
                             0.9, 
                             1.0, 1.0, 1.0, 1.0};
  // clang-format on

  primal::KnotVector<double> kvector(knots, degree);

  // Insert knots into the vector to have specific multiplicities
  EXPECT_EQ(16, kvector.getNumKnots());
  EXPECT_EQ(6, kvector.getNumKnotSpans());

  kvector.insertKnot(0.0, 2);
  EXPECT_EQ(16, kvector.getNumKnots());
  EXPECT_EQ(6, kvector.getNumKnotSpans());

  kvector.insertKnot(0.1, 1);
  EXPECT_EQ(17, kvector.getNumKnots());
  EXPECT_EQ(7, kvector.getNumKnotSpans());

  kvector.insertKnot(0.2, 2);
  EXPECT_EQ(18, kvector.getNumKnots());
  EXPECT_EQ(7, kvector.getNumKnotSpans());

  kvector.insertKnot(0.3, 2);
  EXPECT_EQ(18, kvector.getNumKnots());
  EXPECT_EQ(7, kvector.getNumKnotSpans());

  kvector.insertKnot(0.5, 3);
  EXPECT_EQ(20, kvector.getNumKnots());
  EXPECT_EQ(7, kvector.getNumKnotSpans());

  kvector.insertKnot(0.8, 1);
  EXPECT_EQ(20, kvector.getNumKnots());
  EXPECT_EQ(7, kvector.getNumKnotSpans());

  kvector.insertKnot(1.0, 1);
  EXPECT_EQ(20, kvector.getNumKnots());
  EXPECT_EQ(7, kvector.getNumKnotSpans());

  // Already inserted knots shouldn't be removed
  kvector.insertKnot(0.5, 1);
  EXPECT_EQ(20, kvector.getNumKnots());
  EXPECT_EQ(7, kvector.getNumKnotSpans());

  kvector.insertKnot(0.5, 2);
  EXPECT_EQ(20, kvector.getNumKnots());
  EXPECT_EQ(7, kvector.getNumKnotSpans());

  kvector.insertKnot(0.5, 3);
  EXPECT_EQ(20, kvector.getNumKnots());
  EXPECT_EQ(7, kvector.getNumKnotSpans());

  // Insert knots into the vector a given number of times
  kvector = primal::KnotVector<double>(knots, degree);

  EXPECT_EQ(16, kvector.getNumKnots());
  EXPECT_EQ(6, kvector.getNumKnotSpans());

  kvector.insertKnotBySpan(3, 0.1, 2);
  EXPECT_EQ(18, kvector.getNumKnots());
  EXPECT_EQ(7, kvector.getNumKnotSpans());

  kvector.insertKnotBySpan(5, 0.2, 2);
  EXPECT_EQ(20, kvector.getNumKnots());
  EXPECT_EQ(7, kvector.getNumKnotSpans());

  kvector.insertKnotBySpan(8, 0.25, 3);
  EXPECT_EQ(23, kvector.getNumKnots());
  EXPECT_EQ(8, kvector.getNumKnotSpans());
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, split)
{
  const int degree = 2;
  axom::Array<double> knots {0.0, 0.0, 0.0, 0.2, 0.5, 0.8, 0.8, 1.0, 1.0, 1.0};
  axom::Array<double> knots1 {0.0, 0.0, 0.0, 0.2, 0.5, 0.5, 0.5};
  axom::Array<double> knots2 {0.5, 0.5, 0.5, 0.8, 0.8, 0.8};
  axom::Array<double> knots3 {0.8, 0.8, 0.8, 1.0, 1.0, 1.0};

  primal::KnotVector<double> kvector(knots, degree);
  primal::KnotVector<double> kvector1, kvector2, kvector3;

  // Split the knot vector at an input value
  kvector.split(0.5, kvector1, kvector2);

  // Split the knot vector at a knot span
  kvector2.splitBySpan(4, kvector2, kvector3);

  // Check the knot vectors
  for(int i = 0; i < kvector1.getNumKnots(); ++i)
  {
    EXPECT_DOUBLE_EQ(kvector1[i], knots1[i]);
  }

  for(int i = 0; i < kvector2.getNumKnots(); ++i)
  {
    EXPECT_DOUBLE_EQ(kvector2[i], knots2[i]);
  }

  for(int i = 0; i < kvector3.getNumKnots(); ++i)
  {
    EXPECT_DOUBLE_EQ(kvector3[i], knots3[i]);
  }
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, reverse)
{
  using KnotVector = primal::KnotVector<double>;
  using axom::utilities::lerp;

  // The endpoints need not add exactly. Include a repeated interior knot.
  const double intervals[][2] = {{0.1, 0.7}, {-0.3, 1.7}, {-1e7, 0.1}, {123.456, 123.457}};
  for(const auto& interval : intervals)
  {
    const double a = interval[0];
    const double b = interval[1];
    SCOPED_TRACE(::testing::Message() << "a=" << a << ", b=" << b);
    const double x = lerp(a, b, 0.3);
    const double y = lerp(a, b, 0.9);
    const axom::Array<double> knots {a, a, a, x, x, y, b, b, b};
    KnotVector kv(knots, 2);
    kv.reverse();

    ASSERT_TRUE(kv.isValid());
    EXPECT_EQ(a, kv.getMinKnot());
    EXPECT_EQ(b, kv.getMaxKnot());
    EXPECT_EQ(3, kv.getNumKnotSpans());
    const double tol = 4 * std::numeric_limits<double>::epsilon() * (std::abs(a) + std::abs(b));
    EXPECT_NEAR(lerp(a, b, 0.1), kv[3], tol);
    EXPECT_NEAR(lerp(a, b, 0.7), kv[4], tol);
    EXPECT_EQ(kv[4], kv[5]);

    kv.reverse();
    ASSERT_TRUE(kv.isValid());
    EXPECT_EQ(a, kv.getMinKnot());
    EXPECT_EQ(b, kv.getMaxKnot());
    EXPECT_NEAR(x, kv[3], tol);
    EXPECT_EQ(kv[3], kv[4]);
    EXPECT_NEAR(y, kv[5], tol);
  }
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, reverse_large_intervals)
{
  using KnotVector = primal::KnotVector<double>;
  const double h = std::numeric_limits<double>::max() / 8;

  // The sum of the endpoints overflows, but the reflected knot is finite.
  for(double sign : {-1.0, 1.0})
  {
    const double a = sign < 0 ? -8 * h : 4 * h;
    const double b = sign < 0 ? -4 * h : 8 * h;
    const axom::Array<double> knots {a, a, sign * 5 * h, b, b};
    KnotVector kv(knots, 1);
    kv.reverse();
    ASSERT_TRUE(kv.isValid());
    EXPECT_EQ(a, kv.getMinKnot());
    EXPECT_EQ(b, kv.getMaxKnot());
    EXPECT_DOUBLE_EQ(sign * 7 * h, kv[2]);
  }

  // Here the interval length overflows. The central knot still reflects exactly.
  const axom::Array<double> knots {-8 * h, -1.0, 8 * h};
  KnotVector kv(knots, 0);
  kv.reverse();
  ASSERT_TRUE(kv.isValid());
  EXPECT_EQ(1.0, kv[1]);
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, reverse_colliding_knots)
{
  using KnotVector = primal::KnotVector<double>;

  // Two distinct knots round to the same value when reflected about 0.5.
  const double x = 0.3;
  const double y = std::nextafter(x, 1.0);
  const axom::Array<double> knots {0, 0, 0, x, x, y, 1, 1, 1};
  KnotVector kv(knots, 2);
  EXPECT_TRUE(kv.reverse());
  ASSERT_TRUE(kv.isValid());
  EXPECT_EQ(3, kv.getNumKnotSpans());
  EXPECT_DOUBLE_EQ(0.7, kv[3]);
  EXPECT_LT(kv[3], kv[4]);
  EXPECT_EQ(kv[4], kv[5]);

  // Multiple knots round onto an endpoint. Keep repeated knots together.
  for(double sign : {-1.0, 1.0})
  {
    const double a = sign < 0 ? -1.0 : 0.0;
    const double b = sign < 0 ? 0.0 : 1.0;
    const double first = sign < 0 ? -2e-18 : 1e-18;
    const double second = sign < 0 ? -1e-18 : 2e-18;
    const axom::Array<double> close {a, a, a, first, first, second, b, b, b};
    KnotVector reversed(close, 2);
    reversed.reverse();
    ASSERT_TRUE(reversed.isValid());
    EXPECT_EQ(a, reversed.getMinKnot());
    EXPECT_EQ(b, reversed.getMaxKnot());
    EXPECT_EQ(3, reversed.getNumKnotSpans());
    EXPECT_LT(reversed[3], reversed[4]);
    EXPECT_EQ(reversed[4], reversed[5]);
  }

  // The last interior position is already occupied when two more knots round to 1.
  // Move the entire double knot back to make room for them.
  const double last = std::nextafter(1.0, 0.0);
  const double gap = 1.0 - last;
  const axom::Array<double> crowded {0, 0, 0, 1e-18, 2e-18, gap, gap, 1, 1, 1};
  KnotVector packed(crowded, 2);
  packed.reverse();
  ASSERT_TRUE(packed.isValid());
  EXPECT_EQ(4, packed.getNumKnotSpans());
  EXPECT_EQ(1.0 - 3 * gap, packed[3]);
  EXPECT_EQ(packed[3], packed[4]);
  EXPECT_EQ(1.0 - 2 * gap, packed[5]);
  EXPECT_EQ(last, packed[6]);
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, degree_zero_insertion)
{
  using KnotVector = primal::KnotVector<double>;
  const axom::Array<double> knots {0.0, 0.5, 1.0};
  KnotVector kv(knots, 0);

  // Even when more copies are requested, a degree-zero knot occurs only once.
  kv.insertKnot(0.25, 3);
  const axom::Array<double> expected {0.0, 0.25, 0.5, 1.0};
  EXPECT_EQ(expected, kv.getArray());
  for(double t : expected)
  {
    kv.insertKnot(t, 2);
  }
  EXPECT_EQ(expected, kv.getArray());
  EXPECT_TRUE(kv.isValid());

  const axom::Array<double> repeated {0.0, 0.5, 0.5, 1.0};
  EXPECT_FALSE(KnotVector(repeated, 0, KnotVector::SkipValidityChecks {}).isValid());
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, degree_zero_split)
{
  using KnotVector = primal::KnotVector<double>;
  const axom::Array<double> knots {0.0, 0.5, 1.0};
  const KnotVector kv(knots, 0);
  KnotVector left, right;

  kv.split(0.25, left, right);
  EXPECT_TRUE(left.isValid());
  EXPECT_TRUE(right.isValid());
  EXPECT_EQ((axom::Array<double> {0.0, 0.25}), left.getArray());
  EXPECT_EQ((axom::Array<double> {0.25, 0.5, 1.0}), right.getArray());

  // An existing knot becomes an endpoint of each child, with no extra copies.
  kv.split(0.5, left, right);
  EXPECT_EQ((axom::Array<double> {0.0, 0.5}), left.getArray());
  EXPECT_EQ((axom::Array<double> {0.5, 1.0}), right.getArray());

  left = kv;
  left.split(0.75, left, right, true);
  EXPECT_EQ((axom::Array<double> {0.0, 2.0 / 3.0, 1.0}), left.getArray());
  EXPECT_EQ((axom::Array<double> {0.0, 1.0}), right.getArray());
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, skip_validity_checks_constructors)
{
  using SkipTag = primal::KnotVector<double>::SkipValidityChecks;

  constexpr int degree = 2;
  constexpr int nkts = 9;
  double valid_knots[] = {0.0, 0.0, 0.0, 0.2, 0.5, 0.8, 1.0, 1.0, 1.0};

  // Test C-array constructor with SkipValidityChecks
  {
    primal::KnotVector<double> kvector(valid_knots, nkts, degree, SkipTag {});
    EXPECT_TRUE(kvector.isValid());
    EXPECT_EQ(degree, kvector.getDegree());
    EXPECT_EQ(nkts, kvector.getNumKnots());
  }

  // Test ArrayView constructor with SkipValidityChecks
  {
    axom::ArrayView<double> knots_v(valid_knots, nkts);
    primal::KnotVector<double> kvector(knots_v, degree, SkipTag {});
    EXPECT_TRUE(kvector.isValid());
    EXPECT_EQ(degree, kvector.getDegree());
  }

  // Test ArrayView<const T> constructor with SkipValidityChecks
  {
    axom::ArrayView<const double> knots_v(valid_knots, nkts);
    primal::KnotVector<double> kvector(knots_v, degree, SkipTag {});
    EXPECT_TRUE(kvector.isValid());
    EXPECT_EQ(degree, kvector.getDegree());
  }

  // Test Array constructor with SkipValidityChecks
  {
    axom::Array<double> knot_arr;
    knot_arr.assign(std::begin(valid_knots), std::end(valid_knots));
    primal::KnotVector<double> kvector(knot_arr, degree, SkipTag {});
    EXPECT_TRUE(kvector.isValid());
    EXPECT_EQ(degree, kvector.getDegree());
  }

  // Test that invalid input doesn't assert with SkipValidityChecks
  {
    double invalid_knots[] = {0.0, 0.0};  // Too few knots
    primal::KnotVector<double> kvector(invalid_knots, 2, degree, SkipTag {});
    EXPECT_FALSE(kvector.isValid());
  }
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, validity_checks)
{
  using SkipTag = primal::KnotVector<double>::SkipValidityChecks;

  // negative degree is invalid
  {
    const int degree = -5;
    double knots[] = {0.0, 0.0, 1.0, 1.0};
    primal::KnotVector<double> kvector(knots, 4, degree, SkipTag {});

    EXPECT_FALSE(kvector.isValid());
    // Degree should be clamped to -1
    EXPECT_EQ(-1, kvector.getDegree());
  }

  // empty knot vector is invalid
  {
    axom::ArrayView<double> empty_knots(nullptr, 0);
    primal::KnotVector<double> kvector(empty_knots, 2, SkipTag {});

    EXPECT_FALSE(kvector.isValid());
    EXPECT_EQ(0, kvector.getNumKnots());
  }

  // null knot vector is invalid
  {
    axom::ArrayView<double> null_knots(nullptr, 5);
    primal::KnotVector<double> kvector(null_knots, 2, SkipTag {});

    EXPECT_FALSE(kvector.isValid());
  }

  // knot vector needs to be sufficiently large for the given degree
  {
    constexpr int degree = 3;
    double knots[] = {0.0, 0.0, 1.0};  // Need at least degree+1 = 4 knots

    primal::KnotVector<double> kvector(knots, 3, degree, SkipTag {});

    EXPECT_FALSE(kvector.isValid());
  }

  // knot vector needs enough knots for a clamped vector
  {
    constexpr int degree = 2;
    double knots[] = {0.0, 0.0, 0.0};

    primal::KnotVector<double> kvector(knots, 3, degree, SkipTag {});
    EXPECT_FALSE(kvector.isValid());
  }

  // knot vector needs to be monotonic
  {
    constexpr int degree = 2;
    double knots[] = {0.0, 0.0, 0.0, 0.5, 0.3, 1.0, 1.0, 1.0};  // 0.5 > 0.3

    primal::KnotVector<double> kvector(knots, 8, degree, SkipTag {});

    EXPECT_FALSE(kvector.isValid());
  }

  // knot vector needs to be clamped at start
  {
    constexpr int degree = 2;
    double knots[] = {0.0, 0.0, 0.1, 0.5, 0.8, 1.0, 1.0, 1.0};  // Start not clamped

    primal::KnotVector<double> kvector(knots, 8, degree, SkipTag {});

    EXPECT_FALSE(kvector.isValid());
  }

  // .. and at end
  {
    constexpr int degree = 2;
    double knots[] = {0.0, 0.0, 0.0, 0.5, 0.8, 0.9, 1.0, 1.0};  // End not clamped

    primal::KnotVector<double> kvector(knots, 8, degree, SkipTag {});

    EXPECT_FALSE(kvector.isValid());
  }

  // knot vector multiplicities cannot be larger than degree
  {
    constexpr int degree = 2;
    // Internal knot 0.5 has multiplicity 3, which exceeds degree 2
    double knots[] = {0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0};

    primal::KnotVector<double> kvector(knots, 9, degree, SkipTag {});

    EXPECT_FALSE(kvector.isValid());
  }

  // .. but can equal degree
  {
    constexpr int degree = 3;
    // Internal knot 0.5 has multiplicity 3, which equals degree - this should be valid
    double knots[] = {0.0, 0.0, 0.0, 0.0, 0.5, 0.5, 0.5, 1.0, 1.0, 1.0, 1.0};

    primal::KnotVector<double> kvector(knots, 11, degree, SkipTag {});

    EXPECT_TRUE(kvector.isValid());
  }
}

//------------------------------------------------------------------------------
TEST(primal_knotvector, endpoint_multiplicity)
{
  using KnotVector = primal::KnotVector<double>;
  using SkipTag = KnotVector::SkipValidityChecks;

  for(int degree = 0; degree <= 3; ++degree)
  {
    SCOPED_TRACE(degree);
    const int copies = degree + 1;

    // A minimum-size vector has no interior knots. Its two endpoints must differ.
    axom::Array<double> knots(2 * copies);
    knots.fill(0.0);
    EXPECT_FALSE(KnotVector(knots, degree, SkipTag {}).isValid());

    for(int i = copies; i < 2 * copies; ++i)
    {
      knots[i] = 1.0;
    }

    // Check each end independently, with and without interior knots.
    auto check_endpoints = [&](const axom::Array<double>& valid) {
      SCOPED_TRACE(valid.size());
      EXPECT_TRUE(KnotVector(valid, degree, SkipTag {}).isValid());

      axom::Array<double> extra_start(valid);
      extra_start.insert(0, 0.0);
      EXPECT_FALSE(KnotVector(extra_start, degree, SkipTag {}).isValid());

      axom::Array<double> extra_end(valid);
      extra_end.push_back(1.0);
      EXPECT_FALSE(KnotVector(extra_end, degree, SkipTag {}).isValid());
    };

    check_endpoints(knots);

    // Even a very short first span has positive length.
    knots.insert(copies, 1e-18);
    knots.insert(copies + 1, 0.75);
    check_endpoints(knots);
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
