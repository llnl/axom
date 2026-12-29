// Copyright (c) 2017-2025, Lawrence Livermore National Security, LLC and
// other Axom Project Developers. See the top-level LICENSE file for details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*!
 * \file curvature.hpp
 *
 * \brief Consists of a set of templated routines used to calculate
 *  the curvature, given a curve's derivatives evaluated at a point.
 *
 */

#pragma once

#include "axom/config.hpp"
#include "axom/core/Array.hpp"
#include "axom/primal/geometry/Point.hpp"
#include "axom/primal/geometry/Vector.hpp"

#include "axom/slic/interface/slic.hpp"

#include <cmath>

namespace axom::primal
{
/*! 
 * \brief Evaluates the curvature, given the derivatives.
 *  
 * \param[in] Dt The 1st derivative of the curve.
 * \param[in] DtDt The 2nd derivative of the curve.
 *
 * \return The curvature evaluated at \a u.
 */
template <typename VectorType, typename T = typename VectorType::CoordType>
T curvature(const VectorType& Dt, const VectorType& DtDt)
{
  if constexpr(VectorType::dimension() == 2)
  {
    const double xp = Dt[0];  // x'
    const double yp = Dt[1];  // y'

    const double xpp = DtDt[0];  // x''
    const double ypp = DtDt[1];  // y''

    // This is signed curvature as formulated at:
    // https://en.wikipedia.org/wiki/Curvature#Curvature_of_a_graph
    // k = (x'y'' - y'x'') / pow(x'x' + y'y', 3./2.)
    const double xp2_plus_yp2 = xp * xp + yp * yp;
    SLIC_ASSERT(xp2_plus_yp2 > 0.0);
    return static_cast<T>((xp * ypp - yp * xpp) / (xp2_plus_yp2 * sqrt(xp2_plus_yp2)));
  }
  else
  {
    const double dt_norm = Dt.norm();
    SLIC_ASSERT(dt_norm != 0.0);
    const auto cross = VectorType::cross_product(Dt, DtDt);
    // Fall back to hypot if squaring the components underflows or overflows.
    const auto squared = cross.dot(cross);
    const double cross_norm = std::isnormal(squared) ? std::sqrt(static_cast<double>(squared))
                                                     : std::hypot(cross[0], cross[1], cross[2]);
    return static_cast<T>(cross_norm / (dt_norm * dt_norm * dt_norm));
  }
}

/*!
 * \brief Evaluates the first parameter derivative of curvature using supplied curve derivatives.
 *
 * \param[in] D1 The 1st derivative of the curve.
 * \param[in] D2 The 2nd derivative of the curve.
 * \param[in] D3 The 3rd derivative of the curve.
 *
 * \pre The curve has nonzero speed (\a D1 is nonzero).
 *
 * \return The curvature derivative evaluated with respect to the curve parameter.
 *
 * \note In 3D, curvature is unsigned. At zero curvature we return zero.
 *       This is the derivative on straight segments and at smooth interior minima.
 *       At a cusp of the curvature, the derivative is undefined and zero is a convention.
 *       In 2D we differentiate signed curvature.
 */
template <typename VectorType, typename T = typename VectorType::CoordType>
T curvatureDerivative(const VectorType& D1, const VectorType& D2, const VectorType& D3)
{
  const double d1_norm = D1.norm();
  SLIC_ASSERT(d1_norm != 0.0);
  const double d1_norm3 = d1_norm * d1_norm * d1_norm;
  const double d1_norm5 = d1_norm3 * d1_norm * d1_norm;

  if constexpr(VectorType::dimension() == 2)
  {
    const double det12 = D1[0] * D2[1] - D1[1] * D2[0];
    const double det13 = D1[0] * D3[1] - D1[1] * D3[0];
    const double d1_dot_d2 = D1.dot(D2);
    return static_cast<T>(det13 / d1_norm3 - 3.0 * det12 * d1_dot_d2 / d1_norm5);
  }
  else
  {
    // For C = D1 x D2, the derivative of |C| is (C / |C|) dot (D1 x D3).
    const auto cross12 = VectorType::cross_product(D1, D2);
    const auto cross13 = VectorType::cross_product(D1, D3);
    const auto squared = cross12.dot(cross12);
    double cross12_norm;
    double cross_norm_derivative;
    if(std::isnormal(squared))
    {
      // Divide first to avoid underflow when both cross products are tiny.
      cross12_norm = std::sqrt(static_cast<double>(squared));
      cross_norm_derivative = 0.0;
      for(int i = 0; i < 3; ++i)
      {
        cross_norm_derivative += (cross12[i] / cross12_norm) * cross13[i];
      }
    }
    else
    {
      // A norm that underflows to a subnormal value has lost precision, so dividing
      // by it distorts the direction. Scale by a power of two, which is exact.
      const auto largest = axom::abs(cross12.array()).max();
      if(largest == 0)
      {
        return T(0);
      }
      const int exponent = std::ilogb(largest);
      VectorType scaled;
      for(int i = 0; i < 3; ++i)
      {
        scaled[i] = std::ldexp(cross12[i], -exponent);
      }
      const double scaled_norm = scaled.norm();
      cross12_norm = std::ldexp(scaled_norm, exponent);
      cross_norm_derivative = scaled.dot(cross13) / scaled_norm;
    }
    const double d1_dot_d2 = D1.dot(D2);
    return static_cast<T>(cross_norm_derivative / d1_norm3 -
                          3.0 * cross12_norm * d1_dot_d2 / d1_norm5);
  }
}

}  // namespace axom::primal
