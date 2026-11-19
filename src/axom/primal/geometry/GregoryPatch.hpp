// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*!
 * \file GregoryPatch.hpp
 *
 * \brief A bicubic Gregory patch primitive
 */

#ifndef AXOM_PRIMAL_GREGORY_PATCH_HPP_
#define AXOM_PRIMAL_GREGORY_PATCH_HPP_

#include "axom/core.hpp"
#include "axom/slic.hpp"

#include "axom/primal/geometry/Point.hpp"
#include "axom/primal/geometry/Vector.hpp"
#include "axom/primal/geometry/Segment.hpp"
#include "axom/primal/geometry/BezierPatch.hpp"
#include "axom/primal/geometry/BoundingBox.hpp"
#include "axom/primal/geometry/OrientedBoundingBox.hpp"

#include <ostream>
#include <math.h>
#include <type_traits>

#include "axom/fmt.hpp"

namespace axom
{
namespace primal
{
// Forward declare the templated classes and operator functions
template <typename T>
class GregoryPatch;

/*! \brief Overloaded output operator for Gregory Patches*/
template <typename T>
std::ostream& operator<<(std::ostream& os, const GregoryPatch<T>& nPatch);

/*!
 * \class GregoryPatch
 *
 * \brief Represents a 3D Gregory patch defined by the control points of 4 cubic Bezier curves
 *          for each boundary, and an additional two "Gregory points" for each edge which 
 *          determine the internal geometry of the surface.
 * \tparam T the coordinate type, e.g., double, float, etc.
 */
template <typename T>
class GregoryPatch
{
public:
  // The number of control points for a bicubic Gregory patch is fixed:
  //  - 12 exterior control points
  //  - 2 interior control points for each of 4 boundary curves
  static constexpr int NPTS = 20;

  using PointType = Point<T, 3>;
  using VectorType = Vector<T, 3>;

  using CoordsVec = axom::StackArray<PointType, NPTS>;

  using BoundingBoxType = BoundingBox<T, 3>;
  using OrientedBoundingBoxType = OrientedBoundingBox<T, 3>;

  AXOM_STATIC_ASSERT_MSG(std::is_arithmetic<T>::value,
                         "A Gregory Patch must be defined using an arithmetic type");

public:
  ///@{
  /**
   * @name Constructors for GregoryPatch
   *
   * The constructors allow initialization from:
   * - the 20 Gregory patch control points,
   * - a polynomial bicubic Bezier patch,
   * - C-style arrays, Axom StackArrays, or Axom ArrayViews,
   * - four corner positions with associated corner normal vectors.
   *
   * The 20-point control net is stored as:
   * - indices 0-3: corners,
   * - indices 4-11: two boundary control points for each edge,
   * - indices 12-19: two Gregory tangent points for each edge.
   *
   * Boundary edge \a e is directed from corner \a e to corner `(e+1)%4`.
   */

  /*!
   * \brief Default constructor for a Gregory patch
   *
   * The fixed-size control net is default-initialized.
   */
  GregoryPatch() = default;

  /*!
   * \brief Constructor from an ArrayView over the control points
   *
   * \param [in] controlPoints ArrayView of the 20 Gregory patch control points
   * \pre \a controlPoints must contain exactly `NPTS` points
   */
  explicit GregoryPatch(ArrayView<const PointType> controlPoints)
  {
    SLIC_ASSERT(controlPoints.size() == NPTS);
    SLIC_ASSERT(controlPoints.data() != nullptr);
    for(int i = 0; i < NPTS; ++i)
    {
      m_controlPoints[i] = controlPoints[i];
    }
  }

  /*!
   * \brief Constructor from a non-const ArrayView over the control points
   *
   * \param [in] controlPoints ArrayView of the 20 Gregory patch control points
   * \pre \a controlPoints must contain exactly `NPTS` points
   */
  explicit GregoryPatch(ArrayView<PointType> controlPoints)
    : GregoryPatch(ArrayView<const PointType>(controlPoints.data(), controlPoints.size()))
  { }

  /*!
   * \brief Constructor from a C-style array of control points
   *
   * \param [in] pts A C-style array of 20 Gregory patch control points
   * \pre \a pts must be non-null and contain at least `NPTS` points
   */
  explicit GregoryPatch(const PointType* pts) : GregoryPatch(ArrayView<const PointType>(pts, NPTS))
  { }

  /*!
   * \brief Constructor from a C-style array of control points
   *
   * \param [in] pts A C-style array of 20 Gregory patch control points
   * \pre \a pts must be non-null and contain at least `NPTS` points
   */
  explicit GregoryPatch(PointType* pts) : GregoryPatch(ArrayView<const PointType>(pts, NPTS)) { }

  /*!
   * \brief Constructor from an Axom StackArray of control points
   *
   * \param [in] pts StackArray containing the 20 Gregory patch control points
   */
  explicit GregoryPatch(const CoordsVec& pts)
    : GregoryPatch(ArrayView<const PointType>(pts.data(), pts.size()))
  { }

  /*!
   * \brief Constructor from a polynomial bicubic Bezier patch
   *
   * \param [in] bPatch A polynomial Bezier patch of order up to (3, 3)
   *
   * This creates a Gregory patch that exactly reproduces the input bicubic Bezier patch.
   * The Gregory tangent pairs are duplicated from the four Bezier interior control points,
   * causing the parameter-dependent Gregory blends to collapse to fixed Bezier points.
   *
   * \pre \a bPatch must have be valid (order >= 0 in each axis) and order at most (3, 3)
   * \pre \a bPatch must be polynomial, not rational
   */
  explicit GregoryPatch(const BezierPatch<T, 3>& bPatch)
  {
    SLIC_ASSERT(bPatch.getOrder_u() >= 0 && bPatch.getOrder_u() <= 3);
    SLIC_ASSERT(bPatch.getOrder_v() >= 0 && bPatch.getOrder_v() <= 3);
    SLIC_ASSERT(!bPatch.isRational());

    // Ensure that the working patch is bicubic
    BezierPatch<T, 3> bicubicPatch(bPatch);
    bicubicPatch.degreeElevate(3, 3);

    bicubicPatch.degreeElevate(3, 3);

    getCorner(0) = bicubicPatch(0, 0);
    getCorner(1) = bicubicPatch(3, 0);
    getCorner(2) = bicubicPatch(3, 3);
    getCorner(3) = bicubicPatch(0, 3);

    getBoundaryPoint(0, 1) = bicubicPatch(1, 0);
    getBoundaryPoint(0, 2) = bicubicPatch(2, 0);
    getBoundaryPoint(1, 1) = bicubicPatch(3, 1);
    getBoundaryPoint(1, 2) = bicubicPatch(3, 2);
    getBoundaryPoint(2, 1) = bicubicPatch(2, 3);
    getBoundaryPoint(2, 2) = bicubicPatch(1, 3);
    getBoundaryPoint(3, 1) = bicubicPatch(0, 2);
    getBoundaryPoint(3, 2) = bicubicPatch(0, 1);

    getTangent(0, 0) = bicubicPatch(1, 1);
    getTangent(0, 1) = bicubicPatch(2, 1);
    getTangent(1, 0) = bicubicPatch(2, 1);
    getTangent(1, 1) = bicubicPatch(2, 2);
    getTangent(2, 0) = bicubicPatch(2, 2);
    getTangent(2, 1) = bicubicPatch(1, 2);
    getTangent(3, 0) = bicubicPatch(1, 2);
    getTangent(3, 1) = bicubicPatch(1, 1);
  }

  /*!
   * \brief Constructor from corner nodes and corner normal vectors
   *
   * \param [in] nodePositions ArrayView of the four corner positions
   * \param [in] nodeVectors ArrayView of the four corner normal vectors
   *
   * Deterministically compute cubic boundary control points and Gregory tangent points
   * using local corner information.
   *
   * Algorithm derived from
   *  A 3D contact smoothing method using Gregory patches, 
   *  Michael Anthony Puso, Tod A. Laursen, International Journal for Numerical Methods in Engineering
   *  Volume 54, Issue 8 (June 2002)
   
   * \pre \a nodePositions and \a nodeVectors must each contain exactly 4 entries
   */
  GregoryPatch(ArrayView<const PointType> nodePositions, ArrayView<const VectorType> nodeVectors)
  {
    // Store the position and orthogonal unit vector at each corner
    SLIC_ASSERT(nodePositions.size() == 4);
    SLIC_ASSERT(nodeVectors.size() == 4);

    axom::Array<VectorType> v(4);
    for(int i = 0; i < 4; ++i)
    {
      getCorner(i) = nodePositions[i];

      SLIC_ASSERT(!axom::utilities::isNearlyEqual(nodeVectors[i].squared_norm(), 0.0, PRIMAL_TINY));
      v[i] = nodeVectors[i].unitVector();
    }

    axom::Array<VectorType> c0(4), c2(4);
    axom::Array<VectorType> a0(4), a3(4);
    for(int i = 0; i < 4; ++i)
    {
      const int ip1 = (i + 1) % 4;

      const VectorType dx(getCorner(i), getCorner(ip1));
      SLIC_WARNING_IF(axom::utilities::isNearlyEqual(dx.squared_norm(), 0.0, PRIMAL_TINY),
                      "[primal] Degenerate GregoryPatch detected");

      c0[i] = (dx - dx.dot(v[i]) * v[i]) / 3.0;
      a0[i] = VectorType::cross_product(v[i], dx).unitVector();
      c2[i] = (dx - dx.dot(v[ip1]) * v[ip1]) / 3.0;
      a3[i] = VectorType::cross_product(v[ip1], dx).unitVector();

      // Initialize the boundary control points for this edge.
      getBoundaryPoint(i, 1) = getCorner(i) + c0[i];
      getBoundaryPoint(i, 2) = getCorner(ip1) - c2[i];
    }

    // Use Chiyokura algorithm to define the interior control points.
    for(int i = 0; i < 4; ++i)
    {
      const int ip1 = (i + 1) % 4;
      const int im1 = (i + 3) % 4;
      const auto& x1 = getBoundaryPoint(i, 1);
      const auto& x2 = getBoundaryPoint(i, 2);
      const VectorType c1(x1, x2);

      const VectorType b0 = -c2[im1];
      const VectorType b3 = c0[ip1];

      const double k0 = a0[i].dot(b0);
      const double k1 = a3[i].dot(b3);
      const double h0 = c0[i].dot(b0) / c0[i].dot(c0[i]);
      const double h1 = c2[i].dot(b3) / c2[i].dot(c2[i]);

      const VectorType b1 = ((k0 + k1) * a0[i] + k0 * a3[i] + 2.0 * h0 * c1 + h1 * c0[i]) / 3.0;
      const VectorType b2 = ((k0 + k1) * a3[i] + k1 * a0[i] + 2.0 * h1 * c1 + h0 * c2[i]) / 3.0;

      getTangent(i, 0) = x1 + b1;
      getTangent(i, 1) = x2 + b2;
    }
  }

  ///@}

  /*!
   * \brief Returns the \a i-th corner point, oriented ccw
   *
   * \param [in] i Corner index in `[0, 3]`
   */
  PointType& getCorner(int i)
  {
    SLIC_ASSERT(i >= 0 && i < 4);
    return m_controlPoints[i];
  }

  /*!
   * \brief Returns the \a i-th corner point, oriented ccw
   *
   * \param [in] i Corner index in `[0, 3]`
   */
  const PointType& getCorner(int i) const
  {
    SLIC_ASSERT(i >= 0 && i < 4);
    return m_controlPoints[i];
  }

  /*!
   * \brief Returns a Gregory tangent point for an edge
   *
   * \param [in] e Edge index in `[0, 3]`, oriented ccw
   * \param [in] t Tangent point index in `[0, 1]`
   */
  PointType& getTangent(int e, int t)
  {
    SLIC_ASSERT(e >= 0 && e < 4);
    SLIC_ASSERT(t >= 0 && t < 2);
    return m_controlPoints[12 + 2 * e + t];
  }

  /*!
   * \brief Returns a Gregory tangent point for an edge
   *
   * \param [in] e Edge index in `[0, 3]`, oriented ccw
   * \param [in] t Tangent point index in `[0, 1]`
   */
  const PointType& getTangent(int e, int t) const
  {
    SLIC_ASSERT(e >= 0 && e < 4);
    SLIC_ASSERT(t >= 0 && t < 2);
    return m_controlPoints[12 + 2 * e + t];
  }

  /*!
   * \brief Returns the two Gregory tangent points adjacent to a corner
   *
   * \param [in] i Corner index in `[0, 3]`, oriented ccw
   * \param [out] v0 Tangent point from the preceding edge
   * \param [out] v1 Tangent point from the following edge
   */
  void getTangentsByCorner(int i, PointType& v0, PointType& v1) const
  {
    SLIC_ASSERT(i >= 0 && i < 4);
    v0 = getTangent((i + 3) % 4, 1);
    v1 = getTangent(i, 0);
  }

  /*!
   * \brief Returns a control point on a boundary edge
   *
   * \param [in] e Edge index in `[0, 3]`
   * \param [in] k Boundary point index in `[0, 3]`
   *
   * Values `k=0` and `k=3` are the edge's corner points; values `k=1` and `k=2`
   * are the cubic boundary control points.
   */
  PointType& getBoundaryPoint(int e, int k)
  {
    SLIC_ASSERT(e >= 0 && e < 4);
    SLIC_ASSERT(k >= 0 && k < 4);
    return m_controlPoints[s_edge_index_map[e][k]];
  }

  /*!
   * \brief Returns a control point on a boundary edge
   *
   * \param [in] e Edge index in `[0, 3]`
   * \param [in] k Boundary point index in `[0, 3]`
   *
   * Values `k=0` and `k=3` are the edge's corner points; values `k=1` and `k=2`
   * are the cubic boundary control points.
   */
  const PointType& getBoundaryPoint(int e, int k) const
  {
    SLIC_ASSERT(e >= 0 && e < 4);
    SLIC_ASSERT(k >= 0 && k < 4);
    return m_controlPoints[s_edge_index_map[e][k]];
  }

  /*!
   * \brief Returns a reference to the patch's control points
   */
  CoordsVec& getControlPoints() { return m_controlPoints; }

  /// \brief Returns a reference to the patch's control points
  const CoordsVec& getControlPoints() const { return m_controlPoints; }

  /*!
   * \brief Evaluates the Gregory patch at the given parameter values
   *
   * \param [in] u Parameter value on the first axis
   * \param [in] v Parameter value on the second axis
   *
   * A cubic Gregory patch is evaluated by constructing the equivalent bicubic Bezier patch
   * whose interior control points are blended from the Gregory tangent points at (\a u, \a v).
   */
  PointType evaluate(T u, T v) const
  {
    const auto intermediate = setup_intermediate_bezier(u, v, 0);
    return intermediate.bpatch.evaluate(u, v);
  }

  /*!
   * \brief Evaluates all first derivatives of the Gregory patch at (\a u, \a v)
   *
   * \param [in] u Parameter value at which to evaluate on the first axis
   * \param [in] v Parameter value at which to evaluate on the second axis
   * \param [out] eval The point value of the Gregory patch at (u, v)
   * \param [out] Du The vector value of S_u(u, v)
   * \param [out] Dv The vector value of S_v(u, v)
  */
  void evaluateFirstDerivatives(T u, T v, PointType& eval, VectorType& Du, VectorType& Dv) const
  {
    const auto intermediate = setup_intermediate_bezier(u, v, 1);
    intermediate.bpatch.evaluateFirstDerivatives(u, v, eval, Du, Dv);

    // Chain rule correction due to (u,v)-dependent interior control points
    axom::StaticArray<T, 4> Bu, dBu, Bv, dBv;
    evaluate_cubic_bernstein(u, Bu, dBu);
    evaluate_cubic_bernstein(v, Bv, dBv);

    const T w11 = Bu[1] * Bv[1];
    const T w21 = Bu[2] * Bv[1];
    const T w12 = Bu[1] * Bv[2];
    const T w22 = Bu[2] * Bv[2];

    Du += w11 * intermediate.Q_u[0][0] + w21 * intermediate.Q_u[1][0] +
      w12 * intermediate.Q_u[0][1] + w22 * intermediate.Q_u[1][1];
    Dv += w11 * intermediate.Q_v[0][0] + w21 * intermediate.Q_v[1][0] +
      w12 * intermediate.Q_v[0][1] + w22 * intermediate.Q_v[1][1];
  }

  /*!
   * \brief Evaluates all second derivatives of the Gregory patch at (\a u, \a v)
   *
   * \param [in] u Parameter value at which to evaluate on the first axis
   * \param [in] v Parameter value at which to evaluate on the second axis
   * \param [out] eval The point value of the Gregory patch at (u, v)
   * \param [out] Du The vector value of S_u(u, v)
   * \param [out] Dv The vector value of S_v(u, v)
   * \param [out] DuDu The vector value of S_uu(u, v)
   * \param [out] DvDv The vector value of S_vv(u, v)
   * \param [out] DuDv The mixed second derivative where it is unique, and the
   *                   a symmetric convention at the corners
   *
   * \note At a patch corner, a general Gregory patch need not have a unique
   * second derivative. The returned mixed derivative uses the symmetric
   * corner convention described in setup_intermediate_bezier().
   */
  void evaluateSecondDerivatives(T u,
                                 T v,
                                 PointType& eval,
                                 VectorType& Du,
                                 VectorType& Dv,
                                 VectorType& DuDu,
                                 VectorType& DvDv,
                                 VectorType& DuDv) const
  {
    const auto intermediate = setup_intermediate_bezier(u, v, 2);
    intermediate.bpatch.evaluateSecondDerivatives(u, v, eval, Du, Dv, DuDu, DvDv, DuDv);

    // Chain rule correction due to (u,v)-dependent interior control points
    axom::StaticArray<T, 4> Bu, dBu, Bv, dBv;
    evaluate_cubic_bernstein(u, Bu, dBu);
    evaluate_cubic_bernstein(v, Bv, dBv);

    const T w11 = Bu[1] * Bv[1];
    const T w21 = Bu[2] * Bv[1];
    const T w12 = Bu[1] * Bv[2];
    const T w22 = Bu[2] * Bv[2];

    const T wu11 = dBu[1] * Bv[1];
    const T wu21 = dBu[2] * Bv[1];
    const T wu12 = dBu[1] * Bv[2];
    const T wu22 = dBu[2] * Bv[2];

    const T wv11 = Bu[1] * dBv[1];
    const T wv21 = Bu[2] * dBv[1];
    const T wv12 = Bu[1] * dBv[2];
    const T wv22 = Bu[2] * dBv[2];

    // First derivative corrections
    Du += w11 * intermediate.Q_u[0][0] + w21 * intermediate.Q_u[1][0] +
      w12 * intermediate.Q_u[0][1] + w22 * intermediate.Q_u[1][1];
    Dv += w11 * intermediate.Q_v[0][0] + w21 * intermediate.Q_v[1][0] +
      w12 * intermediate.Q_v[0][1] + w22 * intermediate.Q_v[1][1];

    // Second derivative corrections
    DuDu += T(2) *
        (wu11 * intermediate.Q_u[0][0] + wu21 * intermediate.Q_u[1][0] +
         wu12 * intermediate.Q_u[0][1] + wu22 * intermediate.Q_u[1][1]) +
      (w11 * intermediate.Q_uu[0][0] + w21 * intermediate.Q_uu[1][0] +
       w12 * intermediate.Q_uu[0][1] + w22 * intermediate.Q_uu[1][1]);

    DvDv += T(2) *
        (wv11 * intermediate.Q_v[0][0] + wv21 * intermediate.Q_v[1][0] +
         wv12 * intermediate.Q_v[0][1] + wv22 * intermediate.Q_v[1][1]) +
      (w11 * intermediate.Q_vv[0][0] + w21 * intermediate.Q_vv[1][0] +
       w12 * intermediate.Q_vv[0][1] + w22 * intermediate.Q_vv[1][1]);

    DuDv += (wu11 * intermediate.Q_v[0][0] + wu21 * intermediate.Q_v[1][0] +
             wu12 * intermediate.Q_v[0][1] + wu22 * intermediate.Q_v[1][1]) +
      (wv11 * intermediate.Q_u[0][0] + wv21 * intermediate.Q_u[1][0] +
       wv12 * intermediate.Q_u[0][1] + wv22 * intermediate.Q_u[1][1]) +
      (w11 * intermediate.Q_uv[0][0] + w21 * intermediate.Q_uv[1][0] +
       w12 * intermediate.Q_uv[0][1] + w22 * intermediate.Q_uv[1][1]);
  }

  /*!
   * \brief Converts this cubic Gregory patch to an exactly equivalent
   *  rational Bezier patch of bidegree (7, 7)
   *
   * While the 12 boundary points of a Gregory patch are normal Bezier control
   * points, each of the four interior control points is a rational blend
   * of two tangent points:
   *
   *    Q_ij(u, v) = N_ij(u, v) / D_ij(u, v)
   *
   * where D_ij(u,v) = w_a + w_b and N_ij(u,v) = w_a*A_ij + w_b*B_ij.
   * By construction, N_ij and D_ij are themselves bilinear Bezier patches,
   * and so the whole surface can be represented with a single common denominator
   * by multiplying through all four D_ij and re-organizing the coefficients
   * of the result. This produces a patch of degree 7:
   *
   * 3 (base bicubic) + 4 (product of the four linear denominators) = 7
   *
   * \note The resulting patch has weight exactly zero at each corner. However,
   *  it by construction is continuous and first-order differentiable at each corner.
   *  Like the original Gregory patch, it does not have uniquely defined second
   *  derivatives at the corners.
   *
   * \return A rational Bezier patch of order (7, 7)
   */
  BezierPatch<T, 3> toBezierPatch() const
  {
    // Use BezierPatch objects as containers for polynomial coefficient.
    // A scalar coefficient is stored in coordinate 0 of a 1D control point.
    using VectorPolynomial = BezierPatch<T, 3>;
    using ScalarPolynomial = BezierPatch<T, 1>;

    // Multiply two tensor-product Bernstein polynomials of the form
    //   P(u,v) = sum_i sum_j P(i,j) B_i^{m_p}(u) B_j^{n_p}(v).
    // If P has bidegree (m_p, n_p) and contains (m_p + 1, n_p + 1) coefficients,
    // the product has bidegree (m_p + m_q, n_p + n_q) and a grid of size
    // (m_p + m_q + 1, n_p + n_q + 1).
    auto bernsteinProduct = [](const auto& P, const ScalarPolynomial& Q) {
      const int m_p = P.getOrder_u();
      const int n_p = P.getOrder_v();

      const int m_q = Q.getOrder_u();
      const int n_q = Q.getOrder_v();

      const int m_pq = m_p + m_q;  // Degrees of P * Q
      const int n_pq = n_p + n_q;

      using Polynomial = typename std::decay<decltype(P)>::type;
      using Coefficient = typename Polynomial::PointType;
      const auto binom = utilities::binomialCoefficient;
      Polynomial C(m_pq, n_pq);

      C.getControlPoints().fill(Coefficient(T(0)));

      // Iterate over the u indices
      for(int i_p = 0; i_p <= m_p; ++i_p)
      {
        for(int i_q = 0; i_q <= m_q; ++i_q)
        {
          // Get the coefficient of the product of the u Bernstein polynomials.
          const int i_pq = i_p + i_q;
          const double cu =
            static_cast<double>(binom(m_p, i_p)) * binom(m_q, i_q) / binom(m_pq, i_pq);

          // Iterate over the v indices
          for(int j_p = 0; j_p <= n_p; ++j_p)
          {
            for(int j_q = 0; j_q <= n_q; ++j_q)
            {
              // Get the coefficient of the product of the v Bernstein polynomials.
              const int j_pq = j_p + j_q;
              const double cv =
                static_cast<double>(binom(n_p, j_p)) * binom(n_q, j_q) / binom(n_pq, j_pq);

              const T factor = static_cast<T>(cu * cv) * Q(i_q, j_q)[0];
              C(i_pq, j_pq).array() += factor * P(i_p, j_p).array();
            }
          }
        }
      }
      return C;
    };

    // Add two polynomial coefficient nets of the same bidegree.
    auto addCoefficients = [](VectorPolynomial& sum, const VectorPolynomial& term) {
      SLIC_ASSERT(sum.getOrder_u() == term.getOrder_u());
      SLIC_ASSERT(sum.getOrder_v() == term.getOrder_v());
      for(int i = 0; i <= sum.getOrder_u(); ++i)
      {
        for(int j = 0; j <= sum.getOrder_v(); ++j)
        {
          sum(i, j).array() += term(i, j).array();
        }
      }
    };

    // Let C_boundary be the bicubic polynomial with the 12 boundary control
    // points and zeros at the four interior positions. Then the Gregory surface is
    //   S = C_boundary + sum_ij B_i(u) B_j(v) N_ij / D_ij, where i,j=1,2.
    // Taking W = product_ij D_ij, we have
    //   S = (W*C_boundary + W*sum_ij B_i(u) B_j(v) N_ij / D_ij) / W
    //   S = (W*C_boundary + sum_ij B_i(u) B_j(v) N_ij * (W/D_ij)) / W
    // Here W/D_ij is, for each D_ij, the product of the other three denominators.
    // This can be expressed as a rational Bezier polynomial with coefficients equal
    //  to the numerator expanded in the bidegree-(7,7) Bernstein basis, and weights
    //  equal to W elevated to bidegree-(7,7) from (4,4).

    // Each N_ij blends the two tangents adjacent to its bicubic interior slot.
    // For reference: getTangent(which_edge, which_tangent)
    VectorPolynomial N[2][2];
    N[0][0] = VectorPolynomial(1, 1);  // u*G(0,0) + v*G(3,1)
    N[0][0](0, 0) = PointType(T(0));
    N[0][0](1, 0) = getTangent(0, 0);
    N[0][0](0, 1) = getTangent(3, 1);
    N[0][0](1, 1) = PointType(getTangent(0, 0).array() + getTangent(3, 1).array());

    N[1][0] = VectorPolynomial(1, 1);  // (1-u)*G(0,1) + v*G(1,0)
    N[1][0](0, 0) = getTangent(0, 1);
    N[1][0](1, 0) = PointType(T(0));
    N[1][0](0, 1) = PointType(getTangent(0, 1).array() + getTangent(1, 0).array());
    N[1][0](1, 1) = getTangent(1, 0);

    N[0][1] = VectorPolynomial(1, 1);  // u*G(2,1) + (1-v)*G(3,0)
    N[0][1](0, 0) = getTangent(3, 0);
    N[0][1](1, 0) = PointType(getTangent(2, 1).array() + getTangent(3, 0).array());
    N[0][1](0, 1) = PointType(T(0));
    N[0][1](1, 1) = getTangent(2, 1);

    N[1][1] = VectorPolynomial(1, 1);  // (1-u)*G(2,0) + (1-v)*G(1,1)
    N[1][1](0, 0) = PointType(getTangent(2, 0).array() + getTangent(1, 1).array());
    N[1][1](1, 0) = getTangent(1, 1);
    N[1][1](0, 1) = getTangent(2, 0);
    N[1][1](1, 1) = PointType(T(0));

    // The blending weights are given by D_ij(s,t) = wa + wb,
    // for s,t in {0,1}. Index the grid by [i][j][s][t].
    static constexpr T D_coefficients[2][2][2][2] = {
      {{{0.0, 1.0}, {1.0, 2.0}}, {{1.0, 0.0}, {2.0, 1.0}}},
      {{{1.0, 2.0}, {0.0, 1.0}}, {{2.0, 1.0}, {1.0, 0.0}}}};
    ScalarPolynomial D[2][2];
    for(int i = 0; i < 2; ++i)
    {
      for(int j = 0; j < 2; ++j)
      {
        D[i][j] = ScalarPolynomial(1, 1);
        for(int s = 0; s < 2; ++s)
        {
          for(int t = 0; t < 2; ++t)
          {
            D[i][j](s, t)[0] = D_coefficients[i][j][s][t];
          }
        }
      }
    }

    // Product of the three denominators other than D_ij: each of bidegree (3, 3).
    ScalarPolynomial denominator_products[2][2];
    denominator_products[0][0] = bernsteinProduct(bernsteinProduct(D[0][1], D[1][0]), D[1][1]);
    denominator_products[0][1] = bernsteinProduct(bernsteinProduct(D[0][0], D[1][0]), D[1][1]);
    denominator_products[1][0] = bernsteinProduct(bernsteinProduct(D[0][0], D[0][1]), D[1][1]);
    denominator_products[1][1] = bernsteinProduct(bernsteinProduct(D[0][0], D[0][1]), D[1][0]);

    // Bernstein coefficients of the product of all four denominators:
    // W(u,v) = (u+v)(1-u+v)(u+1-v)(2-u-v), of bidegree (4, 4).
    // clang-format off
    static constexpr T W_coefficients[5][5] = {
      {   0.,  1./ 2.,   5./6.,  1./2.,     0.},
      {1./2.,  7./ 8.,   7./6.,  7./8.,  1./2.},
      {5./6.,  7./ 6.,  13./9.,  7./6.,  5./6.},
      {1./2.,  7./ 8.,   7./6.,  7./8.,  1./2.},
      {   0.,  1./ 2.,   5./6.,  1./2.,     0.}};
    // clang-format on
    ScalarPolynomial W(4, 4);
    for(int i = 0; i <= 4; ++i)
    {
      for(int j = 0; j <= 4; ++j)
      {
        W(i, j)[0] = W_coefficients[i][j];
      }
    }

    // C_boundary has the 12 fixed Bezier control points and zero interior
    // coefficients. Its contribution to the rational numerator is W*C_boundary.
    const VectorPolynomial boundary_polynomial = get_bezier_boundary();
    VectorPolynomial numerator_polynomial = bernsteinProduct(boundary_polynomial, W);

    // Add B_{i+1}^3 B_{j+1}^3 N_ij times the other three denominators.
    for(int j = 0; j < 2; ++j)
    {
      for(int i = 0; i < 2; ++i)
      {
        // A single 1 at (i+1,j+1) represents B_{i+1}^3(u) B_{j+1}^3(v).
        ScalarPolynomial interior_basis(3, 3);
        interior_basis.getControlPoints().fill(typename ScalarPolynomial::PointType(T(0)));
        interior_basis(i + 1, j + 1)[0] = T(1);

        // Evaluate B_i(u) B_j(v) N_ij * (W/D_ij)
        const VectorPolynomial interior_numerator_term =
          bernsteinProduct(bernsteinProduct(N[i][j], denominator_products[i][j]), interior_basis);
        addCoefficients(numerator_polynomial, interior_numerator_term);
      }
    }

    // The denominator is W, expressed at the numerator's bidegree.
    ScalarPolynomial denominator_polynomial = W;
    denominator_polynomial.degreeElevate(7, 7);

    // --- Assemble the final rational bidegree-(7,7) Bezier patch --------
    constexpr int ORD = 7;
    BezierPatch<T, 3> bpatch(ORD, ORD);
    bpatch.makeRational();

    // Set the control point and weight for each non-corner node.
    // This is because the corner weights are zero by construction,
    //  and must be handled separately.
    for(int l = 0; l <= ORD; ++l)
    {
      for(int k = 0; k <= ORD; ++k)
      {
        const bool isCorner = (k == 0 || k == ORD) && (l == 0 || l == ORD);
        const T w = denominator_polynomial(k, l)[0];
        if(isCorner)
        {
          SLIC_ASSERT(w == T(0));
          continue;
        }
        SLIC_ASSERT(w > T(0));

        bpatch(k, l).array() = numerator_polynomial(k, l).array() / w;
        bpatch.setWeight(k, l, w);
      }
    }

    // Set the corners manually. We enforce that edge-adjacent nodes
    //  match exactly to correct any floating point errors.
    // This ensures the result is continuous at the vertices.
    constexpr int corner_nodes[4][2] = {{0, 0}, {ORD, 0}, {ORD, ORD}, {0, ORD}};
    for(int corner_idx = 0; corner_idx < 4; ++corner_idx)
    {
      const auto& cn = corner_nodes[corner_idx];
      const int k = cn[0];
      const int l = cn[1];

      // Pick the neighbors based on corners
      const int dk = (k == 0) ? 1 : -1;  // step toward the interior in u
      const int dl = (l == 0) ? 1 : -1;  // step toward the interior in v
      const PointType& P = getCorner(corner_idx);
      bpatch(k, l) = P;
      bpatch(k + dk, l) = P;
      bpatch(k, l + dl) = P;

      bpatch.setWeight(k, l, T(0));
    }

    SLIC_ASSERT(bpatch.isValidBezier());
    return bpatch;
  }

  /*!
   * \brief Evaluates the first derivative in the u direction
   *
   * \param [in] u Parameter value on the first axis
   * \param [in] v Parameter value on the second axis
   */
  VectorType du(T u, T v) const
  {
    PointType eval;
    VectorType Du, Dv;
    evaluateFirstDerivatives(u, v, eval, Du, Dv);
    return Du;
  }

  /*!
   * \brief Evaluates the first derivative in the v direction
   *
   * \param [in] u Parameter value on the first axis
   * \param [in] v Parameter value on the second axis
   */
  VectorType dv(T u, T v) const
  {
    PointType eval;
    VectorType Du, Dv;
    evaluateFirstDerivatives(u, v, eval, Du, Dv);
    return Dv;
  }

  /*!
   * \brief Evaluates the second derivative in the u direction
   *
   * \param [in] u Parameter value on the first axis
   * \param [in] v Parameter value on the second axis
   */
  VectorType dudu(T u, T v) const
  {
    PointType eval;
    VectorType Du, Dv, DuDu, DvDv, DuDv;
    evaluateSecondDerivatives(u, v, eval, Du, Dv, DuDu, DvDv, DuDv);
    return DuDu;
  }

  /*!
   * \brief Evaluates the second derivative in the v direction
   *
   * \param [in] u Parameter value on the first axis
   * \param [in] v Parameter value on the second axis
   */
  VectorType dvdv(T u, T v) const
  {
    PointType eval;
    VectorType Du, Dv, DuDu, DvDv, DuDv;
    evaluateSecondDerivatives(u, v, eval, Du, Dv, DuDu, DvDv, DuDv);
    return DvDv;
  }

  /*!
   * \brief Evaluates the mixed second derivative
   *
   * \param [in] u Parameter value on the first axis
   * \param [in] v Parameter value on the second axis
   * \note At a corner this returns the symmetric convention from
   * evaluateSecondDerivatives(), since the mixed derivative is not unique.
   */
  VectorType dudv(T u, T v) const
  {
    PointType eval;
    VectorType Du, Dv, DuDu, DvDv, DuDv;
    evaluateSecondDerivatives(u, v, eval, Du, Dv, DuDu, DvDv, DuDv);
    return DuDv;
  }

  /// \brief Returns an axis-aligned bounding box containing the patch
  BoundingBoxType boundingBox() const
  {
    return BoundingBoxType(m_controlPoints.data(), static_cast<int>(m_controlPoints.size()));
  }

  /// \brief Returns an oriented bounding box containing the patch
  OrientedBoundingBoxType orientedBoundingBox() const
  {
    return OrientedBoundingBoxType(m_controlPoints.data(), static_cast<int>(m_controlPoints.size()));
  }

  /*!
   * \brief Simple formatted print of a Gregory Patch instance
   *
   * \param os The output stream to write to
   */
  void print(std::ostream& os) const
  {
    os << "GregoryPatch(vertices [";
    for(int i = 0; i < 4; ++i)
    {
      os << getCorner(i) << (i < 3 ? ", " : "]");
    }

    os << ", edge points [";
    for(int e = 0; e < 4; ++e)
    {
      for(int k = 1; k < 3; ++k)
      {
        os << getBoundaryPoint(e, k) << (e < 3 || k < 2 ? ", " : "]");
      }
    }

    os << ", tangent points [";
    for(int e = 0; e < 4; ++e)
    {
      for(int t = 0; t < 2; ++t)
      {
        os << getTangent(e, t) << (e < 3 || t < 1 ? ", " : "]");
      }
    }

    os << ")";
  }

private:
  /*!
   * \brief Stores the temporary Bezier patch and blended interior point derivatives
   *
   * The Gregory patch evaluation converts the control net to a bicubic Bezier patch at
   * a specific parameter value. The four interior Bezier points, `Q`, depend on the
   * evaluation parameters, so derivative evaluation also requires their first and second
   * derivatives.
   */
  struct IntermediateBlendingDerivatives
  {
    /// \brief Equivalent bicubic Bezier patch for the requested parameter value
    BezierPatch<T, 3> bpatch;

    /// \brief Blended interior Bezier control points and derivatives
    PointType Q[2][2];
    VectorType Q_u[2][2];
    VectorType Q_v[2][2];
    VectorType Q_uu[2][2];
    VectorType Q_vv[2][2];
    VectorType Q_uv[2][2];
  };

  /*!
   * \brief Constructs the equivalent Bezier patch and parameter-dependent interior data
   *
   * \param [in] u Parameter value on the first axis
   * \param [in] v Parameter value on the second axis
   * \param [in] derivative_order Highest derivative order to compute, in `[0, 2]`
   *
   * The returned bicubic Bezier patch has the Gregory boundary control points copied
   * directly and the four interior control points blended from the Gregory tangent points.
   */
  IntermediateBlendingDerivatives setup_intermediate_bezier(T u, T v, int derivative_order) const
  {
    IntermediateBlendingDerivatives out;
    out.bpatch = get_bezier_boundary();

    const T um = T(1) - u;
    const T vm = T(1) - v;

    // For each interior point (i,j), select which corner's tangents to use:
    //   (0,0)->corner0, (1,0)->corner1, (0,1)->corner3, (1,1)->corner2
    static constexpr int corner_of[2][2] = {{0, 3}, {1, 2}};

    for(int j = 0; j < 2; ++j)
    {
      const T wb = (j == 0) ? v : vm;
      const T wb_v = (j == 0) ? T(1) : T(-1);

      for(int i = 0; i < 2; ++i)
      {
        const T wa = (i == 0) ? u : um;
        const T wa_u = (i == 0) ? T(1) : T(-1);

        const int corner = corner_of[i][j];

        PointType tPrev, tNext;
        getTangentsByCorner(corner, tPrev, tNext);

        // A receives the u weight and B the v weight. Since edges run
        // counterclockwise, u uses the following edge at corners 0 and 2,
        // and the preceding edge at corners 1 and 3.
        const bool u_uses_following_edge = (corner % 2 == 0);
        const PointType& A = u_uses_following_edge ? tNext : tPrev;
        const PointType& B = u_uses_following_edge ? tPrev : tNext;

        const T denom = wa + wb;
        if(axom::utilities::isNearlyEqual(denom, T(0), PRIMAL_TINY))
        {
          // The blending function has no unique limit at this corner.
          // In particular, there is no single mixed second derivative exactly at the corner,
          //  so we use a symmetric midpoint convention here instead.
          // Its bicubic basis vanishes to second order, so the surface position and first
          //  are unaffected by this ambiguity.
          out.Q[i][j] = PointType((A.array() + B.array()) / T(2));
          out.Q_u[i][j] = VectorType(T(0));
          out.Q_v[i][j] = VectorType(T(0));
          out.Q_uu[i][j] = VectorType(T(0));
          out.Q_vv[i][j] = VectorType(T(0));
          out.Q_uv[i][j] = VectorType(T(0));
          continue;
        }

        out.Q[i][j] = PointType((wa * A.array() + wb * B.array()) / denom);

        if(derivative_order >= 1)
        {
          // Since wa depends only on u and wb depends only on v:
          //   dQ/du uses only wa_u; dQ/dv uses only wb_v.
          out.Q_u[i][j] = VectorType((wa_u * (A.array() - out.Q[i][j].array())) / denom);
          out.Q_v[i][j] = VectorType((wb_v * (B.array() - out.Q[i][j].array())) / denom);
        }
        else
        {
          out.Q_u[i][j] = VectorType(T(0));
          out.Q_v[i][j] = VectorType(T(0));
        }

        if(derivative_order >= 2)
        {
          // Second derivatives for linear weights (wa, wb):
          //   Q_uu = -(2*wa_u/denom) * Q_u
          //   Q_vv = -(2*wb_v/denom) * Q_v
          //   Q_uv = -(wa_u*Q_v + wb_v*Q_u)/denom
          out.Q_uu[i][j] = (-T(2) * wa_u / denom) * out.Q_u[i][j];
          out.Q_vv[i][j] = (-T(2) * wb_v / denom) * out.Q_v[i][j];
          out.Q_uv[i][j] = (-(wa_u * out.Q_v[i][j] + wb_v * out.Q_u[i][j])) / denom;
        }
        else
        {
          out.Q_uu[i][j] = VectorType(T(0));
          out.Q_vv[i][j] = VectorType(T(0));
          out.Q_uv[i][j] = VectorType(T(0));
        }
      }
    }

    set_bezier_interior(out.bpatch, out.Q);
    return out;
  }

  /*!
   * \brief Assigns the four interior control points of a bicubic Bezier patch
   *
   * \param [in,out] bpatch The bicubic Bezier patch to update
   * \param [in] Q The four interior control points, indexed by interior u and v position
   */
  static void set_bezier_interior(BezierPatch<T, 3>& bpatch, const PointType Q[2][2])
  {
    bpatch(1, 1) = Q[0][0];
    bpatch(2, 1) = Q[1][0];
    bpatch(1, 2) = Q[0][1];
    bpatch(2, 2) = Q[1][1];
  }

  /*!
   * \brief Copies the Gregory boundary into a bicubic Bezier patch
   *
   * The returned patch has its 12 exterior control points initialized from the Gregory
   * patch boundary. The four interior control points are set to zero.
   * 
   * \sa set_bezier_interior(BezierPatch<T, 3>&, const PointType[2][2])
   */
  BezierPatch<T, 3> get_bezier_boundary() const
  {
    BezierPatch<T, 3> bpatch(3, 3);
    bpatch(1, 1) = PointType(T(0));
    bpatch(2, 1) = PointType(T(0));
    bpatch(1, 2) = PointType(T(0));
    bpatch(2, 2) = PointType(T(0));

    bpatch(0, 0) = getCorner(0);
    bpatch(1, 0) = getBoundaryPoint(0, 1);
    bpatch(2, 0) = getBoundaryPoint(0, 2);
    bpatch(3, 0) = getCorner(1);

    bpatch(3, 1) = getBoundaryPoint(1, 1);
    bpatch(3, 2) = getBoundaryPoint(1, 2);
    bpatch(3, 3) = getCorner(2);

    bpatch(2, 3) = getBoundaryPoint(2, 1);
    bpatch(1, 3) = getBoundaryPoint(2, 2);
    bpatch(0, 3) = getCorner(3);

    bpatch(0, 2) = getBoundaryPoint(3, 1);
    bpatch(0, 1) = getBoundaryPoint(3, 2);

    return bpatch;
  }

  /*!
   * \brief Evaluates cubic Bernstein basis functions and their first derivatives
   *
   * \param [in] t Parameter value
   * \param [out] B Cubic Bernstein basis values at \a t
   * \param [out] dB First derivative values of the cubic Bernstein basis at \a t
   */
  static void evaluate_cubic_bernstein(T t, axom::StaticArray<T, 4>& B, axom::StaticArray<T, 4>& dB)
  {
    const T tm = T(1) - t;
    const T tm2 = tm * tm;
    const T t2 = t * t;

    B[0] = tm2 * tm;
    B[1] = T(3) * t * tm2;
    B[2] = T(3) * t2 * tm;
    B[3] = t2 * t;

    dB[0] = -T(3) * tm2;
    dB[1] = T(3) * tm2 - T(6) * t * tm;
    dB[2] = T(6) * t * tm - T(3) * t2;
    dB[3] = T(3) * t2;
  }

  CoordsVec m_controlPoints;

  /*!
   * \brief Maps boundary curve control point indices to control net storage indices
   *
   * The first index selects a directed edge. The second index selects one of the four
   * cubic boundary control points on that edge.
   */
  static constexpr int s_edge_index_map[4][4] = {{/*V0*/ 0, /*E01*/ 4, /*E02*/ 5, /*V1*/ 1},
                                                 {/*V1*/ 1, /*E11*/ 6, /*E12*/ 7, /*V2*/ 2},
                                                 {/*V2*/ 2, /*E21*/ 8, /*E22*/ 9, /*V3*/ 3},
                                                 {/*V3*/ 3, /*E31*/ 10, /*E32*/ 11, /*V0*/ 0}};
};

//------------------------------------------------------------------------------
/// Free functions related to GregoryPatch
//------------------------------------------------------------------------------
template <typename T>
std::ostream& operator<<(std::ostream& os, const GregoryPatch<T>& nPatch)
{
  nPatch.print(os);
  return os;
}

}  // namespace primal
}  // namespace axom

/// Overload to format a primal::GregoryPatch using fmt
template <typename T>
struct axom::fmt::formatter<axom::primal::GregoryPatch<T>> : ostream_formatter
{ };

#endif  // AXOM_PRIMAL_GREGORY_PATCH_HPP_
