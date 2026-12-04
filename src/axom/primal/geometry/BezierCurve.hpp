// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/*!
 * \file BezierCurve.hpp
 *
 * \brief A BezierCurve primitive
 */

#include "axom/core.hpp"
#include "axom/slic.hpp"

#include "axom/primal/geometry/Point.hpp"
#include "axom/primal/geometry/Vector.hpp"
#include "axom/primal/geometry/Segment.hpp"
#include "axom/primal/geometry/BoundingBox.hpp"
#include "axom/primal/geometry/OrientedBoundingBox.hpp"

#include "axom/primal/operators/curvature.hpp"
#include "axom/primal/operators/squared_distance.hpp"

#include <vector>
#include <ostream>
#include "axom/fmt.hpp"

namespace axom
{
namespace primal
{
// Forward declare the templated classes and operator functions
template <typename T, int NDIMS>
class BezierCurve;

/// \brief Overloaded output operator for Bezier Curves
template <typename T, int NDIMS>
std::ostream& operator<<(std::ostream& os, const BezierCurve<T, NDIMS>& bCurve);

/*!
 * \class BezierCurve
 *
 * \brief Represents a Bezier curve defined by an array of control points
 * \tparam T the coordinate type, e.g., double, float, etc.
 * \tparam NDIMS the number of dimensions
 *
 * The order of a Bezier curve with N+1 control points is N.
 * \note This class uses `order` interchangeably with `degree`.
 *  This contrasts with NURBS objects, for which `order = degree + 1`
 * The curve is approximated by the control points, parametrized from t=0 to t=1.
 * 
 * Contains an array of nonnegative weights to represent a rational Bezier curve.
 * Nonrational Bezier curves are identified by an empty weights array.
 * 
 * A "valid" curve is continuous over the parametric domain and
 * interpolates the two endpoints.
 * A default-constructed curve will have order -1, and is "invalid".
 * Arrays of nodes and weights will be empty, and most methods are invalid 
 * 
 * Algorithms for Rational Bezier curves derived from 
 * Gerald Farin, "Algorithms for rational Bezier curves"
 * Computer-Aided Design, Volume 15, Number 2, 1983,
 */
template <typename T, int NDIMS>
class BezierCurve
{
public:
  using NumericType = T;
  using PointType = Point<T, NDIMS>;
  using VectorType = Vector<T, NDIMS>;
  using SegmentType = Segment<T, NDIMS>;
  using WeightsVec = axom::Array<T>;
  using CoordsVec = axom::Array<PointType>;
  using BoundingBoxType = BoundingBox<T, NDIMS>;
  using OrientedBoundingBoxType = OrientedBoundingBox<T, NDIMS>;

  AXOM_STATIC_ASSERT_MSG((NDIMS == 1) || (NDIMS == 2) || (NDIMS == 3),
                         "A Bezier Curve object may be defined in 1-, 2-, or 3-D");

  AXOM_STATIC_ASSERT_MSG(std::is_arithmetic<T>::value,
                         "A Bezier Curve must be defined using an arithmetic type");

public:
  ///@{
  /**  
   * \name Constructors for polynomial and rational Bezier curves
   *
   * The constructors allow for flexible initialization of BezierCurve objects from:
   * - 1D arrays of control points and weights,
   * - C-style arrays of control points and weights,
   * - Specified polynomial orders,
   * - Rational or polynomial (nonrational) curves, depending on the presence of weights.
   *
   * The curve is parametrized from t=0 to t=1. 
   * 
   * Rational curves are identified by a non-empty weights array, 
   * and nonrational curves by an empty weights array.
   *
   * Rational weights must be nonnegative. Interior zero weights remove their
   * control points from the curve. A zero-weight endpoint requires order at
   * least one, a positive adjacent weight, and an equal adjacent control point
   * to preserve interpolation at that endpoint.
   */

  /*!
   * \brief Constructor for a Bezier Curve from ArrayViews of control points and weights
   *
   * \param [in] controlPoints ArrayView with zero or \a ord+1 control points
   * \param [in] weights ArrayView with zero or \a ord+1 valid nonnegative weights
   * \param [in] ord The Curve's polynomial order
   * 
   * If \a controlPoints is empty, we still allocate space for \a ord+1 control points
   * \pre order \a ord is greater than or equal to -1
   * \pre controlPoints is either empty or has size \a ord+1
   * \pre weights is either empty or has size of controlPoints
   */
  BezierCurve(axom::ArrayView<const PointType> controlPoints, axom::ArrayView<const T> weights, int ord)
  {
    SLIC_ASSERT(ord >= -1);
    const int SZ = utilities::max(0, ord + 1);

    SLIC_ASSERT(weights.empty() || controlPoints.size() == weights.size());

    // note: always allocates space for the control points
    if(controlPoints.empty())
    {
      m_controlPoints.resize(SZ);
    }
    else
    {
      SLIC_ASSERT(controlPoints.size() == SZ);
      SLIC_ASSERT(controlPoints.data() != nullptr);
      m_controlPoints = controlPoints;
    }

    // note: only allocates when weights are supplied
    if(!weights.empty())
    {
      SLIC_ASSERT(weights.size() == SZ);
      SLIC_ASSERT(weights.data() != nullptr);
      m_weights = weights;
      SLIC_ASSERT(isValidBezier());
    }
  }

  /// Constructor for a Bezier Curve from ArrayViews of (non-const) control points and weights
  BezierCurve(axom::ArrayView<PointType> pts, axom::ArrayView<T> weights, int ord)
    : BezierCurve(axom::ArrayView<const PointType>(pts.data(), pts.size()),
                  axom::ArrayView<const T>(weights.data(), weights.size()),
                  ord)
  { }

  /*!
   * \brief Constructor for a polynomial Bezier Curve that reserves space for the control points
   *
   * \param [in] order the order of the resulting Bezier curve
   * \pre order is greater than or equal to -1.
   */
  explicit BezierCurve(int ord = -1)
    : BezierCurve(axom::ArrayView<PointType>(nullptr, 0), axom::ArrayView<T>(nullptr, 0), ord)
  { }

  /*!
   * \brief Constructor for a polynomial Bezier Curve from an array of coordinates
   *
   * \param [in] pts a vector with ord+1 control points
   * \param [in] ord The Curve's polynomial order
   * \pre order is greater than or equal to -1
   */
  BezierCurve(const PointType* pts, int ord)
    : BezierCurve(axom::ArrayView<const PointType>(pts, ord + 1),
                  axom::ArrayView<const T>(nullptr, 0),
                  ord)
  { }

  /*!
   * \brief Constructor for a rational Bezier Curve from an array of coordinates and weights
   *
   * \param [in] pts a vector with ord+1 control points
   * \param [in] weights a vector with ord+1 valid nonnegative weights
   * \param [in] ord The Curve's polynomial order
   * \pre order is greater than or equal to -1
   */
  BezierCurve(const PointType* pts, const T* weights, int ord)
    : BezierCurve(axom::ArrayView<const PointType>(pts, ord + 1),
                  axom::ArrayView<const T>(weights, weights ? ord + 1 : 0),
                  ord)
  { }

  /*!
   * \brief Constructor for a Bezier Curve from an array of coordinates
   *
   * \param [in] pts an array with ord+1 control points
   * \param [in] ord The Curve's polynomial order
   * \pre order+1 is equal to pts.size()
   */
  BezierCurve(const axom::Array<PointType>& pts, int ord)
    : BezierCurve(pts.view(), axom::ArrayView<const T>(nullptr, 0), ord)
  { }

  /*!
   * \brief Constructor for a rational Bezier Curve from arrays of coordinates and weights
   *
   * \param [in] pts an array with ord+1 control points
   * \param [in] weights an array with ord+1 nonnegative weights
   * \param [in] ord The Curve's polynomial order
   * \pre pts.size() is equal to order+1
   * \pre weights.size() is equal to order+1 or 0
   */
  BezierCurve(const axom::Array<PointType>& pts, const axom::Array<T>& weights, int ord)
    : BezierCurve(pts.view(), weights.view(), ord)
  { }

  ///@}

public:
  ///@{
  /// \name Query/modify curve properties (order, rationality, ...)

  /// Sets the order of the Bezier Curve
  void setOrder(int ord)
  {
    SLIC_ASSERT((ord >= -1));
    const int SZ = utilities::max(0, ord + 1);
    m_controlPoints.resize(SZ);
    if(isRational())
    {
      m_weights.resize(SZ);
    }
  }

  /// Returns the order of the Bezier Curve
  int getOrder() const { return static_cast<int>(m_controlPoints.size()) - 1; }

  /// Returns the number of control points of the Bezier Curve
  int getNumControlPoints() const { return static_cast<int>(m_controlPoints.size()); }

  /// Clears the list of control points, make nonrational
  void clear()
  {
    m_controlPoints.clear();
    makeNonrational();
  }

  /// Use array size as flag for rationality
  bool isRational() const { return !m_weights.empty(); }

  /// Make trivially rational. If already rational, do nothing
  void makeRational()
  {
    if(!isRational())
    {
      const int ord = getOrder();
      m_weights.resize(ord + 1);
      m_weights.fill(1.0);
    }
  }

  /// Make nonrational by shrinking array of weights
  void makeNonrational() { m_weights.resize(0); }

  ///@}

  ///@{
  /// \name Query/modify curve's geometry (control points, weights, bounding box, ...)

  /// Retrieves the control point at index \a idx
  PointType& operator[](int idx) { return m_controlPoints[idx]; }

  /// Retrieves the control point at index \a idx
  const PointType& operator[](int idx) const { return m_controlPoints[idx]; }

  const PointType& getInitPoint() const { return m_controlPoints[0]; }
  const PointType& getEndPoint() const { return m_controlPoints[m_controlPoints.size() - 1]; }

  /// Returns a reference to the Bezier curve's control points
  CoordsVec& getControlPoints() { return m_controlPoints; }

  /// Returns a const reference to the Bezier curve's control points
  const CoordsVec& getControlPoints() const { return m_controlPoints; }

  /*!
   * \brief Get a specific weight
   *
   * \param [in] idx The index of the weight
   * \pre Requires that the curve be rational
   */
  const T& getWeight(int idx) const
  {
    SLIC_ASSERT(isRational());
    return m_weights[idx];
  }

  /*!
   * \brief Set the weight at a specific index
   *
   * \param [in] idx The index of the weight
   * \param [in] weight The updated value of the weight
   * \pre Requires that the curve be rational
   * \pre Requires that the weight be nonnegative
   *
   * \warning Setting an endpoint weight to zero may make the curve discontinuous.
   */
  void setWeight(int idx, T weight)
  {
    SLIC_ASSERT(isRational());
    SLIC_ASSERT(weight >= T(0));

    m_weights[idx] = weight;
  };

  /// \brief Returns whether an endpoint has zero weight.
  ///  Polynomial curves always return false
  bool isZeroWeightEndpoint(int idx) const
  {
    const int ord = getOrder();
    return isRational() && (idx == 0 || idx == ord) && m_weights[idx] == T(0);
  }

  /*!
   * \brief Returns an equivalent curve with zero-weight endpoints removed.
   *
   * Each removed endpoint lowers the order by one. The remaining weights are
   * rescaled to preserve the parameterization. If neither endpoint has zero
   * weight, returns a copy.
   *
   * If the input is valid, the result has positive endpoint weights.
   *
   * \pre isValidBezier() must be true
   */
  BezierCurve removeZeroWeightEndpoints() const
  {
    SLIC_ASSERT(isValidBezier());
    if(!isZeroWeightEndpoint(0) && !isZeroWeightEndpoint(getOrder()))
    {
      return *this;
    }

    BezierCurve reduced = *this;

    // Check first endpoint
    if(reduced.m_weights[0] == T(0))
    {
      const int ord = reduced.getOrder();
      BezierCurve next(ord - 1);
      next.makeRational();
      for(int i = 0; i < ord; ++i)
      {
        next[i] = reduced[i + 1];

        // Removing the first endpoint gives weights n*w[i+1]/(i+1)
        next.m_weights[i] = T(ord) * reduced.m_weights[i + 1] / T(i + 1);
      }
      reduced = next;
    }

    // Check the last endpoint
    const int ord = reduced.getOrder();
    if(reduced.m_weights[ord] == T(0))
    {
      BezierCurve next(ord - 1);
      next.makeRational();
      for(int i = 0; i < ord; ++i)
      {
        next[i] = reduced[i];

        // Removing the last endpoint gives weights n*w[i]/(n-i)
        next.m_weights[i] = T(ord) * reduced.m_weights[i] / T(ord - i);
      }
      reduced = next;
    }

    return reduced;
  }

  /// Returns a reference of the Bezier curve's weights
  WeightsVec& getWeights() { return m_weights; }

  /// Returns a const reference of the Bezier curve's weights
  const WeightsVec& getWeights() const { return m_weights; }

  /// Returns an axis-aligned bounding box containing the Bezier curve
  BoundingBoxType boundingBox() const
  {
    return BoundingBoxType(m_controlPoints.data(), static_cast<int>(m_controlPoints.size()));
  }

  /// Returns an oriented bounding box containing the Bezier curve
  OrientedBoundingBoxType orientedBoundingBox() const
  {
    return OrientedBoundingBoxType(m_controlPoints.data(), static_cast<int>(m_controlPoints.size()));
  }

  /*!
   * \brief Predicate to check if the Bezier curve is approximately linear
   *
   * This function checks if the internal control points of the BezierCurve
   * are approximately on the line defined by its two endpoints
   *
   * \param [in] tol Threshold for sum of squared distances
   * \param [in] useStrictLinear If true, checks that the control points are
   *   evenly spaced along the line and not too far from the line
   * \return True if curve is near-linear
   */
  bool isLinear(double tol = 1e-8, bool useStrictLinear = false) const
  {
    const int ord = getOrder();
    if(ord <= 1)
    {
      return true;
    }

    if(useStrictLinear)
    {
      // Check that the control points are not too far away from the line,
      //  AND that they are evenly spaced along the line
      for(int p = 1; p < ord; ++p)
      {
        double t = p / static_cast<T>(ord);
        PointType the_pt = PointType::lerp(m_controlPoints[0], m_controlPoints[ord], t);

        if(squared_distance(m_controlPoints[p], the_pt) > tol)
        {
          return false;
        }
      }
    }
    else
    {
      // Check that the control points are not too far away from the line between control points
      SegmentType seg(m_controlPoints[0], m_controlPoints[ord]);

      for(int p = 1; p < ord; ++p)  // check interior control points
      {
        if(squared_distance(m_controlPoints[p], seg) > tol)
        {
          return false;
        }
      }
    }

    return true;
  }

  ///@}

  ///@{
  /// \name Query/modify curve parametrization

  /// Reverses the order of the Bezier curve's control points and weights
  void reverseOrientation()
  {
    const int ord = getOrder();
    const int mid = (ord + 1) / 2;
    for(int i = 0; i < mid; ++i)
    {
      axom::utilities::swap(m_controlPoints[i], m_controlPoints[ord - i]);
    }

    if(isRational())
    {
      for(int i = 0; i < mid; ++i)
      {
        axom::utilities::swap(m_weights[i], m_weights[ord - i]);
      }
    }
  }

  /*!
   * \brief Degree-elevates this Bezier curve to \a target_degree
   *
   * Degree elevation increases the polynomial order while preserving the curve geometry.
   * For a polynomial curve of order n, one elevation step produces an order n+1 curve
   * with control points:
   *   P'_0 = P_0
   *   P'_{n+1} = P_n
   *   P'_i = (i/(n+1)) P_{i-1} + (1 - i/(n+1)) P_i, for i=1..n
   *
   * For a rational curve, the degree elevation is performed in projective space by
   * elevating both the projective control points (w*P) and the weights (w), then
   * converting back to Euclidean control points.
   *
   * \param [in] target_degree Desired polynomial order (must be nonnegative)
   *
   * \note For BezierPatch objects, `degree` is interchangeable with `order` 
   * \note This is a no-op for empty curves (order < 0) or when the curve already has
   * a degree greater than or equal to \a target_degree
   */
  void degreeElevate(int target_degree)
  {
    SLIC_ASSERT(target_degree >= 0);

    int ord = getOrder();
    if(ord < 0 || ord >= target_degree)
    {
      return;
    }

    while(ord < target_degree)
    {
      const int n = ord;
      const int np1 = n + 1;

      axom::Array<PointType> newPts(np1 + 1);
      newPts[0] = m_controlPoints[0];
      newPts[np1] = m_controlPoints[n];

      if(!isRational())
      {
        for(int i = 1; i <= n; ++i)
        {
          const T alpha = static_cast<T>(i) / static_cast<T>(np1);
          newPts[i] = PointType(alpha * m_controlPoints[i - 1].array() +
                                (T(1) - alpha) * m_controlPoints[i].array());
        }

        m_controlPoints = newPts;
      }
      else
      {
        axom::Array<T> newWts(np1 + 1);
        newWts[0] = m_weights[0];
        newWts[np1] = m_weights[n];

        // Projective control points H_i = w_i * P_i
        axom::Array<PointType> H(n + 1);
        for(int i = 0; i <= n; ++i)
        {
          H[i] = PointType(m_weights[i] * m_controlPoints[i].array());
        }

        axom::Array<PointType> newH(np1 + 1);
        newH[0] = H[0];
        newH[np1] = H[n];

        for(int i = 1; i <= n; ++i)
        {
          const T alpha = static_cast<T>(i) / static_cast<T>(np1);
          newWts[i] = alpha * m_weights[i - 1] + (T(1) - alpha) * m_weights[i];
          newH[i] = PointType(alpha * H[i - 1].array() + (T(1) - alpha) * H[i].array());
          if(newWts[i] == T(0))
          {
            // Both source weights vanish, so this point does not affect the curve.
            newPts[i] = m_controlPoints[i];
          }
          else if((i == 1 && m_weights[0] == T(0)) || (i == n && m_weights[n] == T(0)))
          {
            newPts[i] = m_controlPoints[i == 1 ? 0 : n];
          }
          else
          {
            newPts[i] = PointType(newH[i].array() / newWts[i]);
          }
        }

        m_controlPoints = newPts;
        m_weights = newWts;
      }

      ord = np1;
    }
  }

  ///@}

  ///@{
  /// \name Functions to evaluate curve and its derivatives and normals

  /*!
   * \brief Evaluates a Bezier curve at a particular parameter value \a t
   *
   * \param [in] t parameter value at which to evaluate
   * \return p the value of the Bezier curve at t
   *
   * \note We typically evaluate the curve at \a t between 0 and 1
   */
  PointType evaluate(T t) const
  {
    using axom::utilities::lerp;

    SLIC_ASSERT(isValidBezier());

    // A valid curve always interpolates the endpoints
    if(t == T(0) || t == T(1))
    {
      return m_controlPoints[t == T(0) ? 0 : getOrder()];
    }

    PointType ptval;

    const int ord = getOrder();
    axom::Array<T> dCarray(ord + 1);

    // If not rational, we can do standard de Casteljau
    if(!isRational())
    {
      // Run de Casteljau algorithm on each dimension
      for(int i = 0; i < NDIMS; ++i)
      {
        for(int p = 0; p <= ord; ++p)
        {
          dCarray[p] = m_controlPoints[p][i];
        }

        for(int p = 1; p <= ord; ++p)
        {
          const int end = ord - p;
          for(int k = 0; k <= end; ++k)
          {
            dCarray[k] = lerp(dCarray[k], dCarray[k + 1], t);
          }
        }
        ptval[i] = dCarray[0];
      }

      return ptval;
    }
    // If rational, construct 4D homogeneous curve to evaluate
    else
    {
      // Store BezierCurve of projective weights, (wx, wy, wz)
      //  and BezierCurve of weights (w)
      BezierCurve<T, NDIMS> projective(ord);
      BezierCurve<T, 1> weights(ord);

      for(int p = 0; p <= ord; ++p)
      {
        weights[p][0] = m_weights[p];

        for(int i = 0; i < NDIMS; ++i)
        {
          projective[p][i] = m_controlPoints[p][i] * m_weights[p];
        }
      }

      Point<T, NDIMS> P = projective.evaluate(t);
      Point<T, 1> W = weights.evaluate(t);

      for(int i = 0; i < NDIMS; ++i)
      {
        ptval[i] = P[i] / W[0];
      }

      return ptval;
    }
  }

  /*!
   * \brief Computes the 0th and 1st derivative of a Bezier curve
   *
   * \param [in] t Parameter value at which to compute tangent 
   * \param [out] eval The value of the curve at \a t
   * \param [out] Dt The tangent vector of the curve at \a t
   */
  void evaluateFirstDerivative(T t, PointType& eval, VectorType& Dt) const
  {
    SLIC_ASSERT(isValidBezier());
    if(isZeroWeightEndpointAt(t))
    {
      removeZeroWeightEndpoints().evaluateFirstDerivative(t, eval, Dt);
      return;
    }

    using axom::utilities::lerp;
    VectorType val;

    const int ord = getOrder();
    std::vector<T> dCarray(ord + 1);

    // If the curve is nonrational, we can use standard de Casteljau
    if(!isRational())
    {
      // Run de Casteljau algorithm on each dimension
      for(int i = 0; i < NDIMS; ++i)
      {
        for(int p = 0; p <= ord; ++p)
        {
          dCarray[p] = m_controlPoints[p][i];
        }

        // stop one step early and take difference of last two values
        for(int p = 1; p <= ord - 1; ++p)
        {
          const int end = ord - p;
          for(int k = 0; k <= end; ++k)
          {
            dCarray[k] = lerp(dCarray[k], dCarray[k + 1], t);
          }
        }

        if(ord == 0)
        {
          eval[i] = dCarray[0];
          Dt[i] = 0.0;
        }
        else
        {
          eval[i] = (1 - t) * dCarray[0] + t * dCarray[1];
          Dt[i] = ord * (dCarray[1] - dCarray[0]);
        }
      }
    }
    // If rational, construct the 4D homogeneous surface,
    //  which requires all first derivatives
    else
    {
      // Store BezierCurves of projective weights (wx, wy, wz) and of weights (w)
      BezierCurve<T, NDIMS> projective(ord);
      BezierCurve<T, 1> weights(ord);

      for(int p = 0; p <= ord; ++p)
      {
        weights[p][0] = m_weights[p];

        for(int i = 0; i < NDIMS; ++i)
        {
          projective[p][i] = m_controlPoints[p][i] * m_weights[p];
        }
      }

      Point<T, NDIMS> P;
      Vector<T, NDIMS> P_t;

      Point<T, 1> W;
      Vector<T, 1> W_t;

      projective.evaluateFirstDerivative(t, P, P_t);
      weights.evaluateFirstDerivative(t, W, W_t);

      for(int i = 0; i < NDIMS; ++i)
      {
        eval[i] = P[i] / W[0];
        Dt[i] = (P_t[i] - eval[i] * W_t[0]) / W[0];
      }
    }
  }

  /*!
   * \brief Computes the tangent of a Bezier curve at a particular parameter value \a t
   *
   * \param [in] t parameter value at which to compute tangent 
   * \return p the tangent vector of the Bezier curve at t
   *
   * \note We typically find the tangent of the curve at \a t between 0 and 1
   */
  VectorType dt(T t) const
  {
    SLIC_ASSERT(isValidBezier());
    if(isZeroWeightEndpointAt(t))
    {
      return removeZeroWeightEndpoints().dt(t);
    }
    using axom::utilities::lerp;
    VectorType val;

    const int ord = getOrder();
    axom::Array<T> dCarray(ord + 1);

    // If the curve is nonrational, we can use standard de Casteljau
    if(!isRational())
    {
      // Run de Casteljau algorithm on each dimension
      for(int i = 0; i < NDIMS; ++i)
      {
        for(int p = 0; p <= ord; ++p)
        {
          dCarray[p] = m_controlPoints[p][i];
        }

        // stop one step early and take difference of last two values
        for(int p = 1; p <= ord - 1; ++p)
        {
          const int end = ord - p;
          for(int k = 0; k <= end; ++k)
          {
            dCarray[k] = lerp(dCarray[k], dCarray[k + 1], t);
          }
        }

        if(ord == 0)
        {
          val[i] = 0.0;
        }
        else
        {
          val[i] = ord * (dCarray[1] - dCarray[0]);
        }
      }

      return val;
    }
    // If rational, construct the 4D homogeneous surface,
    //  which requires all first derivatives
    else
    {
      // Store BezierCurves of projective weights (wx, wy, wz) and of weights (w)
      BezierCurve<T, NDIMS> projective(ord);
      BezierCurve<T, 1> weights(ord);

      for(int p = 0; p <= ord; ++p)
      {
        weights[p][0] = m_weights[p];

        for(int i = 0; i < NDIMS; ++i)
        {
          projective[p][i] = m_controlPoints[p][i] * m_weights[p];
        }
      }

      Point<T, NDIMS> P;
      Vector<T, NDIMS> P_t;

      Point<T, 1> W;
      Vector<T, 1> W_t;

      projective.evaluateFirstDerivative(t, P, P_t);
      weights.evaluateFirstDerivative(t, W, W_t);

      for(int i = 0; i < NDIMS; ++i)
      {
        val[i] = (W[0] * P_t[i] - P[i] * W_t[0]) / (W[0] * W[0]);
      }

      return val;
    }
  }

  /*!
   * \brief Computes the 0th, 1st, and 2nd derivatives of a Bezier curve
   *
   * \param [in] t Parameter value at which to compute tangent 
   * \param [out] eval The value of the curve at \a t
   * \param [out] Dt The tangent vector of the curve at \a t
   */
  void evaluateSecondDerivative(T t, PointType& eval, VectorType& Dt, VectorType& DtDt) const
  {
    SLIC_ASSERT(isValidBezier());
    if(isZeroWeightEndpointAt(t))
    {
      removeZeroWeightEndpoints().evaluateSecondDerivative(t, eval, Dt, DtDt);
      return;
    }
    using axom::utilities::lerp;
    VectorType val;

    const int ord = getOrder();
    std::vector<T> dCarray(ord + 1);

    // If the curve is nonrational, we can use standard de Casteljau
    if(!isRational())
    {
      // Run de Casteljau algorithm on each dimension
      for(int i = 0; i < NDIMS; ++i)
      {
        for(int p = 0; p <= ord; ++p)
        {
          dCarray[p] = m_controlPoints[p][i];
        }

        // stop one step early and take difference of last two values
        for(int p = 1; p <= ord - 2; ++p)
        {
          const int end = ord - p;
          for(int k = 0; k <= end; ++k)
          {
            dCarray[k] = lerp(dCarray[k], dCarray[k + 1], t);
          }
        }

        if(ord == 0)
        {
          eval[i] = dCarray[0];
          Dt[i] = 0.0;
          DtDt[i] = 0.0;
        }
        else if(ord == 1)
        {
          eval[i] = (1 - t) * dCarray[0] + t * dCarray[1];
          Dt[i] = ord * (dCarray[1] - dCarray[0]);
          DtDt[i] = 0.0;
        }
        else
        {
          eval[i] =
            (1 - t) * (1 - t) * dCarray[0] + 2 * (1 - t) * t * dCarray[1] + t * t * dCarray[2];
          Dt[i] = ord * ((1 - t) * (dCarray[1] - dCarray[0]) + t * (dCarray[2] - dCarray[1]));
          DtDt[i] = ord * (ord - 1) * (dCarray[2] - 2 * dCarray[1] + dCarray[0]);
        }
      }
    }
    // If rational, construct the 4D homogeneous surface,
    //  which requires all first derivatives
    else
    {
      // Store BezierCurves of projective weights (wx, wy, wz) and of weights (w)
      BezierCurve<T, NDIMS> projective(ord);
      BezierCurve<T, 1> weights(ord);

      for(int p = 0; p <= ord; ++p)
      {
        weights[p][0] = m_weights[p];

        for(int i = 0; i < NDIMS; ++i)
        {
          projective[p][i] = m_controlPoints[p][i] * m_weights[p];
        }
      }

      Point<T, NDIMS> P;
      Vector<T, NDIMS> P_t, P_tt;

      Point<T, 1> W;
      Vector<T, 1> W_t, W_tt;

      projective.evaluateSecondDerivative(t, P, P_t, P_tt);
      weights.evaluateSecondDerivative(t, W, W_t, W_tt);

      for(int i = 0; i < NDIMS; ++i)
      {
        eval[i] = P[i] / W[0];
        Dt[i] = (P_t[i] - eval[i] * W_t[0]) / W[0];
        DtDt[i] = (P_tt[i] - 2 * Dt[i] * W_t[0] - eval[i] * W_tt[0]) / W[0];
      }
    }
  }

  /*!
   * \brief Computes the second derivative of a Bezier curve at a particular parameter value \a t
   *
   * \param [in] t parameter value at which to compute tangent 
   * \return p the 2nd derivative vector of the Bezier curve at t
   *
   * \note We typically find the second derivative of the curve at \a t between 0 and 1
   */
  VectorType dtdt(T t) const
  {
    SLIC_ASSERT(isValidBezier());
    if(isZeroWeightEndpointAt(t))
    {
      return removeZeroWeightEndpoints().dtdt(t);
    }
    using axom::utilities::lerp;
    VectorType val;

    const int ord = getOrder();
    std::vector<T> dCarray(ord + 1);

    // If the curve is nonrational, we can use standard de Casteljau
    if(!isRational())
    {
      // Run de Casteljau algorithm on each dimension
      for(int i = 0; i < NDIMS; ++i)
      {
        for(int p = 0; p <= ord; ++p)
        {
          dCarray[p] = m_controlPoints[p][i];
        }

        // stop one step early and take difference of last two values
        for(int p = 1; p <= ord - 2; ++p)
        {
          const int end = ord - p;
          for(int k = 0; k <= end; ++k)
          {
            dCarray[k] = lerp(dCarray[k], dCarray[k + 1], t);
          }
        }

        if(ord <= 1)
        {
          val[i] = 0.0;
        }
        else
        {
          val[i] = ord * (ord - 1) * (dCarray[2] - 2 * dCarray[1] + dCarray[0]);
        }
      }

      return val;
    }
    // If rational, construct the 4D homogeneous surface,
    //  which requires all first derivatives
    else
    {
      // Store BezierCurves of projective weights (wx, wy, wz) and of weights (w)
      BezierCurve<T, NDIMS> projective(ord);
      BezierCurve<T, 1> weights(ord);

      for(int p = 0; p <= ord; ++p)
      {
        weights[p][0] = m_weights[p];

        for(int i = 0; i < NDIMS; ++i)
        {
          projective[p][i] = m_controlPoints[p][i] * m_weights[p];
        }
      }

      Point<T, NDIMS> P;
      Vector<T, NDIMS> P_t, P_tt;

      Point<T, 1> W;
      Vector<T, 1> W_t, W_tt;

      projective.evaluateSecondDerivative(t, P, P_t, P_tt);
      weights.evaluateSecondDerivative(t, W, W_t, W_tt);

      for(int i = 0; i < NDIMS; ++i)
      {
        val[i] = W[0] * W[0] * P_tt[i] - 2 * (W[0] * P_t[i] - P[i] * W_t[0]) * W_t[0] -
          P[i] * W[0] * W_tt[0];
        val[i] /= (W[0] * W[0] * W[0]);
      }

      return val;
    }
  }

  /*!
   * \brief Computes the 0th, 1st, 2nd, and 3rd derivatives of a Bezier curve
   *
   * \param [in] t Parameter value at which to compute derivatives
   * \param [out] eval The value of the curve at \a t
   * \param [out] Dt The first derivative at \a t
   * \param [out] DtDt The second derivative at \a t
   * \param [out] DtDtDt The third derivative at \a t
   */
  void evaluateThirdDerivative(T t,
                               PointType& eval,
                               VectorType& Dt,
                               VectorType& DtDt,
                               VectorType& DtDtDt) const
  {
    SLIC_ASSERT(isValidBezier());
    if(isZeroWeightEndpointAt(t))
    {
      removeZeroWeightEndpoints().evaluateThirdDerivative(t, eval, Dt, DtDt, DtDtDt);
      return;
    }

    using axom::utilities::lerp;

    const int ord = getOrder();
    std::vector<T> dCarray(ord + 1);

    if(!isRational())
    {
      for(int i = 0; i < NDIMS; ++i)
      {
        for(int p = 0; p <= ord; ++p)
        {
          dCarray[p] = m_controlPoints[p][i];
        }

        for(int p = 1; p <= ord - 3; ++p)
        {
          const int end = ord - p;
          for(int k = 0; k <= end; ++k)
          {
            dCarray[k] = lerp(dCarray[k], dCarray[k + 1], t);
          }
        }

        if(ord == 0)
        {
          eval[i] = dCarray[0];
          Dt[i] = 0.0;
          DtDt[i] = 0.0;
          DtDtDt[i] = 0.0;
        }
        else if(ord == 1)
        {
          eval[i] = (1 - t) * dCarray[0] + t * dCarray[1];
          Dt[i] = ord * (dCarray[1] - dCarray[0]);
          DtDt[i] = 0.0;
          DtDtDt[i] = 0.0;
        }
        else if(ord == 2)
        {
          eval[i] =
            (1 - t) * (1 - t) * dCarray[0] + 2 * (1 - t) * t * dCarray[1] + t * t * dCarray[2];
          Dt[i] = ord * ((1 - t) * (dCarray[1] - dCarray[0]) + t * (dCarray[2] - dCarray[1]));
          DtDt[i] = ord * (ord - 1) * (dCarray[2] - 2 * dCarray[1] + dCarray[0]);
          DtDtDt[i] = 0.0;
        }
        else
        {
          const T omt = 1 - t;
          eval[i] = omt * omt * omt * dCarray[0] + 3 * omt * omt * t * dCarray[1] +
            3 * omt * t * t * dCarray[2] + t * t * t * dCarray[3];
          Dt[i] = ord *
            (omt * omt * (dCarray[1] - dCarray[0]) + 2 * omt * t * (dCarray[2] - dCarray[1]) +
             t * t * (dCarray[3] - dCarray[2]));
          DtDt[i] = ord * (ord - 1) *
            (omt * (dCarray[2] - 2 * dCarray[1] + dCarray[0]) +
             t * (dCarray[3] - 2 * dCarray[2] + dCarray[1]));
          DtDtDt[i] = ord * (ord - 1) * (ord - 2) *
            (dCarray[3] - 3 * dCarray[2] + 3 * dCarray[1] - dCarray[0]);
        }
      }
    }
    else
    {
      BezierCurve<T, NDIMS> projective(ord);
      BezierCurve<T, 1> weights(ord);

      for(int p = 0; p <= ord; ++p)
      {
        weights[p][0] = m_weights[p];

        for(int i = 0; i < NDIMS; ++i)
        {
          projective[p][i] = m_controlPoints[p][i] * m_weights[p];
        }
      }

      Point<T, NDIMS> P;
      Vector<T, NDIMS> P_t, P_tt, P_ttt;

      Point<T, 1> W;
      Vector<T, 1> W_t, W_tt, W_ttt;

      projective.evaluateThirdDerivative(t, P, P_t, P_tt, P_ttt);
      weights.evaluateThirdDerivative(t, W, W_t, W_tt, W_ttt);

      for(int i = 0; i < NDIMS; ++i)
      {
        eval[i] = P[i] / W[0];
        Dt[i] = (P_t[i] - eval[i] * W_t[0]) / W[0];
        DtDt[i] = (P_tt[i] - 2 * Dt[i] * W_t[0] - eval[i] * W_tt[0]) / W[0];
        DtDtDt[i] =
          (P_ttt[i] - 3 * DtDt[i] * W_t[0] - 3 * Dt[i] * W_tt[0] - eval[i] * W_ttt[0]) / W[0];
      }
    }
  }

  /*!
   * \brief Computes the third derivative of a Bezier curve at parameter value \a t
   *
   * \param [in] t Parameter value at which to compute the third derivative
   * \return The third derivative vector of the Bezier curve at \a t
   */
  VectorType d3td3(T t) const
  {
    PointType eval;
    VectorType Dt, DtDt, DtDtDt;
    evaluateThirdDerivative(t, eval, Dt, DtDt, DtDtDt);
    return DtDtDt;
  }

  /*!
   * \brief Evaluates the curvature at parameter \a t
   *
   * \param [in] t The parameter value
   *
   * \return The curvature value at \a t
   */
  double curvature(T t) const
  {
    PointType eval;
    VectorType Dt, DtDt;
    evaluateSecondDerivative(t, eval, Dt, DtDt);
    return axom::primal::curvature(Dt, DtDt);
  }

  /*!
   * \brief Evaluates the first curvature derivative at parameter \a t
   *
   * \param [in] t The parameter value
   *
   * \return The first curvature derivative with respect to the curve parameter
   */
  double curvatureDerivative(T t) const
  {
    PointType eval;
    VectorType Dt, DtDt, DtDtDt;
    evaluateThirdDerivative(t, eval, Dt, DtDt, DtDtDt);
    return axom::primal::curvatureDerivative(Dt, DtDt, DtDtDt);
  }

  ///@}

  ///@{
  /// \name Functions dealing with curve subdivision

  /*!
   * \brief Splits a Bezier curve into two Bezier curves at a given parameter value
   *
   * \param [in] t parameter value between 0 and 1 at which to evaluate
   * \param [out] c1 First output Bezier curve
   * \param [out] c2 Second output Bezier curve
   *
   * \pre Parameter \a t must be between 0 and 1
   *
   * \note For curves with zero-weight endpoints, splitting at an endpoint
   * returns the original curve and a constant curve.
   */
  void split(T t, BezierCurve& c1, BezierCurve& c2) const
  {
    int ord = getOrder();
    SLIC_ASSERT(ord >= 0);
    SLIC_ASSERT(isValidBezier());

    if((t == T(0) && isZeroWeightEndpoint(0)) || (t == T(1) && isZeroWeightEndpoint(ord)))
    {
      // A split at a zero-weight endpoint gives a constant curve on one side.
      BezierCurve constant(ord);
      const PointType& point = m_controlPoints[t == T(0) ? 0 : ord];
      for(int i = 0; i <= ord; ++i)
      {
        constant[i] = point;
      }
      if(t == T(0))
      {
        c1 = constant;
        c2 = *this;
      }
      else
      {
        c1 = *this;
        c2 = constant;
      }
      return;
    }

    // Note: the second curve's control points are computed inline
    //       as we find the first curve's control points
    c2 = *this;

    c1.setOrder(ord);
    c1[0] = m_controlPoints[0];

    if(isRational())
    {
      c1.makeRational();
      c1.setWeight(0, c2.getWeight(0));

      // After each iteration, save the first control point and weight into c1
      for(int p = 1; p <= ord; ++p)
      {
        const int end = ord - p;
        for(int k = 0; k <= end; ++k)
        {
          // Do linear interpolation on weights
          const T temp_weight = axom::utilities::lerp(c2.getWeight(k), c2.getWeight(k + 1), t);

          for(int i = 0; i < NDIMS; ++i)
          {
            // Do weighted interpolation on nodes
            if(temp_weight > T(0))
            {
              c2[k][i] = axom::utilities::lerp(c2.getWeight(k) * c2[k][i],
                                               c2.getWeight(k + 1) * c2[k + 1][i],
                                               t) /
                temp_weight;
            }
          }

          c2.setWeight(k, temp_weight);
        }
        c1[p] = c2[0];
        c1.setWeight(p, c2.getWeight(0));
      }
    }
    else  // Code can be simpler if not rational Bezier curves
    {
      // Run de Casteljau algorithm
      // After each iteration, save the first control point into c1
      for(int p = 1; p <= ord; ++p)
      {
        const int end = ord - p;
        for(int k = 0; k <= end; ++k)
        {
          c2[k] = PointType::lerp(c2[k], c2[k + 1], t);
        }
        c1[p] = c2[0];
      }
    }

    // Encofce continuity for rational curves with zero-weight endpoints
    //  by setting neighbor equal to the endpoint.
    // They should be the same mathematically, but we make them
    //  numerically equal too.
    if(isRational() && ord >= 1)
    {
      if(c1.getWeight(0) == T(0))
      {
        c1[1] = c1[0];
      }

      if(c2.getWeight(ord) == T(0))
      {
        c2[ord - 1] = c2[ord];
      }
    }

    return;
  }

  ///@}

  /*!
   * \brief Simple formatted print of a Bezier Curve instance
   *
   * \param os The output stream to write to
   * \return A reference to the modified ostream
   */
  std::ostream& print(std::ostream& os) const
  {
    const int ord = getOrder();

    os << "{ order " << ord << " Bezier Curve ";
    for(int p = 0; p <= ord; ++p)
    {
      os << m_controlPoints[p] << (p < ord ? "," : "");
    }

    if(isRational())
    {
      os << ", weights [";
      for(int p = 0; p <= ord; ++p)
      {
        os << m_weights[p] << (p < ord ? ", " : "]");
      }
    }
    os << "}";

    return os;
  }

  /// Checks equality of two Bezier Curve
  friend inline bool operator==(const BezierCurve<T, NDIMS>& lhs, const BezierCurve<T, NDIMS>& rhs)
  {
    return (lhs.m_controlPoints == rhs.m_controlPoints) && (lhs.m_weights == rhs.m_weights);
  }

  friend inline bool operator!=(const BezierCurve<T, NDIMS>& lhs, const BezierCurve<T, NDIMS>& rhs)
  {
    return !(lhs == rhs);
  }

  /// Checks nonnegative weights and the zero-endpoint continuity invariant.
  bool isValidBezier() const
  {
    // A non-rational curve is vacuously valid
    if(!isRational())
    {
      return true;
    }

    const int ord = getOrder();
    // The array of weights must match the order
    if(m_weights.size() != ord + 1)
    {
      return false;
    }

    for(int i = 0; i <= ord; ++i)
    {
      // Every weight must be nonnegative
      if(m_weights[i] < T(0))
      {
        return false;
      }

      // A zero weight is valid only if...
      if(m_weights[i] == T(0))
      {
        // ...it is at an interior control point
        if(i != 0 && i != ord)
        {
          continue;
        }

        // ...the order is at least 1
        if(ord < 1)
        {
          return false;
        }

        // ...the control point at this corner is equal to its neighbor
        const int neighbor = i == 0 ? 1 : ord - 1;
        if(m_weights[neighbor] <= T(0) || m_controlPoints[i] != m_controlPoints[neighbor])
        {
          return false;
        }
      }
    }
    return true;
  }

private:
  bool isZeroWeightEndpointAt(T t) const
  {
    return (t == T(0) && isZeroWeightEndpoint(0)) || (t == T(1) && isZeroWeightEndpoint(getOrder()));
  }

  CoordsVec m_controlPoints;
  WeightsVec m_weights;
};

//------------------------------------------------------------------------------
/// Free functions related to BezierCurve
//------------------------------------------------------------------------------
template <typename T, int NDIMS>
std::ostream& operator<<(std::ostream& os, const BezierCurve<T, NDIMS>& bCurve)
{
  bCurve.print(os);
  return os;
}

}  // namespace primal
}  // namespace axom

/// Overload to format a primal::BezierCurve using fmt
template <typename T, int NDIMS>
struct axom::fmt::formatter<axom::primal::BezierCurve<T, NDIMS>> : ostream_formatter
{ };
