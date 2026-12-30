// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/*!
 * \file NURBSCurve.hpp
 *
 * \brief A NURBS curve primitive
 */

#include "axom/core.hpp"
#include "axom/slic.hpp"

#include "axom/primal/geometry/KnotVector.hpp"
#include "axom/primal/geometry/BezierCurve.hpp"
#include "axom/primal/geometry/Point.hpp"
#include "axom/primal/geometry/Vector.hpp"
#include "axom/primal/geometry/Segment.hpp"
#include "axom/primal/geometry/BoundingBox.hpp"
#include "axom/primal/geometry/OrientedBoundingBox.hpp"

#include "axom/primal/operators/curvature.hpp"
#include "axom/primal/operators/squared_distance.hpp"
#include "axom/primal/operators/is_convex.hpp"

#include <vector>
#include <ostream>
#include <math.h>

#include "axom/fmt.hpp"

namespace axom::primal
{
// Forward declare the templated classes and operator functions
template <typename T, int NDIMS>
class NURBSCurve;

/*! \brief Overloaded output operator for NURBS Curves*/
template <typename T, int NDIMS>
std::ostream& operator<<(std::ostream& os, const NURBSCurve<T, NDIMS>& bCurve);

/*!
 * \class NURBSCurve
 *
 * \brief Represents a NURBS curve defined by an array of control points, weights and knots
 * \tparam T the coordinate type, e.g., double, float, etc.
 * \tparam NDIMS the number of dimensions
 *
 * A curve of degree p with n+1 control points has n+p+2 knots and optionally n+1 weights.
 * The knot vector is clamped at both ends. Curves of positive degree are continuous.
 *
 * A degree-zero curve is a piecewise constant collection of points, with one control point per knot span.
 * A curve with jumps cannot serve as a continuous boundary edge.
 *
 * Polynomial (Nonrational) NURBS curves are identified by an empty weights array.
 */
template <typename T, int NDIMS>
class NURBSCurve
{
public:
  using NumericType = T;
  using PointType = Point<T, NDIMS>;
  using VectorType = Vector<T, NDIMS>;
  using SegmentType = Segment<T, NDIMS>;
  using WeightsVec = axom::Array<T>;
  using CoordsVec = axom::Array<PointType>;
  using KnotVectorType = KnotVector<T>;
  using BoundingBoxType = BoundingBox<T, NDIMS>;
  using OrientedBoundingBoxType = OrientedBoundingBox<T, NDIMS>;

  static_assert((NDIMS == 1) || (NDIMS == 2) || (NDIMS == 3),
                "A NURBS Curve object may be defined in 1-, 2-, or 3-D");

  static_assert(std::is_arithmetic<T>::value,
                "A NURBS Curve must be defined using an arithmetic type");

public:
  ///@{
  /**
   * \name Constructors for NURBSCurve
   * 
   * The constructors allow for flexible initialization of NURBSCurve objects from:
   * - 1D arrays of control points, weights and knots.
   *   The control points and weight can be provided as C-style arrays with sizes, axom Arrays and axom ArrayViews.
   *   The knots can be provided as C-style arrays with sizes, axom Arrays and KnotVector instances
   * - Specified number of points and degree
   * - Rational or polynomial (nonrational) curves, depending on the presence of weights.
   * 
   * All require:
   * - Degree >= -1. Degree -1 creates an empty/invalid curve.
   * - For valid curves, npts must be greater than the degree 
   * - The weights array is optional. The curve is polynomial (non-rational) if weights are not provided
   * - When weights are provided, their size must match the number of control points
   * - For valid curves, the knot vector must satisfy KnotVector::isValid().
   */

  /*!
   * \brief Constructor for a simple NURBS curve that reserves space for
   *  the minimum (sensible) number of points for the given degree
   *
   * \param [in] degree the degree of the resulting curve
   * 
   * \note A valid curve constructed this way has one knot span.
   * \pre degree is greater than or equal to -1
   * \note A degree of -1 creates an empty curve for which isValidNURBS() returns false.
   */
  explicit NURBSCurve(int degree = -1) : NURBSCurve(degree + 1, degree) { }

  /*!
   * \brief Constructor for a NURBS curve with given number of control points and degree
    *
    * \param [in] npts the number of control points
    * \param [in] degree the degree of the curve
    * 
    * \note The knot vector is uniform. At degree zero each span is constant.
    * \note This constructor reserves space for the control points, but does not set them
    * 
    * \pre npts > degree, degree >= -1
    */
  NURBSCurve(axom::IndexType npts, int degree) : m_knotvec(KnotVectorType(npts, degree))
  {
    SLIC_ASSERT(npts > degree);
    SLIC_ASSERT(degree >= -1);

    if(degree == -1)
    {
      SLIC_ASSERT(npts == 0);
      m_controlPoints.resize(0);
    }
    else
    {
      m_controlPoints.resize(npts);
      SLIC_ASSERT(isValidNURBS());
    }
  }

  /*!
   * \brief Constructor for a NURBS Curve with ArrayViews of control points and weights and a KnotVector
   *
   * \param [in] pts ArrayView of control points
   * \param [in] weights ArrayView of weights
   * \param [in] knotVector The knot vector object
   *
   * For clamped and continuous curves, the control points and knot vector uniquely determine the degree
   *
   * \pre The number of control points must be greater than the knot vector degree
   * \pre If the knotVector degree is -1, pts must be empty
   * \pre If the knotVector degree is higher, we assume knotVector.isValid()
   * \pre weights can either be empty (yielding a non-rational spline) or its size must match that of pts
   */
  NURBSCurve(axom::ArrayView<const PointType> pts,
             axom::ArrayView<const T> weights,
             const KnotVectorType& knotVector)
    : m_knotvec(knotVector)
  {
    SLIC_ASSERT(m_knotvec.getDegree() >= -1);

    if(m_knotvec.getDegree() == -1)
    {
      SLIC_ASSERT(pts.empty());
      SLIC_ASSERT(weights.empty());
    }
    else
    {
      SLIC_ASSERT(m_knotvec.isValid());
      SLIC_ASSERT(!pts.empty() && pts.data() != nullptr);
      SLIC_ASSERT(pts.size() > m_knotvec.getDegree());
      m_controlPoints = pts;

      if(weights.empty())
      {
        makeNonrational();
      }
      else
      {
        SLIC_ASSERT(weights.size() == pts.size());
        SLIC_ASSERT(weights.data() != nullptr);
        m_weights = weights;
      }
    }
    SLIC_ASSERT(isValidNURBS());
  }

  /*!
   * \brief Constructs a NURBSCurve from arrays of control points, weights and knots
   *
   * \param[in] pts        ArrayView of control points
   * \param[in] weights    ArrayView of weights
   * \param[in] knotVector Knot vector defining the parameterization of the curve.
   */
  NURBSCurve(axom::ArrayView<PointType> pts,
             axom::ArrayView<T> weights,
             const KnotVectorType& knotVector)
    : NURBSCurve(axom::ArrayView<const PointType>(pts.data(), pts.size()),
                 axom::ArrayView<const T>(weights.data(), weights.size()),
                 knotVector)
  { }

  /*!
   * \brief Constructor for a NURBS curve from a Bezier curve
   *
   * \param [in] bezierCurve the Bezier curve to convert to a NURBS curve 
   */
  explicit NURBSCurve(const BezierCurve<T, NDIMS>& bezierCurve)
    : NURBSCurve(bezierCurve.getControlPoints(),
                 bezierCurve.getWeights(),
                 KnotVectorType(bezierCurve.getOrder() + 1, bezierCurve.getOrder()))
  { }

  /*!
   * \brief Constructor for a NURBS Curve with control points and degree
   *
   * \param [in] pts the control points of the curve
   * \param [in] npts the number of control points
   * \param [in] degree the degree of the curve
   * 
   * \pre Requires valid pointers, npts > degree, degree >= 0
   */
  NURBSCurve(const PointType* pts, axom::IndexType npts, int degree)
    : NURBSCurve(axom::ArrayView<const PointType>(pts, npts),
                 axom::ArrayView<const double>(nullptr, 0),
                 KnotVectorType(npts, degree))
  { }

  /*!
   * \brief Constructor for a NURBS Curve with control points, weights, and degree
   *
   * \param [in] pts the control points of the curve
   * \param [in] weights the weights of the control points
   * \param [in] npts the number of control points and weights
   * \param [in] degree the degree of the curve
   * 
   * \pre Requires valid pointers, npts > degree, npts == nwts, and degree >= 0
   */
  NURBSCurve(const PointType* pts, const T* weights, axom::IndexType npts, int degree)
    : NURBSCurve(axom::ArrayView<const PointType>(pts, npts),
                 axom::ArrayView<const T>(weights, npts),
                 KnotVectorType(npts, degree))
  { }

  /*!
   * \brief Constructor for a NURBS Curve with control points and knots
   *
   * \param [in] pts the control points of the curve
   * \param [in] npts the number of control points and weights
   * \param [in] knots the weights of the control points
   * \param [in] nkts the length of the knot vector
   * 
   * \pre Requires valid pointers, a valid knot vector and npts > degree
   */
  NURBSCurve(const PointType* pts, axom::IndexType npts, const T* knots, int nkts)
    : NURBSCurve(axom::ArrayView<const PointType>(pts, npts),
                 axom::ArrayView<const T>(nullptr, 0),
                 KnotVectorType(knots, nkts, static_cast<int>(nkts - npts - 1)))
  { }

  /*!
   * \brief Constructor for a NURBS Curve with control points, weights, and knots
   *
   * \param [in] pts the control points of the curve
   * \param [in] weights the weights of the control points
   * \param [in] npts the number of control points and weights
   * \param [in] knots the weights of the control points
   * \param [in] nkts the length of the knot vector
   * 
   * \pre Requires valid pointers, a valid knot vector, npts > degree, npts == nwts, wts > 0
   */
  NURBSCurve(const PointType* pts, const T* weights, axom::IndexType npts, const T* knots, int nkts)
    : NURBSCurve(axom::ArrayView<const PointType>(pts, npts),
                 axom::ArrayView<const T>(weights, npts),
                 KnotVectorType(knots, nkts, static_cast<int>(nkts - npts - 1)))
  { }

  /*!
   * \brief Constructor for a NURBS Curve of the specified degree from an array of control points
   *
   * \param [in] pts the control points of the curve
   * \param [in] degree the degree of the curve
   * 
   * \pre Requires npts > degree and degree >= 0
   */
  NURBSCurve(const axom::Array<PointType>& pts, int degree)
    : NURBSCurve(pts.view(), axom::ArrayView<const T>(nullptr, 0), KnotVectorType(pts.size(), degree))
  { }

  /*!
   * \brief Constructor for a NURBS Curve of the specified degree from an array of control points and weights
   *
   * \param [in] pts the control points of the curve
   * \param [in] weights the weights of the control points
   * \param [in] degree the degree of the curve
   *
   * \pre Requires npts > degree, degree >= 0, and pts.size() == weights.size()
   */
  NURBSCurve(const axom::Array<PointType>& pts, const axom::Array<T>& weights, int degree)
    : NURBSCurve(pts.view(), weights.view(), KnotVectorType(pts.size(), degree))
  { }

  /*!
   * \brief Constructor for a NURBS Curve with axom arrays of nodes and knots
   *
   * \param [in] pts the control points of the curve
   * \param [in] knots the knot vector of the curve
   *
   * \pre Requires a valid knot vector and npts > degree
   */
  NURBSCurve(const axom::Array<PointType>& pts, const axom::Array<T>& knots)
    : NURBSCurve(pts.view(),
                 axom::ArrayView<const T>(nullptr, 0),
                 KnotVectorType(knots, static_cast<int>(knots.size() - pts.size() - 1)))
  { }

  /*!
   * \brief Constructor for a NURBS Curve with axom arrays of nodes, weights, and knots
   *
   * \param [in] pts the control points of the curve
   * \param [in] weights the weights of the control points
   * \param [in] knots the knot vector of the curve
   *
   * \pre Requires a valid knot vector, npts > degree, npts == nwts, wts > 0
   */
  NURBSCurve(const axom::Array<PointType>& pts,
             const axom::Array<T>& weights,
             const axom::Array<T>& knots)
    : NURBSCurve(pts.view(),
                 weights.view(),
                 KnotVectorType(knots, static_cast<int>(knots.size() - pts.size() - 1)))
  { }

  /*!
   * \brief Constructor from axom array of nodes and KnotVector object
   *
   * \param [in] pts the control points of the curve
   * \param [in] knotVector A KnotVector object
   * 
   * \pre Requires a valid knot vector and npts > degree
   */
  NURBSCurve(const axom::Array<PointType>& pts, const KnotVectorType& knotVector)
    : NURBSCurve(pts.view(), axom::ArrayView<const T>(nullptr, 0), knotVector)
  { }

  /*!
   * \brief Constructor from axom array of nodes, weights, and KnotVector object
   *
   * \param [in] pts the control points of the curve
   * \param [in] weights the weights of the control points
   * \param [in] knotVector A KnotVector object
   * 
   * \pre Requires a valid knot vector, npts > degree, npts == nwts, wts > 0
   */
  NURBSCurve(const axom::Array<PointType>& pts,
             const axom::Array<T>& weights,
             const KnotVectorType& knotVector)
    : NURBSCurve(pts.view(), weights.view(), knotVector)
  { }

  /*!
   * \brief Construct a multi-span, rational, degree 2 NURBS curve from the angles of a circular arc
   *
   * \param [in] theta_0 The starting angle of the arc in radians
   * \param [in] theta_1 The ending angle of the arc in radians
   * \param [in] u, v The center of the 2D circle
   * \param [in] radius The radius of the circle
   * 
   * \note The curve's knots will span [0, 1], but the parameterization is not
   *  uniform with respect to the arc length
   * 
   * \note The arc is assumed to be counter-clockwise, unless \p theta_1 < \p theta_0,
   *   in which case the arc is clockwise.
   *        
   * \pre The curve is 2D and the angles differ by at most 2 pi radians.
   * \return The circular arc, or an empty curve if the angles are equal.
   */
  static NURBSCurve make_circular_arc_nurbs(T theta_0, T theta_1, T u, T v, T radius)
  {
    SLIC_ASSERT(NDIMS == 2);

    bool is_cw = false;
    if(theta_0 == theta_1)
    {
      // Return an invalid NURBS curve
      return NURBSCurve();
    }

    if(theta_1 < theta_0)
    {
      is_cw = true;
      std::swap(theta_0, theta_1);
    }

    SLIC_ASSERT(static_cast<T>(theta_1 - theta_0) <= static_cast<T>(2.0 * M_PI));

    const T pi23 = static_cast<T>(2.0 * M_PI / 3.0);
    const int n_segments = static_cast<int>(std::ceil((theta_1 - theta_0) / pi23));

    NURBSCurve arc_curve(1 + 2 * n_segments, 2);
    arc_curve.makeRational();

    // Define the first control point
    arc_curve[0] = PointType({static_cast<T>(std::cos(theta_0)), static_cast<T>(std::sin(theta_0))});
    arc_curve.setWeight(0, T {1});

    // Need to split up the curve if it spans more than 120 degrees, possibly twice
    for(int idx = 0; idx < n_segments; ++idx)
    {
      const T theta_start = theta_0 + pi23 * static_cast<T>(idx);
      const T theta_end = axom::utilities::min(theta_start + pi23, theta_1);

      arc_curve[1 + 2 * idx + 1] =
        PointType({static_cast<T>(std::cos(theta_end)), static_cast<T>(std::sin(theta_end))});

      const T weight_num = static_cast<T>(std::sin(theta_end - theta_start));
      const T weight_denom = T {2.0} * static_cast<T>(std::sin((theta_end - theta_start) / T {2.0}));
      arc_curve.setWeight(1 + 2 * idx + 0, weight_num / weight_denom);
      arc_curve.setWeight(1 + 2 * idx + 1, T {1});

      arc_curve[1 + 2 * idx + 0] =
        PointType({(arc_curve[1 + 2 * idx + 1][1] - arc_curve[1 + 2 * idx - 1][1]) / weight_num,
                   (arc_curve[1 + 2 * idx - 1][0] - arc_curve[1 + 2 * idx + 1][0]) / weight_num});
    }

    // Scale all the control points to the right radius and center
    for(int i = 0; i < 1 + 2 * n_segments; ++i)
    {
      arc_curve[i][0] = u + radius * arc_curve[i][0];
      arc_curve[i][1] = v + radius * arc_curve[i][1];
    }

    for(int i = 0; i < n_segments - 1; ++i)
    {
      arc_curve.setKnot(3 + 2 * i + 0, static_cast<T>(i + 1) / static_cast<T>(n_segments));
      arc_curve.setKnot(3 + 2 * i + 1, static_cast<T>(i + 1) / static_cast<T>(n_segments));
    }

    if(is_cw)
    {
      arc_curve.reverseOrientation();
    }

    return arc_curve;
  }

  /*!
   * \brief Construct a NURBS curve from the endpoints of a line segment
   *
   * \param [in] start The starting point of the arc
   * \param [in] end The ending point of the arc
   *  
   * \pre Requires a 2D NURBS curve
   */
  static NURBSCurve make_linear_segment_nurbs(const PointType& start, const PointType& end)
  {
    SLIC_ASSERT(NDIMS == 2);

    NURBSCurve line(2, 1);

    line[0] = start;
    line[1] = end;

    return line;
  }

  ///@}

  ///@{
  /// \name Query/modify curve properties (degree, rationality, ...)

  /*!
   * \brief Reset the degree and resize arrays of points (and weights)
   *
   * \param [in] npts The target number of control points
   * \param [in] degree The target degree
   * 
   * \warning This method will replace existing knot vector with a uniform one.
   */
  void setParameters(axom::IndexType npts, int degree)
  {
    SLIC_ASSERT(npts > degree);
    SLIC_ASSERT(degree >= 0);

    m_controlPoints.resize(npts);

    if(isRational())
    {
      m_weights.resize(npts);
    }

    m_knotvec.makeUniform(npts, degree);
  }

  /*!
   * \brief Reset the knot vector
   *
   * \param [in] degree The target degree
   * 
   * \warning This method does NOT change the existing control points, 
   *  i.e. does not perform degree elevation/reduction. 
   *  Will replace existing knot vector with a uniform one.
   *  
   * \pre Requires target degree < npts and degree >= 0
   */
  void setDegree(int degree)
  {
    SLIC_ASSERT(0 <= degree && degree < getNumControlPoints());

    m_knotvec.makeUniform(getNumControlPoints(), degree);
  }

  /// \brief Returns the degree of the NURBS Curve
  int getDegree() const { return static_cast<int>(m_knotvec.getDegree()); }

  /// \brief Returns the order of the NURBS Curve
  int getOrder() const { return static_cast<int>(m_knotvec.getDegree() + 1); }

  /// \brief Returns the number of control points in the NURBS Curve
  axom::IndexType getNumControlPoints() const { return m_controlPoints.size(); }

  /*!
   * \brief Resize the control point array and, for rational curves, the weight array.
   *
   * \param [in] npts The target number of control points
   * 
   * \pre \a npts exceeds the curve degree.
   * \warning This replaces the knot vector with a uniform one on [0, 1].
   *          The caller must initialize any new control points and weights.
   */
  void setNumControlPoints(axom::IndexType npts)
  {
    const int deg = m_knotvec.getDegree();
    SLIC_ASSERT(npts > deg);

    m_controlPoints.resize(npts);
    if(isRational())
    {
      m_weights.resize(npts);
    }

    m_knotvec.makeUniform(npts, deg);
  }

  /// \brief Clears the list of control points, make nonrational
  void clear()
  {
    m_controlPoints.clear();
    m_knotvec.clear();
    makeNonrational();
  }

  /// \brief Use array size as flag for rationality
  bool isRational() const { return !m_weights.empty(); }

  /// \brief Make trivially rational. If already rational, do nothing
  void makeRational()
  {
    if(!isRational())
    {
      m_weights.resize(m_controlPoints.size());
      m_weights.fill(1.0);
    }
  }

  /// \brief Make nonrational. If already rational, do nothing
  void makeNonrational() { m_weights.resize(0); }

  /// \brief Function to check if the NURBS curve is valid
  bool isValidNURBS() const
  {
    // Check monotonicity, open-ness, continuity
    if(!m_knotvec.isValid())
    {
      return false;
    }

    // Number of knots must match the number of control points
    int p = m_knotvec.getDegree();
    if(m_knotvec.getNumKnots() != m_controlPoints.size() + p + 1)
    {
      return false;
    }

    if(isRational())
    {
      if(m_weights.size() != m_controlPoints.size())
      {
        // Weights must match the number of control points
        return false;
      }

      for(int i = 0; i < m_weights.size(); ++i)
      {
        if(m_weights[i] <= 0)
        {
          // Weights must be positive
          return false;
        }
      }
    }

    return true;
  }

  ///@}

  ///@{
  /// \name Query/modify curve's geometry (control points, weights, bounding box, ...)

  /*!
   * \brief Retrieve the control point at index \a idx
   *
   * \param [in] idx The index of the control point
   * 
   * \return A reference to the control point at index \a idx
   */
  PointType& operator[](axom::IndexType idx) { return m_controlPoints[idx]; }

  /*!
   * \brief Retrieve the control point at index \a idx
   *
   * \param [in] idx The index of the control point
   * 
   * \return A const reference to the control point at index \a idx
   */
  const PointType& operator[](axom::IndexType idx) const { return m_controlPoints[idx]; }

  const PointType& getInitPoint() const { return m_controlPoints[0]; }
  const PointType& getEndPoint() const { return m_controlPoints[m_controlPoints.size() - 1]; }

  /// \brief Returns a reference to the NURBS curve's control points
  CoordsVec& getControlPoints() { return m_controlPoints; }

  /// \brief Returns a const reference to the NURBS curve's control points
  const CoordsVec& getControlPoints() const { return m_controlPoints; }

  /*!
   * \brief Get a specific weight
   *
   * \param [in] idx The index of the weight
   * \pre Requires that the curve be rational
   * 
   * \return The weight at index \a idx
   */
  const T& getWeight(axom::IndexType idx) const
  {
    SLIC_ASSERT(isRational());
    return m_weights[idx];
  }

  /*!
   * \brief Set the weight at a specific index
   *
   * \param [in] idx The index of the weight
   * \param [in] weight The updated value of the weight
   * 
   * \pre Requires that the curve be rational, and the weight be rational
   */
  void setWeight(axom::IndexType idx, T weight)
  {
    SLIC_ASSERT(isRational());
    SLIC_ASSERT(weight > 0);

    m_weights[idx] = weight;
  }

  /// \brief Returns a reference to the NURBS curve's weights
  WeightsVec& getWeights() { return m_weights; }

  /// \brief Returns a const reference to the NURBS curve's weights
  const WeightsVec& getWeights() const { return m_weights; }

  /// \brief Returns an axis-aligned bounding box containing the NURBS curve
  BoundingBoxType boundingBox() const
  {
    return BoundingBoxType(m_controlPoints.data(), static_cast<int>(m_controlPoints.size()));
  }

  /// \brief Returns an oriented bounding box containing the NURBS curve
  OrientedBoundingBoxType orientedBoundingBox() const
  {
    return OrientedBoundingBoxType(m_controlPoints.data(), static_cast<int>(m_controlPoints.size()));
  }

  /*!
   * \brief Check whether the control points lie near the segment joining the endpoints.
   *
   * \param [in] tol Maximum squared distance for each interior control point.
   * \param [in] useStrictLinear If true, measure the distance to the corresponding
   *   evenly spaced point on the segment. Otherwise, use the nearest point on the segment.
   *
   * \return True if every interior control point satisfies the tolerance.
   *
   * \note Both modes ignore knots and weights. Even spacing of the control points
   *       is neither necessary nor sufficient for constant speed along the segment.
   */
  bool isLinear(double tol = 1e-8, bool useStrictLinear = false) const
  {
    const axom::IndexType npts = getNumControlPoints();
    if(npts <= 2)
    {
      return true;
    }

    const axom::IndexType end_idx = npts - 1;
    if(useStrictLinear)
    {
      for(axom::IndexType p = 1; p < end_idx; ++p)
      {
        if(const double t = static_cast<double>(p) / static_cast<double>(end_idx);
           squared_distance(m_controlPoints[p],
                            PointType::lerp(m_controlPoints[0], m_controlPoints[end_idx], t)) > tol)
        {
          return false;
        }
      }
    }
    else
    {
      const SegmentType seg(m_controlPoints[0], m_controlPoints[end_idx]);
      for(axom::IndexType p = 1; p < end_idx; ++p)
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

  /// \brief Returns the number of knots in the NURBS Curve
  axom::IndexType getNumKnots() const { return m_knotvec.getNumKnots(); }

  axom::IndexType getNumKnotSpans() const { return m_knotvec.getNumKnotSpans(); }

  /// \brief Normalize the knot vector to the span of [0, 1]
  void normalize() { m_knotvec.normalize(); }

  /*!
   * \brief Rescale the knot vector to the span of [a, b]
   * 
   * \param [in] a The lower bound of the new knot vector
   * \param [in] b The upper bound of the new knot vector
   * 
   * \pre Requires a < b
   */
  void rescale(T a, T b)
  {
    SLIC_ASSERT(a < b);
    m_knotvec.rescale(a, b);
  }

  /*!
   * \brief Get a specific knot value
   *
   * \param [in] idx The index of the knot
   * 
   * \return The knot value at index \a idx
   */
  const T& getKnot(int idx) const { return m_knotvec[idx]; }

  /*!
   * \brief Set the knot value at a specific index
   *
   * \param [in] idx The index of the knot
   * \param [in] knot The updated value of the knot
   */
  void setKnot(int idx, T knot) { m_knotvec[idx] = knot; }

  /*! 
   * \brief Set the knot vector by an axom::Array
   *
   * \param [in] knots The new knot vector
   */
  void setKnots(const axom::Array<T>& knots, int degree)
  {
    m_knotvec = KnotVectorType(knots, degree);
  }

  /*! 
   * \brief Set the knot vector by a KnotVector object
   *
   * \param [in] knotVector The new knot vector
   */
  void setKnots(const KnotVectorType& knotVector) { m_knotvec = knotVector; }

  /// \brief Return a reference to the knot vector
  KnotVectorType& getKnots() { return m_knotvec; }

  /// \brief Return a const reference to the knot vector
  const KnotVectorType& getKnots() const { return m_knotvec; }

  /// \brief Get minimum knot value
  T getMinKnot() const { return m_knotvec.getMinKnot(); }

  /// \brief Get maximum knot value
  T getMaxKnot() const { return m_knotvec.getMaxKnot(); }

  /*!
   * \brief Reverse the curve's orientation on the same parameter interval.
   *
   * At a degree-zero jump, the reversed curve takes its right-hand value,
   * which corresponds to the original curve's left limit.
   * \see KnotVector::reverse() for rounding of reflected knots.
   */
  void reverseOrientation()
  {
    const axom::IndexType npts = getNumControlPoints();
    const axom::IndexType npts_mid = (npts + 1) / 2;
    for(axom::IndexType i = 0; i < npts_mid; ++i)
    {
      axom::utilities::swap(m_controlPoints[i], m_controlPoints[npts - i - 1]);
    }

    if(isRational())
    {
      for(axom::IndexType i = 0; i < npts_mid; ++i)
      {
        axom::utilities::swap(m_weights[i], m_weights[npts - i - 1]);
      }
    }

    // Reverse the orientation of the knots
    m_knotvec.reverse();
  }

  /*! 
   * \brief Insert a knot with given multiplicity
   *
   * \param [in] t The parameter value of the knot to insert
   * \param [in] target_multiplicity Requested total multiplicity of the knot (must be positive)
   * 
   * Algorithm A5.1 on p. 151 of "The NURBS Book"
   * 
   * \note Internal knot multiplicity is limited to the degree, or one for degree zero.
   *       Inserting a new knot at degree zero duplicates the span's point and weight.
   * 
   * \pre Requires \a t in the span of the knots (up to a small tolerance)
   * 
   * \note If t is outside the knot span up to this tolerance, it is clamped to the span
   * 
   * \return The span index after clamping and insertion, even if no knot was added.
   *         This is the last index with knot value \a t, except at the upper endpoint,
   *         where it is the last index below that endpoint (getNumControlPoints() - 1).
   */
  axom::IndexType insertKnot(T t, int target_multiplicity = 1)
  {
    SLIC_ASSERT(m_knotvec.isValidParameter(t));
    t = axom::utilities::clampVal(t, getMinKnot(), getMaxKnot());

    SLIC_ASSERT(target_multiplicity > 0);

    const bool isRational = this->isRational();

    const axom::IndexType n = getNumControlPoints() - 1;
    const int p = m_knotvec.getDegree();

    // Find the span and multiplicity of the knot
    int s = 0;
    const auto span = m_knotvec.findSpan(t, s);

    const int target =
      axom::utilities::min(target_multiplicity, m_knotvec.getMaxInternalMultiplicity());
    const int r = target - s;
    if(r <= 0)
    {
      return span;  // Early exit if no knots to add
    }

    // A degree-zero span is a single point. Both new spans inherit its point and weight.
    if(p == 0)
    {
      const PointType point = m_controlPoints[span];
      m_controlPoints.insert(span + 1, point);
      if(isRational)
      {
        const T weight = m_weights[span];
        m_weights.insert(span + 1, weight);
      }
      m_knotvec.insertKnotBySpan(span, t, 1);
      return span + 1;
    }

    // Save unaltered control points
    CoordsVec newControlPoints(m_controlPoints.size() + r);
    WeightsVec newWeights(isRational ? m_weights.size() + r : 0);
    for(int i = 0; i <= span - p; ++i)
    {
      newControlPoints[i] = m_controlPoints[i];
      if(isRational)
      {
        newWeights[i] = m_weights[i];
      }
    }

    for(auto i = span - s; i <= n; ++i)
    {
      newControlPoints[i + r] = m_controlPoints[i];
      if(isRational)
      {
        newWeights[i + r] = m_weights[i];
      }
    }

    // Insert the new control points
    CoordsVec tempControlPoints(p + 1);
    WeightsVec tempWeights(isRational ? p + 1 : 0);
    for(int i = 0; i <= p - s; ++i)
    {
      for(int N = 0; N < NDIMS; ++N)
      {
        tempControlPoints[i][N] =
          m_controlPoints[span - p + i][N] * (isRational ? m_weights[span - p + i] : 1.0);
      }

      if(isRational)
      {
        tempWeights[i] = m_weights[span - p + i];
      }
    }

    // Insert the knot r times
    axom::IndexType L;
    for(int j = 1; j <= r; ++j)
    {
      L = span - p + j;
      for(int i = 0; i <= p - j - s; ++i)
      {
        T alpha = (t - m_knotvec[L + i]) / (m_knotvec[i + span + 1] - m_knotvec[L + i]);

        tempControlPoints[i].array() =
          (1.0 - alpha) * tempControlPoints[i].array() + alpha * tempControlPoints[i + 1].array();

        if(isRational)
        {
          tempWeights[i] = (1.0 - alpha) * tempWeights[i] + alpha * tempWeights[i + 1];
        }
      }

      for(int N = 0; N < NDIMS; ++N)
      {
        newControlPoints[L][N] = tempControlPoints[0][N] / (isRational ? tempWeights[0] : 1.0);
        newControlPoints[span + r - j - s][N] =
          tempControlPoints[p - j - s][N] / (isRational ? tempWeights[p - j - s] : 1.0);
      }

      if(isRational)
      {
        newWeights[L] = tempWeights[0];
        newWeights[span + r - j - s] = tempWeights[p - j - s];
      }
    }

    for(auto i = L + 1; i < span - s; ++i)
    {
      for(int N = 0; N < NDIMS; ++N)
      {
        newControlPoints[i][N] =
          tempControlPoints[i - L][N] / (isRational ? tempWeights[i - L] : 1.0);
      }

      if(isRational)
      {
        newWeights[i] = tempWeights[i - L];
      }
    }

    // Update the knot vector and control points
    m_knotvec.insertKnotBySpan(span, t, r);
    m_controlPoints = newControlPoints;
    m_weights = newWeights;

    return span + r;
  }

  ///@}

  ///@{
  /// \name Functions to evaluate curve and its derivatives and normals

  /*!
   * \brief Evaluate a NURBS Curve at a particular parameter value \a t
   *
   * \param [in] t The parameter value at which to evaluate
   * \return p The point of the NURBS curve at t
   * 
   * Adapted from Algorithm A4.1 on page 124 of "The NURBS Book"
   * 
   * \pre Requires \a t in the span of the knots (up to a small tolerance).
   *
   * \note At degree zero, evaluation at an interior knot returns the value of the
   *       span to its right. Evaluation at the final knot uses the last span.
   * \note If t is outside the knot span up to this tolerance, it is clamped to the span
   */
  PointType evaluate(T t) const
  {
    SLIC_ASSERT(m_knotvec.isValidParameter(t));
    t = axom::utilities::clampVal(t, getMinKnot(), getMaxKnot());

    const auto span = m_knotvec.findSpan(t);
    const auto N_evals = m_knotvec.calculateBasisFunctionsBySpan(span, t);
    const int degree = m_knotvec.getDegree();

    PointType P;

    if(isRational())
    {
      Point<T, NDIMS + 1> H;
      for(int j = 0; j <= degree; ++j)
      {
        const auto offset = span - degree + j;
        const T weight = m_weights[offset];
        const auto& controlPoint = m_controlPoints[offset];

        for(int i = 0; i < NDIMS; ++i)
        {
          H[i] += N_evals[j] * weight * controlPoint[i];
        }
        H[NDIMS] += N_evals[j] * weight;
      }

      for(int i = 0; i < NDIMS; ++i)
      {
        P[i] = H[i] / H[NDIMS];
      }

      return P;
    }
    else
    {
      for(int j = 0; j <= degree; ++j)
      {
        const auto offset = span - degree + j;
        const auto& controlPoint = m_controlPoints[offset];

        for(int i = 0; i < NDIMS; ++i)
        {
          P[i] += N_evals[j] * controlPoint[i];
        }
      }

      return P;
    }
  }

  /*!
   * \brief Evaluate the first derivative of NURBS Curve at parameter \a t
   *
   * \param [in] t The parameter value at which to evaluate
   * \return p The vector of NURBS curve's derivative at t
   * 
   * \pre Requires \a t in the span of the knots (up to a small tolerance)
   * 
   * \note If t is outside the knot span up to this tolerance, it is clamped to the span
   */
  VectorType dt(T t) const
  {
    PointType eval;
    axom::Array<VectorType> ders;

    evaluateDerivatives(t, 1, eval, ders);
    return ders[0];
  }

  /*!
   * \brief Evaluate the second derivative of NURBS Curve at parameter \a t
   *
   * \param [in] t The parameter value at which to evaluate
   * \return p The vector of NURBS curve's 2nd derivative at t
   * 
   * \pre Requires \a t in the span of the knots (up to a small tolerance)
   * 
   * \note If t is outside the knot span up to this tolerance, it is clamped to the span
   */
  VectorType dtdt(T t) const
  {
    PointType eval;
    axom::Array<VectorType> ders;

    evaluateDerivatives(t, 2, eval, ders);
    return ders[1];
  }

  /*!
   * \brief Evaluate the curve and the first derivative at parameter \a t
   *
   * \param [in] t The parameter value at which to evaluate
   * \param [out] eval The point on the curve at t
   * \param [out] Dt The first derivative of the curve at t
   * 
   * \pre Requires \a t in the span of the knots (up to a small tolerance)
   * 
   * \note If t is outside the knot span up to this tolerance, it is clamped to the span
   */
  void evaluateFirstDerivative(T t, PointType& eval, VectorType& Dt) const
  {
    axom::Array<VectorType> ders;

    evaluateDerivatives(t, 1, eval, ders);
    Dt = ders[0];
  }

  /*!
   * \brief Evaluate the curve and the first two derivatives at parameter \a t
   *
   * \param [in] t The parameter value at which to evaluate
   * \param [out] eval The point on the curve at t
   * \param [out] Dt The first derivative of the curve at t
   * \param [out] DtDt The second derivative of the curve at t
   * 
   * \pre Requires \a t in the span of the knots (up to a small tolerance)
   * 
   * \note If t is outside the knot span up to this tolerance, it is clamped to the span
   */
  void evaluateSecondDerivative(T t, PointType& eval, VectorType& Dt, VectorType& DtDt) const
  {
    axom::Array<VectorType> ders;

    evaluateDerivatives(t, 2, eval, ders);
    Dt = ders[0];
    DtDt = ders[1];
  }

  /*!
   * \brief Evaluate the curve and the first \a d derivatives at parameter \a t
   *
   * \param [in] t The parameter value at which to evaluate
   * \param [in] d The number of derivatives to evaluate
   * \param [out] eval The point on the curve at t
   * \param [out] ders Resized to hold the first \a d derivatives at \a t
   * 
   * Implementation adapted from Algorithm A3.2 on p. 93 of "The NURBS Book".
   * Rational derivatives from Algorithm A4.2 on p. 127 of "The NURBS Book".
   * 
   * \pre Requires \a t in the span of the knots (up to a small tolerance)
   * 
   * \note If \a t is outside the knot span up to this tolerance, it is clamped to the span
   * \note If \a d==0, this function only evaluates the curve at \a t without any derivatives
   * \note At degree zero, the returned derivatives are those of the selected span
   *       and are all zero. At a jump the curve itself is not differentiable.
   */
  void evaluateDerivatives(T t, int d, PointType& eval, axom::Array<VectorType>& ders) const
  {
    SLIC_ASSERT(d >= 0);
    if(d == 0)
    {
      eval = evaluate(t);
      ders.clear();
      return;
    }

    SLIC_ASSERT(m_knotvec.isValidParameter(t));
    t = axom::utilities::clampVal(t, getMinKnot(), getMaxKnot());

    const int p = m_knotvec.getDegree();
    ders.resize(d);

    const bool isCurveRational = this->isRational();

    int du = axom::utilities::min(d, p);
    const auto span = m_knotvec.findSpan(t);
    thread_local typename KnotVector<T>::DerivativeBasisWorkspace basis_workspace;
    const auto N_evals = m_knotvec.derivativeBasisFunctionsBySpan(span, t, du, basis_workspace);

    // Store w(u) in Awders[NDIMS][0], w'(u) in Awders[NDIMS][1], ...
    axom::Array<Point<T, NDIMS + 1>> Awders(d + 1);

    // Compute the homogenous point and its d derivatives
    for(int k = 0; k <= du; k++)
    {
      Point<T, NDIMS + 1> Pw(0.0);
      for(int j = 0; j <= p; j++)
      {
        auto offset = span - p + j;
        const T weight = isCurveRational ? m_weights[offset] : T {1};

        // Compute the weighted point.
        for(int i = 0; i < NDIMS; ++i)
        {
          Pw[i] += static_cast<T>(N_evals[k][j]) * weight * m_controlPoints[offset][i];
        }
        Pw[NDIMS] += static_cast<T>(N_evals[k][j]) * weight;
      }

      Awders[k] = Pw;
    }

    // Do the rational part from A4.2. Note that Awders[0][0-NDIMS] is the point A(u)
    // and Awders[0][NDIMS] is w(u).

    // Zero out the points
    for(int i = 0; i < NDIMS; ++i)
    {
      eval[i] = 0.0;
      for(int k = 0; k < d; k++)
      {
        ders[k][i] = 0.0;
      }
    }

    // Separate k = 0 case
    Point<T, NDIMS + 1> v = Awders[0];
    for(int i = 0; i < NDIMS; ++i)
    {
      eval[i] = v[i] / Awders[0][NDIMS];
    }

    // Separate k = 1 case
    v = Awders[1];
    for(int j = 0; j < NDIMS; ++j)
    {
      ders[0][j] = (v[j] - Awders[1][NDIMS] * eval[j]) / Awders[0][NDIMS];
    }

    // Recursive formula for k >= 2
    for(int k = 2; k <= d; k++)
    {
      v = Awders[k];
      for(int j = 0; j < NDIMS; ++j)
      {
        v[j] = v[j] - Awders[k][NDIMS] * eval[j];
      }

      for(int i = 1; i < k; i++)
      {
        const T bin = static_cast<T>(axom::utilities::binomialCoefficient(k, i));
        for(int j = 0; j < NDIMS; ++j)
        {
          v[j] = v[j] - bin * Awders[i][NDIMS] * ders[k - i - 1][j];
        }
      }

      for(int j = 0; j < NDIMS; ++j)
      {
        ders[k - 1][j] = v[j] / Awders[0][NDIMS];
      }
    }
  }

  ///@}

  ///@{
  /// \name Functions dealing with curve subdivision

  /*!
   * \brief Splits a NURBS curve into two curves at a given parameter value
   *
   * \param [in] t Parameter value at which to split the curve
   * \param [out] n1 First output NURBS curve
   * \param [out] n2 Second output NURBS curve
   * \param [in] normalizeParameters Whether to rescale each child's domain to [0, 1]
   * 
   * \note Splitting inside a degree-zero span gives both children the same value at the split.
   *       At a jump, \a n1 ends at the left limit and \a n2 starts at the original curve's
   *       right-hand value at \a t.
   *
   * \pre \a t must lie strictly between getMinKnot() and getMaxKnot().
   *
   * \return True if the curve was split.
   *         With assertions disabled, a parameter at or beyond either endpoint returns false.
   *         At or below the minimum, \a n1 is empty.
   *         At or above the maximum, \a n2 is empty.
   *         In either case the other child represents the entire curve.
   */
  bool split(T t,
             NURBSCurve<T, NDIMS>& n1,
             NURBSCurve<T, NDIMS>& n2,
             bool normalizeParameters = false) const
  {
    SLIC_ASSERT(m_knotvec.isValidInteriorParameter(t));

    if(!m_knotvec.isValidInteriorParameter(t))
    {
      // If t is outside the knot span, return the original curve
      //  and an invalid NURBS curve
      if(t <= getMinKnot())
      {
        n1 = NURBSCurve();
        n2 = *this;
      }
      else if(t >= getMaxKnot())
      {
        n1 = *this;
        n2 = NURBSCurve();
      }

      if(normalizeParameters)
      {
        n1.normalize();
        n2.normalize();
      }

      return false;
    }

    const bool isCurveRational = this->isRational();
    n1 = *this;

    // Refine the split knot to its maximum internal multiplicity.
    const auto span = n1.insertKnot(t, m_knotvec.getMaxInternalMultiplicity());
    n1.m_knotvec.splitBySpan(span, n1.m_knotvec, n2.m_knotvec, normalizeParameters);

    // The children share a control point only for positive degrees.
    const auto left_count = n1.m_knotvec.getNumControlPoints();
    const auto right_count = n2.m_knotvec.getNumControlPoints();
    const auto right_start = n1.getNumControlPoints() - right_count;
    n2.m_controlPoints.resize(right_count);
    n2.m_weights.resize(isCurveRational ? right_count : 0);
    for(axom::IndexType i = 0; i < right_count; ++i)
    {
      n2.m_controlPoints[i] = n1.m_controlPoints[right_start + i];
      if(isCurveRational)
      {
        n2.m_weights[i] = n1.m_weights[right_start + i];
      }
    }

    n1.m_controlPoints.resize(left_count);
    n1.m_weights.resize(isCurveRational ? left_count : 0);

    return true;
  }

  /*!
   * \brief Splits a NURBS curve into two curves at the middle parameter value
   * \see split() for the endpoint convention at a degree-zero jump.
   *
   * \param [out] n1 First output NURBS curve
   * \param [out] n2 Second output NURBS curve
   * \param [in] normalizeParameters Whether to normalize the output curves
   */
  void bisect(NURBSCurve<T, NDIMS>& n1, NURBSCurve<T, NDIMS>& n2, bool normalizeParameters = false) const
  {
    auto mid_t = 0.5 * (getMinKnot() + getMaxKnot());
    split(mid_t, n1, n2, normalizeParameters);
  }

  /*!
   * \brief Splits a NURBS curve (at each internal knot) into several Bezier curves
   *   
   * If the curve is of degree 0, will return a set of disconnected, order 0 Bezier curves
   * 
   * Adapted from Algorithm A5.6 on p. 173 of "The NURBS Book"
   * 
   * \return An array of Bezier curves
   */
  axom::Array<BezierCurve<T, NDIMS>> extractBezier() const
  {
    bool isCurveRational = this->isRational();
    int p = getDegree();
    const axom::IndexType n = getNumControlPoints() - 1;
    const axom::IndexType ks = m_knotvec.getNumKnotSpans();

    axom::Array<BezierCurve<T, NDIMS>> beziers(ks);
    for(auto& bezier : beziers)
    {
      bezier.setOrder(p);
      if(isCurveRational)
      {
        bezier.makeRational();
      }
    }

    // Handle this special case
    if(p == 0)
    {
      for(axom::IndexType i = 0; i < getNumControlPoints(); ++i)
      {
        beziers[i][0] = m_controlPoints[i];

        if(isCurveRational)
        {
          beziers[i].setWeight(0, m_weights[i]);
        }
      }

      return beziers;
    }

    axom::Array<T> alphas(p - 1);

    const axom::IndexType m = n + p + 1;
    axom::IndexType a = p;
    axom::IndexType b = p + 1;

    axom::IndexType nb = 0;

    for(int i = 0; i <= p; ++i)
    {
      beziers[nb][i] = m_controlPoints[i];
      if(isCurveRational)
      {
        beziers[nb].setWeight(i, m_weights[i]);
      }
    }

    while(b < m)
    {
      const axom::IndexType i = b;
      while(b < m && m_knotvec[b] == m_knotvec[b + 1])
      {
        b++;
      }

      const int mult = static_cast<int>(b - i + 1);

      if(mult < p)
      {
        T numer = m_knotvec[b] - m_knotvec[a];

        for(int j = p; j > mult; j--)
        {
          alphas[j - mult - 1] = numer / (m_knotvec[a + j] - m_knotvec[a]);
        }

        // Do the knot insertion in-place
        for(int j = 1; j <= p - mult; ++j)
        {
          int save = p - mult - j;
          int s = mult + j;
          for(int k = p; k >= s; k--)
          {
            T weight_k = isCurveRational ? beziers[nb].getWeight(k) : 1.0;
            T weight_km1 = isCurveRational ? beziers[nb].getWeight(k - 1) : 1.0;
            T alpha = alphas[k - s];

            if(isCurveRational)
            {
              beziers[nb].setWeight(k, alpha * weight_k + (1.0 - alpha) * weight_km1);
            }

            for(int N = 0; N < NDIMS; ++N)
            {
              beziers[nb][k][N] = (alpha * beziers[nb][k][N] * weight_k +
                                   (1.0 - alpha) * beziers[nb][k - 1][N] * weight_km1) /
                (isCurveRational ? beziers[nb].getWeight(k) : 1.0);
            }
          }

          if(b < m)
          {
            beziers[nb + 1][save] = beziers[nb][p];
            if(isCurveRational)
            {
              beziers[nb + 1].setWeight(save, beziers[nb].getWeight(p));
            }
          }
        }
      }

      ++nb;

      if(b < m)
      {
        for(int k = p - mult; k <= p; ++k)
        {
          beziers[nb][k] = m_controlPoints[b - p + k];
          if(isCurveRational)
          {
            beziers[nb].setWeight(k, m_weights[b - p + k]);
          }
        }
        a = b;
        b++;
      }
    }

    return beziers;
  }

  ///@}

  ///@{
  /// \name Functions dealing with curvature

  /*! 
   * \brief Evaluates the curvature at parameter value \a t.
   *  
   * \param t The parameter value. 
   * 
   * \return The curvature value at t. 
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
   * \param t The parameter value.
   *
   * \pre The curve has nonzero speed at \a t.
   *
   * \return The first curvature derivative with respect to the curve parameter.
   *         In 3D, returns zero at zero curvature, including at a cusp of
   *         the curvature where the derivative is undefined.
   */
  double curvatureDerivative(T t) const
  {
    PointType eval;
    axom::Array<VectorType> curveDers;
    // Evaluate 1st, 2nd, and 3rd curve derivatives at t.
    evaluateDerivatives(t, 3, eval, curveDers);
    return axom::primal::curvatureDerivative(curveDers[0], curveDers[1], curveDers[2]);
  }
  ///@}

  /*!
   * \brief Equality operator for NURBS Curves
   * 
   * \param [in] lhs The left-hand side NURBS curve
   * \param [in] rhs The right-hand side NURBS curve
   * 
   * \return True if the two curves are equal, false otherwise
   */
  friend inline bool operator==(const NURBSCurve<T, NDIMS>& lhs, const NURBSCurve<T, NDIMS>& rhs)
  {
    return (lhs.m_controlPoints == rhs.m_controlPoints) && (lhs.m_knotvec == rhs.m_knotvec) &&
      (lhs.m_weights == rhs.m_weights);
  }

  /*!
   * \brief Inequality operator for NURBS Curves
   * 
   * \param [in] lhs The left-hand side NURBS curve
   * \param [in] rhs The right-hand side NURBS curve
   * 
   * \return True if the two curves are not equal, false otherwise
   */
  friend inline bool operator!=(const NURBSCurve<T, NDIMS>& lhs, const NURBSCurve<T, NDIMS>& rhs)
  {
    return !(lhs == rhs);
  }

  /*!
   * \brief Simple formatted print of a NURBS Curve instance
   *
   * \param os The output stream to write to
   * \return A reference to the modified ostream
   */
  std::ostream& print(std::ostream& os) const
  {
    const axom::IndexType npts = getNumControlPoints();
    const axom::IndexType nkts = m_knotvec.getNumKnots();

    int deg = m_knotvec.getDegree();

    os << "{ degree " << deg << " NURBS Curve ";
    for(axom::IndexType p = 0; p < npts; ++p)
    {
      os << m_controlPoints[p] << (p < npts - 1 ? "," : "");
    }

    if(isRational())
    {
      os << ", weights [";
      for(axom::IndexType p = 0; p < npts; ++p)
      {
        os << m_weights[p] << (p < npts - 1 ? ", " : "]");
      }
    }

    os << ", knots [";
    for(axom::IndexType i = 0; i < nkts; ++i)
    {
      os << m_knotvec[i] << (i < nkts - 1 ? ", " : "]");
    }
    os << "}";

    return os;
  }

private:
  CoordsVec m_controlPoints;
  WeightsVec m_weights;
  KnotVectorType m_knotvec;
};

//------------------------------------------------------------------------------
/// Free functions related to NURBSCurve
//------------------------------------------------------------------------------
template <typename T, int NDIMS>
std::ostream& operator<<(std::ostream& os, const NURBSCurve<T, NDIMS>& nCurve)
{
  nCurve.print(os);
  return os;
}

}  // namespace axom::primal

/// Overload to format a primal::NURBSCurve using fmt
template <typename T, int NDIMS>
struct axom::fmt::formatter<axom::primal::NURBSCurve<T, NDIMS>> : ostream_formatter
{ };
