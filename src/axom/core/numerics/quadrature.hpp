// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core/Array.hpp"
#include "axom/core/memory_management.hpp"

#include <map>
#include <string>

/*!
 * \file quadrature.hpp
 * The functions declared in this header file find the nodes and weights of 
 *   arbitrary order quadrature rules
 */

namespace axom
{
namespace numerics
{

/*!
 * \brief Enumerates the 1D quadrature families implemented in Axom.
 */
enum class QuadratureType : int
{
  Invalid = -1,
  GaussLegendre = 0,
  GaussLobatto = 1,
  OpenUniform = 2,
  ClosedUniform = 3,
  OpenHalfUniform = 4,
  ClosedGL = 5
};

/*!
 * \brief Returns true when the supplied integer corresponds to a valid
 *        `QuadratureType` enumerator.
 * \param [in] quadratureType The integer value to check
 * \return True if the value represents a valid quadrature type
 */
bool is_valid_quadrature_type(int quadratureType);

/*!
 * \brief Returns the recognized string names for `QuadratureType` values.
 *
 * The `"default"` entry maps to `QuadratureType::Invalid`, which selects the
 * current default rule in quadrature rule factories.
 * \return The mapping of names to quadrature families
 */
const std::map<std::string, QuadratureType>& stringToQuadratureType();

/*!
 * \class QuadratureRule
 *
 * \brief Stores fixed views to arrays of 1D quadrature points and weights.
 *
 * Rules are constructed on the host. Device-only output arrays receive a copy
 * of the completed nodes and weights, and can then be read in device kernels.
 * Accessors must be called from a memory space that can access those arrays.
 */
class QuadratureRule
{
  // Define friend functions so rules can only be created via get_rule() methods
  friend QuadratureRule get_gauss_legendre(int, int);
  friend QuadratureRule get_gauss_lobatto(int, int);
  friend QuadratureRule get_open_uniform(int, int);
  friend QuadratureRule get_closed_uniform(int, int);
  friend QuadratureRule get_open_half_uniform(int, int);
  friend QuadratureRule get_closed_gl(int, int);

public:
  /*!
   * \brief Returns the full array of quadrature nodes.
   * \return A view of the cached nodes
   */
  AXOM_HOST_DEVICE
  axom::ArrayView<const double> nodes() const { return axom::ArrayView<const double>(m_nodes); }

  /*!
   * \brief Returns the full array of quadrature weights.
   * \return A view of the cached weights
   */
  AXOM_HOST_DEVICE
  axom::ArrayView<const double> weights() const { return axom::ArrayView<const double>(m_weights); }

  /*!
   * \brief Returns a quadrature node.
   * \param [in] idx The node index
   * \pre idx < getNumPoints()
   * \return The node at idx
   */
  AXOM_HOST_DEVICE
  double node(size_t idx) const { return m_nodes[static_cast<axom::IndexType>(idx)]; };

  /*!
   * \brief Returns a quadrature weight.
   * \param [in] idx The weight index
   * \pre idx < getNumPoints()
   * \return The weight at idx
   */
  AXOM_HOST_DEVICE
  double weight(size_t idx) const { return m_weights[static_cast<axom::IndexType>(idx)]; };

  /*!
   * \brief Returns the size of the quadrature rule.
   * \return The number of quadrature points
   */
  AXOM_HOST_DEVICE
  int getNumPoints() const { return static_cast<int>(m_nodes.size()); }

private:
  /*!
   * \brief Constructs a rule from cached array views.
   * \param [in] nodes The cached quadrature nodes
   * \param [in] weights The cached quadrature weights
   * \pre nodes.size() == weights.size()
   */
  QuadratureRule(axom::ArrayView<double> nodes, axom::ArrayView<double> weights)
    : m_nodes(nodes)
    , m_weights(weights) { };

  //! \brief View of the cached quadrature nodes.
  axom::ArrayView<double> m_nodes;
  //! \brief View of the cached quadrature weights.
  axom::ArrayView<double> m_weights;
};

/*!
 * \brief Computes a 1D quadrature rule of Gauss-Legendre points 
 *
 * \param [in] npts The number of points in the rule
 * \param [out] nodes The array of 1D nodes
 * \param [out] weights The array of weights
 * \param [in] allocatorID The allocator to use for allocating memory.
 *
 * A Gauss-Legendre rule with \a npts points can exactly integrate
 *  polynomials of order 2 * npts - 1
 *
 * Algorithm adapted from the MFEM implementation in `mfem/fem/intrules.cpp`
 * 
 * \note This method constructs the points by scratch each time, without caching
 * \sa get_gauss_legendre(int)
 * \note Construction runs on the host; device-only output receives a copy
 *       of the completed arrays in allocatorID.
 */
void compute_gauss_legendre_data(int npts,
                                 axom::Array<double>& nodes,
                                 axom::Array<double>& weights,
                                 int allocatorID = axom::getDefaultAllocatorID());

/*!
 * \brief Computes or accesses a precomputed 1D quadrature rule of Gauss-Legendre points 
 *
 * \param [in] npts The number of points in the rule
 * \param [in] allocatorID The allocator to use for allocating memory.
 * 
 * A Gauss-Legendre rule with \a npts points can exactly integrate
 *  polynomials of order 2 * npts - 1
 *
 * \note Rules are cached by point count and allocator ID. Cache insertion is
 *       protected by a mutex; repeated requests reuse the stored arrays.
 *
 * \return The `QuadratureRule` object which contains axom::ArrayView<double>'s of stored nodes and weights
 */
QuadratureRule get_gauss_legendre(int npts, int allocatorID = axom::getDefaultAllocatorID());

/*!
 * \brief Computes a 1D quadrature rule of Gauss-Lobatto points.
 * \param [in] allocatorID The allocator to use for allocating memory.
 *
 * \param [in] npts The number of points in the rule
 * \param [out] nodes The array of 1D nodes
 * \param [out] weights The array of weights
 *
 * A Gauss-Lobatto rule with \a npts points can exactly integrate
 * polynomials of order `2 * npts - 3` for `npts > 1`.
 * \note Construction runs on the host; device-only output receives a copy
 *       of the completed arrays in allocatorID.
 */
void compute_gauss_lobatto_data(int npts,
                                axom::Array<double>& nodes,
                                axom::Array<double>& weights,
                                int allocatorID = axom::getDefaultAllocatorID());

/*!
 * \brief Computes or accesses a precomputed 1D quadrature rule of
 * Gauss-Lobatto points.
 *
 * \param [in] npts The number of points in the rule
 * \param [in] allocatorID The allocator to use for allocating memory.
 *
 * \return The `QuadratureRule` object which contains axom::ArrayView<double>'s
 *         of stored nodes and weights
 */
QuadratureRule get_gauss_lobatto(int npts, int allocatorID = axom::getDefaultAllocatorID());

/*!
 * \brief Returns an Axom quadrature rule by family.
 *
 * \param [in] quadratureType The quadrature family to construct.
 * \param [in] npts The number of quadrature points in the rule.
 * \param [in] allocatorID The allocator to use for allocating memory.
 *
 * \note `QuadratureType::Invalid` selects Axom's default rule, which is
 *       currently Gauss-Legendre.
 * \return The cached rule in the requested memory space
 */
QuadratureRule get_quadrature_rule(QuadratureType quadratureType,
                                   int npts,
                                   int allocatorID = axom::getDefaultAllocatorID());

/*!
 * \brief Returns the highest polynomial degree integrated exactly by a 1D
 *        quadrature family with `npts` points.
 *
 * \param [in] quadratureType The quadrature family to query.
 * \param [in] npts The number of quadrature points in the rule.
 *
 * \note `QuadratureType::Invalid` follows Axom's default rule, which is
 *       currently Gauss-Legendre.
 * \return The highest exactly integrated polynomial degree
 */
int get_exact_degree(QuadratureType quadratureType, int npts);

/*!
 * \brief Computes a 1D quadrature rule of open uniform Newton-Cotes points.
 *
 * \param [in] npts The number of points in the rule
 * \param [out] nodes The array of 1D nodes
 * \param [out] weights The array of weights
 * \param [in] allocatorID The allocator to use for allocating memory.
 *
 * The points are placed at `x_i = (i + 1) / (npts + 1)` for `i = 0, ..., npts - 1`.
 * This matches MFEM's `QuadratureFunctions1D::OpenUniform`.
 *
 * The rule order matches MFEM's convention: `npts - 1 + npts % 2`.
 * \note Construction runs on the host; device-only output receives a copy
 *       of the completed arrays in allocatorID.
 */
void compute_open_uniform_data(int npts,
                               axom::Array<double>& nodes,
                               axom::Array<double>& weights,
                               int allocatorID = axom::getDefaultAllocatorID());

/*!
 * \brief Computes or accesses a precomputed 1D quadrature rule of open uniform
 * Newton-Cotes points.
 *
 * \param [in] npts The number of points in the rule
 * \param [in] allocatorID The allocator to use for allocating memory.
 *
 * \return The `QuadratureRule` object which contains axom::ArrayView<double>'s
 *         of stored nodes and weights
 */
QuadratureRule get_open_uniform(int npts, int allocatorID = axom::getDefaultAllocatorID());

/*!
 * \brief Computes a 1D quadrature rule of closed uniform Newton-Cotes points.
 *
 * \param [in] npts The number of points in the rule
 * \param [out] nodes The array of 1D nodes
 * \param [out] weights The array of weights
 * \param [in] allocatorID The allocator to use for allocating memory.
 *
 * For `npts > 1`, the points are placed at `x_i = i / (npts - 1)` for
 * `i = 0, ..., npts - 1`. For `npts == 1`, the rule is the midpoint rule at
 * `x = 0.5` with weight `1.0`, matching MFEM's `ClosedUniform`.
 *
 * The rule order matches MFEM's convention: `npts - 1 + npts % 2`.
 * \note Construction runs on the host; device-only output receives a copy
 *       of the completed arrays in allocatorID.
 */
void compute_closed_uniform_data(int npts,
                                 axom::Array<double>& nodes,
                                 axom::Array<double>& weights,
                                 int allocatorID = axom::getDefaultAllocatorID());

/*!
 * \brief Computes or accesses a precomputed 1D quadrature rule of closed
 * uniform Newton-Cotes points.
 *
 * \param [in] npts The number of points in the rule
 * \param [in] allocatorID The allocator to use for allocating memory.
 *
 * \return The `QuadratureRule` object which contains axom::ArrayView<double>'s
 *         of stored nodes and weights
 */
QuadratureRule get_closed_uniform(int npts, int allocatorID = axom::getDefaultAllocatorID());

/*!
 * \brief Computes a 1D quadrature rule of open-half uniform Newton-Cotes
 * points.
 *
 * \param [in] npts The number of points in the rule
 * \param [out] nodes The array of 1D nodes
 * \param [out] weights The array of weights
 * \param [in] allocatorID The allocator to use for allocating memory.
 *
 * The points are placed at `x_i = (2 * i + 1) / (2 * npts)` for
 * `i = 0, ..., npts - 1`, matching MFEM's `OpenHalfUniform`.
 *
 * The rule order matches MFEM's convention: `npts - 1 + npts % 2`.
 * \note Construction runs on the host; device-only output receives a copy
 *       of the completed arrays in allocatorID.
 */
void compute_open_half_uniform_data(int npts,
                                    axom::Array<double>& nodes,
                                    axom::Array<double>& weights,
                                    int allocatorID = axom::getDefaultAllocatorID());

/*!
 * \brief Computes or accesses a precomputed 1D quadrature rule of open-half
 * uniform Newton-Cotes points.
 *
 * \param [in] npts The number of points in the rule
 * \param [in] allocatorID The allocator to use for allocating memory.
 *
 * \return The `QuadratureRule` object which contains axom::ArrayView<double>'s
 *         of stored nodes and weights
 */
QuadratureRule get_open_half_uniform(int npts, int allocatorID = axom::getDefaultAllocatorID());

/*!
 * \brief Computes a 1D quadrature rule of closed Gauss-Legendre points.
 *
 * \param [in] npts The number of points in the rule
 * \param [out] nodes The array of 1D nodes
 * \param [out] weights The array of weights
 * \param [in] allocatorID The allocator to use for allocating memory.
 *
 * For `npts > 2`, the rule uses the interval endpoints together with the
 * midpoints between adjacent `(npts - 1)`-point Gauss-Legendre nodes,
 * matching MFEM's `ClosedGL`.
 *
 * The rule order matches MFEM's convention: `npts - 1 + npts % 2`.
 * \note Construction runs on the host; device-only output receives a copy
 *       of the completed arrays in allocatorID.
 */
void compute_closed_gl_data(int npts,
                            axom::Array<double>& nodes,
                            axom::Array<double>& weights,
                            int allocatorID = axom::getDefaultAllocatorID());

/*!
 * \brief Computes or accesses a precomputed 1D quadrature rule of closed
 * Gauss-Legendre points.
 *
 * \param [in] npts The number of points in the rule
 * \param [in] allocatorID The allocator to use for allocating memory.
 *
 * \return The `QuadratureRule` object which contains axom::ArrayView<double>'s
 *         of stored nodes and weights
 */
QuadratureRule get_closed_gl(int npts, int allocatorID = axom::getDefaultAllocatorID());

} /* end namespace numerics */
} /* end namespace axom */
