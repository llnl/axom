// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/*!
 * \file winding_number_3d_memoization.hpp
 *
 * \brief Consists of data structures that accelerate GWN queries through "memoization," i.e.
 *  dynamically caching and reusing patch surface evaluations and tangents at quadrature points.
 */

#include "axom/core.hpp"
#include "axom/slic.hpp"

#include "axom/primal/geometry/KnotVector.hpp"
#include "axom/primal/geometry/BezierPatch.hpp"
#include "axom/primal/geometry/NURBSPatch.hpp"
#include "axom/primal/geometry/Point.hpp"
#include "axom/primal/geometry/Vector.hpp"
#include "axom/primal/geometry/BoundingBox.hpp"

#include "axom/primal/operators/is_convex.hpp"

#include "axom/core/numerics/quadrature.hpp"

#include <vector>
#include <ostream>
#include <unordered_map>
#include <cstdint>
#include <math.h>

#include "axom/fmt.hpp"

namespace axom::primal
{
namespace detail
{

template <typename T>
class NURBSPatchGWNCache;

/*!
 * \struct TrimmingCurveQuadratureData
 *
 * \brief Stores quadrature points and tangents for a trimming curve on a patch
 * for a Gaussian quadrature rule of a given number of nodes
 */
template <typename T>
struct TrimmingCurveQuadratureData
{
  TrimmingCurveQuadratureData() = default;

  /*!
   * \brief Constructor for quadrature data from a single trimming curve on a patch
   * 
   * \param [in] quad_npts The number of Gaussian nodes
   * \param [in] a_patch The 3D NURBS surface
   * \param [in] a_curve_index The index of the trimming curve
   * \param [in] a_refinementLevel How many subdivisions for the curve
   * \param [in] a_refinementSection Which subdivision for a given level
   */
  TrimmingCurveQuadratureData(const NURBSPatch<T, 3>& a_patch,
                              int a_curve_index,
                              int quad_npts,
                              int a_refinementLevel,
                              int a_refinementSection)
    : m_quad_npts(quad_npts)
  {
    // Generate the (cached) quadrature rules in parameter space
    const numerics::QuadratureRule gl_rule = numerics::get_gauss_legendre(quad_npts);
    const auto quad_nodes = gl_rule.nodes();
    const auto quad_weights = gl_rule.weights();

    auto& the_curve = a_patch.getTrimmingCurve(a_curve_index);

    const T curve_min_knot = the_curve.getMinKnot();
    const T curve_max_knot = the_curve.getMaxKnot();

    // Find the right knot span based on the refinement level
    m_span_length = (curve_max_knot - curve_min_knot) / std::pow(2, a_refinementLevel);
    const T span_offset = m_span_length * a_refinementSection;

    m_quadrature_scaled_weights.resize(m_quad_npts);
    m_quadrature_points.resize(m_quad_npts);
    m_quadrature_tangents.resize(m_quad_npts);
    for(int q = 0; q < m_quad_npts; ++q)
    {
      m_quadrature_scaled_weights[q] = quad_weights[q] * m_span_length;

      const T quad_x = quad_nodes[q] * m_span_length + curve_min_knot + span_offset;

      Point<T, 2> c_eval;
      Vector<T, 2> c_Dt;
      the_curve.evaluateFirstDerivative(quad_x, c_eval, c_Dt);

      Point<T, 3> s_eval;
      Vector<T, 3> s_Du, s_Dv;
      a_patch.evaluateFirstDerivatives(c_eval[0], c_eval[1], s_eval, s_Du, s_Dv);

      m_quadrature_points[q] = s_eval;
      m_quadrature_tangents[q] = s_Du * c_Dt[0] + s_Dv * c_Dt[1];
    }
  }

  const Point<T, 3>& getQuadraturePoint(size_t idx) const { return m_quadrature_points[idx]; }
  const Vector<T, 3>& getQuadratureTangent(size_t idx) const { return m_quadrature_tangents[idx]; }
  double getQuadratureWeight(size_t idx) const { return m_quadrature_scaled_weights[idx]; }
  int getNumPoints() const { return m_quad_npts; }

  axom::ArrayView<const Point<T, 3>> getQuadraturePoints() const
  {
    return m_quadrature_points.view();
  }
  axom::ArrayView<const Vector<T, 3>> getQuadratureTangents() const
  {
    return m_quadrature_tangents.view();
  }
  axom::ArrayView<const double> getQuadratureWeights() const
  {
    return m_quadrature_scaled_weights.view();
  }

private:
  axom::Array<Point<T, 3>> m_quadrature_points;
  axom::Array<Vector<T, 3>> m_quadrature_tangents;
  axom::Array<double> m_quadrature_scaled_weights;
  T m_span_length;
  int m_quad_npts;
};

/*!
 * \class NURBSPatchGWNCache
 *
 * \brief Represents a NURBS patch and associated data for GWN evaluation
 * \tparam T the coordinate type, e.g., double, float, etc.
 *
 * Stores an array of maps that associates subdivisions of each trimming
 * curve with quadrature data, i.e., nodes and surface tangents.
 * 
 * Once the cache is initialized, the patch and its trimming curves are const
 * 
 * \pre Assumes a 3D NURBS patch
 */
template <typename T>
class NURBSPatchGWNCache
{
public:
  NURBSPatchGWNCache() = default;

  /// \brief Initialize the cache with the data for a single NURBS patch
  NURBSPatchGWNCache(const NURBSPatch<T, 3>& a_patch, bool computeNormal = true)
  {
    // Skip processing of empty patches and those with no area,
    // even when the caller supplies the normal separately.
    if(!a_patch.hasPositiveDegrees())
    {
      m_alteredPatch = a_patch;
      markDegenerate(0.0);
      return;
    }

    m_alteredPatch = a_patch.cleanedTrimmedRepresentation();

    // If requested, we can defer calculation of the surface normal (and therefore cast direction)
    //  and use a value provided externally via setNormalAndSurfaceArea() and setCastDirection()
    if(computeNormal)
    {
      // In a GWN context, the surface has been sufficiently subdivided to
      //  make additional bezier extraction redundant
      const auto normal_area =
        m_alteredPatch.calculateTrimmedPatchNormalArea(/*npts*/ 10, /*useBezierExtraction*/ false);

      if(normal_area.second <= 0.0)
      {
        markDegenerate(normal_area.second);
        return;
      }

      setNormalAndSurfaceArea(normal_area.first, normal_area.second);
    }

    // Make a bounding box by doing (trimmed) bezier extraction,
    //  splitting the resulting bezier patches in 4,
    //  and taking a union of those bounding boxes
    const auto split_patches = m_alteredPatch.extractTrimmedBezier();

    // Bounding boxes should be defined according to the *pre-expanded* surface,
    //  since the expanded portions are never visible
    m_oBox = m_alteredPatch.orientedBoundingBox();
    m_bBox.clear();
    for(axom::IndexType n = 0; n < split_patches.size(); ++n)
    {
      if(split_patches[n].getNumTrimmingCurves() == 0)
      {
        continue;  // Skip patches with no trimming curves
      }

      const auto the_patch = m_alteredPatch.isRational()
        ? BezierPatch<T, 3>(split_patches[n].getControlPoints(),
                            split_patches[n].getWeights(),
                            split_patches[n].getDegree_u(),
                            split_patches[n].getDegree_v())
        : BezierPatch<T, 3>(split_patches[n].getControlPoints(),
                            split_patches[n].getDegree_u(),
                            split_patches[n].getDegree_v());

      BezierPatch<T, 3> p1, p2, p3, p4;
      the_patch.split(0.5, 0.5, p1, p2, p3, p4);

      m_bBox.addBox(p1.boundingBox());
      m_bBox.addBox(p2.boundingBox());
      m_bBox.addBox(p3.boundingBox());
      m_bBox.addBox(p4.boundingBox());
    }

    if(computeNormal)
    {
      // If we computed the normal on-the-fly in the constructor,
      //  we need to also compute a cast-direction,
      //  possibly randomly with the bbox as the seed
      setCastDirection(m_bBox);
    }

    // Expand parameter space so trimming curves aren't on the boundary of the
    // untrimmed patch; this reduces near-miss issues in later ray casting.
    m_alteredPatch.expandParameterSpace(0.05, 0.05);
    m_pboxDiag = m_alteredPatch.getParameterSpaceDiagonal();

    m_curveQuadratureMaps.resize(m_alteredPatch.getNumTrimmingCurves());
  }

  /// \brief Initialize the cache with the data for a single Bezier patch
  NURBSPatchGWNCache(const BezierPatch<T, 3>& a_patch)
    : NURBSPatchGWNCache(NURBSPatch<T, 3>(a_patch))
  { }

  ///@{
  //! \name Functions that mirror functionality of NURBSPatch so signatures match in GWN evaluation.
  //!
  //! By limiting access to these functions, we ensure memoized information is always accurate
  decltype(auto) getControlPoints() const { return m_alteredPatch.getControlPoints(); }
  bool hasPositiveDegrees() const { return m_alteredPatch.hasPositiveDegrees(); }
  axom::IndexType getNumControlPoints_u() const { return m_alteredPatch.getNumControlPoints_u(); }
  axom::IndexType getNumControlPoints_v() const { return m_alteredPatch.getNumControlPoints_v(); }
  decltype(auto) getWeights() const { return m_alteredPatch.getWeights(); }
  decltype(auto) getKnots_u() const { return m_alteredPatch.getKnots_u(); }
  decltype(auto) getKnots_v() const { return m_alteredPatch.getKnots_v(); }
  double getMinKnot_u() const { return m_alteredPatch.getMinKnot_u(); }
  double getMaxKnot_u() const { return m_alteredPatch.getMaxKnot_u(); }
  double getMinKnot_v() const { return m_alteredPatch.getMinKnot_v(); }
  double getMaxKnot_v() const { return m_alteredPatch.getMaxKnot_v(); }
  decltype(auto) getTrimmingCurves() const { return m_alteredPatch.getTrimmingCurves(); };
  axom::IndexType getNumTrimmingCurves() const { return m_alteredPatch.getNumTrimmingCurves(); }
  decltype(auto) getParameterSpaceDiagonal() const { return m_pboxDiag; }
  //@}

  ///@{
  //! \name Accessors for precomputed data
  const Vector<T, 3>& getNormal() const { return m_normal; }
  const Vector<T, 3>& getCastDirection() const { return m_castDirection; }
  double getSurfaceArea() const { return m_surfaceArea; }

  void setNormalAndSurfaceArea(const Vector<T, 3>& normal, double surface_area)
  {
    m_normal = normal;
    m_surfaceArea = surface_area;
  }

  // Cast direction is always set to average normal, unless it is near zero,
  //  which is the case for high-symmetry surfaces. In those cases, we pick a random direction
  //  seeded by a bounding box, typically the bbox of the patch itself
  void setCastDirection(const BoundingBox<T, 3>& bbox)
  {
    // Scale-invariant symmetry detector: ||\int n dA|| / \int ||n|| dA.
    // For symmetric patches (e.g. cylinders), the numerator can be close to 0 due to cancellation.
    constexpr double k_dir_eps = 1e-3;

    // Generate a random direction with simple hashes
    unsigned int seed1 = static_cast<unsigned int>(
      std::hash<T> {}(bbox.getMin()[0] + bbox.getMin()[1] + bbox.getMin()[2]));
    unsigned int seed2 = static_cast<unsigned int>(
      std::hash<T> {}(bbox.getMax()[0] + bbox.getMax()[1] + bbox.getMax()[2]));

    double theta = axom::utilities::random_real(0.0, 2 * M_PI, seed1);
    double u = axom::utilities::random_real(-1.0, 1.0, seed2);
    const auto random_unit =
      Vector<T, 3> {sin(theta) * sqrt(1 - u * u), cos(theta) * sqrt(1 - u * u), u};

    // If the average normal is too small, use the random direction as-is
    if((m_surfaceArea <= 0.0) || (m_normal.norm() / m_surfaceArea) < k_dir_eps)
    {
      m_castDirection = random_unit;
    }
    // Otherwise, pick a direction that is *mostly* in the direction of the average normal
    else
    {
      m_castDirection = (m_normal.unitVector() + 0.01 * random_unit).unitVector();
    }
  }

  const BoundingBox<T, 3>& boundingBox() const { return m_bBox; }
  const OrientedBoundingBox<T, 3>& orientedBoundingBox() const { return m_oBox; }
  //@}

  /// \brief Creates or accesses the quadrature nodes for a given trimming curve
  TrimmingCurveQuadratureData<T>& getTrimmingCurveQuadratureData(axom::IndexType curveIndex,
                                                                 int quadNPts,
                                                                 int refinementLevel,
                                                                 int refinementIndex) const
  {
    // Cache quadrature data per trimming curve keyed by (refinementLevel, refinementIndex).
    // Note: `quadNPts` is fixed in the 3D winding-number implementation (currently 15).
    const auto make_key = [](int level, int index) -> std::uint64_t {
      return (static_cast<std::uint64_t>(static_cast<std::uint32_t>(level)) << 32) |
        static_cast<std::uint64_t>(static_cast<std::uint32_t>(index));
    };

    const std::uint64_t key = make_key(refinementLevel, refinementIndex);
    auto& curve_map = m_curveQuadratureMaps[curveIndex];

    // Single lookup for both hit and miss; avoids multiple tree traversals and operator[].
    auto [it, inserted] =
      curve_map.try_emplace(key, m_alteredPatch, curveIndex, quadNPts, refinementLevel, refinementIndex);
    return it->second;
  }

private:
  // Keep the patch bounds but leave no visible surface to integrate.
  void markDegenerate(double surfaceArea)
  {
    m_alteredPatch.setTrimmingCurves({});
    m_normal = Vector<T, 3> {};
    m_castDirection = Vector<T, 3> {};
    m_surfaceArea = surfaceArea;
    m_pboxDiag = m_alteredPatch.getParameterSpaceDiagonal();
    m_bBox = m_alteredPatch.boundingBox();
    m_oBox = m_alteredPatch.orientedBoundingBox();
  }

  // The patch is private to prevent dirtying the cache by changing the patch,
  //  and because the stored internal patch is altered from the original input
  NURBSPatch<T, 3> m_alteredPatch;

  // Per patch data
  BoundingBox<T, 3> m_bBox;
  OrientedBoundingBox<T, 3> m_oBox;
  Vector<T, 3> m_normal, m_castDirection;
  double m_surfaceArea;
  double m_pboxDiag;

  // Per trimming curve data, keyed by (whichRefinementLevel, whichRefinementIndex)
  mutable axom::Array<std::unordered_map<std::uint64_t, TrimmingCurveQuadratureData<T>>> m_curveQuadratureMaps;
};

}  // namespace detail

/*!
 * \brief Manage an array of NURBSPatchGWNCache<double>
 */
class NURBSPatchCacheManager
{
  using NURBSCache = axom::primal::detail::NURBSPatchGWNCache<double>;
  using NURBSCacheArray = axom::Array<NURBSCache>;
  using NURBSCacheArrayView = axom::ArrayView<const NURBSCache>;

  using PatchArrayView = axom::ArrayView<const axom::primal::NURBSPatch<double, 3>>;

public:
  NURBSPatchCacheManager() = default;

  NURBSPatchCacheManager(PatchArrayView patches,
                         axom::ArrayView<axom::primal::Vector<double, 3>> precomputed_normals,
                         axom::ArrayView<double> precomputed_surface_areas)
  {
    SLIC_ASSERT(precomputed_normals.empty() ||
                (precomputed_normals.size() == patches.size() &&
                 precomputed_surface_areas.size() == patches.size()));

    const bool mustComputeNormal = precomputed_normals.empty();

    for(auto& patch : patches)
    {
      m_nurbs_caches.push_back(NURBSCache(patch, mustComputeNormal));
    }

    // If we didn't compute normals in NURBSCache constructor,
    //  need to use precomputed values
    if(!mustComputeNormal)
    {
      for(axom::IndexType n = 0; n < precomputed_normals.size(); ++n)
      {
        auto& cache = m_nurbs_caches[n];
        cache.setNormalAndSurfaceArea(precomputed_normals[n], precomputed_surface_areas[n]);
        cache.setCastDirection(cache.boundingBox());
      }
    }
  }

  /// A view of the manager object.
  struct View
  {
    NURBSCacheArrayView m_view;

    /// Return the NURBSCacheArrayView.
    NURBSCacheArrayView caches() const { return m_view; }

    /// Return the number of cached patches.
    axom::IndexType size() const { return m_view.size(); }

    /// Return the cache for the given patch.
    const NURBSCache& operator[](axom::IndexType index) const { return m_view[index]; }
  };

  /// Return a view of this manager to pass into a device function.
  View view() const { return View {m_nurbs_caches.view()}; }

  /// Return if the underlying array is empty
  bool empty() const { return m_nurbs_caches.empty(); }

private:
  NURBSCacheArray m_nurbs_caches;
};

template <typename ExecSpace>
struct nurbs_cache_3d_traits
{
  using type = NURBSPatchCacheManager;
};

#if defined(AXOM_USE_RAJA) && defined(AXOM_USE_OPENMP)
  #if defined(AXOM_USE_UMPIRE)
// Temporary fix to avoid threaded cache initialization when Umpire is present
// Can be removed when malloc is the default memory space for Array and ArrayView
using NURBSPatchCacheInitExec = axom::SEQ_EXEC;
  #else
using NURBSPatchCacheInitExec = axom::OMP_EXEC;
  #endif

/*!
 * \brief Manage per-thread arrays of NURBSPatchGWNCache<double>
 */
class NURBSPatchCacheManagerOMP
{
  using NURBSCache = axom::primal::detail::NURBSPatchGWNCache<double>;
  using NURBSCachePerThreadArray = axom::Array<axom::Array<NURBSCache>>;
  using NURBSCachePerThreadArrayView = axom::ArrayView<const axom::Array<NURBSCache>>;
  using NURBSCacheArrayView = axom::ArrayView<const NURBSCache>;

  using PatchArrayView = axom::ArrayView<const axom::primal::NURBSPatch<double, 3>>;

public:
  NURBSPatchCacheManagerOMP() = default;

  NURBSPatchCacheManagerOMP(PatchArrayView patches,
                            axom::ArrayView<axom::primal::Vector<double, 3>> precomputed_normals,
                            axom::ArrayView<double> precomputed_surface_areas)
  {
    SLIC_ASSERT(precomputed_normals.empty() ||
                (precomputed_normals.size() == patches.size() &&
                 precomputed_surface_areas.size() == patches.size()));

    const bool mustComputeNormal = precomputed_normals.empty();

    const int nt = omp_get_max_threads();
    m_nurbs_caches.resize(nt);
    auto nurbs_caches_view = m_nurbs_caches.view();

    // Make the first cache
    nurbs_caches_view[0].resize(patches.size());
    axom::for_all<NURBSPatchCacheInitExec>(patches.size(), [=] AXOM_HOST(axom::IndexType i) {
      nurbs_caches_view[0][i] = NURBSCache(patches[i], mustComputeNormal);
    });

    // If we didn't compute normals in NURBSCache constructor,
    //  need to get them from the moments
    if(!mustComputeNormal)
    {
      axom::for_all<NURBSPatchCacheInitExec>(patches.size(), [=] AXOM_HOST(axom::IndexType i) {
        auto& cache = nurbs_caches_view[0][i];
        cache.setNormalAndSurfaceArea(precomputed_normals[i], precomputed_surface_areas[i]);
        cache.setCastDirection(cache.boundingBox());
      });
    }

    // Copy the constructed cache to the other threads' copies (less work than construction)
    axom::for_all<NURBSPatchCacheInitExec>(1, nt, [=] AXOM_HOST(axom::IndexType t) {
      nurbs_caches_view[t].resize(nurbs_caches_view[0].size());
    });
    axom::for_all<NURBSPatchCacheInitExec>(patches.size(), [=] AXOM_HOST(axom::IndexType i) {
      for(int t = 0; t < nt; t++)
      {
        nurbs_caches_view[t][i] = nurbs_caches_view[0][i];
      }
    });
  }

  /// A view of the manager object.
  struct View
  {
    NURBSCachePerThreadArrayView m_views;

    /// Return the NURBSCacheArrayView for the current OMP thread.
    NURBSCacheArrayView caches() const { return m_views[omp_get_thread_num()].view(); }

    /// Return the number of cached patches per OMP thread.
    axom::IndexType size() const { return m_views[0].size(); }

    /// Return the cache for the given patch on the current OMP thread.
    const NURBSCache& operator[](axom::IndexType index) const { return caches()[index]; }
  };

  /// Return a view of this manager to pass into a device function.
  View view() const { return View {m_nurbs_caches.view()}; }

  /// Return if the underlying array is empty
  bool empty() const { return m_nurbs_caches.empty(); }

private:
  NURBSCachePerThreadArray m_nurbs_caches;
};

template <>
struct nurbs_cache_3d_traits<axom::OMP_EXEC>
{
  using type = NURBSPatchCacheManagerOMP;
};
#endif

}  // namespace axom::primal
