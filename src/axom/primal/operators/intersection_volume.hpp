// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/*!
 * \file intersection_volume.hpp
 *
 * \brief Consists of a set of methods to find the volume of
 *        intersection (clipping) between a primal primitive and
 *        another primal primitive
 */

#include "axom/primal/geometry/Sphere.hpp"
#include "axom/primal/geometry/Polygon.hpp"
#include "axom/primal/geometry/Octahedron.hpp"
#include "axom/primal/geometry/Polyhedron.hpp"
#include "axom/primal/geometry/Tetrahedron.hpp"

#include "axom/primal/operators/clip.hpp"
#include "axom/primal/operators/detail/intersection_volume_sphere_tet_impl.hpp"

namespace axom
{
namespace primal
{
/*!
 * \brief Finds the exact sphere-tetrahedron intersection volume.
 *
 * The computation normalizes the tetrahedron against a unit sphere and uses
 * inclusion-exclusion over spherical caps, edge wedges, and vertex cones.
 * The analytic result is subject to floating-point roundoff. Tetrahedron
 * orientation is corrected internally; zero-volume tetrahedra and spheres
 * with nonpositive radius return zero.
 *
 * \tparam T the coordinate type
 * \param [in] sphere the sphere
 * \param [in] tet the tetrahedron
 * \return the unsigned intersection volume
 * \note This overload is available in host and device code.
 */
template <typename T>
AXOM_HOST_DEVICE T intersection_volume(const Sphere<T, 3>& sphere, const Tetrahedron<T, 3>& tet)
{
  const double radius = static_cast<double>(sphere.getRadius());
  if(radius <= 0.0)
  {
    return T {};
  }

  const auto& center = sphere.getCenter();
  axom::StackArray<detail::sphere_tet::Point3, detail::sphere_tet::NUM_VERTICES> vertices;
  for(int vertex = 0; vertex < detail::sphere_tet::NUM_VERTICES; ++vertex)
  {
    vertices[vertex] = detail::sphere_tet::Point3 {
      (static_cast<double>(tet[vertex][0]) - static_cast<double>(center[0])) / radius,
      (static_cast<double>(tet[vertex][1]) - static_cast<double>(center[1])) / radius,
      (static_cast<double>(tet[vertex][2]) - static_cast<double>(center[2])) / radius};
  }
  const detail::sphere_tet::Tetrahedron3 normalizedGeometry {vertices[0],
                                                             vertices[1],
                                                             vertices[2],
                                                             vertices[3]};
  const auto normalizedTet = detail::sphere_tet::makeTetCache(normalizedGeometry);
  const double normalizedVolume = detail::sphere_tet::unitSphereTetOverlap(normalizedTet);
  if(normalizedVolume == 0.0)
  {
    return T {};
  }
  return static_cast<T>(normalizedVolume * radius * radius * radius);
}

/*!
 * \brief Finds the exact tetrahedron-sphere intersection volume.
 *
 * \tparam T the coordinate type
 * \param [in] tet the tetrahedron
 * \param [in] sphere the sphere
 * \return the unsigned intersection volume
 * \note This overload is available in host and device code.
 */
template <typename T>
AXOM_HOST_DEVICE T intersection_volume(const Tetrahedron<T, 3>& tet, const Sphere<T, 3>& sphere)
{
  return intersection_volume(sphere, tet);
}

/*!
 * \brief Finds the absolute (unsigned) intersection volume between
 *        a hexahedron and a tetrahedron
 *
 * \param [in] hex The hexahedron
 * \param [in] tet The tetrahedron
 * \param [in] eps The tolerance for determining the intersection
 * \param [in] tryFixOrientation If true, takes each shape with a negative
 *             signed volume and swaps the order of some vertices in that
 *             shape to try to obtain a nonnegative signed volume.
 *             Defaults to false.
 *
 * \return Intersection volume between the hexahedron and tetrahedron
 *
 * \warning tryFixOrientation flag does not guarantee the shapes' vertex orders
 *          will be valid. It is the responsiblity of the caller to pass
 *          shapes with a valid vertex order. Otherwise, if the shapes have
 *          invalid vertex orders, the returned volume may be zero
 *          and/or unexpected.
 *
 * \warning If tryFixOrientation flag is false and some of the shapes have
 *          a negative signed volume, the returned volume of intersection
 *          may be zero and/or unexpected.
 *
 */
template <typename T>
AXOM_HOST_DEVICE T intersection_volume(const Hexahedron<T, 3>& hex,
                                       const Tetrahedron<T, 3>& tet,
                                       double eps = 1.e-10,
                                       bool tryFixOrientation = false)
{
  return clip(hex, tet, eps, tryFixOrientation).volume();
}

/*!
 * \brief Finds the absolute (unsigned) intersection volume between
 *        a tetrahedron and a hexahedron
 *
 * \param [in] hex The tetrahedron
 * \param [in] tet The hexahedron
 * \param [in] eps The tolerance for determining the intersection
 * \param [in] tryFixOrientation If true, takes each shape with a negative
 *             signed volume and swaps the order of some vertices in that
 *             shape to try to obtain a nonnegative signed volume.
 *             Defaults to false.
 *
 * \return Intersection volume between the tetrahedron and hexahedron
 *
 * \warning tryFixOrientation flag does not guarantee the shapes' vertex orders
 *          will be valid. It is the responsiblity of the caller to pass
 *          shapes with a valid vertex order. Otherwise, if the shapes have
 *          invalid vertex orders, the returned volume may be zero
 *          and/or unexpected.
 *
 * \warning If tryFixOrientation flag is false and some of the shapes have
 *          a negative signed volume, the returned volume of intersection
 *          may be zero and/or unexpected.
 *
 */
template <typename T>
AXOM_HOST_DEVICE T intersection_volume(const Tetrahedron<T, 3>& tet,
                                       const Hexahedron<T, 3>& hex,
                                       double eps = 1.e-10,
                                       bool tryFixOrientation = false)
{
  return intersection_volume(hex, tet, eps, tryFixOrientation);
}

/*!
 * \brief Finds the absolute (unsigned) intersection volume between
 *        a octahedron and a tetrahedron
 *
 * \param [in] oct The octahedron
 * \param [in] tet The tetrahedron
 * \param [in] eps The tolerance for determining the intersection
 * \param [in] tryFixOrientation If true, takes each shape with a negative
 *             signed volume and swaps the order of some vertices in that
 *             shape to try to obtain a nonnegative signed volume.
 *             Defaults to false.
 *
 * \return Intersection volume between the octahedron and tetrahedron
 *
 * \warning tryFixOrientation flag does not guarantee the shapes' vertex orders
 *          will be valid. It is the responsiblity of the caller to pass
 *          shapes with a valid vertex order. Otherwise, if the shapes have
 *          invalid vertex orders, the returned volume may be zero
 *          and/or unexpected.
 *
 * \warning If tryFixOrientation flag is false and some of the shapes have
 *          a negative signed volume, the returned volume of intersection
 *          may be zero and/or unexpected.
 *
 */
template <typename T>
AXOM_HOST_DEVICE T intersection_volume(const Octahedron<T, 3>& oct,
                                       const Tetrahedron<T, 3>& tet,
                                       double eps = 1.e-10,
                                       bool tryFixOrientation = false)
{
  return clip(oct, tet, eps, tryFixOrientation).volume();
}

/*!
 * \brief Finds the absolute (unsigned) intersection volume between
 *        a tetrahedron and a octahedron
 *
 * \param [in] oct The tetrahedron
 * \param [in] tet The octahedron
 * \param [in] eps The tolerance for determining the intersection
 * \param [in] tryFixOrientation If true, takes each shape with a negative
 *             signed volume and swaps the order of some vertices in that
 *             shape to try to obtain a nonnegative signed volume.
 *             Defaults to false.
 *
 * \return Intersection volume between the tetrahedron and octahedron
 *
 * \warning tryFixOrientation flag does not guarantee the shapes' vertex orders
 *          will be valid. It is the responsiblity of the caller to pass
 *          shapes with a valid vertex order. Otherwise, if the shapes have
 *          invalid vertex orders, the returned volume may be zero
 *          and/or unexpected.
 *
 * \warning If tryFixOrientation flag is false and some of the shapes have
 *          a negative signed volume, the returned volume of intersection
 *          may be zero and/or unexpected.
 *
 */
template <typename T>
AXOM_HOST_DEVICE T intersection_volume(const Tetrahedron<T, 3>& tet,
                                       const Octahedron<T, 3>& oct,
                                       double eps = 1.e-10,
                                       bool tryFixOrientation = false)
{
  return intersection_volume(oct, tet, eps, tryFixOrientation);
}

/*!
 * \brief Finds the absolute (unsigned) intersection volume between
 *        a tetrahedron and another tetrahedron
 *
 * \param [in] tet1 The tetrahedron
 * \param [in] tet2 The other tetrahedron
 * \param [in] eps The tolerance for determining the intersection
 * \param [in] tryFixOrientation If true, takes each shape with a negative
 *             signed volume and swaps the order of some vertices in that
 *             shape to try to obtain a nonnegative signed volume.
 *             Defaults to false.
 *
 * \return Intersection volume between the tetrahedra
 *
 * \tparam T The coordinate type.
 * \pre eps is nonnegative.
 * \note Clips individual boundary faces and accumulates signed tetrahedral
 *       volumes without constructing a Polyhedron or neighbor connectivity.
 *       A clipped triangular face needs at most seven vertices. The origin
 *       is tet1's first vertex, so three of its faces contribute zero volume.
 *       Co-oriented coplanar faces are counted only once.
 *
 * \warning tryFixOrientation flag does not guarantee the shapes' vertex orders
 *          will be valid. It is the responsiblity of the caller to pass
 *          shapes with a valid vertex order. Otherwise, if the shapes have
 *          invalid vertex orders, the returned volume may be zero
 *          and/or unexpected.
 *
 * \warning If tryFixOrientation flag is false and some of the shapes have
 *          a negative signed volume, the returned volume of intersection
 *          may be zero and/or unexpected.
 *
 */
template <typename T>
AXOM_HOST_DEVICE T intersection_volume(const Tetrahedron<T, 3>& tet1,
                                       const Tetrahedron<T, 3>& tet2,
                                       double eps = 1.e-10,
                                       bool tryFixOrientation = false)
{
  using PointType = Point<T, 3>;
  using VectorType = Vector<T, 3>;
  using PlaneType = Plane<T, 3>;
  using PolygonType = Polygon<T, 3, PolygonArray::Static, 7>;

  // Reject distant pairs before normalizing any face planes.
  BoundingBox<T, 3> first_box(&tet1[0], 4);
  first_box.expand(static_cast<T>(eps));
  if(!intersect(first_box, BoundingBox<T, 3>(&tet2[0], 4)))
  {
    return T {0};
  }

  // Translate before constructing planes to avoid subtracting large plane offsets.
  const PointType origin = tet1[0];
  axom::StackArray<Tetrahedron<T, 3>, 2> tets;
  for(int vertex = 0; vertex < 4; ++vertex)
  {
    tets[0][vertex] = PointType((tet1[vertex] - origin).array());
    tets[1][vertex] = PointType((tet2[vertex] - origin).array());
  }
  if(tryFixOrientation)
  {
    tets[0].checkAndFixOrientation();
    tets[1].checkAndFixOrientation();
  }
  if(tets[0].signedVolume() == 0. || tets[1].signedVolume() == 0.)
  {
    return T {0};
  }

  // These faces wind outward; clipping planes use the opposite, inward normal.
  const axom::StackArray<axom::StackArray<int, 3>, 4> faces = {
    {{{1, 2, 3}}, {{0, 3, 2}}, {{0, 1, 3}}, {{0, 2, 1}}}};
  axom::StackArray<axom::StackArray<PlaneType, 4>, 2> planes;
  for(int shape = 0; shape < 2; ++shape)
  {
    for(int face = 0; face < 4; ++face)
    {
      planes[shape][face] = make_plane(tets[shape][faces[face][0]],
                                       tets[shape][faces[face][2]],
                                       tets[shape][faces[face][1]]);
    }
  }

  axom::StackArray<bool, 2> contained = {{true, true}};
  for(int shape = 0; shape < 2; ++shape)
  {
    for(int face = 0; face < 4; ++face)
    {
      T maximum_distance = planes[1 - shape][face].signedDistance(tets[shape][0]);
      for(int vertex = 0; vertex < 4; ++vertex)
      {
        const T distance = planes[1 - shape][face].signedDistance(tets[shape][vertex]);
        maximum_distance = axom::utilities::max(maximum_distance, distance);
        contained[shape] = contained[shape] && distance >= -eps;
      }
      if(maximum_distance < -eps)
      {
        return T {0};
      }
    }
    if(contained[shape])
    {
      return static_cast<T>(tets[shape].volume());
    }
  }

  axom::StackArray<PolygonType, 2> polygons;
  T six_volume = T {0};
  for(int shape = 0; shape < 2; ++shape)
  {
    // The other three faces of tet1 contain the origin and contribute zero volume.
    const int face_count = shape == 0 ? 1 : 4;
    for(int face = 0; face < face_count; ++face)
    {
      if(shape == 1 && planes[0][0].getNormal().dot(planes[1][face].getNormal()) > T {0})
      {
        bool shared_face = true;
        for(int vertex = 0; vertex < 3; ++vertex)
        {
          shared_face = shared_face &&
            axom::utilities::abs(planes[0][0].signedDistance(tets[1][faces[face][vertex]])) <= eps;
        }
        // A co-oriented coplanar boundary belongs to tet1, not to both inputs.
        if(shared_face)
        {
          continue;
        }
      }

      polygons[0].clear();
      for(int vertex = 0; vertex < 3; ++vertex)
      {
        polygons[0].addVertex(tets[shape][faces[face][vertex]]);
      }
      int current = 0;
      for(int clip_face = 0; clip_face < 4 && polygons[current].numVertices() > 0; ++clip_face)
      {
        detail::clipPolygonPlaneSimple(polygons[current],
                                       planes[1 - shape][clip_face],
                                       eps,
                                       polygons[1 - current]);
        current = 1 - current;
      }

      // Integrate the outward-wound face as a fan of signed tetrahedra at the origin.
      const auto& polygon = polygons[current];
      const VectorType first = polygon.numVertices() > 0 ? VectorType(polygon[0]) : VectorType();
      for(int vertex = 1; vertex + 1 < polygon.numVertices(); ++vertex)
      {
        six_volume += VectorType::scalar_triple_product(first,
                                                        VectorType(polygon[vertex]),
                                                        VectorType(polygon[vertex + 1]));
      }
    }
  }
  return axom::utilities::abs(six_volume) / T {6};
}

}  // namespace primal
}  // namespace axom
