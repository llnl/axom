// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*!
 * \file primal_tet_intersection_volume.cpp
 * \brief Host and device regression tests for volume-only tet clipping.
 */

#include "axom/config.hpp"
#include "axom/primal.hpp"
#include "axom/core/execution/for_all.hpp"
#include "primal_tet_intersection_volume_data.hpp"

#include "gtest/gtest.h"

#include <algorithm>

namespace
{
using tet_volume_test::Point;
using tet_volume_test::Tet;

/*!
 * \brief Checks analytic cases, both argument orders, and scale invariance.
 * \param first The first tetrahedron.
 * \param second The second tetrahedron.
 * \param expected The analytic intersection volume.
 */
void checkVolume(const Tet& first, const Tet& second, double expected)
{
  for(double scale : {1.e-3, 1., 1.e3})
  {
    const auto scaled_first = tet_volume_test::transform(first, Point {}, scale);
    const auto scaled_second = tet_volume_test::transform(second, Point {}, scale);
    const double scaled_expected = expected * scale * scale * scale;
    const double tolerance = 1.e-12 * scale * scale * scale;
    EXPECT_NEAR(axom::primal::intersection_volume(scaled_first, scaled_second, 1.e-12 * scale, true),
                scaled_expected,
                tolerance);
    EXPECT_NEAR(axom::primal::intersection_volume(scaled_second, scaled_first, 1.e-12 * scale, true),
                scaled_expected,
                tolerance);
  }
}

/*!
 * \brief Checks the seven-vertex scratch bound in the selected execution space.
 *        Copies the clipped face back to the host for half-space checks.
 * \tparam ExecSpace The execution policy being tested.
 */
template <typename ExecSpace>
void checkSevenVertexFace()
{
  using Polygon = axom::primal::Polygon<double, 3, axom::primal::PolygonArray::Static, 7>;
  using Plane = axom::primal::Plane<double, 3>;
  using Vector = axom::primal::Vector<double, 3>;
  const int allocator = axom::execution_space<ExecSpace>::allocatorID();
  const axom::StackArray<Plane, 4> planes = {{Plane(Vector {1., 1., 0.}, Point {.2, 0., 0.}),
                                              Plane(Vector {-1., 0., 0.}, Point {.75, 0., 0.}),
                                              Plane(Vector {0., -1., 0.}, Point {0., .75, 0.}),
                                              Plane(Vector {-1., 1., 0.}, Point {.65, 0., 0.})}};
  axom::Array<Polygon> results(1, 1, allocator);
  const auto output = results.view();
  axom::for_all<ExecSpace>(1, [=] AXOM_HOST_DEVICE(axom::IndexType index) {
    // Keep the bounded scratch private to each thread, just as in the volume kernel.
    axom::StackArray<Polygon, 2> polygons;
    polygons[0].addVertex(Point {0., 0., 0.});
    polygons[0].addVertex(Point {1., 0., 0.});
    polygons[0].addVertex(Point {0., 1., 0.});
    for(int face = 0; face < 4; ++face)
    {
      axom::primal::detail::clipPolygonPlaneSimple(polygons[face % 2],
                                                   planes[face],
                                                   1.e-12,
                                                   polygons[1 - face % 2]);
    }
    output[index] = polygons[0];
  });
  axom::Array<Polygon> host_results(results, axom::execution_space<axom::SEQ_EXEC>::allocatorID());
  const auto& polygon = host_results[0];
  ASSERT_EQ(polygon.numVertices(), 7);
  for(int vertex = 0; vertex < polygon.numVertices(); ++vertex)
  {
    EXPECT_DOUBLE_EQ(polygon[vertex][2], 0.);
    for(const auto& plane : planes)
    {
      EXPECT_GE(plane.signedDistance(polygon[vertex]), -1.e-12);
    }
  }
}

/*!
 * \brief Checks single-precision intersection in the selected execution space.
 * \tparam ExecSpace The execution policy being tested.
 */
template <typename ExecSpace>
void checkFloatVolume()
{
  using FloatPoint = axom::primal::Point<float, 3>;
  using FloatTet = axom::primal::Tetrahedron<float, 3>;
  const FloatTet first(FloatPoint {0.f, 0.f, 0.f},
                       FloatPoint {1.f, 0.f, 0.f},
                       FloatPoint {0.f, 1.f, 0.f},
                       FloatPoint {0.f, 0.f, 1.f});
  const FloatTet second(FloatPoint {.25f, -.25f, 0.f},
                        FloatPoint {1.25f, -.25f, 0.f},
                        FloatPoint {.25f, .75f, 0.f},
                        FloatPoint {.25f, -.25f, 1.f});
  const int allocator = axom::execution_space<ExecSpace>::allocatorID();
  axom::Array<float> volumes(1, 1, allocator);
  const auto output = volumes.view();
  axom::for_all<ExecSpace>(1, [=] AXOM_HOST_DEVICE(axom::IndexType index) {
    output[index] = axom::primal::intersection_volume(first, second, 1.e-6);
  });
  axom::Array<float> host_volumes(volumes, axom::execution_space<axom::SEQ_EXEC>::allocatorID());
  EXPECT_NEAR(host_volumes[0], .75 * .75 * .75 / 6., 1.e-6);
}

/*!
 * \brief Runs mixed inputs in the selected execution space and compares with
 *        host geometric clipping. Device inputs/outputs use explicit allocators.
 *        Checks both orientation repair and the default, pre-oriented path.
 * \tparam ExecSpace The execution policy being tested.
 */
template <typename ExecSpace>
void checkPolicy()
{
  constexpr axom::IndexType random_count = 3000;
  constexpr axom::IndexType count = random_count + 8;
  auto host_pairs = tet_volume_test::makePairs(count);
  const Tet unit = host_pairs[0].first;
  const Tet partial = tet_volume_test::transform(unit, Point {.25, -.25, 0.});
  Tet inverted = partial;
  axom::utilities::swap(inverted[1], inverted[2]);
  host_pairs[random_count] = {unit, unit};
  host_pairs[random_count + 1] = {unit, inverted};
  host_pairs[random_count + 2] = {unit, tet_volume_test::transform(unit, Point {1., 0., 0.})};
  host_pairs[random_count + 3] = {
    unit,
    Tet(Point {}, Point {1., 0., 0.}, Point {0., 1., 0.}, Point {0., 0., -1.})};
  host_pairs[random_count + 4] = {
    unit,
    Tet(Point {}, Point {1., 0., 0.}, Point {0., -1., 0.}, Point {0., 0., -1.})};
  host_pairs[random_count + 5] = {
    unit,
    Tet(Point {}, Point {1., 0., 0.}, Point {0., 1., 0.}, Point {.25, .25, 0.})};
  const Point translation {1.e9, -1.e9, 1.e9};
  host_pairs[random_count + 6] = {tet_volume_test::transform(unit, translation),
                                  tet_volume_test::transform(partial, translation)};
  host_pairs[random_count + 7] = {unit, tet_volume_test::transform(unit, Point {.1, .1, .1}, .25)};
  const axom::StackArray<double, 8> analytic = {
    {1. / 6., .75 * .75 * .75 / 6., 0., 0., 0., 0., .75 * .75 * .75 / 6., 1. / 384.}};
  const int allocator = axom::execution_space<ExecSpace>::allocatorID();
  axom::Array<tet_volume_test::Pair> pairs(host_pairs, allocator);
  using VolumePair = axom::StackArray<double, 2>;
  axom::Array<VolumePair> volumes(count, count, allocator);
  const auto input = pairs.view();
  const auto output = volumes.view();
  axom::for_all<ExecSpace>(count, [=] AXOM_HOST_DEVICE(axom::IndexType index) {
    output[index][0] =
      axom::primal::intersection_volume(input[index].first, input[index].second, 1.e-10, true);
    auto first = input[index].first;
    auto second = input[index].second;
    first.checkAndFixOrientation();
    second.checkAndFixOrientation();
    output[index][1] = axom::primal::intersection_volume(first, second);
  });
  axom::Array<VolumePair> host_volumes(volumes, axom::execution_space<axom::SEQ_EXEC>::allocatorID());
  for(axom::IndexType index = 0; index < count; ++index)
  {
    SCOPED_TRACE(index);
    const auto& pair = host_pairs[index];
    const double reference = index < random_count
      ? axom::primal::clip(pair.first, pair.second, 1.e-10, true).volume()
      : analytic[index - random_count];
    const double tolerance = 1.e-10 * axom::utilities::max(pair.first.volume(), pair.second.volume());
    EXPECT_NEAR(host_volumes[index][0], reference, tolerance);
    EXPECT_NEAR(host_volumes[index][1], reference, tolerance);
    EXPECT_GE(host_volumes[index][0], 0.);
    EXPECT_LE(host_volumes[index][0],
              axom::utilities::min(pair.first.volume(), pair.second.volume()) + tolerance);
    EXPECT_NEAR(host_volumes[index][0],
                axom::primal::intersection_volume(pair.second, pair.first, 1.e-10, true),
                tolerance);
  }
  checkSevenVertexFace<ExecSpace>();
  checkFloatVolume<ExecSpace>();
}
}  // namespace

TEST(primal_tet_intersection_volume, analytic_and_contacts)
{
  const Tet unit(Point {0., 0., 0.}, Point {1., 0., 0.}, Point {0., 1., 0.}, Point {0., 0., 1.});
  checkVolume(unit, unit, 1. / 6.);
  checkVolume(unit, tet_volume_test::transform(unit, Point {.1, .1, .1}, .25), 1. / 384.);
  checkVolume(unit, tet_volume_test::transform(unit, Point {.25, 0., 0.}), .75 * .75 * .75 / 6.);
  checkVolume(unit, tet_volume_test::transform(unit, Point {.25, -.25, 0.}), .75 * .75 * .75 / 6.);
  checkVolume(unit, tet_volume_test::transform(unit, Point {2., 0., 0.}), 0.);
  checkVolume(unit, tet_volume_test::transform(unit, Point {1., 0., 0.}), 0.);
  checkVolume(unit, Tet(Point {}, Point {1., 0., 0.}, Point {0., 1., 0.}, Point {0., 0., -1.}), 0.);
  checkVolume(unit, Tet(Point {}, Point {1., 0., 0.}, Point {0., -1., 0.}, Point {0., 0., -1.}), 0.);
  checkVolume(unit, Tet(Point {}, Point {1., 0., 0.}, Point {0., 1., 0.}, Point {.25, .25, 0.}), 0.);
}

TEST(primal_tet_intersection_volume, orientation_and_translation)
{
  const Tet unit(Point {0., 0., 0.}, Point {1., 0., 0.}, Point {0., 1., 0.}, Point {0., 0., 1.});
  const Tet other = tet_volume_test::transform(unit, Point {.25, -.25, 0.});
  axom::StackArray<int, 4> order = {{0, 1, 2, 3}};
  do
  {
    const Tet permuted(unit[order[0]], unit[order[1]], unit[order[2]], unit[order[3]]);
    checkVolume(permuted, other, .75 * .75 * .75 / 6.);
  } while(std::next_permutation(order.begin(), order.end()));
  for(double offset : {1.e6, 1.e9, -1.e9})
  {
    const Point translation {offset, -offset, offset};
    EXPECT_NEAR(axom::primal::intersection_volume(tet_volume_test::transform(unit, translation),
                                                  tet_volume_test::transform(other, translation)),
                .75 * .75 * .75 / 6.,
                1.e-12);
  }
}

TEST(primal_tet_intersection_volume, sequential) { checkPolicy<axom::SEQ_EXEC>(); }

TEST(primal_tet_intersection_volume, seven_vertex_face) { checkSevenVertexFace<axom::SEQ_EXEC>(); }

TEST(primal_tet_intersection_volume, float_coordinates) { checkFloatVolume<axom::SEQ_EXEC>(); }

#if defined(AXOM_USE_RAJA) && defined(AXOM_USE_UMPIRE)
  #if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
TEST(primal_tet_intersection_volume, openmp) { checkPolicy<axom::OMP_EXEC>(); }
  #endif
  #if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
TEST(primal_tet_intersection_volume, cuda) { checkPolicy<axom::CUDA_EXEC<256>>(); }
  #endif
  #if defined(AXOM_RUNTIME_POLICY_USE_HIP)
TEST(primal_tet_intersection_volume, hip) { checkPolicy<axom::HIP_EXEC<256>>(); }
  #endif
#endif
