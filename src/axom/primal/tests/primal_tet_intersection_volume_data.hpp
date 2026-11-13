// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/*!
 * \file primal_tet_intersection_volume_data.hpp
 * \brief Shared deterministic inputs for tet intersection tests and timings.
 */

#include "axom/core/Array.hpp"
#include "axom/primal/geometry/Tetrahedron.hpp"

#include <random>

namespace tet_volume_test
{
using Point = axom::primal::Point<double, 3>;
using Tet = axom::primal::Tetrahedron<double, 3>;

/// \brief A pair of tetrahedra, suitable for copying to device memory.
struct Pair
{
  Tet first;
  Tet second;
};

/*!
 * \brief Constructs a translated, uniformly scaled tetrahedron.
 * \param tet The input tetrahedron.
 * \param translation The translation applied after scaling.
 * \param scale The coordinate scale.
 * \return The transformed tetrahedron.
 */
inline Tet transform(const Tet& tet, const Point& translation, double scale = 1.)
{
  Tet result;
  for(int vertex = 0; vertex < 4; ++vertex)
  {
    result[vertex] = Point(tet[vertex].array() * scale + translation.array());
  }
  return result;
}

/*!
 * \brief Generates reproducible miss, containment, partial, coplanar, random,
 *        or sliver inputs. Random-number generation is host-only.
 * \param count The number of pairs.
 * \param category Input family, from zero through five; negative selects a mix.
 * \return Host-resident pairs with positive orientation.
 */
inline axom::Array<Pair> makePairs(axom::IndexType count, int category = -1)
{
  axom::Array<Pair> pairs(count, count);
  std::mt19937 generator(1947);
  std::uniform_real_distribution<double> random(0., 1.);
  const Tet unit(Point {0., 0., 0.}, Point {1., 0., 0.}, Point {0., 1., 0.}, Point {0., 0., 1.});
  for(axom::IndexType index = 0; index < count; ++index)
  {
    auto& pair = pairs[index];
    pair.first = unit;
    const double shift = .125 + .25 * random(generator);
    const int family = category < 0 ? index % 6 : category;
    switch(family)
    {
    case 0:
      pair.second = transform(unit, Point {2. + shift, 0., 0.});
      break;
    case 1:
      pair.second = transform(unit, Point {.1, .1, .1}, shift);
      break;
    case 2:
      pair.second = transform(unit, Point {shift, 0., 0.});
      break;
    case 3:
      pair.second = transform(unit, Point {shift, -shift, 0.});
      break;
    case 4:
      for(int vertex = 0; vertex < 4; ++vertex)
      {
        pair.first[vertex] = Point {1.8 * random(generator) - .6,
                                    1.8 * random(generator) - .6,
                                    1.8 * random(generator) - .6};
        pair.second[vertex] = Point {1.8 * random(generator) - .6,
                                     1.8 * random(generator) - .6,
                                     1.8 * random(generator) - .6};
      }
      break;
    default:
      pair.first[3][2] = 1.e-6;
      pair.second = transform(pair.first, Point {shift, 0., 0.});
      break;
    }
    pair.first.checkAndFixOrientation();
    pair.second.checkAndFixOrientation();
  }
  return pairs;
}
}  // namespace tet_volume_test
