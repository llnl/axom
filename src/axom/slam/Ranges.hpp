// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/**
 * \file Ranges.hpp
 *
 * \brief Host-only integration between SLAM types and the C++20 ranges library.
 *
 * This header is intentionally excluded from axom/slam.hpp so device-facing translation units
 * do not acquire a dependency on the host standard library's ranges implementation.
 */

#include "axom/slam/RangeSet.hpp"

#include <ranges>

namespace std::ranges
{
/**
 * \brief Range iterators can outlive sets with no indirection or parent binding.
 *
 * The iterator holds a concrete copy of the set's indexing policies,
 * even for a virtual-interface RangeSet or PositionSet.
 * Indirection-backed and parent-bound sets have additional lifetime requirements.
 */
template <typename PositionType, typename ElementType, typename OffsetPolicy, typename StridingPolicy, typename InterfacePolicy>
inline constexpr bool enable_borrowed_range<
  axom::slam::GenericRangeSet<PositionType,
                              ElementType,
                              OffsetPolicy,
                              StridingPolicy,
                              axom::slam::policies::NoIndirection<PositionType, ElementType>,
                              axom::slam::policies::NoSubset,
                              InterfacePolicy>> = true;
}  // namespace std::ranges
