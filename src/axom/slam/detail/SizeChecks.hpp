// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/**
 * \file SizeChecks.hpp
 * \brief Internal checks for converting sizes and bounds to SLAM position types.
 *
 * The checks are active in all build types.
 * Each \a description starts the error message, for example "slam::make_range_set size".
 */

#include "axom/slam/Concepts.hpp"
#include "axom/slic.hpp"

#include <type_traits>
#include <utility>

namespace axom::slam::detail
{
/// A position type that std::in_range can test: signed, and not a character type.
template <typename T>
concept RangeCheckedPosition = PositionLike<T> && PositionValueLike<T>;

/// Convert an integer to \a Position. Reports a value that \a Position cannot represent.
template <RangeCheckedPosition Position>
Position checkedPosition(PositionValueLike auto value, const char* description)
{
  // Unary plus prints narrow integers as numbers.
  SLIC_ERROR_IF(!std::in_range<Position>(value),
                description << " (" << +value << ") is not representable by the position type.");
  return static_cast<Position>(value);
}

/// Convert a count to \a Position. Reports a negative or unrepresentable value.
template <RangeCheckedPosition Position>
Position checkedCount(PositionValueLike auto value, const char* description)
{
  SLIC_ERROR_IF(std::cmp_less(value, 0),
                description << " must be nonnegative; received " << +value << ".");
  return checkedPosition<Position>(value, description);
}

/// Return the number of positions in [lower, upper).
/// Reports reversed bounds and a count that \a Position cannot represent.
template <RangeCheckedPosition Position>
Position checkedRangeSize(Position lower, Position upper, const char* description)
{
  SLIC_ERROR_IF(upper < lower,
                description << " upper bound (" << +upper << ") is less than the lower bound ("
                            << +lower << ").");

  // The distance between signed bounds can exceed the signed maximum.
  // Keep narrow operands from promoting back to signed int during subtraction.
  using Unsigned = std::common_type_t<unsigned int, std::make_unsigned_t<Position>>;
  const Unsigned span = static_cast<Unsigned>(upper) - static_cast<Unsigned>(lower);
  SLIC_ERROR_IF(!std::in_range<Position>(span),
                description << " range from " << +lower << " to " << +upper
                            << " has more elements than the position type can represent.");
  return static_cast<Position>(span);
}
}  // namespace axom::slam::detail
