// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/**
 * \file slam_make_helpers.cpp
 *
 * \brief Unit tests for the make* set/relation construction helpers,
 *        which deduce a SLAM type's full policy stack from a buffer or range.
 */

#include "gtest/gtest.h"

#include "axom/slic.hpp"
#include "axom/core/Array.hpp"
#include "axom/slam/SetBuilders.hpp"
#include "axom/slam/RelationBuilders.hpp"
#include "axom/slam/MapBuilders.hpp"
#include "axom/slam/ModularInt.hpp"
#include "axom/slam/policies/IndirectionPolicies.hpp"
#include "axom/slam/policies/StridePolicies.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <type_traits>
#include <vector>

namespace
{
namespace slam = axom::slam;
using Pos = slam::DefaultPositionType;

struct Handle
{
  explicit Handle(int value) : id(value) { }
  Handle(const Handle&) = delete;
  Handle(Handle&&) = delete;
  int id;
};

struct NonPositionElement
{ };

enum UnscopedCount
{
  EIGHT = 8
};

struct ConvertsToInt
{
  operator int() const { return 3; }
};

template <typename Position, typename Element, typename... Args>
concept CanMakeRangeSet =
  requires(Args... args) { slam::make_range_set<Position, Element>(args...); };

template <typename Position, typename Buffer, typename... Args>
concept CanMakeIndirectSet =
  requires(Buffer& buffer, Args... args) { slam::make_indirection_set<Position>(buffer, args...); };

// Unsigned counts are valid even though iterator positions must be signed.
static_assert(CanMakeRangeSet<Pos, Pos, std::size_t>);
static_assert(CanMakeRangeSet<int, Handle, int, unsigned>);
static_assert(!CanMakeRangeSet<unsigned, Pos, int>);
static_assert(!CanMakeRangeSet<const Pos, Pos, int>);
static_assert(!CanMakeRangeSet<Pos, Pos, bool>);
static_assert(!CanMakeRangeSet<Pos, Pos, double>);
static_assert(!CanMakeRangeSet<Pos, Pos, bool, int>);
static_assert(!CanMakeRangeSet<Pos, Pos, int, double>);
static_assert(!CanMakeRangeSet<Pos, NonPositionElement, int>);
static_assert(!CanMakeRangeSet<Pos, NonPositionElement, int, int>);
static_assert(!CanMakeRangeSet<Pos, const Pos&, int>);

static_assert(CanMakeIndirectSet<Pos, std::vector<NonPositionElement>>);
static_assert(!CanMakeIndirectSet<Pos, std::vector<bool>>);
static_assert(!CanMakeIndirectSet<unsigned, std::vector<int>>);
static_assert(!CanMakeIndirectSet<double, axom::ArrayView<int>>);
static_assert(!CanMakeIndirectSet<bool, axom::Array<int>>);
static_assert(CanMakeIndirectSet<Pos, int*, std::size_t>);
static_assert(!CanMakeIndirectSet<Pos, int*, bool>);
static_assert(!CanMakeIndirectSet<Pos, int*, double>);

// Sizes and bounds are statically typed integers, so each value can be checked
// against the position type. Callers convert other values explicitly.
static_assert(CanMakeRangeSet<Pos, Pos, signed char>);
static_assert(CanMakeRangeSet<Pos, Pos, unsigned char, long long>);
static_assert(!CanMakeRangeSet<Pos, Pos, char>);
static_assert(!CanMakeRangeSet<Pos, Pos, wchar_t>);
static_assert(!CanMakeRangeSet<Pos, Pos, int, char32_t>);
static_assert(!CanMakeRangeSet<Pos, Pos, UnscopedCount>);
static_assert(!CanMakeRangeSet<Pos, Pos, int, UnscopedCount>);
static_assert(!CanMakeRangeSet<Pos, Pos, ConvertsToInt>);
static_assert(!CanMakeRangeSet<Pos, Pos, slam::ModularInt<>>);
static_assert(CanMakeIndirectSet<Pos, int*, signed char>);
static_assert(!CanMakeIndirectSet<Pos, int*, char>);
static_assert(!CanMakeIndirectSet<Pos, int*, UnscopedCount>);
static_assert(!CanMakeIndirectSet<Pos, int*, ConvertsToInt>);

// The factories check values against the position type, which excludes character types.
static_assert(CanMakeRangeSet<signed char, int, int>);
static_assert(!CanMakeRangeSet<char, int, int>);
static_assert(!CanMakeRangeSet<wchar_t, int, int, int>);
static_assert(CanMakeIndirectSet<signed char, std::vector<int>>);
static_assert(!CanMakeIndirectSet<char, std::vector<int>>);
static_assert(!CanMakeIndirectSet<char, axom::ArrayView<int>>);
static_assert(!CanMakeIndirectSet<char, int*, int>);
}  // anonymous namespace

TEST(slam_make_helpers, make_range_set_size)
{
  auto s = slam::make_range_set(5);
  EXPECT_EQ(s.size(), 5);
  EXPECT_EQ(s[0], 0);
  EXPECT_EQ(s[4], 4);

  static_assert(std::is_same_v<typename decltype(s)::PositionType, Pos>,
                "make_range_set uses DefaultPositionType by default");
  static_assert(std::is_same_v<typename decltype(s)::ElementType, slam::DefaultElementType>,
                "make_range_set uses DefaultElementType by default");

  // The deduced type is the blessed RangeSet alias.
  static_assert(std::is_same_v<decltype(s), slam::RangeSet<Pos, slam::DefaultElementType>>,
                "make_range_set(size) yields RangeSet");
}

TEST(slam_make_helpers, make_range_set_bounds)
{
  auto s = slam::make_range_set(3, 8);
  EXPECT_EQ(s.size(), 5);
  EXPECT_EQ(s[0], 3);
  EXPECT_EQ(s[4], 7);

  static_assert(std::is_same_v<typename decltype(s)::PositionType, Pos>,
                "make_range_set(lower, upper) uses DefaultPositionType by default");
}

TEST(slam_make_helpers, make_range_set_explicit_position_type)
{
  auto s = slam::make_range_set<std::int64_t>(5);
  static_assert(std::is_same_v<typename decltype(s)::PositionType, std::int64_t>,
                "explicit PosType flows through make_range_set");
  EXPECT_EQ(s.size(), 5);
}

TEST(slam_make_helpers, explicit_conversions_supply_integer_arguments)
{
  EXPECT_EQ(8, slam::make_range_set(static_cast<int>(EIGHT)).size());
  EXPECT_EQ(3, slam::make_range_set(static_cast<int>(ConvertsToInt {})).size());

  const slam::ModularInt<> wrapped(7, 5);
  const auto tail = slam::make_range_set(static_cast<int>(wrapped), 5);
  ASSERT_EQ(3, tail.size());
  EXPECT_EQ(2, tail[0]);
}

TEST(slam_make_helpers, sizes_and_bounds_at_position_limits)
{
  using Small = std::int16_t;
  constexpr Small lo = std::numeric_limits<Small>::lowest();
  constexpr Small hi = std::numeric_limits<Small>::max();

  EXPECT_EQ(hi, slam::make_range_set<Small>(std::size_t {32767}).size());
  EXPECT_TRUE(slam::make_range_set<Small>(lo, lo).empty());
  EXPECT_TRUE(slam::make_range_set<Small>(hi, hi).empty());

  // The largest representable range can start at the lowest position.
  const auto negative = slam::make_range_set<Small, int>(lo, -1);
  ASSERT_EQ(hi, negative.size());
  EXPECT_TRUE(negative.isValid());
  EXPECT_EQ(lo, negative[0]);
  EXPECT_EQ(-2, negative[hi - 1]);

  const auto nonnegative = slam::make_range_set<Small, int>(0u, 32767ull);
  ASSERT_EQ(hi, nonnegative.size());
  EXPECT_EQ(hi - 1, nonnegative[hi - 1]);

  int data[2] {4, 9};
  const auto pair = slam::make_indirection_set<Small>(data, static_cast<unsigned char>(2));
  ASSERT_EQ(2, pair.size());
  EXPECT_EQ(9, pair[1]);
}

// SLIC_ERROR_IF is active in all build types.
TEST(slam_make_helpers, invalid_sizes_and_bounds_are_reported)
{
  using Small = std::int16_t;
  using axom::slic::SlicAbortException;
  int data[2] {};

  axom::slic::ScopedAbortToThrow abort_guard;

  // Sizes must be nonnegative and representable.
  EXPECT_THROW(slam::make_range_set(-1), SlicAbortException);
  EXPECT_THROW(slam::make_range_set<Small>(32768), SlicAbortException);
  EXPECT_THROW(slam::make_range_set<std::int32_t>(std::uint64_t {1} << 32), SlicAbortException);
  EXPECT_THROW(slam::make_indirection_set(data, -1), SlicAbortException);
  EXPECT_THROW(slam::make_indirection_set<Small>(data, 40000u), SlicAbortException);

  // A buffer can hold more elements than the position type can index.
  std::vector<int> large(40000);
  axom::Array<int> largeArray(40000);
  EXPECT_THROW(slam::make_indirection_set<Small>(large), SlicAbortException);
  EXPECT_THROW(slam::make_indirection_set<Small>(largeArray), SlicAbortException);
  EXPECT_THROW(slam::make_indirection_set<Small>(largeArray.view()), SlicAbortException);

  // Each bound must be representable, even when their difference is.
  EXPECT_THROW(slam::make_range_set<Small>(-40000, -39999), SlicAbortException);
  EXPECT_THROW(slam::make_range_set<Small>(39999u, 40000u), SlicAbortException);

  // The bounds must be ordered and the number of elements must be representable.
  EXPECT_THROW(slam::make_range_set(3, 2), SlicAbortException);
  EXPECT_THROW(slam::make_range_set<Small>(-1, 32767), SlicAbortException);
  EXPECT_THROW(slam::make_range_set<Small>(-32768, 32767), SlicAbortException);
}

TEST(slam_make_helpers, range_elements_are_constructed_from_positions)
{
  const auto ids = slam::make_range_set<int, Handle>(-2, 1u);
  static_assert(slam::IterableSetLike<decltype(ids)>);
  static_assert(!slam::detail::YieldsValue<const Handle&, Handle>);
  ASSERT_EQ(3, ids.size());
  EXPECT_EQ(-2, ids.at(0).id);
  EXPECT_EQ(0, ids[2].id);
  EXPECT_EQ(-1, ids.begin()[1].id);

  // Each iteration initializes the element directly from a position.
  int next = 0;
  for(auto handle : slam::make_range_set<int, Handle>(3))
  {
    EXPECT_EQ(next, handle.id);
    ++next;
  }
  EXPECT_EQ(3, next);
  EXPECT_TRUE((slam::make_range_set<int, Handle>(0u).empty()));
  EXPECT_TRUE(slam::make_range_set(4, 4u).empty());
}

TEST(slam_make_helpers, range_elements_can_be_scoped_enums)
{
  enum class Axis : int
  {
    X,
    Y,
    Z
  };

  static_assert(CanMakeRangeSet<int, Axis, int>);
  static_assert(CanMakeRangeSet<int, Axis, int, unsigned>);
  static_assert(!CanMakeRangeSet<int, Axis, Axis, Axis>);

  const auto axes = slam::make_range_set<int, Axis>(3);
  ASSERT_EQ(3, axes.size());
  EXPECT_EQ(Axis::X, axes[0]);
  EXPECT_EQ(Axis::Z, axes.at(2));

  const auto subset = slam::make_range_set<int, Axis>(1, 3u);
  ASSERT_EQ(2, subset.size());
  EXPECT_EQ(Axis::Y, *subset.begin());
  EXPECT_EQ(Axis::Z, subset[1]);
}

TEST(slam_make_helpers, explicit_buffer_types_preserve_external_storage)
{
  using Position = std::int32_t;
  std::vector<NonPositionElement> elements(2);
  auto vector_set = slam::make_indirection_set<Position, NonPositionElement>(elements);
  EXPECT_EQ(&elements[1], &vector_set[1]);

  axom::Array<double> data {1., 2.};
  auto array_set = slam::make_indirection_set<Position, double>(data);
  auto view_set = slam::make_indirection_set<Position, double>(data.view());
  auto raw_set = slam::make_indirection_set<Position, double>(data.data(), std::size_t {2});
  static_assert(std::is_same_v<decltype(array_set), slam::ArrayViewIndirectionSet<Position, double>>);
  static_assert(std::is_same_v<decltype(view_set), decltype(array_set)>);
  static_assert(std::is_same_v<decltype(raw_set), slam::CArrayIndirectionSet<Position, double>>);
  EXPECT_EQ(&data[1], &array_set[1]);
  EXPECT_EQ(&data[1], &view_set[1]);
  EXPECT_EQ(&data[1], &raw_set[1]);
}

TEST(slam_make_helpers, make_array_view_set_deduces_element_type)
{
  axom::Array<double> data {10., 20., 30., 40.};
  axom::ArrayView<double> view = data.view();

  auto s = slam::make_indirection_set(view);

  // Element type double was deduced from the view.
  static_assert(std::is_same_v<decltype(s), slam::ArrayViewIndirectionSet<Pos, double>>,
                "make_indirection_set(ArrayView) deduces ArrayViewIndirectionSet<.., double>");
  static_assert(std::is_same_v<typename decltype(s)::PositionType, Pos>,
                "make_indirection_set(ArrayView) uses DefaultPositionType by default");

  ASSERT_EQ(s.size(), 4);
  EXPECT_TRUE(s.isValid());
  EXPECT_DOUBLE_EQ(s[0], 10.0);
  EXPECT_DOUBLE_EQ(s[3], 40.0);
}

TEST(slam_make_helpers, make_vector_set_deduces_element_type)
{
  std::vector<int> vec {7, 8, 9};
  auto s = slam::make_indirection_set(vec);

  static_assert(std::is_same_v<decltype(s), slam::VectorIndirectionSet<Pos, int>>,
                "make_indirection_set(vector) deduces VectorIndirectionSet<.., int>");
  static_assert(std::is_same_v<typename decltype(s)::PositionType, Pos>,
                "make_indirection_set(vector) uses DefaultPositionType by default");

  ASSERT_EQ(s.size(), 3);
  EXPECT_TRUE(s.isValid());
  EXPECT_EQ(s[0], 7);
  EXPECT_EQ(s[2], 9);
}

TEST(slam_make_helpers, make_array_set_deduces_element_type)
{
  axom::Array<double> data {1.0, 2.0, 3.0};
  auto s = slam::make_indirection_set(data);

  static_assert(std::is_same_v<decltype(s), slam::ArrayViewIndirectionSet<Pos, double>>,
                "make_indirection_set(Array) deduces ArrayViewIndirectionSet<.., double>");
  static_assert(std::is_same_v<typename decltype(s)::PositionType, Pos>,
                "make_indirection_set(Array) uses DefaultPositionType by default");

  ASSERT_EQ(s.size(), 3);
  EXPECT_TRUE(s.isValid());
  EXPECT_DOUBLE_EQ(s[0], 1.0);
  EXPECT_DOUBLE_EQ(s[2], 3.0);

  data[1] = 20.0;
  EXPECT_DOUBLE_EQ(s[1], 20.0);

  s[2] = 30.0;
  EXPECT_DOUBLE_EQ(data[2], 30.0);
}

TEST(slam_make_helpers, make_multidimensional_array_set_uses_flat_storage)
{
  const axom::StackArray<axom::IndexType, 2> shape {2, 3};
  axom::Array<int, 2> data(shape);

  for(axom::IndexType i = 0; i < data.size(); ++i)
  {
    data.flatIndex(i) = static_cast<int>(10 + i);
  }

  auto s = slam::make_indirection_set(data);

  static_assert(std::is_same_v<decltype(s), slam::ArrayViewIndirectionSet<Pos, int>>,
                "multidimensional Array helper returns flat ArrayViewIndirectionSet");

  ASSERT_EQ(s.size(), 6);
  EXPECT_TRUE(s.isValid());
  EXPECT_EQ(s[0], 10);
  EXPECT_EQ(s[4], data.flatIndex(4));

  s[5] = 42;
  EXPECT_EQ(data.flatIndex(5), 42);
}

TEST(slam_make_helpers, make_carray_set)
{
  int data[3] = {2, 4, 6};
  auto s = slam::make_indirection_set(data, 3);

  static_assert(std::is_same_v<decltype(s), slam::CArrayIndirectionSet<Pos, int>>,
                "make_indirection_set(C array) deduces CArrayIndirectionSet<.., int>");
  static_assert(std::is_same_v<typename decltype(s)::PositionType, Pos>,
                "make_indirection_set(C array) uses DefaultPositionType by default");

  ASSERT_EQ(s.size(), 3);
  EXPECT_TRUE(s.isValid());
  EXPECT_EQ(s[1], 4);
}

TEST(slam_make_helpers, make_array_view_set_explicit_position_type)
{
  axom::Array<float> data {1.5f, 2.5f};
  auto view = data.view();

  // Position type can be supplied explicitly as the leading template argument.
  auto s = slam::make_indirection_set<std::int64_t>(view);
  static_assert(std::is_same_v<decltype(s), slam::ArrayViewIndirectionSet<std::int64_t, float>>,
                "explicit PosType flows through");
  EXPECT_EQ(s.size(), 2);
}

TEST(slam_make_helpers, make_variable_relation)
{
  // from-set of 3 elements, to-set of 5 elements.
  auto fromSet = slam::make_range_set(3);
  auto toSet = slam::make_range_set(5);

  // CSR layout: element 0 -> {1,2}, element 1 -> {3}, element 2 -> {0,4}
  std::vector<Pos> begins {0, 2, 3, 5};  // size == fromSet.size() + 1
  std::vector<Pos> indices {1, 2, 3, 0, 4};

  auto rel = slam::make_variable_relation(&fromSet, &toSet, begins, indices);

  EXPECT_TRUE(rel.isValid());
  EXPECT_EQ(rel.size(0), 2);
  EXPECT_EQ(rel.size(1), 1);
  EXPECT_EQ(rel.size(2), 2);

  // Spot-check the related indices for from-element 2.
  auto rel2 = rel[2];
  ASSERT_EQ(rel2.size(), 2);
  EXPECT_EQ(rel2[0], 0);
  EXPECT_EQ(rel2[1], 4);
}

TEST(slam_make_helpers, make_variable_relation_carray_buffers)
{
  auto fromSet = slam::make_range_set(3);
  auto toSet = slam::make_range_set(5);

  Pos begins[4] = {0, 2, 3, 5};
  Pos indices[5] = {1, 2, 3, 0, 4};

  auto rel = slam::make_variable_relation(&fromSet, &toSet, begins, Pos {4}, indices, Pos {5});

  static_assert(std::is_same_v<typename decltype(rel)::CardinalityPolicy::BeginsIndirectionPolicy,
                               slam::policies::CArrayIndirection<Pos, Pos>>,
                "raw-pointer begins remain C-array backed");
  static_assert(std::is_same_v<typename decltype(rel)::IndicesIndirectionPolicy,
                               slam::policies::CArrayIndirection<Pos, Pos>>,
                "raw-pointer indices remain C-array backed");

  EXPECT_TRUE(rel.isValid());
  EXPECT_EQ(rel.size(0), 2);
  EXPECT_EQ(rel.size(1), 1);
  EXPECT_EQ(rel.size(2), 2);

  auto rel0 = rel[0];
  ASSERT_EQ(rel0.size(), 2);
  EXPECT_EQ(rel0[0], 1);
  EXPECT_EQ(rel0[1], 2);
}

TEST(slam_make_helpers, make_variable_relation_carray_rejects_short_begins_size)
{
  auto fromSet = slam::make_range_set(3);
  auto toSet = slam::make_range_set(5);

  // begins claims 3 offsets for a size-3 from-set, but needs 4
  // make_variable_relation asserts this invariant when Slic debug macros are enabled.
  Pos begins[4] = {0, 2, 3, 3};
  Pos indices[3] = {1, 2, 3};

#if AXOM_SLIC_DEBUG_MACROS_ENABLED
  axom::slic::ScopedAbortToThrow abort_guard;
  EXPECT_THROW(slam::make_variable_relation(&fromSet, &toSet, begins, Pos {3}, indices, Pos {3}),
               axom::slic::SlicAbortException);
#else
  auto rel = slam::make_variable_relation(&fromSet, &toSet, begins, Pos {3}, indices, Pos {3});
  EXPECT_FALSE(rel.isValid());
#endif
}

TEST(slam_make_helpers, make_constant_relation_rejects_undersized_indices)
{
#if AXOM_SLIC_DEBUG_MACROS_ENABLED
  auto fromSet = slam::make_range_set(3);
  auto toSet = slam::make_range_set(5);

  // A stride-2 constant relation over a size-3 from-set needs 6 indices but we supply 4 here.
  Pos indices[4] = {0, 1, 2, 3};

  axom::slic::ScopedAbortToThrow abort_guard;
  EXPECT_THROW(slam::make_constant_relation(&fromSet, &toSet, Pos {2}, indices, Pos {4}),
               axom::slic::SlicAbortException);
#else
  SLIC_INFO("Skipped constant-relation size assertion check in release mode.");
#endif
}

TEST(slam_make_helpers, make_variable_relation_axom_array_buffers)
{
  auto fromSet = slam::make_range_set(3);
  auto toSet = slam::make_range_set(5);

  axom::Array<Pos> begins {0, 2, 3, 5};
  axom::Array<Pos> indices {1, 2, 3, 0, 4};

  auto rel = slam::make_variable_relation(&fromSet, &toSet, begins, indices);

  EXPECT_TRUE(rel.isValid());
  EXPECT_EQ(rel.size(0), 2);
  EXPECT_EQ(rel.size(1), 1);
  EXPECT_EQ(rel.size(2), 2);
}

TEST(slam_make_helpers, make_variable_relation_indices_are_to_set_positions)
{
  // toSet has element type != position type; relation indices should still be positions.
  auto fromSet = slam::make_range_set(2);

  axom::Array<double> values {10., 20., 30.};
  auto toSet = slam::make_indirection_set(values.view());  // ArrayViewIndirectionSet<Pos, double>

  std::vector<Pos> begins {0, 2, 3};
  std::vector<Pos> indices {0, 2, 1};  // positions into toSet

  auto rel = slam::make_variable_relation(&fromSet, &toSet, begins, indices);

  static_assert(std::is_same_v<typename decltype(rel)::SetElement, Pos>,
                "relation element type defaults to ToSet::PositionType");

  auto r0 = rel[0];
  ASSERT_EQ(r0.size(), 2);
  EXPECT_DOUBLE_EQ(toSet[r0[0]], 10.0);
  EXPECT_DOUBLE_EQ(toSet[r0[1]], 30.0);
}

TEST(slam_make_helpers, make_constant_relation_runtime_stride)
{
  auto fromSet = slam::make_range_set(3);
  auto toSet = slam::make_range_set(5);

  //from { 0 -> {1,2}; 1 -> {3,4}; from 2 -> {0,2} }
  std::vector<Pos> indices {1, 2, 3, 4, 0, 2};

  auto rel = slam::make_constant_relation(&fromSet, &toSet, Pos {2}, indices);

  EXPECT_TRUE(rel.isValid());
  EXPECT_EQ(rel.size(0), 2);
  EXPECT_EQ(rel.size(1), 2);
  EXPECT_EQ(rel.size(2), 2);

  auto r1 = rel[1];
  ASSERT_EQ(r1.size(), 2);
  EXPECT_EQ(r1[0], 3);
  EXPECT_EQ(r1[1], 4);
}

TEST(slam_make_helpers, make_constant_relation_runtime_stride_array_view)
{
  auto fromSet = slam::make_range_set(2);
  auto toSet = slam::make_range_set(5);

  axom::Array<Pos> indices {0, 4, 1, 3};
  auto rel = slam::make_constant_relation(&fromSet, &toSet, Pos {2}, indices.view());

  EXPECT_TRUE(rel.isValid());
  EXPECT_EQ(rel.size(0), 2);
  EXPECT_EQ(rel.size(1), 2);
}

TEST(slam_make_helpers, make_constant_relation_compile_time_stride)
{
  auto fromSet = slam::make_range_set(2);
  auto toSet = slam::make_range_set(5);

  Pos indices[4] = {0, 4, 1, 3};

  auto rel = slam::make_constant_relation_ct<2>(&fromSet, &toSet, indices, Pos {4});

  EXPECT_TRUE(rel.isValid());
  EXPECT_EQ(rel.size(0), 2);
  EXPECT_EQ(rel.size(1), 2);

  auto r0 = rel[0];
  ASSERT_EQ(r0.size(), 2);
  EXPECT_EQ(r0[0], 0);
  EXPECT_EQ(r0[1], 4);
}

TEST(slam_make_helpers, make_constant_relation_compile_time_stride_vector_backed)
{
  auto fromSet = slam::make_range_set(2);
  auto toSet = slam::make_range_set(5);

  std::vector<Pos> indices {0, 4, 1, 3};
  auto rel = slam::make_constant_relation_ct<2>(&fromSet, &toSet, indices);

  static_assert(std::is_same_v<typename decltype(rel)::IndicesIndirectionPolicy,
                               slam::policies::STLVectorIndirection<Pos, Pos>>,
                "make_constant_relation_ct(vector) keeps STLVectorIndirection backing");

  EXPECT_TRUE(rel.isValid());
  EXPECT_EQ(rel.size(0), 2);
  EXPECT_EQ(rel.size(1), 2);

  auto r1 = rel[1];
  ASSERT_EQ(r1.size(), 2);
  EXPECT_EQ(r1[0], 1);
  EXPECT_EQ(r1[1], 3);
}

TEST(slam_make_helpers, make_constant_relation_compile_time_stride_axom_array_backed)
{
  auto fromSet = slam::make_range_set(2);
  auto toSet = slam::make_range_set(5);

  axom::Array<Pos> indices {0, 4, 1, 3};
  auto rel = slam::make_constant_relation_ct<2>(&fromSet, &toSet, indices);

  static_assert(std::is_same_v<typename decltype(rel)::IndicesIndirectionPolicy,
                               slam::policies::ArrayIndirection<Pos, Pos>>,
                "make_constant_relation_ct(axom::Array) keeps ArrayIndirection backing");

  EXPECT_TRUE(rel.isValid());
  EXPECT_EQ(rel.size(0), 2);
  EXPECT_EQ(rel.size(1), 2);

  auto r0 = rel[0];
  ASSERT_EQ(r0.size(), 2);
  EXPECT_EQ(r0[0], 0);
  EXPECT_EQ(r0[1], 4);
}

TEST(slam_make_helpers, make_constant_relation_runtime_stride_carray)
{
  // tests make_constant_relation helper function for C-style arrays

  auto fromSet = slam::make_range_set(3);
  auto toSet = slam::make_range_set(5);

  // from { 0 -> {1,2}; 1 -> {3,4}; 2 -> {0,2} }
  Pos indices[6] = {1, 2, 3, 4, 0, 2};

  // C-array backing: raw pointer + element count.
  auto rel = slam::make_constant_relation(&fromSet, &toSet, Pos {2}, indices, Pos {6});

  EXPECT_TRUE(rel.isValid());
  EXPECT_EQ(rel.size(0), 2);
  EXPECT_EQ(rel.size(1), 2);
  EXPECT_EQ(rel.size(2), 2);

  auto r2 = rel[2];
  ASSERT_EQ(r2.size(), 2);
  EXPECT_EQ(r2[0], 0);
  EXPECT_EQ(r2[1], 2);
}

TEST(slam_make_helpers, make_constant_relation_runtime_stride_axom_array)
{
  // tests make_constant_relation helper function for axom::Array

  auto fromSet = slam::make_range_set(3);
  auto toSet = slam::make_range_set(5);

  // from { 0 -> {1,2}; 1 -> {3,4}; 2 -> {0,2} }
  axom::Array<Pos> indices {1, 2, 3, 4, 0, 2};

  // axom::Array backing (by reference, distinct from the ArrayView overload).
  auto rel = slam::make_constant_relation(&fromSet, &toSet, Pos {2}, indices);

  EXPECT_TRUE(rel.isValid());
  EXPECT_EQ(rel.size(0), 2);
  EXPECT_EQ(rel.size(1), 2);
  EXPECT_EQ(rel.size(2), 2);

  auto r0 = rel[0];
  ASSERT_EQ(r0.size(), 2);
  EXPECT_EQ(r0[0], 1);
  EXPECT_EQ(r0[1], 2);
}

//------------------------------------------------------------------------------
// Test for make_map helpers
//------------------------------------------------------------------------------

TEST(slam_make_helpers, make_map_stride_one_array_view)
{
  auto set = slam::make_range_set(4);
  using SetT = decltype(set);

  axom::Array<double> data {10., 20., 30., 40.};
  auto m = slam::make_map(&set, data.view());

  using Indirection = slam::policies::ArrayViewIndirection<SetT::PositionType, double>;
  using Stride = slam::policies::StrideOne<SetT::PositionType>;
  static_assert(std::is_same_v<decltype(m), slam::Map<double, SetT, Indirection, Stride>>,
                "make_map(set, ArrayView) yields a stride-one ArrayView-backed Map");

  EXPECT_TRUE(m.isValid());
  EXPECT_EQ(m.size(), set.size());
  EXPECT_EQ(m.stride(), 1);
  EXPECT_DOUBLE_EQ(m[0], 10.);
  EXPECT_DOUBLE_EQ(m[3], 40.);

  // The map is a non-owning view: writes round-trip through the backing storage.
  m[2] = 33.;
  EXPECT_DOUBLE_EQ(data[2], 33.);
  data[1] = 22.;
  EXPECT_DOUBLE_EQ(m[1], 22.);
}

TEST(slam_make_helpers, make_map_runtime_stride_array_view)
{
  auto set = slam::make_range_set(2);

  // 2 elements, each with stride/numComp 3 => 6 backing values, laid out element-major:
  //   element 0 -> {1, 2, 3}, element 1 -> {4, 5, 6}
  axom::Array<double> data {1., 2., 3., 4., 5., 6.};
  auto m = slam::make_map(&set, Pos {3}, data.view());

  EXPECT_TRUE(m.isValid());
  EXPECT_EQ(m.size(), 2);
  EXPECT_EQ(m.stride(), 3);

  // operator()(elem, comp) reads flat index elem*stride + comp.
  EXPECT_DOUBLE_EQ(m(0, 0), 1.);
  EXPECT_DOUBLE_EQ(m(0, 2), 3.);
  EXPECT_DOUBLE_EQ(m(1, 0), 4.);
  EXPECT_DOUBLE_EQ(m(1, 2), 6.);

  // operator[] is the flat accessor over size()*numComp() values.
  EXPECT_DOUBLE_EQ(m[4], 5.);
}

TEST(slam_make_helpers, make_map_ct_compile_time_stride_array_view)
{
  auto set = slam::make_range_set(2);
  using SetT = decltype(set);

  axom::Array<double> data {10., 11., 20., 21.};
  auto m = slam::make_map_ct<2>(&set, data.view());

  using Indirection = slam::policies::ArrayViewIndirection<SetT::PositionType, double>;
  using Stride = slam::policies::CompileTimeStride<SetT::PositionType, 2>;
  static_assert(std::is_same_v<decltype(m), slam::Map<double, SetT, Indirection, Stride>>,
                "make_map_ct yields an ArrayView-backed compile-time-stride Map");

  EXPECT_TRUE(m.isValid());
  EXPECT_EQ(m.size(), 2);
  EXPECT_EQ(m.stride(), 2);
  EXPECT_DOUBLE_EQ(m(0, 0), 10.);
  EXPECT_DOUBLE_EQ(m(1, 1), 21.);
}

TEST(slam_make_helpers, make_map_raw_pointer_overloads_size_the_view)
{
  auto set = slam::make_range_set(3);

  // stride-one raw pointer overload: view sized to set->size().
  double one[3] = {7., 8., 9.};
  auto m1 = slam::make_map(&set, one);
  EXPECT_TRUE(m1.isValid());
  EXPECT_EQ(m1.stride(), 1);
  EXPECT_DOUBLE_EQ(m1[2], 9.);

  // strided raw pointer overload: view sized to set->size() * stride.
  double strided[6] = {1., 2., 3., 4., 5., 6.};
  auto m2 = slam::make_map(&set, Pos {2}, strided);
  EXPECT_TRUE(m2.isValid());
  EXPECT_EQ(m2.stride(), 2);
  EXPECT_DOUBLE_EQ(m2(2, 1), 6.);

  // compile-time-stride raw pointer overload.
  auto m3 = slam::make_map_ct<2>(&set, strided);
  EXPECT_TRUE(m3.isValid());
  EXPECT_EQ(m3.stride(), 2);
  EXPECT_DOUBLE_EQ(m3(0, 1), 2.);
}

TEST(slam_make_helpers, make_map_undersized_view_is_a_precondition_violation)
{
  // The ArrayView-taking make_map overloads require data.size() == set->size() * stride.
  // An undersized view is checked when Slic debug macros are enabled.
#if AXOM_SLIC_DEBUG_MACROS_ENABLED
  auto set = slam::make_range_set(4);
  axom::Array<double> tooSmall {1., 2., 3.};                 // need 4 for stride one
  axom::Array<double> tooSmallStrided {1., 2., 3., 4., 5.};  // need 8 for stride two

  axom::slic::ScopedAbortToThrow abort_guard;
  EXPECT_THROW(slam::make_map(&set, tooSmall.view()), axom::slic::SlicAbortException);
  EXPECT_THROW(slam::make_map(&set, Pos {2}, tooSmallStrided.view()), axom::slic::SlicAbortException);
  EXPECT_THROW(slam::make_map_ct<2>(&set, tooSmallStrided.view()), axom::slic::SlicAbortException);
#else
  SLIC_INFO("Skipped assertion failure check in release mode.");
#endif
}

//----------------------------------------------------------------------

int main(int argc, char* argv[])
{
  int result = 0;

  ::testing::InitGoogleTest(&argc, argv);
  axom::slic::SimpleLogger logger;

  result = RUN_ALL_TESTS();

  return result;
}
