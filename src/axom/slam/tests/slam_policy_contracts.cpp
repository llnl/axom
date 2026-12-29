// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/**
 * \file slam_policy_contracts.cpp
 * \brief External policies exercised through SLAM set owners.
 */

#include "axom/slam/DynamicSet.hpp"
#include "axom/slam/IndirectionSet.hpp"
#include "axom/slam/OrderedSet.hpp"
#include "axom/slam/RangeSet.hpp"

#include "gtest/gtest.h"

#include <type_traits>

namespace
{
namespace slam = axom::slam;
namespace policies = slam::policies;
using Position = slam::DefaultPositionType;
using Range = slam::RangeSet<Position, Position>::ConcreteSet;

// These policies provide named operations, without ValuePolicy, tags, or IntType.
struct Size
{
  static constexpr Position DEFAULT_VALUE = 0;
  explicit Size(Position n = DEFAULT_VALUE) : count(n) { }
  Position size() const { return count; }
  Position& size() { return count; }
  bool empty() const { return count == 0; }
  bool isValid(bool) const { return count >= 0; }
  Position count;
};

struct Offset
{
  static constexpr Position DEFAULT_VALUE = 0;
  explicit Offset(Position n = DEFAULT_VALUE) : start(n) { }
  Position offset() const { return start; }
  bool isValid(bool) const { return start >= 0; }
  Position start;
};

// OrderedSet needs a scalar stride, without map shape metadata.
struct Stride
{
  static constexpr Position DEFAULT_VALUE = 1;
  explicit Stride(Position n = DEFAULT_VALUE) : step(n) { }
  Position stride() const { return step; }
  bool isValid(bool) const { return step != 0; }
  Position step;
};

struct Indirection
{
  using IndirectionPtrType = double*;
  using IndirectionResult = double&;
  using ConstIndirectionResult = const double&;
  Indirection() = default;
  explicit Indirection(double* data) : values(data) { }
  double& indirection(Position pos) { return values[pos]; }
  const double& indirection(Position pos) const { return values[pos]; }
  bool isValid(Position size, Position offset, Position stride, bool) const
  {
    return size == 0 || (values != nullptr && offset >= 0 && stride != 0);
  }
  double* values {nullptr};
};

// Binding and indexing use named arguments. Validation uses the results
// of size(), offset() and stride() and the named verbosity flag.
struct LvalueIndirection : Indirection
{
  LvalueIndirection() = default;
  explicit LvalueIndirection(double*& data) : Indirection(data) { }
  LvalueIndirection(double*& data, Position& n) : Indirection(data), extent(n) { }
  double& indirection(Position& pos) { return values[pos]; }
  const double& indirection(Position& pos) const { return values[pos]; }
  bool isValid(Position&& size, Position&& offset, Position&& stride, bool& verbose) const
  {
    return Indirection::isValid(size, offset, stride, verbose) && (extent < 0 || size <= extent);
  }
  Position extent {-1};
};

// Only the const overload returns a reference to the external buffer.
struct ValueIndirection : Indirection
{
  using Indirection::Indirection;
  using Indirection::indirection;
  using IndirectionResult = double;
  double indirection(Position pos) { return values[pos]; }
};

struct Subset
{
  using ParentSetType = Range;
  Subset() = default;
  explicit Subset(ParentSetType*& parent) : parent(parent) { }
  const ParentSetType* parentSet() const { return parent; }
  bool isSubset() const { return parent != nullptr; }

  template <typename Iterator>
    requires(!std::is_lvalue_reference_v<Iterator>)
  bool isValid(Iterator&& begin, Iterator&& end, bool&) const
  {
    for(; begin != end; ++begin)
    {
      if(parent == nullptr || *begin < 0 || *begin >= parent->size())
      {
        return false;
      }
    }
    return true;
  }
  ParentSetType* parent {nullptr};
};

struct LvalueSize : Size
{
  LvalueSize() = default;
  explicit LvalueSize(Position& n) : Size(n) { }
  bool isValid(bool& verbose) const { return Size::isValid(verbose); }
};

struct ImmutableSize : Size
{
  using Size::Size;
  Position size() const { return count; }
};
struct FinalSize final : Size
{
  using Size::Size;
};
struct MissingEmpty : Size
{
  void empty() const;
};
struct MissingValidation : Indirection
{
  using Indirection::Indirection;
  void isValid(Position, Position, Position, bool) const;
};
struct LvalueOnlyValidation : Indirection
{
  using Indirection::Indirection;
  bool isValid(Position&, Position&, Position&, bool) const;
};
struct RvalueOnlyBinding : Indirection
{
  using Indirection::Indirection;
  RvalueOnlyBinding() = default;
  RvalueOnlyBinding(double*, Position&&);
};
struct LvalueOnlySubset : Subset
{
  using Subset::Subset;
  template <typename Iterator>
  bool isValid(Iterator&, Iterator&, bool) const;
};
struct MissingSubsetParent : Subset
{
  using Subset::Subset;
  void parentSet() const;
};

template <typename S = Size,
          typename O = Offset,
          typename R = Stride,
          typename I = Indirection,
          typename P = policies::NoSubset>
concept CanFormOrderedSet = requires { sizeof(slam::OrderedSet<Position, double, S, O, R, I, P>); };

template <typename S>
concept CanFormDynamicSet = requires { sizeof(slam::DynamicSet<Position, Position, S>); };

template <typename Set>
concept CanBindSizedData =
  requires(typename Set::SetBuilder builder, double* data, Position n) { builder.data(data, n); };

static_assert(slam::SizePolicy<const Size&>);
static_assert(slam::StridePolicy<const Stride&>);
static_assert(slam::OffsetPolicy<const Offset&>);
static_assert(slam::SubsetPolicy<const Subset&>);
static_assert(CanFormOrderedSet<ImmutableSize>);
static_assert(!CanFormDynamicSet<ImmutableSize>);
static_assert(!CanFormDynamicSet<const Size>);
static_assert(!CanFormOrderedSet<const Size>);
static_assert(!CanFormOrderedSet<Size&>);
static_assert(!CanFormOrderedSet<FinalSize>);
static_assert(!CanFormOrderedSet<MissingEmpty>);
static_assert(!CanFormOrderedSet<Size, policies::RuntimeOffset<short>>);
static_assert(!CanFormOrderedSet<Size, Offset, policies::RuntimeStride<short>>);
static_assert(!CanFormOrderedSet<Size, Offset, Stride, MissingValidation>);
static_assert(!CanFormOrderedSet<Size, Offset, Stride, LvalueOnlyValidation>);
static_assert(!slam::detail::ValidatesSubset<LvalueOnlySubset, Range>);
static_assert(!CanFormOrderedSet<Size, Offset, Stride, Indirection, MissingSubsetParent>);

using IndirectSet = slam::OrderedSet<Position, double, ImmutableSize, Offset, Stride, Indirection>;
static_assert(!CanBindSizedData<IndirectSet>);
using RvalueBindingSet = slam::OrderedSet<Position, double, Size, Offset, Stride, RvalueOnlyBinding>;
static_assert(!CanBindSizedData<RvalueBindingSet>);

using RawSet = slam::CArrayIndirectionSet<Position, double>;
static_assert(CanBindSizedData<RawSet>);

TEST(slam_policy_contracts, ordered_set_reads_and_writes_external_storage)
{
  double values[] {1., 2., 3., 4.};

  IndirectSet set(IndirectSet::SetBuilder().size(2).offset(1).stride(2).data(values));
  ASSERT_TRUE(set.isValid());
  EXPECT_EQ(2, set.size());
  EXPECT_FALSE(set.empty());
  EXPECT_DOUBLE_EQ(2., set.at(0));
  EXPECT_DOUBLE_EQ(4., set.at(1));

  const auto& const_set = set;
  EXPECT_EQ(&values[1], &const_set[0]);

  set[1] = 7.;
  EXPECT_DOUBLE_EQ(7., values[3]);
}

TEST(slam_policy_contracts, indirection_receives_position_lvalue)
{
  using Set = slam::OrderedSet<Position, double, Size, Offset, Stride, LvalueIndirection>;
  double values[] {1., 2., 3., 4.};
  Set set(Set::SetBuilder().size(2).offset(1).stride(2).data(values));
  const Set& const_set = set;

  ASSERT_TRUE(set.isValid());
  EXPECT_EQ(&values[3], &set[1]);
  EXPECT_EQ(&values[3], &const_set[1]);
  EXPECT_EQ(&values[3], &set.begin()[1]);
  EXPECT_EQ(&values[3], &const_set.begin()[1]);
}

TEST(slam_policy_contracts, builder_and_validation_argument_categories)
{
  using Set = slam::OrderedSet<Position, double, LvalueSize, Offset, Stride, LvalueIndirection>;
  static_assert(CanBindSizedData<Set>);
  double values[] {1., 2., 3., 4.};
  Set set(Set::SetBuilder().range(0, 4).stride(2).data(values, 4));
  ASSERT_TRUE(set.isValid());
  EXPECT_EQ(2, set.size());
  EXPECT_EQ(&values[2], &set[1]);

  Set invalid(Set::SetBuilder().size(3).data(values, 2));
  EXPECT_FALSE(invalid.isValid());
}

TEST(slam_policy_contracts, const_iterator_uses_const_indirection)
{
  using Set = slam::OrderedSet<Position, double, Size, Offset, Stride, ValueIndirection>;
  double values[] {1., 2., 3., 4.};

  Set set(Set::SetBuilder().size(2).offset(3).stride(-2).data(values));
  ASSERT_TRUE(set.isValid());

  const auto it = set.begin() + 1;
  static_assert(std::same_as<decltype(*it), double>);
  EXPECT_DOUBLE_EQ(2., *it);

  const Set::const_iterator converted = it;
  const auto& const_set = set;
  EXPECT_EQ(&values[1], converted.operator->());
  EXPECT_EQ(&values[1], &const_set.begin()[1]);
  EXPECT_EQ(&values[3], &*const_set.begin());
}

TEST(slam_policy_contracts, sized_binding_checks_buffer_extent)
{
  double values[] {1., 2.};

  RawSet valid(RawSet::SetBuilder().size(2).data(values, 2));
  EXPECT_TRUE(valid.isValid());

  RawSet invalid(RawSet::SetBuilder().size(2).data(values, 1));
  EXPECT_FALSE(invalid.isValid());
}

TEST(slam_policy_contracts, dynamic_set_updates_size)
{
  using Set = slam::DynamicSet<Position, Position, Size>;
  Set dynamic(Set::SetBuilder().size(2));
  EXPECT_EQ(2, dynamic.insert(8));
  EXPECT_EQ(3, dynamic.size());
  EXPECT_EQ(8, dynamic.at(2));
  dynamic.reset(1);
  EXPECT_TRUE(dynamic.isValid());
  EXPECT_EQ(1, dynamic.size());
}

TEST(slam_policy_contracts, subset_validates_selected_positions)
{
  using Selected =
    slam::OrderedSet<Position, Position, Size, Offset, Stride, policies::NoIndirection<Position, Position>, Subset>;
  Range parent(4);
  Selected selected(Selected::SetBuilder().size(2).offset(1).parent(&parent));
  EXPECT_TRUE(selected.isSubset());
  EXPECT_EQ(&parent, selected.parentSet());
  EXPECT_TRUE(selected.isValid());
  Selected invalid(Selected::SetBuilder().size(5).parent(&parent));
  EXPECT_FALSE(invalid.isValid());
}

}  // namespace
