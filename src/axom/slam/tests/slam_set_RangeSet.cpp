// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*
 * \file slam_set_rangeset.cpp
 *
 * \brief Unit tests for Slam's RangeSet
 *
 * A RangeSet is a contiguous range of integers from low to high.
 * It has a configurable offset and size but no indirection and a stride of +1
 *
 * Also tests GenericRangeSets, which provide a runtime size and offset,
 * and the user supplies templates for strides, indirection and subsetting.
 */

#include <cstdint>
#include <iterator>
#include <limits>
#include <ranges>
#include "gtest/gtest.h"

#include "axom/config.hpp"
#include "axom/slic.hpp"

#include "axom/slam/Set.hpp"
#include "axom/slam/RangeSet.hpp"

#include "axom/fmt.hpp"

namespace
{
using SetType = axom::slam::RangeSet<>;
using SetPosition = SetType::PositionType;
using SetElement = SetType::ElementType;

constexpr SetPosition MAX_SIZE = 20;
constexpr SetElement lowerIndex = static_cast<SetElement>(.3 * MAX_SIZE);
constexpr SetElement upperIndex = static_cast<SetElement>(.7 * MAX_SIZE);
constexpr SetElement range = upperIndex - lowerIndex;

}  // end anonymous namespace

TEST(slam_range_set, construct)
{
  SLIC_INFO("Testing construction RangeSets using constructors");

  // Empty set
  SetType s0;
  EXPECT_TRUE(s0.isValid());
  EXPECT_TRUE(s0.empty());
  EXPECT_EQ(0, s0.size());
  EXPECT_EQ(0, s0.offset());

  // Construct using only a size
  SetType s1(range);
  EXPECT_TRUE(s1.isValid());
  EXPECT_EQ(range, s1.size());
  EXPECT_EQ(0, s1.offset());

  // Construct a sized range starting at 0
  SetType s1_b(0, range);
  EXPECT_TRUE(s1_b.isValid());
  EXPECT_EQ(range, s1_b.size());
  EXPECT_EQ(0, s1_b.offset());

  EXPECT_EQ(s1, s1_b);

  // Construct using a lower and upper bound
  SetType s2(lowerIndex, upperIndex);
  EXPECT_TRUE(s2.isValid(true));
  EXPECT_EQ(range, s2.size());
  EXPECT_EQ(lowerIndex, s2.offset());

  EXPECT_EQ(s1.size(), s2.size());

  // Check that negative ranges are fine
  SetType s3(-upperIndex, -lowerIndex);
  EXPECT_TRUE(s3.isValid(true));
  EXPECT_EQ(range, s3.size());
  EXPECT_EQ(-upperIndex, s3.offset());
}

TEST(slam_range_set, set_builder)
{
  SLIC_INFO("Testing construction RangeSets using SetBuilders");

  using SetBuilder = SetType::SetBuilder;

  // Empty set, with and without offset
  SetType s0(SetBuilder().size(0));
  EXPECT_TRUE(s0.isValid());
  EXPECT_TRUE(s0.empty());
  EXPECT_EQ(0, s0.size());
  EXPECT_EQ(0, s0.offset());

  SetType s0_b(SetBuilder().offset(10));
  EXPECT_TRUE(s0_b.isValid());
  EXPECT_TRUE(s0_b.empty());
  EXPECT_EQ(0, s0_b.size());
  EXPECT_EQ(10, s0_b.offset());

  // Construct using only a size
  SetType s1(SetBuilder().size(range));
  EXPECT_TRUE(s1.isValid());
  EXPECT_EQ(range, s1.size());
  EXPECT_EQ(0, s1.offset());

  // Construct a sized range starting at 0
  SetType s1_b(SetBuilder().range(0, range));
  EXPECT_TRUE(s1_b.isValid());
  EXPECT_EQ(range, s1_b.size());
  EXPECT_EQ(0, s1_b.offset());

  EXPECT_EQ(s1, s1_b);

  // Construct using a lower and upper bound
  SetType s2(SetBuilder().range(lowerIndex, upperIndex));
  EXPECT_TRUE(s2.isValid(true));
  EXPECT_EQ(range, s2.size());
  EXPECT_EQ(lowerIndex, s2.offset());

  SetType s2_b(SetBuilder()    //
                 .size(range)  //
                 .offset(lowerIndex));
  EXPECT_TRUE(s2_b.isValid(true));
  EXPECT_EQ(range, s2_b.size());
  EXPECT_EQ(lowerIndex, s2_b.offset());

  EXPECT_EQ(s2, s2_b);

  // Check that negative ranges are fine
  SetType s3(SetBuilder().range(-upperIndex, -lowerIndex));
  EXPECT_TRUE(s3.isValid(true));
  EXPECT_EQ(range, s3.size());
  EXPECT_EQ(-upperIndex, s3.offset());

  SetType s3_b(SetBuilder()    //
                 .size(range)  //
                 .offset(-upperIndex));
  EXPECT_TRUE(s3_b.isValid(true));
  EXPECT_EQ(range, s3_b.size());
  EXPECT_EQ(-upperIndex, s3_b.offset());

  EXPECT_EQ(s3, s3_b);
}

TEST(slam_range_set, iterate)
{
  SetType s(lowerIndex, upperIndex);

  SLIC_INFO("Iterating through range set of size "
            << s.size() << "\n\twith lower element " << lowerIndex << " (included in set)"
            << "\n\twith upper element " << upperIndex << " (not included in set)");
  const SetPosition expectedSize = upperIndex - lowerIndex;
  EXPECT_EQ(expectedSize, s.size());

  SLIC_INFO("Testing random access -- operator[] and at() function");
  {
    std::stringstream sstr;
    for(SetPosition pos = SetPosition(); pos < s.size(); ++pos)
    {
      SetElement expected = pos + lowerIndex;
      EXPECT_EQ(expected, s[pos]);
      EXPECT_EQ(expected, s.at(pos));
      EXPECT_EQ(s[pos], s.at(pos));

      sstr << s[pos] << "\t";
    }
    SLIC_INFO(sstr.str());

    // same test, using range-for over OrderedSet::positions()
    for(auto pos : s.positions())
    {
      SetElement expected = pos + lowerIndex;
      EXPECT_EQ(expected, s[pos]);
      EXPECT_EQ(expected, s.at(pos));
      EXPECT_EQ(s[pos], s.at(pos));
    }
  }

  SLIC_INFO("Testing iterator access");
  {
    std::stringstream sstr;

    using SetIterator = SetType::iterator;

    EXPECT_EQ(SetIterator(s.offset(), s), s.begin());

    //iter++ access
    {
      int idx = 0;
      for(SetIterator it = s.begin(), itEnd = s.end(); it != itEnd; ++it, ++idx)
      {
        SetElement expected = idx + lowerIndex;
        EXPECT_EQ(expected, *it) << "Iterator dereference should be equal "
                                 << "to its translated position in the windowed range set";
        sstr << *it << "\t";
      }
    }

    //iter+n access
    {
      SetIterator beginIter = s.begin();
      for(int idx = 0; idx < s.size(); ++idx)
      {
        SetIterator iter = beginIter + idx;

        //SetPosition position = std::distance(s.begin(), iter);
        SetElement expected = idx + lowerIndex;
        EXPECT_EQ(expected, *iter) << "Iterator dereference should be equal "
                                   << "to its translated position in the windowed range set";
        sstr << *iter << "\t";
      }
    }

    //iter-n access
    {
      SetIterator endIter = s.end();
      for(int idx = 1; idx <= s.size(); ++idx)
      {
        SetIterator iter = endIter - idx;

        //SetPosition position = std::distance(s.begin(), iter);
        SetElement expected = upperIndex - idx;
        EXPECT_EQ(expected, *iter) << "Iterator dereference should be equal "
                                   << "to its translated position in the windowed range set";
        sstr << *iter << "\t";
      }
    }

    //iter+=n access
    {
      for(int idx = 0; idx < s.size(); ++idx)
      {
        SetIterator iter = s.begin();
        iter += idx;
        SetElement expected = idx + lowerIndex;
        EXPECT_EQ(expected, *iter) << "Iterator dereference should be equal "
                                   << "to its translated position in the windowed range set";
        sstr << *iter << "\t";
      }
    }

    //iter-=n access
    {
      for(int idx = 1; idx <= s.size(); ++idx)
      {
        SetIterator iter = s.end();
        iter -= idx;
        SetElement expected = upperIndex - idx;
        EXPECT_EQ(expected, *iter) << "Iterator dereference should be equal "
                                   << "to its translated position in the windowed range set";
        sstr << *iter << "\t";
      }
    }

    //iter[n] access
    {
      SetIterator beginIter = s.begin();
      for(int idx = 0; idx < s.size(); ++idx)
      {
        SetElement expected = idx + lowerIndex;
        EXPECT_EQ(expected, beginIter[idx])
          << "Iterator dereference should be equal "
          << "to its translated position in the windowed range set";
        sstr << beginIter[idx] << "\t";
      }
    }

    //std::distance calculation
    //iter+n access
    {
      int idx = 0;
      for(SetIterator it = s.begin(), itEnd = s.end(); it != itEnd; ++it, ++idx)
      {
        SetElement position = std::distance(s.begin(), it);
        SetElement expected = idx;
        EXPECT_EQ(expected, position) << "Iterator distance should be equal "
                                      << "to the number of times it's been incremented";
        sstr << idx << "\t";
      }
    }

    EXPECT_TRUE(s.isValid(true));

    SLIC_INFO(sstr.str());
  }
}

TEST(slam_range_set, out_of_range)
{
  SetType s(lowerIndex, upperIndex);

  SLIC_INFO("Using random access on invalid address "
            << "-- Note: We are testing for the expected failures.");
#if AXOM_SLIC_DEBUG_MACROS_ENABLED
  // This check is only active when Slic debug macros are enabled.
  EXPECT_DEATH_IF_SUPPORTED((void)s.at(upperIndex), "");
  EXPECT_DEATH_IF_SUPPORTED((void)s.at(MAX_SIZE), "");
#else
  SLIC_INFO("Skipped assertion failure check because Slic debug macros are disabled.");
#endif
}

TEST(slam_generic_range_set, virtual_parent_set)
{
  namespace policies = axom::slam::policies;

  using GenericRangeSet =
    axom::slam::GenericRangeSet<SetPosition,
                                SetElement,
                                policies::RuntimeOffset<SetPosition>,
                                policies::StrideOne<SetPosition>,
                                policies::NoIndirection<SetPosition, SetElement>,
                                policies::VirtualParentSubset>;

  using SetBuilder = GenericRangeSet::SetBuilder;

  SLIC_INFO("Generating a parent set, and a subset and checking validity");
  GenericRangeSet parentSet(SetBuilder().size(MAX_SIZE));
  GenericRangeSet childSet(SetBuilder().range(lowerIndex, upperIndex).parent(&parentSet));

  SetType nonChildSet(SetType::SetBuilder().range(lowerIndex, upperIndex));

  EXPECT_TRUE(parentSet.isValid(true));
  EXPECT_TRUE(childSet.isValid(true));
  EXPECT_TRUE(nonChildSet.isValid(true));

  SLIC_INFO("Checking that the child is a subset, "
            << " but not the parent or the non-child windowed set.");
  EXPECT_FALSE(parentSet.isSubset());
  EXPECT_TRUE(childSet.isSubset());
  EXPECT_FALSE(nonChildSet.isSubset());

  SLIC_INFO("Checking that the child set's parent is equal to "
            << " the parent set (according to the equality operator==).");
  EXPECT_EQ(parentSet, *childSet.parentSet());

  // Since the parent is using the virtual subsetting policy,
  // it does not have an operator[]
  for(SetPosition pos = 0; pos > childSet.parentSet()->size(); ++pos)
  {
    EXPECT_EQ(parentSet[pos], childSet.parentSet()->at(pos));
  }

  // Note: Equality is based on Base class Set
  //-- it does not differentiate based on whether a set is a subset of another
  // set
  EXPECT_EQ(childSet, nonChildSet);
}

TEST(slam_generic_range_set, concrete_parent_set)
{
  namespace policies = axom::slam::policies;

  using ParentType = SetType;

  using GenericRangeSet =
    axom::slam::GenericRangeSet<SetPosition,
                                SetElement,
                                policies::RuntimeOffset<SetPosition>,
                                policies::StrideOne<SetPosition>,
                                policies::NoIndirection<SetPosition, SetElement>,
                                policies::ConcreteParentSubset<ParentType>>;

  using SetBuilder = GenericRangeSet::SetBuilder;

  SLIC_INFO("Generating a parent set, and a subset and checking validity");
  ParentType parentSet(ParentType::SetBuilder().size(MAX_SIZE));
  GenericRangeSet childSet(SetBuilder()                      //
                             .range(lowerIndex, upperIndex)  //
                             .parent(&parentSet));

  SetType nonChildSet(SetType::SetBuilder()  //
                        .range(lowerIndex, upperIndex));

  EXPECT_TRUE(parentSet.isValid(true));
  EXPECT_TRUE(childSet.isValid(true));
  EXPECT_TRUE(nonChildSet.isValid(true));

  SLIC_INFO("Checking that the child is a subset, "
            << "but not the parent or the non-child windowed set.");
  EXPECT_FALSE(parentSet.isSubset());
  EXPECT_TRUE(childSet.isSubset());
  EXPECT_FALSE(nonChildSet.isSubset());

  SLIC_INFO("Checking that the child set's parent is equal to "
            << "the parent set (according to the equality operator==).");
  EXPECT_EQ(parentSet, *childSet.parentSet());

  // Since the parent is a concrete OrderedSet, it should have an operator[]
  const ParentType& childParSet = *(childSet.parentSet());
  for(SetPosition pos = 0; pos > childParSet.size(); ++pos)
  {
    EXPECT_EQ(childParSet.at(pos), childParSet[pos]);
    EXPECT_EQ(parentSet[pos], childParSet[pos]);
  }

  // Note: Equality is based on Base class Set -- it does not differentiate based on whether a set is a subset of another set
  EXPECT_EQ(childSet, nonChildSet);
}

namespace
{
template <typename P>
void checkStridedIndexLimits()
{
  namespace policies = axom::slam::policies;
  using Range =
    axom::slam::GenericRangeSet<P, P, policies::RuntimeOffset<P>, policies::RuntimeStride<P>>;
  using Builder = typename Range::SetBuilder;
  using Iterator = typename Range::iterator;
  constexpr P lo = std::numeric_limits<P>::lowest();
  constexpr P hi = std::numeric_limits<P>::max();

  // The endpoints fit in P, but their distance and twice the stride do not.
  const auto check = [](P start, P stop, P step, P middle, P last) {
    Range set(Builder().stride(step).range(start, stop));
    ASSERT_TRUE(set.isValid());
    ASSERT_EQ(3, set.size());
    EXPECT_EQ(start, set[0]);
    EXPECT_EQ(middle, set[1]);
    EXPECT_EQ(last, set.at(2));
    EXPECT_EQ(last, set.begin()[2]);

    const Iterator it(last, set);
    ASSERT_EQ(2, it.index());
    EXPECT_EQ(set.begin() + 2, it);
    EXPECT_EQ(last, *it);
  };
  check(lo, hi, hi, -1, hi - 1);
  check(hi, lo, -hi, 0, -hi);

  // The magnitude of the most negative stride cannot be represented by P.
  const Range descending(Builder().range(hi, lo).stride(lo));
  ASSERT_EQ(2, descending.size());
  EXPECT_EQ(-1, descending[1]);
  EXPECT_EQ(1, Iterator(-1, descending).index());

  // A 64-bit count near the limit loses precision if rounded through double.
  const Range large(Builder().range(0, hi));
  EXPECT_EQ(hi, large.size());
  EXPECT_EQ(hi - 1, Iterator(hi - 1, large).index());

  for(P stride : {P {1}, P {-1}})
  {
    const P limit = stride > 0 ? hi : lo;
    const P offset = static_cast<P>(limit - 2 * stride);
    Range unit_stride(Builder().size(3).offset(offset).stride(stride));
    const Range& const_set = unit_stride;
    EXPECT_EQ(limit, unit_stride[2]);
    EXPECT_EQ(limit, const_set[2]);
    EXPECT_EQ(3, unit_stride.end() - unit_stride.begin());
    EXPECT_EQ(3, const_set.end() - const_set.begin());
    EXPECT_EQ(limit, unit_stride.end()[-1]);
    EXPECT_EQ(limit, const_set.end()[-1]);
  }
}
}  // namespace

TEST(slam_generic_range_set, strided_index_limits)
{
  checkStridedIndexLimits<std::int16_t>();
  checkStridedIndexLimits<std::int32_t>();
  checkStridedIndexLimits<std::int64_t>();
}

TEST(slam_generic_range_set, range_size_division_width)
{
  namespace policies = axom::slam::policies;
  using P = std::int64_t;
  using Range =
    axom::slam::GenericRangeSet<P, P, policies::RuntimeOffset<P>, policies::RuntimeStride<P>>;
  using Builder = Range::SetBuilder;
  constexpr P wide = P {1} << 32;

  // The unit-stride count can exceed 32 bits even when span - 1 fits.
  EXPECT_EQ(wide, Range(Builder().range(0, wide)).size());
  EXPECT_EQ(wide, Range(Builder().stride(-1).range(wide, 0)).size());

  // Cross the 32-bit boundary independently for the dividend and divisor.
  EXPECT_EQ(wide / 2, Range(Builder().stride(2).range(0, wide)).size());
  EXPECT_EQ(wide / 2 + 1, Range(Builder().stride(2).range(0, wide + 1)).size());
  EXPECT_EQ(1, Range(Builder().stride(wide - 1).range(0, 7)).size());
  EXPECT_EQ(1, Range(Builder().stride(wide + 1).range(0, 7)).size());
}

TEST(slam_generic_range_set, strided_range_set)
{
  namespace policies = axom::slam::policies;

  using GenericRangeSet = axom::slam::GenericRangeSet<SetPosition,
                                                      SetElement,
                                                      policies::RuntimeOffset<SetPosition>,
                                                      policies::RuntimeStride<SetPosition>>;
  using SetBuilder = GenericRangeSet::SetBuilder;

  for(SetPosition strideVal = -14; strideVal <= 14; ++strideVal)
  {
    const SetPosition localLower = strideVal > 0 ? lowerIndex : upperIndex;
    const SetPosition localUpper = strideVal > 0 ? upperIndex : lowerIndex;

    SLIC_INFO(axom::fmt::format("testing strided_range_set with: lower: {}, upper: {}, stride: {}",
                                localLower,
                                localUpper,
                                strideVal));

    GenericRangeSet stridedSet(SetBuilder()  //
                                 .range(localLower, localUpper)
                                 .stride(strideVal));

    // stride of zero is not valid; check and then continue to next case
    if(strideVal == 0)
    {
      EXPECT_FALSE(stridedSet.isValid());
      continue;
    }

    SLIC_INFO(
      axom::fmt::format("strided_range_set: "
                        "size: {}, stride: {}, offset: {}, first index: {}, last index: {}",
                        stridedSet.size(),
                        stridedSet.stride(),
                        stridedSet.offset(),
                        stridedSet[0],
                        stridedSet[stridedSet.size() - 1]));

    EXPECT_EQ(localLower, stridedSet.offset());
    EXPECT_EQ(strideVal, stridedSet.stride());
    if(axom::utilities::abs(localLower - localUpper) > axom::utilities::abs(strideVal))
    {
      EXPECT_GT(stridedSet.size(), 1);
    }
    EXPECT_GT(stridedSet.size(), 0);

    // Distance and ordering count positions, including for descending ranges.
    const auto first = stridedSet.begin();
    const auto last = stridedSet.end();
    EXPECT_LT(first, last);
    EXPECT_EQ(stridedSet.size(), last - first);
    EXPECT_EQ(-stridedSet.size(), first - last);
    EXPECT_EQ(std::ranges::distance(stridedSet), std::ranges::distance(first, last));
    EXPECT_EQ(last, first + stridedSet.size());
    EXPECT_EQ(1, (first + 1) - first);
    EXPECT_EQ(stridedSet.size(), last.index());
    EXPECT_EQ(stridedSet[stridedSet.size() - 1], last[-1]);

    SetPosition remaining = stridedSet.size();
    for(auto value : std::views::reverse(stridedSet))
    {
      ASSERT_GT(remaining, 0);
      --remaining;
      EXPECT_EQ(localLower + remaining * strideVal, value);
    }
    EXPECT_EQ(0, remaining);

    SetPosition idx = 0;
    for(auto it = stridedSet.begin(); it != stridedSet.end(); ++it, ++idx)
    {
      SLIC_INFO(axom::fmt::format("\tindex: {}, val: {}", it.index(), *it));

      EXPECT_EQ(idx, it.index());
      EXPECT_EQ(stridedSet[idx], stridedSet[it.index()]);

      const auto expVal = localLower + idx * strideVal;
      EXPECT_EQ(expVal, *it);
      EXPECT_EQ(GenericRangeSet::iterator(expVal, stridedSet), it);

      if(strideVal > 0)
      {
        EXPECT_GE(*it, localLower);
        EXPECT_LE(*it, localUpper);
      }
      else
      {
        EXPECT_LE(*it, localLower);
        EXPECT_GE(*it, localUpper);
      }
    }
  }
}

//----------------------------------------------------------------------
int main(int argc, char* argv[])
{
  int result = 0;

  ::testing::InitGoogleTest(&argc, argv);
#if AXOM_SLIC_DEBUG_MACROS_ENABLED
  // add this line to avoid a warning in the output about thread safety
  ::testing::FLAGS_gtest_death_test_style = "threadsafe";
#endif

  axom::slic::SimpleLogger logger;
  //axom::slic::debug::checksAreErrors = true;

  result = RUN_ALL_TESTS();

  return result;
}
