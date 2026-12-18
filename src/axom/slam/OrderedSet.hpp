// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/**
 * \file OrderedSet.hpp
 *
 * \brief Basic API for an ordered set of entities in a simulation
 * 
 * \note Element values can repeat, for example in sets with indirection.
 */

#include "axom/config.hpp"
#include "axom/slic.hpp"

#include "axom/slam/Concepts.hpp"
#include "axom/slam/Set.hpp"

#include "axom/slam/policies/SizePolicies.hpp"
#include "axom/slam/policies/OffsetPolicies.hpp"
#include "axom/slam/policies/StridePolicies.hpp"
#include "axom/slam/policies/IndirectionPolicies.hpp"
#include "axom/slam/policies/SubsettingPolicies.hpp"
#include "axom/slam/policies/SetInterfacePolicies.hpp"
#include "axom/slam/ModularInt.hpp"

#include "axom/core/IteratorBase.hpp"

#include <type_traits>
#include <cstddef>
#include <cstdint>
#include <vector>
#include <iterator>
#include <memory>
#include <utility>

namespace axom::slam
{
/**
 * \class OrderedSet
 *
 * \brief Models a set whose elements can be defined as strided offsets
 * of the position, possibly with a level of indirection.
 *
 * The element at position pos is given by `indirection(pos * stride() + offset())`.
 * The size, offset and stride policies use the set's position type.
 * Each resulting index and the set size must fit in PositionType.
 * The indirection policy determines the element and its reference semantics.
 * Referenced buffers and parent sets must remain valid while the set is in use.
 */
template <typename PosType = slam::DefaultPositionType,
          typename ElemType = slam::DefaultElementType,
          typename SizePolicy = policies::RuntimeSize<PosType>,
          typename OffsetPolicy = policies::ZeroOffset<PosType>,
          typename StridePolicy = policies::StrideOne<PosType>,
          typename IndirectionPolicy = policies::NoIndirection<PosType, ElemType>,
          typename SubsettingPolicy = policies::NoSubset,
          typename InterfacePolicy = policies::VirtualInterface>
  requires(detail::OrderedSetPoliciesFor<PosType, ElemType, SizePolicy, OffsetPolicy, StridePolicy, IndirectionPolicy, SubsettingPolicy>)
struct OrderedSet : public policies::SetInterface<InterfacePolicy, PosType, ElemType>,
                    SizePolicy,
                    OffsetPolicy,
                    StridePolicy,
                    IndirectionPolicy,
                    SubsettingPolicy
{
public:
  using PositionType = PosType;
  using ElementType = ElemType;

  using SizePolicyType = SizePolicy;
  using OffsetPolicyType = OffsetPolicy;
  using StridePolicyType = StridePolicy;
  using IndirectionPolicyType = IndirectionPolicy;
  using SubsettingPolicyType = SubsettingPolicy;

  using ModularIntType = ModularInt<SizePolicy>;

  using PositionSet = OrderedSet<PositionType>;

  struct SetBuilder;

  // types for OrderedSet iterator
  template <typename T, bool C>
  class OrderedSetIterator;

  using const_iterator = OrderedSetIterator<ElementType, true>;
  using const_iterator_pair = std::pair<const_iterator, const_iterator>;

  using iterator = OrderedSetIterator<ElementType, false>;
  using iterator_pair = std::pair<iterator, iterator>;

public:
  OrderedSet(PositionType size = SizePolicyType::DEFAULT_VALUE,
             PositionType offset = OffsetPolicyType::DEFAULT_VALUE,
             PositionType stride = StridePolicyType::DEFAULT_VALUE
             // Note: constructor does not yet take an
             // indirection type pointer...
             // const Set* parentSet = &s_nullSet
             )
    : SizePolicyType(size)
    , OffsetPolicyType(offset)
    , StridePolicyType(stride)
  //, SubsettingPolicyType(parentSet)
  { }

  AXOM_HOST_DEVICE OrderedSet(const SetBuilder& builder)
    : SizePolicyType(builder.m_size)
    , OffsetPolicyType(builder.m_offset)
    , StridePolicyType(builder.m_stride)
    , IndirectionPolicyType(builder.m_data)
    , SubsettingPolicyType(builder.m_parent)
  { }

private:
  // Keep narrow operands from promoting back to signed int during subtraction.
  using UnsignedIndex = std::common_type_t<unsigned int, std::make_unsigned_t<PositionType>>;

  // The distance between signed endpoints can exceed the signed maximum.
  // This also gives the magnitude of the minimum stride without negating it.
  static constexpr UnsignedIndex indexDistance(PositionType a, PositionType b)
  {
    const auto ua = static_cast<UnsignedIndex>(a);
    const auto ub = static_cast<UnsignedIndex>(b);
    return a < b ? ub - ua : ua - ub;
  }

  PositionType positionFromIndex(PositionType index) const
  {
    const auto start = static_cast<UnsignedIndex>(OffsetPolicyType::offset());
    const auto stop = static_cast<UnsignedIndex>(index);
    const auto stride = StridePolicyType::stride();
    if(stride == 1)
    {
      return static_cast<PositionType>(stop - start);
    }

    // The stride gives the direction for every index in this sequence.
    const auto distance = stride > 0 ? stop - start : start - stop;
    return static_cast<PositionType>(distance / indexDistance(stride, 0));
  }

  AXOM_HOST_DEVICE PositionType stridedIndex(PositionType pos) const
  {
#ifndef AXOM_DEVICE_CODE
    verifyPositionImpl(pos);
#endif
    const auto stride = StridePolicyType::stride();
    const auto offset = OffsetPolicyType::offset();
#ifndef AXOM_DEVICE_CODE
    if(stride == 1)
    {
      return static_cast<PositionType>(offset + pos);
    }
    if(stride == -1)
    {
      return static_cast<PositionType>(offset - pos);
    }
#endif
    // Widen small positions to keep signed loop optimizations.
    // For wider positions, unsigned arithmetic lets the product wrap before adding the offset.
    using Intermediate =
      std::conditional_t<(sizeof(PositionType) <= sizeof(std::int32_t)), std::int64_t, UnsignedIndex>;
    const auto scaled_pos = static_cast<Intermediate>(pos) * static_cast<Intermediate>(stride);
    return static_cast<PositionType>(scaled_pos + static_cast<Intermediate>(offset));
  }

  template <typename OtherPosType,
            typename OtherElemType,
            typename OtherSizePolicy,
            typename OtherOffsetPolicy,
            typename OtherStridePolicy,
            typename OtherIndirectionPolicy,
            typename OtherSubsettingPolicy,
            typename OtherInterfacePolicy>
    requires(detail::OrderedSetPoliciesFor<OtherPosType,
                                           OtherElemType,
                                           OtherSizePolicy,
                                           OtherOffsetPolicy,
                                           OtherStridePolicy,
                                           OtherIndirectionPolicy,
                                           OtherSubsettingPolicy>)
  friend struct OrderedSet;

  /// \brief Helper tag class to call OrderedSet conversion constructor
  struct ConversionTag
  { };

  template <typename OtherIndirectionPolicy, typename OtherInterfaceType>
  using ConvertibleOrderedSet = OrderedSet<PosType,
                                           ElemType,
                                           SizePolicyType,
                                           OffsetPolicyType,
                                           StridePolicyType,
                                           OtherIndirectionPolicy,
                                           SubsettingPolicyType,
                                           OtherInterfaceType>;

  /*!
   * \brief Private constructor to create an OrderedSet from another OrderedSet
   *  with different IndirectionPolicy and InterfacePolicy.
   *
   *  Used by the conversion function defined below.
   */
  template <typename OtherIndirectionPolicy, typename OtherInterfaceType>
  OrderedSet(ConversionTag,
             const ConvertibleOrderedSet<OtherIndirectionPolicy, OtherInterfaceType>& other)
    : SizePolicyType(other)
    , OffsetPolicyType(other)
    , StridePolicyType(other)
    , IndirectionPolicyType(other)
    , SubsettingPolicyType(other)
  { }

public:
  using ConcreteSet = ConvertibleOrderedSet<IndirectionPolicy, policies::ConcreteInterface>;

  using VirtualSet = ConvertibleOrderedSet<IndirectionPolicy, policies::VirtualInterface>;

  /*!
   * \brief Converts this OrderedSet to an OrderedSet of another indirection
   *  policy and/or interface policy.
   */
  template <typename OtherIndirectionPolicy, typename OtherInterfaceType>
  operator OrderedSet<PosType,
                      ElemType,
                      SizePolicyType,
                      OffsetPolicyType,
                      StridePolicyType,
                      OtherIndirectionPolicy,
                      SubsettingPolicyType,
                      OtherInterfaceType>() const
  {
    using ToOrderedSet = ConvertibleOrderedSet<OtherIndirectionPolicy, OtherInterfaceType>;
    return ToOrderedSet(typename ToOrderedSet::ConversionTag {}, *this);
  }

public:
  /**
   * \class SetBuilder
   * \brief Helper class for constructing an ordered set.
   *
   *  Uses named parameter idiom to enable function chaining and for better code self-documentation
   */
  struct SetBuilder
  {
    friend struct OrderedSet;

    using DataType = typename IndirectionPolicyType::IndirectionPtrType;
    using ParentSetType = typename SubsettingPolicyType::ParentSetType;

    AXOM_HOST_DEVICE SetBuilder& size(PositionType sz)
    {
      SLIC_ASSERT_MSG(!m_hasRange, "Cannot call both SetBuilder::size() and SetBuilder::range()");

      m_size = SizePolicyType(sz);
      return *this;
    }

    AXOM_HOST_DEVICE SetBuilder& offset(PositionType off)
    {
      SLIC_ASSERT(!m_hasRange || off == m_offset.offset());

      m_offset = OffsetPolicyType(off);

      return *this;
    }

    SetBuilder& stride(PositionType str)
    {
      m_stride = StridePolicyType(str);

      // Need to recompute size if range() function was used
      if(m_hasRange)
      {
        updateRangeSize();
      }

      return *this;
    }

    AXOM_HOST_DEVICE SetBuilder& data(DataType bufPtr)
    {
      m_data = IndirectionPolicyType(bufPtr);
      return *this;
    }

    AXOM_HOST_DEVICE SetBuilder& data(DataType bufPtr, PositionType bufferSize)
      requires std::constructible_from<IndirectionPolicyType, DataType&, PositionType&>
    {
      m_data = IndirectionPolicyType(bufPtr, bufferSize);
      return *this;
    }

    SetBuilder& parent(ParentSetType* parSet)
    {
      m_parent = SubsettingPolicyType(parSet);
      return *this;
    }

    /// Alternate means of setting offset and size from contiguous range
    SetBuilder& range(PositionType lower, PositionType upper)
    {
      // Set by range rather than size and offset.
      m_offset = OffsetPolicyType(lower);

      m_hasRange = true;
      m_rangeLower = lower;
      m_rangeUpper = upper;

      // set size, account for a stride that has not yet been set
      updateRangeSize();
      return *this;
    }

  private:
    // Pass a named position to the size policy just as size(sz) does.
    void updateRangeSize()
    {
      PositionType count = recomputeSize();
      m_size = SizePolicyType(count);
    }

    /// Recomputes the size based on upper and lower range as well as stride
    PositionType recomputeSize() const
    {
      const auto stride = m_stride.stride();
      if(stride == 0 || (stride > 0 ? m_rangeLower >= m_rangeUpper : m_rangeLower <= m_rangeUpper))
      {
        return 0;
      }

      // Round up the nonzero span without overflowing or losing integer precision.
      const auto span = indexDistance(m_rangeLower, m_rangeUpper);
      const auto step = indexDistance(stride, 0);
      if constexpr(sizeof(UnsignedIndex) > sizeof(std::uint32_t))
      {
        if(step == 1)
        {
          return static_cast<PositionType>(span);
        }

        // Avoid a wide division when both operands fit in 32 bits.
        if(std::in_range<std::uint32_t>(span - 1) && std::in_range<std::uint32_t>(step))
        {
          return static_cast<PositionType>(
            1 + static_cast<std::uint32_t>(span - 1) / static_cast<std::uint32_t>(step));
        }
      }
      return static_cast<PositionType>(1 + (span - 1) / step);
    }

  private:
    SizePolicyType m_size;
    OffsetPolicyType m_offset;
    StridePolicyType m_stride;
    IndirectionPolicyType m_data;
    SubsettingPolicyType m_parent;

    // Some additional params to account for range() convenience function
    bool m_hasRange {false};
    PositionType m_rangeLower {0};  // only used when m_hasRange == true
    PositionType m_rangeUpper {0};  // only used when m_hasRange == true
  };

  /**
   * \brief Random-access iterator over positions in an OrderedSet.
   *
   * IteratorBase stores the logical position. Dereferencing applies the
   * offset, stride and indirection, so distance and ordering count elements
   * even when the stride is negative.
   */
  template <typename T, bool Const>
  class OrderedSetIterator : public IteratorBase<OrderedSetIterator<T, Const>, PositionType>
  {
  public:
    using iterator_concept = std::random_access_iterator_tag;
    using iterator_category = std::random_access_iterator_tag;
    using value_type = T;
    using difference_type = PositionType;

    using reference =
      std::conditional_t<Const,
                         typename OrderedSet::IndirectionPolicyType::ConstIndirectionResult,
                         typename OrderedSet::IndirectionPolicyType::IndirectionResult>;

    using pointer =
      std::conditional_t<std::is_lvalue_reference_v<reference>, std::add_pointer_t<reference>, void>;

    using IterBase = IteratorBase<OrderedSetIterator<T, Const>, PositionType>;

    using IndirectionType = typename OrderedSet::IndirectionPolicyType;
    using StrideType = typename OrderedSet::StridePolicyType;
    using OffsetType = typename OrderedSet::OffsetPolicyType;

    using IterBase::m_pos;

    OrderedSetIterator() = default;

    /// Construct from an index in the strided sequence starting at set.offset().
    /// The index must be aligned with the set's nonzero stride.
    OrderedSetIterator(PositionType index, const OrderedSet& set)
      : OrderedSetIterator(set, set.positionFromIndex(index))
    { }

    /// Convert a mutable iterator to a const iterator at the same position.
    template <bool OtherConst>
      requires(Const && !OtherConst)
    OrderedSetIterator(const OrderedSetIterator<T, OtherConst>& other)
      : IterBase(other.m_pos)
      , m_orderedSet(other.m_orderedSet)
    { }

    // IteratorBase compares iterators of the same specialization.
    template <bool OtherConst>
      requires(Const != OtherConst)
    AXOM_HOST_DEVICE bool operator==(const OrderedSetIterator<T, OtherConst>& other) const
    {
      return m_pos == other.m_pos;
    }

    reference operator*() const
    {
      if constexpr(Const)
      {
        return std::as_const(m_orderedSet)[m_pos];
      }
      else
      {
        return m_orderedSet[m_pos];
      }
    }

    pointer operator->() const
      requires std::is_lvalue_reference_v<reference>
    {
      return std::addressof(operator*());
    }

    reference operator[](PositionType n) const { return *(*this + n); }

    PositionType index() const { return m_pos; }

  protected:
    AXOM_HOST_DEVICE void advance(PositionType n) { m_pos += n; }

  private:
    friend struct OrderedSet;
    template <typename, bool>
    friend class OrderedSetIterator;

    // begin() and end() already know the position. Avoid computing a
    // potentially unrepresentable strided index one past the last element.
    OrderedSetIterator(const OrderedSet& set, PositionType pos) : IterBase(pos), m_orderedSet(set)
    { }

  private:
    // A const iterator object can still provide mutable element access.
    mutable OrderedSet::ConcreteSet m_orderedSet;
  };

public:  // Functions related to iteration
  iterator begin() { return iterator(*this, 0); }

  const_iterator begin() const { return const_iterator(*this, 0); }

  iterator end() { return iterator(*this, SizePolicyType::size()); }

  const_iterator end() const { return const_iterator(*this, SizePolicyType::size()); }

  iterator_pair range() { return std::make_pair(begin(), end()); }

  const_iterator_pair range() const { return std::make_pair(begin(), end()); }

public:
  /// \brief Given a position in the Set, return a position in the larger index space
  AXOM_HOST_DEVICE
  inline typename IndirectionPolicy::ConstIndirectionResult operator[](PositionType pos) const
  {
    // Pass a PositionType lvalue as required by OrderedSetIndirectionPolicyFor.
    PositionType index = stridedIndex(pos);
    return IndirectionPolicy::indirection(index);
  }

  AXOM_HOST_DEVICE
  inline typename IndirectionPolicy::IndirectionResult operator[](PositionType pos)
  {
    PositionType index = stridedIndex(pos);
    return IndirectionPolicy::indirection(index);
  }
  [[nodiscard]] inline ElementType at(PositionType pos) const { return operator[](pos); }

  [[nodiscard]] AXOM_HOST_DEVICE inline PositionType size() const { return SizePolicyType::size(); }

  AXOM_SUPPRESS_HD_WARN
  [[nodiscard]] AXOM_HOST_DEVICE inline bool empty() const { return SizePolicyType::empty(); }

  [[nodiscard]] bool isValid(bool verboseOutput = false) const;

  bool isSubset() const { return SubsettingPolicy::isSubset(); }

  /**
   * \brief checks whether the given position (index) is valid.
   *
   * An index pos is valid when \f$ 0 \le pos < size() \f$
   * \return true if the position is valid, false otherwise
   */
  [[nodiscard]] inline bool isValidIndex(PositionType pos) const
  {
    return pos >= 0 && pos < size();
  }

  /**
   * \brief returns a PositionSet over the set's positions
   *
   * This can be used to simplify code to loop through the elements of a set.
   */
  PositionSet positions() const { return PositionSet(size()); }

private:
  inline void verifyPosition(PositionType pos) const { verifyPositionImpl(pos); }
  inline void verifyPositionImpl(AXOM_MAYBE_UNUSED PositionType pos) const
  {
    SLIC_ASSERT_MSG(isValidIndex(pos),
                    "SLAM::OrderedSet -- requested out-of-range element at position "
                      << pos << ", but set only has " << size() << " elements.");
  }

private:
  /// NOTE: All data for OrderedSet is associated with parent policy classes
};

template <typename PosType,
          typename ElemType,
          typename SizePolicy,
          typename OffsetPolicy,
          typename StridePolicy,
          typename IndirectionPolicy,
          typename SubsettingPolicy,
          typename InterfacePolicy>
  requires(
    detail::OrderedSetPoliciesFor<PosType, ElemType, SizePolicy, OffsetPolicy, StridePolicy, IndirectionPolicy, SubsettingPolicy>)
bool OrderedSet<PosType, ElemType, SizePolicy, OffsetPolicy, StridePolicy, IndirectionPolicy, SubsettingPolicy, InterfacePolicy>::
  isValid(bool verboseOutput) const
{
  static_assert(detail::ValidatesSubset<SubsettingPolicyType, OrderedSet>,
                "OrderedSet subset validation must accept the set's const iterators");
  bool bValid = SizePolicyType::isValid(verboseOutput) &&
    OffsetPolicyType::isValid(verboseOutput) && StridePolicyType::isValid(verboseOutput) &&
    IndirectionPolicyType::isValid(size(),
                                   OffsetPolicy::offset(),
                                   StridePolicy::stride(),
                                   verboseOutput) &&
    SubsettingPolicyType::isValid(begin(), end(), verboseOutput);

  return bValid;
}

}  // end namespace axom::slam
