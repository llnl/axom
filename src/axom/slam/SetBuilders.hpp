// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/**
 * \file SetBuilders.hpp
 *
 * \brief Construct SLAM sets from ranges or externally managed buffers.
 *
 * \code
 *   auto ids = slam::make_range_set(3, 8);
 *   auto values = slam::make_indirection_set(view);
 * \endcode
 *
 * Buffer overloads borrow storage. Both axom::Array and axom::ArrayView
 * produce an ArrayViewIndirectionSet that stores a view by value.
 * To bind the array object by pointer, construct ArrayIndirectionSet directly.
 * Neither form owns the elements.
 */

#pragma once

#include "axom/core/Array.hpp"
#include "axom/core/Types.hpp"

#include "axom/slam/Utilities.hpp"
#include "axom/slam/Concepts.hpp"
#include "axom/slam/RangeSet.hpp"
#include "axom/slam/IndirectionSet.hpp"
#include "axom/slam/detail/SizeChecks.hpp"

#include <concepts>
#include <type_traits>
#include <vector>

namespace axom::slam
{
namespace detail
{
// Factories use the exact position type to instantiate the set's scalar policies
// and to check sizes and bounds.
template <typename T>
concept SetFactoryPosition = RangeCheckedPosition<T> && std::same_as<T, model_t<T>>;

// Match NoIndirection's explicit cast, including casts to scoped enums.
template <typename Element, typename Position>
concept RangeElementFor =
  std::is_object_v<Element> && requires(Position pos) { static_cast<Element>(pos); };
}  // namespace detail

/// \name Set construction helpers
/// \brief Supply an unqualified signed integer position type as the first template argument
/// or use DefaultPositionType. Character types cannot be position types here.
/// Sizes and bounds are signed or unsigned integers. Boolean, character, floating-point
/// and enumeration arguments are rejected, as are class types that convert to an integer.
/// Convert such values to an integer type before the call.
///
/// Sizes must be nonnegative and an upper bound cannot be less than its lower bound.
/// Sizes and bounds, including the number of elements between two bounds, must be
/// representable by PosType. The helpers report a violation as an error in all build types.
/// \{

/*!
 * \brief Make a contiguous range set \f$[0, size)\f$.
 * \param size the number of elements
 * \return a RangeSet<PosType, ElemType>
 */
template <detail::SetFactoryPosition PosType = DefaultPositionType, typename ElemType = DefaultElementType>
  requires detail::RangeElementFor<ElemType, PosType>
RangeSet<PosType, ElemType> make_range_set(detail::PositionValueLike auto size)
{
  return RangeSet<PosType, ElemType>(
    detail::checkedCount<PosType>(size, "slam::make_range_set size"));
}

/*!
 * \brief Make a contiguous range set \f$[lower, upper)\f$.
 * \param lower the first element of the range
 * \param upper one past the last element of the range
 * \return a RangeSet<PosType, ElemType>
 */
template <detail::SetFactoryPosition PosType = DefaultPositionType, typename ElemType = DefaultElementType>
  requires detail::RangeElementFor<ElemType, PosType>
RangeSet<PosType, ElemType> make_range_set(detail::PositionValueLike auto lower,
                                           detail::PositionValueLike auto upper)
{
  using SetType = RangeSet<PosType, ElemType>;
  const PosType first = detail::checkedPosition<PosType>(lower, "slam::make_range_set lower bound");
  const PosType last = detail::checkedPosition<PosType>(upper, "slam::make_range_set upper bound");
  const PosType count = detail::checkedRangeSize<PosType>(first, last, "slam::make_range_set");
  return SetType(typename SetType::SetBuilder().size(count).offset(first));
}

/*!
 * \brief Make an indirection set whose elements indirect through an axom::ArrayView.
 *
 * The set borrows the view's allocation and has the same size.
 * Device use also requires a concrete interface and accessible storage.
 *
 * \param view the backing array view
 * \return an ArrayViewIndirectionSet<PosType, T>
 */
template <detail::SetFactoryPosition PosType = DefaultPositionType, typename T>
ArrayViewIndirectionSet<PosType, T> make_indirection_set(axom::ArrayView<T> view)
{
  using SetType = ArrayViewIndirectionSet<PosType, T>;
  const PosType count =
    detail::checkedCount<PosType>(view.size(), "slam::make_indirection_set view size");
  return SetType(typename SetType::SetBuilder().size(count).data(view));
}

/*!
 * \brief Bind a host set to a vector of elements.
 *
 * The vector must provide element references.
 * The packed std::vector<bool> specialization returns proxies and cannot supply bool&.
 *
 * \param vec the backing vector (must outlive the set)
 * \return a VectorIndirectionSet<PosType, T>
 */
template <detail::SetFactoryPosition PosType = DefaultPositionType, typename T>
  requires(!std::same_as<T, bool>)
VectorIndirectionSet<PosType, T> make_indirection_set(std::vector<T>& vec)
{
  using SetType = VectorIndirectionSet<PosType, T>;
  const PosType count =
    detail::checkedCount<PosType>(vec.size(), "slam::make_indirection_set vector size");
  return SetType(typename SetType::SetBuilder().size(count).data(&vec));
}

/*!
 * \brief Make an indirection set whose elements indirect through an axom::Array's flat storage.
 *
 * The element type is deduced from \a arr.
 * The returned set holds an \c axom::ArrayView over the array's flat storage
 * (so \a arr must outlive the set). The set's size matches the array.
 *
 * The set exposes the array in `flatIndex` order: element \c i resolves to
 * `arr.data()[i * arr.minStride()]`, matching axom::Array's own flat-index contract
 * (see axom::ArrayBase::flatIndex). The flat ArrayView is therefore valid for any layout
 * axom::Array produces, including multidimensional row-major arrays. For the common 1D case
 * (`axom::Array<T>` / `DIM == 1`) the storage is always contiguous with unit stride, so the
 * set indexes the buffer directly.
 *
 * \param arr the backing array (its storage must outlive the set and not be reallocated)
 * \return an ArrayViewIndirectionSet<PosType, T>
 */
template <detail::SetFactoryPosition PosType = DefaultPositionType, typename T, int DIM, MemorySpace SPACE, typename StoragePolicy>
ArrayViewIndirectionSet<PosType, T> make_indirection_set(axom::Array<T, DIM, SPACE, StoragePolicy>& arr)
{
  const axom::StackArray<axom::IndexType, 1> flatShape {arr.size()};
  const axom::StackArray<axom::IndexType, 1> flatStride {arr.minStride()};
  return make_indirection_set<PosType>(axom::ArrayView<T>(arr.data(), flatShape, flatStride));
}

/*!
 * \brief Make an indirection set whose elements indirect through a C array.
 *
 * This low-level overload is retained for raw-pointer interop.
 * Prefer passing an \c axom::ArrayView when the buffer can be described as a view.
 *
 * \param data pointer to the backing buffer (must outlive the set)
 * \param size the number of elements
 * \return a CArrayIndirectionSet<PosType, T>
 */
template <detail::SetFactoryPosition PosType = DefaultPositionType, typename T>
CArrayIndirectionSet<PosType, T> make_indirection_set(T* data, detail::PositionValueLike auto size)
{
  using SetType = CArrayIndirectionSet<PosType, T>;
  const PosType count = detail::checkedCount<PosType>(size, "slam::make_indirection_set size");
  return SetType(typename SetType::SetBuilder().size(count).data(data));
}

/// \}

}  // end namespace axom::slam
