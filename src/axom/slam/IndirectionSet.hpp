// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/**
 * \file IndirectionSet.hpp
 *
 * \brief Defines alias templates for OrderedSets with indirection.
 *
 * \c ArrayIndirectionSet stores a pointer to an external \c axom::Array.
 * \c ArrayViewIndirectionSet stores an \c axom::ArrayView by value.
 * Both sets borrow their elements.
 * \c CArrayIndirectionSet and \c VectorIndirectionSet index raw-pointer and \c std::vector storage,
 * for interoperation and as reference examples for custom indirection policies.
 */

#include <cstddef>
#include <vector>

#include "axom/slam/OrderedSet.hpp"

namespace axom::slam
{
/**
 * \brief Alias template for an OrderedSet with indirection over a C array.
 *
 * \note Indexes a raw pointer, for interoperation with C-style array storage.
 *  For an \c axom::ArrayView of a buffer managed elsewhere, use \c ArrayViewIndirectionSet.
 *
 * \tparam PosType The position type for indexing into the set
 * \tparam ElemType The type for the set's elements
 * \sa OrderedSet
 */
template <typename PosType = slam::DefaultPositionType, typename ElemType = slam::DefaultElementType>
using CArrayIndirectionSet = OrderedSet<PosType,
                                        ElemType,
                                        policies::RuntimeSize<PosType>,
                                        policies::ZeroOffset<PosType>,
                                        policies::StrideOne<PosType>,
                                        policies::CArrayIndirection<PosType, ElemType>>;

/**
 * \brief Alias template for an OrderedSet with indirection over a std::vector.
 *
 * \note Indexes a (host-only) \c std::vector, for interoperation with existing \c std::vector storage. 
 *  For \c axom::Array / \c axom::ArrayView storage, use \c ArrayIndirectionSet or \c ArrayViewIndirectionSet.
 *
 * \tparam PosType The position type for indexing into the set
 * \tparam ElemType The type for the set's elements
 * \sa OrderedSet
 */
template <typename PosType = slam::DefaultPositionType, typename ElemType = slam::DefaultElementType>
using VectorIndirectionSet = OrderedSet<PosType,
                                        ElemType,
                                        policies::RuntimeSize<PosType>,
                                        policies::ZeroOffset<PosType>,
                                        policies::StrideOne<PosType>,
                                        policies::STLVectorIndirection<PosType, ElemType>>;

/**
 * \brief Alias template for an OrderedSet with indirection over an axom::Array.
 *
 * This is the canonical Axom alias for binding a set to an \c axom::Array buffer.
 * The array object is managed outside the set and must outlive it.
 *
 * \tparam PosType The position type for indexing into the set
 * \tparam ElemType The type for the set's elements
 * \sa OrderedSet
 */
template <typename PosType = slam::DefaultPositionType, typename ElemType = slam::DefaultElementType>
using ArrayIndirectionSet = OrderedSet<PosType,
                                       ElemType,
                                       policies::RuntimeSize<PosType>,
                                       policies::ZeroOffset<PosType>,
                                       policies::StrideOne<PosType>,
                                       policies::ArrayIndirection<PosType, ElemType>>;

/**
 * \brief Alias template for an OrderedSet with indirection over an axom::ArrayView.
 *
 * The view's backing allocation must remain valid for the lifetime of the set.
 * Device capture requires a concrete set interface and device-accessible storage.
 *
 * \tparam PosType The position type for indexing into the set
 * \tparam ElemType The type for the set's elements
 * \sa OrderedSet
 */
template <typename PosType = slam::DefaultPositionType, typename ElemType = slam::DefaultElementType>
using ArrayViewIndirectionSet = OrderedSet<PosType,
                                           ElemType,
                                           policies::RuntimeSize<PosType>,
                                           policies::ZeroOffset<PosType>,
                                           policies::StrideOne<PosType>,
                                           policies::ArrayViewIndirection<PosType, ElemType>>;

}  // end namespace axom::slam
