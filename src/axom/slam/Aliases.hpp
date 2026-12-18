// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*!
 * \file Aliases.hpp
 *
 * \brief Common static relation configurations over external buffers.
 *
 * \c VariableRelation, \c ConstantRelation and \c RuntimeConstantRelation
 * bind \c axom::Array objects by pointer. Their View counterparts store
 * \c axom::ArrayView values. The referenced arrays or backing allocations
 * and the from-set and to-set must outlive the relation.
 *
 * For set aliases, see RangeSet.hpp and IndirectionSet.hpp.
 * Use the policies directly for other storage or cardinality choices.
 */

#pragma once

#include "axom/slam/RangeSet.hpp"
#include "axom/slam/IndirectionSet.hpp"
#include "axom/slam/StaticRelation.hpp"
#include "axom/slam/Map.hpp"
#include "axom/slam/BivariateMap.hpp"

#include "axom/slam/policies/CardinalityPolicies.hpp"
#include "axom/slam/policies/IndirectionPolicies.hpp"
#include "axom/slam/policies/StridePolicies.hpp"

namespace axom::slam
{
/*!
 * \brief A static relation from \a FromSet to \a ToSet with per-element (variable) cardinality,
 *  reading offsets and indices from \c axom::Array buffers managed elsewhere.
 *
 * This is the type produced by the \c axom::Array overload of \c make_variable_relation.
 */
template <typename FromSet,
          typename ToSet,
          typename PosType = typename FromSet::PositionType,
          typename ElemType = typename ToSet::PositionType>
using VariableRelation =
  StaticRelation<PosType,
                 ElemType,
                 policies::VariableCardinality<PosType, policies::ArrayIndirection<PosType, PosType>>,
                 policies::ArrayIndirection<PosType, ElemType>,
                 FromSet,
                 ToSet>;

/*!
 * \brief A static relation view from \a FromSet to \a ToSet with per-element
 *  (variable) cardinality, binding offsets and indices through \c axom::ArrayView.
 */
template <typename FromSet,
          typename ToSet,
          typename PosType = typename FromSet::PositionType,
          typename ElemType = typename ToSet::PositionType>
using VariableRelationView =
  StaticRelation<PosType,
                 ElemType,
                 policies::VariableCardinality<PosType, policies::ArrayViewIndirection<PosType, PosType>>,
                 policies::ArrayViewIndirection<PosType, ElemType>,
                 FromSet,
                 ToSet>;

/*!
 * \brief A static relation from \a FromSet to \a ToSet with fixed cardinality \a N
 *  (each from-element maps to exactly N to-elements), reading indices from an \c axom::Array buffer managed elsewhere.
 */
template <typename FromSet,
          typename ToSet,
          int N,
          typename PosType = typename FromSet::PositionType,
          typename ElemType = typename ToSet::PositionType>
using ConstantRelation =
  StaticRelation<PosType,
                 ElemType,
                 policies::ConstantCardinality<PosType, policies::CompileTimeStride<PosType, N>>,
                 policies::ArrayIndirection<PosType, ElemType>,
                 FromSet,
                 ToSet>;

/*!
 * \brief A static relation view from \a FromSet to \a ToSet with fixed cardinality \a N,
 *  binding indices through \c axom::ArrayView.
 */
template <typename FromSet,
          typename ToSet,
          int N,
          typename PosType = typename FromSet::PositionType,
          typename ElemType = typename ToSet::PositionType>
using ConstantRelationView =
  StaticRelation<PosType,
                 ElemType,
                 policies::ConstantCardinality<PosType, policies::CompileTimeStride<PosType, N>>,
                 policies::ArrayViewIndirection<PosType, ElemType>,
                 FromSet,
                 ToSet>;

/*!
 * \brief A static relation from \a FromSet to \a ToSet with runtime constant cardinality,
 *  reading indices from an \c axom::Array buffer managed elsewhere.
 */
template <typename FromSet,
          typename ToSet,
          typename PosType = typename FromSet::PositionType,
          typename ElemType = typename ToSet::PositionType>
using RuntimeConstantRelation =
  StaticRelation<PosType,
                 ElemType,
                 policies::ConstantCardinality<PosType, policies::RuntimeStride<PosType>>,
                 policies::ArrayIndirection<PosType, ElemType>,
                 FromSet,
                 ToSet>;

/*!
 * \brief A static relation view from \a FromSet to \a ToSet with runtime constant cardinality,
 *  binding indices through \c axom::ArrayView.
 */
template <typename FromSet,
          typename ToSet,
          typename PosType = typename FromSet::PositionType,
          typename ElemType = typename ToSet::PositionType>
using RuntimeConstantRelationView =
  StaticRelation<PosType,
                 ElemType,
                 policies::ConstantCardinality<PosType, policies::RuntimeStride<PosType>>,
                 policies::ArrayViewIndirection<PosType, ElemType>,
                 FromSet,
                 ToSet>;

}  // namespace axom::slam
