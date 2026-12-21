// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core/execution/execution_space.hpp"
#include "axom/core/ArrayView.hpp"

namespace axom::bump::views
{

/*!
 * \brief Tests whether a view contains data suitable for the ExecSpace.
 *
 * \tparam ExecSpace The execution space.
 * \tparam ViewType The view type.
 *
 * \param view The view object we are testing.
 *
 * \return True if the view's memory is compatible with the ExecSpace; false otherwise.
 */
///@{
template <typename ExecSpace, typename ViewType>
inline bool hasCompatibleMemory([[maybe_unused]] const ViewType& view)
{
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA) || defined(AXOM_RUNTIME_POLICY_USE_HIP)
  return view.hasCompatibleMemory(axom::execution_space<ExecSpace>::usesAllocId);
#else
  return true;
#endif
}

template <typename ExecSpace, typename T>
inline bool hasCompatibleMemory([[maybe_unused]] const axom::ArrayView<T>& view)
{
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA) || defined(AXOM_RUNTIME_POLICY_USE_HIP)
  return view.empty() ? true : axom::execution_space<ExecSpace>::usesAllocId(view.getAllocatorID());
#else
  return true;
#endif
}
///@}

}  // end namespace axom::bump::views
