// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core/execution/execution_space.hpp"
#include "axom/core/ArrayView.hpp"

#include <functional>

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
template <typename ExecSpace, typename ViewType>
inline bool hasCompatibleMemory(const ViewType &view)
{
  return view.hasCompatibleMemory(axom::execution_space<ExecSpace>::usesAllocId);
}

template <typename ExecSpace, typename T>
inline bool hasCompatibleMemory(const axom::ArrayView<T> &view)
{
  return view.empty() ? true : axom::execution_space<ExecSpace>::usesAllocId(view.getAllocatorID());
}

} // end namespace axom::bump::views
