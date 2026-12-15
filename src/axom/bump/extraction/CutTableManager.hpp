// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core.hpp"
#include "axom/bump/extraction/TableManager.hpp"

namespace axom
{
namespace bump
{
namespace extraction
{

/*!
 * \brief Manage several cutting tables.
 */
class CutTableManager : public TableManager
{
public:
  /// Return false since the tables cannot generate ST_PNT points.
  AXOM_HOST_DEVICE static constexpr bool generates_points() { return false; }

  /// Return true since every fragment in the tables is made only of edge points (EA..EL).
  /// The test cut_tables_use_only_edge_points checks every cut case.
  AXOM_HOST_DEVICE static constexpr bool uses_only_edge_points() { return true; }

protected:
  /*!
   * \brief Load the cutting table for a shape.
   *
   * \param shape The shape whose table will be loaded.
   * \param allocatorID The allocatorID to use for allocating memory.
   */
  virtual void loadShape(size_t shape) override;
};

}  // end namespace extraction
}  // end namespace bump
}  // end namespace axom
