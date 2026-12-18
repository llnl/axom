// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/**
 * \file NullSet.hpp
 *
 * \brief Sentinel set type indicating an empty set.
 *
 */

#include "axom/core/utilities/Abort.hpp"
#include "axom/slic.hpp"
#include "axom/slam/Set.hpp"

namespace axom::slam
{
/**
 * \class NullSet
 *
 * \brief An empty set with no valid element positions.
 *
 * Element access always fails. The element type need not be default
 * constructible or convertible from a position.
 */
template <typename PosType = slam::DefaultPositionType, typename ElemType = slam::DefaultElementType>
class NullSet : public Set<PosType, ElemType>
{
public:
  using ParentSet = Set<PosType, ElemType>;
  using PositionType = typename ParentSet::PositionType;
  using ElementType = typename ParentSet::ElementType;

public:
  NullSet() { }

  AXOM_HOST_DEVICE inline PositionType size() const override { return PositionType(); }

  [[noreturn]] ElementType at(PositionType pos) const override
  {
    verifyPosition(pos);
    // SLIC can be configured to log an error and continue.
    axom::utilities::processAbort();
  }

  inline ElementType operator[](PositionType pos) const { return at(pos); }

  inline bool isSubset() const override { return false; }
  const ParentSet* parentSet() const { return this; }

  bool isValid(bool AXOM_UNUSED_PARAM(verboseOutput) = false) const override { return true; }

  AXOM_HOST_DEVICE bool empty() const override { return true; }

  // TODO: Do we need to add iterator stubs here to satisfy some interface?
  //       The result will be invalid, but it may be useful to get the code
  //       to compile, or avoid special logic in the code...
  // iterator begin();
  // iterator end();
  // iterator_pair range();

private:
  void verifyPosition(PositionType pos) const override
  {
    SLIC_ERROR("NullSet has no elements. Cannot access position " << pos << ".");
  }
};

#if 0
/**
 * \brief NullSets are always equal
 * \note Two sets of different types are (currently) considered to be unequal
 */
inline bool operator==(NullSet const&, NullSet const&)
{
  SLIC_WARNING("operator==(NullSet,NullSet)"); return true;
}
/**
 * \brief NullSets are always equal
 * \note Two sets of different types are (currently) considered to be unequal
 */
inline bool operator!=(NullSet const&, NullSet const&)
{
  SLIC_WARNING("operator!=(NullSet,NullSet)"); return false;
}
#endif

}  // end namespace axom::slam
