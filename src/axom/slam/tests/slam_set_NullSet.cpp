// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*
 * \file slam_set_NullSet.cpp
 *
 * Unit tests for the NullSet class in Slam.
 */

#include "gtest/gtest.h"

#include "axom/slic.hpp"

#include "axom/slam/Set.hpp"
#include "axom/slam/NullSet.hpp"

TEST(slam_set_nullset, construct)
{
  axom::slam::NullSet<> ns;

  // Test function: isValid()
  EXPECT_TRUE(ns.isValid());

  // Test functions: empty() and size()
  EXPECT_TRUE(ns.empty());
  EXPECT_EQ(0, ns.size());

  // Test that the parent of a nullset is itself
  EXPECT_EQ(ns, *ns.parentSet());

  // A Slam NullSet is not a subset of another set
  EXPECT_FALSE(ns.isSubset());
}

TEST(slam_set_nullset, element_type_is_independent_of_position)
{
  struct Element
  {
    Element() = delete;
    explicit Element(const char*) { }
  };

  const axom::slam::NullSet<int, Element> empty;
  EXPECT_TRUE(empty.isValid());
  EXPECT_TRUE(empty.empty());
  EXPECT_EQ(0, empty.size());
}

TEST(slam_set_nullset, element_access_always_fails)
{
  const axom::slam::NullSet<> empty;
  const axom::slam::Set<>& base = empty;

  axom::slic::ScopedAbortToThrow abort_guard;
  EXPECT_THROW(static_cast<void>(base.at(0)), axom::slic::SlicAbortException);
  EXPECT_THROW(empty[0], axom::slic::SlicAbortException);
}

//----------------------------------------------------------------------

int main(int argc, char* argv[])
{
  int result = 0;
  ::testing::InitGoogleTest(&argc, argv);
  axom::slic::SimpleLogger logger;

  result = RUN_ALL_TESTS();
  return result;
}
