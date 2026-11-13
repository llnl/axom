// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*!
 * \file primal_tet_intersection_volume_perf.cpp
 * \brief Reproducible volume-only timings, usable unchanged against develop.
 */

#include "axom/config.hpp"
#include "axom/primal.hpp"
#include "axom/core/execution/for_all.hpp"
#include "axom/core/utilities/Timer.hpp"
#include "primal_tet_intersection_volume_data.hpp"

#include "gtest/gtest.h"

#include <algorithm>
#include <iostream>

namespace
{
/*!
 * \brief Times each input family using synchronous execution policies.
 *        Allocation, transfers, reference volumes, and warmup are not timed.
 * \tparam ExecSpace The execution policy.
 * \tparam TryFixOrientation Whether the timed API repairs input orientation.
 */
template <typename ExecSpace, bool TryFixOrientation = true>
void timePolicy()
{
  static_assert(!axom::execution_space<ExecSpace>::async(),
                "Timings require synchronous execution.");
  constexpr axom::IndexType count = 16384;
  const axom::StackArray<const char*, 6> names = {
    {"miss", "contained", "partial", "coplanar", "random", "sliver"}};
  const int allocator = axom::execution_space<ExecSpace>::allocatorID();
  for(int category = 0; category < 6; ++category)
  {
    auto host_pairs = tet_volume_test::makePairs(count, category);
    axom::Array<double> reference_volumes(count, count);
    double expected = 0.;
    for(axom::IndexType index = 0; index < count; ++index)
    {
      const auto& pair = host_pairs[index];
      reference_volumes[index] = axom::primal::clip(pair.first, pair.second, 1.e-10, true).volume();
      expected += reference_volumes[index];
    }
    axom::Array<tet_volume_test::Pair> pairs(host_pairs, allocator);
    axom::Array<double> volumes(count, count, allocator);
    const auto input = pairs.view();
    const auto output = volumes.view();
    axom::StackArray<double, 7> times;
    for(int repetition = -2; repetition < times.size(); ++repetition)
    {
      axom::utilities::Timer timer;
      timer.start();
      axom::for_all<ExecSpace>(count, [=] AXOM_HOST_DEVICE(axom::IndexType index) {
        output[index] = axom::primal::intersection_volume(input[index].first,
                                                          input[index].second,
                                                          1.e-10,
                                                          TryFixOrientation);
      });
      timer.stop();
      if(repetition >= 0)
      {
        times[repetition] = timer.elapsedTimeInMilliSec();
      }
    }
    axom::Array<double> host_volumes(volumes, axom::execution_space<axom::SEQ_EXEC>::allocatorID());
    double actual = 0.;
    for(axom::IndexType index = 0; index < count; ++index)
    {
      const auto& pair = host_pairs[index];
      const double tolerance =
        1.e-9 * axom::utilities::max(pair.first.volume(), pair.second.volume());
      EXPECT_NEAR(host_volumes[index], reference_volumes[index], tolerance);
      actual += host_volumes[index];
    }
    EXPECT_NEAR(actual, expected, 1.e-9 * axom::utilities::max(expected, 1.));
    std::sort(times.begin(), times.end());
    std::cout << "TET_VOLUME," << axom::execution_space<ExecSpace>::name() << ',' << names[category]
              << ',' << count << ',' << times[times.size() / 2] << ',' << actual << ','
              << (TryFixOrientation ? "repair" : "default") << '\n';
  }
}
}  // namespace

TEST(primal_tet_intersection_volume_perf, sequential) { timePolicy<axom::SEQ_EXEC>(); }
TEST(primal_tet_intersection_volume_perf, sequential_default)
{
  timePolicy<axom::SEQ_EXEC, false>();
}

#if defined(AXOM_USE_RAJA) && defined(AXOM_USE_UMPIRE)
  #if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
TEST(primal_tet_intersection_volume_perf, openmp) { timePolicy<axom::OMP_EXEC>(); }
TEST(primal_tet_intersection_volume_perf, openmp_default) { timePolicy<axom::OMP_EXEC, false>(); }
  #endif
  #if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
TEST(primal_tet_intersection_volume_perf, cuda) { timePolicy<axom::CUDA_EXEC<256>>(); }
TEST(primal_tet_intersection_volume_perf, cuda_default)
{
  timePolicy<axom::CUDA_EXEC<256>, false>();
}
  #endif
  #if defined(AXOM_RUNTIME_POLICY_USE_HIP)
TEST(primal_tet_intersection_volume_perf, hip) { timePolicy<axom::HIP_EXEC<256>>(); }
TEST(primal_tet_intersection_volume_perf, hip_default) { timePolicy<axom::HIP_EXEC<256>, false>(); }
  #endif
#endif
