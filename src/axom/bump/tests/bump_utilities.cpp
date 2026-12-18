// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "gtest/gtest.h"

#include "axom/core.hpp"
#include "axom/slic.hpp"
#include "axom/bump.hpp"
#include "axom/bump/SelectedZones.hpp"
#include "axom/bump/utilities/blueprint_utilities.hpp"
#include "axom/bump/tests/blueprint_testing_data_helpers.hpp"
#include "axom/bump/tests/blueprint_testing_helpers.hpp"

#include <conduit/conduit_blueprint_mesh_examples.hpp>

#include <iostream>
#include <algorithm>
#include <vector>

namespace bump = axom::bump;
namespace utils = axom::bump::utilities;

//------------------------------------------------------------------------------
template <typename ExecSpace>
struct test_conduit_allocate
{
  static void test()
  {
    const int allocatorID = axom::execution_space<ExecSpace>::allocatorID();
    const auto conduitAllocatorId = axom::sidre::ConduitMemory::axomAllocIdToConduit(allocatorID);

    EXPECT_TRUE(conduitAllocatorId > 0);

    constexpr int nValues = 100;
    conduit::Node n;
    n.set_allocator(conduitAllocatorId);
    n.set(conduit::DataType::int32(nValues));

    // Make sure we can store some values into the data that were allocated.
    auto nview = utils::make_array_view<int>(n);
    axom::for_all<ExecSpace>(nValues,
                             [=] AXOM_HOST_DEVICE(axom::IndexType index) { nview[index] = index; });

    EXPECT_EQ(n.dtype().number_of_elements(), nValues);

    // Get the values back to the host.
    std::vector<int> hostValues(nValues);
    axom::copy(hostValues.data(), n.as_int32_ptr(), sizeof(int) * nValues);

    // Check that the values were set.
    for(int i = 0; i < nValues; i++)
    {
      EXPECT_EQ(hostValues[i], i);
    }

    // Check zero allocation.
    n.reset();
    n.set_allocator(conduitAllocatorId);
    n.set(conduit::DataType::int32(0));
    EXPECT_EQ(n.dtype().number_of_elements(), 0);

    // Test that nested Nodes inherit their parent's allocator.
    conduit::Node tree;
    tree.set_allocator(conduitAllocatorId);

    auto expectAllocator = [allocatorID](const conduit::Node& node) {
      EXPECT_EQ(axom::sidre::ConduitMemory::conduitAllocIdToAxom(node.allocator()), allocatorID);
    };

    conduit::Node& nested = tree["nested"];
    conduit::Node& childValues = tree["nested/values"];

    expectAllocator(tree);
    expectAllocator(nested);
    expectAllocator(childValues);

    childValues.set(conduit::DataType::int32(nValues));
    EXPECT_EQ(axom::bump::utilities::getAllocatorIDFromNode(childValues), allocatorID);

    auto childView = utils::make_array_view<int>(childValues);
    axom::for_all<ExecSpace>(nValues, [=] AXOM_HOST_DEVICE(axom::IndexType index) {
      childView[index] = 2 * index;
    });

    std::vector<int> hostChildValues(nValues);
    axom::copy(hostChildValues.data(), childValues.as_int32_ptr(), sizeof(int) * nValues);
    for(int i = 0; i < nValues; i++)
    {
      EXPECT_EQ(hostChildValues[i], 2 * i);
    }
  }
};

TEST(bump_utilities, allocate_seq) { test_conduit_allocate<seq_exec>::test(); }
#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
TEST(bump_utilities, allocate_omp) { test_conduit_allocate<omp_exec>::test(); }
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
TEST(bump_utilities, allocate_cuda) { test_conduit_allocate<cuda_exec>::test(); }
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
TEST(bump_utilities, allocate_hip) { test_conduit_allocate<hip_exec>::test(); }
#endif

//------------------------------------------------------------------------------
template <typename ExecSpace>
struct test_conduit_compact_to
{
  static void test()
  {
    constexpr conduit::index_t n = 4;
    axom::Array<double> interleaved {{-1., 1.25, -2., 2.5, -3., 3.75, -4., 5., -5.}};

    const int sourceAllocatorID = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
    int destAllocatorID = axom::execution_space<ExecSpace>::allocatorID();
#if defined(AXOM_USE_UMPIRE)
    if(!axom::execution_space<ExecSpace>::onDevice())
    {
      const int hostAllocatorID = axom::detail::getAllocatorID<axom::MemorySpace::Host>();
      if(hostAllocatorID != sourceAllocatorID)
      {
        destAllocatorID = hostAllocatorID;
      }
    }
#endif
    const auto sourceConduitAllocatorId =
      axom::sidre::ConduitMemory::axomAllocIdToConduit(sourceAllocatorID);

    conduit::Node host;
    host.set_allocator(sourceConduitAllocatorId);
    host["array"].set_external(conduit::DataType(conduit::DataType::FLOAT64_ID,
                                                 n,
                                                 sizeof(double),
                                                 2 * sizeof(double),
                                                 sizeof(double),
                                                 conduit::Endianness::DEFAULT_ID),
                               interleaved.data());
    host["scalar"] = 42;
    host["nested/ids"].set(std::vector<int> {7, 9});
    // NOTE: add the string last so we maintain alignment.
    host["label"] = "compact_to";

    EXPECT_FALSE(host.is_compact());

    const auto conduitAllocatorId = axom::sidre::ConduitMemory::axomAllocIdToConduit(destAllocatorID);
    conduit::Node device;
    device.set_allocator(conduitAllocatorId);
    host.compact_to(device);

    EXPECT_TRUE(device.is_compact());
    EXPECT_TRUE(device.is_contiguous());
    EXPECT_EQ(device.total_bytes_allocated(), device.total_bytes_compact());
    EXPECT_EQ(device.total_bytes_compact(), host.total_bytes_compact());
    EXPECT_EQ(axom::sidre::ConduitMemory::conduitAllocIdToAxom(device.allocator()), destAllocatorID);
    EXPECT_EQ(axom::getAllocatorIDFromPointer(device.data_ptr()), destAllocatorID);
    EXPECT_EQ(axom::bump::utilities::getAllocatorIDFromNode(device["array"]), destAllocatorID);
    EXPECT_EQ(axom::bump::utilities::getAllocatorIDFromNode(device["scalar"]), destAllocatorID);
    EXPECT_EQ(axom::bump::utilities::getAllocatorIDFromNode(device["label"]), destAllocatorID);
    EXPECT_EQ(axom::bump::utilities::getAllocatorIDFromNode(device["nested/ids"]), destAllocatorID);

    EXPECT_EQ(device["array"].dtype().stride(), device["array"].dtype().element_bytes());
    EXPECT_EQ(device["nested/ids"].dtype().stride(), device["nested/ids"].dtype().element_bytes());

    auto arrayView = utils::make_array_view<double>(device["array"]);
    auto scalarView = utils::make_array_view<int>(device["scalar"]);
    auto idsView = utils::make_array_view<int>(device["nested/ids"]);

    axom::ReduceSum<ExecSpace, double> arraySumReduce(0.);
    axom::for_all<ExecSpace>(n, [=] AXOM_HOST_DEVICE(axom::IndexType index) {
      arraySumReduce += arrayView[index];
    });
    EXPECT_DOUBLE_EQ(arraySumReduce.get(), 12.5);

    axom::ReduceSum<ExecSpace, int> scalarReduce(0);
    axom::for_all<ExecSpace>(1, [=] AXOM_HOST_DEVICE(axom::IndexType) {
      scalarReduce += scalarView[0];
    });
    EXPECT_EQ(scalarReduce.get(), 42);

    axom::ReduceSum<ExecSpace, int> idsReduce(0);
    axom::for_all<ExecSpace>(idsView.size(), [=] AXOM_HOST_DEVICE(axom::IndexType index) {
      idsReduce += idsView[index];
    });
    EXPECT_EQ(idsReduce.get(), 16);

    conduit::Node newHost;
    device.compact_to(newHost);

    EXPECT_TRUE(newHost.is_compact());
    EXPECT_TRUE(newHost.is_contiguous());
    EXPECT_EQ(newHost["array"].dtype().stride(), newHost["array"].dtype().element_bytes());

    auto newHostArray = newHost["array"].as_double_accessor();
    ASSERT_EQ(newHostArray.number_of_elements(), n);
    EXPECT_DOUBLE_EQ(newHostArray[0], 1.25);
    EXPECT_DOUBLE_EQ(newHostArray[1], 2.5);
    EXPECT_DOUBLE_EQ(newHostArray[2], 3.75);
    EXPECT_DOUBLE_EQ(newHostArray[3], 5.);
    EXPECT_EQ(newHost["scalar"].to_int(), 42);
    EXPECT_EQ(newHost["label"].as_string(), std::string("compact_to"));

    auto newHostIds = newHost["nested/ids"].as_int_accessor();
    ASSERT_EQ(newHostIds.number_of_elements(), 2);
    EXPECT_EQ(newHostIds[0], 7);
    EXPECT_EQ(newHostIds[1], 9);
  }
};

TEST(bump_utilities, compact_to_seq) { test_conduit_compact_to<seq_exec>::test(); }
#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
TEST(bump_utilities, compact_to_omp) { test_conduit_compact_to<omp_exec>::test(); }
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
TEST(bump_utilities, compact_to_cuda) { test_conduit_compact_to<cuda_exec>::test(); }
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
TEST(bump_utilities, compact_to_hip) { test_conduit_compact_to<hip_exec>::test(); }
#endif

//------------------------------------------------------------------------------
template <typename ExecSpace>
struct test_conduit_copy_compacted_coordset
{
  static void expectHostCoordset(const conduit::Node& coordset)
  {
    EXPECT_EQ(coordset["type"].as_string(), std::string("explicit"));
    EXPECT_EQ(coordset["extra"].as_string(), std::string("xyz"));

    const auto x = coordset["values/x"].as_double_accessor();
    const auto y = coordset["values/y"].as_double_accessor();
    const auto z = coordset["values/z"].as_double_accessor();

    ASSERT_EQ(x.number_of_elements(), 10);
    ASSERT_EQ(y.number_of_elements(), 10);
    ASSERT_EQ(z.number_of_elements(), 10);

    for(axom::IndexType i = 0; i < 10; i++)
    {
      EXPECT_DOUBLE_EQ(x[i], static_cast<double>(i));
      EXPECT_DOUBLE_EQ(y[i], 10. + static_cast<double>(i));
      EXPECT_DOUBLE_EQ(z[i], 20. + static_cast<double>(i));
    }
  }

  static void expectCopiedCoordset(const conduit::Node& coordset)
  {
    EXPECT_EQ(utils::hostReadString(coordset["type"]), std::string("explicit"));
    EXPECT_EQ(utils::hostReadString(coordset["extra"]), std::string("xyz"));

    const auto x = utils::hostReadArray<double>(coordset["values/x"]);
    const auto y = utils::hostReadArray<double>(coordset["values/y"]);
    const auto z = utils::hostReadArray<double>(coordset["values/z"]);

    ASSERT_EQ(x.size(), 10);
    ASSERT_EQ(y.size(), 10);
    ASSERT_EQ(z.size(), 10);

    for(axom::IndexType i = 0; i < 10; i++)
    {
      EXPECT_DOUBLE_EQ(x[i], static_cast<double>(i));
      EXPECT_DOUBLE_EQ(y[i], 10. + static_cast<double>(i));
      EXPECT_DOUBLE_EQ(z[i], 20. + static_cast<double>(i));
    }
  }

  static void test()
  {
    axom::StackArray<double, 30> xyz {{0.,  10., 20., 1.,  11., 21., 2.,  12., 22., 3.,
                                       13., 23., 4.,  14., 24., 5.,  15., 25., 6.,  16.,
                                       26., 7.,  17., 27., 8.,  18., 28., 9.,  19., 29.}};

    conduit::Node coordset;
    coordset["extra"] = "xyz";
    coordset["type"] = "explicit";
    coordset["values/x"].set_external(conduit::DataType(conduit::DataType::FLOAT64_ID,
                                                        10,
                                                        0,
                                                        3 * sizeof(double),
                                                        sizeof(double),
                                                        conduit::Endianness::DEFAULT_ID),
                                      xyz.data());
    coordset["values/y"].set_external(conduit::DataType(conduit::DataType::FLOAT64_ID,
                                                        10,
                                                        sizeof(double),
                                                        3 * sizeof(double),
                                                        sizeof(double),
                                                        conduit::Endianness::DEFAULT_ID),
                                      xyz.data());
    coordset["values/z"].set_external(conduit::DataType(conduit::DataType::FLOAT64_ID,
                                                        10,
                                                        2 * sizeof(double),
                                                        3 * sizeof(double),
                                                        sizeof(double),
                                                        conduit::Endianness::DEFAULT_ID),
                                      xyz.data());

    expectHostCoordset(coordset);

    conduit::Node copied_from_strided;
    utils::copy<ExecSpace>(copied_from_strided, coordset);
    expectCopiedCoordset(copied_from_strided);

    conduit::Node compacted_coordset;
    coordset.compact_to(compacted_coordset);

    EXPECT_TRUE(compacted_coordset.is_compact());
    EXPECT_EQ(compacted_coordset["values/x"].data_ptr(), compacted_coordset["values/y"].data_ptr());
    EXPECT_EQ(compacted_coordset["values/x"].data_ptr(), compacted_coordset["values/z"].data_ptr());
    EXPECT_NE(compacted_coordset["values/x"].element_ptr(0),
              compacted_coordset["values/y"].element_ptr(0));
    EXPECT_NE(compacted_coordset["values/y"].element_ptr(0),
              compacted_coordset["values/z"].element_ptr(0));
    expectHostCoordset(compacted_coordset);

    conduit::Node copied_from_compact;
    utils::copy<ExecSpace>(copied_from_compact, compacted_coordset);
    expectCopiedCoordset(copied_from_compact);
  }
};

TEST(bump_utilities, copy_compacted_coordset_seq)
{
  test_conduit_copy_compacted_coordset<seq_exec>::test();
}
#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
TEST(bump_utilities, copy_compacted_coordset_omp)
{
  test_conduit_copy_compacted_coordset<omp_exec>::test();
}
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
TEST(bump_utilities, copy_compacted_coordset_cuda)
{
  test_conduit_copy_compacted_coordset<cuda_exec>::test();
}
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
TEST(bump_utilities, copy_compacted_coordset_hip)
{
  test_conduit_copy_compacted_coordset<hip_exec>::test();
}
#endif

//------------------------------------------------------------------------------
template <typename ExecSpace>
struct test_conduit_host_read
{
  static void test(bool checkDeviceAllocated = false)
  {
    conduit::Node host;
    host["int_scalar"] = 42;
    host["double_scalar"] = 3.25;
    host["label"] = "host_read";
    host["int_array"].set(std::vector<int> {5, 10, 15, 20});
    host["double_array"].set(std::vector<double> {1.25, 2.5, 3.75});

    EXPECT_EQ(utils::hostRead<int>(host["int_scalar"]), 42);
    EXPECT_EQ(utils::hostReadInt(host["int_scalar"]), 42);
    EXPECT_DOUBLE_EQ(utils::hostRead<double>(host["double_scalar"]), 3.25);
    EXPECT_DOUBLE_EQ(utils::hostReadDouble(host["double_scalar"]), 3.25);
    EXPECT_EQ(utils::hostRead<std::string>(host["label"]), std::string("host_read"));
    EXPECT_EQ(utils::hostReadString(host["label"]), std::string("host_read"));

    conduit::Node device;
    utils::copy<ExecSpace>(device, host);

    EXPECT_EQ(utils::hostReadInt(device["int_scalar"]), 42);
    EXPECT_DOUBLE_EQ(utils::hostReadDouble(device["double_scalar"]), 3.25);
    EXPECT_EQ(utils::hostReadString(device["label"]), std::string("host_read"));

    const auto intValues = utils::hostReadArray<int>(device["int_array"]);
    ASSERT_EQ(intValues.size(), 4);
    EXPECT_EQ(intValues[0], 5);
    EXPECT_EQ(intValues[1], 10);
    EXPECT_EQ(intValues[2], 15);
    EXPECT_EQ(intValues[3], 20);

    const auto doubleValues = utils::hostReadArray<double>(device["double_array"]);
    ASSERT_EQ(doubleValues.size(), 3);
    EXPECT_DOUBLE_EQ(doubleValues[0], 1.25);
    EXPECT_DOUBLE_EQ(doubleValues[1], 2.5);
    EXPECT_DOUBLE_EQ(doubleValues[2], 3.75);

    if(checkDeviceAllocated)
    {
      EXPECT_TRUE(utils::isDeviceAllocated(device["int_scalar"]));
      EXPECT_TRUE(utils::isDeviceAllocated(device["double_scalar"]));
      EXPECT_TRUE(utils::isDeviceAllocated(device["label"]));
      EXPECT_TRUE(utils::isDeviceAllocated(device["int_array"]));
      EXPECT_TRUE(utils::isDeviceAllocated(device["double_array"]));
    }
  }
};

TEST(bump_utilities, host_read_seq) { test_conduit_host_read<seq_exec>::test(); }
#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
TEST(bump_utilities, host_read_omp) { test_conduit_host_read<omp_exec>::test(); }
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
TEST(bump_utilities, host_read_cuda) { test_conduit_host_read<cuda_exec>::test(true); }
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
TEST(bump_utilities, host_read_hip) { test_conduit_host_read<hip_exec>::test(true); }
#endif

TEST(bump_utilities, host_read_rejects_non_leaf_nodes)
{
  axom::slic::ScopedAbortToThrow abort_guard;

  conduit::Node empty, object, list, array;
  object["child"] = 5;
  list.append() = 7;
  array.set(std::vector<int> {1, 2});

  EXPECT_THROW(utils::hostRead<int>(empty), axom::slic::SlicAbortException);
  EXPECT_THROW(utils::hostRead<int>(object), axom::slic::SlicAbortException);
  EXPECT_THROW(utils::hostRead<int>(list), axom::slic::SlicAbortException);
  EXPECT_THROW(utils::hostRead<int>(array), axom::slic::SlicAbortException);
}

//------------------------------------------------------------------------------
template <typename ExecSpace>
struct test_conduit_host_read_nested_copy
{
  static void test()
  {
    conduit::Node host;
    host["metadata/count"] = 42;
    host["metadata/scale"] = 3.25;
    host["metadata/label"] = "nested_host_read";
    host["fields/ids"].set(std::vector<int> {2, 4, 6, 8});
    host["fields/weights"].set(std::vector<double> {1.5, 2.5, 3.5});

    conduit::Node copied;
    utils::copy<ExecSpace>(copied, host);

    EXPECT_EQ(utils::hostReadInt(copied["metadata/count"]), 42);
    EXPECT_DOUBLE_EQ(utils::hostReadDouble(copied["metadata/scale"]), 3.25);
    EXPECT_EQ(utils::hostReadString(copied["metadata/label"]), std::string("nested_host_read"));

    const auto ids = utils::hostReadArray<int>(copied["fields/ids"]);
    ASSERT_EQ(ids.size(), 4);
    EXPECT_EQ(ids[0], 2);
    EXPECT_EQ(ids[1], 4);
    EXPECT_EQ(ids[2], 6);
    EXPECT_EQ(ids[3], 8);

    const auto weights = utils::hostReadArray<double>(copied["fields/weights"]);
    ASSERT_EQ(weights.size(), 3);
    EXPECT_DOUBLE_EQ(weights[0], 1.5);
    EXPECT_DOUBLE_EQ(weights[1], 2.5);
    EXPECT_DOUBLE_EQ(weights[2], 3.5);
  }
};

TEST(bump_utilities, host_read_nested_copy_seq)
{
  test_conduit_host_read_nested_copy<seq_exec>::test();
}
#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
TEST(bump_utilities, host_read_nested_copy_omp)
{
  test_conduit_host_read_nested_copy<omp_exec>::test();
}
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
TEST(bump_utilities, host_read_nested_copy_cuda)
{
  test_conduit_host_read_nested_copy<cuda_exec>::test();
}
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
TEST(bump_utilities, host_read_nested_copy_hip)
{
  test_conduit_host_read_nested_copy<hip_exec>::test();
}
#endif

//------------------------------------------------------------------------------
template <typename ExecSpace>
struct test_blueprint_find_reference_node
{
  static void test()
  {
    conduit::Node host;
    host["coordsets/coords/type"] = "uniform";
    host["coordsets/coords/dims/i"] = 5;
    host["coordsets/coords/dims/j"] = 4;
    host["topologies/mesh/type"] = "uniform";
    host["topologies/mesh/coordset"] = "coords";

    conduit::Node copied;
    utils::copy<ExecSpace>(copied, host);

    const conduit::Node* coordset = utils::findReferenceNode(copied["topologies/mesh"], "coordset");
    ASSERT_NE(coordset, nullptr);
    EXPECT_EQ(coordset->path(), "coordsets/coords");
    EXPECT_EQ(utils::hostReadString(coordset->fetch_existing("type")), std::string("uniform"));

    const auto axes = utils::coordsetAxes(*coordset);
    ASSERT_EQ(axes.size(), 2);
    EXPECT_EQ(axes[0], "x");
    EXPECT_EQ(axes[1], "y");

    EXPECT_EQ(utils::findReferenceNode(copied["coordsets/coords"], "topology"), nullptr);
  }
};

TEST(bump_utilities, find_reference_node_seq)
{
  test_blueprint_find_reference_node<seq_exec>::test();
}
#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
TEST(bump_utilities, find_reference_node_omp)
{
  test_blueprint_find_reference_node<omp_exec>::test();
}
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
TEST(bump_utilities, find_reference_node_cuda)
{
  test_blueprint_find_reference_node<cuda_exec>::test();
}
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
TEST(bump_utilities, find_reference_node_hip)
{
  test_blueprint_find_reference_node<hip_exec>::test();
}
#endif

//------------------------------------------------------------------------------
AXOM_CUDA_TEST(bump_utilities, make_array_view_interleaved_seq)
{
  constexpr conduit::index_t n = 4;
  axom::Array<double> interleaved {{-1., 10., -2., 20., -3., 30., -4., 40., -5.}};
  conduit::Node n_data;
  n_data.set_external(conduit::DataType(conduit::DataType::FLOAT64_ID,
                                        n,
                                        sizeof(double),
                                        2 * sizeof(double),
                                        sizeof(double),
                                        conduit::Endianness::DEFAULT_ID),
                      interleaved.data());

  auto view = utils::make_array_view<double>(n_data);
  EXPECT_EQ(view.size(), n);

  axom::for_all<seq_exec>(n, [=] AXOM_HOST_DEVICE(axom::IndexType index) {
    view[index] = static_cast<double>((index + 1) * 100);
  });

  EXPECT_EQ(interleaved[0], -1.);
  EXPECT_EQ(interleaved[1], 100.);
  EXPECT_EQ(interleaved[2], -2.);
  EXPECT_EQ(interleaved[3], 200.);
  EXPECT_EQ(interleaved[4], -3.);
  EXPECT_EQ(interleaved[5], 300.);
  EXPECT_EQ(interleaved[6], -4.);
  EXPECT_EQ(interleaved[7], 400.);
  EXPECT_EQ(interleaved[8], -5.);
}

//------------------------------------------------------------------------------
template <typename ExecSpace>
struct test_copy_braid
{
  static void test()
  {
    conduit::Node hostMesh;
    create(hostMesh);

    // host->device
    conduit::Node deviceMesh;
    utils::copy<ExecSpace>(deviceMesh, hostMesh);

    // Run some minmax operations on device (proves that the data was in the right place) and check the results.

    constexpr double eps = 1.e-7;

    auto x = bump::MinMax<ExecSpace, double>::execute(deviceMesh["coordsets/coords/values/x"]);
    //std::cout << std::setw(16) << "x={" << x.first << ", " << x.second << "}\n";
    EXPECT_NEAR(x.first, -10., eps);
    EXPECT_NEAR(x.second, 10., eps);

    auto y = bump::MinMax<ExecSpace, double>::execute(deviceMesh["coordsets/coords/values/y"]);
    //std::cout << std::setw(16) << "y={" << y.first << ", " << y.second << "}\n";
    EXPECT_NEAR(y.first, -10., eps);
    EXPECT_NEAR(y.second, 10., eps);

    auto c =
      bump::MinMax<ExecSpace, double>::execute(deviceMesh["topologies/mesh/elements/connectivity"]);
    //std::cout << std::setw(16) << "conn={" << c.first << ", " << c.second << "}\n";
    EXPECT_NEAR(c.first, 0., eps);
    EXPECT_NEAR(c.second, 999., eps);

    auto r = bump::MinMax<ExecSpace, double>::execute(deviceMesh["fields/radial/values"]);
    //std::cout << std::setw(16) << "radial={" << r.first << ", " << r.second << "}\n";
    EXPECT_NEAR(r.first, 19.2450089729875, eps);
    EXPECT_NEAR(r.second, 173.205080756888, eps);

    // Test copying an empty Node from device to host.
    conduit::Node emptyDeviceMesh, emptyHostMesh;
    utils::copy<ExecSpace>(emptyHostMesh, emptyDeviceMesh);
    EXPECT_TRUE(emptyHostMesh.dtype().is_empty());
  }

  static void create(conduit::Node& mesh)
  {
    const int d[3] = {10, 10, 10};
    conduit::blueprint::mesh::examples::braid("hexs", d[0], d[1], d[2], mesh);
  }
};

TEST(bump_utilities, copy_seq) { test_copy_braid<seq_exec>::test(); }

#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
TEST(bump_utilities, copy_omp) { test_copy_braid<omp_exec>::test(); }
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
TEST(bump_utilities, copy_cuda) { test_copy_braid<cuda_exec>::test(); }
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
TEST(bump_utilities, copy_hip) { test_copy_braid<hip_exec>::test(); }
#endif

TEST(bump_utilities, copy_single_cell_arrays)
{
  conduit::Node mesh, copied;
  axom::blueprint::testing::data::make_one_hex(mesh);
  mesh["state/domain_id"] = 3;
  mesh["fields/mask/topology"] = "topo";
  mesh["fields/mask/association"] = "element";
  mesh["fields/mask/values"].set(std::vector<int> {7});

  // The registered Axom allocator is distinct from Conduit's default even on the host.
  utils::copy<seq_exec>(copied, mesh);
  const auto destAllocator =
    axom::sidre::ConduitMemory::axomAllocIdToConduit(axom::execution_space<seq_exec>::allocatorID());
  EXPECT_EQ(copied["fields/mask/values"].allocator(), destAllocator);
  EXPECT_EQ(copied["topologies/topo/elements/sizes"].allocator(), destAllocator);
  EXPECT_EQ(copied["topologies/topo/elements/offsets"].allocator(), destAllocator);
  EXPECT_EQ(copied["state/domain_id"].allocator(), destAllocator);
  conduit::Node info;
  EXPECT_FALSE(mesh.diff(copied, info)) << info.to_yaml();
}

#if defined(AXOM_RUNTIME_POLICY_USE_CUDA) || defined(AXOM_RUNTIME_POLICY_USE_HIP)
TEST(bump_utilities, selected_zones_reject_host_source_for_device)
{
  #if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
  using ExecSpace = cuda_exec;
  #else
  using ExecSpace = hip_exec;
  #endif

  conduit::Node options;
  options["selectedZones"].set(std::vector<axom::IndexType> {0});
  axom::slic::ScopedAbortToThrow abort_guard;
  EXPECT_THROW((bump::SelectedZones<ExecSpace> {1, options}), axom::slic::SlicAbortException);
}
#endif

TEST(bump_utilities, fill_from_node_lengths)
{
  axom::slic::ScopedAbortToThrow abort_guard;

  conduit::Node n;
  n["exact"].set(std::vector<int> {2, 3});
  n["long"].set(std::vector<int> {4, 5, 6});
  n["short"].set(std::vector<int> {7});
  n["double_long"].set(std::vector<double> {1.5, 2.5, 3.5});

  axom::StackArray<int, 2> arr {{-1, -1}};
  EXPECT_FALSE(utils::fillFromNode(n, "missing", arr));
  EXPECT_EQ(arr[0], -1);

  EXPECT_TRUE(utils::fillFromNode(n, "exact", arr));
  EXPECT_EQ(arr[0], 2);
  EXPECT_EQ(arr[1], 3);

  // Extra values are ignored.
  EXPECT_TRUE(utils::fillFromNode(n, "long", arr));
  EXPECT_EQ(arr[0], 4);
  EXPECT_EQ(arr[1], 5);

  axom::StackArray<double, 2> darr {{-1., -1.}};
  EXPECT_TRUE(utils::fillFromNode(n, "double_long", darr));
  EXPECT_DOUBLE_EQ(darr[0], 1.5);
  EXPECT_DOUBLE_EQ(darr[1], 2.5);

  // Too few values would read past the end of the node's data.
  EXPECT_THROW(utils::fillFromNode(n, "short", arr), axom::slic::SlicAbortException);
}

template <typename ExecSpace>
struct test_fill_from_node_after_copy
{
  static void test()
  {
    conduit::Node host;
    host["ints"].set(std::vector<int> {8, 9, 10});
    host["weights"].set(std::vector<double> {0.25, 0.5});

    conduit::Node copied;
    utils::copy<ExecSpace>(copied, host);

    axom::StackArray<int, 2> ints {{-1, -1}};
    EXPECT_TRUE(utils::fillFromNode(copied, "ints", ints));
    EXPECT_EQ(ints[0], 8);
    EXPECT_EQ(ints[1], 9);

    axom::StackArray<double, 2> weights {{-1., -1.}};
    EXPECT_TRUE(utils::fillFromNode(copied, "weights", weights));
    EXPECT_DOUBLE_EQ(weights[0], 0.25);
    EXPECT_DOUBLE_EQ(weights[1], 0.5);
  }
};

TEST(bump_utilities, fill_from_node_after_copy_seq)
{
  test_fill_from_node_after_copy<seq_exec>::test();
}
#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
TEST(bump_utilities, fill_from_node_after_copy_omp)
{
  test_fill_from_node_after_copy<omp_exec>::test();
}
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
TEST(bump_utilities, fill_from_node_after_copy_cuda)
{
  test_fill_from_node_after_copy<cuda_exec>::test();
}
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
TEST(bump_utilities, fill_from_node_after_copy_hip)
{
  test_fill_from_node_after_copy<hip_exec>::test();
}
#endif

TEST(bump_utilities, conduit_single_value_vector_matches_scalar_representation)
{
  conduit::Node scalar, vector_int, vector_float;
  scalar.set(7);
  vector_int.set(std::vector<int> {7});
  vector_float.set(std::vector<float> {3.5f});

  EXPECT_EQ(scalar.dtype().id(), vector_int.dtype().id());
  EXPECT_EQ(scalar.dtype().number_of_elements(), 1);
  EXPECT_EQ(vector_int.dtype().number_of_elements(), 1);
  EXPECT_EQ(scalar.dtype().element_bytes(), vector_int.dtype().element_bytes());
  EXPECT_EQ(scalar.total_bytes_allocated(), vector_int.total_bytes_allocated());
  EXPECT_FALSE(scalar.is_data_external());
  EXPECT_FALSE(vector_int.is_data_external());

  EXPECT_EQ(vector_int.to_int(), 7);
  EXPECT_EQ(vector_float.dtype().number_of_elements(), 1);
  EXPECT_FLOAT_EQ(vector_float.to_float(), 3.5f);
}

//------------------------------------------------------------------------------
// Bump uses topology node ids to access flat vertex fields.
// A strided field's offsets and strides must match the topology.
//------------------------------------------------------------------------------
TEST(bump_utilities, validate_vertex_field_indexing_compact)
{
  conduit::Node mesh;
  conduit::blueprint::mesh::examples::braid("hexs", 4, 4, 4, mesh);

  EXPECT_NO_FATAL_FAILURE(
    utils::validateVertexFieldIndexing(mesh["topologies/mesh"], mesh["fields/braid"], "braid"));
}

TEST(bump_utilities, validate_vertex_field_indexing_strided_matching)
{
  // Conduit's strided_structured example gives the field and topology the same layout.
  conduit::Node mesh;
  axom::blueprint::testing::data::strided_structured<2>(mesh);

  ASSERT_TRUE(mesh.has_path("topologies/mesh/elements/dims/offsets"));
  ASSERT_TRUE(mesh.has_path("fields/vert_vals/offsets"));

  EXPECT_TRUE(
    utils::vertexFieldIndexingError(mesh["topologies/mesh"], mesh["fields/vert_vals"], "vert_vals")
      .empty());
  EXPECT_NO_FATAL_FAILURE(utils::validateVertexFieldIndexing(mesh["topologies/mesh"],
                                                             mesh["fields/vert_vals"],
                                                             "vert_vals"));
}

TEST(bump_utilities, validate_vertex_field_indexing_rejects_mismatch)
{
  axom::slic::ScopedAbortToThrow abort_guard;

  conduit::Node mesh;
  axom::blueprint::testing::data::strided_structured<2>(mesh);

  // Change one field offset.
  // Without this check, Bump would read shifted values and place the contour incorrectly.
  {
    conduit::Node perturbed;
    perturbed.set(mesh);
    conduit::int_accessor off = perturbed["fields/vert_vals/offsets"].as_int_accessor();
    std::vector<int> shifted;
    for(conduit::index_t i = 0; i < off.number_of_elements(); i++)
    {
      shifted.push_back(off[i] + (i == 0 ? 1 : 0));
    }
    perturbed["fields/vert_vals/offsets"].set(shifted);

    const auto error = utils::vertexFieldIndexingError(perturbed["topologies/mesh"],
                                                       perturbed["fields/vert_vals"],
                                                       "vert_vals");
    EXPECT_NE(error.find("layouts must match"), std::string::npos);
    EXPECT_THROW(utils::validateVertexFieldIndexing(perturbed["topologies/mesh"],
                                                    perturbed["fields/vert_vals"],
                                                    "vert_vals"),
                 axom::slic::SlicAbortException);
  }

  // Strided fields require strides. Offsets are optional.
  {
    conduit::Node offsets_only;
    offsets_only.set(mesh);
    offsets_only["fields/vert_vals"].remove("strides");
    const auto error = utils::vertexFieldIndexingError(offsets_only["topologies/mesh"],
                                                       offsets_only["fields/vert_vals"],
                                                       "vert_vals");
    EXPECT_NE(error.find("offsets but no strides"), std::string::npos);
    EXPECT_THROW(utils::validateVertexFieldIndexing(offsets_only["topologies/mesh"],
                                                    offsets_only["fields/vert_vals"],
                                                    "vert_vals"),
                 axom::slic::SlicAbortException);
  }

  // Reject field layout metadata on a compact topology.
  {
    conduit::Node compact;
    conduit::blueprint::mesh::examples::braid("hexs", 4, 4, 4, compact);
    compact["fields/braid/offsets"].set(std::vector<int> {1, 0, 0});
    compact["fields/braid/strides"].set(std::vector<int> {1, 4, 16});

    EXPECT_THROW(utils::validateVertexFieldIndexing(compact["topologies/mesh"],
                                                    compact["fields/braid"],
                                                    "braid"),
                 axom::slic::SlicAbortException);
  }
}

TEST(bump_utilities, validate_vertex_field_indexing_resolves_defaults)
{
  axom::slic::ScopedAbortToThrow abort_guard;

  // The topology omits offsets, so they default to 0. The field explicitly uses [0, 0].
  conduit::Node mesh;
  axom::blueprint::testing::data::strided_structured<2>(mesh);
  mesh["topologies/mesh/elements/dims"].remove("offsets");
  conduit::Node& n_field = mesh["fields/vert_vals"];
  conduit::index_t* offsets = n_field["offsets"].value();
  offsets[0] = 0;
  offsets[1] = 0;
  EXPECT_NO_THROW(utils::validateVertexFieldIndexing(mesh["topologies/mesh"], n_field, "vert_vals"));

  // An explicit compact field layout matches a compact structured topology.
  conduit::Node compact;
  conduit::blueprint::mesh::examples::braid("structured", 4, 5, 0, compact);
  conduit::Node& n_compactField = compact["fields/braid"];
  n_compactField["offsets"].set(std::vector<conduit::index_t> {0, 0});
  n_compactField["strides"].set(std::vector<conduit::index_t> {1, 4});
  EXPECT_NO_THROW(
    utils::validateVertexFieldIndexing(compact["topologies/mesh"], n_compactField, "braid"));

  // Strided topology metadata requires strides, like strided field metadata.
  conduit::Node offsets_only_topology;
  offsets_only_topology.set(mesh);
  offsets_only_topology["topologies/mesh/elements/dims/offsets"].set(
    std::vector<conduit::index_t> {0, 0});
  offsets_only_topology["topologies/mesh/elements/dims"].remove("strides");
  EXPECT_THROW(utils::validateVertexFieldIndexing(offsets_only_topology["topologies/mesh"],
                                                  offsets_only_topology["fields/vert_vals"],
                                                  "vert_vals"),
               axom::slic::SlicAbortException);

  // A different j-stride on the same compact topology is rejected.
  conduit::index_t* strides = n_compactField["strides"].value();
  strides[1] = 5;
  EXPECT_THROW(
    utils::validateVertexFieldIndexing(compact["topologies/mesh"], n_compactField, "braid"),
    axom::slic::SlicAbortException);
}

TEST(bump_utilities, validate_vertex_field_indexing_rejects_stride_mismatch)
{
  axom::slic::ScopedAbortToThrow abort_guard;

  conduit::Node mesh;
  axom::blueprint::testing::data::strided_structured<2>(mesh);

  // Same offsets, different j-stride.
  conduit::Node& n_field = mesh["fields/vert_vals"];
  conduit::index_t* strides = n_field["strides"].value();
  strides[1] += 1;

  EXPECT_THROW(utils::validateVertexFieldIndexing(mesh["topologies/mesh"], n_field, "vert_vals"),
               axom::slic::SlicAbortException);
}

TEST(bump_utilities, validate_vertex_field_indexing_rejects_topology_i_stride)
{
  axom::slic::ScopedAbortToThrow abort_guard;

  // StructuredTopologyView::zone() assumes adjacent corners differ by 1 in i.
  conduit::Node mesh;
  axom::blueprint::testing::data::strided_structured<2>(mesh);
  conduit::int_accessor topoStrides = mesh["topologies/mesh/elements/dims/strides"].as_int_accessor();
  const std::vector<int> wide {2, topoStrides[1] * 2};
  mesh["topologies/mesh/elements/dims/strides"].set(wide);
  mesh["fields/vert_vals"].remove("offsets");
  mesh["fields/vert_vals"].remove("strides");

  EXPECT_THROW(utils::validateVertexFieldIndexing(mesh["topologies/mesh"],
                                                  mesh["fields/vert_vals"],
                                                  "vert_vals"),
               axom::slic::SlicAbortException);
}

TEST(bump_utilities, validate_vertex_field_indexing_strided_topology_plain_field)
{
  // Without field layout metadata, topology node ids index the values directly,
  // which is correct when the field is sized like the coordset.
  conduit::Node mesh;
  axom::blueprint::testing::data::strided_structured<2>(mesh);
  conduit::Node& n_field = mesh["fields/vert_vals"];
  n_field.remove("offsets");
  n_field.remove("strides");

  EXPECT_NO_FATAL_FAILURE(
    utils::validateVertexFieldIndexing(mesh["topologies/mesh"], n_field, "vert_vals"));
}

template <typename ExecSpace>
void test_validate_vertex_field_indexing_memory()
{
  axom::slic::ScopedAbortToThrow abort_guard;

  conduit::Node hostMesh, deviceMesh;
  axom::blueprint::testing::data::strided_structured<3>(hostMesh);
  utils::copy<ExecSpace>(deviceMesh, hostMesh);
  EXPECT_NO_THROW(utils::validateVertexFieldIndexing(deviceMesh["topologies/mesh"],
                                                     deviceMesh["fields/vert_vals"],
                                                     "vert_vals"));

  const auto& host_dims = hostMesh.fetch_existing("topologies/mesh/elements/dims");
  auto& mixed_dims = deviceMesh.fetch_existing("topologies/mesh/elements/dims");
  mixed_dims["j"].set_external(host_dims.fetch_existing("j"));
  mixed_dims["offsets"].set_external(host_dims.fetch_existing("offsets"));
  EXPECT_NO_THROW(utils::validateVertexFieldIndexing(deviceMesh["topologies/mesh"],
                                                     deviceMesh["fields/vert_vals"],
                                                     "vert_vals"));

  // Shift the field's k-offset, then copy the bad metadata to ExecSpace memory.
  conduit::index_t* offsets = hostMesh["fields/vert_vals/offsets"].value();
  offsets[2] += 1;
  utils::copy<ExecSpace>(deviceMesh, hostMesh);
  EXPECT_THROW(utils::validateVertexFieldIndexing(deviceMesh["topologies/mesh"],
                                                  deviceMesh["fields/vert_vals"],
                                                  "vert_vals"),
               axom::slic::SlicAbortException);
}

TEST(bump_utilities, validate_vertex_field_indexing_memory_seq)
{
  test_validate_vertex_field_indexing_memory<seq_exec>();
}
#if defined(AXOM_USE_OPENMP)
TEST(bump_utilities, validate_vertex_field_indexing_memory_omp)
{
  test_validate_vertex_field_indexing_memory<omp_exec>();
}
#endif
#if defined(AXOM_USE_CUDA)
TEST(bump_utilities, validate_vertex_field_indexing_memory_cuda)
{
  test_validate_vertex_field_indexing_memory<cuda_exec>();
}
#endif
#if defined(AXOM_USE_HIP)
TEST(bump_utilities, validate_vertex_field_indexing_memory_hip)
{
  test_validate_vertex_field_indexing_memory<hip_exec>();
}
#endif

//------------------------------------------------------------------------------
int main(int argc, char* argv[])
{
  int result = 0;
  ::testing::InitGoogleTest(&argc, argv);
  axom::slic::SimpleLogger logger;

  result = RUN_ALL_TESTS();
  return result;
}
