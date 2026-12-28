// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

// axom includes
#include "axom/config.hpp"
#include "axom/core.hpp"
#include "axom/primal.hpp"
#include "axom/mint.hpp"

#include "axom/spin/BVH.hpp"
#include "axom/spin/UniformGrid.hpp"

// gtest includes
#include "gtest/gtest.h"

#include <algorithm>
#include <atomic>
#include <vector>

// Uncomment the following for debugging
//#define VTK_DEBUG

//------------------------------------------------------------------------------
// HELPER METHODS
//------------------------------------------------------------------------------
namespace
{
namespace primal = axom::primal;
namespace spin = axom::spin;
namespace mint = axom::mint;
namespace numerics = axom::numerics;
namespace xargs = mint::xargs;

using IndexType = axom::IndexType;

constexpr double EPS = 1e-6;

using DefaultLinearBVH = spin::policy::LinearBVH<double, 2, axom::SEQ_EXEC>;
using SinglePrimitiveLinearBVH =
  spin::policy::LinearBVH<double, 2, axom::SEQ_EXEC, spin::policy::LinearBVHType::SinglePrimitiveLeaves>;

static_assert(std::is_same_v<DefaultLinearBVH, SinglePrimitiveLinearBVH>,
              "SinglePrimitiveLeaves must remain LinearBVH's default leaf representation.");

//------------------------------------------------------------------------------
template <typename FloatType, int NDIMS>
void dump_ray(const std::string& file, FloatType t, const primal::Ray<FloatType, NDIMS>& ray)
{
  std::ofstream ofs(file.c_str());

  // Expand 2D points into 3D
  primal::Point<FloatType, 3> orig_3d(0.0), at_3d(0.0);
  primal::Vector<FloatType, 3> norm_3d(0.0);

  primal::Point<FloatType, NDIMS> ray_at_t = ray.at(t);
  for(int dim = 0; dim < NDIMS; dim++)
  {
    orig_3d[dim] = ray.origin()[dim];
    norm_3d[dim] = ray.direction()[dim];
    at_3d[dim] = ray_at_t[dim];
  }

  ofs << "# vtk DataFile Version 3.0\n";
  ofs << "Ray Data\n";
  ofs << "ASCII\n";
  ofs << "DATASET UNSTRUCTURED_GRID\n";

  ofs << "POINTS 2 double\n";
  ofs << orig_3d[0] << " " << orig_3d[1] << " " << orig_3d[2] << std::endl;
  ofs << at_3d[0] << " " << at_3d[1] << " " << at_3d[2] << std::endl;

  ofs << "CELLS 1 3\n";
  ofs << "2 0 1\n";

  ofs << "CELL_TYPES 1\n";
  ofs << "3\n";

  ofs << "CELL_DATA 1\n";
  ofs << "VECTORS normal double\n";
  ofs << norm_3d[0] << " " << norm_3d[1] << " " << norm_3d[2] << std::endl;

  ofs.close();
}

//------------------------------------------------------------------------------

/*!
 * \brief Given a mesh object, this method generates an array of axis-aligned
 *  bounding boxes corresponding to each constituent cell of the mesh and
 *  a corresponding centroid.
 *
 * \param [in]  mesh pointer to the mesh object.
 * \param [out] aabbs ArrayView of bounding boxes
 *
 * \note The intent of this method is to generate synthetic input test data
 *  to test the functionality of the BVH.
 *
 */
template <typename FloatType, int NDIMS>
void generate_aabbs(const mint::Mesh* mesh,
                    axom::ArrayView<primal::BoundingBox<FloatType, NDIMS>>& aabbs)
{
  // sanity check
  EXPECT_EQ(NDIMS, mesh->getDimension());

  // calculate some constants
  constexpr int nodes_per_dim = 1 << NDIMS;

  // Check array is expected size
  const IndexType ncells = mesh->getNumberOfCells();
  EXPECT_TRUE(aabbs.size() == ncells);

  using exec_policy = axom::SEQ_EXEC;
  mint::for_all_cells<exec_policy, xargs::coords>(
    mesh,
    [=] AXOM_HOST_DEVICE(IndexType cellIdx,
                         numerics::Matrix<double> & coords,
                         const IndexType* AXOM_UNUSED_PARAM(nodeIds)) {
      primal::BoundingBox<double, NDIMS> range;

      for(IndexType inode = 0; inode < nodes_per_dim; ++inode)
      {
        primal::Point<double, NDIMS> node {coords.getColumn(inode)};

        range.addPoint(node);
      }  // END for all cells nodes

      aabbs[cellIdx].clear();
      aabbs[cellIdx].addBox(range);
    });
}

//------------------------------------------------------------------------------

/*!
 * \brief Given a mesh object, this method generates an array of axis-aligned
 *  bounding boxes corresponding to each constituent cell of the mesh and
 *  a corresponding centroid.
 *
 * \param [in]  mesh pointer to the mesh object.
 * \param [out] aabbs ArrayView of bounding boxes
 * \param [out] c buffer to store the cell centroids
 *
 * \note The intent of this method is to generate synthetic input test data
 *  to test the functionality of the BVH.
 *
 * \pre c != nullptr
 */
template <typename FloatType, int NDIMS>
void generate_aabbs_and_centroids(const mint::Mesh* mesh,
                                  axom::ArrayView<primal::BoundingBox<FloatType, NDIMS>>& aabbs,
                                  primal::Point<FloatType, NDIMS>* c)
{
  // sanity check
  EXPECT_TRUE(c != nullptr);

  // calculate some constants
  constexpr int NUM_NODES_PER_CELL = 1 << NDIMS;

  using BoxType = typename primal::BoundingBox<FloatType, NDIMS>;
  using PointType = typename primal::Point<FloatType, NDIMS>;

  EXPECT_EQ(NDIMS, mesh->getDimension());

  // initialize output arrays

  using exec_policy = axom::SEQ_EXEC;
  mint::for_all_cells<exec_policy, xargs::coords>(
    mesh,
    [=] AXOM_HOST_DEVICE(IndexType cellIdx,
                         numerics::Matrix<double> & coords,
                         const IndexType* AXOM_UNUSED_PARAM(nodeIds)) {
      BoxType range;
      PointType sum;

      for(IndexType inode = 0; inode < NUM_NODES_PER_CELL; ++inode)
      {
        const double* node = coords.getColumn(inode);

        PointType coords;
        for(int dim = 0; dim < NDIMS; ++dim)
        {
          coords[dim] = node[dim];
          sum[dim] += node[dim];
        }

        range.addPoint(coords);
      }

      sum.array() /= NUM_NODES_PER_CELL;

      c[cellIdx] = range.getCentroid();

#ifndef AXOM_DEVICE_CODE
      EXPECT_NEAR(primal::squared_distance(c[cellIdx], sum), 0., EPS);
#endif

      aabbs[cellIdx] = range;
    });
}

//------------------------------------------------------------------------------

/*!
 * \brief Tests building the BVH by inserting two bounding boxes
 * in the BVH and ensuring that the bounds of the BVH are as expected.
 */
template <int Dimension, typename ExecSpace, typename FloatType>
void check_build_bvh()
{
  constexpr int NUM_BOXES = 2;

  using BoxType = typename primal::BoundingBox<FloatType, Dimension>;
  using PointType = typename primal::Point<FloatType, Dimension>;

  const int hostAllocatorID = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  const int deviceAllocatorID = axom::execution_space<ExecSpace>::allocatorID();

  axom::Array<BoxType> boxes(2, 2, hostAllocatorID);
  boxes[0] = BoxType {PointType(0.), PointType(1.)};
  boxes[1] = BoxType {PointType(1.), PointType(2.)};

  // Copy boxes to device
  axom::Array<BoxType> boxesDevice(boxes, deviceAllocatorID);

  spin::BVH<Dimension, ExecSpace, FloatType> bvh;
  bvh.setScaleFactor(1.0);  // i.e., no scaling
  bvh.initialize(boxesDevice.view(), NUM_BOXES);

  EXPECT_EQ(bvh.getAllocatorID(), deviceAllocatorID);

  BoxType bounds = bvh.getBounds();

  for(int idim = 0; idim < Dimension; ++idim)
  {
    EXPECT_NEAR(bounds.getMin()[idim], 0.0, EPS);
    EXPECT_NEAR(bounds.getMax()[idim], 2.0, EPS);
  }
}

//------------------------------------------------------------------------------

/*!
 * \brief Tests the constructor of the BVH by inserting two bounding
 *  boxes in the BVH and ensuring that the bounds of the BVH are as expected.
 */
template <int Dimension, typename ExecSpace, typename FloatType>
void check_construct_bvh()
{
  constexpr int NUM_BOXES = 2;

  using BoxType = typename primal::BoundingBox<FloatType, Dimension>;
  using PointType = typename primal::Point<FloatType, Dimension>;

  const int hostAllocatorID = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  const int deviceAllocatorID = axom::execution_space<ExecSpace>::allocatorID();

  axom::Array<BoxType> boxes(2, 2, hostAllocatorID);
  boxes[0] = BoxType {PointType(0.), PointType(1.)};
  boxes[1] = BoxType {PointType(1.), PointType(2.)};

  // Copy boxes to device
  axom::Array<BoxType> boxesDevice(boxes, deviceAllocatorID);

  FloatType tolerance = static_cast<FloatType>(0.0);    // i.e., no tolerance
  FloatType scaleFactor = static_cast<FloatType>(1.0);  // i.e., no scaling

  spin::BVH<Dimension, ExecSpace, FloatType> bvh(boxesDevice.view(),
                                                 NUM_BOXES,
                                                 deviceAllocatorID,
                                                 tolerance,
                                                 scaleFactor);

  EXPECT_EQ(bvh.getAllocatorID(), deviceAllocatorID);
  EXPECT_EQ(bvh.getTolerance(), tolerance);
  EXPECT_EQ(bvh.getScaleFactor(), scaleFactor);

  BoxType bounds = bvh.getBounds();

  for(int idim = 0; idim < Dimension; ++idim)
  {
    EXPECT_NEAR(bounds.getMin()[idim], 0.0, EPS);
    EXPECT_NEAR(bounds.getMax()[idim], 2.0, EPS);
  }
}

//------------------------------------------------------------------------------
template <typename ExecSpace, typename FloatType>
void check_find_bounding_boxes3d()
{
  constexpr int NDIMS = 3;
  constexpr IndexType N = 2;

  using BoxType = typename primal::BoundingBox<FloatType, NDIMS>;
  using PointType = typename primal::Point<FloatType, NDIMS>;

  const int hostAllocatorID = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  const int deviceAllocatorID = axom::execution_space<ExecSpace>::allocatorID();

  // setup query bounding boxes: both boxes have lower left min at
  // (-1.0,-1.0,-1.0) but different upper right max.
  // The first bounding box is setup such that it intersects
  // 18 bounding boxes of the mesh.
  axom::Array<BoxType> query_boxes(N, N, hostAllocatorID);
  query_boxes[0].clear();
  query_boxes[1].clear();

  query_boxes[0].addPoint(PointType {-1., -1., -1.});
  query_boxes[1].addPoint(PointType {-1., -1., -1.});

  query_boxes[0].addPoint(PointType {2.5, 2.5, 1.5});
  query_boxes[1].addPoint(PointType {-0.5, -0.5, -0.5});

  // setup a test mesh (3 x 3 x 3)
  double lo[NDIMS] = {0.0, 0.0, 0.0};
  double hi[NDIMS] = {3.0, 3.0, 3.0};
  mint::UniformMesh mesh(lo, hi, 4, 4, 4);
  const IndexType ncells = mesh.getNumberOfCells();
  axom::Array<BoxType> aabbs(ncells, ncells, hostAllocatorID);
  auto aabbs_view = aabbs.view();
  generate_aabbs(&mesh, aabbs_view);
  EXPECT_TRUE(aabbs.data() != nullptr);

  // Move aabbs to device
  axom::Array<BoxType> aabbs_device(aabbs, deviceAllocatorID);
  auto aabbs_device_view = aabbs_device.view();

  // construct the BVH
  spin::BVH<NDIMS, ExecSpace, FloatType> bvh;
  bvh.setScaleFactor(1.0);  // i.e., no scaling
  bvh.initialize(aabbs_device_view, ncells);

  // check BVH bounding box
  BoxType bounds = bvh.getBounds();

  for(int idim = 0; idim < NDIMS; ++idim)
  {
    EXPECT_NEAR(bounds.getMin()[idim], lo[idim], EPS);
    EXPECT_NEAR(bounds.getMax()[idim], hi[idim], EPS);
  }

  // traverse the BVH to find the candidates for all the bounding boxes
  axom::Array<IndexType> offsets_device(N, N, deviceAllocatorID);
  axom::Array<IndexType> counts_device(N, N, deviceAllocatorID);
  axom::Array<IndexType> candidates_device(0, 0, deviceAllocatorID);
  axom::Array<BoxType> query_boxes_device(query_boxes, deviceAllocatorID);

  // Create views of device arrays
  auto offsets_view = offsets_device.view();
  auto counts_view = counts_device.view();
  auto query_boxes_view = query_boxes_device.view();

  bvh.findBoundingBoxes(offsets_view, counts_view, candidates_device, N, query_boxes_view);

  // Copy back to host
  axom::Array<IndexType> counts(counts_device, hostAllocatorID);
  axom::Array<IndexType> offsets(offsets_device, hostAllocatorID);
  axom::Array<IndexType> candidates(candidates_device, hostAllocatorID);

  // flag cells that are found by the bounding box ID
  int* iblank = mesh.createField<int>("iblank", mint::CELL_CENTERED);
  using mint_exec_policy = axom::SEQ_EXEC;
  mint::for_all_cells<mint_exec_policy>(&mesh, [=] AXOM_HOST_DEVICE(IndexType cellIdx) {
    iblank[cellIdx] = -1;
  });

  for(int i = 0; i < N; ++i)
  {
    IndexType ncounts = counts[i];
    IndexType offset = offsets[i];
    for(int j = 0; j < ncounts; ++j)
    {
      IndexType idx = candidates[offset + j];
      iblank[idx] = i;
    }  // END for all cells the bounding box intersects
  }  // END for all bounding boxes

  // check answer with results verified manually by inspection
  constexpr int INTERSECTS_BB = 0;
  constexpr int DOES_NOT_INTERSECT_BB = -1;
  constexpr int EXPECTED_BB1_INTERSECTIONS = 18;
  EXPECT_EQ(counts[0], EXPECTED_BB1_INTERSECTIONS);
  EXPECT_EQ(counts[1], 0);

  for(IndexType i = 0; i < ncells; ++i)
  {
    switch(i)
    {
    case 0:
    case 1:
    case 2:
    case 3:
    case 4:
    case 5:
    case 6:
    case 7:
    case 8:
    case 9:
    case 10:
    case 11:
    case 12:
    case 13:
    case 14:
    case 15:
    case 16:
    case 17:
      EXPECT_EQ(iblank[i], INTERSECTS_BB);
      break;
    default:
      EXPECT_EQ(iblank[i], DOES_NOT_INTERSECT_BB);
    }
  }  // END for all mesh cells
}

//------------------------------------------------------------------------------

template <typename ExecSpace, typename FloatType>
void check_find_bounding_boxes2d()
{
  constexpr int NDIMS = 2;
  constexpr IndexType N = 2;

  using BoxType = typename primal::BoundingBox<FloatType, NDIMS>;
  using PointType = typename primal::Point<FloatType, NDIMS>;

  const int hostAllocatorID = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  const int deviceAllocatorID = axom::execution_space<ExecSpace>::allocatorID();

  // setup query bounding boxes: both boxes are source at (-1.0,-1.0) but have
  // different max (upper right). The first box is setup to intersect six
  // bounding boxes of the mesh.
  axom::Array<BoxType> query_boxes(N, N, hostAllocatorID);
  query_boxes[0].clear();
  query_boxes[1].clear();

  query_boxes[0].addPoint(PointType {-1., -1.});
  query_boxes[1].addPoint(PointType {-1., -1.});

  query_boxes[0].addPoint(PointType {2.5, 1.5});
  query_boxes[1].addPoint(PointType {-0.1, -0.1});

  // setup a test mesh (3 x 3)
  double lo[NDIMS] = {0.0, 0.0};
  double hi[NDIMS] = {3.0, 3.0};
  mint::UniformMesh mesh(lo, hi, 4, 4);
  const IndexType ncells = mesh.getNumberOfCells();
  axom::Array<BoxType> aabbs(ncells, ncells, hostAllocatorID);
  auto aabbs_view = aabbs.view();
  generate_aabbs(&mesh, aabbs_view);
  EXPECT_TRUE(aabbs.data() != nullptr);

  // Move aabbs to device
  axom::Array<BoxType> aabbs_device = axom::Array<BoxType>(aabbs, deviceAllocatorID);
  auto aabbs_device_view = aabbs_device.view();

  // construct the BVH
  spin::BVH<NDIMS, ExecSpace, FloatType> bvh;
  bvh.setScaleFactor(1.0);  // i.e., no scaling
  bvh.initialize(aabbs_device_view, ncells);

  // check BVH bounding box
  BoxType bounds = bvh.getBounds();

  for(int idim = 0; idim < NDIMS; ++idim)
  {
    EXPECT_NEAR(bounds.getMin()[idim], lo[idim], EPS);
    EXPECT_NEAR(bounds.getMax()[idim], hi[idim], EPS);
  }

  // traverse the BVH to find the candidates for all the bounding boxes
  axom::Array<IndexType> offsets_device(N, N, deviceAllocatorID);
  axom::Array<IndexType> counts_device(N, N, deviceAllocatorID);
  axom::Array<IndexType> candidates_device(0, 0, deviceAllocatorID);
  axom::Array<BoxType> query_boxes_device(query_boxes, deviceAllocatorID);

  // Create views of device arrays
  auto offsets_view = offsets_device.view();
  auto counts_view = counts_device.view();
  auto query_boxes_view = query_boxes_device.view();

  bvh.findBoundingBoxes(offsets_view, counts_view, candidates_device, N, query_boxes_view);

  // Copy back to host
  axom::Array<IndexType> counts(counts_device, hostAllocatorID);
  axom::Array<IndexType> offsets(offsets_device, hostAllocatorID);
  axom::Array<IndexType> candidates(candidates_device, hostAllocatorID);

  // flag cells that are found by the bounding box ID
  int* iblank = mesh.createField<int>("iblank", mint::CELL_CENTERED);
  using mint_exec_policy = axom::SEQ_EXEC;
  mint::for_all_cells<mint_exec_policy>(&mesh, [=] AXOM_HOST_DEVICE(IndexType cellIdx) {
    iblank[cellIdx] = -1;
  });

  for(int i = 0; i < N; ++i)
  {
    IndexType ncounts = counts[i];
    IndexType offset = offsets[i];
    for(int j = 0; j < ncounts; ++j)
    {
      IndexType idx = candidates[offset + j];
      iblank[idx] = i;
    }  // END for all cells the bounding boxes intersects with
  }  // END for all bounding boxes

  // check answer with results verified manually by inspection
  constexpr int INTERSECTS_BB = 0;
  constexpr int DOES_NOT_INTERSECT_BB = -1;
  constexpr int EXPECTED_BB1_INTERSECTIONS = 6;
  EXPECT_EQ(counts[0], EXPECTED_BB1_INTERSECTIONS);
  EXPECT_EQ(counts[1], 0);

  for(IndexType i = 0; i < ncells; ++i)
  {
    if(i == 6 || i == 7 || i == 8)
    {
      EXPECT_EQ(iblank[i], DOES_NOT_INTERSECT_BB);
    }
    else
    {
      EXPECT_EQ(iblank[i], INTERSECTS_BB);
    }

  }  // END for all mesh cells
}

// //------------------------------------------------------------------------------
template <typename ExecSpace, typename FloatType>
void check_find_rays3d()
{
  constexpr int NDIMS = 3;
  constexpr IndexType N = 2;

  using BoxType = typename primal::BoundingBox<FloatType, NDIMS>;
  using RayType = typename primal::Ray<FloatType, NDIMS>;
  using PointType = typename primal::Point<FloatType, NDIMS>;
  using VectorType = typename primal::Vector<FloatType, NDIMS>;

  const int hostAllocatorID = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  const int deviceAllocatorID = axom::execution_space<ExecSpace>::allocatorID();

  // setup query rays: both rays are source at (-1.0,-1.0) but point in
  // opposite directions. The first ray is setup such that it intersects
  // three bounding boxes of the mesh.
  axom::Array<RayType> query_rays(N, N, hostAllocatorID);
  query_rays[0] = RayType {PointType {-1.0, -1.0, -1.0}, VectorType {1.0, 1.0, 1.0}};
  query_rays[1] = RayType {PointType {-1.0, -1.0, -1.0}, VectorType {-1.0, -1.0, -1.0}};

#ifdef VTK_DEBUG
  FloatType t = 5.0;
  dump_ray("ray0.vtk", t, query_rays[0]);
  dump_ray("ray1.vtk", t, query_rays[1]);
#endif

  // setup a test mesh
  double lo[NDIMS] = {0.0, 0.0, 0.0};
  double hi[NDIMS] = {3.0, 3.0, 3.0};
  mint::UniformMesh mesh(lo, hi, 4, 4, 4);
  const IndexType ncells = mesh.getNumberOfCells();
  axom::Array<BoxType> aabbs(ncells, ncells, hostAllocatorID);
  auto aabbs_view = aabbs.view();
  generate_aabbs(&mesh, aabbs_view);
  EXPECT_TRUE(aabbs.data() != nullptr);

  // Move aabbs to device
  axom::Array<BoxType> aabbs_device = axom::Array<BoxType>(aabbs, deviceAllocatorID);
  auto aabbs_device_view = aabbs_device.view();

  // construct the BVH
  spin::BVH<NDIMS, ExecSpace, FloatType> bvh;
  bvh.setScaleFactor(1.0);  // i.e., no scaling
  bvh.initialize(aabbs_device_view, ncells);

  // check BVH bounding box
  BoxType bounds = bvh.getBounds();

  for(int idim = 0; idim < NDIMS; ++idim)
  {
    EXPECT_NEAR(bounds.getMin()[idim], lo[idim], EPS);
    EXPECT_NEAR(bounds.getMax()[idim], hi[idim], EPS);
  }

  // traverse the BVH to find the candidates for all the bounding boxes
  axom::Array<IndexType> offsets_device(N, N, deviceAllocatorID);
  axom::Array<IndexType> counts_device(N, N, deviceAllocatorID);
  axom::Array<IndexType> candidates_device(0, 0, deviceAllocatorID);
  axom::Array<RayType> query_rays_device(query_rays, deviceAllocatorID);

  // Create views of device arrays
  auto offsets_view = offsets_device.view();
  auto counts_view = counts_device.view();
  auto query_rays_view = query_rays_device.view();

  bvh.findRays(offsets_view, counts_view, candidates_device, N, query_rays_view);

  // Copy back to host
  axom::Array<IndexType> counts(counts_device, hostAllocatorID);
  axom::Array<IndexType> offsets(offsets_device, hostAllocatorID);
  axom::Array<IndexType> candidates(candidates_device, hostAllocatorID);

  // flag cells that are found by the ray ID
  int* iblank = mesh.createField<int>("iblank", mint::CELL_CENTERED);
  using mint_exec_policy = axom::SEQ_EXEC;
  mint::for_all_cells<mint_exec_policy>(&mesh, [=] AXOM_HOST_DEVICE(IndexType cellIdx) {
    iblank[cellIdx] = -1;
  });

  for(int i = 0; i < N; ++i)
  {
    IndexType ncounts = counts[i];
    IndexType offset = offsets[i];
    for(int j = 0; j < ncounts; ++j)
    {
      IndexType idx = candidates[offset + j];
      iblank[idx] = i;
    }  // END for all cells the ray hits
  }  // END for all rays

#ifdef VTK_DEBUG
  mint::write_vtk(&mesh, "uniform_mesh.vtk");
#endif

  // check answer with results verified manually by inspection
  constexpr int INTERSECTS_RAY = 0;
  constexpr int DOES_NOT_INTERSECT_RAY = -1;
  constexpr int EXPECTED_RAY1_INTERSECTIONS = 15;
  EXPECT_EQ(counts[0], EXPECTED_RAY1_INTERSECTIONS);
  EXPECT_EQ(counts[1], 0);

  for(IndexType i = 0; i < ncells; ++i)
  {
    switch(i)
    {
    case 0:
    case 1:
    case 3:
    case 4:
    case 9:
    case 10:
    case 12:
    case 13:
    case 14:
    case 16:
    case 17:
    case 22:
    case 23:
    case 25:
    case 26:
      EXPECT_EQ(iblank[i], INTERSECTS_RAY);
      break;
    default:
      EXPECT_EQ(iblank[i], DOES_NOT_INTERSECT_RAY);
    }
  }  // END for all mesh cells
}

// //------------------------------------------------------------------------------

template <typename ExecSpace, typename FloatType>
void check_find_rays2d()
{
  constexpr int NDIMS = 2;
  constexpr IndexType N = 2;

  using BoxType = typename primal::BoundingBox<FloatType, NDIMS>;
  using RayType = typename primal::Ray<FloatType, NDIMS>;
  using PointType = typename primal::Point<FloatType, NDIMS>;
  using VectorType = typename primal::Vector<FloatType, NDIMS>;

  const int hostAllocatorID = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  const int deviceAllocatorID = axom::execution_space<ExecSpace>::allocatorID();

  // setup query rays: both rays are source at (-1.0,-1.0) but point in
  // opposite directions. The first ray is setup such that it intersects
  // seven bounding boxes of the mesh.
  axom::Array<RayType> query_rays(N, N, hostAllocatorID);
  query_rays[0] = RayType {PointType {-1.0, -1.0}, VectorType {1.0, 1.0}};
  query_rays[1] = RayType {PointType {-1.0, -1.0}, VectorType {-1.0, -1.0}};

#ifdef VTK_DEBUG
  FloatType t = 5.0;
  dump_ray("ray0.vtk",
           t,
           query_rays[0].origin()[0],
           query_rays[0].direction()[0],
           query_rays[0].origin()[1],
           query_rays[0].direction()[1]);
  dump_ray("ray1.vtk",
           t,
           query_rays[1].origin()[0],
           query_rays[1].direction()[0],
           query_rays[1].origin()[1],
           query_rays[1].direction()[1]);
#endif

  // setup a test mesh
  double lo[NDIMS] = {0.0, 0.0};
  double hi[NDIMS] = {3.0, 3.0};
  mint::UniformMesh mesh(lo, hi, 4, 4);
  const IndexType ncells = mesh.getNumberOfCells();
  axom::Array<BoxType> aabbs(ncells, ncells, hostAllocatorID);
  auto aabbs_view = aabbs.view();
  generate_aabbs(&mesh, aabbs_view);
  EXPECT_TRUE(aabbs.data() != nullptr);

  // Move aabbs to device
  axom::Array<BoxType> aabbs_device = axom::Array<BoxType>(aabbs, deviceAllocatorID);
  auto aabbs_device_view = aabbs_device.view();

  // construct the BVH
  spin::BVH<NDIMS, ExecSpace, FloatType> bvh;
  bvh.setScaleFactor(1.0);  // i.e., no scaling
  bvh.initialize(aabbs_device_view, ncells);

  // check BVH bounding box
  BoxType bounds = bvh.getBounds();

  for(int idim = 0; idim < NDIMS; ++idim)
  {
    EXPECT_NEAR(bounds.getMin()[idim], lo[idim], EPS);
    EXPECT_NEAR(bounds.getMax()[idim], hi[idim], EPS);
  }

  // traverse the BVH to find the candidates for all the bounding boxes
  axom::Array<IndexType> offsets_device(N, N, deviceAllocatorID);
  axom::Array<IndexType> counts_device(N, N, deviceAllocatorID);
  axom::Array<IndexType> candidates_device(0, 0, deviceAllocatorID);
  axom::Array<RayType> query_rays_device(query_rays, deviceAllocatorID);

  // Create views of device arrays
  auto offsets_view = offsets_device.view();
  auto counts_view = counts_device.view();
  auto query_rays_view = query_rays_device.view();

  bvh.findRays(offsets_view, counts_view, candidates_device, N, query_rays_view);

  // Copy back to host
  axom::Array<IndexType> counts(counts_device, hostAllocatorID);
  axom::Array<IndexType> offsets(offsets_device, hostAllocatorID);
  axom::Array<IndexType> candidates(candidates_device, hostAllocatorID);

  // flag cells that are found by the ray ID
  int* iblank = mesh.createField<int>("iblank", mint::CELL_CENTERED);
  using mint_exec_policy = axom::SEQ_EXEC;
  mint::for_all_cells<mint_exec_policy>(&mesh, [=] AXOM_HOST_DEVICE(IndexType cellIdx) {
    iblank[cellIdx] = -1;
  });

  for(int i = 0; i < N; ++i)
  {
    IndexType ncounts = counts[i];
    IndexType offset = offsets[i];
    for(int j = 0; j < ncounts; ++j)
    {
      IndexType idx = candidates[offset + j];
      iblank[idx] = i;
    }  // END for all cells the ray hits
  }  // END for all rays

#ifdef VTK_DEBUG
  mint::write_vtk(&mesh, "uniform_mesh.vtk");
#endif

  // check answer with results verified manually by inspection
  constexpr int INTERSECTS_RAY = 0;
  constexpr int DOES_NOT_INTERSECT_RAY = -1;
  constexpr int EXPECTED_RAY1_INTERSECTIONS = 7;
  EXPECT_EQ(counts[0], EXPECTED_RAY1_INTERSECTIONS);
  EXPECT_EQ(counts[1], 0);

  for(IndexType i = 0; i < ncells; ++i)
  {
    if(i == 2 || i == 6)
    {
      EXPECT_EQ(iblank[i], DOES_NOT_INTERSECT_RAY);
    }
    else
    {
      EXPECT_EQ(iblank[i], INTERSECTS_RAY);
    }

  }  // END for all mesh cells
}

//------------------------------------------------------------------------------

/*!
 * \brief Tests the find algorithm of the BVH in 3D.
 *
 *  A uniform mesh is used for this test where the query points are generated
 *  by taking the centroids of the constituent cells of the mesh. Since the
 *  mesh is a uniform, cartesian mesh the find algorithm should return exactly
 *  one candidate for each query point corresponding to the cell on the mesh
 *  that generated the centroid. This property is checked by using the
 *  spin::UniformGrid class.
 *
 *  In addition, the test shifts the points by an offset to ensure that points
 *  outside the mesh return no candidate.
 *
 */
template <typename ExecSpace, typename FloatType>
void check_find_points3d()
{
  constexpr int NDIMS = 3;
  constexpr IndexType N = 4;

  const int hostAllocatorID = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  const int deviceAllocatorID = axom::execution_space<ExecSpace>::allocatorID();

  using BoxType = typename primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;
  using PointDbl = primal::Point<double, NDIMS>;

  double lo[NDIMS] = {0.0, 0.0, 0.0};
  double hi[NDIMS] = {3.0, 3.0, 3.0};
  int res[NDIMS] = {N - 1, N - 1, N - 1};

  mint::UniformMesh mesh(lo, hi, N, N, N);
  FloatType* centroids_raw = mesh.createField<FloatType>("centroid", mint::CELL_CENTERED, NDIMS);
  PointType* centroids = reinterpret_cast<PointType*>(centroids_raw);
  const IndexType ncells = mesh.getNumberOfCells();

  axom::Array<BoxType> aabbs(ncells, ncells, hostAllocatorID);
  auto aabbs_view = aabbs.view();
  generate_aabbs_and_centroids(&mesh, aabbs_view, centroids);
  EXPECT_TRUE(aabbs.data() != nullptr);

  // Move aabbs to device
  axom::Array<BoxType> aabbs_device = axom::Array<BoxType>(aabbs, deviceAllocatorID);
  auto aabbs_device_view = aabbs_device.view();

  // construct the BVH
  spin::BVH<NDIMS, ExecSpace, FloatType> bvh;
  bvh.setScaleFactor(1.0);  // i.e., no scaling
  bvh.initialize(aabbs_device_view, ncells);

  BoxType bounds = bvh.getBounds();

  for(int idim = 0; idim < NDIMS; ++idim)
  {
    EXPECT_NEAR(bounds.getMin()[idim], lo[idim], EPS);
    EXPECT_NEAR(bounds.getMax()[idim], hi[idim], EPS);
  }

  // traverse the BVH to find the candidates for all the bounding boxes
  axom::Array<IndexType> offsets_device(ncells, ncells, deviceAllocatorID);
  axom::Array<IndexType> counts_device(ncells, ncells, deviceAllocatorID);
  axom::Array<IndexType> candidates_device(0, 0, deviceAllocatorID);
  PointType* centroids_device = axom::allocate<PointType>(ncells, deviceAllocatorID);
  axom::copy(centroids_device, centroids, ncells * sizeof(PointType));

  // Create views of device arrays
  auto offsets_view = offsets_device.view();
  auto counts_view = counts_device.view();

  bvh.findPoints(offsets_view, counts_view, candidates_device, ncells, centroids_device);

  // Copy back to host
  axom::Array<IndexType> counts = axom::Array<IndexType>(counts_device, hostAllocatorID);
  axom::Array<IndexType> offsets = axom::Array<IndexType>(offsets_device, hostAllocatorID);
  axom::Array<IndexType> candidates = axom::Array<IndexType>(candidates_device, hostAllocatorID);

  spin::UniformGrid<IndexType, NDIMS> ug(lo, hi, res);

  for(IndexType i = 0; i < ncells; ++i)
  {
    PointDbl q = PointDbl {centroids[i][0], centroids[i][1], centroids[i][2]};
    const int donorCellIdx = ug.getBinIndex(q);
    EXPECT_EQ(counts[i], 1);
    EXPECT_EQ(donorCellIdx, candidates[offsets[i]]);
  }  // END for all cell centroids

  // check points that are outside by shifting the query points
  constexpr double OFFSET = 10.0;
  for(IndexType i = 0; i < ncells; ++i)
  {
    centroids[i][0] += OFFSET;
    centroids[i][1] += OFFSET;
    centroids[i][2] += OFFSET;
  }

  // Reallocate modified centroids on device
  axom::copy(centroids_device, centroids, ncells * sizeof(PointType));

  bvh.findPoints(offsets_view, counts_view, candidates_device, ncells, centroids_device);

  // Copy back to host
  counts = axom::Array<IndexType>(counts_device, hostAllocatorID);

  for(IndexType i = 0; i < ncells; ++i)
  {
    EXPECT_EQ(counts[i], 0);
  }

  axom::deallocate(centroids_device);
}

//------------------------------------------------------------------------------

/*!
 * \brief Tests the find algorithm of the BVH in 2D.
 *
 *  A uniform mesh is used for this test where the query points are generated
 *  by taking the centroids of the constituent cells of the mesh. Since the
 *  mesh is a uniform, cartesian mesh the find algorithm should return exactly
 *  one candidate for each query point corresponding to the cell on the mesh
 *  that generated the centroid. This property is checked by using the
 *  spin::UniformGrid class.
 *
 *  In addition, the test shifts the points by an offset to ensure that points
 *  outside the mesh return no candidate.
 *
 */
template <typename ExecSpace, typename FloatType>
void check_find_points2d()
{
  constexpr int NDIMS = 2;
  constexpr IndexType N = 4;

  const int hostAllocatorID = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  const int deviceAllocatorID = axom::execution_space<ExecSpace>::allocatorID();

  using BoxType = typename primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;
  using PointDbl = primal::Point<double, NDIMS>;

  double lo[NDIMS] = {0.0, 0.0};
  double hi[NDIMS] = {3.0, 3.0};
  int res[NDIMS] = {N - 1, N - 1};

  mint::UniformMesh mesh(lo, hi, N, N);
  FloatType* centroids_raw = mesh.createField<FloatType>("centroid", mint::CELL_CENTERED, NDIMS);
  PointType* centroids = reinterpret_cast<PointType*>(centroids_raw);
  const IndexType ncells = mesh.getNumberOfCells();

  axom::Array<BoxType> aabbs(ncells, ncells, hostAllocatorID);
  auto aabbs_view = aabbs.view();
  generate_aabbs_and_centroids(&mesh, aabbs_view, centroids);
  EXPECT_TRUE(aabbs.data() != nullptr);

  // Move aabbs to device
  axom::Array<BoxType> aabbs_device = axom::Array<BoxType>(aabbs, deviceAllocatorID);
  auto aabbs_device_view = aabbs_device.view();

  // construct the BVH
  spin::BVH<NDIMS, ExecSpace, FloatType> bvh;
  bvh.setScaleFactor(1.0);  // i.e., no scaling
  bvh.initialize(aabbs_device_view, ncells);

  BoxType bounds = bvh.getBounds();

  for(int idim = 0; idim < NDIMS; ++idim)
  {
    EXPECT_NEAR(bounds.getMin()[idim], lo[idim], EPS);
    EXPECT_NEAR(bounds.getMax()[idim], hi[idim], EPS);
  }

  // traverse the BVH to find the candidates for all the bounding boxes
  axom::Array<IndexType> offsets_device(ncells, ncells, deviceAllocatorID);
  axom::Array<IndexType> counts_device(ncells, ncells, deviceAllocatorID);
  axom::Array<IndexType> candidates_device(0, 0, deviceAllocatorID);
  PointType* centroids_device = axom::allocate<PointType>(ncells, deviceAllocatorID);
  axom::copy(centroids_device, centroids, ncells * sizeof(PointType));

  // Create views of device arrays
  auto offsets_view = offsets_device.view();
  auto counts_view = counts_device.view();

  bvh.findPoints(offsets_view, counts_view, candidates_device, ncells, centroids_device);

  // Copy back to host
  axom::Array<IndexType> counts = axom::Array<IndexType>(counts_device, hostAllocatorID);
  axom::Array<IndexType> offsets = axom::Array<IndexType>(offsets_device, hostAllocatorID);
  axom::Array<IndexType> candidates = axom::Array<IndexType>(candidates_device, hostAllocatorID);

  spin::UniformGrid<IndexType, NDIMS> ug(lo, hi, res);

  for(IndexType i = 0; i < ncells; ++i)
  {
    PointDbl q = PointDbl {centroids[i][0], centroids[i][1]};
    const int donorCellIdx = ug.getBinIndex(q);
    EXPECT_EQ(counts[i], 1);
    EXPECT_EQ(donorCellIdx, candidates[offsets[i]]);
  }  // END for all cell centroids

  // check points that are outside by shifting the query points
  constexpr double OFFSET = 10.0;
  for(IndexType i = 0; i < ncells; ++i)
  {
    centroids[i][0] += OFFSET;
    centroids[i][1] += OFFSET;
  }

  // Reallocate modified centroids on device
  axom::copy(centroids_device, centroids, ncells * sizeof(PointType));

  bvh.findPoints(offsets_view, counts_view, candidates_device, ncells, centroids_device);

  // Copy back to host
  counts = axom::Array<IndexType>(counts_device, hostAllocatorID);

  for(IndexType i = 0; i < ncells; ++i)
  {
    EXPECT_EQ(counts[i], 0);
  }

  axom::deallocate(centroids_device);
}

//------------------------------------------------------------------------------
/*!
 * \brief Checks that the BVH behaves properly when user supplies a single box.
 *
 *  The Test inserts a single bounding box that spans [0,1] x [0,1] and tests
 *  that the centroid xc=(0.5,0.5) can be found. Moreover, it shifts the point
 *  by an offset and ensures that a point that is outside is not found.
 */
template <typename ExecSpace, typename FloatType>
void check_single_box2d()
{
  constexpr int NUM_BOXES = 1;
  constexpr int NDIMS = 2;

  using BoxType = typename primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;

  const int hostAllocatorID = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  const int deviceAllocatorID = axom::execution_space<ExecSpace>::allocatorID();

  // single bounding box in [0,1] x [0,1]
  axom::Array<BoxType> boxes(2, 2, hostAllocatorID);
  boxes[0] = BoxType {PointType(0.), PointType(1.)};

  // Move box to device
  axom::Array<BoxType> boxes_device = axom::Array<BoxType>(boxes, deviceAllocatorID);

  // construct the BVH with a single box
  spin::BVH<NDIMS, ExecSpace, FloatType> bvh;
  bvh.setScaleFactor(1.0);  // i.e., no scaling
  bvh.initialize(boxes_device.view(), NUM_BOXES);

  // check the bounds -- should match the bounds of the input bounding box
  BoxType bounds = bvh.getBounds();

  for(int idim = 0; idim < NDIMS; ++idim)
  {
    EXPECT_NEAR(bounds.getMin()[idim], 0.0, EPS);
    EXPECT_NEAR(bounds.getMax()[idim], 1.0, EPS);
  }

  // run the find algorithm w/ the centroid of the bounding box as input.
  // Should return one and only one candidate that corresponds to the
  // single bounding box.
  PointType centroid {0.5, 0.5};
  PointType* centroid_device = axom::allocate<PointType>(1, deviceAllocatorID);
  axom::copy(centroid_device, &centroid, sizeof(PointType));

  axom::Array<IndexType> offsets_device(NUM_BOXES, NUM_BOXES, deviceAllocatorID);
  axom::Array<IndexType> counts_device(NUM_BOXES, NUM_BOXES, deviceAllocatorID);
  axom::Array<IndexType> candidates_device(0, 0, deviceAllocatorID);

  // Create views of device arrays
  auto offsets_view = offsets_device.view();
  auto counts_view = counts_device.view();

  bvh.findPoints(offsets_view, counts_view, candidates_device, NUM_BOXES, centroid_device);

  // Copy back to host
  axom::Array<IndexType> counts = axom::Array<IndexType>(counts_device, hostAllocatorID);
  axom::Array<IndexType> offsets = axom::Array<IndexType>(offsets_device, hostAllocatorID);
  axom::Array<IndexType> candidates = axom::Array<IndexType>(candidates_device, hostAllocatorID);

  EXPECT_EQ(counts[0], 1);
  EXPECT_EQ(0, candidates[offsets[0]]);

  // shift centroid outside of the BVH, should return no candidates.
  centroid[0] += 10.0;
  centroid[1] += 10.0;
  axom::copy(centroid_device, &centroid, sizeof(PointType));
  bvh.findPoints(offsets_view, counts_view, candidates_device, NUM_BOXES, centroid_device);

  // Copy back to host
  counts = axom::Array<IndexType>(counts_device, hostAllocatorID);

  EXPECT_EQ(counts[0], 0);

  axom::deallocate(centroid_device);
}

//------------------------------------------------------------------------------
/*!
 * \brief Checks that the BVH behaves properly when user supplies a single box.
 *
 *  The Test inserts a single bounding box that spans [0,1] x [0,1] x [0,1] and
 *  tests that the centroid xc=(0.5,0.5) can be found. Moreover, it shifts the
 *  point by an offset and ensures that a point that is outside is not found.
 */
template <typename ExecSpace, typename FloatType>
void check_single_box3d()
{
  constexpr int NUM_BOXES = 1;
  constexpr int NDIMS = 3;

  using BoxType = typename primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;

  const int hostAllocatorID = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  const int deviceAllocatorID = axom::execution_space<ExecSpace>::allocatorID();

  // single bounding box in [0,1] x [0,1] x [0,1]
  axom::Array<BoxType> boxes(2, 2, hostAllocatorID);
  boxes[0] = BoxType {PointType(0.), PointType(1.)};

  // Move box to device
  axom::Array<BoxType> boxes_device = axom::Array<BoxType>(boxes, deviceAllocatorID);

  // construct the BVH with a single box
  spin::BVH<NDIMS, ExecSpace, FloatType> bvh;
  bvh.setScaleFactor(1.0);  // i.e., no scaling
  bvh.initialize(boxes_device.view(), NUM_BOXES);

  // check the bounds -- should match the bounds of the input bounding box
  BoxType bounds = bvh.getBounds();

  for(int idim = 0; idim < NDIMS; ++idim)
  {
    EXPECT_NEAR(bounds.getMin()[idim], 0.0, EPS);
    EXPECT_NEAR(bounds.getMax()[idim], 1.0, EPS);
  }

  // run the find algorithm w/ the centroid of the bounding box as input.
  // Should return one and only one candidate that corresponds to the
  // single bounding box.
  PointType centroid {0.5, 0.5, 0.5};
  PointType* centroid_device = axom::allocate<PointType>(1, deviceAllocatorID);
  axom::copy(centroid_device, &centroid, sizeof(PointType));

  axom::Array<IndexType> offsets_device(NUM_BOXES, NUM_BOXES, deviceAllocatorID);
  axom::Array<IndexType> counts_device(NUM_BOXES, NUM_BOXES, deviceAllocatorID);
  axom::Array<IndexType> candidates_device(0, 0, deviceAllocatorID);

  // Create views of device arrays
  auto offsets_view = offsets_device.view();
  auto counts_view = counts_device.view();

  bvh.findPoints(offsets_view, counts_view, candidates_device, NUM_BOXES, centroid_device);

  // Copy back to host
  axom::Array<IndexType> counts = axom::Array<IndexType>(counts_device, hostAllocatorID);
  axom::Array<IndexType> offsets = axom::Array<IndexType>(offsets_device, hostAllocatorID);
  axom::Array<IndexType> candidates = axom::Array<IndexType>(candidates_device, hostAllocatorID);

  EXPECT_EQ(counts[0], 1);
  EXPECT_EQ(0, candidates[offsets[0]]);

  // shift centroid outside of the BVH, should return no candidates.
  centroid[0] += 10.0;
  centroid[1] += 10.0;
  axom::copy(centroid_device, &centroid, sizeof(PointType));
  bvh.findPoints(offsets_view, counts_view, candidates_device, NUM_BOXES, centroid_device);

  // Copy back to host
  counts = axom::Array<IndexType>(counts_device, hostAllocatorID);

  EXPECT_EQ(counts[0], 0);

  axom::deallocate(centroid_device);
}

//------------------------------------------------------------------------------

/*!
 * \brief Tests the construction of the BVH in 3D by inserting two bounding
 *  boxes in the BVH and ensuring that the bounds of the BVH are as expected.
 */
template <typename ExecSpace, typename FloatType>
void check_build_bvh_zip3d()
{
  constexpr int NUM_BOXES = 2;
  constexpr int NDIMS = 3;

  using BoxType = typename primal::BoundingBox<FloatType, NDIMS>;
  using ZipIter = typename primal::ZipIndexable<BoxType>;

  const int current_allocator = axom::getDefaultAllocatorID();
  axom::setDefaultAllocator(axom::execution_space<ExecSpace>::allocatorID());

  FloatType* xmin = axom::allocate<FloatType>(NUM_BOXES);
  FloatType* ymin = axom::allocate<FloatType>(NUM_BOXES);
  FloatType* zmin = axom::allocate<FloatType>(NUM_BOXES);

  FloatType* xmax = axom::allocate<FloatType>(NUM_BOXES);
  FloatType* ymax = axom::allocate<FloatType>(NUM_BOXES);
  FloatType* zmax = axom::allocate<FloatType>(NUM_BOXES);

  xmin[0] = ymin[0] = zmin[0] = 0.;
  xmax[0] = ymax[0] = zmax[0] = 1.;
  xmin[1] = ymin[1] = zmin[1] = 1.;
  xmax[1] = ymax[1] = zmax[1] = 2.;

  ZipIter it {{xmin, ymin, zmin}, {xmax, ymax, zmax}};

  spin::BVH<NDIMS, ExecSpace, FloatType> bvh;

  bvh.setScaleFactor(1.0);  // i.e., no scaling
  bvh.initialize(it, NUM_BOXES);

  int allocatorID = bvh.getAllocatorID();
  EXPECT_EQ(allocatorID, axom::execution_space<ExecSpace>::allocatorID());

  BoxType bounds = bvh.getBounds();

  for(int idim = 0; idim < NDIMS; ++idim)
  {
    EXPECT_NEAR(bounds.getMin()[idim], 0.0, EPS);
    EXPECT_NEAR(bounds.getMax()[idim], 2.0, EPS);
  }

  axom::deallocate(xmin);
  axom::deallocate(ymin);
  axom::deallocate(zmin);

  axom::deallocate(xmax);
  axom::deallocate(ymax);
  axom::deallocate(zmax);

  axom::setDefaultAllocator(current_allocator);
}

//------------------------------------------------------------------------------

/*!
 * \brief Tests the find algorithm of the BVH in 3D.
 *
 *  A uniform mesh is used for this test where the query points are generated
 *  by taking the centroids of the constituent cells of the mesh. Since the
 *  mesh is a uniform, cartesian mesh the find algorithm should return exactly
 *  one candidate for each query point corresponding to the cell on the mesh
 *  that generated the centroid. This property is checked by using the
 *  spin::UniformGrid class.
 *
 *  In addition, the test shifts the points by an offset to ensure that points
 *  outside the mesh return no candidate.
 *
 */
template <typename ExecSpace, typename FloatType>
void check_find_points_zip3d()
{
  constexpr int NDIMS = 3;
  constexpr IndexType N = 4;

  const int current_allocator = axom::getDefaultAllocatorID();
  axom::setDefaultAllocator(axom::execution_space<ExecSpace>::allocatorID());

  using BoxType = typename primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;
  using PointDbl = primal::Point<double, NDIMS>;

  double lo[NDIMS] = {0.0, 0.0, 0.0};
  double hi[NDIMS] = {3.0, 3.0, 3.0};
  int res[NDIMS] = {N - 1, N - 1, N - 1};

  mint::UniformMesh mesh(lo, hi, N, N, N);
  FloatType* centroids_raw = mesh.createField<FloatType>("centroid", mint::CELL_CENTERED, NDIMS);
  PointType* centroids = reinterpret_cast<PointType*>(centroids_raw);
  const IndexType ncells = mesh.getNumberOfCells();

  axom::Array<BoxType> aabbs(ncells, ncells, current_allocator);
  auto aabbs_view = aabbs.view();
  generate_aabbs_and_centroids(&mesh, aabbs_view, centroids);

  axom::Array<FloatType> xs(ncells, ncells);
  axom::Array<FloatType> ys(ncells, ncells);
  axom::Array<FloatType> zs(ncells, ncells);

  for(int icell = 0; icell < ncells; icell++)
  {
    xs[icell] = centroids[icell][0];
    ys[icell] = centroids[icell][1];
    zs[icell] = centroids[icell][2];
  }

  primal::ZipIndexable<PointType> zip_test {{xs.data(), ys.data(), zs.data()}};

  // construct the BVH
  spin::BVH<NDIMS, ExecSpace, FloatType> bvh;
  bvh.setScaleFactor(1.0);  // i.e., no scaling
  bvh.initialize(aabbs_view, ncells);

  BoxType bounds = bvh.getBounds();

  for(int idim = 0; idim < NDIMS; ++idim)
  {
    EXPECT_NEAR(bounds.getMin()[idim], lo[idim], EPS);
    EXPECT_NEAR(bounds.getMax()[idim], hi[idim], EPS);
  }

  // traverse the BVH to find the candidates for all the centroids
  axom::Array<IndexType> offsets(ncells);
  axom::Array<IndexType> counts(ncells);
  axom::Array<IndexType> candidates;
  bvh.findPoints(offsets, counts, candidates, ncells, zip_test);

  spin::UniformGrid<IndexType, NDIMS> ug(lo, hi, res);

  for(IndexType i = 0; i < ncells; ++i)
  {
    PointDbl q = PointDbl {centroids[i][0], centroids[i][1], centroids[i][2]};
    const int donorCellIdx = ug.getBinIndex(q);
    EXPECT_EQ(counts[i], 1);
    EXPECT_EQ(donorCellIdx, candidates[offsets[i]]);
  }

  axom::setDefaultAllocator(current_allocator);
}

//------------------------------------------------------------------------------

/*!
 * \brief Tests the find algorithm of the BVH in 2D.
 *
 *  A uniform mesh is used for this test where the query points are generated
 *  by taking the centroids of the constituent cells of the mesh. Since the
 *  mesh is a uniform, cartesian mesh the find algorithm should return exactly
 *  one candidate for each query point corresponding to the cell on the mesh
 *  that generated the centroid. This property is checked by using the
 *  spin::UniformGrid class.
 *
 *  In addition, the test shifts the points by an offset to ensure that points
 *  outside the mesh return no candidate.
 *
 */
template <typename ExecSpace, typename FloatType>
void check_find_points_zip2d()
{
  constexpr int NDIMS = 2;
  constexpr IndexType N = 4;

  const int current_allocator = axom::getDefaultAllocatorID();
  axom::setDefaultAllocator(axom::execution_space<ExecSpace>::allocatorID());

  using BoxType = typename primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;
  using PointDbl = primal::Point<double, NDIMS>;

  double lo[NDIMS] = {0.0, 0.0};
  double hi[NDIMS] = {3.0, 3.0};
  int res[NDIMS] = {N - 1, N - 1};

  mint::UniformMesh mesh(lo, hi, N, N);
  FloatType* centroids_raw = mesh.createField<FloatType>("centroid", mint::CELL_CENTERED, NDIMS);
  PointType* centroids = reinterpret_cast<PointType*>(centroids_raw);
  const IndexType ncells = mesh.getNumberOfCells();

  axom::Array<BoxType> aabbs(ncells, ncells, current_allocator);
  auto aabbs_view = aabbs.view();
  generate_aabbs_and_centroids(&mesh, aabbs_view, centroids);

  axom::Array<FloatType> xs(ncells, ncells);
  axom::Array<FloatType> ys(ncells, ncells);
  FloatType* zs {nullptr};

  for(int icell = 0; icell < ncells; icell++)
  {
    xs[icell] = centroids[icell][0];
    ys[icell] = centroids[icell][1];
  }

  primal::ZipIndexable<PointType> zip_test {{xs.data(), ys.data(), zs}};

  // construct the BVH
  spin::BVH<NDIMS, ExecSpace, FloatType> bvh;
  bvh.setScaleFactor(1.0);  // i.e., no scaling
  bvh.initialize(aabbs_view, ncells);

  BoxType bounds = bvh.getBounds();

  for(int idim = 0; idim < NDIMS; ++idim)
  {
    EXPECT_NEAR(bounds.getMin()[idim], lo[idim], EPS);
    EXPECT_NEAR(bounds.getMax()[idim], hi[idim], EPS);
  }

  // traverse the BVH to find the candidates for all the centroids
  axom::Array<IndexType> offsets(ncells);
  axom::Array<IndexType> counts(ncells);
  axom::Array<IndexType> candidates;
  bvh.findPoints(offsets, counts, candidates, ncells, zip_test);

  spin::UniformGrid<IndexType, NDIMS> ug(lo, hi, res);

  for(IndexType i = 0; i < ncells; ++i)
  {
    PointDbl q = PointDbl {centroids[i][0], centroids[i][1]};
    const int donorCellIdx = ug.getBinIndex(q);
    EXPECT_EQ(counts[i], 1);
    EXPECT_EQ(donorCellIdx, candidates[offsets[i]]);
  }  // END for all cell centroids

  axom::setDefaultAllocator(current_allocator);
}

//---------------------------------------------------------------------------

/*!
 * \brief Makes an array of 2D points for testing the BVH.
 *
 * \return points The array of points to use for testing.
 */
template <typename FloatType>
axom::Array<axom::primal::Point<FloatType, 2>> make_query_points_2d()
{
  int dims[] = {101, 101};
  FloatType x0 = -1.5, x1 = 1.5;
  FloatType y0 = -1.5, y1 = 1.5;
  axom::Array<FloatType> x(dims[0]), y(dims[1]);
  axom::numerics::linspace(x0, x1, x.data(), dims[0]);
  axom::numerics::linspace(y0, y1, y.data(), dims[1]);
  axom::Array<axom::primal::Point<FloatType, 2>> points;
  points.reserve(dims[0] * dims[1]);
  for(int j = 0; j < dims[1]; j++)
  {
    for(int i = 0; i < dims[0]; i++)
    {
      points.push_back(axom::primal::Point<FloatType, 2>({x[i], y[j]}));
    }
  }
  return points;
}

//---------------------------------------------------------------------------

/*!
 * \brief Tests inserting a single point into the BVH and querying a set of
 *        points against it, using a pattern seen in DistributedClosestPoint.
 *        The test demonstrates that the BVH returns an in range value to
 *        the checkMinDist lambda.
 *
 * \param [in] bvh The BVH object to use.
 * \param [in] points The points that will be inserted in the BVH as bboxes.
 * \param [in] query_pts The array of query points to use against the BVH.
 * \param [in] none Whether to add no points to the BVH. If this is the case,
 *                  none of the queries against the BVH will set the minElem
 *                  value and we use none so we know the expected result.
 */
template <typename BVHType, typename PointType>
void bvh_compute_point_distances_2d(BVHType& bvh,
                                    axom::Array<PointType>& points,
                                    axom::Array<PointType>& query_pts,
                                    bool none)
{
  EXPECT_TRUE(!query_pts.empty());

  using ExecSpace = typename BVHType::ExecSpaceType;
  using FloatType = typename PointType::CoordType;
  using BoxType = axom::primal::BoundingBox<FloatType, 2>;
  constexpr int INVALID_ELEMENT_INDEX = -1;
  constexpr int FIRST_ELEMENT_INDEX = 0;

  const int hostAllocatorID = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  const int deviceAllocatorID = axom::execution_space<ExecSpace>::allocatorID();

  // Borrowed from DistibutedClosestPoint.
  struct MinCandidate
  {
    /// Squared distance to query point
    double minSqDist {numerics::floating_point_limits<double>::max()};
    /// Index within mesh of closest element
    int minElem {INVALID_ELEMENT_INDEX};
  };

  // Initialize the BVH with the points.
  axom::IndexType npts = none ? 0 : points.size();
  // do not allocate 0 elements
  axom::Array<BoxType> bboxes = npts ? axom::Array<BoxType>(npts, npts, hostAllocatorID)
                                     : axom::Array<BoxType>(1, 1, hostAllocatorID);
  for(axom::IndexType i = 0; i < npts; i++)
  {
    bboxes[i] = BoxType(points[i]);
  }

  // Copy boxes to device
  axom::Array<BoxType> bboxes_device = axom::Array<BoxType>(bboxes, deviceAllocatorID);

  bvh.initialize(bboxes_device.view(), npts);

  // Call the BVH like the DistributedClosestPoint does.
  auto it = bvh.getTraverser();

  // Make a results array to contain the data values we read.
  axom::Array<int> results_device(query_pts.size(), query_pts.size(), deviceAllocatorID);
  axom::ArrayView<int> results_view = results_device.view();

  // Loop over the query points.
  axom::Array<PointType> points_device = axom::Array<PointType>(points, deviceAllocatorID);
  axom::ArrayView<PointType> points_device_view = points_device.view();
  axom::Array<PointType> query_pts_device = axom::Array<PointType>(query_pts, deviceAllocatorID);
  axom::ArrayView<PointType> query_pts_device_view = query_pts_device.view();
  npts = query_pts.size();
  axom::for_all<ExecSpace>(npts, [=] AXOM_HOST_DEVICE(std::int32_t idx) mutable {
    // Get the current query point.
    auto qpt = query_pts_device_view[idx];
    MinCandidate curr_min;

    auto checkMinDist = [&](std::int32_t current_node, const std::int32_t* leaf_nodes) {
      int candidate_idx = leaf_nodes[current_node];
      const PointType candidate_pt = points_device_view[candidate_idx];
      const double sq_dist = squared_distance(qpt, candidate_pt);

      if(sq_dist < curr_min.minSqDist)
      {
        curr_min.minSqDist = sq_dist;
        curr_min.minElem = candidate_idx;
      }
    };

    // Borrowed from DistributedClosestPoint.
    auto traversePredicate = [&](const PointType& p, const BoxType& bb) -> bool {
      auto sqDist = squared_distance(p, bb);
      return sqDist <= curr_min.minSqDist;
    };

    // Traverse the tree, searching for the point with minimum distance.
    it.traverse_tree(qpt, checkMinDist, traversePredicate);

    // Save the index of the minElem.
    results_view[idx] = curr_min.minElem;
  });

  // Copy results back to host
  axom::Array<int> results = axom::Array<int>(results_device, hostAllocatorID);

  // Make sure all of the indices we found are the expected value.
  int expected_idx = none ? INVALID_ELEMENT_INDEX : FIRST_ELEMENT_INDEX;
  for(axom::IndexType i = 0; i < results.size(); i++)
  {
    EXPECT_EQ(expected_idx, results[i]);
  }
}

//------------------------------------------------------------------------------
template <typename ExecType, typename FloatType>
void check_0_or_1_bbox_2d()
{
  // Make a 1 element array that we'll access from a BVH callback lambda.
  using PointType = axom::primal::Point<FloatType, 2>;
  axom::Array<PointType> src_pts;
  PointType a({0.45, 0.8});
  src_pts.push_back(a);

  // Make query points.
  auto query_pts = make_query_points_2d<FloatType>();

  // 1 src point
  spin::BVH<2, ExecType, FloatType> bvh;
  bvh_compute_point_distances_2d(bvh, src_pts, query_pts, false);
  EXPECT_TRUE(bvh.getBounds().isValid());

  // 0 src points
  spin::BVH<2, ExecType, FloatType> bvh2;
  bvh_compute_point_distances_2d(bvh2, src_pts, query_pts, true);
  EXPECT_FALSE(bvh2.getBounds().isValid());
}

//------------------------------------------------------------------------------
/*!
 * \brief Tests LinearBVHTraverser::reduce_leaves by reducing across BVH of points
 *        a field that counts how many points are contained in each node.
 *
 * For a BVH with N leaves, LinearBVH stores 2*(N-1) "node slots" in its
 * internal representation. Exactly N of those slots correspond to leaf nodes.
 * When each leaf contributes 1, internal nodes must reduce to a value > 1.
 */
template <typename ExecSpace, typename FloatType>
void check_reduce_leaves_point_counts_2d()
{
  constexpr int NDIMS = 2;

  using BVHType = spin::BVH<NDIMS, ExecSpace, FloatType>;
  using BoxType = typename BVHType::BoxType;
  using PointType = typename BVHType::PointType;
  using CountType = axom::IndexType;

  const int hostAllocatorID = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  const int execAllocatorID = axom::execution_space<ExecSpace>::allocatorID();

  // Build a deterministic set of distinct points.
  constexpr axom::IndexType NX = 8;
  constexpr axom::IndexType NY = 8;
  constexpr axom::IndexType NPTS = NX * NY;

  axom::Array<BoxType> bboxes(NPTS, NPTS, hostAllocatorID);
  axom::IndexType idx = 0;
  for(axom::IndexType j = 0; j < NY; ++j)
  {
    for(axom::IndexType i = 0; i < NX; ++i, ++idx)
    {
      const auto x = static_cast<FloatType>(i) + static_cast<FloatType>(0.25);
      const auto y = static_cast<FloatType>(j) + static_cast<FloatType>(0.75);
      bboxes[idx] = BoxType(PointType {x, y});
    }
  }
  EXPECT_EQ(idx, NPTS);

  // Copy boxes to the execution space allocator and build the BVH.
  axom::Array<BoxType> bboxes_exec(bboxes, execAllocatorID);
  BVHType bvh;
  bvh.setScaleFactor(1.0);
  bvh.initialize(bboxes_exec.view(), NPTS);

  // Reduce the BVH into a field that counts points per node.
  const auto traverser = bvh.getTraverser();
  auto leafToOne = [=] AXOM_HOST_DEVICE(std::int32_t) -> CountType {
    return static_cast<CountType>(1);
  };

  axom::Array<CountType> counts =
    traverser.template reduce_leaves<ExecSpace, CountType>(leafToOne, hostAllocatorID);

  // For a BVH with N leaves, LinearBVH stores 2*(N-1) node slots.
  ASSERT_EQ(counts.size(), static_cast<axom::IndexType>(2 * (NPTS - 1)));

  // The implicit root's children live at indices 0 and 1.
  ASSERT_EQ(counts[0] + counts[1], NPTS);

  // Each node should have a count between 1 and N, and a power of 2
  axom::IndexType nleaf_nodes = 0;
  for(axom::IndexType n = 0; n < counts.size(); ++n)
  {
    EXPECT_GE(counts[n], 1);
    EXPECT_LE(counts[n], NPTS);

    if(counts[n] == 1)
    {
      ++nleaf_nodes;
    }
    else
    {
      EXPECT_EQ(counts[n] % 2, 0);
    }
  }

  // There should be exactly N leaf nodes.
  EXPECT_EQ(nleaf_nodes, NPTS);

  // Original primitive IDs, rather than BVH leaf slots, determine the result.
  auto leafToId = [=] AXOM_HOST_DEVICE(std::int32_t primitive_id) -> CountType {
    return static_cast<CountType>(primitive_id + 1);
  };
  const auto id_sums =
    traverser.template reduce_leaves<ExecSpace, CountType>(leafToId, hostAllocatorID);
  EXPECT_EQ(id_sums[0] + id_sums[1], NPTS * (NPTS + 1) / 2);
}

} /* end unnamed namespace */

//------------------------------------------------------------------------------
// UNIT TESTS
//------------------------------------------------------------------------------
TEST(spin_bvh, build2D_sequential)
{
  check_build_bvh<2, axom::SEQ_EXEC, double>();
  check_build_bvh<2, axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, linear_bvh_traverse_leaves)
{
  constexpr int NDIMS = 2;
  constexpr axom::IndexType NUM_BOXES = 4;
  using FloatType = double;
  using BoxType = primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;
  using LinearBVH = spin::policy::LinearBVH<FloatType, NDIMS, axom::SEQ_EXEC>;

  const int allocator_id = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  axom::Array<BoxType> boxes(NUM_BOXES, NUM_BOXES, allocator_id);
  for(axom::IndexType i = 0; i < NUM_BOXES; ++i)
  {
    // The input position is the primitive ID stored in the corresponding leaf.
    boxes[i] = BoxType(PointType {static_cast<FloatType>(i), 0.});
  }

  // The unbucketed (default) policy stores one original primitive ID in every leaf.
  LinearBVH bvh;
  bvh.buildImpl(boxes.view(), NUM_BOXES, 1.0, allocator_id);

  axom::IndexType primitive_count = 0;
  std::int32_t primitive_id_sum = 0;

  // Define dummy predicate that always accepts the bounding box
  const auto accept_all = [](const PointType&, const BoxType&) { return true; };

  // The leaf callback receives one original primitive ID for each visited leaf.
  bvh.getTraverserImpl().traverse_leaves(
    PointType {0., 0.},
    [&](const std::int32_t primitive_id) {
      ++primitive_count;
      primitive_id_sum += primitive_id;
    },
    accept_all);

  EXPECT_EQ(primitive_count, NUM_BOXES);
  EXPECT_EQ(primitive_id_sum, 0 + 1 + 2 + 3);
}

//------------------------------------------------------------------------------
TEST(spin_bvh, bucketed_policy_traversal_and_reduction)
{
  constexpr int NDIMS = 2;
  constexpr axom::IndexType NUM_BOXES = 4;
  using FloatType = double;
  using BoxType = primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;
  using BucketedLinearBVH =
    spin::policy::LinearBVH<FloatType, NDIMS, axom::SEQ_EXEC, spin::policy::LinearBVHType::BucketedPrimitiveLeaves>;

  const int allocator_id = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  axom::Array<BoxType> boxes(NUM_BOXES, NUM_BOXES, allocator_id);
  for(axom::IndexType i = 0; i < NUM_BOXES; ++i)
  {
    // The input position is the primitive ID expected from traversal.
    boxes[i] = BoxType(PointType {static_cast<FloatType>(i), 0.});
  }

  // Build the policy directly when testing its traversal interface.
  BucketedLinearBVH bvh;

  // A max_bucket_size equal to the input size produces one real bucket.
  // The builder supplies one empty padded bucket to match a binary topology.
  bvh.buildImpl(boxes.view(), NUM_BOXES, NUM_BOXES, 1.0, allocator_id);

  const auto traverser = bvh.getTraverserImpl();
  axom::IndexType primitive_count = 0;
  std::vector<std::int32_t> all_primitive_ids;

  // Define dummy predicate that always accepts the bounding box
  const auto accept_all = [](const PointType&, const BoxType&) { return true; };

  // traverse_leaves() presents the IDs in each visited bucket as an ArrayView.
  traverser.traverse_leaves(
    PointType {0., 0.},
    [&](const axom::ArrayView<const std::int32_t> bucket_primitive_ids) {
      primitive_count += bucket_primitive_ids.size();
      for(const auto primitive_id : bucket_primitive_ids)
      {
        all_primitive_ids.push_back(primitive_id);
      }
    },
    accept_all);

  EXPECT_EQ(NUM_BOXES, primitive_count);
  std::sort(all_primitive_ids.begin(), all_primitive_ids.end());
  EXPECT_EQ((std::vector<std::int32_t> {0, 1, 2, 3}), all_primitive_ids);

  axom::IndexType raw_primitive_count = 0;
  std::vector<std::int32_t> raw_primitive_ids;

  // traverse_tree() exposes the bucket's storage range for clients that need
  // direct access to the flattened primitive-ID storage.
  traverser.traverse_tree(
    PointType {0., 0.},
    [&](std::int32_t leaf_slot,
        axom::IndexType storage_offset,
        axom::IndexType storage_size,
        const std::int32_t* primitive_id_storage) {
      EXPECT_GE(leaf_slot, 0);
      EXPECT_GE(storage_offset, 0);
      for(axom::IndexType i = 0; i < storage_size; ++i)
      {
        ++raw_primitive_count;
        raw_primitive_ids.push_back(primitive_id_storage[storage_offset + i]);
      }
    },
    accept_all);

  EXPECT_EQ(NUM_BOXES, raw_primitive_count);
  std::sort(raw_primitive_ids.begin(), raw_primitive_ids.end());
  EXPECT_EQ((std::vector<std::int32_t> {0, 1, 2, 3}), raw_primitive_ids);

  // reduce_leaves() evaluates one value per bucket, then sums child values
  // upward through the BVH. Counting IDs therefore gives subtree populations.
  const auto primitive_count_in_bucket =
    [](const axom::ArrayView<const std::int32_t> primitive_ids) -> axom::IndexType {
    return primitive_ids.size();
  };
  const auto counts =
    traverser.template reduce_leaves<axom::SEQ_EXEC, axom::IndexType>(primitive_count_in_bucket,
                                                                      allocator_id);

  ASSERT_EQ(2, counts.size());
  EXPECT_EQ(NUM_BOXES, counts[0] + counts[1]);
}

//------------------------------------------------------------------------------
TEST(spin_bvh, bucketed_bvh_facade_construction)
{
  constexpr int NDIMS = 2;
  constexpr axom::IndexType NUM_BOXES = 4;
  using FloatType = double;
  using BoxType = primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;
  using BucketedBVH = spin::BVH<NDIMS, axom::SEQ_EXEC, FloatType, spin::BVHType::BucketedLinearBVH>;

  const int allocator_id = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  axom::Array<BoxType> boxes(NUM_BOXES, NUM_BOXES, allocator_id);
  for(axom::IndexType i = 0; i < NUM_BOXES; ++i)
  {
    boxes[i] = BoxType(PointType {static_cast<FloatType>(i), 0.});
  }

  BucketedBVH::BuildParameters parameters {.maxBucketSize = 2,
                                           .ordering = spin::SpaceFillingCurve::Hilbert};

  // The public facade selects the bucketed policy from its fourth template
  // parameter and accepts its policy-specific build parameters.
  BucketedBVH bvh;
  ASSERT_EQ(spin::BVH_BUILD_OK, bvh.initialize(boxes.view(), NUM_BOXES, parameters));

  // The constructor overload accepts the same build parameters as initialize().
  BucketedBVH constructed_bvh(boxes.view(),
                              NUM_BOXES,
                              parameters,
                              allocator_id,
                              FloatType {0.0},
                              FloatType {1.0});
  EXPECT_TRUE(constructed_bvh.isInitialized());

  axom::IndexType primitive_count = 0;
  axom::IndexType largest_bucket_size = 0;

  // Define dummy predicate that always accepts the bounding box
  const auto accept_all = [](const PointType&, const BoxType&) { return true; };

  // The facade forwards traversal to the selected policy's bucketed traverser.
  bvh.getTraverser().traverse_leaves(
    PointType {0., 0.},
    [&](const auto& primitive_ids) {
      primitive_count += primitive_ids.size();
      if(primitive_ids.size() > largest_bucket_size)
      {
        largest_bucket_size = primitive_ids.size();
      }
    },
    accept_all);

  EXPECT_EQ(NUM_BOXES, primitive_count);
  EXPECT_EQ(parameters.maxBucketSize, largest_bucket_size);
}

//------------------------------------------------------------------------------
TEST(spin_bvh, bucketed_bvh_facade_zero_and_one_input)
{
  constexpr int NDIMS = 2;
  using FloatType = double;
  using BoxType = primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;
  using BucketedBVH = spin::BVH<NDIMS, axom::SEQ_EXEC, FloatType, spin::BVHType::BucketedLinearBVH>;

  const int allocator_id = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  // One valid input is used after checking the zero-input case.
  const axom::Array<BoxType> boxes({BoxType(PointType {1., 2.})}, allocator_id);
  const auto accept_all = [](const PointType&, const BoxType&) { return true; };
  const auto collect_primitive_ids = [&](const BucketedBVH& bvh) {
    std::vector<std::int32_t> primitive_ids;
    bvh.getTraverser().traverse_leaves(
      PointType {1., 2.},
      [&](const auto& bucket_primitive_ids) {
        primitive_ids.insert(primitive_ids.end(),
                             bucket_primitive_ids.begin(),
                             bucket_primitive_ids.end());
      },
      accept_all);
    std::sort(primitive_ids.begin(), primitive_ids.end());
    return primitive_ids;
  };

  const auto count_in_bucket = [](const auto& primitive_ids) -> axom::IndexType {
    return primitive_ids.size();
  };
  for(const auto grouping :
      {spin::BucketedBVHGrouping::SharedPrefix, spin::BucketedBVHGrouping::Sequential})
  {
    SCOPED_TRACE(static_cast<int>(grouping));
    for(const auto max_bucket_size : {1, 2, 4})
    {
      SCOPED_TRACE(max_bucket_size);
      const BucketedBVH::BuildParameters parameters {.maxBucketSize = max_bucket_size,
                                                     .grouping = grouping};
      BucketedBVH bvh;
      // An empty BVH has invalid bounds and no primitive IDs, including in reductions.
      ASSERT_EQ(spin::BVH_BUILD_OK,
                bvh.initialize(static_cast<const BoxType*>(nullptr), 0, parameters));
      EXPECT_TRUE(bvh.isInitialized());
      EXPECT_FALSE(bvh.getBounds().isValid());
      EXPECT_TRUE(collect_primitive_ids(bvh).empty());
      const auto empty_counts =
        bvh.getTraverser().reduce_leaves<axom::SEQ_EXEC, axom::IndexType>(count_in_bucket,
                                                                          allocator_id);
      ASSERT_EQ(2, empty_counts.size());
      EXPECT_EQ(0, empty_counts[0] + empty_counts[1]);

      // Reinitializing with one primitive must not introduce a padded primitive ID.
      ASSERT_EQ(spin::BVH_BUILD_OK, bvh.initialize(boxes.view(), 1, parameters));
      EXPECT_TRUE(bvh.isInitialized());
      EXPECT_TRUE(bvh.getBounds().isValid());
      EXPECT_EQ((std::vector<std::int32_t> {0}), collect_primitive_ids(bvh));
      const auto counts =
        bvh.getTraverser().reduce_leaves<axom::SEQ_EXEC, axom::IndexType>(count_in_bucket,
                                                                          allocator_id);
      ASSERT_EQ(2, counts.size());
      EXPECT_EQ(1, counts[0] + counts[1]);
    }
  }
}

//------------------------------------------------------------------------------
TEST(spin_bvh, bucketed_policy_shared_prefix_grouping)
{
  constexpr int NDIMS = 2;
  constexpr axom::IndexType NUM_BOXES = 4;
  using FloatType = double;
  using BoxType = primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;
  using BucketedLinearBVH =
    spin::policy::LinearBVH<FloatType, NDIMS, axom::SEQ_EXEC, spin::policy::LinearBVHType::BucketedPrimitiveLeaves>;

  const int allocator_id = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  axom::Array<BoxType> boxes(NUM_BOXES, NUM_BOXES, allocator_id);
  for(axom::IndexType i = 0; i < NUM_BOXES; ++i)
  {
    // The normalized x coordinates occupy both values of the first useful
    // spatial-key bit. A target of two therefore produces two spatial buckets.
    boxes[i] = BoxType(PointType {static_cast<FloatType>(i), 0.});
  }

  // Define dummy predicate that always accepts the bounding box
  const auto accept_all = [](const PointType&, const BoxType&) { return true; };

  // The same spatial layout is built with both key orderings. Shared-prefix
  // grouping should form two spatially coherent buckets in either ordering.
  for(const auto ordering : {spin::SpaceFillingCurve::Morton, spin::SpaceFillingCurve::Hilbert})
  {
    BucketedLinearBVH bvh;
    bvh.buildImpl(boxes.view(), NUM_BOXES, 2, 1.0, allocator_id, ordering);

    std::vector<axom::IndexType> bucket_sizes;
    bvh.getTraverserImpl().traverse_leaves(
      PointType {0., 0.},
      [&](const auto& primitive_ids) {
        if(primitive_ids.size() > 0)
        {
          bucket_sizes.push_back(primitive_ids.size());
        }
      },
      accept_all);

    ASSERT_EQ(2, bucket_sizes.size());
    EXPECT_EQ(2, bucket_sizes[0]);
    EXPECT_EQ(2, bucket_sizes[1]);
  }
}

//------------------------------------------------------------------------------
TEST(spin_bvh, bucketed_bvh_facade_sequential_grouping)
{
  constexpr int NDIMS = 2;
  constexpr axom::IndexType NUM_BOXES = 5;
  using FloatType = double;
  using BoxType = primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;
  using BucketedBVH = spin::BVH<NDIMS, axom::SEQ_EXEC, FloatType, spin::BVHType::BucketedLinearBVH>;

  const int allocator_id = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  axom::Array<BoxType> boxes(NUM_BOXES, NUM_BOXES, allocator_id);
  for(axom::IndexType i = 0; i < NUM_BOXES; ++i)
  {
    boxes[i] = BoxType(PointType {static_cast<FloatType>(i), 0.});
  }

  BucketedBVH::BuildParameters parameters {.maxBucketSize = 3,
                                           .ordering = spin::SpaceFillingCurve::Morton,
                                           .grouping = spin::BucketedBVHGrouping::Sequential};
  // Sequential grouping fills consecutive spatially ordered buckets to the
  // target size, leaving only the final bucket short.
  BucketedBVH bvh;
  ASSERT_EQ(spin::BVH_BUILD_OK, bvh.initialize(boxes.view(), NUM_BOXES, parameters));

  // Define dummy predicate that always accepts the bounding box
  const auto accept_all = [](const PointType&, const BoxType&) { return true; };

  std::vector<axom::IndexType> bucket_sizes;
  bvh.getTraverser().traverse_leaves(
    PointType {0., 0.},
    [&](const auto& primitive_ids) {
      if(primitive_ids.size() > 0)
      {
        bucket_sizes.push_back(primitive_ids.size());
      }
    },
    accept_all);

  std::sort(bucket_sizes.begin(), bucket_sizes.end());
  ASSERT_EQ(2, bucket_sizes.size());
  EXPECT_EQ(2, bucket_sizes[0]);
  EXPECT_EQ(3, bucket_sizes[1]);
}

//------------------------------------------------------------------------------
// Checks traversal and reduction for padded BVH leaves
template <typename ExecSpace>
void check_small_bvh_padding()
{
  using BVHType = spin::BVH<2, ExecSpace, double>;
  using BoxType = typename BVHType::BoxType;
  using PointType = typename BVHType::PointType;
  const int allocator_id = axom::execution_space<ExecSpace>::allocatorID();
  const axom::Array<BoxType> boxes({BoxType(PointType {1., 2.}),
                                    BoxType(PointType {2., 2.}),
                                    BoxType(PointType {3., 2.}),
                                    BoxType(PointType {4., 2.})},
                                   allocator_id);
  const auto accept_all = [](const PointType&, const BoxType&) { return true; };

  for(const int size : {0, 1, 2, 4})
  {
    SCOPED_TRACE(size);
    BVHType bvh;
    const int result = size == 0 ? bvh.initialize(static_cast<const BoxType*>(nullptr), size)
                                 : bvh.initialize(boxes.view(), size);
    ASSERT_EQ(spin::BVH_BUILD_OK, result);
    EXPECT_EQ(size != 0, bvh.getBounds().isValid());

    // Accept every valid box so any padded leaf passed to the callback is visible.
    int visited_count = 0;
    int visited_mask = 0;
    bvh.getTraverser().traverse_leaves(
      PointType {1., 2.},
      [&](std::int32_t id) {
        ++visited_count;
        EXPECT_GE(id, 0);
        EXPECT_LT(id, size);
        if(id >= 0 && id < size)
        {
          visited_mask |= 1 << id;
        }
      },
      accept_all);
    EXPECT_EQ(size, visited_count);
    EXPECT_EQ((1 << size) - 1, visited_mask);

    // Count reduction calls across both sequential and OpenMP execution.
    std::atomic<int> action_calls {0};
    const auto leaf_action = [&](std::int32_t id) -> axom::IndexType {
      ++action_calls;
      return id + 1;
    };
    const auto counts =
      bvh.getTraverser().template reduce_leaves<ExecSpace, axom::IndexType>(leaf_action,
                                                                            allocator_id);
    ASSERT_GE(counts.size(), 2);
    EXPECT_EQ(size * (size + 1) / 2, counts[0] + counts[1]);
    EXPECT_EQ(size, action_calls.load());
  }
}

TEST(spin_bvh, small_bvh_padding_sequential) { check_small_bvh_padding<axom::SEQ_EXEC>(); }

#if defined(AXOM_USE_OPENMP) && defined(AXOM_USE_RAJA)
TEST(spin_bvh, small_bvh_padding_omp) { check_small_bvh_padding<axom::OMP_EXEC>(); }
#endif

//------------------------------------------------------------------------------
TEST(spin_bvh, bucketed_policy_splits_equal_morton_codes_at_target_size)
{
  constexpr int NDIMS = 2;
  constexpr axom::IndexType NUM_BOXES = 3;
  using FloatType = double;
  using BoxType = primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;
  using BucketedLinearBVH =
    spin::policy::LinearBVH<FloatType, NDIMS, axom::SEQ_EXEC, spin::policy::LinearBVHType::BucketedPrimitiveLeaves>;

  const int allocator_id = axom::execution_space<axom::SEQ_EXEC>::allocatorID();
  axom::Array<BoxType> boxes(NUM_BOXES, NUM_BOXES, allocator_id);
  for(axom::IndexType i = 0; i < NUM_BOXES; ++i)
  {
    // Identical centroids have identical full Morton codes and therefore
    // exercise the stable-order fallback after spatial bits are exhausted.
    boxes[i] = BoxType(PointType {0., 0.});
  }

  BucketedLinearBVH bvh;
  // Equal keys have no spatial bit at which to split, so the policy falls back
  // to sequential chunks while retaining the requested bucket-size limit.
  bvh.buildImpl(boxes.view(), NUM_BOXES, 2, 1.0, allocator_id);

  // Define dummy predicate that always accepts the bounding box
  const auto accept_all = [](const PointType&, const BoxType&) { return true; };

  axom::IndexType largest_bucket_size = 0;
  axom::IndexType primitive_count = 0;
  axom::IndexType nonempty_bucket_count = 0;
  bvh.getTraverserImpl().traverse_leaves(
    PointType {0., 0.},
    [&](const auto& primitive_ids) {
      if(primitive_ids.size() > largest_bucket_size)
      {
        largest_bucket_size = primitive_ids.size();
      }
      primitive_count += primitive_ids.size();
      nonempty_bucket_count += primitive_ids.size() > 0 ? 1 : 0;
    },
    accept_all);

  EXPECT_EQ(2, largest_bucket_size);
  EXPECT_EQ(NUM_BOXES, primitive_count);
  EXPECT_EQ(2, nonempty_bucket_count);
}

//------------------------------------------------------------------------------
#if defined(AXOM_USE_OPENMP) && defined(AXOM_USE_RAJA)

TEST(spin_bvh, bucketed_bvh_facade_omp)
{
  constexpr int NDIMS = 2;
  constexpr axom::IndexType NUM_BOXES = 257;
  constexpr axom::IndexType MAX_BUCKET_SIZE = 3;
  using FloatType = double;
  using BoxType = primal::BoundingBox<FloatType, NDIMS>;
  using PointType = primal::Point<FloatType, NDIMS>;
  using BucketedBVH = spin::BVH<NDIMS, axom::OMP_EXEC, FloatType, spin::BVHType::BucketedLinearBVH>;

  const int allocator_id = axom::execution_space<axom::OMP_EXEC>::allocatorID();
  axom::Array<BoxType> boxes(NUM_BOXES, NUM_BOXES, allocator_id);
  for(axom::IndexType i = 0; i < NUM_BOXES; ++i)
  {
    boxes[i] = BoxType(PointType {static_cast<FloatType>(i), static_cast<FloatType>(i % 7)});
  }

  const auto accept_all = [](const PointType&, const BoxType&) { return true; };
  // Exercise both grouping policies through the facade with OpenMP construction.
  for(const auto grouping :
      {spin::BucketedBVHGrouping::SharedPrefix, spin::BucketedBVHGrouping::Sequential})
  {
    BucketedBVH::BuildParameters parameters {.maxBucketSize = MAX_BUCKET_SIZE,
                                             .ordering = spin::SpaceFillingCurve::Morton,
                                             .grouping = grouping};
    BucketedBVH bvh;
    ASSERT_EQ(spin::BVH_BUILD_OK, bvh.initialize(boxes.view(), NUM_BOXES, parameters));

    axom::IndexType primitive_count = 0;
    axom::IndexType largest_bucket_size = 0;
    bvh.getTraverser().traverse_leaves(
      PointType {0., 0.},
      [&](const auto& primitive_ids) {
        primitive_count += primitive_ids.size();
        largest_bucket_size = std::max(largest_bucket_size, primitive_ids.size());
      },
      accept_all);

    EXPECT_EQ(NUM_BOXES, primitive_count);
    EXPECT_LE(largest_bucket_size, MAX_BUCKET_SIZE);
  }
}

//------------------------------------------------------------------------------
#endif

//------------------------------------------------------------------------------
TEST(spin_bvh, construct2D_sequential)
{
  check_construct_bvh<2, axom::SEQ_EXEC, double>();
  check_construct_bvh<2, axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, build3D_sequential)
{
  check_build_bvh<3, axom::SEQ_EXEC, double>();
  check_build_bvh<3, axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, construct3D_sequential)
{
  check_construct_bvh<3, axom::SEQ_EXEC, double>();
  check_construct_bvh<3, axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_bounding_boxes_3d_sequential)
{
  check_find_bounding_boxes3d<axom::SEQ_EXEC, double>();
  check_find_bounding_boxes3d<axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_bounding_boxes_2d_sequential)
{
  check_find_bounding_boxes2d<axom::SEQ_EXEC, double>();
  check_find_bounding_boxes2d<axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_rays_3d_sequential)
{
  check_find_rays3d<axom::SEQ_EXEC, double>();
  check_find_rays3d<axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_rays_2d_sequential)
{
  check_find_rays2d<axom::SEQ_EXEC, double>();
  check_find_rays2d<axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_points_3d_sequential)
{
  check_find_points3d<axom::SEQ_EXEC, double>();
  check_find_points3d<axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_points_2d_sequential)
{
  check_find_points2d<axom::SEQ_EXEC, double>();
  check_find_points2d<axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, single_box2d_sequential)
{
  check_single_box2d<axom::SEQ_EXEC, double>();
  check_single_box2d<axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, single_box3d_sequential)
{
  check_single_box3d<axom::SEQ_EXEC, double>();
  check_single_box3d<axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, construct3D_sequential_zip)
{
  check_build_bvh_zip3d<axom::SEQ_EXEC, double>();
  check_build_bvh_zip3d<axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_points_2d_sequential_zip)
{
  check_find_points_zip2d<axom::SEQ_EXEC, double>();
  check_find_points_zip2d<axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_points_3d_sequential_zip)
{
  check_find_points_zip3d<axom::SEQ_EXEC, double>();
  check_find_points_zip3d<axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, single_bbox_sequential)
{
  check_0_or_1_bbox_2d<axom::SEQ_EXEC, double>();
  check_0_or_1_bbox_2d<axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, reduce_leaves_point_counts_sequential)
{
  check_reduce_leaves_point_counts_2d<axom::SEQ_EXEC, double>();
  check_reduce_leaves_point_counts_2d<axom::SEQ_EXEC, float>();
}

//------------------------------------------------------------------------------
#if defined(AXOM_USE_OPENMP) && defined(AXOM_USE_RAJA)

TEST(spin_bvh, build2D_omp)
{
  check_build_bvh<2, axom::OMP_EXEC, double>();
  check_build_bvh<2, axom::OMP_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, construct2D_omp)
{
  check_construct_bvh<2, axom::OMP_EXEC, double>();
  check_construct_bvh<2, axom::OMP_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, build3D_omp)
{
  check_build_bvh<3, axom::OMP_EXEC, double>();
  check_build_bvh<3, axom::OMP_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, construct3D_omp)
{
  check_construct_bvh<3, axom::OMP_EXEC, double>();
  check_construct_bvh<3, axom::OMP_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_bounding_boxes_3d_omp)
{
  check_find_bounding_boxes3d<axom::OMP_EXEC, double>();
  check_find_bounding_boxes3d<axom::OMP_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_bounding_boxes_2d_omp)
{
  check_find_bounding_boxes2d<axom::OMP_EXEC, double>();
  check_find_bounding_boxes2d<axom::OMP_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_rays_3d_omp)
{
  check_find_rays3d<axom::OMP_EXEC, double>();
  check_find_rays3d<axom::OMP_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_rays_2d_omp)
{
  check_find_rays2d<axom::OMP_EXEC, double>();
  check_find_rays2d<axom::OMP_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_points_3d_omp)
{
  check_find_points3d<axom::OMP_EXEC, double>();
  check_find_points3d<axom::OMP_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_points_2d_omp)
{
  check_find_points2d<axom::OMP_EXEC, double>();
  check_find_points2d<axom::OMP_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, single_box2d_omp)
{
  check_single_box2d<axom::OMP_EXEC, double>();
  check_single_box2d<axom::OMP_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, single_box3d_omp) { check_single_box3d<axom::OMP_EXEC, double>(); }

//------------------------------------------------------------------------------
TEST(spin_bvh, single_bbox_omp)
{
  check_0_or_1_bbox_2d<axom::OMP_EXEC, double>();
  check_0_or_1_bbox_2d<axom::OMP_EXEC, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, reduce_leaves_point_counts_omp)
{
  check_reduce_leaves_point_counts_2d<axom::OMP_EXEC, double>();
  check_reduce_leaves_point_counts_2d<axom::OMP_EXEC, float>();
}

#endif

//------------------------------------------------------------------------------
#if defined(AXOM_USE_GPU) && defined(AXOM_USE_RAJA) && defined(AXOM_USE_UMPIRE)

TEST(spin_bvh, build2D_device)
{
  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  check_build_bvh<2, exec, double>();
  check_build_bvh<2, exec, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, construct2D_device)
{
  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  check_construct_bvh<2, exec, double>();
  check_construct_bvh<2, exec, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, build3D_device)
{
  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  check_build_bvh<3, exec, double>();
  check_build_bvh<3, exec, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, construct3D_device)
{
  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  check_construct_bvh<3, exec, double>();
  check_construct_bvh<3, exec, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_bounding_boxes_3d_device)
{
  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  check_find_bounding_boxes3d<exec, double>();
  check_find_bounding_boxes3d<exec, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_bounding_boxes_2d_device)
{
  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  check_find_bounding_boxes2d<exec, double>();
  check_find_bounding_boxes2d<exec, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_rays_3d_device)
{
  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  check_find_rays3d<exec, double>();
  check_find_rays3d<exec, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_rays_2d_device)
{
  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  check_find_rays2d<exec, double>();
  check_find_rays2d<exec, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_points_3d_device)
{
  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  check_find_points3d<exec, double>();
  check_find_points3d<exec, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, find_points_2d_device)
{
  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  check_find_points2d<exec, double>();
  check_find_points2d<exec, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, single_box2d_device)
{
  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  check_single_box2d<exec, double>();
  check_single_box2d<exec, float>();
}

//------------------------------------------------------------------------------
TEST(spin_bvh, single_box3d_device)
{
  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  check_single_box3d<exec, double>();
  check_single_box3d<exec, float>();
}

//------------------------------------------------------------------------------
AXOM_CUDA_TEST(spin_bvh, use_pool_allocator)
{
  // Create a pool allocator on the device
  constexpr size_t POOL_SIZE = (1024 * 1024 * 1024) + 1;
  umpire::ResourceManager& rm = umpire::ResourceManager::getInstance();
  umpire::Allocator allocator = rm.getAllocator(umpire::resource::Unified);

  umpire::Allocator pool_allocator =
    rm.makeAllocator<umpire::strategy::QuickPool>("DEVICE_POOL", allocator, POOL_SIZE);

  const int allocID = pool_allocator.getId();

  // aliases & constants
  constexpr int NDIMS = 3;

  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  constexpr int NUM_BOXES = 1;

  using FloatType = double;
  using BoxType = typename primal::BoundingBox<FloatType, NDIMS>;
  using PointType = typename primal::Point<FloatType, NDIMS>;

  // single bounding box in [0,1] x [0,1] x [0,1]
  BoxType* boxes = axom::allocate<BoxType>(1, allocID);
  axom::for_all<exec>(0, 1, [=] AXOM_HOST_DEVICE(axom::IndexType idx) {
    boxes[idx] = BoxType {PointType(0.), PointType(1.)};
  });

  // construct a BVH with a single box
  spin::BVH<NDIMS, exec, FloatType> bvh;

  bvh.setScaleFactor(1.0);  // i.e., no scaling
  bvh.setAllocatorID(allocID);
  bvh.initialize(boxes, NUM_BOXES);
  EXPECT_EQ(bvh.getAllocatorID(), allocID);

  // run the find algorithm w/ the centroid of the bounding box as input.
  // Should return one and only one candidate that corresponds to the
  // single bounding box.
  PointType* centroid = axom::allocate<PointType>(NUM_BOXES, allocID);
  axom::for_all<exec>(0, 1, [=] AXOM_HOST_DEVICE(axom::IndexType idx) {
    centroid[idx] = PointType {0.5, 0.5, 0.5};
  });

  axom::Array<IndexType> offsets(NUM_BOXES, NUM_BOXES, allocID);
  axom::Array<IndexType> counts(NUM_BOXES, NUM_BOXES, allocID);
  axom::Array<IndexType> candidates;
  bvh.findPoints(offsets, counts, candidates, NUM_BOXES, centroid);
  EXPECT_TRUE(candidates.size() > 0);

  // Ensure the BVH uses interally the supplied pool allocator
  EXPECT_EQ(candidates.getAllocatorID(), allocID);

  axom::deallocate(centroid);
  axom::deallocate(boxes);
}

//---------------------------------------------------------------------------
TEST(spin_bvh, single_bbox_device)
{
  constexpr int BLOCK_SIZE = 256;

  #if defined(__CUDACC__)
  using exec = axom::CUDA_EXEC<BLOCK_SIZE>;
  #elif defined(__HIPCC__)
  using exec = axom::HIP_EXEC<BLOCK_SIZE>;
  #else
  using exec = axom::SEQ_EXEC;
  #endif

  check_0_or_1_bbox_2d<exec, double>();
  check_0_or_1_bbox_2d<exec, float>();
}

#endif /* AXOM_USE_GPU && AXOM_USE_RAJA && AXOM_USE_UMPIRE */

//------------------------------------------------------------------------------
int main(int argc, char* argv[])
{
  int result = 0;

  ::testing::InitGoogleTest(&argc, argv);
  axom::slic::SimpleLogger logger;

  result = RUN_ALL_TESTS();

  return result;
}
