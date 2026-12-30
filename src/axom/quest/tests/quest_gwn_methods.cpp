// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/config.hpp"
#include "axom/core.hpp"
#include "axom/mint.hpp"
#include "axom/slic.hpp"

#include "axom/quest/LinearizeCurves.hpp"
#include "axom/quest/GWNMethods.hpp"
#include "axom/quest/FastApproximateGWN.hpp"
#include "axom/quest/io/MFEMReader.hpp"
#include "axom/quest/util/mesh_helpers.hpp"

#include "gtest/gtest.h"

#include "mfem.hpp"

#include <vector>
#include <math.h>

// For use in the 3D test cases
#ifdef AXOM_USE_OPENCASCADE
  #include "axom/quest/io/STEPReader.hpp"
#endif

//------------------------------------------------------------------------------
std::string pjoin(const std::string& str) { return str; }

std::string pjoin(const char* str) { return std::string(str); }

template <typename... Args>
std::string pjoin(const std::string& str, Args... args)
{
  return axom::utilities::filesystem::joinPath(str, pjoin(args...));
}

template <typename... Args>
std::string pjoin(const char* str, Args... args)
{
  return axom::utilities::filesystem::joinPath(std::string(str), pjoin(args...));
}
//------------------------------------------------------------------------------

//------------------------------------------------------------------------------
TEST(quest_gwn_methods, gwn_moment_data_segment)
{
  using Point2D = axom::primal::Point<double, 2>;
  using Segment2D = axom::primal::Segment<double, 2>;
  using Moments = axom::quest::GWNMomentData<double, 2, 2>;

  constexpr double EPS = 1e-14;

  // Combine two segments into a cluster and verify raw moments, centroid, and
  // expansion coefficients. Values are chosen to make exact expectations.
  const Segment2D first_segment(Point2D {0.0, 0.0}, Point2D {1.0, 0.0});
  Moments s1(first_segment);
  Moments s2(Point2D {0.0, 1.0}, Point2D {0.0, 2.0});
  Moments cluster = s1 + s2;

  // The leading moment is the segment's right/outward normal.
  EXPECT_NEAR(s1.rm[0], first_segment.normal()[0], EPS);
  EXPECT_NEAR(s1.rm[1], first_segment.normal()[1], EPS);

  EXPECT_NEAR(cluster.a, 2.0, EPS);
  EXPECT_NEAR(cluster.ap[0], 0.5, EPS);
  EXPECT_NEAR(cluster.ap[1], 1.5, EPS);

  const auto center = cluster.getCenter();
  EXPECT_NEAR(center[0], 0.25, EPS);
  EXPECT_NEAR(center[1], 0.75, EPS);

  // Raw moments (rm)
  EXPECT_NEAR(cluster.rm[0], 1.0, EPS);   // normal_x
  EXPECT_NEAR(cluster.rm[1], -1.0, EPS);  // normal_y
  EXPECT_NEAR(cluster.rm[2], 0.0, EPS);   // 0.5*normal_x*(x0+x1)
  EXPECT_NEAR(cluster.rm[3], -0.5, EPS);  // 0.5*(x0^2-x1^2)
  EXPECT_NEAR(cluster.rm[4], 1.5, EPS);   // 0.5*(y1^2-y0^2)
  EXPECT_NEAR(cluster.rm[5], 0.0, EPS);   // 0.5*normal_y*(y0+y1)
  EXPECT_NEAR(cluster.rm[6], 0.0, EPS);
  EXPECT_NEAR(cluster.rm[7], 0.0, EPS);
  EXPECT_NEAR(cluster.rm[8], 0.0, EPS);
  EXPECT_NEAR(cluster.rm[9], 7.0 / 3.0, EPS);
  EXPECT_NEAR(cluster.rm[10], -1.0 / 3.0, EPS);
  EXPECT_NEAR(cluster.rm[11], 0.0, EPS);
  EXPECT_NEAR(cluster.rm[12], 0.0, EPS);
  EXPECT_NEAR(cluster.rm[13], 0.0, EPS);

  // Expansion coefficients (ec)
  EXPECT_NEAR(cluster.ec[0], 1.0, EPS);
  EXPECT_NEAR(cluster.ec[1], -1.0, EPS);
  EXPECT_NEAR(cluster.ec[2], -0.25, EPS);
  EXPECT_NEAR(cluster.ec[3], -0.25, EPS);
  EXPECT_NEAR(cluster.ec[4], 0.75, EPS);
  EXPECT_NEAR(cluster.ec[5], 0.75, EPS);
  EXPECT_NEAR(cluster.ec[6], 1.0 / 32.0, EPS);
  EXPECT_NEAR(cluster.ec[7], 3.0 / 32.0, EPS);
  EXPECT_NEAR(cluster.ec[8], -3.0 / 32.0, EPS);
  EXPECT_NEAR(cluster.ec[9], 121.0 / 96.0, EPS);
  EXPECT_NEAR(cluster.ec[10], -25.0 / 96.0, EPS);
  EXPECT_NEAR(cluster.ec[11], 3.0 / 32.0, EPS);
  EXPECT_NEAR(cluster.ec[12], -27.0 / 32.0, EPS);
  EXPECT_NEAR(cluster.ec[13], -9.0 / 32.0, EPS);

  // Verify that cluster raw moments are sum of segment moments
  for(int i = 0; i < cluster.rm.size(); ++i)
  {
    EXPECT_NEAR(s1.rm[i] + s2.rm[i], cluster.rm[i], EPS);
  }
}

//------------------------------------------------------------------------------
TEST(quest_gwn_methods, gwn_moment_data_triangle)
{
  using Point3D = axom::primal::Point<double, 3>;
  using Tri3D = axom::primal::Triangle<double, 3>;
  using Moments = axom::quest::GWNMomentData<double, 3, 2>;

  constexpr double EPS = 1e-14;

  // Right triangle in the XY plane.
  const Tri3D tri(Point3D {0.0, 0.0, 0.0}, Point3D {1.0, 0.0, 0.0}, Point3D {0.0, 1.0, 0.0});
  const Moments m(tri);

  // Area and centroid accumulation.
  EXPECT_NEAR(m.a, 0.5, EPS);
  EXPECT_NEAR(m.ap[0], 1.0 / 6.0, EPS);
  EXPECT_NEAR(m.ap[1], 1.0 / 6.0, EPS);
  EXPECT_NEAR(m.ap[2], 0.0, EPS);

  const auto center = m.getCenter();
  EXPECT_NEAR(center[0], 1.0 / 3.0, EPS);
  EXPECT_NEAR(center[1], 1.0 / 3.0, EPS);
  EXPECT_NEAR(center[2], 0.0, EPS);

  // Selected raw moments (rm): normal-only and a few higher-order entries.
  EXPECT_NEAR(m.rm[0], 0.0, EPS);
  EXPECT_NEAR(m.rm[1], 0.0, EPS);
  EXPECT_NEAR(m.rm[2], 0.5, EPS);
  EXPECT_NEAR(m.rm[5], 1.0 / 6.0, EPS);
  EXPECT_NEAR(m.rm[8], 1.0 / 6.0, EPS);
  EXPECT_NEAR(m.rm[14], 1.0 / 12.0, EPS);
  EXPECT_NEAR(m.rm[17], 1.0 / 24.0, EPS);
  EXPECT_NEAR(m.rm[23], 1.0 / 24.0, EPS);
  EXPECT_NEAR(m.rm[26], 1.0 / 12.0, EPS);

  // Selected expansion coefficients (ec): first-order terms cancel at centroid.
  EXPECT_NEAR(m.ec[0], 0.0, EPS);
  EXPECT_NEAR(m.ec[1], 0.0, EPS);
  EXPECT_NEAR(m.ec[2], 0.5, EPS);
  EXPECT_NEAR(m.ec[5], 0.0, EPS);
  EXPECT_NEAR(m.ec[8], 0.0, EPS);
  EXPECT_NEAR(m.ec[14], 1.0 / 72.0, EPS);
  EXPECT_NEAR(m.ec[17], -1.0 / 144.0, EPS);
  EXPECT_NEAR(m.ec[23], -1.0 / 144.0, EPS);
  EXPECT_NEAR(m.ec[26], 1.0 / 72.0, EPS);
}

//------------------------------------------------------------------------------
TEST(quest_gwn_methods, fast_gwn_query_clear)
{
  using Point2D = axom::primal::Point<double, 2>;
  using Segment2D = axom::primal::Segment<double, 2>;
  using FastQuery = axom::quest::detail::FastGWNQuery<axom::SEQ_EXEC, 2>;

  axom::Array<Segment2D> first_segments;
  first_segments.emplace_back(Point2D {0.0, 0.0}, Point2D {1.0, 0.0});
  first_segments.emplace_back(Point2D {1.0, 0.0}, Point2D {1.0, 1.0});
  first_segments.emplace_back(Point2D {1.0, 1.0}, Point2D {0.0, 1.0});
  first_segments.emplace_back(Point2D {0.0, 1.0}, Point2D {0.0, 0.0});

  axom::Array<Segment2D> second_segments;
  second_segments.emplace_back(Point2D {0.0, 0.0}, Point2D {0.0, 1.0});

  FastQuery fast_query;
  const auto& first_segments_const = first_segments;
  fast_query.initialize(first_segments_const.view());
  EXPECT_TRUE(fast_query.isInitialized());

  fast_query.setBucketSize(2);
  fast_query.setBVHOrdering(axom::spin::SpaceFillingCurve::Hilbert);
  fast_query.setBucketGrouping(axom::spin::BucketedBVHGrouping::Sequential);
  fast_query.initialize(first_segments_const.view());
  EXPECT_TRUE(fast_query.isInitialized());

  fast_query.setBucketSize(1);
  const auto& second_segments_const = second_segments;
  fast_query.initialize(second_segments_const.view());
  EXPECT_TRUE(fast_query.isInitialized());

  fast_query.clear();
  EXPECT_FALSE(fast_query.isInitialized());
}

//------------------------------------------------------------------------------
TEST(quest_gwn_methods, degree_zero_patches)
{
  using Patch = axom::primal::NURBSPatch<double, 3>;
  using Point = Patch::PointType;
  const Point points[] = {Point {0., 0., 0.},
                          Point {0., 1., 0.},
                          Point {1., 0., 0.},
                          Point {1., 1., 0.}};
  Patch segments(points, 2, 2, 0, 1);
  segments.addTrimmingCurve(
    Patch::TrimmingCurveType::make_circular_arc_nurbs(0., 2. * M_PI, 0.5, 0.5, 0.25));
  Patch square(points, 2, 2, 1, 1);
  square.makeTriviallyTrimmed();

  // Sample one unit above each corner of the unit square.
  mfem::DataCollection dc("degree_zero_patches");
  axom::quest::generate_gwn_query_mesh(dc, square.boundingBox(), {0., 0.}, {1., 1.}, {1, 1}, 1);
  const auto& winding = *dc.GetField("winding");
  ASSERT_EQ(4, winding.Size());
  for(bool direct : {false, true})
  {
    SCOPED_TRACE(direct);
    axom::quest::NURBSPatchGWNQuery<axom::SEQ_EXEC> query;
    const axom::Array<Patch> regular {square};
    const axom::Array<Patch> mixed {segments, square, Patch {}};
    const axom::Array<Patch> degenerate {segments, Patch {}};
    query.preprocess(regular, direct);
    query.query(dc, axom::primal::WindingTolerances {}, 1.);
    const mfem::Vector reference(winding);

    // Adding the segments and an empty patch must leave both direct and approximate results unchanged.
    query.preprocess(mixed, direct);
    query.query(dc, axom::primal::WindingTolerances {}, 1.);
    for(int i = 0; i < winding.Size(); ++i)
    {
      EXPECT_DOUBLE_EQ(reference[i], winding[i]);
      if(direct)
      {
        // The square covers one quarter of a cube face seen from the center.
        EXPECT_NEAR(-1. / 24., winding[i], 1e-8);
      }
    }

    // Filtering all patches must also clear the previous winding field.
    query.preprocess(degenerate, direct);
    query.query(dc, axom::primal::WindingTolerances {}, 1.);
    for(int i = 0; i < winding.Size(); ++i)
    {
      EXPECT_EQ(0., winding[i]);
    }
  }
}

//------------------------------------------------------------------------------
TEST(quest_gwn_methods, gwn_moment_data_dipole_2d)
{
  using Point2D = axom::primal::Point<double, 2>;
  using Vector2D = axom::primal::Vector<double, 2>;
  using Dipole2D = axom::primal::Dipole<double, 2>;
  using Moments = axom::quest::GWNMomentData<double, 2, 2>;

  const Dipole2D dipole(Point2D {1.0, -2.0}, Vector2D {3.0, 4.0}, 5.0);
  const Moments moments(dipole);
  const Point2D query {4.0, 1.0};
  const axom::primal::WindingTolerances tolerances;

  // For a single dipole, the zeroth order GWN "approximation" is itself
  EXPECT_EQ(moments.getCenter(), dipole.getSource());
  EXPECT_NEAR(moments.approx_winding_number(query),
              axom::primal::winding_number(query, dipole, tolerances),
              1.e-14);
}

//------------------------------------------------------------------------------
TEST(quest_gwn_methods, gwn_moment_data_dipole_3d)
{
  using Point3D = axom::primal::Point<double, 3>;
  using Vector3D = axom::primal::Vector<double, 3>;
  using Dipole3D = axom::primal::Dipole<double, 3>;
  using Moments = axom::quest::GWNMomentData<double, 3, 2>;

  const Dipole3D dipole(Point3D {1.0, -2.0, 3.0}, Vector3D {2.0, -1.0, 2.0}, 4.0);
  const Moments moments(dipole);
  const Point3D query {5.0, 1.0, -1.0};
  const axom::primal::WindingTolerances tolerances;

  // For a single dipole, the zeroth order GWN "approximation" is itself
  EXPECT_EQ(moments.getCenter(), dipole.getSource());
  EXPECT_NEAR(moments.approx_winding_number(query),
              axom::primal::winding_number(query, dipole, tolerances),
              1.e-14);
}

//------------------------------------------------------------------------------
template <typename ExecSpace>
void check_dipole_gwn_query_2d_square(
  axom::IndexType bucket_size = 1,
  axom::spin::SpaceFillingCurve ordering = axom::spin::SpaceFillingCurve::Morton,
  axom::spin::BucketedBVHGrouping grouping = axom::spin::BucketedBVHGrouping::SharedPrefix)
{
  using Point2D = axom::primal::Point<double, 2>;
  using Vector2D = axom::primal::Vector<double, 2>;
  using Dipole2D = axom::primal::Dipole<double, 2>;

  constexpr int cells_per_side = 8;
  constexpr double cell_length = 1.0 / cells_per_side;

  // Treating each edge of the unit square as tiled by a 1D cartesian grid,
  //  we approximate each cell by a dipole of fixed length.
  axom::Array<Dipole2D> dipoles;
  for(int i = 0; i < cells_per_side; ++i)
  {
    const double coordinate = (i + 0.5) * cell_length;
    dipoles.emplace_back(Point2D {0.0, coordinate}, Vector2D {-1.0, 0.0}, cell_length);
    dipoles.emplace_back(Point2D {1.0, coordinate}, Vector2D {1.0, 0.0}, cell_length);
    dipoles.emplace_back(Point2D {coordinate, 0.0}, Vector2D {0.0, -1.0}, cell_length);
    dipoles.emplace_back(Point2D {coordinate, 1.0}, Vector2D {0.0, 1.0}, cell_length);
  }

  // Generate a grid of sample points
  axom::primal::BoundingBox<double, 2> shape_bbox(Point2D {0.0, 0.0}, Point2D {1.0, 1.0});
  mfem::DataCollection dc("dipole_gwn_2d");
  axom::quest::generate_gwn_query_mesh(dc,
                                       shape_bbox,
                                       std::vector<double> {-0.5, -0.5},  // bbox min
                                       std::vector<double> {1.5, 1.5},    // bbox max
                                       std::vector<int> {4, 4},
                                       1);

  // Construct the GWN query
  axom::quest::DipoleGWNQuery<ExecSpace, 2> query;
  query.setBucketSize(bucket_size);
  query.setBVHOrdering(ordering);
  query.setBucketGrouping(grouping);
  query.preprocess(dipoles);
  query.query(dc, axom::primal::WindingTolerances {});

  // Iterate over the query points. A dipole collection doesn't define a precise near-field geometry,
  //  but the 0.5 isosurface is well-defined and gives a good proxy for containment
  const auto* mesh = dc.GetMesh();
  const auto num_query_points = mesh->GetNodalFESpace()->GetNDofs();
  const auto& winding = *dc.GetField("winding");
  for(int i = 0; i < num_query_points; ++i)
  {
    Point2D point;
    mesh->GetNode(i, point.data());

    // Skip any point on the square boundary, as we don't expect a good containment decision there
    if(point[0] == 0.0 || point[0] == 1.0 || point[1] == 0.0 || point[1] == 1.0)
    {
      continue;
    }

    const bool inside = point[0] > 0.0 && point[0] < 1.0 && point[1] > 0.0 && point[1] < 1.0;
    if(inside)
    {
      EXPECT_GT(winding[i], 0.5) << "at " << point;
    }
    else
    {
      EXPECT_LT(winding[i], 0.5) << "at " << point;
    }
  }
}

//------------------------------------------------------------------------------
template <typename ExecSpace>
void check_dipole_gwn_query_3d_cube(axom::IndexType bucket_size = 1)
{
  using Point3D = axom::primal::Point<double, 3>;
  using Vector3D = axom::primal::Vector<double, 3>;
  using Dipole3D = axom::primal::Dipole<double, 3>;

  constexpr int cells_per_side = 6;
  constexpr double cell_width = 1.0 / cells_per_side;
  constexpr double cell_area = cell_width * cell_width;

  // Treating each edge of the unit cube as tiled by a 2D cartesian grid,
  //  we approximate each cell by a dipole of fixed area.
  axom::Array<Dipole3D> dipoles;
  for(int i = 0; i < cells_per_side; ++i)
  {
    for(int j = 0; j < cells_per_side; ++j)
    {
      // Define the center of a reference cell
      const double i_ref = (i + 0.5) * cell_width;
      const double j_ref = (j + 0.5) * cell_width;

      // Map the reference coordinate to the corresponding cell of each face,
      //  using the corresponding outward normal to orient the dipole
      dipoles.emplace_back(Point3D {0.0, i_ref, j_ref}, Vector3D {-1.0, 0.0, 0.0}, cell_area);
      dipoles.emplace_back(Point3D {1.0, i_ref, j_ref}, Vector3D {1.0, 0.0, 0.0}, cell_area);
      dipoles.emplace_back(Point3D {i_ref, 0.0, j_ref}, Vector3D {0.0, -1.0, 0.0}, cell_area);
      dipoles.emplace_back(Point3D {i_ref, 1.0, j_ref}, Vector3D {0.0, 1.0, 0.0}, cell_area);
      dipoles.emplace_back(Point3D {i_ref, j_ref, 0.0}, Vector3D {0.0, 0.0, -1.0}, cell_area);
      dipoles.emplace_back(Point3D {i_ref, j_ref, 1.0}, Vector3D {0.0, 0.0, 1.0}, cell_area);
    }
  }

  // Generate a grid of sample points
  axom::primal::BoundingBox<double, 3> shape_bbox(Point3D {0.0, 0.0, 0.0}, Point3D {1.0, 1.0, 1.0});
  mfem::DataCollection dc("dipole_gwn_3d");
  axom::quest::generate_gwn_query_mesh(dc,
                                       shape_bbox,
                                       std::vector<double> {-0.5, -0.5, -0.5},  // bbox min
                                       std::vector<double> {1.5, 1.5, 1.5},     // bbox max
                                       std::vector<int> {4, 4, 4},
                                       1);

  // Construct the GWN query
  axom::quest::DipoleGWNQuery<ExecSpace, 3> query;
  query.setBucketSize(bucket_size);
  query.preprocess(dipoles);
  query.query(dc, axom::primal::WindingTolerances {});

  // Iterate over the query points. A dipole collection doesn't define a precise near-field geometry,
  //  but the 0.5 isosurface is well-defined and gives a good proxy for containment
  const auto* mesh = dc.GetMesh();
  const auto num_query_points = mesh->GetNodalFESpace()->GetNDofs();
  const auto& winding = *dc.GetField("winding");
  for(int i = 0; i < num_query_points; ++i)
  {
    Point3D point;
    mesh->GetNode(i, point.data());

    // Skip any point on the cube boundary, as we don't expect a good containment decision there
    if(point[0] == 0.0 || point[0] == 1.0 || point[1] == 0.0 || point[1] == 1.0 ||
       point[2] == 0.0 || point[2] == 1.0)
    {
      continue;
    }

    const bool inside = point[0] > 0.0 && point[0] < 1.0 && point[1] > 0.0 && point[1] < 1.0 &&
      point[2] > 0.0 && point[2] < 1.0;
    if(inside)
    {
      EXPECT_GT(winding[i], 0.5) << "at " << point;
    }
    else
    {
      EXPECT_LT(winding[i], 0.5) << "at " << point;
    }
  }
}

//------------------------------------------------------------------------------
template <typename ExecSpace>
void check_mfem_mesh_evaluation()
{
  using NURBSCurve2D = axom::primal::NURBSCurve<double, 2>;
  const std::string fileName = pjoin(AXOM_DATA_DIR, "contours", "svg", "mfem_logo_simp.mesh");

  // Read the curves from the MFEM mesh
  axom::quest::MFEMReader mfem_reader;
  mfem_reader.setFileName(fileName);

  axom::Array<NURBSCurve2D> curves;
  const int ret = mfem_reader.read(curves);
  if(ret != 0)
  {
    SLIC_ERROR(axom::fmt::format("Failed to read mesh file '{}'", fileName));
  }

  // Get a linearization of the shape
  axom::mint::UnstructuredMesh<axom::mint::SINGLE_SHAPE> poly_mesh(2, axom::mint::SEGMENT);
  axom::quest::LinearizeCurves lc;
  lc.getLinearMeshUniform(curves.view(), &poly_mesh, 10);

  // Get bounding box of the shape
  // Extract the curves and compute their bounding boxes along the way
  axom::primal::BoundingBox<double, 2> shape_bbox;
  for(const auto& cur : curves)
  {
    shape_bbox.addBox(cur.boundingBox());
  }

  const std::vector<int> resolution {10, 10};
  const int query_order = 1;

  // Generate query grids and fields
  constexpr int num_queries = 6;
  axom::Array<mfem::DataCollection> dc(0, num_queries);
  for(int i = 0; i < num_queries; ++i)
  {
    dc.emplace_back(axom::fmt::format("gwn_method_{}", i));
    axom::quest::generate_gwn_query_mesh(dc[i],
                                         shape_bbox,
                                         std::vector<double> {},
                                         std::vector<double> {},
                                         resolution,
                                         query_order);
  }

  // Create tolerance object
  axom::primal::WindingTolerances tol;
  constexpr bool useDirectEvaluation = true;
  constexpr bool useMemoization = true;

  //// Run six different kinds of GWN query ////
  // We expect all three fields to return the same values in this case because
  //  of the specific arrangement of query points and linearization.
  // In general, discretizing the shape can result in different GWN values
  //  for query points near to individual curves.

  SLIC_INFO("Testing Curve Evaluation");
  axom::quest::NURBSCurveGWNQuery<ExecSpace> gwn_curves {};
  EXPECT_FALSE(gwn_curves.is_memoized());
  gwn_curves.preprocess(curves, useDirectEvaluation, !useMemoization);
  EXPECT_FALSE(gwn_curves.is_memoized());
  gwn_curves.query(dc[0], tol);

  axom::quest::NURBSCurveGWNQuery<ExecSpace> gwn_curves_memoized {};
  EXPECT_FALSE(gwn_curves_memoized.is_memoized());
  gwn_curves_memoized.preprocess(curves, useDirectEvaluation, useMemoization);
  EXPECT_TRUE(gwn_curves_memoized.is_memoized());
  gwn_curves_memoized.query(dc[1], tol);

  axom::quest::NURBSCurveGWNQuery<ExecSpace, 0> gwn_curves_fast {};
  gwn_curves_fast.preprocess(curves, !useDirectEvaluation, !useMemoization);
  gwn_curves_fast.query(dc[2], tol);

  axom::quest::NURBSCurveGWNQuery<ExecSpace, 0> gwn_curves_fast_memoized {};
  gwn_curves_fast_memoized.preprocess(curves, !useDirectEvaluation, useMemoization);
  gwn_curves_fast_memoized.query(dc[3], tol);

  SLIC_INFO("Testing Linearization Evaluation");
  axom::quest::PolylineGWNQuery<ExecSpace> gwn_polyline {};
  gwn_polyline.preprocess(&poly_mesh, useDirectEvaluation);
  gwn_polyline.query(dc[4], tol);

  axom::quest::PolylineGWNQuery<ExecSpace, 0> gwn_polyline_fast {};
  gwn_polyline_fast.preprocess(&poly_mesh, !useDirectEvaluation);
  gwn_polyline_fast.query(dc[5], tol);

  // Compare the in-out values between all fields
  const auto* query_mesh = dc[0].GetMesh();
  const auto num_query_points = query_mesh->GetNodalFESpace()->GetNDofs();

  auto& inout_direct = *dc[0].GetField("inout");
  for(int N = 1; N < num_queries; ++N)
  {
    auto& inout_other = *dc[N].GetField("inout");

    for(int i = 0; i < num_query_points; ++i)
    {
      EXPECT_EQ(inout_direct[i], inout_other[i]);
    }
  }
}

#ifdef AXOM_USE_OPENCASCADE
//------------------------------------------------------------------------------
template <typename ExecSpace>
void check_step_file_evaluation()
{
  const std::string fileName = pjoin(AXOM_DATA_DIR, "quest", "step", "nut.step");

  // Read the step file
  axom::quest::STEPReader step_reader;
  step_reader.setFileName(fileName);

  constexpr bool validate = false;
  ASSERT_EQ(step_reader.read(validate), 0) << fileName;
  ASSERT_GT(step_reader.numPatches(), 0);
  ASSERT_EQ(step_reader.getNonemptyPatchIndices().size(), step_reader.numPatches()) << fileName;

  // Get patches from the shape
  const auto& patches = step_reader.getPatchArray();

  // Get a triangulation of the shape
  axom::mint::UnstructuredMesh<axom::mint::SINGLE_SHAPE> tri_mesh(3, axom::mint::TRIANGLE);
  ASSERT_EQ(step_reader.getTriangleMesh(&tri_mesh, 0.01, 0.5), 0);

  // Get bounding box of the shape
  axom::primal::BoundingBox<double, 3> shape_bbox = step_reader.getBRepBoundingBox();
  const std::vector<int> resolution {5, 5, 5};
  const int query_order = 1;

  // Generate three query grids and fields
  constexpr int num_queries = 4;
  axom::Array<mfem::DataCollection> dc(0, num_queries);
  for(int i = 0; i < num_queries; ++i)
  {
    dc.emplace_back(axom::fmt::format("gwn_method_{}", i));
    axom::quest::generate_gwn_query_mesh(dc[i],
                                         shape_bbox,
                                         std::vector<double> {},
                                         std::vector<double> {},
                                         resolution,
                                         query_order);
  }

  // Create tolerance object
  axom::primal::WindingTolerances tol;
  constexpr bool useDirectEvaluation = true;
  constexpr bool useMemoization = true;

  //// Run four different kinds of GWN query ////
  // We expect all three fields to return the same values in this case because
  //  of the specific arrangement of query points and triangulation.
  // In general, triangulating the shape can result in different GWN values
  //  for query points near to individual surfaces.

  // Direct patch evaluation is prohibitively slow without memoization.
  //  Keep interface only for symmetry with NURBSCurve methods

  SLIC_INFO("Testing Patch Evaluation");
  //axom::quest::NURBSPatchGWNQuery<ExecSpace> gwn_patches {};
  //gwn_patches.preprocess(patches, useDirectEvaluation, !useMemoization);
  //gwn_patches.query(dc[0], tol);

  axom::quest::NURBSPatchGWNQuery<ExecSpace> gwn_patches_memoized {};
  gwn_patches_memoized.preprocess(patches, useDirectEvaluation, useMemoization);
  gwn_patches_memoized.query(dc[0], tol);

  //axom::quest::NURBSPatchGWNQuery<ExecSpace, 0> gwn_patches_fast {};
  //gwn_patches_fast.preprocess(patches, !useDirectEvaluation, !useMemoization);
  //gwn_patches_fast.query(dc[2], tol);

  axom::quest::NURBSPatchGWNQuery<ExecSpace, 0> gwn_patches_fast_memoized {};
  gwn_patches_fast_memoized.preprocess(patches, !useDirectEvaluation, useMemoization);
  gwn_patches_fast_memoized.query(dc[1], tol);

  SLIC_INFO("Testing Triangulation Evaluation");
  axom::quest::TriangleGWNQuery<ExecSpace> gwn_triangles {};
  gwn_triangles.preprocess(&tri_mesh, useDirectEvaluation);
  gwn_triangles.query(dc[2], tol);

  axom::quest::TriangleGWNQuery<ExecSpace, 0> gwn_triangles_fast {};
  gwn_triangles_fast.preprocess(&tri_mesh, !useDirectEvaluation);
  gwn_triangles_fast.query(dc[3], tol);

  // Compare the in-out values between all fields
  const auto* query_mesh = dc[0].GetMesh();
  const auto num_query_points = query_mesh->GetNodalFESpace()->GetNDofs();

  auto& inout_direct = *dc[0].GetField("inout");
  for(int N = 1; N < num_queries; ++N)
  {
    auto& inout_other = *dc[N].GetField("inout");

    for(int i = 0; i < num_query_points; ++i)
    {
      EXPECT_EQ(inout_direct[i], inout_other[i]);
    }
  }
}
#endif

//------------------------------------------------------------------------------
TEST(quest_gwn_methods, mfem_mesh_evaluation) { check_mfem_mesh_evaluation<axom::SEQ_EXEC>(); }

TEST(quest_gwn_methods, dipole_gwn_query_2d_square)
{
  check_dipole_gwn_query_2d_square<axom::SEQ_EXEC>();
}

TEST(quest_gwn_methods, dipole_gwn_query_2d_bucketed_bvh)
{
  check_dipole_gwn_query_2d_square<axom::SEQ_EXEC>(7);
  check_dipole_gwn_query_2d_square<axom::SEQ_EXEC>(7,
                                                   axom::spin::SpaceFillingCurve::Hilbert,
                                                   axom::spin::BucketedBVHGrouping::Sequential);
}

TEST(quest_gwn_methods, gwn_bvh_option_setters)
{
  axom::quest::NURBSCurveGWNQuery<axom::SEQ_EXEC> curves;
  axom::quest::PolylineGWNQuery<axom::SEQ_EXEC> polyline;
  axom::quest::NURBSPatchGWNQuery<axom::SEQ_EXEC> patches;
  axom::quest::TriangleGWNQuery<axom::SEQ_EXEC> triangles;

  curves.setBucketSize(7);
  curves.setBVHOrdering(axom::spin::SpaceFillingCurve::Hilbert);
  curves.setBucketGrouping(axom::spin::BucketedBVHGrouping::Sequential);
  polyline.setBucketSize(7);
  polyline.setBVHOrdering(axom::spin::SpaceFillingCurve::Hilbert);
  polyline.setBucketGrouping(axom::spin::BucketedBVHGrouping::Sequential);
  patches.setBucketSize(7);
  patches.setBVHOrdering(axom::spin::SpaceFillingCurve::Hilbert);
  patches.setBucketGrouping(axom::spin::BucketedBVHGrouping::Sequential);
  triangles.setBucketSize(7);
  triangles.setBVHOrdering(axom::spin::SpaceFillingCurve::Hilbert);
  triangles.setBucketGrouping(axom::spin::BucketedBVHGrouping::Sequential);
}

TEST(quest_gwn_methods, dipole_gwn_query_3d_cube)
{
  check_dipole_gwn_query_3d_cube<axom::SEQ_EXEC>();
}

TEST(quest_gwn_methods, dipole_gwn_query_3d_bucketed_bvh)
{
  check_dipole_gwn_query_3d_cube<axom::SEQ_EXEC>(17);
}

#if defined(AXOM_USE_OPENMP) && defined(AXOM_USE_RAJA)
TEST(quest_gwn_methods, mfem_mesh_evaluation_omp) { check_mfem_mesh_evaluation<axom::OMP_EXEC>(); }

TEST(quest_gwn_methods, dipole_gwn_query_2d_square_omp)
{
  check_dipole_gwn_query_2d_square<axom::OMP_EXEC>();
}

TEST(quest_gwn_methods, dipole_gwn_query_2d_bucketed_bvh_omp)
{
  check_dipole_gwn_query_2d_square<axom::OMP_EXEC>(7);
}

TEST(quest_gwn_methods, dipole_gwn_query_3d_cube_omp)
{
  check_dipole_gwn_query_3d_cube<axom::OMP_EXEC>();
}

TEST(quest_gwn_methods, dipole_gwn_query_3d_bucketed_bvh_omp)
{
  check_dipole_gwn_query_3d_cube<axom::OMP_EXEC>(17);
}
#endif

#ifdef AXOM_USE_OPENCASCADE
TEST(quest_gwn_methods, step_file_evaluation) { check_step_file_evaluation<axom::SEQ_EXEC>(); }
#endif

#if defined(AXOM_USE_OPENCASCADE) && defined(AXOM_USE_OPENMP) && defined(AXOM_USE_RAJA)
TEST(quest_gwn_methods, step_file_evaluation_omp) { check_step_file_evaluation<axom::OMP_EXEC>(); }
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
