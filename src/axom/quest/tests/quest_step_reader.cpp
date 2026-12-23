// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/config.hpp"

#include "axom/core.hpp"
#include "axom/mint.hpp"
#include "axom/primal.hpp"
#include "axom/quest.hpp"

#include "gtest/gtest.h"

#include <cmath>
#include <string>

namespace fs = axom::utilities::filesystem;
namespace mint = axom::mint;
namespace primal = axom::primal;
namespace quest = axom::quest;

// Enable code to apply test to larger files
//  and check orientation of trimming curves
//#define AXOM_TEST_EXPENSIVE_STEP
//#define AXOM_TEST_PATCH_ORIENTATION

//------------------------------------------------------------------------------
std::string pjoin(const std::string& str) { return str; }

std::string pjoin(const char* str) { return std::string(str); }

template <typename... Args>
std::string pjoin(const std::string& str, Args... args)
{
  return fs::joinPath(str, pjoin(args...));
}

template <typename... Args>
std::string pjoin(const char* str, Args... args)
{
  return fs::joinPath(std::string(str), pjoin(args...));
}

//------------------------------------------------------------------------------
// Use a pared-down version of the TriangleGWN3D method to directly evaluate
//  the winding number for a triangle mesh
struct MiniTriangleGWN3D
{
  using Point3D = primal::Point<double, 3>;
  using Triangle3D = primal::Triangle<double, 3>;
  using BBox3D = primal::BoundingBox<double, 3>;

  void preprocess(const mint::UnstructuredMesh<mint::SINGLE_SHAPE>& mesh)
  {
    const auto ntris = mesh.getNumberOfCells();
    m_triangles.resize(ntris);

    BBox3D shapeBBox;
    BBox3D* shapeBBoxPtr = &shapeBBox;
    mint::for_all_nodes<axom::SEQ_EXEC, mint::xargs::xyz>(
      &mesh,
      [=] AXOM_HOST_DEVICE(axom::IndexType AXOM_UNUSED_PARAM(nodeIdx), double x, double y, double z) {
        shapeBBoxPtr->addPoint(Point3D {x, y, z});
      });

    m_shapeCenter = shapeBBox.getCentroid();
    const auto longestDim = shapeBBox.getLongestDimension();
    m_scale = shapeBBox.getMax()[longestDim] - shapeBBox.getMin()[longestDim];

    const auto& ctr = m_shapeCenter;
    const auto scl = m_scale;
    auto trisView = m_triangles.view();
    mint::for_all_cells<axom::SEQ_EXEC, mint::xargs::coords>(
      &mesh,
      [=] AXOM_HOST_DEVICE(axom::IndexType cellIdx,
                           const axom::numerics::Matrix<double>& coords,
                           const axom::IndexType* AXOM_UNUSED_PARAM(nodeIds)) {
        // clang-format off
        trisView[cellIdx] = Triangle3D {Point3D {(coords(0, 0) - ctr[0]) / scl, (coords(1, 0) - ctr[1]) / scl, (coords(2, 0) - ctr[2]) / scl},
                                        Point3D {(coords(0, 1) - ctr[0]) / scl, (coords(1, 1) - ctr[1]) / scl, (coords(2, 1) - ctr[2]) / scl},
                                        Point3D {(coords(0, 2) - ctr[0]) / scl, (coords(1, 2) - ctr[1]) / scl, (coords(2, 2) - ctr[2]) / scl}};
        // clang-format on
      });
  }

  axom::Array<double> evaluate(const axom::Array<Point3D>& queryArr,
                               const double edge_tol,
                               const double EPS) const
  {
    axom::Array<double> gwnArr(queryArr.size());
    for(int qi = 0; qi < queryArr.size(); ++qi)
    {
      const Point3D qScaled((queryArr[qi].array() - m_shapeCenter.array()) / m_scale);

      double wn = 0.;
      for(const auto& tri : m_triangles)
      {
        wn += primal::winding_number(qScaled, tri, edge_tol, EPS);
      }

      gwnArr[qi] = wn;
    }

    return gwnArr;
  }

  Point3D m_shapeCenter;
  double m_scale {1.0};
  axom::Array<Triangle3D> m_triangles;
};

//------------------------------------------------------------------------------
void testSinglePatchOrientation(const axom::primal::NURBSPatch<double, 3>& patch, int idx)
{
  // This function evaluates the 2D GWN in the patch parameter space on a grid of points
  //  to verify that the value is near a nonnegative integer, i.e. the trimming curves
  //  form closed, CCW oriented loops

  constexpr int npts = 10;
  double u_pts[npts], v_pts[npts];
  axom::numerics::linspace(patch.getMinKnot_u() - 0.11, patch.getMaxKnot_u() + 0.102, u_pts, npts);
  axom::numerics::linspace(patch.getMinKnot_v() - 0.12, patch.getMaxKnot_v() + 0.101, v_pts, npts);

  axom::Array<axom::primal::Point<double, 2>> query_arr;
  for(auto u : u_pts)
  {
    for(auto v : v_pts)
    {
      query_arr.push_back(axom::primal::Point<double, 2> {u, v});
    }
  }

  auto gwn_arr = axom::primal::winding_number(query_arr, patch.getTrimmingCurves());

  constexpr double integer_eps = 1e-3;
  for(auto wn : gwn_arr)
  {
    EXPECT_NEAR(wn, std::round(wn), integer_eps)
      << axom::fmt::format("Patch {} has GWN not near integers\n", idx);
    EXPECT_GE(std::round(wn), 0) << axom::fmt::format("Patch {} has GWN not near integers\n", idx);
  }
}

//------------------------------------------------------------------------------
void runStepFileTest(const std::string& stepFile, double deflection = 0.1)
{
  const std::string fileName = pjoin(AXOM_DATA_DIR, "quest", "step", stepFile);
  SLIC_INFO(axom::fmt::format("Testing STEP file '{}'", fileName));

  quest::STEPReader stepReader;
  stepReader.setVerbosity(false);
  stepReader.setFileName(fileName);

  constexpr bool validate = false;
  ASSERT_EQ(stepReader.read(validate), 0) << fileName;
  ASSERT_GT(stepReader.numPatches(), 0) << fileName;
  ASSERT_EQ(stepReader.getNonemptyPatchIndices().size(), stepReader.numPatches()) << fileName;

  const auto& patches = stepReader.getPatchArray();
  const auto shapeBbox = stepReader.getBRepBoundingBox().scale(1.1);
  const auto bboxDiag = shapeBbox.range();

  axom::Array<primal::Point<double, 3>> query_arr;
  for(const double fx : {0.11, 0.251, 0.52, 0.731, 0.91})
  {
    for(const double fy : {0.09, 0.249, 0.51, 0.75, 0.81})
    {
      for(const double fz : {0.105, 0.25, 0.5, 0.751, 0.901})
      {
        query_arr.push_back(primal::Point<double, 3>({shapeBbox.getMin()[0] + fx * bboxDiag[0],
                                                      shapeBbox.getMin()[1] + fy * bboxDiag[1],
                                                      shapeBbox.getMin()[2] + fz * bboxDiag[2]}));
      }
    }
  }

  const primal::WindingTolerances tol;
  const auto gwn_arr = primal::winding_number(query_arr,
                                              patches,
                                              tol.edge_tol,
                                              tol.ls_tol,
                                              tol.quad_tol,
                                              tol.disk_size,
                                              tol.EPS);

  EXPECT_EQ(gwn_arr.size(), query_arr.size());

  SLIC_INFO("-- Testing NURBS read through GWN --");
  constexpr double integer_eps = 1e-3;
  for(int i = 0; i < gwn_arr.size() && i < query_arr.size(); ++i)
  {
    const double wn = gwn_arr[i];
    EXPECT_NEAR(wn, std::round(wn), integer_eps);
  }

  mint::UnstructuredMesh<mint::SINGLE_SHAPE> triMesh(3, mint::TRIANGLE);
  ASSERT_EQ(0, stepReader.getTriangleMesh(&triMesh, deflection));

  MiniTriangleGWN3D triEval;
  triEval.preprocess(triMesh);

  SLIC_INFO("-- Testing triangulation through GWN --");
  const auto tri_gwn_arr = triEval.evaluate(query_arr, tol.edge_tol, tol.EPS);
  EXPECT_EQ(tri_gwn_arr.size(), query_arr.size());
  for(int i = 0; i < tri_gwn_arr.size() && i < query_arr.size(); ++i)
  {
    const double wn = tri_gwn_arr[i];
    EXPECT_NEAR(wn, std::round(wn), integer_eps);
  }

#ifdef AXOM_TEST_PATCH_ORIENTATION
  // Applying this function uniformly to every patch in the surface can help point out
  //  some issues while debugging, but will also catch cases where trimming curves don't
  //  form closed loops, which the STEPReader isn't expected to handle or correct.

  SLIC_INFO("-- Testing NURBS read through Patch GWN --");
  for(int i = 0; i < patches.size(); ++i)
  {
    testSinglePatchOrientation(patches[i], i);
  }
#endif
}

//------------------------------------------------------------------------------
namespace
{
void expectEmptyReader(quest::STEPReader& reader)
{
  EXPECT_TRUE(reader.getPatchArray().empty());
  EXPECT_TRUE(reader.getNonemptyPatchIndices().empty());
  EXPECT_TRUE(reader.getPatchIds().empty());
  EXPECT_TRUE(reader.getTrimmingCurveWireIds(0).empty());
  EXPECT_FALSE(reader.patchWasOriginallyPeriodic_u(0));
  EXPECT_FALSE(reader.patchWasOriginallyPeriodic_v(0));
  EXPECT_TRUE(reader.getFileUnits().empty());
  EXPECT_TRUE(reader.getBRepStats().empty());
  EXPECT_FALSE(reader.getBRepBoundingBox().isValid());
  mint::UnstructuredMesh<mint::SINGLE_SHAPE> mesh(3, mint::TRIANGLE);
  EXPECT_NE(reader.getTriangleMesh(&mesh), 0);
  EXPECT_EQ(mesh.getNumberOfCells(), 0);
}
}  // namespace

TEST(quest_step_reader, read_failure)
{
  fs::TempFile empty_file("axom_step_empty_", "step");
  const axom::Array<std::string> paths {empty_file.getPath(), empty_file.getPath() + ".missing"};
  for(const auto& path : paths)
  {
    SCOPED_TRACE(path);
    for(bool validate : {false, true})
    {
      SCOPED_TRACE(validate);
      quest::STEPReader reader;
      expectEmptyReader(reader);
      reader.setFileName(path);
      EXPECT_NE(reader.read(validate), 0);
      expectEmptyReader(reader);
    }
  }
}

TEST(quest_step_reader, repeated_reads)
{
  struct TestCase
  {
    const char* filename;
    int patches;
    int trimming_curves;
    axom::Array<int> periodic_u_faces;
    axom::Array<int> periodic_v_faces;
    axom::Array<int> multi_wire_faces;
  };
  const axom::Array<TestCase> test_cases = {
    {"bobbin.step", 18, 76, {}, {13, 14, 15, 16}, {4, 5, 8, 17}},
    {"bearings.step", 66, 248, {26, 27, 53, 54}, {}, {22, 23, 40, 43, 44, 45, 46, 59, 64, 65}},
    {"nut.step", 15, 66, {}, {}, {7, 8}},
    {"tet.step", 4, 12, {}, {}, {}}};
  fs::TempFile empty_file("axom_step_reuse_empty_", "step");
  quest::STEPReader reader;
  for(bool validate : {false, true})
  {
    SCOPED_TRACE(validate);
    // Reuse the reader across changes in patch count, trims, and periodicity,
    // then check that a failed read clears the model and allows another read.
    for(const auto& test_case : test_cases)
    {
      SCOPED_TRACE(test_case.filename);
      reader.setFileName(pjoin(AXOM_DATA_DIR, "quest", "step", test_case.filename));
      ASSERT_EQ(reader.read(validate), 0);
      ASSERT_EQ(reader.numPatches(), test_case.patches);
      ASSERT_EQ(reader.getPatchIds().size(), test_case.patches);
      EXPECT_FALSE(reader.getFileUnits().empty());
      const auto stats = reader.getBRepStats();
      const auto totals =
        axom::fmt::format("Mesh has {} patches with a total of {} trimming curves",
                          test_case.patches,
                          test_case.trimming_curves);
      EXPECT_NE(stats.find(totals), std::string::npos) << stats;
      EXPECT_EQ(stats.find("originally periodic in u") != std::string::npos,
                !test_case.periodic_u_faces.empty())
        << stats;
      EXPECT_EQ(stats.find("originally periodic in v") != std::string::npos,
                !test_case.periodic_v_faces.empty())
        << stats;
      EXPECT_TRUE(reader.getBRepBoundingBox().isValid());

      axom::Array<int> periodic_u_faces;
      axom::Array<int> periodic_v_faces;
      axom::Array<int> multi_wire_faces;
      const auto nonempty = reader.getNonemptyPatchIndices();
      ASSERT_EQ(nonempty.size(), reader.numPatches());
      for(int i = 0; i < nonempty.size(); ++i)
      {
        EXPECT_EQ(nonempty[i], i);
        SCOPED_TRACE(i);
        EXPECT_EQ(reader.getPatchIds()[i], i);
        if(reader.patchWasOriginallyPeriodic_u(i))
        {
          periodic_u_faces.push_back(i);
        }
        if(reader.patchWasOriginallyPeriodic_v(i))
        {
          periodic_v_faces.push_back(i);
        }

        const auto& patch = reader.getPatchArray()[i];
        EXPECT_TRUE(patch.isValidNURBS());
        const auto wire_ids = reader.getTrimmingCurveWireIds(i);
        ASSERT_EQ(wire_ids.size(), patch.getNumTrimmingCurves());
        ASSERT_FALSE(wire_ids.empty());
        EXPECT_EQ(wire_ids[0], 0);
        if(wire_ids[wire_ids.size() - 1] > 0)
        {
          multi_wire_faces.push_back(i);
        }
      }
      EXPECT_EQ(periodic_u_faces, test_case.periodic_u_faces);
      EXPECT_EQ(periodic_v_faces, test_case.periodic_v_faces);
      EXPECT_EQ(multi_wire_faces, test_case.multi_wire_faces);
      EXPECT_TRUE(reader.getTrimmingCurveWireIds(reader.numPatches()).empty());
    }
    reader.setFileName(empty_file.getPath());
    EXPECT_NE(reader.read(validate), 0);
    expectEmptyReader(reader);
  }
}

TEST(quest_step_reader, exported_patch_statistics)
{
  quest::STEPReader reader;
  reader.setFileName(pjoin(AXOM_DATA_DIR, "quest", "step", "tet.step"));
  ASSERT_EQ(reader.read(false), 0);
  ASSERT_EQ(reader.numPatches(), 4);
  EXPECT_EQ(reader.getNonemptyPatchIndices().size(), 4);
  EXPECT_FALSE(reader.hasPatchGeometry(-1));
  EXPECT_FALSE(reader.hasPatchGeometry(reader.numPatches()));
  EXPECT_FALSE(reader.patchWasOriginallyPeriodic_u(-1));
  EXPECT_FALSE(reader.patchWasOriginallyPeriodic_v(-1));

  // Empty one patch from the file and append a patch the reader has no record of.
  auto& patches = reader.getPatchArray();
  ASSERT_EQ(patches[0].getNumTrimmingCurves(), 3);
  auto extra = patches[0];
  extra.addTrimmingCurve(patches[0].getTrimmingCurves()[0]);
  patches[1] = quest::STEPReader::NURBSPatch {};
  patches.push_back(extra);
  EXPECT_EQ(reader.numPatches(), 5);
  EXPECT_EQ(reader.getPatchIds().size(), 4);
  EXPECT_FALSE(reader.hasPatchGeometry(1));
  EXPECT_TRUE(reader.hasPatchGeometry(4));
  EXPECT_TRUE(reader.getTrimmingCurveWireIds(4).empty());
  EXPECT_FALSE(reader.patchWasOriginallyPeriodic_u(4));
  EXPECT_FALSE(reader.patchWasOriginallyPeriodic_v(4));
  EXPECT_EQ(reader.getNonemptyPatchIndices(), (quest::STEPReader::IndexArray {0, 2, 3, 4}));

  const auto stats = reader.getBRepStats();
  EXPECT_NE(stats.find("Mesh has 4 patches with a total of 13 trimming curves"), std::string::npos)
    << stats;
  EXPECT_NE(stats.find("Faces without a patch: 1"), std::string::npos) << stats;
  EXPECT_NE(stats.find("Degree (u=1, v=1): 4 patches"), std::string::npos) << stats;
  EXPECT_NE(stats.find("trimming curves per patch:  min: 3, max: 4"), std::string::npos) << stats;
  EXPECT_NE(stats.find("Degree 1: 13 curves"), std::string::npos) << stats;
  EXPECT_NE(stats.find("Average trimming curve degree: 1.00"), std::string::npos) << stats;

  for(auto& patch : patches)
  {
    patch = quest::STEPReader::NURBSPatch {};
  }
  EXPECT_TRUE(reader.getNonemptyPatchIndices().empty());
  const auto empty = reader.getBRepStats();
  EXPECT_NE(empty.find("Mesh has 0 patches with a total of 0 trimming curves"), std::string::npos)
    << empty;
  EXPECT_NE(empty.find("Faces without a patch: 5"), std::string::npos) << empty;
  EXPECT_NE(empty.find("physical space: unavailable"), std::string::npos) << empty;
}

//------------------------------------------------------------------------------
// If the STEP file is read properly, then the resulting GWN should be integer-valued
TEST(quest_step_reader, test_tet) { runStepFileTest("tet.step"); }
TEST(quest_step_reader, test_cylinder) { runStepFileTest("sliced_cylinder.step"); }
TEST(quest_step_reader, test_nut) { runStepFileTest("nut.step"); }
TEST(quest_step_reader, test_bearings) { runStepFileTest("bearings.step", 0.05); }
TEST(quest_step_reader, test_bolt_clip) { runStepFileTest("bolt_clip.step"); }

#ifdef AXOM_TEST_EXPENSIVE_STEP
// These tests are more expensive and therefore should not be run in the main testing loop,
//  but should still be checked if something changes in STEPReader.cpp
TEST(quest_step_reader, test_boxed_sphere) { runStepFileTest("boxed_sphere.step"); }
TEST(quest_step_reader, test_plate) { runStepFileTest("plate.step", 0.01); }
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
