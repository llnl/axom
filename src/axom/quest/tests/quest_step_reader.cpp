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
#include "axom/quest/io/internal/STEPReaderSurface.hpp"
#include "quest_step_reader_geometry.hpp"

#include "gtest/gtest.h"

#include "opencascade/BRep_Builder.hxx"
#include "opencascade/BRep_Tool.hxx"
#include "opencascade/BRepBuilderAPI_MakeFace.hxx"
#include "opencascade/Geom2d_BSplineCurve.hxx"
#include "opencascade/gp_Ax1.hxx"
#include "opencascade/gp_Pnt.hxx"
#include "opencascade/gp_Trsf.hxx"
#include "opencascade/gp_Vec.hxx"
#include "opencascade/Interface_Static.hxx"
#include "opencascade/STEPControl_Writer.hxx"
#include "opencascade/TColStd_Array1OfReal.hxx"
#include "opencascade/TopExp_Explorer.hxx"
#include "opencascade/TopLoc_Location.hxx"
#include "opencascade/TopoDS.hxx"
#include "opencascade/TopoDS_Compound.hxx"
#include "opencascade/TopoDS_Face.hxx"
#include "opencascade/TopoDS_Shape.hxx"

#include <algorithm>
#include <cmath>
#include <string>

namespace fs = axom::utilities::filesystem;
namespace mint = axom::mint;
namespace primal = axom::primal;
namespace quest = axom::quest;
namespace step = axom::quest::testing::step;

// Enable code to apply test to larger files
//#define AXOM_TEST_EXPENSIVE_STEP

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
// Check that the trims of a patch have the right orientation, with its visible region on their left.
testing::AssertionResult checkTrimOrientation(const primal::NURBSPatch<double, 3>& patch, int idx)
{
  // Evaluate the 2D GWN of the trims on a grid of points in the patch's parameter space.
  // It should be a nonnegative integer. Gaps in the trims make it fractional but do not affect their
  // orientation, so round it before checking its sign and only warn about the gaps.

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

  double max_fraction = 0.;
  for(int i = 0; i < gwn_arr.size(); ++i)
  {
    const double rounded = std::round(gwn_arr[i]);
    if(rounded < 0.)
    {
      return testing::AssertionFailure()
        << axom::fmt::format("Patch {} has GWN {} at {}", idx, gwn_arr[i], query_arr[i]);
    }
    max_fraction = std::max(max_fraction, std::abs(gwn_arr[i] - rounded));
  }

  constexpr double integer_eps = 1e-3;
  SLIC_WARNING_IF(max_fraction > integer_eps,
                  axom::fmt::format("Patch {} has open trims: its GWN is up to {} from an integer",
                                    idx,
                                    max_fraction));
  return testing::AssertionSuccess();
}

//------------------------------------------------------------------------------
// Check that each triangle lies within the bounds of the patch in its 'patch_index' field.
void checkPatchIndices(const mint::UnstructuredMesh<mint::SINGLE_SHAPE>& mesh,
                       const quest::STEPReader::PatchArray& patches,
                       double tolerance)
{
  axom::Array<primal::BoundingBox<double, 3>> triangleBounds(patches.size());
  const int* patchIndices = mesh.getFieldPtr<int>("patch_index", mint::CELL_CENTERED);
  for(axom::IndexType cell = 0; cell < mesh.getNumberOfCells(); ++cell)
  {
    ASSERT_GE(patchIndices[cell], 0);
    ASSERT_LT(patchIndices[cell], patches.size());
    axom::IndexType nodes[3];
    mesh.getCellNodeIDs(cell, nodes);
    for(const auto node : nodes)
    {
      primal::Point<double, 3> point;
      mesh.getNode(node, point.data());
      triangleBounds[patchIndices[cell]].addPoint(point);
    }
  }
  for(int i = 0; i < patches.size(); ++i)
  {
    // The bounds are empty if the deflection is too coarse to triangulate the face.
    EXPECT_TRUE(patches[i].boundingBox().expand(tolerance).contains(triangleBounds[i]))
      << "patch " << i << ": " << patches[i].boundingBox() << " vs. " << triangleBounds[i];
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
  mint::UnstructuredMesh<mint::SINGLE_SHAPE> untrimmedMesh(3, mint::TRIANGLE);
  ASSERT_EQ(0, stepReader.getTriangleMesh(&untrimmedMesh, deflection, 0.5, false, false));

  SLIC_INFO("-- Testing patch indices of triangles --");
  const double bounds_tol = 1e-4 * bboxDiag.norm();
  checkPatchIndices(triMesh, patches, bounds_tol);
  checkPatchIndices(untrimmedMesh, patches, bounds_tol);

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

  SLIC_INFO("-- Testing trim orientation through 2D GWN --");
  for(int i = 0; i < patches.size(); ++i)
  {
    EXPECT_TRUE(checkTrimOrientation(patches[i], i));
  }
}

//------------------------------------------------------------------------------
namespace
{
void expectEmptyReader(quest::STEPReader& reader)
{
  EXPECT_TRUE(reader.getPatchArray().empty());
  EXPECT_TRUE(reader.getNonemptyPatchIndices().empty());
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

void writeStepFile(const TopoDS_Shape& shape,
                   const std::string& path,
                   const char* schema = "AP214IS")
{
  // The schema is a global setting that the writer registers, so set it for every file.
  STEPControl_Writer writer;
  ASSERT_TRUE(Interface_Static::SetCVal("write.step.schema", schema));
  ASSERT_EQ(writer.Transfer(shape, STEPControl_AsIs), IFSelect_RetDone);
  ASSERT_EQ(writer.Write(path.c_str()), IFSelect_RetDone) << path;
}

// Check that patch \a patchIndex has \a numTrims trimming curves, all in wire 0.
void expectSingleWire(const quest::STEPReader& reader, int patchIndex, int numTrims)
{
  ASSERT_EQ(reader.getPatchArray()[patchIndex].getNumTrimmingCurves(), numTrims);
  ASSERT_EQ(reader.getTrimmingCurveWireIds(patchIndex).size(), numTrims);
  for(int wire_id : reader.getTrimmingCurveWireIds(patchIndex))
  {
    EXPECT_EQ(wire_id, 0);
  }
}

// Check that the trims of a patch with one wire are in the order of the wire's traversal,
// and that each one ends within \a tolerance of the start of the next.
void expectClosedTraversal(const quest::STEPReader::NURBSPatch& patch, double tolerance = 1e-8)
{
  const auto& curves = patch.getTrimmingCurves();
  for(int i = 0; i < curves.size(); ++i)
  {
    const auto& next = curves[(i + 1) % curves.size()];
    const auto end = curves[i].evaluate(curves[i].getMaxKnot());
    const auto start = next.evaluate(next.getMinKnot());
    EXPECT_LE(std::sqrt(primal::squared_distance(end, start)), tolerance) << "after trim " << i;
  }
}

// Check that the trims wind once around \a inside, counterclockwise, and not around \a outside.
void expectPositiveTrimWinding(const quest::STEPReader::NURBSPatch& patch,
                               const primal::Point<double, 2>& inside,
                               const primal::Point<double, 2>& outside)
{
  EXPECT_NEAR(primal::winding_number(inside, patch.getTrimmingCurves()), 1., 1e-8);
  EXPECT_NEAR(primal::winding_number(outside, patch.getTrimmingCurves()), 0., 1e-8);
  EXPECT_TRUE(patch.isVisible(inside[0], inside[1]));
  EXPECT_FALSE(patch.isVisible(outside[0], outside[1]));
}

// Check that the trims of a face from makeExtendedPcurveFace(length) are the sides of the unit square
// over the edge interval [0, length] after writing the face to a file and reading it.
void expectUnitSquareTrims(const TopoDS_Face& face, double length)
{
  fs::TempFile file("axom_step_unit_square_", "step");
  ASSERT_NO_FATAL_FAILURE(writeStepFile(face, file.getPath()));

  quest::STEPReader reader;
  reader.setFileName(file.getPath());
  ASSERT_EQ(reader.read(false), 0);
  ASSERT_EQ(reader.numPatches(), 1);
  ASSERT_NO_FATAL_FAILURE(expectSingleWire(reader, 0, 4));
  const auto& patch = reader.getPatchArray()[0];
  for(const auto& curve : patch.getTrimmingCurves())
  {
    EXPECT_NEAR(curve.getMinKnot(), 0., 1e-9 * length);
    EXPECT_NEAR(curve.getMaxKnot(), length, 1e-9 * length);
    const auto start = curve.evaluate(curve.getMinKnot());
    const auto end = curve.evaluate(curve.getMaxKnot());
    EXPECT_NEAR(primal::squared_distance(start, end), 1., 1e-8);
  }
  expectClosedTraversal(patch);
  expectPositiveTrimWinding(patch, {0.5, 0.5}, {1.5, 0.5});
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

TEST(quest_step_reader, periodic_surface_and_both_seam_edge_occurrences)
{
  // Both faces make a full turn of one periodic surface: [0,1] in v, then [2,3] for a reversed face.
  const auto surface = step::makeSplineCylinder(4.);
  ASSERT_TRUE(surface->IsUPeriodic());
  TopoDS_Compound compound;
  BRep_Builder builder;
  builder.MakeCompound(compound);
  for(double v : {0., 2.})
  {
    auto face = BRepBuilderAPI_MakeFace(surface, 0., step::period, v, v + 1., 1e-7).Face();
    if(v > 0.)
    {
      face.Reverse();
    }
    builder.Add(compound, face);
  }
  fs::TempFile file("axom_step_periodic_", "step");
  ASSERT_NO_FATAL_FAILURE(writeStepFile(compound, file.getPath()));

  quest::STEPReader reader;
  reader.setFileName(file.getPath());
  ASSERT_EQ(reader.read(false), 0);
  ASSERT_EQ(reader.numPatches(), 2);
  for(int i = 0; i < 2; ++i)
  {
    SCOPED_TRACE(i);
    EXPECT_TRUE(reader.patchWasOriginallyPeriodic_u(i));
    EXPECT_FALSE(reader.patchWasOriginallyPeriodic_v(i));

    // The trims lie at the source face's height, so patch i matches source face i.
    ASSERT_NO_FATAL_FAILURE(expectSingleWire(reader, i, 4));
    const auto& patch = reader.getPatchArray()[i];
    const double centerU = 0.5 * step::period;
    const double centerV = 2. * i + 0.5;
    expectPositiveTrimWinding(patch, {centerU, centerV}, {centerU, centerV + 1.});

    // The seam edge occurs twice in the wire, once on each side of the parameter space.
    expectClosedTraversal(patch);
    int trimsAtMinU = 0;
    int trimsAtMaxU = 0;
    for(const auto& curve : patch.getTrimmingCurves())
    {
      const auto a = curve.evaluate(curve.getMinKnot());
      const auto b = curve.evaluate(curve.getMaxKnot());
      trimsAtMinU += std::abs(a[0]) < 1e-8 && std::abs(b[0]) < 1e-8;
      trimsAtMaxU += std::abs(a[0] - step::period) < 1e-8 && std::abs(b[0] - step::period) < 1e-8;
    }
    EXPECT_EQ(trimsAtMinU, 1);
    EXPECT_EQ(trimsAtMaxU, 1);

    // The first face points away from the axis and the reversed face points toward it.
    const auto center = patch.evaluate(centerU, centerV);
    const auto normal = patch.normal(centerU, centerV);
    EXPECT_NEAR(center[2], centerV, 1e-8);
    EXPECT_GT((i == 0 ? 1. : -1.) * (center[0] * normal[0] + center[1] * normal[1]), 0.);
  }
}

TEST(quest_step_reader, short_periodic_surface)
{
  // The surface's v parameter can span less than Open Cascade's tolerance for parameters.
  // Prepare the surface directly, since Debug builds of Open Cascade fail to load it from a STEP file.
  constexpr double length = 1e-10;
  const auto surface = step::makeSplineCylinder(4.);
  TColStd_Array1OfReal knots(1, 2);
  knots(1) = 0.;
  knots(2) = length;
  surface->SetVKnots(knots);

  const auto clamped = quest::internal::prepareSurface(surface);
  EXPECT_FALSE(clamped->IsUPeriodic());
  ASSERT_EQ(clamped->NbVPoles(), 2);
  for(double u : {0., 1., 0.5 * step::period, step::period})
  {
    for(double v : {0., 0.5 * length, length})
    {
      EXPECT_NEAR(clamped->Value(u, v).Distance(surface->Value(u, v)), 0., 1e-8) << u << ", " << v;
    }
  }
}

TEST(quest_step_reader, wire_with_gaps_between_converted_pcurves)
{
  // Following the converted pcurves around the wire would stop at the first gap and lose three trims.
  fs::TempFile file("axom_step_tiny_cone_", "step");
  ASSERT_NO_FATAL_FAILURE(writeStepFile(step::makeTinyCone(), file.getPath()));

  quest::STEPReader reader;
  reader.setFileName(file.getPath());
  ASSERT_EQ(reader.read(false), 0);
  ASSERT_EQ(reader.numPatches(), 1);
  ASSERT_NO_FATAL_FAILURE(expectSingleWire(reader, 0, 4));

  // The reader does not close the gaps, but they are small compared to the trims around the cone.
  expectClosedTraversal(reader.getPatchArray()[0], 0.05);
}

TEST(quest_step_reader, face_without_surface)
{
  TopoDS_Compound compound;
  BRep_Builder builder;
  builder.MakeCompound(compound);
  builder.Add(compound, step::makeFaceWithoutSurface());
  builder.Add(compound, step::makeExtendedPcurveFace());
  fs::TempFile file("axom_step_no_surface_", "step");
  // Unlike the default schema, AP242 can store a face that only has a triangulation.
  ASSERT_NO_FATAL_FAILURE(writeStepFile(compound, file.getPath(), "AP242DIS"));

  // The face leaves an empty patch and does not affect the other face.
  for(bool validate : {false, true})
  {
    SCOPED_TRACE(validate);
    quest::STEPReader reader;
    reader.setFileName(file.getPath());
    ASSERT_EQ(reader.read(validate), 0);
    ASSERT_EQ(reader.numPatches(), 2);
    EXPECT_EQ(reader.getNonemptyPatchIndices(), (quest::STEPReader::IndexArray {1}));
    EXPECT_TRUE(reader.getTrimmingCurveWireIds(0).empty());
    expectSingleWire(reader, 1, 4);
    EXPECT_NE(reader.getBRepStats().find("Faces without a patch: 1"), std::string::npos);

    // Its triangles are in the trimmed mesh, but there is no surface to triangulate for the untrimmed mesh.
    for(bool trimmed : {true, false})
    {
      SCOPED_TRACE(trimmed ? "trimmed" : "untrimmed");
      mint::UnstructuredMesh<mint::SINGLE_SHAPE> mesh(3, mint::TRIANGLE);
      ASSERT_EQ(reader.getTriangleMesh(&mesh, 0.1, 0.5, false, trimmed), 0);
      const int* patchIndices = mesh.getFieldPtr<int>("patch_index", mint::CELL_CENTERED);
      const int* end = patchIndices + mesh.getNumberOfCells();
      EXPECT_EQ(std::count(patchIndices, end, 0), trimmed ? 2 : 0);
      EXPECT_EQ(std::count(patchIndices, end, 1), 2);
    }
  }
}

TEST(quest_step_reader, restricted_pcurves_and_located_reversed_face)
{
  gp_Trsf transform;
  transform.SetRotation(gp_Ax1(gp_Pnt(0., 0., 0.), gp_Dir(1., 0., 0.)), 0.37);
  transform.SetTranslationPart(gp_Vec(3., -2., 5.));
  for(bool reversed : {false, true})
  {
    SCOPED_TRACE(reversed);
    auto face = step::makeExtendedPcurveFace();
    face.Location(TopLoc_Location(transform));
    if(reversed)
    {
      face.Reverse();
    }
    fs::TempFile file("axom_step_restricted_", "step");
    ASSERT_NO_FATAL_FAILURE(writeStepFile(face, file.getPath()));

    quest::STEPReader reader;
    reader.setFileName(file.getPath());
    ASSERT_EQ(reader.read(false), 0);
    ASSERT_EQ(reader.numPatches(), 1);
    ASSERT_NO_FATAL_FAILURE(expectSingleWire(reader, 0, 4));
    const auto& patch = reader.getPatchArray()[0];
    expectPositiveTrimWinding(patch, {0.5, 0.5}, {1.5, 0.5});
    expectClosedTraversal(patch);

    // The trims stay on the unit square, since each pcurve was restricted to its edge interval.
    // Reversing the face reflects the surface in u, which maps the square to itself.
    for(const auto& curve : patch.getTrimmingCurves())
    {
      double params[9];
      axom::numerics::linspace(curve.getMinKnot(), curve.getMaxKnot(), params, 9);
      for(double t : params)
      {
        const auto uv = curve.evaluate(t);
        for(int d = 0; d < 2; ++d)
        {
          EXPECT_GE(uv[d], -1e-9);
          EXPECT_LE(uv[d], 1. + 1e-9);
        }
        const auto expected = gp_Pnt(reversed ? 1. - uv[0] : uv[0], uv[1], 0.).Transformed(transform);
        const auto actual = patch.evaluate(uv[0], uv[1]);
        EXPECT_NEAR(actual[0], expected.X(), 1e-8);
        EXPECT_NEAR(actual[1], expected.Y(), 1e-8);
        EXPECT_NEAR(actual[2], expected.Z(), 1e-8);
      }
    }

    const auto up = gp_Vec(0., 0., reversed ? -1. : 1.).Transformed(transform);
    const primal::Vector<double, 3> expected_normal {up.X(), up.Y(), up.Z()};
    EXPECT_GT(patch.normal(0.5, 0.5).dot(expected_normal), 0.);

    // The trimmed mesh covers the unit square and the untrimmed mesh covers the whole surface.
    // Both keep the face's location and orientation.
    for(bool trimmed : {true, false})
    {
      SCOPED_TRACE(trimmed ? "trimmed" : "untrimmed");
      mint::UnstructuredMesh<mint::SINGLE_SHAPE> mesh(3, mint::TRIANGLE);
      ASSERT_EQ(reader.getTriangleMesh(&mesh, 0.1, 0.5, false, trimmed), 0);
      const double min = trimmed ? 0. : -2.;
      const double max = trimmed ? 1. : 3.;
      double area = 0.;
      for(axom::IndexType cell = 0; cell < mesh.getNumberOfCells(); ++cell)
      {
        axom::IndexType nodes[3];
        mesh.getCellNodeIDs(cell, nodes);
        primal::Triangle<double, 3> triangle;
        for(int i = 0; i < 3; ++i)
        {
          mesh.getNode(nodes[i], triangle[i].data());
          const auto local =
            gp_Pnt(triangle[i][0], triangle[i][1], triangle[i][2]).Transformed(transform.Inverted());
          EXPECT_TRUE(local.X() > min - 1e-8 && local.X() < max + 1e-8) << local.X();
          EXPECT_TRUE(local.Y() > min - 1e-8 && local.Y() < max + 1e-8) << local.Y();
          EXPECT_NEAR(local.Z(), 0., 1e-8);
        }
        EXPECT_GT(triangle.normal().dot(expected_normal), 0.);
        area += triangle.area();
      }
      EXPECT_NEAR(area, (max - min) * (max - min), 1e-8);
    }
  }
}

TEST(quest_step_reader, short_edge_intervals)
{
  // An edge interval can be shorter than Open Cascade's tolerance for parameters, even if its edge is not.
  for(double length : {1e-10, 1e-16})
  {
    for(bool reversed : {false, true})
    {
      SCOPED_TRACE(axom::fmt::format("length {}, reversed {}", length, reversed));
      auto face = step::makeExtendedPcurveFace(length);
      if(reversed)
      {
        face.Reverse();
      }
      expectUnitSquareTrims(face, length);
    }
  }
}

TEST(quest_step_reader, edge_interval_roundoff)
{
  // Restrict each pcurve to its edge interval, then end it slightly before the end of the interval.
  const auto face = step::makeExtendedPcurveFace();
  for(TopExp_Explorer edges(face, TopAbs_EDGE); edges.More(); edges.Next())
  {
    double first, last;
    const auto pcurve = opencascade::handle<Geom2d_BSplineCurve>::DownCast(
      BRep_Tool::CurveOnSurface(TopoDS::Edge(edges.Current()), face, first, last));
    ASSERT_FALSE(pcurve.IsNull());
    pcurve->Segment(first, last);
    pcurve->SetKnot(pcurve->NbKnots(), last - 1e-12);
  }
  expectUnitSquareTrims(face, 1.);
}

TEST(quest_step_reader, placed_copies_of_a_shape)
{
  // The faces of the two copies share their surfaces and differ only in their locations.
  constexpr double offset = 5.;
  fs::TempFile file("axom_step_copies_", "step");
  ASSERT_NO_FATAL_FAILURE(writeStepFile(step::makePlacedBoxes(offset), file.getPath()));

  quest::STEPReader reader;
  reader.setFileName(file.getPath());
  ASSERT_EQ(reader.read(false), 0);
  ASSERT_EQ(reader.numPatches(), 12);
  const auto& patches = reader.getPatchArray();
  for(int i = 0; i < 6; ++i)
  {
    SCOPED_TRACE(i);
    const primal::Vector<double, 3> shift(patches[i].boundingBox().getCentroid(),
                                          patches[i + 6].boundingBox().getCentroid());
    EXPECT_NEAR(shift[0], offset, 1e-8);
    EXPECT_NEAR(shift[1], 0., 1e-8);
    EXPECT_NEAR(shift[2], 0., 1e-8);
  }

  for(bool trimmed : {true, false})
  {
    SCOPED_TRACE(trimmed ? "trimmed" : "untrimmed");
    mint::UnstructuredMesh<mint::SINGLE_SHAPE> mesh(3, mint::TRIANGLE);
    ASSERT_EQ(reader.getTriangleMesh(&mesh, 0.1, 0.5, false, trimmed), 0);
    EXPECT_EQ(mesh.getNumberOfCells(), 24);
    checkPatchIndices(mesh, patches, 1e-8);
  }
}

TEST(quest_step_reader, trim_orientation_with_gaps)
{
  using Point2D = primal::Point<double, 2>;
  using NURBSPatch = quest::STEPReader::NURBSPatch;
  for(double gap : {0., 0.1})
  {
    SCOPED_TRACE(gap);
    // Trim the unit square counterclockwise, with a gap before the first corner.
    NURBSPatch patch(1, 1);
    const Point2D corners[] = {{0., 0.}, {1., 0.}, {1., 1.}, {0., 1.}, {0., gap}};
    for(int i = 0; i < 4; ++i)
    {
      patch.addTrimmingCurve(
        NURBSPatch::TrimmingCurveType::make_linear_segment_nurbs(corners[i], corners[i + 1]));
    }
    const double gwn = primal::winding_number(Point2D {0.5, 0.5}, patch.getTrimmingCurves());
    EXPECT_EQ(std::abs(gwn - 1.) > 1e-3, gap > 0.);
    EXPECT_TRUE(checkTrimOrientation(patch, 0));

    for(auto& curve : patch.getTrimmingCurves())
    {
      curve.reverseOrientation();
    }
    EXPECT_FALSE(checkTrimOrientation(patch, 0));
  }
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
