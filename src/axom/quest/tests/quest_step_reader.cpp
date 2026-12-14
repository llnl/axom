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
#include "axom/quest/io/internal/STEPReaderConversion.hpp"
#include "quest_step_reader_geometry.hpp"

#include "gtest/gtest.h"

#include "opencascade/BRep_Tool.hxx"
#include "opencascade/BRepTools_WireExplorer.hxx"
#include "opencascade/GeomAPI_ProjectPointOnCurve.hxx"
#include "opencascade/STEPControl_Reader.hxx"
#include "opencascade/TopExp_Explorer.hxx"
#include "opencascade/TopoDS.hxx"
#include "opencascade/TopoDS_Wire.hxx"
#include "opencascade/BRep_Builder.hxx"
#include "opencascade/BRepBuilderAPI_MakeFace.hxx"
#include "opencascade/BRepCheck_Analyzer.hxx"
#include "opencascade/BRepLib.hxx"
#include "opencascade/Geom_BSplineSurface.hxx"
#include "opencascade/Geom_BSplineCurve.hxx"
#include "opencascade/Geom_Ellipse.hxx"
#include "opencascade/Geom_Line.hxx"
#include "opencascade/Geom_RectangularTrimmedSurface.hxx"
#include "opencascade/Geom2d_BSplineCurve.hxx"
#include "opencascade/STEPControl_Writer.hxx"
#include "opencascade/TopoDS_Compound.hxx"
#include "opencascade/TopoDS_Face.hxx"
#include "opencascade/gp_Ax1.hxx"
#include "opencascade/gp_Trsf.hxx"
#include "opencascade/gp_Vec2d.hxx"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <string>

namespace fs = axom::utilities::filesystem;
namespace mint = axom::mint;
namespace primal = axom::primal;
namespace quest = axom::quest;
namespace step = axom::quest::testing::step;

// Enable code to apply test to larger files
//  and check orientation of trimming curves
#define AXOM_TEST_EXPENSIVE_STEP
#define AXOM_TEST_PATCH_ORIENTATION

//------------------------------------------------------------------------------
std::string stepFilePath(const std::string& filename)
{
  return fs::joinPath(AXOM_DATA_DIR, fs::joinPath("quest/step", filename));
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
::testing::AssertionResult checkSinglePatchOrientation(const primal::NURBSPatch<double, 3>& patch,
                                                       int idx)
{
  // Clockwise holes subtract from the net winding.
  // Round before checking the sign because open wires can give fractional values.
  // Report the rounding error separately to flag possible gaps.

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
  double max_integer_error = 0.;
  for(auto wn : gwn_arr)
  {
    max_integer_error = std::max(max_integer_error, std::abs(wn - std::round(wn)));
  }
  SLIC_WARNING_IF(max_integer_error > integer_eps,
                  axom::fmt::format("Patch {} has fractional trim winding; maximum distance to an "
                                    "integer is {}. Check trimming-curve closure.",
                                    idx,
                                    max_integer_error));

  for(int i = 0; i < gwn_arr.size(); ++i)
  {
    if(!(std::round(gwn_arr[i]) >= 0.))
    {
      return ::testing::AssertionFailure()
        << axom::fmt::format("Patch {} has invalid trim orientation at {}: GWN {}",
                             idx,
                             query_arr[i],
                             gwn_arr[i]);
    }
  }
  return ::testing::AssertionSuccess();
}

//------------------------------------------------------------------------------
void runStepFileTest(const std::string& stepFile, double deflection = 0.1)
{
  const std::string fileName = stepFilePath(stepFile);
  SLIC_INFO(axom::fmt::format("Testing STEP file '{}'", fileName));

  quest::STEPReader stepReader;
  stepReader.setVerbosity(false);
  stepReader.setFileName(fileName);

  constexpr bool validate = false;
  const int ret = stepReader.read(validate);
  if(ret != 0)
  {
    SLIC_ERROR(axom::fmt::format("Failed to read STEP file '{}'", fileName));
  }

  const auto& patches = stepReader.getPatchArray();
  EXPECT_GT(patches.size(), 0) << "No NURBS patches were extracted from '" << fileName << "'";
  if(patches.empty())
  {
    return;
  }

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
  SLIC_INFO("-- Testing NURBS read through Patch GWN --");
  for(int i = 0; i < patches.size(); ++i)
  {
    EXPECT_TRUE(checkSinglePatchOrientation(patches[i], i));
  }
#endif
}

TEST(quest_step_reader, trim_orientation_with_open_boundaries)
{
  using Point2D = primal::Point<double, 2>;
  using Curve = primal::NURBSCurve<double, 2>;
  for(double gap : {0., 0.1})
  {
    SCOPED_TRACE(gap);
    primal::NURBSPatch<double, 3> patch(1, 1);
    for(int i = 0; i < 2; ++i)
    {
      for(int j = 0; j < 2; ++j)
      {
        patch(i, j) = {double(i), double(j), 0.};
      }
    }

    const Point2D corners[] = {{0., 0.}, {1., 0.}, {1., 1.}, {0., 1.}, {0., gap}};
    for(int i = 0; i < 4; ++i)
    {
      patch.addTrimmingCurve(Curve(axom::Array<Point2D> {corners[i], corners[i + 1]}, 1));
    }
    const double winding = primal::winding_number(Point2D {0.5, 0.5}, patch.getTrimmingCurves());
    if(gap == 0.)
    {
      EXPECT_NEAR(winding, 1., 1e-8);
    }
    else
    {
      EXPECT_GT(std::abs(winding - std::round(winding)), 1e-3);
    }
    EXPECT_TRUE(checkSinglePatchOrientation(patch, 0));

    for(auto& curve : patch.getTrimmingCurves())
    {
      curve.reverseOrientation();
    }
    EXPECT_FALSE(checkSinglePatchOrientation(patch, 0));
  }
}

//------------------------------------------------------------------------------
// If the STEP file is read properly, then the resulting GWN should be integer-valued
TEST(quest_step_reader, test_tet) { runStepFileTest("tet.step"); }
TEST(quest_step_reader, test_cylinder) { runStepFileTest("sliced_cylinder.step"); }
TEST(quest_step_reader, test_nut) { runStepFileTest("nut.step"); }
TEST(quest_step_reader, test_bearings) { runStepFileTest("bearings.step", 0.05); }
TEST(quest_step_reader, test_bolt_clip) { runStepFileTest("bolt_clip.step"); }

namespace
{
void writeStepFile(const TopoDS_Shape& shape, const std::string& path, double tolerance = 0.)
{
  STEPControl_Writer writer;
  if(tolerance > 0.)
  {
    writer.SetTolerance(tolerance);
  }
  ASSERT_EQ(writer.Transfer(shape, STEPControl_AsIs), IFSelect_RetDone);
  ASSERT_EQ(writer.Write(path.c_str()), IFSelect_RetDone) << path;
}

// Import the source geometry without going through Axom's conversion and export.
void readStepReference(const std::string& path, STEPControl_Reader& reader, double lengthUnit = 0.)
{
  ASSERT_EQ(reader.ReadFile(path.c_str()), IFSelect_RetDone) << path;
  if(lengthUnit > 0.)
  {
    reader.SetSystemLengthUnit(lengthUnit);
  }
  ASSERT_GT(reader.TransferRoots(), 0) << path;
}

// Import face \a index of the source geometry, for comparison with Axom's exported trims.
void readReferenceFace(const std::string& path, TopoDS_Face& face, int index = 0, double lengthUnit = 0.)
{
  STEPControl_Reader reader;
  ASSERT_NO_FATAL_FAILURE(readStepReference(path, reader, lengthUnit));
  TopExp_Explorer faces(reader.OneShape(), TopAbs_FACE);
  for(int i = 0; i < index && faces.More(); ++i)
  {
    faces.Next();
  }
  ASSERT_TRUE(faces.More()) << path;
  face = TopoDS::Face(faces.Current());
}

std::string readWithDiagnostics(quest::STEPReader& reader, const std::string& path, bool validate)
{
  reader.setFileName(path);
  ::testing::internal::CaptureStdout();
  int status = -1;
  EXPECT_NO_THROW(status = reader.read(validate));
  axom::slic::flushStreams();
  const auto messages = ::testing::internal::GetCapturedStdout();
  EXPECT_EQ(status, 0) << messages;
  return messages;
}

void expectNoUVDiagnostics(const std::string& messages)
{
  EXPECT_EQ(messages.find("leave the exported UV domain"), std::string::npos) << messages;
  EXPECT_EQ(messages.find("UV endpoint gap"), std::string::npos) << messages;
}

// Read the same serialized face through Open Cascade and Axom. STEP import can
// insert seams and split edges, so the reference must come from the file.
void roundTripFace(TopoDS_Face face,
                   bool reversed,
                   quest::STEPReader& reader,
                   TopoDS_Face& sourceFace,
                   double fileTolerance = 0.)
{
  if(reversed)
  {
    face.Reverse();
  }
  fs::TempFile file("axom_step_face_", "step");
  ASSERT_NO_FATAL_FAILURE(writeStepFile(face, file.getPath(), fileTolerance));
  ASSERT_NO_FATAL_FAILURE(readReferenceFace(file.getPath(), sourceFace));
  const auto messages = readWithDiagnostics(reader, file.getPath(), true);
  ASSERT_EQ(reader.numPatches(), 1) << messages;
  expectNoUVDiagnostics(messages);
}

void expectWrappedCylinder(const TopoDS_Face& sourceFace)
{
  ASSERT_TRUE(BRepCheck_Analyzer(sourceFace).IsValid());
  const auto wrapper =
    Handle(Geom_RectangularTrimmedSurface)::DownCast(BRep_Tool::Surface(sourceFace));
  ASSERT_FALSE(wrapper.IsNull());
  ASSERT_TRUE(wrapper->BasisSurface()->IsUPeriodic());
  ASSERT_FALSE(wrapper->IsUPeriodic());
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

void expectPositiveTrimWinding(const primal::NURBSPatch<double, 3>& patch,
                               double inside_u,
                               double inside_v,
                               double outside_u,
                               double outside_v)
{
  axom::Array<primal::Point<double, 2>> queries;
  queries.push_back({inside_u, inside_v});
  queries.push_back({outside_u, outside_v});
  const auto winding = primal::winding_number(queries, patch.getTrimmingCurves());
  ASSERT_EQ(winding.size(), 2);
  EXPECT_NEAR(winding[0], 1., 1e-8);
  EXPECT_NEAR(winding[1], 0., 1e-8);
  EXPECT_TRUE(patch.isVisible(inside_u, inside_v));
  EXPECT_FALSE(patch.isVisible(outside_u, outside_v));
}

// Compare each occurrence with its source edge, including direction and closure.
void expectSingleWireTrimGeometry(const quest::STEPReader& reader,
                                  int patchIndex,
                                  TopoDS_Face sourceFace,
                                  bool checkSplineParameters = false)
{
  const bool faceReversed = sourceFace.Orientation() == TopAbs_REVERSED;
  sourceFace.Orientation(TopAbs_FORWARD);
  struct SourceEdge
  {
    Handle(Geom_Curve) curve;
    double first, last, tolerance;
    bool reversed;
  };
  axom::Array<SourceEdge> originals;
  for(TopExp_Explorer w(sourceFace, TopAbs_WIRE); w.More(); w.Next())
  {
    for(BRepTools_WireExplorer e(TopoDS::Wire(w.Current()), sourceFace); e.More(); e.Next())
    {
      double a, b;
      const auto curve = BRep_Tool::Curve(e.Current(), a, b);
      ASSERT_FALSE(curve.IsNull());
      originals.push_back(
        {curve,
         a,
         b,
         std::max({1e-7, BRep_Tool::Tolerance(sourceFace), BRep_Tool::Tolerance(e.Current())}),
         (e.Current().Orientation() == TopAbs_REVERSED) != faceReversed});
    }
  }
  if(faceReversed)
  {
    std::reverse(originals.begin(), originals.end());
  }
  const auto& patch = reader.getPatchArray()[patchIndex];
  ASSERT_NO_FATAL_FAILURE(expectSingleWire(reader, patchIndex, static_cast<int>(originals.size())));

  primal::BoundingBox<double, 2> domain({patch.getMinKnot_u(), patch.getMinKnot_v()},
                                        {patch.getMaxKnot_u(), patch.getMaxKnot_v()});
  domain.expand(1e-7);
  for(int i = 0; i < patch.getNumTrimmingCurves(); ++i)
  {
    SCOPED_TRACE(i);
    const auto& curve = patch.getTrimmingCurve(i);
    const auto& edge = originals[i];
    const bool matchingParameters =
      checkSplineParameters && edge.curve->IsKind(STANDARD_TYPE(Geom_BSplineCurve));
    if(matchingParameters)
    {
      EXPECT_NEAR(curve.getMinKnot(), edge.first, 1e-12);
      EXPECT_NEAR(curve.getMaxKnot(), edge.last, 1e-12);
    }
    constexpr int numSamples = 258;
    constexpr int samplesPerSpan = 18;
    axom::Array<double> parameters(numSamples);
    axom::numerics::linspace(curve.getMinKnot(), curve.getMaxKnot(), parameters.data(), numSamples);
    for(int k = 0; k + 1 < curve.getNumKnots(); ++k)
    {
      const double a = curve.getKnot(k), b = curve.getKnot(k + 1);
      if(b > a)
      {
        double spanSamples[samplesPerSpan];
        axom::numerics::linspace(a, b, spanSamples, samplesPerSpan);
        parameters.append(axom::ArrayView<double>(spanSamples, samplesPerSpan));
      }
    }
    for(double t : parameters)
    {
      const auto uv = curve.evaluate(t);
      EXPECT_TRUE(domain.contains(uv)) << uv << " outside " << domain;
      const auto xyz = patch.evaluate(uv[0], uv[1]);
      const gp_Pnt point(xyz[0], xyz[1], xyz[2]);
      if(matchingParameters)
      {
        const double parameter = edge.reversed ? edge.first + edge.last - t : t;
        EXPECT_LE(point.Distance(edge.curve->Value(parameter)), edge.tolerance);
      }
      GeomAPI_ProjectPointOnCurve projection(point, edge.curve, edge.first, edge.last);
      double error = std::min(point.Distance(edge.curve->Value(edge.first)),
                              point.Distance(edge.curve->Value(edge.last)));
      if(projection.NbPoints() > 0)
      {
        error = std::min(error, projection.LowerDistance());
      }
      EXPECT_LE(error, edge.tolerance);
    }
    for(bool atEnd : {false, true})
    {
      const auto uv = curve.evaluate(atEnd ? curve.getMaxKnot() : curve.getMinKnot());
      const auto xyz = patch.evaluate(uv[0], uv[1]);
      const auto expected = edge.curve->Value(atEnd != edge.reversed ? edge.last : edge.first);
      EXPECT_LE(gp_Pnt(xyz[0], xyz[1], xyz[2]).Distance(expected), edge.tolerance);
    }
    const auto end = curve.evaluate(curve.getMaxKnot());
    const auto& next = patch.getTrimmingCurve((i + 1) % patch.getNumTrimmingCurves());
    const auto start = next.evaluate(next.getMinKnot());
    EXPECT_LT(primal::squared_distance(end, start), 1e-14);
  }
}

void expectTrimGaps(const quest::STEPReader::NURBSPatch& patch,
                    axom::ArrayView<const int> wire_ids,
                    double expected_uv_gap,
                    double expected_physical_gap,
                    double eps = 1e-12)
{
  using Vector3D = primal::Vector<double, 3>;
  constexpr double source_tol = 1e-7;

  ASSERT_EQ(wire_ids.size(), patch.getNumTrimmingCurves());
  double max_squared_gap = 0.0;
  double max_physical_gap = 0.0;
  // Each test wire has four edges. Check the exported order, including
  // the closing edge of each wire, independently of the reader's grouping.
  ASSERT_EQ(wire_ids.size() % 4, 0);
  for(int first = 0; first < wire_ids.size(); first += 4)
  {
    for(int i = 0; i < 4; ++i)
    {
      EXPECT_EQ(wire_ids[first + i], first / 4);
      const auto& curve = patch.getTrimmingCurve(first + i);
      const auto& next = patch.getTrimmingCurve(first + (i + 1) % 4);
      const auto end = curve.evaluate(curve.getMaxKnot());
      const auto start = next.evaluate(next.getMinKnot());
      max_squared_gap = std::max(max_squared_gap, primal::squared_distance(end, start));
      const Vector3D gap(patch.evaluate(end[0], end[1]), patch.evaluate(start[0], start[1]));
      max_physical_gap = std::max(max_physical_gap, gap.norm());
    }
  }
  EXPECT_NEAR(std::sqrt(max_squared_gap), expected_uv_gap, eps);
  EXPECT_NEAR(max_physical_gap, expected_physical_gap, eps);
  EXPECT_LT(max_physical_gap, source_tol);
}

void expectEmptyReader(quest::STEPReader& reader)
{
  EXPECT_TRUE(reader.getPatchArray().empty());
  EXPECT_TRUE(reader.getPatchIds().empty());
  EXPECT_TRUE(reader.getTrimmingCurveWireIds(0).empty());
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
    int trims_per_patch;
    bool periodic_u;
  };
  const axom::Array<TestCase> test_cases = {{"periodic_seam_cone.step", 1, 6, true},
                                            {"tet.step", 4, 3, false},
                                            {"closed_control.step", 1, 4, false}};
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
      reader.setFileName(stepFilePath(test_case.filename));
      ASSERT_EQ(reader.read(validate), 0);
      ASSERT_EQ(reader.numPatches(), test_case.patches);
      ASSERT_EQ(reader.getPatchIds().size(), test_case.patches);
      EXPECT_FALSE(reader.getFileUnits().empty());
      const auto stats = reader.getBRepStats();
      const auto totals =
        axom::fmt::format("Mesh has {} patches with a total of {} trimming curves",
                          test_case.patches,
                          test_case.patches * test_case.trims_per_patch);
      EXPECT_NE(stats.find(totals), std::string::npos) << stats;
      EXPECT_EQ(stats.find("originally periodic in u") != std::string::npos, test_case.periodic_u)
        << stats;
      EXPECT_TRUE(reader.getBRepBoundingBox().isValid());
      for(int i = 0; i < reader.numPatches(); ++i)
      {
        EXPECT_EQ(reader.getPatchIds()[i], i);
        EXPECT_EQ(reader.patchWasOriginallyPeriodic_u(i), test_case.periodic_u);
        EXPECT_FALSE(reader.patchWasOriginallyPeriodic_v(i));
        const auto& patch = reader.getPatchArray()[i];
        EXPECT_TRUE(patch.isValidNURBS());
        expectSingleWire(reader, i, test_case.trims_per_patch);
      }
    }
    reader.setFileName(empty_file.getPath());
    EXPECT_NE(reader.read(validate), 0);
    expectEmptyReader(reader);
  }
}

TEST(quest_step_reader, restricted_pcurves_and_located_reversed_face)
{
  for(bool reversed : {false, true})
  {
    SCOPED_TRACE(reversed);
    auto face = step::makeRestrictedPcurveFace();
    gp_Trsf transform;
    transform.SetRotation(gp_Ax1(gp_Pnt(0., 0., 0.), gp_Dir(1., 0., 0.)), 0.37);
    transform.SetTranslationPart(gp_Vec(3., -2., 5.));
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
    ASSERT_EQ(reader.getPatchIds().size(), 1);
    EXPECT_EQ(reader.getPatchIds()[0], 0);
    const auto& patch = reader.getPatchArray()[0];
    ASSERT_NO_FATAL_FAILURE(expectSingleWire(reader, 0, 4));
    expectPositiveTrimWinding(patch, 0.5, 0.5, 1.5, 0.5);

    for(const auto& curve : patch.getTrimmingCurves())
    {
      for(int i = 0; i <= 8; ++i)
      {
        const auto uv =
          curve.evaluate(curve.getMinKnot() + (curve.getMaxKnot() - curve.getMinKnot()) * i / 8.);
        EXPECT_GE(uv[0], -1e-9);
        EXPECT_LE(uv[0], 1. + 1e-9);
        EXPECT_GE(uv[1], -1e-9);
        EXPECT_LE(uv[1], 1. + 1e-9);
        gp_Pnt expected(reversed ? 1. - uv[0] : uv[0], uv[1], 0.);
        expected.Transform(transform);
        const auto actual = patch.evaluate(uv[0], uv[1]);
        EXPECT_NEAR(actual[0], expected.X(), 1e-8);
        EXPECT_NEAR(actual[1], expected.Y(), 1e-8);
        EXPECT_NEAR(actual[2], expected.Z(), 1e-8);
      }
    }
    gp_Vec expectedNormal(0., 0., reversed ? -1. : 1.);
    expectedNormal.Transform(transform);
    const primal::Vector<double, 3> expected_normal {expectedNormal.X(),
                                                     expectedNormal.Y(),
                                                     expectedNormal.Z()};
    const auto normal = patch.normal(0.5, 0.5);
    EXPECT_GT(normal.dot(expected_normal), 0.);

    // Both triangulation modes must preserve the face's location and orientation.
    // The trim encloses a unit square; the untrimmed support spans [-2,3]^2.
    for(bool trimmed : {true, false})
    {
      SCOPED_TRACE(axom::fmt::format("trimmed={}", trimmed));
      mint::UnstructuredMesh<mint::SINGLE_SHAPE> mesh(3, mint::TRIANGLE);
      ASSERT_EQ(reader.getTriangleMesh(&mesh, 0.1, 0.5, false, trimmed), 0);
      ASSERT_GT(mesh.getNumberOfCells(), 0);
      const auto* patch_ids = mesh.getFieldPtr<int>("patch_index", mint::CELL_CENTERED);
      ASSERT_NE(patch_ids, nullptr);
      double area = 0.0;
      for(axom::IndexType cell = 0; cell < mesh.getNumberOfCells(); ++cell)
      {
        EXPECT_EQ(patch_ids[cell], 0);
        axom::IndexType nodes[3];
        mesh.getCellNodeIDs(cell, nodes);
        primal::Triangle<double, 3> triangle;
        for(int j = 0; j < 3; ++j)
        {
          mesh.getNode(nodes[j], triangle[j].data());
          const auto& point = triangle[j];
          const auto local = gp_Pnt(point[0], point[1], point[2]).Transformed(transform.Inverted());
          EXPECT_NEAR(local.Z(), 0.0, 1e-8);
          EXPECT_GE(local.X(), (trimmed ? 0.0 : -2.0) - 1e-8);
          EXPECT_LE(local.X(), (trimmed ? 1.0 : 3.0) + 1e-8);
          EXPECT_GE(local.Y(), (trimmed ? 0.0 : -2.0) - 1e-8);
          EXPECT_LE(local.Y(), (trimmed ? 1.0 : 3.0) + 1e-8);
        }
        EXPECT_GT(triangle.normal().dot(expected_normal), 0.0);
        area += triangle.area();
      }
      EXPECT_NEAR(area, trimmed ? 1.0 : 25.0, 1e-8);
    }
  }
}

TEST(quest_step_reader, short_pcurve_parameter_range)
{
  // A small parameter range can still describe a full unit-square boundary.
  // Open Cascade's default segmentation tolerance collapsed these trims in ABC model 00006257.
  for(double span : {1e-10, 1e-16})
  {
    SCOPED_TRACE(span);
    for(bool reversed : {false, true})
    {
      SCOPED_TRACE(reversed);
      const auto face = step::makeRestrictedPcurveFace(span);
      quest::STEPReader reader;
      TopoDS_Face sourceFace;
      ASSERT_NO_FATAL_FAILURE(roundTripFace(face, reversed, reader, sourceFace));
      const auto& patch = reader.getPatchArray()[0];
      ASSERT_EQ(patch.getNumTrimmingCurves(), 4);
      for(const auto& curve : patch.getTrimmingCurves())
      {
        EXPECT_TRUE(curve.isValidNURBS());
        EXPECT_NEAR(curve.getMinKnot(), 0., span * 1e-10);
        EXPECT_NEAR(curve.getMaxKnot(), span, span * 1e-10);
      }
      expectPositiveTrimWinding(patch, 0.5, 0.5, 1.5, 0.5);
      expectSingleWireTrimGeometry(reader, 0, sourceFace);
    }
  }
}

TEST(quest_step_reader, pcurve_endpoint_roundoff)
{
  auto face = step::makeRestrictedPcurveFace();
  // Edge ranges can extend slightly beyond a stored pcurve's knot domain.
  // Keep Open Cascade's tolerance for this roundoff, as needed by ABC model 00000108.
  for(TopExp_Explorer edges(face, TopAbs_EDGE); edges.More(); edges.Next())
  {
    double first, last;
    const auto pcurve = BRep_Tool::CurveOnSurface(TopoDS::Edge(edges.Current()), face, first, last);
    const auto spline = Handle(Geom2d_BSplineCurve)::DownCast(pcurve);
    ASSERT_FALSE(spline.IsNull());
    spline->Segment(first, last);
    spline->SetKnot(spline->NbKnots(), last - 1e-12);
  }
  quest::STEPReader reader;
  TopoDS_Face sourceFace;
  ASSERT_NO_FATAL_FAILURE(roundTripFace(face, false, reader, sourceFace));
  ASSERT_EQ(reader.getPatchArray()[0].getNumTrimmingCurves(), 4);
  expectPositiveTrimWinding(reader.getPatchArray()[0], 0.5, 0.5, 1.5, 0.5);
  expectSingleWireTrimGeometry(reader, 0, sourceFace);
}

TEST(quest_step_reader, periodic_faces_and_both_seam_occurrences)
{
  constexpr double period = 2 * std::numbers::pi;
  const auto surface = step::makeSplineCylinder(4.);
  ASSERT_TRUE(surface->IsUPeriodic());
  TopoDS_Compound compound;
  BRep_Builder builder;
  builder.MakeCompound(compound);
  for(double v : {0., 2.})
  {
    // Both source faces share one periodic surface handle.
    auto face = BRepBuilderAPI_MakeFace(surface, 0., period, v, v + 1., 1e-7).Face();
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
  ASSERT_EQ(reader.getPatchIds().size(), 2);
  for(int i = 0; i < 2; ++i)
  {
    SCOPED_TRACE(i);
    EXPECT_TRUE(reader.patchWasOriginallyPeriodic_u(i));
    EXPECT_FALSE(reader.patchWasOriginallyPeriodic_v(i));
    const auto& patch = reader.getPatchArray()[i];
    EXPECT_EQ(reader.getPatchIds()[i], i);
    ASSERT_NO_FATAL_FAILURE(expectSingleWire(reader, i, 4));
    const double centerV = 2. * i + 0.5;
    expectPositiveTrimWinding(patch, 0.5 * period, centerV, 0.5 * period, centerV + 1.);
    int lowSeams = 0;
    int highSeams = 0;
    for(const auto& curve : patch.getTrimmingCurves())
    {
      const auto a = curve.evaluate(curve.getMinKnot());
      const auto b = curve.evaluate(curve.getMaxKnot());
      lowSeams += std::abs(a[0]) < 1e-8 && std::abs(b[0]) < 1e-8;
      highSeams += std::abs(a[0] - period) < 1e-8 && std::abs(b[0] - period) < 1e-8;
    }
    EXPECT_EQ(lowSeams, 1);
    EXPECT_EQ(highSeams, 1);
    const auto low = patch.evaluate(patch.getMinKnot_u(), centerV);
    const auto high = patch.evaluate(patch.getMaxKnot_u(), centerV);
    EXPECT_NEAR(primal::squared_distance(low, high), 0., 1e-16);
    const auto center = patch.evaluate(0.5 * period, centerV);
    const auto normal = patch.normal(0.5 * period, centerV);
    const double radialDot = center[0] * normal[0] + center[1] * normal[1];
    EXPECT_GT((i == 0 ? 1. : -1.) * radialDot, 0.);
  }
}

TEST(quest_step_reader, wrapped_periodic_cylinder)
{
  constexpr double period = 2 * std::numbers::pi;
  struct TestCase
  {
    double radius;
    axom::Array<double> rimKnots;
  };
  // A short arc on a small cylinder exercises the projection's distance limit.
  const axom::Array<TestCase> cases = {{2., {0.37, 0.37 + period}},
                                       {2., {0.37, 0.37 + period / 2, 0.37 + period}},
                                       {0.00125, {1.454, std::numbers::pi / 2, 1.454 + period}}};
  for(const auto& testCase : cases)
  {
    const auto& rimKnots = testCase.rimKnots;
    const int rimSegments = static_cast<int>(rimKnots.size()) - 1;
    SCOPED_TRACE(axom::fmt::format("radius={} rimSegments={}", testCase.radius, rimSegments));
    for(bool reversed : {false, true})
    {
      SCOPED_TRACE(reversed);
      const auto face = step::makeWrappedCylinder(testCase.radius, rimKnots.view());
      quest::STEPReader reader;
      TopoDS_Face sourceFace;
      ASSERT_NO_FATAL_FAILURE(roundTripFace(face, reversed, reader, sourceFace));
      ASSERT_NO_FATAL_FAILURE(expectWrappedCylinder(sourceFace));
      EXPECT_TRUE(reader.patchWasOriginallyPeriodic_u(0));
      EXPECT_FALSE(reader.patchWasOriginallyPeriodic_v(0));
      ASSERT_EQ(reader.getPatchArray()[0].getNumTrimmingCurves(), rimSegments + 3);
      expectSingleWireTrimGeometry(reader, 0, sourceFace);
    }
  }
}

TEST(quest_step_reader, wrapped_periodic_lines_and_ellipses)
{
  struct TestCase
  {
    int ellipseSegments;
    double fileTolerance;
  };
  // With no ellipse segments, two straight edges form a step in the rim.
  // The ellipse cases cover both tight source tolerances and accepted projections.
  const axom::Array<TestCase> cases = {{0, 1e-7}, {1, 1e-7}, {1, 1e-5}, {2, 1e-5}};
  for(const auto& testCase : cases)
  {
    SCOPED_TRACE(axom::fmt::format("ellipseSegments={} tolerance={}",
                                   testCase.ellipseSegments,
                                   testCase.fileTolerance));
    for(bool reversed : {false, true})
    {
      SCOPED_TRACE(reversed);
      const int ellipseSegments = testCase.ellipseSegments;
      TopoDS_Face face;
      ASSERT_NO_FATAL_FAILURE(step::makeCylinderWithAnalyticRims(ellipseSegments, face));
      quest::STEPReader reader;
      TopoDS_Face sourceFace;
      ASSERT_NO_FATAL_FAILURE(
        roundTripFace(face, reversed, reader, sourceFace, testCase.fileTolerance));
      ASSERT_NO_FATAL_FAILURE(expectWrappedCylinder(sourceFace));
      int lines = 0, ellipses = 0;
      for(TopExp_Explorer edges(sourceFace, TopAbs_EDGE); edges.More(); edges.Next())
      {
        double first, last;
        const auto curve = BRep_Tool::Curve(TopoDS::Edge(edges.Current()), first, last);
        ASSERT_FALSE(curve.IsNull());
        lines += curve->IsKind(STANDARD_TYPE(Geom_Line));
        ellipses += curve->IsKind(STANDARD_TYPE(Geom_Ellipse));
      }
      ASSERT_EQ(lines, ellipseSegments == 0 ? 2 : 0);
      ASSERT_EQ(ellipses, ellipseSegments);

      EXPECT_TRUE(reader.patchWasOriginallyPeriodic_u(0));
      EXPECT_FALSE(reader.patchWasOriginallyPeriodic_v(0));
      ASSERT_EQ(reader.getPatchArray()[0].getNumTrimmingCurves(),
                ellipseSegments == 0 ? 8 : ellipseSegments + 3);
      expectSingleWireTrimGeometry(reader, 0, sourceFace);
    }
  }
}

TEST(quest_step_reader, unwrap_periodic_spline_without_refinement)
{
  for(bool periodic_u : {true, false})
  {
    SCOPED_TRACE(periodic_u);
    const auto surface = step::makeSplineCylinder(2.);
    if(!periodic_u)
    {
      surface->ExchangeUV();
    }
    const auto source = BRepBuilderAPI_MakeFace(surface, 0.25, 1.25, 0.25, 1.25, 1e-7).Face();
    quest::internal::NurbsConversion conversion(source);
    const auto face = TopoDS::Face(conversion.convertedShape(source));
    const auto spline = Handle(Geom_BSplineSurface)::DownCast(BRep_Tool::Surface(face));
    ASSERT_FALSE(spline.IsNull());

    // Shift one converted pcurve after import, since STEP transfer can heal the gap.
    // Its 3D image is unchanged, but its UV endpoints no longer meet its neighbors.
    TopExp_Explorer edges(face, TopAbs_EDGE);
    ASSERT_TRUE(edges.More());
    double first, last;
    const auto curve = BRep_Tool::CurveOnSurface(TopoDS::Edge(edges.Current()), face, first, last);
    ASSERT_FALSE(curve.IsNull());
    curve->Translate(periodic_u ? gp_Vec2d(2 * spline->UPeriod(), 0.)
                                : gp_Vec2d(0., -2 * spline->VPeriod()));

    const auto trims = conversion.collectPcurves(0, source, face, spline);
    ASSERT_EQ(trims.size(), 4);
    for(int i = 0; i < trims.size(); ++i)
    {
      EXPECT_LT(trims[i].end().Distance(trims[(i + 1) % trims.size()].start()), 1e-7);
    }
  }
}

// Exercise seam crossings in U and V, on translated domains and reversed faces.
TEST(quest_step_reader, periodic_bspline_seam_crossing)
{
  constexpr double period = 2 * std::numbers::pi;
  for(bool periodic_u : {true, false})
  {
    for(bool reversed : {false, true})
    {
      for(double seam : {-period, 2 * period})
      {
        SCOPED_TRACE(
          axom::fmt::format("periodic_u={} reversed={} seam={}", periodic_u, reversed, seam));
        const auto surface = step::makeSplineCylinder(2.);
        if(!periodic_u)
        {
          surface->ExchangeUV();
        }
        const double u0 = periodic_u ? seam - 0.25 : 0.25;
        const double u1 = periodic_u ? seam + 0.25 : 1.25;
        const double v0 = periodic_u ? 0.25 : seam - 0.25;
        const double v1 = periodic_u ? 1.25 : seam + 0.25;
        auto face = BRepBuilderAPI_MakeFace(surface, u0, u1, v0, v1, 1e-7).Face();
        if(reversed)
        {
          face.Reverse();
        }
        fs::TempFile file("axom_step_seam_", "step");
        ASSERT_NO_FATAL_FAILURE(writeStepFile(face, file.getPath()));
        quest::STEPReader reader;
        const auto messages = readWithDiagnostics(reader, file.getPath(), true);
        expectNoUVDiagnostics(messages);
        ASSERT_EQ(reader.numPatches(), 1);
        ASSERT_EQ(reader.getPatchIds().size(), 1);
        EXPECT_EQ(reader.getPatchIds()[0], 0);
        EXPECT_EQ(reader.patchWasOriginallyPeriodic_u(0), periodic_u);
        EXPECT_EQ(reader.patchWasOriginallyPeriodic_v(0), !periodic_u);
        const auto& patch = reader.getPatchArray()[0];
        ASSERT_NO_FATAL_FAILURE(expectSingleWire(reader, 0, 4));
        primal::BoundingBox<double, 2> trimBounds;
        primal::BoundingBox<double, 2> domain({patch.getMinKnot_u(), patch.getMinKnot_v()},
                                              {patch.getMaxKnot_u(), patch.getMaxKnot_v()});
        domain.expand(1e-8);
        for(const auto& curve : patch.getTrimmingCurves())
        {
          constexpr int numSamples = 129;
          double parameters[numSamples];
          axom::numerics::linspace(curve.getMinKnot(), curve.getMaxKnot(), parameters, numSamples);
          for(double t : parameters)
          {
            const auto uv = curve.evaluate(t);
            trimBounds.addPoint(uv);
            EXPECT_TRUE(domain.contains(uv)) << uv << " outside " << domain;
            const auto actual = patch.evaluate(uv[0], uv[1]);
            const double source_u =
              reversed ? patch.getMinKnot_u() + patch.getMaxKnot_u() - uv[0] : uv[0];
            const auto expected = surface->Value(source_u, uv[1]);
            EXPECT_NEAR(actual[0], expected.X(), 1e-8);
            EXPECT_NEAR(actual[1], expected.Y(), 1e-8);
            EXPECT_NEAR(actual[2], expected.Z(), 1e-8);
            EXPECT_GT(actual[0], 1.8);
            EXPECT_GE(actual[2], 0.25 - 1e-8);
            EXPECT_LE(actual[2], 1.25 + 1e-8);
          }
        }
        const auto center = trimBounds.getCentroid();
        expectPositiveTrimWinding(patch,
                                  center[0],
                                  center[1],
                                  periodic_u ? center[0] : trimBounds.getMax()[0] + 0.25,
                                  periodic_u ? trimBounds.getMax()[1] + 0.25 : center[1]);
      }
    }
  }
}

TEST(quest_step_reader, periodic_bspline_hole_crossing_seam)
{
  constexpr double tolerance = 1e-10;
  for(bool periodic_u : {true, false})
  {
    auto face = step::makeCylinderWithSeamCrossingHole(periodic_u);
    ASSERT_TRUE(BRepLib::BuildCurves3d(face, tolerance));
    for(bool reversed : {false, true})
    {
      SCOPED_TRACE(axom::fmt::format("periodic_u={} reversed={}", periodic_u, reversed));
      quest::STEPReader reader;
      TopoDS_Face sourceFace;
      ASSERT_NO_FATAL_FAILURE(roundTripFace(face, reversed, reader, sourceFace));
      ASSERT_TRUE(BRepCheck_Analyzer(sourceFace).IsValid());
      EXPECT_EQ(reader.patchWasOriginallyPeriodic_u(0), periodic_u);
      EXPECT_EQ(reader.patchWasOriginallyPeriodic_v(0), !periodic_u);

      const auto& patch = reader.getPatchArray()[0];
      ASSERT_EQ(patch.getNumTrimmingCurves(), 8);
      expectTrimGaps(patch, reader.getTrimmingCurveWireIds(0), 0., 0., tolerance);

      // Both wires can close even if the hole has shifted by a whole period.
      // Check material and hole winding on both sides of the original seam.
      const double seam = periodic_u ? (patch.getMinKnot_u() + patch.getMaxKnot_u()) * .5
                                     : (patch.getMinKnot_v() + patch.getMaxKnot_v()) * .5;
      for(double side : {-1., 1.})
      {
        const double material = seam + side * 1.5;
        const double hole = seam + side * .5;
        if(periodic_u)
        {
          expectPositiveTrimWinding(patch, material, 1., hole, 1.);
        }
        else
        {
          expectPositiveTrimWinding(patch, 1., material, 1., hole);
        }
      }
    }
  }
}

TEST(quest_step_reader, periodic_bspline_multiple_turns)
{
  constexpr double period = 2 * std::numbers::pi;
  struct TestCase
  {
    bool periodic_u, periodic_v, rational;
    double turns;
  };
  const axom::Array<TestCase> cases = {{true, false, true, 2.25},
                                       {true, false, true, 20.25},
                                       {false, true, true, 2.25},
                                       {false, true, true, 20.25},
                                       {true, true, true, 2.25},
                                       {true, false, false, 2.25}};
  for(const auto& testCase : cases)
  {
    const auto [periodic_u, periodic_v, rational, turns] = testCase;
    for(bool reversed : {false, true})
    {
      SCOPED_TRACE(axom::fmt::format("periodic_u={} periodic_v={} rational={} reversed={} turns={}",
                                     periodic_u,
                                     periodic_v,
                                     rational,
                                     reversed,
                                     turns));
      const double start = reversed ? 2 * period - 0.3 : -period - 0.3;
      auto [face, numEdges] =
        step::makeMultiTurnStrip(periodic_u, periodic_v, rational, turns, start);
      ASSERT_TRUE(BRepLib::BuildCurves3d(face, 1e-10));
      quest::STEPReader reader;
      TopoDS_Face sourceFace;
      ASSERT_NO_FATAL_FAILURE(roundTripFace(face, reversed, reader, sourceFace));
      ASSERT_TRUE(BRepCheck_Analyzer(sourceFace).IsValid());
      EXPECT_EQ(reader.patchWasOriginallyPeriodic_u(0), periodic_u);
      EXPECT_EQ(reader.patchWasOriginallyPeriodic_v(0), periodic_v);
      const auto& patch = reader.getPatchArray()[0];
      EXPECT_EQ(patch.isRational(), rational);
      ASSERT_EQ(patch.getNumTrimmingCurves(), numEdges);
      EXPECT_GT(periodic_u ? patch.getMaxKnot_u() - patch.getMinKnot_u()
                           : patch.getMaxKnot_v() - patch.getMinKnot_v(),
                2 * period);
      expectSingleWireTrimGeometry(reader, 0, sourceFace);
    }
  }
}

TEST(quest_step_reader, converted_periodic_cylinder_pcurves)
{
  for(bool reversed : {false, true})
  {
    SCOPED_TRACE(reversed);
    // Two turns starting at U=0 make OCCT return an already-periodic spline.
    // Its converted pcurves need the same checks as surfaces we make periodic.
    const auto face = step::makeSpiralCylinderFace(8);
    quest::STEPReader reader;
    TopoDS_Face sourceFace;
    ASSERT_NO_FATAL_FAILURE(roundTripFace(face, reversed, reader, sourceFace));
    ASSERT_TRUE(BRepCheck_Analyzer(sourceFace).IsValid());
    EXPECT_TRUE(reader.patchWasOriginallyPeriodic_u(0));
    ASSERT_EQ(reader.getPatchArray()[0].getNumTrimmingCurves(), 4);
    expectSingleWireTrimGeometry(reader, 0, sourceFace, true);
  }
}

TEST(quest_step_reader, periodic_cylinder_projection_across_multiple_turns)
{
  struct TestCase
  {
    int spans;
    double radius, start;
  };
  // The smaller cylinder also needs a fit tighter than Precision::Confusion().
  const axom::Array<TestCase> cases = {{13, .02, .37}, {21, .02, .37}, {13, .003175, 0.}};
  for(const auto& [spans, radius, start] : cases)
  {
    for(bool reversed : {false, true})
    {
      SCOPED_TRACE(axom::fmt::format("spans={} radius={} reversed={}", spans, radius, reversed));
      // Successive projected pieces must stay in the same unwrapped UV chart,
      // even when joining them requires a shift of more than one period.
      const auto face = step::makeSpiralCylinderFace(spans, radius, start);
      quest::STEPReader reader;
      TopoDS_Face sourceFace;
      ASSERT_NO_FATAL_FAILURE(roundTripFace(face, reversed, reader, sourceFace));
      ASSERT_TRUE(BRepCheck_Analyzer(sourceFace).IsValid());
      EXPECT_TRUE(reader.patchWasOriginallyPeriodic_u(0));
      const auto& patch = reader.getPatchArray()[0];
      EXPECT_GT(patch.getMaxKnot_u() - patch.getMinKnot_u(), 3 * 2 * std::numbers::pi);
      ASSERT_EQ(patch.getNumTrimmingCurves(), 4);
      expectSingleWireTrimGeometry(reader, 0, sourceFace, true);
    }
  }
}

TEST(quest_step_reader, periodic_analytic_cone)
{
  for(bool reversed : {false, true})
  {
    SCOPED_TRACE(reversed);
    TopoDS_Face face;
    ASSERT_NO_FATAL_FAILURE(step::makeConeWithSplitRims(face));
    ASSERT_TRUE(BRepCheck_Analyzer(face).IsValid());
    quest::STEPReader reader;
    TopoDS_Face sourceFace;
    ASSERT_NO_FATAL_FAILURE(roundTripFace(face, reversed, reader, sourceFace));
    ASSERT_EQ(reader.getPatchIds().size(), 1);
    EXPECT_EQ(reader.getPatchIds()[0], 0);
    EXPECT_TRUE(reader.patchWasOriginallyPeriodic_u(0));
    EXPECT_FALSE(reader.patchWasOriginallyPeriodic_v(0));
    ASSERT_EQ(reader.getPatchArray()[0].getNumTrimmingCurves(), 6);
    expectSingleWireTrimGeometry(reader, 0, sourceFace);
  }
}

TEST(quest_step_reader, conical_ring_with_offset_rims)
{
  // As in ABC model 00010323, both circles start away from the cone's seam.
  // STEP import splits them at the seam and adds a short linear B-spline edge.
  // If its pcurve lands on the wrong side of the seam, projection can miss
  // the edge. The distance check must still compare samples to the endpoints.
  constexpr double period = 2 * std::numbers::pi;
  for(double bottomStart : {0.25 * period, 0.5 * period})
  {
    for(bool reversed : {false, true})
    {
      SCOPED_TRACE(axom::fmt::format("bottomStart={} reversed={}", bottomStart, reversed));
      TopoDS_Face face;
      ASSERT_NO_FATAL_FAILURE(step::makeConicalRing(bottomStart, face));
      quest::STEPReader reader;
      TopoDS_Face sourceFace;
      ASSERT_NO_FATAL_FAILURE(roundTripFace(face, reversed, reader, sourceFace));
      ASSERT_TRUE(BRepCheck_Analyzer(sourceFace).IsValid());
      EXPECT_TRUE(reader.patchWasOriginallyPeriodic_u(0));
      EXPECT_FALSE(reader.patchWasOriginallyPeriodic_v(0));
      expectSingleWireTrimGeometry(reader, 0, sourceFace);
    }
  }
}

TEST(quest_step_reader, plate_periodic_wire)
{
  // The 3D spline on this rim misses the cylinder by slightly more than its edge tolerance. 
  // Keeping its converted pcurve left a gap of 0.027 in u.
  constexpr int index = 1133;
  TopoDS_Face source;
  ASSERT_NO_FATAL_FAILURE(readReferenceFace(stepFilePath("plate.step"), source, index, 1000.));
  quest::internal::NurbsConversion conversion(source);
  const auto face = TopoDS::Face(conversion.convertedShape(source));
  const auto surface = Handle(Geom_BSplineSurface)::DownCast(BRep_Tool::Surface(face));
  ASSERT_FALSE(surface.IsNull());
  ASSERT_TRUE(surface->IsUPeriodic());
  const auto trims = conversion.collectPcurves(index, source, face, surface);
  ASSERT_EQ(trims.size(), 9);

  // Compare in source traversal order, before STEPReader reverses the face.
  source.Orientation(TopAbs_FORWARD);
  TopExp_Explorer wires(source, TopAbs_WIRE);
  ASSERT_TRUE(wires.More());
  BRepTools_WireExplorer edges(TopoDS::Wire(wires.Current()), source);
  for(int i = 0; i < trims.size(); ++i, edges.Next())
  {
    SCOPED_TRACE(i);
    ASSERT_TRUE(edges.More());
    const auto end = trims[i].end();
    EXPECT_LT(end.Distance(trims[(i + 1) % trims.size()].start()), 1e-7);
    double first, last;
    const auto curve = BRep_Tool::Curve(edges.Current(), first, last);
    ASSERT_FALSE(curve.IsNull());
    const auto expected =
      curve->Value(edges.Current().Orientation() == TopAbs_REVERSED ? first : last);
    EXPECT_LT(surface->Value(end.X(), end.Y()).Distance(expected), 1e-7);
  }
}

TEST(quest_step_reader, solid56_periodic_face26)
{
  // Gmsh benchmarks/step/Solid_56.step at af3c98576c3d09637b4b6c85f32d7025ea1aa6b8.
  const auto path = stepFilePath("Solid_56.step");
  if(!fs::pathExists(path))
  {
    GTEST_SKIP() << "Solid_56.step is not available in AXOM_DATA_DIR";
  }
  TopoDS_Face sourceFace;
  ASSERT_NO_FATAL_FAILURE(readReferenceFace(path, sourceFace, 26));
  quest::STEPReader reader;
  reader.setFileName(path);
  int status = -1;
  ASSERT_NO_THROW(status = reader.read(false));
  ASSERT_EQ(status, 0);
  ASSERT_EQ(reader.numPatches(), 48);
  ASSERT_EQ(reader.getPatchIds().size(), 48);
  ASSERT_EQ(reader.getPatchIds()[26], 26);
  EXPECT_TRUE(reader.patchWasOriginallyPeriodic_u(26));
  ASSERT_EQ(reader.getPatchArray()[26].getNumTrimmingCurves(), 8);
  expectSingleWireTrimGeometry(reader, 26, sourceFace);
}

TEST(quest_step_reader, stored_periodic_cone_fixtures)
{
  using Vector3D = primal::Vector<double, 3>;
  constexpr double geom_tol = 1e-7;

  // The same wavy conical region, with shifted and native seam cuts.
  for(const char* filename : {"periodic_seam_cone.step", "fixed_seam_offset_cone.step"})
  {
    SCOPED_TRACE(filename);
    const auto path = stepFilePath(filename);
    ASSERT_TRUE(fs::pathExists(path)) << "Missing STEP regression fixture: " << path;
    // Load the source model separately, before Axom's NURBS conversion,
    // and use its 3D edges and tolerances as references for the exported trims below.
    STEPControl_Reader reference;
    ASSERT_NO_FATAL_FAILURE(readStepReference(path, reference));
    ASSERT_TRUE(BRepCheck_Analyzer(reference.OneShape()).IsValid());
    TopExp_Explorer face_exp(reference.OneShape(), TopAbs_FACE);
    ASSERT_TRUE(face_exp.More());
    const auto source_face = TopoDS::Face(face_exp.Current());
    face_exp.Next();
    ASSERT_FALSE(face_exp.More());

    // Both validation modes must preserve the six trim occurrences and their geometry.
    for(bool validate : {false, true})
    {
      SCOPED_TRACE(validate);
      quest::STEPReader reader;
      const auto messages = readWithDiagnostics(reader, path, validate);
      expectNoUVDiagnostics(messages);
      ASSERT_EQ(reader.numPatches(), 1);
      ASSERT_EQ(reader.getPatchIds().size(), 1);
      EXPECT_EQ(reader.getPatchIds()[0], 0);
      EXPECT_TRUE(reader.patchWasOriginallyPeriodic_u(0));
      EXPECT_FALSE(reader.patchWasOriginallyPeriodic_v(0));
      const auto& patch = reader.getPatchArray()[0];
      EXPECT_TRUE(patch.isValidNURBS());
      ASSERT_EQ(patch.getNumTrimmingCurves(), 6);
      // Compare in physical space because the rational patch's U parameter
      // differs from the source cone's angle.
      expectSingleWireTrimGeometry(reader, 0, source_face);
      const double u = (patch.getMinKnot_u() + patch.getMaxKnot_u()) * 0.5;
      const double v = (patch.getMinKnot_v() + patch.getMaxKnot_v()) * 0.5;
      expectPositiveTrimWinding(patch, u, v, u, patch.getMaxKnot_v() + 0.25);
      // The cone has radius 3 at z=0, half-angle 0.35, and an outward normal.
      const auto point = patch.evaluate(u, v);
      const Vector3D radial {point[0], point[1], 0.0};
      EXPECT_NEAR(radial.norm(), 3.0 + point[2] * std::tan(0.35), geom_tol);
      EXPECT_GT(radial.dot(patch.normal(u, v)), 0.0);
    }
  }
}

TEST(quest_step_reader, stored_full_period_trim_fixtures)
{
  // Each fixture contains two faces, taken from ABC models 8173 and 7873.
  // STEP import places each full-period trim's start about 1e-10 from the seam.
  // Open Cascade's conversion throws on the first face of each file and crashes on the second.
  struct TestCase
  {
    const char* filename;
    bool periodic_u;
    bool edges_on_surface;
  };
  // Each cylindrical face has a rim edge 8.8e-4 mm from the cylinder, beyond its
  // tolerance of 8.7e-4 mm. Skip the edge-distance check for these faces.
  for(const auto& test_case : {TestCase {"full_period_spline_trim.step", false, true},
                               TestCase {"full_period_cylinder_trim.step", true, false}})
  {
    SCOPED_TRACE(test_case.filename);
    const auto path = stepFilePath(test_case.filename);
    ASSERT_TRUE(fs::pathExists(path)) << "Missing STEP regression fixture: " << path;
    // The models are in metres. Keep that unit for the reference, as STEPReader does.
    STEPControl_Reader reference;
    ASSERT_NO_FATAL_FAILURE(readStepReference(path, reference, 1000.));
    TopExp_Explorer face_exp(reference.OneShape(), TopAbs_FACE);

    quest::STEPReader reader;
    const auto messages = readWithDiagnostics(reader, path, true);
    expectNoUVDiagnostics(messages);
    EXPECT_EQ(reader.getFileUnits(), "m");
    ASSERT_EQ(reader.numPatches(), 2);
    for(int i = 0; i < 2; ++i, face_exp.Next())
    {
      SCOPED_TRACE(i);
      ASSERT_TRUE(face_exp.More());
      const auto source_face = TopoDS::Face(face_exp.Current());
      const auto wrapper =
        Handle(Geom_RectangularTrimmedSurface)::DownCast(BRep_Tool::Surface(source_face));
      ASSERT_FALSE(wrapper.IsNull());
      EXPECT_EQ(reader.patchWasOriginallyPeriodic_u(i), test_case.periodic_u);
      EXPECT_EQ(reader.patchWasOriginallyPeriodic_v(i), !test_case.periodic_u);
      EXPECT_TRUE(reader.getPatchArray()[i].isValidNURBS());
      ASSERT_NO_FATAL_FAILURE(expectSingleWire(reader, i, 5));
      if(test_case.edges_on_surface)
      {
        expectSingleWireTrimGeometry(reader, i, source_face);
      }
    }
  }
}

TEST(quest_step_reader, stored_periodic_segment_fixture)
{
  // This face from ABC model 8333 is periodic in v, with degree 3 and end knots
  // of multiplicity 2. When Geom_BSplineSurface::Segment opens this surface,
  // it can read past the pole array and produce different control points on each run.
  const auto path = stepFilePath("periodic_segment_spline.step");
  ASSERT_TRUE(fs::pathExists(path)) << "Missing STEP regression fixture: " << path;
  // The model is in metres. Keep that unit for the reference, as STEPReader does.
  STEPControl_Reader reference;
  ASSERT_NO_FATAL_FAILURE(readStepReference(path, reference, 1000.));
  TopExp_Explorer face_exp(reference.OneShape(), TopAbs_FACE);
  ASSERT_TRUE(face_exp.More());
  const auto source_face = TopoDS::Face(face_exp.Current());
  ASSERT_EQ(source_face.Orientation(), TopAbs_FORWARD);
  const auto wrapper =
    Handle(Geom_RectangularTrimmedSurface)::DownCast(BRep_Tool::Surface(source_face));
  ASSERT_FALSE(wrapper.IsNull());
  const auto basis = Handle(Geom_BSplineSurface)::DownCast(wrapper->BasisSurface());
  ASSERT_FALSE(basis.IsNull());
  ASSERT_FALSE(basis->IsUPeriodic());
  ASSERT_TRUE(basis->IsVPeriodic());
  ASSERT_EQ(basis->VDegree(), 3);
  ASSERT_EQ(basis->VMultiplicity(1), 2);

  quest::STEPReader reader;
  const auto messages = readWithDiagnostics(reader, path, true);
  EXPECT_EQ(messages.find("not within threshold after clamping"), std::string::npos) << messages;
  expectNoUVDiagnostics(messages);
  ASSERT_EQ(reader.numPatches(), 1);
  EXPECT_FALSE(reader.patchWasOriginallyPeriodic_u(0));
  EXPECT_TRUE(reader.patchWasOriginallyPeriodic_v(0));
  const auto& patch = reader.getPatchArray()[0];
  ASSERT_TRUE(patch.isValidNURBS());

  // The patch keeps the source parameterization, so compare the two surfaces directly.
  // One trim reaches just below u = 0, where both continue the same polynomial.
  constexpr int numSamples = 9;
  axom::Array<double> us(numSamples), vs(numSamples);
  axom::numerics::linspace(patch.getMinKnot_u(), patch.getMaxKnot_u(), us.data(), numSamples);
  axom::numerics::linspace(patch.getMinKnot_v(), patch.getMaxKnot_v(), vs.data(), numSamples);
  for(double u : us)
  {
    for(double v : vs)
    {
      const auto point = patch.evaluate(u, v);
      const auto expected = basis->Value(u, v);
      EXPECT_NEAR(point[0], expected.X(), 1e-12);
      EXPECT_NEAR(point[1], expected.Y(), 1e-12);
      EXPECT_NEAR(point[2], expected.Z(), 1e-12);
    }
  }
}

TEST(quest_step_reader, stored_uv_diagnostic_fixtures)
{
  constexpr double eps = 1e-12;
  constexpr int num_samples = 129;

  // Expected values come from the fixture construction. On the gap fixture's
  // S(u,v) = (0.004u,v,0), a 2e-5 UV gap is 8e-8 in 3D, within its 1e-7 tolerance.
  struct TestCase
  {
    const char* filename;
    double scale_u;
    double max_v;
    double uv_gap;
  };
  const axom::Array<TestCase> test_cases = {{"nonperiodic_trim_excursion.step", 1.0, 1.2, 0.0},
                                            {"trim_gap.step", 0.004, 0.9, 2e-5},
                                            {"closed_control.step", 0.004, 0.9, 0.0}};

  for(const auto& test_case : test_cases)
  {
    SCOPED_TRACE(test_case.filename);
    const auto path = stepFilePath(test_case.filename);
    ASSERT_TRUE(fs::pathExists(path)) << "Missing STEP regression fixture: " << path;
    // Confirm that Open Cascade accepts the source BRep. Axom's exported UV containment
    // and closure checks must still distinguish the excursion, gap, and control.
    STEPControl_Reader reference;
    ASSERT_NO_FATAL_FAILURE(readStepReference(path, reference));
    ASSERT_TRUE(BRepCheck_Analyzer(reference.OneShape()).IsValid());

    for(bool validate : {false, true})
    {
      SCOPED_TRACE(validate);
      quest::STEPReader reader;
      const auto messages = readWithDiagnostics(reader, path, validate);
      EXPECT_EQ(messages.find("leave the exported UV domain") != std::string::npos,
                validate && test_case.max_v > 1.0)
        << messages;
      EXPECT_EQ(messages.find("UV endpoint gap") != std::string::npos, validate && test_case.uv_gap > 0.0)
        << messages;
      ASSERT_EQ(reader.numPatches(), 1);
      ASSERT_EQ(reader.getPatchIds().size(), 1);
      EXPECT_EQ(reader.getPatchIds()[0], 0);
      EXPECT_FALSE(reader.patchWasOriginallyPeriodic_u(0));
      EXPECT_FALSE(reader.patchWasOriginallyPeriodic_v(0));
      const auto& patch = reader.getPatchArray()[0];
      EXPECT_TRUE(patch.isValidNURBS());
      ASSERT_EQ(patch.getNumTrimmingCurves(), 4);
      const auto wire_ids = reader.getTrimmingCurveWireIds(0);
      EXPECT_DOUBLE_EQ(patch.getMinKnot_u(), 0.0);
      EXPECT_DOUBLE_EQ(patch.getMaxKnot_u(), 1.0);
      EXPECT_DOUBLE_EQ(patch.getMinKnot_v(), 0.0);
      EXPECT_DOUBLE_EQ(patch.getMaxKnot_v(), 1.0);
      for(double u : {0.0, 0.5, 1.0})
      {
        for(double v : {0.0, 0.5, 1.0})
        {
          const auto point = patch.evaluate(u, v);
          EXPECT_NEAR(point[0], test_case.scale_u * u, eps);
          EXPECT_NEAR(point[1], v, eps);
          EXPECT_NEAR(point[2], 0.0, eps);
        }
      }

      // Validation must preserve the excursion and gap. All trim endpoints lie inside
      // the patch domain, including those of the bowed trim.
      const primal::BoundingBox<double, 2> domain({0.0, 0.0}, {1.0, 1.0});
      double max_v = 0.0;
      axom::Array<double> parameters(num_samples);
      for(const auto& curve : patch.getTrimmingCurves())
      {
        EXPECT_TRUE(curve.isValidNURBS());
        EXPECT_TRUE(domain.contains(curve.evaluate(curve.getMinKnot())));
        EXPECT_TRUE(domain.contains(curve.evaluate(curve.getMaxKnot())));
        axom::numerics::linspace(curve.getMinKnot(), curve.getMaxKnot(), parameters.data(), num_samples);
        for(double t : parameters)
        {
          max_v = std::max(max_v, curve.evaluate(t)[1]);
        }
      }
      EXPECT_NEAR(max_v, test_case.max_v, eps);
      expectTrimGaps(patch, wire_ids, test_case.uv_gap, test_case.scale_u * test_case.uv_gap);
    }
  }
}

TEST(quest_step_reader, exported_uv_domain_diagnostics)
{
  for(bool reversed : {false, true})
  {
    // Both curves have control points outside [0,1]^2. Only the second curve leaves it.
    for(double topControlV : {1.1, 1.6})
    {
      SCOPED_TRACE(axom::fmt::format("reversed={} topControlV={}", reversed, topControlV));
      auto face = step::makeTrimDiagnosticFace(topControlV, 0.);
      if(reversed)
      {
        face.Reverse();
      }
      fs::TempFile file("axom_step_uv_domain_", "step");
      ASSERT_NO_FATAL_FAILURE(writeStepFile(face, file.getPath()));
      for(bool validate : {false, true})
      {
        SCOPED_TRACE(validate);
        quest::STEPReader reader;
        const auto messages = readWithDiagnostics(reader, file.getPath(), validate);
        EXPECT_EQ(messages.find("leave the exported UV domain") != std::string::npos,
                  validate && topControlV == 1.6)
          << messages;
        EXPECT_EQ(messages.find("UV endpoint gap"), std::string::npos) << messages;
        ASSERT_EQ(reader.numPatches(), 1);
        const auto& patch = reader.getPatchArray()[0];
        ASSERT_EQ(patch.getNumTrimmingCurves(), 4);
        EXPECT_EQ(patch.getMinKnot_v(), 0.);
        EXPECT_EQ(patch.getMaxKnot_v(), 1.);
        primal::BoundingBox<double, 2> domain({0., 0.}, {1., 1.});
        double maxV = 0.;
        for(const auto& curve : patch.getTrimmingCurves())
        {
          EXPECT_TRUE(domain.contains(curve.evaluate(curve.getMinKnot())));
          EXPECT_TRUE(domain.contains(curve.evaluate(curve.getMaxKnot())));
          maxV = std::max(maxV, curve.evaluate((curve.getMinKnot() + curve.getMaxKnot()) * .5)[1]);
        }
        EXPECT_NEAR(maxV, (.8 + topControlV) * .5, 1e-12);
      }
    }
  }
}

TEST(quest_step_reader, small_uv_overshoot_extends_patch)
{
  // The quadratic trim peaks between t = 0.500 and 0.501. Sampling at either
  // misses about 2e-7 in v. Find the maximum analytically from its derivative.
  constexpr double controlV = 1.2006, leftV = .8008;
  constexpr double peakT = (controlV - .8) / (2. * controlV - .8 - leftV);
  constexpr double topV = .8 + peakT * (controlV - .8);
  const auto face = step::makeTrimDiagnosticFace(controlV, 0., false, leftV);
  fs::TempFile file("axom_step_uv_overshoot_", "step");
  ASSERT_NO_FATAL_FAILURE(writeStepFile(face, file.getPath()));
  for(bool validate : {false, true})
  {
    SCOPED_TRACE(validate);
    quest::STEPReader reader;
    const auto messages = readWithDiagnostics(reader, file.getPath(), validate);
    expectNoUVDiagnostics(messages);
    ASSERT_EQ(reader.numPatches(), 1);
    const auto& patch = reader.getPatchArray()[0];
    EXPECT_TRUE(patch.isValidNURBS());
    ASSERT_EQ(patch.getNumTrimmingCurves(), 4);
    EXPECT_EQ(patch.getMinKnot_u(), 0.);
    EXPECT_EQ(patch.getMaxKnot_u(), 1.);
    EXPECT_EQ(patch.getMinKnot_v(), 0.);
    EXPECT_NEAR(patch.getMaxKnot_v(), topV, 1e-12);
    // The extension continues S(u,v) = (0.004u,v,0).
    for(double u : {0., .5, 1.})
    {
      for(double v : {0., .5, 1., patch.getMaxKnot_v()})
      {
        const auto point = patch.evaluate(u, v);
        EXPECT_NEAR(point[0], 0.004 * u, 1e-14);
        EXPECT_NEAR(point[1], v, 1e-14);
        EXPECT_NEAR(point[2], 0., 1e-14);
      }
    }
  }
}

TEST(quest_step_reader, failed_extension_preserves_rational_patch)
{
  constexpr double topV = 1.0005;
  const auto face = step::makeTrimDiagnosticFace(2. * topV - .8, 0.);
  // Represent the same plane with denominator W(v) = 1 + 6000(1-v)^2.
  // Its cubic weights [6001, 2001, 1, 1] are positive on the original domain.
  // Extending to topV makes the third weight negative.
  const auto surface = Handle(Geom_BSplineSurface)::DownCast(BRep_Tool::Surface(face));
  ASSERT_FALSE(surface.IsNull());
  surface->IncreaseDegree(1, 3);
  for(int i = 1; i <= 2; ++i)
  {
    surface->SetWeight(i, 1, 6001.);
    surface->SetPole(i, 2, gp_Pnt(.004 * (i - 1), 6001. / 6003., 0.), 2001.);
  }

  fs::TempFile file("axom_step_rational_overshoot_", "step");
  ASSERT_NO_FATAL_FAILURE(writeStepFile(face, file.getPath()));
  for(bool validate : {false, true})
  {
    SCOPED_TRACE(validate);
    quest::STEPReader reader;
    const auto messages = readWithDiagnostics(reader, file.getPath(), validate);
    ASSERT_EQ(reader.numPatches(), 1);
    const auto& patch = reader.getPatchArray()[0];
    ASSERT_TRUE(patch.isValidNURBS()) << messages;
    EXPECT_TRUE(patch.isRational());
    EXPECT_EQ(patch.getMinKnot_v(), 0.);
    EXPECT_EQ(patch.getMaxKnot_v(), 1.);
    const auto center = patch.evaluate(.5, .5);
    EXPECT_NEAR(center[0], .002, 1e-12);
    EXPECT_NEAR(center[1], .5, 1e-12);
    ASSERT_NO_FATAL_FAILURE(expectSingleWire(reader, 0, 4));
    double maxV = 0.;
    for(const auto& curve : patch.getTrimmingCurves())
    {
      maxV = std::max(maxV, curve.evaluate((curve.getMinKnot() + curve.getMaxKnot()) * .5)[1]);
    }
    EXPECT_NEAR(maxV, topV, 1e-12);
    EXPECT_EQ(messages.find("leave the exported UV domain") != std::string::npos, validate);
  }
}

TEST(quest_step_reader, exported_uv_gap_diagnostics)
{
  for(bool reversed : {false, true})
  {
    for(bool addHole : {false, true})
    {
      for(double gap : {0., 2e-5})
      {
        SCOPED_TRACE(axom::fmt::format("reversed={} addHole={} gap={}", reversed, addHole, gap));
        auto face = step::makeTrimDiagnosticFace(.8, gap, addHole);
        ASSERT_TRUE(BRepCheck_Analyzer(face).IsValid());
        if(reversed)
        {
          face.Reverse();
        }
        fs::TempFile file("axom_step_uv_gap_", "step");
        ASSERT_NO_FATAL_FAILURE(writeStepFile(face, file.getPath()));
        STEPControl_Reader reference;
        ASSERT_NO_FATAL_FAILURE(readStepReference(file.getPath(), reference));
        ASSERT_TRUE(BRepCheck_Analyzer(reference.OneShape()).IsValid());
        for(bool validate : {false, true})
        {
          SCOPED_TRACE(validate);
          quest::STEPReader reader;
          const auto messages = readWithDiagnostics(reader, file.getPath(), validate);
          EXPECT_EQ(messages.find("UV endpoint gap") != std::string::npos, validate && gap > 0.)
            << messages;
          EXPECT_EQ(messages.find("leave the exported UV domain"), std::string::npos) << messages;
          if(validate && gap > 0.)
          {
            EXPECT_NE(messages.find(axom::fmt::format("[Patch 0 Wire {}] Exported trimming wire",
                                                      addHole ? 1 : 0)),
                      std::string::npos)
              << messages;
          }
          ASSERT_EQ(reader.numPatches(), 1);
          const auto& patch = reader.getPatchArray()[0];
          const auto wireIds = reader.getTrimmingCurveWireIds(0);
          ASSERT_EQ(patch.getNumTrimmingCurves(), addHole ? 8 : 4);
          expectTrimGaps(patch, wireIds, gap, .004 * gap);
        }
      }
    }
  }
}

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
