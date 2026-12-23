// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/quest/io/STEPReader.hpp"
#include "axom/quest/io/internal/STEPReaderSurface.hpp"
#include "axom/quest/interface/internal/QuestHelpers.hpp"

#ifndef AXOM_USE_OPENCASCADE
  #error STEPReader should only be included when Axom is configured with opencascade
#endif

#include "axom/slic.hpp"
#include "axom/fmt.hpp"
#include "axom/core/utilities/Units.hpp"

#include "opencascade/BRep_Tool.hxx"
#include "opencascade/BRepAdaptor_Curve.hxx"
#include "opencascade/BRepBuilderAPI_MakeFace.hxx"
#include "opencascade/BRepBuilderAPI_NurbsConvert.hxx"
#include "opencascade/BRepCheck_Analyzer.hxx"
#include "opencascade/BRepCheck_Face.hxx"
#include "opencascade/BRepMesh_IncrementalMesh.hxx"
#include "opencascade/BRepTools.hxx"
#include "opencascade/BRepTools_WireExplorer.hxx"
#include "opencascade/BRepBndLib.hxx"
#include "opencascade/Geom_BSplineSurface.hxx"
#include "opencascade/Geom_RectangularTrimmedSurface.hxx"
#include "opencascade/Geom_Surface.hxx"
#include "opencascade/Geom2d_BSplineCurve.hxx"
#include "opencascade/Geom2d_Curve.hxx"
#include "opencascade/Geom2dConvert.hxx"
#include "opencascade/GeomAbs_CurveType.hxx"
#include "opencascade/Interface_Static.hxx"
#include "opencascade/Poly_Triangulation.hxx"
#include "opencascade/Precision.hxx"
#include "opencascade/Standard_Failure.hxx"
#include "opencascade/STEPControl_Reader.hxx"
#include "opencascade/TopExp_Explorer.hxx"
#include "opencascade/TopLoc_Location.hxx"
#include "opencascade/TopoDS_Edge.hxx"
#include "opencascade/TopoDS_Face.hxx"
#include "opencascade/TopoDS_Shape.hxx"
#include "opencascade/TopoDS_Wire.hxx"
#include "opencascade/TopoDS.hxx"

#include <algorithm>
#include <cmath>
#include <exception>
#include <iostream>
#include <iterator>
#include <map>
#include <memory>
#include <stdexcept>
#include <utility>

namespace axom::quest
{
namespace internal
{
/// Data recorded for one face during a read. Faces that could not be converted keep the defaults.
struct PatchData
{
  bool converted {false};
  bool wasOriginallyPeriodic_u {false};
  bool wasOriginallyPeriodic_v {false};
  bool was_reversed_u {false};
  axom::Array<bool> trimmingCurves_originallyPeriodic;
};

namespace
{
constexpr int CurveDim = 2;
constexpr int SpaceDim = 3;

using NCurve = axom::primal::NURBSCurve<double, CurveDim>;
using NPatch = axom::primal::NURBSPatch<double, SpaceDim>;
using NPatchArray = axom::Array<NPatch>;

using PointType2D = axom::primal::Point<double, CurveDim>;
using PointType3D = axom::primal::Point<double, SpaceDim>;
using BBox2D = axom::primal::BoundingBox<double, CurveDim>;
using BBox3D = axom::primal::BoundingBox<double, SpaceDim>;

/// Converts a nonperiodic Open Cascade surface to a NURBSPatch.
NPatch toAxomPatch(const opencascade::handle<Geom_BSplineSurface>& surface)
{
  SLIC_ERROR_IF(surface->IsUPeriodic() || surface->IsVPeriodic(),
                "Axom's NURBSPatch only supports non-periodic patches");

  const int nu = surface->NbUPoles();
  const int nv = surface->NbVPoles();
  axom::Array<PointType3D, 2> points(axom::ArrayOptions::Uninitialized {}, nu, nv);
  for(int i = 0; i < nu; ++i)
  {
    for(int j = 0; j < nv; ++j)
    {
      const auto& pole = surface->Pole(i + 1, j + 1);
      points(i, j) = PointType3D {pole.X(), pole.Y(), pole.Z()};
    }
  }

  const auto uknots = copyKnotSequence(surface->UKnotSequence());
  const auto vknots = copyKnotSequence(surface->VKnotSequence());
  if(!surface->IsURational() && !surface->IsVRational())
  {
    return NPatch(points, uknots, vknots);
  }

  axom::Array<double, 2> weights(axom::ArrayOptions::Uninitialized {}, nu, nv);
  for(int i = 0; i < nu; ++i)
  {
    for(int j = 0; j < nv; ++j)
    {
      weights(i, j) = surface->Weight(i + 1, j + 1);
    }
  }
  return NPatch(points, weights, uknots, vknots);
}

/// Converts a nonperiodic Open Cascade parametric curve to a NURBSCurve.
NCurve toAxomCurve(const opencascade::handle<Geom2d_BSplineCurve>& curve)
{
  SLIC_ERROR_IF(curve->IsPeriodic(), "Axom's NURBSCurve only supports non-periodic curves");

  const int npts = curve->NbPoles();
  axom::Array<PointType2D> points(axom::ArrayOptions::Uninitialized {}, npts);
  for(int i = 0; i < npts; ++i)
  {
    const auto& pole = curve->Pole(i + 1);
    points[i] = PointType2D {pole.X(), pole.Y()};
  }

  const auto knots = copyKnotSequence(curve->KnotSequence());
  if(!curve->IsRational())
  {
    return NCurve(points, knots);
  }

  axom::Array<double> weights(axom::ArrayOptions::Uninitialized {}, npts);
  for(int i = 0; i < npts; ++i)
  {
    weights[i] = curve->Weight(i + 1);
  }
  return NCurve(points, weights, knots);
}

/// Warns if clamping changed the surface.
/// Clamping keeps the parameterization, so compare the two surfaces at matching parameters.
void validateClamping(int patchIndex,
                      const opencascade::handle<Geom_BSplineSurface>& clamped,
                      const opencascade::handle<Geom_BSplineSurface>& original)
{
  constexpr int numSamples = 25;
  double u0, u1, v0, v1;
  clamped->Bounds(u0, u1, v0, v1);
  axom::Array<double> us(numSamples), vs(numSamples);
  axom::numerics::linspace(u0, u1, us.data(), numSamples);
  axom::numerics::linspace(v0, v1, vs.data(), numSamples);

  double sum = 0.;
  for(double u : us)
  {
    for(double v : vs)
    {
      sum += clamped->Value(u, v).SquareDistance(original->Value(u, v));
    }
  }
  SLIC_WARNING_ROOT_IF(sum > 1e-8,
                       axom::fmt::format("[Patch {}] Patch geometry was not within threshold "
                                         "after clamping (sum of squared distances {}).",
                                         patchIndex,
                                         sum));
}
}  // namespace

/**
 * Class to read in a STEP file representing trimmed NURBS meshes using Open Cascade 
 * and convert the patches and trimming curves to Axom's NURBSPatch and NURBSCurve primitives.
 * 
 * Implementation note: Since Axom's primitives do not support periodic knots, 
 * we must convert the Open Cascade analogues to an open/clamped representation, when necessary.
 */
class StepFileProcessor
{
public:
  enum class LoadStatus
  {
    UNINITIALIZED = 0,
    SUCCESS = 1 << 0,
    FAILED_TO_READ = 1 << 1,
    FAILED_NO_SHAPES = 1 << 2,
    FAILED_TO_CONVERT = 1 << 3,
    FAILED = FAILED_TO_READ | FAILED_TO_CONVERT
  };

private:
  /// Reflect a trimming curve in u to match a u-reversed patch parameterization.
  static void reflectCurve_u(NCurve& curve, double umin, double umax)
  {
    auto& ctrl = curve.getControlPoints();
    for(int i = 0; i < ctrl.size(); ++i)
    {
      ctrl[i][0] = umin + umax - ctrl[i][0];
    }
  }

public:
  StepFileProcessor() = delete;

  StepFileProcessor(const std::string& filename, bool verbose = false) : m_verbose(verbose)
  {
    m_shape = loadStepFile(filename);
  }

  void setVerbosity(bool verbose) { m_verbose = verbose; }

  bool isLoaded() const { return m_loadStatus == LoadStatus::SUCCESS; }

  const TopoDS_Shape& getShape() const { return m_shape; }

  int numPatchesInFile() const
  {
    int count = 0;
    for(TopExp_Explorer ex(m_shape, TopAbs_FACE); ex.More(); ex.Next())
    {
      ++count;
    }
    return count;
  }

  /// Extracts data from the faces of the mesh and converts each patch to a NURBSPatch
  void extractPatches(NPatchArray& patches)
  {
    patches.resize(numPatchesInFile());
    m_patchData.resize(patches.size());

    int patchIndex = 0;
    for(TopExp_Explorer ex(m_shape, TopAbs_FACE); ex.More(); ex.Next(), ++patchIndex)
    {
      SLIC_DEBUG_ROOT_IF(m_verbose, "*** Processing patch " << patchIndex);
      const TopoDS_Face& face = TopoDS::Face(ex.Current());

      const opencascade::handle<Geom_Surface> surface = BRep_Tool::Surface(face);
      const auto splineSurface = opencascade::handle<Geom_BSplineSurface>::DownCast(surface);
      if(splineSurface.IsNull())
      {
        const std::string surfaceType = surface->DynamicType()->Name();
        SLIC_WARNING_ROOT(fmt::format("Skipping patch {} with non-BSpline surface type: '{}'",
                                      patchIndex,
                                      surfaceType));
        continue;
      }

      const auto clamped = prepareSurface(splineSurface);
      patches[patchIndex] = toAxomPatch(clamped);

      PatchData& patchData = m_patchData[patchIndex];
      patchData.converted = true;
      patchData.wasOriginallyPeriodic_u = splineSurface->IsUPeriodic();
      patchData.wasOriginallyPeriodic_v = splineSurface->IsVPeriodic();
      patchData.was_reversed_u = (face.Orientation() != TopAbs_FORWARD);

      if(patchData.wasOriginallyPeriodic_u || patchData.wasOriginallyPeriodic_v)
      {
        validateClamping(patchIndex, clamped, splineSurface);
      }

      // Apply the face orientation to the Axom patch so that normals are
      // consistent with the original B-Rep.
      if(patchData.was_reversed_u)
      {
        patches[patchIndex].reverseOrientation_u();
      }
    }
  }

  void validateBRep()
  {
    // lambda to return a string with all the (error) status problems in an entity
    auto printStatusList = [](const std::string& prefix, const BRepCheck_ListOfStatus& statusList) {
      auto statusToString = [](BRepCheck_Status st) -> std::string {
        // clang-format off
          switch(st)
          {
          case BRepCheck_NoError: return "NoError";
          case BRepCheck_InvalidPointOnCurve: return "InvalidPointOnCurve";
          case BRepCheck_InvalidPointOnCurveOnSurface: return "InvalidPointOnCurveOnSurface";
          case BRepCheck_InvalidPointOnSurface: return "InvalidPointOnSurface";
          case BRepCheck_No3DCurve: return "No3DCurve";
          case BRepCheck_Multiple3DCurve: return "Multiple3DCurve";
          case BRepCheck_Invalid3DCurve: return "Invalid3DCurve";
          case BRepCheck_NoCurveOnSurface: return "NoCurveOnSurface";
          case BRepCheck_InvalidCurveOnSurface: return "InvalidCurveOnSurface";
          case BRepCheck_InvalidCurveOnClosedSurface: return "InvalidCurveOnClosedSurface";
          case BRepCheck_InvalidSameRangeFlag: return "InvalidSameRangeFlag";
          case BRepCheck_InvalidSameParameterFlag: return "InvalidSameParameterFlag";
          case BRepCheck_InvalidDegeneratedFlag: return "InvalidDegeneratedFlag";
          case BRepCheck_FreeEdge: return "FreeEdge";
          case BRepCheck_InvalidMultiConnexity: return "InvalidMultiConnexity";
          case BRepCheck_InvalidRange: return "InvalidRange";
          case BRepCheck_EmptyWire: return "EmptyWire";
          case BRepCheck_RedundantEdge: return "RedundantEdge";
          case BRepCheck_SelfIntersectingWire: return "SelfIntersectingWire";
          case BRepCheck_NoSurface: return "NoFace";
          case BRepCheck_InvalidWire: return "InvalidWire";
          case BRepCheck_RedundantWire: return "RedundantWire";
          case BRepCheck_IntersectingWires: return "IntersectingWires";
          case BRepCheck_InvalidImbricationOfWires: return "InvalidImbricationOfWires";
          case BRepCheck_EmptyShell: return "EmptyShell";
          case BRepCheck_RedundantFace: return "RedundantFace";
          case BRepCheck_InvalidImbricationOfShells: return "InvalidImbricationOfShells";
          case BRepCheck_UnorientableShape: return "UnorientableShape";
          case BRepCheck_NotClosed: return "NotClosed";
          case BRepCheck_NotConnected: return "NotConnected";
          case BRepCheck_SubshapeNotInShape: return "SubshapeNotInShape";
          case BRepCheck_BadOrientation: return "BadOrientation";
          case BRepCheck_BadOrientationOfSubshape: return "BadOrientationOfSubshape";
          case BRepCheck_InvalidPolygonOnTriangulation: return "InvalidPolygonOnTriangulation";
          case BRepCheck_InvalidToleranceValue: return "InvalidToleranceValue";
          case BRepCheck_EnclosedRegion: return "EnclosedRegion";
          case BRepCheck_CheckFail: return "CheckFail";
          default: return "UnknownStatus";
          }
        // clang-format on
      };

      std::stringstream sstr;
      for(BRepCheck_ListIteratorOfListOfStatus it(statusList); it.More(); it.Next())
      {
        if(const BRepCheck_Status st = it.Value(); st != BRepCheck_NoError)
        {
          sstr << axom::fmt::format("  - {} ({})\n", static_cast<int>(st), statusToString(st));
        }
      }
      if(!sstr.str().empty())
      {
        SLIC_INFO_ROOT(prefix << "\n" << sstr.str());
      }
    };

    // Diagnose each face
    int patchIndex = 0;
    for(TopExp_Explorer ex(m_shape, TopAbs_FACE); ex.More(); ex.Next(), ++patchIndex)
    {
      const TopoDS_Face& F = TopoDS::Face(ex.Current());

      // Use BRepCheck_Analyzer to validate the face
      BRepCheck_Analyzer analyzer(F, true);

      const bool face_is_valid = analyzer.IsValid(F);
      if(face_is_valid)
      {
        continue;
      }

      printStatusList(axom::fmt::format("[Patch {} analyzer status]", patchIndex),
                      analyzer.Result(F)->Status());

      BRepCheck_Face fc(F);
      fc.Blind();  // run full tests
      printStatusList(axom::fmt::format("[Patch {} face check]", patchIndex), fc.Status());

      // Validate wires and edges of face F
      int wireIdx = 0;
      for(TopExp_Explorer wireExp(F, TopAbs_WIRE); wireExp.More(); wireExp.Next(), ++wireIdx)
      {
        const TopoDS_Wire& W = TopoDS::Wire(wireExp.Current());
        printStatusList(axom::fmt::format("[Patch {} Wire{} wire check]", patchIndex, wireIdx),
                        analyzer.Result(W)->Status());

        int edgeIdx = 0;
        for(TopExp_Explorer edgeExp(W, TopAbs_EDGE); edgeExp.More(); edgeExp.Next(), ++edgeIdx)
        {
          const TopoDS_Edge& E = TopoDS::Edge(edgeExp.Current());
          if(!analyzer.IsValid(E))
          {
            printStatusList(axom::fmt::format("[Patch {} Wire {} Edge {} analyzer status]",
                                              patchIndex,
                                              wireIdx,
                                              edgeIdx),
                            analyzer.Result(E)->Status());
          }
        }
      }
    }
  }

  /// Extracts data from the trimming curves of each patch and converts the curves to a NURBSCurve representation
  void extractTrimmingCurves(NPatchArray& patches, axom::Array<STEPReader::IndexArray>& wireIds)
  {
    wireIds.resize(patches.size());
    std::map<GeomAbs_CurveType, std::string> curveTypeMap = {{GeomAbs_Line, "Line"},
                                                             {GeomAbs_Circle, "Circle"},
                                                             {GeomAbs_Ellipse, "Ellipse"},
                                                             {GeomAbs_Hyperbola, "Hyperbola"},
                                                             {GeomAbs_Parabola, "Parabola"},
                                                             {GeomAbs_BezierCurve, "Bezier Curve"},
                                                             {GeomAbs_BSplineCurve, "BSpline Curve"},
                                                             {GeomAbs_OffsetCurve, "Offset Curve"},
                                                             {GeomAbs_OtherCurve, "Other Curve"}};

    int patchIndex = 0;
    for(TopExp_Explorer faceExp(m_shape, TopAbs_FACE); faceExp.More(); faceExp.Next(), ++patchIndex)
    {
      PatchData& patchData = m_patchData[patchIndex];
      if(!patchData.converted)
      {
        continue;
      }
      auto& patch = patches[patchIndex];

      const double patch_umin = patch.getMinKnot_u();
      const double patch_umax = patch.getMaxKnot_u();

      SLIC_INFO_ROOT_IF(m_verbose,
                        axom::fmt::format("[Patch {}]: BBox in parametric space: {}",
                                          patchIndex,
                                          BBox2D(PointType2D {patch_umin, patch.getMinKnot_v()},
                                                 PointType2D {patch_umax, patch.getMaxKnot_v()})));

      int wireIndex = 0;
      for(TopExp_Explorer wireExp(faceExp.Current(), TopAbs_WIRE); wireExp.More();
          wireExp.Next(), ++wireIndex)
      {
        const TopoDS_Wire& wire = TopoDS::Wire(wireExp.Current());

        int edgeIndex = 0;
        BRepTools_WireExplorer edgeExp(wire, TopoDS::Face(faceExp.Current()));
        for(; edgeExp.More(); edgeExp.Next(), ++edgeIndex)
        {
          const TopoDS_Edge& edge = TopoDS::Edge(edgeExp.Current());

          if(m_verbose)
          {
            BRepAdaptor_Curve curveAdaptor(edge);
            SLIC_INFO_ROOT(axom::fmt::format("[Patch {} Wire {} Edge {}] Curve type: '{}'",
                                             patchIndex,
                                             wireIndex,
                                             edgeIndex,
                                             curveTypeMap[curveAdaptor.GetType()]));
          }

          Standard_Real first, last;
          const opencascade::handle<Geom2d_Curve> parametricCurve =
            BRep_Tool::CurveOnSurface(edge, TopoDS::Face(faceExp.Current()), first, last);
          if(parametricCurve.IsNull())
          {
            continue;
          }

          // The converted curve is a copy, so clamping it leaves the BRep unchanged.
          const auto bsplineCurve = Geom2dConvert::CurveToBSplineCurve(parametricCurve);
          const bool wasPeriodic = bsplineCurve->IsPeriodic();
          if(wasPeriodic)
          {
            bsplineCurve->Segment(bsplineCurve->FirstParameter(), bsplineCurve->LastParameter());
          }

          auto curve = toAxomCurve(bsplineCurve);
          SLIC_ASSERT(curve.isValidNURBS());
          SLIC_ASSERT(curve.getDegree() == bsplineCurve->Degree());

          if(patchData.was_reversed_u)
          {
            reflectCurve_u(curve, patch_umin, patch_umax);
          }

          if(edge.Orientation() == TopAbs_REVERSED)
          {
            curve.reverseOrientation();
          }

          patch.addTrimmingCurve(curve);
          patchData.trimmingCurves_originallyPeriodic.push_back(wasPeriodic);
          wireIds[patchIndex].push_back(wireIndex);

          SLIC_INFO_ROOT_IF(m_verbose,
                            axom::fmt::format("[Patch {} Wire {} Edge {}] Added curve: {}",
                                              patchIndex,
                                              wireIndex,
                                              edgeIndex,
                                              curve));
        }
      }
    }
  }

  axom::ArrayView<const PatchData> getPatchData() const { return m_patchData.view(); }

  std::string getFileUnits() const { return m_fileUnits; }

private:
  /// Loads the step file \a filename from disk
  /// Uses the units from \a filename
  TopoDS_Shape loadStepFile(const std::string& filename)
  {
    STEPControl_Reader reader;

    IFSelect_ReturnStatus status = reader.ReadFile(filename.c_str());
    if(status != IFSelect_RetDone)
    {
      m_loadStatus = LoadStatus::FAILED_TO_READ;
      std::cerr << "Error: Cannot read the file." << std::endl;
      return TopoDS_Shape();
    }

    // adjust the units, as needed
    TColStd_SequenceOfAsciiString anUnitLengthNames;
    TColStd_SequenceOfAsciiString anUnitAngleNames;
    TColStd_SequenceOfAsciiString anUnitSolidAngleNames;
    reader.FileUnits(anUnitLengthNames, anUnitAngleNames, anUnitSolidAngleNames);
    if(anUnitLengthNames.Size() > 0)
    {
      const auto fileUnits = axom::utilities::getLengthUnit(anUnitLengthNames(1).ToCString());
      m_fileUnits = axom::utilities::getLengthUnitName(fileUnits);
      const auto defaultUnit =
        axom::utilities::getLengthUnit(Interface_Static::CVal("xstep.cascade.unit"));
      const double lengthUnit = axom::utilities::getConversionFactor(fileUnits, defaultUnit);
      reader.SetSystemLengthUnit(lengthUnit);
    }

    Standard_Integer numRoots = reader.NbRootsForTransfer();
    reader.TransferRoots();
    TopoDS_Shape shape = reader.OneShape();
    if(shape.IsNull())
    {
      m_loadStatus = LoadStatus::FAILED_NO_SHAPES;
      std::cerr << "Error: No shape found in the file." << std::endl;
      return TopoDS_Shape();
    }

    // Convert to NURBS
    BRepBuilderAPI_NurbsConvert converter(shape);
    TopoDS_Shape nurbsShape = converter.Shape();

    if(nurbsShape.IsNull())
    {
      m_loadStatus = LoadStatus::FAILED_TO_CONVERT;
      std::cerr << "Error: Conversion to NURBS failed." << std::endl;
      return TopoDS_Shape();
    }

    m_loadStatus = LoadStatus::SUCCESS;
    SLIC_INFO_ROOT_IF(m_verbose,
                      axom::fmt::format("Successfully read the STEP file with {} roots", numRoots));

    return nurbsShape;
  }

private:
  TopoDS_Shape m_shape;
  bool m_verbose {false};
  LoadStatus m_loadStatus {LoadStatus::UNINITIALIZED};

  std::string m_fileUnits {"mm"};

  axom::Array<PatchData> m_patchData;
};

/**
 * Utility class to assist with triangulating STEP files
 * 
 * This class uses Open Cascade's triangulation functionality to generate triangle meshes
 * Supported triangulations:
 *  - triangulateTrimmedPatches: Generate a triangulation of the entire (trimmed) mesh and return as a mint mesh
 *  - triangulateUntrimmedPatches: Generate a triangulation of the entire (trimmed) mesh and return as a mint mesh
 *  The output mesh has a field 'patch_index' that associates each triangle with the index of its original patch in the input mesh
 */
class PatchTriangulator
{
public:
  PatchTriangulator() = delete;

  PatchTriangulator(const TopoDS_Shape& shape,
                    double deflection,
                    double angularDeflection,
                    bool deflectionIsRelative)
    : m_shape(shape)
    , m_deflection(deflection)
    , m_angularDeflection(angularDeflection)
    , m_deflectionIsRelative(deflectionIsRelative)
  {
    BRepTools::Clean(shape);
    BRepMesh_IncrementalMesh mesh(m_shape, m_deflection, m_deflectionIsRelative, m_angularDeflection);

    if(!mesh.IsDone())
    {
      throw std::runtime_error("Mesh generation failed.");
    }
  }

  /// Triangulates the entire mesh as a single VTK file
  /// The association to the original patches is tracked via the patch_index field
  void triangulateTrimmedPatches(axom::mint::UnstructuredMesh<axom::mint::SINGLE_SHAPE>& output_mesh)
  {
    std::vector<int> patch_id;

    int patchIndex = 0;
    for(TopExp_Explorer faceExp(m_shape, TopAbs_FACE); faceExp.More(); faceExp.Next(), ++patchIndex)
    {
      TopoDS_Face face = TopoDS::Face(faceExp.Current());
      const bool isReversed = (face.Orientation() != TopAbs_FORWARD);

      // Create a triangulation of this patch
      TopLoc_Location loc;
      opencascade::handle<Poly_Triangulation> triangulation = BRep_Tool::Triangulation(face, loc);

      if(triangulation.IsNull())
      {
        SLIC_WARNING_ROOT(
          axom::fmt::format("Error: Triangulation could not be generated for patch {}", patchIndex));
        continue;
      }

      const int numTriangles = triangulation->NbTriangles();
      auto trsf = loc.Transformation();

      for(int i = 1; i <= numTriangles; ++i)
      {
        Poly_Triangle triangle = triangulation->Triangle(i);
        int n1, n2, n3;
        triangle.Get(n1, n2, n3);

        gp_Pnt p1 = triangulation->Node(n1).Transformed(trsf);
        gp_Pnt p2 = triangulation->Node(n2).Transformed(trsf);
        gp_Pnt p3 = triangulation->Node(n3).Transformed(trsf);

        // Ensure triangle orientation matches the oriented face normal.
        if(isReversed)
        {
          axom::utilities::swap(p2, p3);
        }

        axom::IndexType v1 = output_mesh.appendNode(p1.X(), p1.Y(), p1.Z());
        axom::IndexType v2 = output_mesh.appendNode(p2.X(), p2.Y(), p2.Z());
        axom::IndexType v3 = output_mesh.appendNode(p3.X(), p3.Y(), p3.Z());

        axom::IndexType cell[3] = {v1, v2, v3};
        output_mesh.appendCell(cell);
        patch_id.push_back(patchIndex);
      }
    }

    // Add a field to store the patch index for each cell
    auto* patchIndexField = output_mesh.createField<int>("patch_index", axom::mint::CELL_CENTERED);

    for(axom::IndexType i = 0; i < output_mesh.getNumberOfCells(); ++i)
    {
      patchIndexField[i] = patch_id[i];
    }
  }

  /// Utility function to triangulate each patch, ignoring the trimming curves, and write it to disk as as STL mesh
  void triangulateUntrimmedPatches(axom::mint::UnstructuredMesh<axom::mint::SINGLE_SHAPE>& output_mesh)
  {
    std::vector<int> patch_id;

    int patchIndex = 0;
    for(TopExp_Explorer faceExp(m_shape, TopAbs_FACE); faceExp.More(); faceExp.Next(), ++patchIndex)
    {
      TopoDS_Face face = TopoDS::Face(faceExp.Current());
      const bool isReversed = (face.Orientation() != TopAbs_FORWARD);

      // Get the underlying surface of the face
      opencascade::handle<Geom_Surface> surface = BRep_Tool::Surface(face);

      // Optionally, you can create a rectangular trimmed surface if needed
      // Here, we assume the surface is already suitable for creating a new face
      Standard_Real u1, u2, v1, v2;
      surface->Bounds(u1, u2, v1, v2);
      opencascade::handle<Geom_RectangularTrimmedSurface> untrimmedSurface =
        new Geom_RectangularTrimmedSurface(surface, u1, u2, v1, v2);

      // Create a new face from the untrimmed surface
      TopoDS_Face newFace = BRepBuilderAPI_MakeFace(untrimmedSurface, Precision::Confusion());
      newFace.Orientation(face.Orientation());

      // Mesh the new face
      BRepMesh_IncrementalMesh mesh(newFace, m_deflection, m_deflectionIsRelative, m_angularDeflection);

      // Now you can access the triangulation of the new face
      TopLoc_Location loc;
      opencascade::handle<Poly_Triangulation> triangulation = BRep_Tool::Triangulation(newFace, loc);

      if(triangulation.IsNull())
      {
        SLIC_WARNING_ROOT(
          axom::fmt::format("Error: Triangulation could not be generated for untrimmed patch {}",
                            patchIndex));
        break;
      }

      const int numTriangles = triangulation->NbTriangles();
      auto trsf = loc.Transformation();

      for(int i = 1; i <= numTriangles; ++i)
      {
        Poly_Triangle triangle = triangulation->Triangle(i);
        int n1, n2, n3;
        triangle.Get(n1, n2, n3);

        gp_Pnt p1 = triangulation->Node(n1).Transformed(trsf);
        gp_Pnt p2 = triangulation->Node(n2).Transformed(trsf);
        gp_Pnt p3 = triangulation->Node(n3).Transformed(trsf);

        if(isReversed)
        {
          axom::utilities::swap(p2, p3);
        }

        axom::IndexType v1 = output_mesh.appendNode(p1.X(), p1.Y(), p1.Z());
        axom::IndexType v2 = output_mesh.appendNode(p2.X(), p2.Y(), p2.Z());
        axom::IndexType v3 = output_mesh.appendNode(p3.X(), p3.Y(), p3.Z());

        axom::IndexType cell[3] = {v1, v2, v3};
        output_mesh.appendCell(cell);
        patch_id.push_back(patchIndex);
      }
    }

    // Add a field to store the patch index for each cell
    auto* patchIndexField = output_mesh.createField<int>("patch_index", axom::mint::CELL_CENTERED);

    for(axom::IndexType i = 0; i < output_mesh.getNumberOfCells(); ++i)
    {
      patchIndexField[i] = patch_id[i];
    }
  }

private:
  TopoDS_Shape m_shape;
  double m_deflection;
  double m_angularDeflection;
  bool m_deflectionIsRelative;
};

}  // namespace internal

// Define these where StepFileProcessor is complete so unique_ptr can destroy it.
STEPReader::STEPReader() = default;
STEPReader::~STEPReader() = default;

void STEPReader::clear()
{
  m_stepProcessor.reset();
  m_patches.clear();
  m_patchIds.clear();
  m_trimmingCurveWireIds.clear();
  m_patchOriginallyPeriodic_u.clear();
  m_patchOriginallyPeriodic_v.clear();
}

std::string STEPReader::getFileUnits() const
{
  return m_stepProcessor ? m_stepProcessor->getFileUnits() : "";
}

STEPReader::IndexArray STEPReader::getNonemptyPatchIndices() const
{
  IndexArray indices;
  indices.reserve(numPatches());
  for(int i = 0; i < numPatches(); ++i)
  {
    if(hasPatchGeometry(i))
    {
      indices.push_back(i);
    }
  }
  return indices;
}

axom::ArrayView<const int> STEPReader::getTrimmingCurveWireIds(int patchArrayIndex) const
{
  if(patchArrayIndex < 0 || patchArrayIndex >= static_cast<int>(m_trimmingCurveWireIds.size()))
  {
    return {};
  }

  return m_trimmingCurveWireIds[patchArrayIndex].view();
}

namespace
{
// Accumulate the integer measurements in the BRep report without storing each sample.
struct CountStatistics
{
  axom::IndexType count {0};
  axom::IndexType min {0};
  axom::IndexType max {0};
  double sum {0.};
  double sumSquared {0.};

  void add(axom::IndexType value)
  {
    min = count == 0 ? value : std::min(min, value);
    max = count == 0 ? value : std::max(max, value);
    ++count;
    const double sample = static_cast<double>(value);
    sum += sample;
    sumSquared += sample * sample;
  }

  double mean() const { return count == 0 ? 0. : sum / count; }

  double stddev() const
  {
    const double avg = mean();
    return count == 0 ? 0. : std::sqrt(std::max(0., sumSquared / count - avg * avg));
  }
};
}  // namespace

std::string STEPReader::getBRepStats() const
{
  if(!m_stepProcessor)
  {
    return "";
  }

  struct PatchCounts
  {
    axom::IndexType total {0};
    axom::IndexType rational {0};
    axom::IndexType periodic_u {0};
    axom::IndexType periodic_v {0};
  };
  struct CurveCounts
  {
    axom::IndexType total {0};
    axom::IndexType rational {0};
    axom::IndexType periodic {0};
  };

  internal::BBox3D meshBBox;
  std::map<std::pair<int, int>, PatchCounts> patchHistogram;
  std::map<int, CurveCounts> curveHistogram;
  CountStatistics uSpans, vSpans, trimsPerPatch, curveDegree, spansPerCurve;
  const auto patchData = m_stepProcessor->getPatchData();
  for(int i = 0; i < numPatches(); ++i)
  {
    if(!hasPatchGeometry(i))
    {
      continue;
    }

    const auto& patch = m_patches[i];
    meshBBox.addBox(patch.boundingBox());
    uSpans.add(patch.getKnots_u().getNumKnotSpans());
    vSpans.add(patch.getKnots_v().getNumKnotSpans());
    trimsPerPatch.add(patch.getNumTrimmingCurves());

    auto& patchCounts = patchHistogram[{patch.getDegree_u(), patch.getDegree_v()}];
    ++patchCounts.total;
    patchCounts.rational += patch.isRational();

    // Original periodicity is recorded during the read, so patches added afterwards have none.
    axom::ArrayView<const bool> periodicTrims;
    if(i < patchData.size() && patchData[i].converted)
    {
      const auto& data = patchData[i];
      patchCounts.periodic_u += data.wasOriginallyPeriodic_u;
      patchCounts.periodic_v += data.wasOriginallyPeriodic_v;
      periodicTrims = data.trimmingCurves_originallyPeriodic.view();
    }

    const auto& curves = patch.getTrimmingCurves();
    for(axom::IndexType j = 0; j < curves.size(); ++j)
    {
      const auto& curve = curves[j];
      const int degree = curve.getDegree();
      auto& counts = curveHistogram[degree];
      ++counts.total;
      counts.rational += curve.isRational();
      counts.periodic += j < periodicTrims.size() && periodicTrims[j];
      curveDegree.add(degree);
      spansPerCurve.add(curve.getKnots().getNumKnotSpans());
    }
  }

  axom::fmt::memory_buffer out;
  auto dest = std::back_inserter(out);
  auto writeStats = [&](const char* label, const CountStatistics& stats) {
    axom::fmt::format_to(dest,
                         " - Number of {}:  min: {}, max: {}, mean: {:.2f} (stdev: {:.2f})\n",
                         label,
                         stats.min,
                         stats.max,
                         stats.mean(),
                         stats.stddev());
  };
  auto periodicLabel = [](axom::IndexType count, const char* direction = "") {
    return count > 0 ? axom::fmt::format("; {} originally periodic{}", count, direction) : "";
  };

  axom::fmt::format_to(dest,
                       "Details about loaded mesh:\n"
                       " - Mesh has {} patches with a total of {} trimming curves\n",
                       trimsPerPatch.count,
                       curveDegree.count);
  const auto emptyPatches = m_patches.size() - trimsPerPatch.count;
  if(emptyPatches > 0)
  {
    axom::fmt::format_to(dest, " - Faces without a patch: {}\n", emptyPatches);
  }
  if(meshBBox.isValid())
  {
    axom::fmt::format_to(dest,
                         " - Bounding box of the mesh in physical space (in {}): {}\n",
                         getFileUnits(),
                         meshBBox);
  }
  else
  {
    axom::fmt::format_to(dest, " - Bounding box of the mesh in physical space: unavailable\n");
  }

  axom::fmt::format_to(dest, " - Patch degree histogram:\n");
  for(const auto& [degrees, counts] : patchHistogram)
  {
    axom::fmt::format_to(dest,
                         "   - Degree (u={}, v={}): {} patches ({} rational{}{})\n",
                         degrees.first,
                         degrees.second,
                         counts.total,
                         counts.rational,
                         periodicLabel(counts.periodic_u, " in u"),
                         periodicLabel(counts.periodic_v, " in v"));
  }
  writeStats("u-spans per patch", uSpans);
  writeStats("v-spans per patch", vSpans);
  writeStats("trimming curves per patch", trimsPerPatch);

  axom::fmt::format_to(dest, " - Mesh trimming curve degree histogram:\n");
  for(const auto& [degree, counts] : curveHistogram)
  {
    axom::fmt::format_to(dest,
                         "   - Degree {}: {} curves ({} rational{})\n",
                         degree,
                         counts.total,
                         counts.rational,
                         periodicLabel(counts.periodic));
  }
  axom::fmt::format_to(dest,
                       "   - Average trimming curve degree: {:.2f} (stdev: {:.2f})\n",
                       curveDegree.mean(),
                       curveDegree.stddev());
  writeStats("spans per trimming curve", spansPerCurve);

  return axom::fmt::to_string(out);
}

axom::primal::BoundingBox<double, 3> STEPReader::getBRepBoundingBox(bool useTriangulation) const
{
  if(!m_stepProcessor)
  {
    SLIC_WARNING_ROOT("Cannot compute bounding box until calling STEPReader::read()");
    return axom::primal::BoundingBox<double, 3> {};
  }

  const auto shape = m_stepProcessor->getShape();

  Bnd_Box box;
  box.SetVoid();

  BRepBndLib::Add(shape, box, useTriangulation);
  box.SetGap(0.0);

  Standard_Real xmin, ymin, zmin, xmax, ymax, zmax;
  box.Get(xmin, ymin, zmin, xmax, ymax, zmax);

  return axom::primal::BoundingBox<double, 3> {axom::primal::Point<double, 3> {xmin, ymin, zmin},
                                               axom::primal::Point<double, 3> {xmax, ymax, zmax}};
}

bool STEPReader::patchWasOriginallyPeriodic_u(int patchArrayIndex) const
{
  return patchArrayIndex >= 0 && patchArrayIndex < m_patchOriginallyPeriodic_u.size() &&
    m_patchOriginallyPeriodic_u[patchArrayIndex] != 0;
}

bool STEPReader::patchWasOriginallyPeriodic_v(int patchArrayIndex) const
{
  return patchArrayIndex >= 0 && patchArrayIndex < m_patchOriginallyPeriodic_v.size() &&
    m_patchOriginallyPeriodic_v[patchArrayIndex] != 0;
}

int STEPReader::read(bool validate_model)
{
  clear();

  // Open Cascade reports some errors by throwing. Treat them as a failed read so the
  // reader stays empty and PSTEPReader can still broadcast the status from rank 0.
  auto failRead = [this](const std::string& reason) {
    SLIC_WARNING_ROOT(axom::fmt::format("Failed to read STEP file '{}': {}", m_fileName, reason));
    clear();
    return 1;
  };

  try
  {
    auto processor = std::make_unique<internal::StepFileProcessor>(m_fileName, m_verbosity);
    if(!processor->isLoaded())
    {
      return 1;
    }

    if(validate_model)
    {
      processor->validateBRep();
    }

    processor->extractPatches(m_patches);
    processor->extractTrimmingCurves(m_patches, m_trimmingCurveWireIds);
    m_stepProcessor = std::move(processor);

    // Every face gets a patch index, including faces left with an empty patch.
    m_patchIds.resize(m_patches.size());
    m_patchOriginallyPeriodic_u.resize(m_patches.size());
    m_patchOriginallyPeriodic_v.resize(m_patches.size());

    const auto patchData = m_stepProcessor->getPatchData();
    for(int patchArrayIndex = 0; patchArrayIndex < m_patches.size(); ++patchArrayIndex)
    {
      m_patchIds[patchArrayIndex] = patchArrayIndex;

      const auto& data = patchData[patchArrayIndex];
      m_patchOriginallyPeriodic_u[patchArrayIndex] = data.wasOriginallyPeriodic_u ? 1 : 0;
      m_patchOriginallyPeriodic_v[patchArrayIndex] = data.wasOriginallyPeriodic_v ? 1 : 0;
    }
  }
  catch(const Standard_Failure& failure)
  {
    return failRead(
      axom::fmt::format("{}: {}", failure.DynamicType()->Name(), failure.GetMessageString()));
  }
  catch(const std::exception& error)
  {
    return failRead(error.what());
  }

  return 0;
}

int STEPReader::getTriangleMesh(axom::mint::UnstructuredMesh<axom::mint::SINGLE_SHAPE>* mesh,
                                double linear_deflection,
                                double angular_deflection,
                                bool is_relative,
                                bool trimmed)
{
  if(!m_stepProcessor)
  {
    SLIC_WARNING_ROOT("Cannot triangulate model until calling STEPReader::read()");
    return 1;
  }

  if(!mesh)
  {
    SLIC_WARNING_ROOT("Passed in mesh instance was null. Skipping triangulation");
    return 1;
  }

  // Treat exceptions as a failed triangulation so PSTEPReader can still broadcast
  // the status from rank 0. Drop any triangles added before the failure.
  const auto numNodes = mesh->getNumberOfNodes();
  const auto numCells = mesh->getNumberOfCells();
  auto failTriangulation = [&](const std::string& reason) {
    SLIC_WARNING_ROOT(axom::fmt::format("Failed to triangulate STEP model: {}", reason));
    mesh->resize(numNodes, numCells);
    return 1;
  };

  try
  {
    internal::PatchTriangulator patchTriangulator(m_stepProcessor->getShape(),
                                                  linear_deflection,
                                                  angular_deflection,
                                                  is_relative);

    if(trimmed)
    {
      patchTriangulator.triangulateTrimmedPatches(*mesh);
    }
    else
    {
      patchTriangulator.triangulateUntrimmedPatches(*mesh);
    }
  }
  catch(const Standard_Failure& failure)
  {
    return failTriangulation(
      axom::fmt::format("{}: {}", failure.DynamicType()->Name(), failure.GetMessageString()));
  }
  catch(const std::exception& error)
  {
    return failTriangulation(error.what());
  }

  return 0;
}

}  // namespace axom::quest
