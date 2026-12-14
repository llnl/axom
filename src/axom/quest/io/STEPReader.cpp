// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/quest/io/STEPReader.hpp"
#include "axom/quest/io/internal/STEPReaderConversion.hpp"
#include "axom/quest/io/internal/STEPReaderSurface.hpp"
#include "axom/quest/interface/internal/QuestHelpers.hpp"

#ifndef AXOM_USE_OPENCASCADE
  #error STEPReader should only be included when Axom is configured with opencascade
#endif

#include "axom/slic.hpp"
#include "axom/fmt.hpp"
#include "axom/core/utilities/Units.hpp"

#include "opencascade/BRep_Tool.hxx"
#include "opencascade/BRepBuilderAPI_MakeFace.hxx"
#include "opencascade/BRepCheck_Analyzer.hxx"
#include "opencascade/BRepCheck_Face.hxx"
#include "opencascade/BRepMesh_IncrementalMesh.hxx"
#include "opencascade/BRepTools.hxx"
#include "opencascade/BRepBndLib.hxx"
#include "opencascade/Geom_BSplineSurface.hxx"
#include "opencascade/Geom_RectangularTrimmedSurface.hxx"
#include "opencascade/Geom_Surface.hxx"
#include "opencascade/Geom2d_BSplineCurve.hxx"
#include "opencascade/Interface_Static.hxx"
#include "opencascade/Poly_Triangulation.hxx"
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
#include <iostream>
#include <map>
#include <memory>
#include <numeric>
#include <utility>
#include <vector>

namespace axom::quest
{
namespace internal
{
namespace
{
constexpr int SpaceDim = 3;
using NCurve = axom::primal::NURBSCurve<double, CurveDim>;

using NPatch = axom::primal::NURBSPatch<double, SpaceDim>;
using NPatchArray = axom::Array<NPatch>;

using PointType = axom::primal::Point<double, CurveDim>;
using PointType3D = axom::primal::Point<double, SpaceDim>;
using BBox3D = axom::primal::BoundingBox<double, SpaceDim>;

/// Metadata for one source face. Faces that could not be converted keep the defaults.
struct PatchData
{
  bool converted {false};
  bool wasOriginallyPeriodic_u {false};
  bool wasOriginallyPeriodic_v {false};
  axom::Array<bool> trimmingCurves_originallyPeriodic;
};

/// Reverse the traversal of each wire without changing the order of the wires.
void reverseWireTraversal(axom::ArrayView<PreparedPcurve> curves)
{
  for(axom::IndexType first = 0; first < curves.size();)
  {
    auto last = first + 1;
    while(last < curves.size() && curves[last].wireIndex == curves[first].wireIndex)
    {
      ++last;
    }
    std::reverse(curves.begin() + first, curves.begin() + last);
    first = last;
  }
}

BBox2D parameterBounds(const NPatch& patch)
{
  return BBox2D(PointType {patch.getMinKnot_u(), patch.getMinKnot_v()},
                PointType {patch.getMaxKnot_u(), patch.getMaxKnot_v()});
}

/// Converts a non-periodic Open Cascade surface to an axom::primal::NURBSPatch
NPatch toAxomPatch(const opencascade::handle<Geom_BSplineSurface>& surface)
{
  SLIC_ERROR_IF(surface->IsUPeriodic() || surface->IsVPeriodic(),
                "Axom's NURBSPatch only supports non-periodic patches");

  const int nu = surface->NbUPoles(), nv = surface->NbVPoles();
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

/// Sum of squared distances between \a surface and \a other on a uniform
/// \a numSamples x \a numSamples grid over the domain of \a surface.
double sampledSquaredDistance(const opencascade::handle<Geom_BSplineSurface>& surface,
                              const opencascade::handle<Geom_BSplineSurface>& other,
                              int numSamples)
{
  double u0, u1, v0, v1;
  surface->Bounds(u0, u1, v0, v1);
  axom::Array<double> us(numSamples), vs(numSamples);
  axom::numerics::linspace(u0, u1, us.data(), numSamples);
  axom::numerics::linspace(v0, v1, vs.data(), numSamples);

  double sum = 0.;
  for(double u : us)
  {
    for(double v : vs)
    {
      sum += surface->Value(u, v).SquareDistance(other->Value(u, v));
    }
  }
  return sum;
}

/// Converts a non-periodic Open Cascade pcurve to an axom::primal::NURBSCurve
NCurve toAxomCurve(const opencascade::handle<Geom2d_BSplineCurve>& curve)
{
  SLIC_ERROR_IF(curve->IsPeriodic(), "Axom's NURBSCurve only supports non-periodic curves");

  axom::Array<PointType> points(axom::ArrayOptions::Uninitialized {}, curve->NbPoles());
  for(int i = 0; i < curve->NbPoles(); ++i)
  {
    const auto& pole = curve->Pole(i + 1);
    points[i] = PointType {pole.X(), pole.Y()};
  }

  const auto knots = copyKnotSequence(curve->KnotSequence());
  if(!curve->IsRational())
  {
    return NCurve(points, knots);
  }

  axom::Array<double> weights(axom::ArrayOptions::Uninitialized {}, curve->NbPoles());
  for(int i = 0; i < curve->NbPoles(); ++i)
  {
    weights[i] = curve->Weight(i + 1);
  }
  return NCurve(points, weights, knots);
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
private:
  /// Add the prepared trims in the converted surface's UV chart.
  void addTrimmingCurves(int patchIndex,
                         NPatch& patch,
                         PatchData& patchData,
                         axom::Array<int>& wireIds,
                         axom::ArrayView<const PreparedPcurve> curves)
  {
    SLIC_INFO_ROOT_IF(m_verbose,
                      axom::fmt::format("[Patch {}]: BBox in parametric space: {}",
                                        patchIndex,
                                        parameterBounds(patch)));
    for(const auto& prepared : curves)
    {
      auto curve = toAxomCurve(prepared.curve);
      SLIC_ASSERT(curve.isValidNURBS());
      SLIC_ASSERT(curve.getDegree() == prepared.curve->Degree());
      if(prepared.reversed)
      {
        curve.reverseOrientation();
      }
      patch.addTrimmingCurve(curve);
      patchData.trimmingCurves_originallyPeriodic.push_back(prepared.originallyPeriodic);
      wireIds.push_back(prepared.wireIndex);
      SLIC_INFO_ROOT_IF(m_verbose,
                        axom::fmt::format("[Patch {} Wire {} Edge {}] Added curve: {}",
                                          patchIndex,
                                          prepared.wireIndex,
                                          prepared.edgeIndex,
                                          curve));
    }
  }

  /// Check the exported trims of one patch in UV space.
  static void validateTrims(int patchIndex, const NPatch& patch, axom::ArrayView<const int> wireIds)
  {
    auto bounds = parameterBounds(patch);
    bounds.expand(UVTolerance);

    // A control point outside the domain doesn't necessarily put the curve outside it.
    // Sample the curve itself to avoid false positives.
    auto isInside = [&](const NCurve& curve) {
      const auto samples =
        sampleParameters(curve.getMinKnot(), curve.getMaxKnot(), curve.getKnots().getArray());
      return std::all_of(samples.begin(), samples.end(), [&](double t) {
        return bounds.contains(curve.evaluate(t));
      });
    };

    const auto& curves = patch.getTrimmingCurves();
    bool outside = false;
    // Extraction appends each wire's trimming curves contiguously.
    // Close each group separately so holes are not joined to the outer boundary.
    for(int wireBegin = 0, wireEnd = 0; wireBegin < curves.size(); wireBegin = wireEnd)
    {
      while(wireEnd < curves.size() && wireIds[wireEnd] == wireIds[wireBegin])
      {
        ++wireEnd;
      }

      double maxSquaredGap = 0.;
      for(int i = wireBegin; i < wireEnd; ++i)
      {
        const auto& curve = curves[i];
        const auto& next = curves[i + 1 == wireEnd ? wireBegin : i + 1];
        outside = outside || !isInside(curve);
        maxSquaredGap = std::max(maxSquaredGap,
                                 axom::primal::squared_distance(curve.evaluate(curve.getMaxKnot()),
                                                                next.evaluate(next.getMinKnot())));
      }
      SLIC_WARNING_ROOT_IF(
        maxSquaredGap > UVTolerance * UVTolerance,
        axom::fmt::format("[Patch {} Wire {}] Exported trimming wire has a UV endpoint gap of {}.",
                          patchIndex,
                          wireIds[wireBegin],
                          std::sqrt(maxSquaredGap)));
    }
    SLIC_WARNING_ROOT_IF(
      outside,
      axom::fmt::format("[Patch {}] Sampled trimming curves leave the exported UV domain.",
                        patchIndex));
  }

public:
  explicit StepFileProcessor(bool verbose) : m_verbose(verbose) { }

  const TopoDS_Shape& getShape() const { return m_shape; }

  axom::ArrayView<const PatchData> getPatchData() const { return m_patchData.view(); }

  std::string getFileUnits() const { return m_fileUnits; }

  bool read(const std::string& filename,
            NPatchArray& patches,
            axom::Array<STEPReader::IndexArray>& wireIds,
            bool validate)
  {
    const auto source = loadStepFile(filename);
    if(source.IsNull())
    {
      return false;
    }

    // Only the converted shape is needed after extraction, for bounds and triangulation.
    std::unique_ptr<NurbsConversion> conversion;
    try
    {
      conversion = std::make_unique<NurbsConversion>(source);
      m_shape = conversion->shape();
    }
    catch(const Standard_Failure& failure)
    {
      std::cerr << "Error: Conversion to NURBS failed: " << failure.GetMessageString() << std::endl;
      return false;
    }
    if(m_shape.IsNull())
    {
      std::cerr << "Error: Conversion to NURBS failed." << std::endl;
      return false;
    }

    if(validate)
    {
      validateBRep();
    }
    extractPatches(source, *conversion, patches, wireIds, validate);
    return true;
  }

private:
  /// Converts each source face and its trims to a NURBSPatch.
  /// When \a validate is true, also checks the exported trims in UV space.
  void extractPatches(const TopoDS_Shape& source,
                      const NurbsConversion& conversion,
                      NPatchArray& patches,
                      axom::Array<STEPReader::IndexArray>& wireIds,
                      bool validate)
  {
    axom::Array<TopoDS_Face> sourceFaces;
    for(TopExp_Explorer ex(source, TopAbs_FACE); ex.More(); ex.Next())
    {
      sourceFaces.push_back(TopoDS::Face(ex.Current()));
    }

    // Keep one slot per source face, even when conversion skips a patch.
    patches.resize(sourceFaces.size());
    wireIds.resize(sourceFaces.size());
    m_patchData.resize(sourceFaces.size());
    for(int patchIndex = 0; patchIndex < sourceFaces.size(); ++patchIndex)
    {
      SLIC_DEBUG_ROOT_IF(m_verbose, "*** Processing patch " << patchIndex);
      const auto& source_face = sourceFaces[patchIndex];
      const auto face = TopoDS::Face(conversion.convertedShape(source_face));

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

      // Keep the surface periodic while collecting trims so they can cross its seams.
      // Then clamp it to bounds that enclose the trims. Axom's patches cannot be periodic.
      axom::Array<PreparedPcurve> curves;
      opencascade::handle<Geom_BSplineSurface> clamped;
      try
      {
        curves = conversion.collectPcurves(patchIndex, source_face, face, splineSurface);
        clamped = prepareSurface(splineSurface, curves.view(), patchIndex);
      }
      catch(const Standard_Failure& failure)
      {
        SLIC_WARNING_ROOT(
          axom::fmt::format("Skipping patch {}: could not convert its surface or trims ({})",
                            patchIndex,
                            failure.GetMessageString()));
        continue;
      }

      auto& patch = patches[patchIndex];
      patch = toAxomPatch(clamped);

      PatchData& patchData = m_patchData[patchIndex];
      patchData.converted = true;
      patchData.wasOriginallyPeriodic_u = splineSurface->IsUPeriodic();
      patchData.wasOriginallyPeriodic_v = splineSurface->IsVPeriodic();

      if(patchData.wasOriginallyPeriodic_u || patchData.wasOriginallyPeriodic_v)
      {
        // Clamping keeps the parameterization, so compare at matching parameters.
        const double distance = sampledSquaredDistance(clamped, splineSurface, 25);
        SLIC_WARNING_ROOT_IF(distance > 1e-8,
                             axom::fmt::format("[Patch {}] Patch geometry was not within "
                                               "threshold after clamping (sum of squared "
                                               "distances {}).\n Patch data: {}.",
                                               patchIndex,
                                               distance,
                                               patch));
      }
      // Use the source occurrence's orientation. reverseOrientation_u() reverses
      // each trim's direction but leaves the array order unchanged.
      // Reverse each wire before export so its curves and metadata stay in traversal order.
      const bool reverseFace = source_face.Orientation() != TopAbs_FORWARD;
      if(reverseFace)
      {
        reverseWireTraversal(curves.view());
      }
      addTrimmingCurves(patchIndex, patch, patchData, wireIds[patchIndex], curves.view());
      if(reverseFace)
      {
        patch.reverseOrientation_u();
      }
      if(validate)
      {
        validateTrims(patchIndex, patch, wireIds[patchIndex].view());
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

  /// Loads the step file \a filename from disk
  /// Uses the units from \a filename
  TopoDS_Shape loadStepFile(const std::string& filename)
  {
    STEPControl_Reader reader;

    IFSelect_ReturnStatus status = reader.ReadFile(filename.c_str());
    if(status != IFSelect_RetDone)
    {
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
      std::cerr << "Error: No shape found in the file." << std::endl;
      return TopoDS_Shape();
    }

    SLIC_INFO_ROOT_IF(m_verbose,
                      axom::fmt::format("Successfully read the STEP file with {} roots", numRoots));

    return shape;
  }

private:
  TopoDS_Shape m_shape;
  bool m_verbose {false};

  std::string m_fileUnits {"mm"};

  axom::Array<PatchData> m_patchData;
};

/// Triangulate the BRep or its untrimmed supports into a Mint mesh with source patch IDs.
class PatchTriangulator
{
public:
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

  void triangulatePatches(axom::mint::UnstructuredMesh<axom::mint::SINGLE_SHAPE>& output_mesh,
                          bool trimmed)
  {
    axom::Array<int> patch_id;

    int patchIndex = 0;
    for(TopExp_Explorer faceExp(m_shape, TopAbs_FACE); faceExp.More(); faceExp.Next(), ++patchIndex)
    {
      TopoDS_Face face = TopoDS::Face(faceExp.Current());
      const bool isReversed = (face.Orientation() != TopAbs_FORWARD);

      if(!trimmed)
      {
        const auto surface = BRep_Tool::Surface(face);
        double u1, u2, v1, v2;
        surface->Bounds(u1, u2, v1, v2);
        const opencascade::handle<Geom_RectangularTrimmedSurface> untrimmed_surface =
          new Geom_RectangularTrimmedSurface(surface, u1, u2, v1, v2);
        const auto orientation = face.Orientation();
        face = BRepBuilderAPI_MakeFace(untrimmed_surface, Precision::Confusion());
        face.Orientation(orientation);
        BRepMesh_IncrementalMesh mesh(face, m_deflection, m_deflectionIsRelative, m_angularDeflection);
      }

      TopLoc_Location loc;
      opencascade::handle<Poly_Triangulation> triangulation = BRep_Tool::Triangulation(face, loc);

      if(triangulation.IsNull())
      {
        SLIC_WARNING_ROOT(
          axom::fmt::format("Error: Triangulation could not be generated for {}patch {}",
                            trimmed ? "" : "untrimmed ",
                            patchIndex));
        if(trimmed)
        {
          continue;
        }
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

private:
  TopoDS_Shape m_shape;
  double m_deflection;
  double m_angularDeflection;
  bool m_deflectionIsRelative;
};

}  // namespace internal

std::string STEPReader::getFileUnits() const
{
  return m_stepProcessor ? m_stepProcessor->getFileUnits() : "";
}

axom::ArrayView<const int> STEPReader::getTrimmingCurveWireIds(int patchArrayIndex) const
{
  if(patchArrayIndex < 0 || patchArrayIndex >= static_cast<int>(m_trimmingCurveWireIds.size()))
  {
    return {};
  }

  return m_trimmingCurveWireIds[patchArrayIndex].view();
}

std::string STEPReader::getBRepStats() const
{
  // early return if the step file has not been loaded
  // (or, e.g. for the derived PSTEPReader class, if it's not loaded on this rank)
  if(!m_stepProcessor)
  {
    return "";
  }

  // Helper struct for simple stats over a collection of integers
  struct AccumStatistics
  {
    int min;
    int max;
    double mean;
    double stddev;
  };

  // Lambda to generate AccumStatistics for a list of integers
  auto computeStatistics = [](const std::vector<int>& data) -> AccumStatistics {
    if(data.empty())
    {
      return {};
    }

    const auto [min, max] = std::ranges::minmax(data);
    const double sum = std::accumulate(data.begin(), data.end(), 0.0);
    const double sumSquared =
      std::accumulate(data.begin(), data.end(), 0.0, [](double a, double b) { return a + b * b; });
    const double mean = sum / data.size();
    return {min, max, mean, std::sqrt(sumSquared / data.size() - mean * mean)};
  };

  axom::fmt::memory_buffer out;

  axom::fmt::format_to(std::back_inserter(out), "Details about loaded mesh:\n");

  // summarize the number of patches and trimming curves
  {
    int totalTrimmingCurves = 0;
    for(const auto& patch : m_patches)
    {
      totalTrimmingCurves += patch.getNumTrimmingCurves();
    }

    axom::fmt::format_to(std::back_inserter(out),
                         " - Mesh has {} patches with a total of {} trimming curves\n",
                         m_patches.size(),
                         totalTrimmingCurves);
  }

  // compute and print the bounding box of the mesh in physical space
  {
    internal::BBox3D meshBBox;
    for(const auto& patch : m_patches)
    {
      meshBBox.addBox(patch.boundingBox());
    }

    axom::fmt::format_to(std::back_inserter(out),
                         " - Bounding box of the mesh in physical space (in {}): {}\n",
                         this->getFileUnits(),
                         meshBBox);
  }

  // compute a histogram of the patch degrees w/ some additional info
  {
    struct Counts
    {
      int total {0};
      int rational {0};
      int periodic_u {0};
      int periodic_v {0};
    };

    std::map<std::pair<int, int>, Counts> patchDegrees;
    const auto patchData = m_stepProcessor->getPatchData();
    for(int i = 0; i < patchData.size(); ++i)
    {
      const auto& value = patchData[i];
      if(!value.converted)
      {
        continue;
      }
      const auto& patch = m_patches[i];
      auto& c = patchDegrees[{patch.getDegree_u(), patch.getDegree_v()}];
      c.total++;
      if(patch.isRational())
      {
        c.rational++;
      }
      if(value.wasOriginallyPeriodic_u)
      {
        c.periodic_u++;
      }
      if(value.wasOriginallyPeriodic_v)
      {
        c.periodic_v++;
      }
    }

    axom::fmt::format_to(std::back_inserter(out), " - Patch degree histogram:\n");
    for(const auto& [degs, counts] : patchDegrees)
    {
      axom::fmt::format_to(
        std::back_inserter(out),
        "   - Degree (u={}, v={}): {} patches ({} rational{}{})\n",
        degs.first,   // degree u
        degs.second,  // degree v
        counts.total,
        counts.rational,
        counts.periodic_u > 0 ? axom::fmt::format("; {} originally periodic in u", counts.periodic_u)
                              : "",
        counts.periodic_v > 0 ? axom::fmt::format("; {} originally periodic in v", counts.periodic_v)
                              : "");
    }
  }

  // Compute statistics on the number of spans per patch
  {
    std::vector<int> uSpansPerPatch;
    std::vector<int> vSpansPerPatch;
    for(const auto& patch : m_patches)
    {
      uSpansPerPatch.push_back(patch.getKnots_u().getNumKnotSpans());
      vSpansPerPatch.push_back(patch.getKnots_v().getNumKnotSpans());
    }

    AccumStatistics uSpansStats = computeStatistics(uSpansPerPatch);
    AccumStatistics vSpansStats = computeStatistics(vSpansPerPatch);

    axom::fmt::format_to(std::back_inserter(out),
                         " - Number of u-spans per patch:  min: {}, max: {}, "
                         "mean: {:.2f} (stdev: {:.2f})\n",
                         uSpansStats.min,
                         uSpansStats.max,
                         uSpansStats.mean,
                         uSpansStats.stddev);

    axom::fmt::format_to(std::back_inserter(out),
                         " - Number of v-spans per patch:  min: {}, max: {}, "
                         "mean: {:.2f} (stdev: {:.2f})\n",
                         vSpansStats.min,
                         vSpansStats.max,
                         vSpansStats.mean,
                         vSpansStats.stddev);
  }

  // Compute statistics on the number of trimming curves per patch
  {
    std::vector<int> trimmingCurvesPerPatch;
    for(const auto& patch : m_patches)
    {
      trimmingCurvesPerPatch.push_back(patch.getNumTrimmingCurves());
    }

    AccumStatistics trimmingCurvesStats = computeStatistics(trimmingCurvesPerPatch);

    axom::fmt::format_to(std::back_inserter(out),
                         " - Number of trimming curves per patch:  min: {}, "
                         "max: {}, mean: {:.2f} (stdev: {:.2f})\n",
                         trimmingCurvesStats.min,
                         trimmingCurvesStats.max,
                         trimmingCurvesStats.mean,
                         trimmingCurvesStats.stddev);
  }

  // Compute statistics on the degrees of the trimming curves in the mesh
  {
    struct Counts
    {
      int total {0};
      int rational {0};
      int periodic {0};
    };

    std::map<int, Counts> curveDegreeCounts;
    std::vector<int> curveDegreeList;
    const auto patchData = m_stepProcessor->getPatchData();
    for(int i = 0; i < patchData.size(); ++i)
    {
      const auto& value = patchData[i];
      const auto& patch = m_patches[i];

      int idx = 0;
      for(const auto& curve : patch.getTrimmingCurves())
      {
        const int degree = curve.getDegree();
        auto& c = curveDegreeCounts[degree];
        c.total++;
        if(curve.isRational())
        {
          c.rational++;
        }
        if(value.trimmingCurves_originallyPeriodic[idx])
        {
          c.periodic++;
        }

        curveDegreeList.push_back(degree);
        ++idx;
      }
    }

    AccumStatistics curveDegreeStats = computeStatistics(curveDegreeList);

    // Output the results for curve orders
    axom::fmt::format_to(std::back_inserter(out), " - Mesh trimming curve degree histogram:\n");
    for(const auto& [deg, counts] : curveDegreeCounts)
    {
      axom::fmt::format_to(
        std::back_inserter(out),
        "   - Degree {}: {} curves ({} rational{})\n",
        deg,
        counts.total,
        counts.rational,
        counts.periodic > 0 ? axom::fmt::format("; {} originally periodic", counts.periodic) : "");
    }

    axom::fmt::format_to(std::back_inserter(out),
                         "   - Average trimming curve order: {:.2f} (stdev: {:.2f})\n",
                         curveDegreeStats.mean,
                         curveDegreeStats.stddev);
  }

  // Compute statistics on the number of spans in the trimming curves
  {
    std::vector<int> spansPerCurve;
    for(const auto& patch : m_patches)
    {
      for(const auto& curve : patch.getTrimmingCurves())
      {
        spansPerCurve.push_back(curve.getKnots().getNumKnotSpans());
      }
    }

    AccumStatistics spansStats = computeStatistics(spansPerCurve);

    axom::fmt::format_to(std::back_inserter(out),
                         " - Number of spans per trimming curve:  min: {}, "
                         "max: {}, mean: {:.2f} (stdev: {:.2f})\n",
                         spansStats.min,
                         spansStats.max,
                         spansStats.mean,
                         spansStats.stddev);
  }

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

bool STEPReader::patchWasOriginallyPeriodic_u(int patchArrayIndex) const
{
  SLIC_ASSERT(patchArrayIndex >= 0 && patchArrayIndex < m_patchOriginallyPeriodic_u.size());
  return m_patchOriginallyPeriodic_u[patchArrayIndex] != 0;
}

bool STEPReader::patchWasOriginallyPeriodic_v(int patchArrayIndex) const
{
  SLIC_ASSERT(patchArrayIndex >= 0 && patchArrayIndex < m_patchOriginallyPeriodic_v.size());
  return m_patchOriginallyPeriodic_v[patchArrayIndex] != 0;
}

int STEPReader::read(bool validate_model)
{
  clear();
  auto processor = std::make_unique<internal::StepFileProcessor>(m_verbosity);
  if(!processor->read(m_fileName, m_patches, m_trimmingCurveWireIds, validate_model))
  {
    return 1;
  }
  m_stepProcessor = std::move(processor);

  m_patchIds.resize(m_patches.size());
  m_patchOriginallyPeriodic_u.resize(m_patches.size());
  m_patchOriginallyPeriodic_v.resize(m_patches.size());

  const auto patchData = m_stepProcessor->getPatchData();
  for(int patchArrayIndex = 0; patchArrayIndex < m_patches.size(); ++patchArrayIndex)
  {
    // Patch indices match the input face enumeration, including skipped faces.
    m_patchIds[patchArrayIndex] = patchArrayIndex;

    const auto& data = patchData[patchArrayIndex];
    m_patchOriginallyPeriodic_u[patchArrayIndex] = data.wasOriginallyPeriodic_u ? 1 : 0;
    m_patchOriginallyPeriodic_v[patchArrayIndex] = data.wasOriginallyPeriodic_v ? 1 : 0;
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

  internal::PatchTriangulator patchTriangulator(m_stepProcessor->getShape(),
                                                linear_deflection,
                                                angular_deflection,
                                                is_relative);

  patchTriangulator.triangulatePatches(*mesh, trimmed);

  return 0;
}

}  // namespace axom::quest
