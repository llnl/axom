// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/quest/io/internal/STEPReaderConversion.hpp"

#include "axom/fmt.hpp"
#include "axom/slic.hpp"

#include "opencascade/BRep_Tool.hxx"
#include "opencascade/BRepTools_WireExplorer.hxx"
#include "opencascade/Geom2d_BSplineCurve.hxx"
#include "opencascade/Geom2d_Curve.hxx"
#include "opencascade/Geom2d_TrimmedCurve.hxx"
#include "opencascade/Geom2dConvert.hxx"
#include "opencascade/TopExp_Explorer.hxx"
#include "opencascade/TopoDS.hxx"
#include "opencascade/TopoDS_Edge.hxx"
#include "opencascade/TopoDS_Wire.hxx"

namespace axom::quest::internal
{
NurbsConversion::NurbsConversion(const TopoDS_Shape& source) : m_converter(source) { }

TopoDS_Shape NurbsConversion::convertedShape(const TopoDS_Shape& source) const
{
  return m_converter.ModifiedShape(source).Oriented(source.Orientation());
}

axom::Array<PreparedPcurve> NurbsConversion::collectPcurves(int patchIndex,
                                                            const TopoDS_Face& sourceFace) const
{
  const auto face = TopoDS::Face(convertedShape(sourceFace));

  axom::Array<PreparedPcurve> curves;
  int wireIndex = 0;
  for(TopExp_Explorer wireExp(sourceFace, TopAbs_WIRE); wireExp.More(); wireExp.Next(), ++wireIndex)
  {
    const auto& wire = TopoDS::Wire(wireExp.Current());
    int numEdges = 0;
    for(TopExp_Explorer edgeExp(wire, TopAbs_EDGE); edgeExp.More(); edgeExp.Next())
    {
      ++numEdges;
    }

    // BRepTools_WireExplorer uses the pcurves to find the next edge where several edges meet,
    // such as at a seam edge, and stops early if it finds none.
    // Traverse the source wire, since converted pcurves can be approximations.
    int edgeIndex = 0;
    for(BRepTools_WireExplorer edgeExp(wire, sourceFace); edgeExp.More(); edgeExp.Next(), ++edgeIndex)
    {
      // A seam edge has two pcurves on its face. The edge's orientation selects one of them.
      const auto edge = TopoDS::Edge(convertedShape(edgeExp.Current()));
      double first, last;
      const auto pcurve = BRep_Tool::CurveOnSurface(edge, face, first, last);
      if(pcurve.IsNull())
      {
        SLIC_WARNING_ROOT(axom::fmt::format(
          "[Patch {} Wire {} Edge {}] Missing pcurve; the exported boundary is incomplete.",
          patchIndex,
          wireIndex,
          edgeIndex));
        continue;
      }

      // Copy the edge interval of the pcurve as a clamped spline, without shifting the parameters
      // of a periodic pcurve.
      const auto spline =
        Geom2dConvert::CurveToBSplineCurve(new Geom2d_TrimmedCurve(pcurve, first, last, true, false));
      curves.push_back(
        {spline, wireIndex, edgeIndex, edge.Orientation() == TopAbs_REVERSED, pcurve->IsPeriodic()});
    }

    SLIC_WARNING_ROOT_IF(edgeIndex != numEdges,
                         axom::fmt::format("[Patch {} Wire {}] Visited {} of {} edge occurrences; "
                                           "the exported boundary may be incomplete.",
                                           patchIndex,
                                           wireIndex,
                                           edgeIndex,
                                           numEdges));
  }
  return curves;
}

}  // namespace axom::quest::internal
