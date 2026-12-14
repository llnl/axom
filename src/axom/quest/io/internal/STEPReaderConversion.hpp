// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/quest/io/internal/STEPReaderSurface.hpp"

#include "opencascade/BRepBuilderAPI_Copy.hxx"
#include "opencascade/BRepBuilderAPI_NurbsConvert.hxx"
#include "opencascade/TopoDS_Face.hxx"
#include "opencascade/TopoDS_Shape.hxx"

namespace axom::quest::internal
{
/// Sample every knot span, including short ones, for projection and exported trim checks.
axom::Array<double> sampleParameters(double first, double last, axom::ArrayView<const double> knots);

/// Convert a private copy to NURBS and retain both histories during patch extraction.
class NurbsConversion
{
public:
  explicit NurbsConversion(const TopoDS_Shape& source);

  const TopoDS_Shape& shape() { return m_converter.Shape(); }

  /// Map a source face or edge through the copy and NURBS conversion.
  TopoDS_Shape convertedShape(const TopoDS_Shape& source) const;

  /// Collect trims in source wire order, repairing and unwrapping periodic pcurves as needed.
  axom::Array<PreparedPcurve> collectPcurves(
    int patchIndex,
    TopoDS_Face source_face,
    TopoDS_Face face,
    const opencascade::handle<Geom_BSplineSurface>& surface) const;

private:
  class PeriodicNurbsConverter : public BRepBuilderAPI_NurbsConvert
  {
  public:
    explicit PeriodicNurbsConverter(const TopoDS_Shape& shape);
  };

  BRepBuilderAPI_Copy m_copy;
  PeriodicNurbsConverter m_converter;
};

}  // namespace axom::quest::internal
