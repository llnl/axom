// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/*!
 * \file STEPReaderConversion.hpp
 *
 * \brief Converts an Open Cascade shape to NURBS and maps its faces and edges to the result
 */

#include "axom/core/Array.hpp"
#include "axom/quest/io/internal/STEPReaderSurface.hpp"

#include "opencascade/BRepBuilderAPI_NurbsConvert.hxx"
#include "opencascade/TopoDS_Face.hxx"
#include "opencascade/TopoDS_Shape.hxx"

namespace axom::quest::internal
{
/*!
 * \brief Converts a shape to NURBS and keeps the history that maps its faces and edges to the result.
 *
 * The conversion does not modify the source shape, so its faces and wires can still be traversed.
 */
class NurbsConversion
{
public:
  explicit NurbsConversion(const TopoDS_Shape& source);

  /// Returns the converted shape.
  const TopoDS_Shape& shape() { return m_converter.Shape(); }

  /// Returns the converted counterpart of a face or edge in the source shape.
  /// The result has the orientation of \a source, which the conversion history does not track.
  TopoDS_Shape convertedShape(const TopoDS_Shape& source) const;

  /// Returns the pcurves of \a sourceFace on its converted surface, in wire traversal order.
  /// \a patchIndex only identifies the face in warnings.
  axom::Array<PreparedPcurve> collectPcurves(int patchIndex, const TopoDS_Face& sourceFace) const;

private:
  BRepBuilderAPI_NurbsConvert m_converter;
};

}  // namespace axom::quest::internal
