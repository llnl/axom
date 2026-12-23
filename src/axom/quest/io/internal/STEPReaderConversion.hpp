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
 *
 * Terminology used in the STEP reader's implementation:
 *
 * Spaces and surfaces
 *  - Physical space: The 3D space that contains the model.
 *  - Surface: A geometric map from an untrimmed 2D parameter space to physical space.
 *    It can extend past the faces that lie on it, and several faces can lie on one surface.
 *  - Parameter space: The 2D (u,v) domain of a surface.
 *  - Closed: A surface S is closed in u if S(u_min, v) = S(u_max, v) for every v, and likewise in v.
 *  - Seam: The curve along which a closed surface meets itself. A plane has no seam, a cylinder has one
 *    and a torus has two.
 *
 * Topology
 *  - Source, converted: The source shape is the one loaded from the file.
 *    The converted shape is its copy with NURBS geometry.
 *  - Face: Open Cascade's bounded region of a surface. It refers to the oriented trimmed surface.
 *    The normal of a reversed face is opposite to the normal of its surface.
 *  - Patch: Axom's NURBSPatch, which holds a NURBS surface and the trims around its visible region.
 *    The reader creates one for each face. A patch has no orientation flag, so the patch of a reversed face
 *    is reflected in u to match the face's normal. An untrimmed patch shows its whole surface.
 *  - Edge: A bounded piece of a 3D curve in physical space. Adjacent faces share an edge.
 *    A degenerate edge, such as the pole of a sphere, is a single point and has no 3D curve.
 *  - Wire: A connected sequence of edges. A face usually has one for its outer boundary and one for each hole.
 *  - Edge occurrence: One use of an edge in a wire. It is reversed if the wire traverses the edge
 *    against the parameterization of the edge's curves.
 *  - Seam edge: An edge that joins a face to itself along a seam of its surface.
 *    It occurs twice in the face's boundary, once in each direction. A face on a closed surface does not
 *    need one: half of a cylinder has no seam edge, even if the seam passes through its interior.
 *
 * Curves in parameter space
 *  - Pcurve: Open Cascade's 2D curve for an edge on a face. The surface maps it to the edge's 3D curve,
 *    within a tolerance. An edge has a pcurve for each of its faces, and a seam edge has two on the same face,
 *    at opposite sides of the parameter space. The pcurve of a degenerate edge maps to its point.
 *  - Edge interval: The parameter range of a pcurve that its edge uses. The pcurve can extend past it.
 *  - Restricted: A curve is restricted to a parameter interval by discarding the parts outside of it.
 *    The rest keeps its shape and parameterization. A restricted pcurve covers only its edge interval.
 *    Open Cascade calls such curves "trimmed", but they are not trimming curves.
 *  - Trimming curve, or trim: Axom's 2D NURBSCurve that bounds the visible region of a NURBSPatch,
 *    with the region on its left. The reader creates one from the restricted pcurve of each edge occurrence,
 *    oriented along the wire.
 *  - Gap: The distance between the end of one trim and the start of the next one in its wire.
 *    The trims of a wire are open if they have a gap and closed otherwise.
 *
 * Splines
 *  - Clamped: The end knots are repeated degree+1 times, so a curve starts and ends at its first and
 *    last control points. Axom requires this. Clamping a periodic spline does not change its shape.
 *  - Periodic: A periodic spline wraps around, so its knots and control points have no distinct ends.
 *    A periodic surface is closed, but a closed surface can also be clamped.
 *
 * From Open Cascade to Axom
 *
 * Open Cascade separates geometry (surfaces, 3D curves and pcurves) from topology (faces, wires and edges),
 * which refers to and connects its geometry. An Axom patch combines both for one face without neighboring topology.
 *
 * | Open Cascade                 | Axom                                               |
 * | ---------------------------- | -------------------------------------------------- |
 * | Face                         | Patch                                              |
 * | Surface of a face            | Control points, weights and knots of a patch       |
 * | Pcurve of an edge occurrence | Trimming curve                                     |
 * | Wire                         | Consecutive trims with the same wire index         |
 * | Reversed face                | Patch reflected in u                               |
 * | Edge shared by two faces     | One trim in each patch, with no link between them  |
 * | Pole                         | Control point                                      |
 *
 * In our implementation, we use "surface" and "face" for Open Cascade's objects and "patch" for Axom's.
 * The faces of the source and converted shapes and the patches are in the same order, and use the same patch index.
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

  /// Returns the restricted pcurve of each edge occurrence in \a sourceFace on its converted surface.
  /// They follow the traversal of each wire, which depends on the orientation of \a sourceFace.
  /// \a patchIndex only identifies the face in warnings.
  axom::Array<PreparedPcurve> collectPcurves(int patchIndex, const TopoDS_Face& sourceFace) const;

private:
  BRepBuilderAPI_NurbsConvert m_converter;
};

}  // namespace axom::quest::internal
