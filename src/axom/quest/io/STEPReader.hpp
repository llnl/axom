// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/config.hpp"
#include "axom/mint.hpp"

#ifndef AXOM_USE_OPENCASCADE
  #error STEPReader should only be included when Axom is configured with opencascade
#endif

#include "axom/core.hpp"
#include "axom/primal.hpp"

#include <string>
#include <memory>

namespace axom::quest
{
namespace internal
{
class StepFileProcessor;
}

/*!
 * \class STEPReader
 *
 * \brief A class to help with reading a STEP file containing a parametric BRep (Boundary Representation)
 * consisting of trimmed NURBS patches.
 *
 * read() produces one NURBS patch for each face of the BRep, in the order Open Cascade lists the faces
 * of the shape it loads from the file, before converting them to NURBS.
 * A patch's position in getPatchArray() is its patch index. The same index selects that face in
 * getPatchIds(), getTrimmingCurveWireIds(), the periodicity queries and the \c patch_index cell field
 * from getTriangleMesh().
 *
 * If the reader cannot convert a face, it leaves an empty patch (one with no control points)
 * at that index, so the other patches keep their indices.
 * Use hasPatchGeometry() or getNonemptyPatchIndices() to find the nonempty patches.
 */
class STEPReader
{
public:
  using NURBSPatch = axom::primal::NURBSPatch<double, 3>;
  using PatchArray = axom::Array<NURBSPatch>;

  using NURBSCurve = axom::primal::NURBSCurve<double, 2>;
  using IndexArray = axom::Array<int>;

  STEPReader();
  virtual ~STEPReader();

public:
  /// Sets the STEP file to load on the next call to read().
  void setFileName(const std::string& fileName) { m_fileName = fileName; }

  void setVerbosity(bool verbosity) { m_verbosity = verbosity; }

  /*!
   * \brief Reads the file specified by setFileName(), replacing the current model.
   *
   * A successful read can still leave empty patches for faces that could not be converted.
   * Use getNonemptyPatchIndices() to iterate over the patches that are not empty.
   *
   * \param[in] validate Adds validation tests on the model, when true
   * \return 0 on success. A nonzero return leaves the reader with no patches.
   */
  [[nodiscard]] virtual int read(bool validate);

  /// Returns the file's length unit, or an empty string if the reader holds no BRep.
  std::string getFileUnits() const;

  /*!
   * \brief Returns one patch per face, ordered by patch index. Some patches may be empty.
   *
   * The reader does not track changes made through this reference. getPatchIds(),
   * getTrimmingCurveWireIds() and the periodicity queries keep describing the patches as read,
   * so keep the patches and their trimming curves in order if you use those queries.
   */
  PatchArray& getPatchArray() { return m_patches; }

  /// Returns one patch per face, ordered by patch index. Some patches may be empty.
  const PatchArray& getPatchArray() const { return m_patches; }

  /// Returns the number of patches, counting empty ones.
  int numPatches() const { return m_patches.size(); }

  /*!
   * \brief Returns the indices of the patches that are not empty, in increasing order.
   *
   * The result describes getPatchArray() at the time of the call.
   *
   * \sa hasPatchGeometry()
   */
  IndexArray getNonemptyPatchIndices() const;

  /*!
   * \brief Returns true if the patch at this index has control points.
   *
   * Returns false for an empty patch and for an index out of range. This check does
   * not validate the NURBS representation or the trimming curves.
   */
  bool hasPatchGeometry(int patchArrayIndex) const
  {
    return patchArrayIndex >= 0 && patchArrayIndex < numPatches() &&
      !m_patches[patchArrayIndex].getControlPoints().empty();
  }

  /// Returns the patch index of each patch from the last read(). Entry i is i.
  axom::ArrayView<const int> getPatchIds() const { return m_patchIds.view(); }

  /*!
   * \brief Returns the wire index for each trimming curve on the patch.
   *
   * Wire indices start at zero on each face. Entry \a i identifies the
   * wire for `getPatchArray()[patchArrayIndex].getTrimmingCurves()[i]`.
   * The view is empty for empty patches, indices out of range and patches added after the read.
   */
  axom::ArrayView<const int> getTrimmingCurveWireIds(int patchArrayIndex) const;

  /// Returns true if the face's surface was periodic in u when Open Cascade converted it to NURBS.
  /// The patch itself is never periodic, since the reader gives it a clamped knot vector.
  /// Returns false for empty patches, indices out of range and patches added after the read.
  bool patchWasOriginallyPeriodic_u(int patchArrayIndex) const;

  /// Returns true if the face's surface was periodic in v when Open Cascade converted it to NURBS.
  /// The patch itself is never periodic, since the reader gives it a clamped knot vector.
  /// Returns false for empty patches, indices out of range and patches added after the read.
  bool patchWasOriginallyPeriodic_v(int patchArrayIndex) const;

  /// Reports statistics for the patches now in getPatchArray() that are not empty,
  /// including any the caller changed. Returns an empty string if the reader holds no BRep.
  std::string getBRepStats() const;

  /// Returns the axis-aligned bounds of the BRep,
  /// or an invalid bounding box if the reader holds no BRep.
  axom::primal::BoundingBox<double, 3> getBRepBoundingBox(bool useTriangulation = false) const;

  /*!
   * \brief Generates a triangulated representation of the STEP file as a Mint unstructured triangle mesh.
   *
   * The \c patch_index cell field holds each triangle's patch index.
   *
   * \param[inout] mesh Pointer to a Mint unstructured mesh that will be populated
   *            with triangular elements approximating the STEP geometry.
   * \param[in] linear_deflection Maximum allowed deviation between the
   *            original geometry and the triangulated approximation.
   * \param[in] angular_deflection Maximum allowed angular deviation (in radians)
   *            between normals of adjacent triangles.
   * \param[in] is_relative When false (default), linear deflection is in mesh units. When true,
                linear deflection is relative to the local edge length of the triangles.
   * \param[in] trimmed If true (default), the triangulation respects trimming curves.
   *            otherwise, we triangulate the untrimmed patches. The latter is mostly to aid 
   *            in understanding the model's patches and is not generally useful.
   * \return 0 on success. A nonzero return leaves \a mesh unchanged.
   */
  [[nodiscard]] virtual int getTriangleMesh(axom::mint::UnstructuredMesh<axom::mint::SINGLE_SHAPE>* mesh,
                                            double linear_deflection = 0.1,
                                            double angular_deflection = 0.5,
                                            bool is_relative = false,
                                            bool trimmed = true);

protected:
  /// Releases the loaded model and exported patches, retaining reader settings.
  void clear();

  std::string m_fileName;
  bool m_verbosity {false};
  std::unique_ptr<internal::StepFileProcessor> m_stepProcessor;
  PatchArray m_patches;
  IndexArray m_patchIds;
  axom::Array<IndexArray> m_trimmingCurveWireIds;
  IndexArray m_patchOriginallyPeriodic_u;
  IndexArray m_patchOriginallyPeriodic_v;

private:
  DISABLE_COPY_AND_ASSIGNMENT(STEPReader);
  DISABLE_MOVE_AND_ASSIGNMENT(STEPReader);
};

}  // namespace axom::quest
