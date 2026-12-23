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
 * The reader converts the shape to trimmed NURBS patches, keeping one patch slot per face.
 * "Face traversal order" is the order in which Open Cascade visits the faces of the converted shape.
 * Indices into getPatchArray() correspond to the same face in getPatchIds(), getTrimmingCurveWireIds(),
 * the periodicity queries and the \c patch_index cell field from getTriangleMesh().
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
   * A successful read can leave empty slots for faces that could not be converted.
   * Use getNonemptyPatchIndices() to iterate over faces with geometry.
   *
   * \param[in] validate Adds validation tests on the model, when true
   * \return 0 on success. A nonzero return leaves the reader with no patches.
   */
  [[nodiscard]] virtual int read(bool validate);

  /// Returns the file's length unit, or an empty string if we have not read a BRep.
  std::string getFileUnits() const;

  /*!
   * \brief Returns one patch slot per face, in face traversal order.
   *
   * Skipped faces leave empty patches so later faces keep their indices.
   * Use hasPatchGeometry() to check a single slot or getNonemptyPatchIndices()
   * to iterate over all nonempty patches.
   *
   * Face IDs, wire IDs and original periodicity describe the imported geometry.
   * Editing this array or its trimming curves does not update that metadata.
   * Keep patches and trims in their original order when using these indices.
   */
  PatchArray& getPatchArray() { return m_patches; }

  /// Returns the patches in face traversal order, including empty entries for skipped faces.
  const PatchArray& getPatchArray() const { return m_patches; }

  /// Returns the number of patch slots, including skipped faces.
  int numPatches() const { return m_patches.size(); }

  /*!
   * \brief Returns the indices of the patch slots that contain geometry, in increasing order.
   *
   * Each index identifies a slot in getPatchArray() and the matching face metadata.
   * The result describes the patch array at the time of the call.
   *
   * \sa hasPatchGeometry()
   */
  IndexArray getNonemptyPatchIndices() const;

  /*!
   * \brief Returns true if the current patch slot contains control points.
   *
   * Returns false for empty slots and out-of-range indices. This check does
   * not validate the NURBS representation or the trimming curves.
   */
  bool hasPatchGeometry(int patchArrayIndex) const
  {
    return patchArrayIndex >= 0 && patchArrayIndex < numPatches() &&
      !m_patches[patchArrayIndex].getControlPoints().empty();
  }

  /// Returns the zero-based face index for each entry in getPatchArray().
  axom::ArrayView<const int> getPatchIds() const { return m_patchIds.view(); }

  /*!
   * \brief Returns the wire index for each trimming curve on the patch.
   *
   * Wire indices start at zero on each face. Entry \a i identifies the
   * wire for `getPatchArray()[patchArrayIndex].getTrimmingCurves()[i]`.
   * The view is empty for skipped faces and invalid indices.
   */
  axom::ArrayView<const int> getTrimmingCurveWireIds(int patchArrayIndex) const;

  /// Returns true if the converted Open Cascade spline was periodic in u before clamping.
  /// Returns false for skipped faces, out-of-range indices and patches the caller appended.
  bool patchWasOriginallyPeriodic_u(int patchArrayIndex) const;

  /// Returns true if the converted Open Cascade spline was periodic in v before clamping.
  /// Returns false for skipped faces, out-of-range indices and patches the caller appended.
  bool patchWasOriginallyPeriodic_v(int patchArrayIndex) const;

  /// Reports statistics for the nonempty patches now in getPatchArray(), including caller edits.
  /// Returns an empty string if the reader holds no BRep.
  std::string getBRepStats() const;

  /// Returns the axis-aligned bounds of the converted BRep,
  /// or an invalid bounding box if we have not read a BRep.
  axom::primal::BoundingBox<double, 3> getBRepBoundingBox(bool useTriangulation = false) const;

  /*!
   * \brief Generates a triangulated representation of the STEP file as a Mint unstructured triangle mesh.
   *
   * The \c patch_index cell field gives each triangle's face in face traversal order.
   * It matches the index into getPatchArray(), including faces whose slot is empty.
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
