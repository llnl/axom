// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/config.hpp"
#include "axom/mint.hpp"

#ifndef AXOM_USE_OPENCASCADE
  #error STEPReader should only be included when Axom is configured with Open Cascade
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
 * \brief Reads STEP faces as trimmed NURBS patches.
 *
 * On periodic surfaces, the reader unwraps each wire across seams before clamping the surface.
 * The resulting patch is nonperiodic, but its UV domain can span several periods.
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
   * A successful read can still leave empty entries in getPatchArray(),
   * open wires or trims outside the patch domain.
   *
   * Even with validation off, the reader tries to extend the patch to cover
   * small trim overshoots. On each side, the overshoot must exceed 1e-7 in UV
   * and be at most 0.1% of the range in that direction. If extension fails,
   * the reader keeps the clamped patch and its trims.
   *
   * \param[in] validate If true, check the converted BRep and compare periodic
   *   surfaces before and after clamping. Also check for gaps between successive
   *   trim endpoints in each wire and sample the trims for points outside the
   *   patch domain. Both UV checks use an absolute tolerance of 1e-7.
   *   Validation reports problems without changing the geometry or return value.
   * \return 0 on success. A nonzero return leaves the reader with no patches.
   */
  [[nodiscard]] virtual int read(bool validate);

  /// Returns the file's length unit, or an empty string if this rank has no BRep.
  std::string getFileUnits() const;

  /*!
   * \brief Returns one patch per source face, in face order.
   *
   * Skipped faces leave empty patches so later faces keep their indices.
   * Use \c patch.getControlPoints().empty() to identify and skip these patches
   * before evaluation.
   */
  PatchArray& getPatchArray() { return m_patches; }

  /// Returns the patches in source face order, including empty entries for skipped faces.
  const PatchArray& getPatchArray() const { return m_patches; }

  /// Returns the number of patch slots, including skipped faces.
  int numPatches() const { return m_patches.size(); }

  /// Returns the zero-based source face index for each entry in getPatchArray().
  axom::ArrayView<const int> getPatchIds() const { return m_patchIds.view(); }

  /*!
   * \brief Returns the wire index for each trimming curve on the patch.
   *
   * Wire indices start at zero on each source face. Entry \a i identifies the
   * wire for `getPatchArray()[patchArrayIndex].getTrimmingCurves()[i]`.
   * Each wire's curves are contiguous and follow traversal order, even on
   * reversed faces. The view is empty for skipped faces and invalid indices.
   */
  axom::ArrayView<const int> getTrimmingCurveWireIds(int patchArrayIndex) const;

  /// Returns true if the converted Open Cascade spline was periodic in u before clamping.
  /// Returns false for skipped faces.
  bool patchWasOriginallyPeriodic_u(int patchArrayIndex) const;

  /// Returns true if the converted Open Cascade spline was periodic in v before clamping.
  /// Returns false for skipped faces.
  bool patchWasOriginallyPeriodic_v(int patchArrayIndex) const;

  /// Returns patch and trim statistics, or an empty string if this rank has no BRep.
  std::string getBRepStats() const;

  /// Returns the axis-aligned bounds of the converted BRep,
  /// or an invalid bounding box if this rank has no BRep.
  axom::primal::BoundingBox<double, 3> getBRepBoundingBox(bool useTriangulation = false) const;

  /*!
   * \brief Triangulates the converted BRep and records each triangle's face index
   *  in the \c patch_index cell field.
   *
   * \param[inout] mesh Empty Mint triangle mesh to fill.
   * \param[in] linear_deflection Maximum deviation from the geometry.
   * \param[in] angular_deflection Maximum angular deviation in radians.
   * \param[in] is_relative If true, scale the linear deflection by the local edge length.
   *   Otherwise, use model units.
   * \param[in] trimmed If false, triangulate each underlying surface over its full domain.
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
