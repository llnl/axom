// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*!
 * @file MarchingCubesBumpImpl.hpp
 *
 * @brief Implements single-domain isocontouring with \c axom::bump::extraction::CutField.
 *
 * Bump accepts uniform, rectilinear, and explicit structured meshes,
 * plus single-shape quad meshes in 2D and hex meshes in 3D.
 * Execution spaces include sequential, OpenMP, CUDA and HIP.
 *
 * scanCrossings() runs CutField and caches its Blueprint output.
 * computeFacets() copies that output into the MarchingCubes fixed-stride arrays,
 * and fan-triangulating polygons in 3D.
 */

#pragma once

#include "axom/config.hpp"

#ifndef AXOM_USE_CONDUIT
  #error "MarchingCubesBumpImpl.hpp requires conduit"
#endif
#ifndef AXOM_USE_BUMP
  #error "MarchingCubesBumpImpl.hpp requires bump"
#endif

#include "axom/core/execution/execution_space.hpp"
#include "axom/core/execution/for_all.hpp"
#include "axom/core/execution/reductions.hpp"
#include "axom/core/memory_management.hpp"
#include "axom/slic/interface/slic_macros.hpp"
#include "axom/quest/MeshViewUtil.hpp"
#include "axom/quest/detail/MarchingCubesSingleDomain.hpp"
#include "axom/quest/detail/MarchingCubesBumpAdaptor.hpp"

// Bump extraction and views.
#include "axom/bump/extraction/CutField.hpp"
#include "axom/bump/extraction/FieldIntersector.hpp"
#include "axom/bump/IndexingPolicies.hpp"
#include "axom/bump/views/NodeArrayView.hpp"
#include "axom/bump/views/dispatch_coordset.hpp"
#include "axom/bump/views/dispatch_topology.hpp"
#include "axom/bump/views/Shapes.hpp"
#include "axom/bump/utilities/blueprint_utilities.hpp"
#include "axom/bump/utilities/conduit_traits.hpp"
#include "axom/bump/utilities/conduit_memory.hpp"

#include "conduit_node.hpp"
#include "conduit_blueprint.hpp"

#include <cmath>
#include <cstdint>
#include <limits>
#include <string>
#include <type_traits>
#include <utility>

namespace axom::quest::detail::marching_cubes
{
template <int DIM, typename ExecSpace, typename SizesView>
axom::IndexType computeTriangulatedFacetCountView(SizesView sizes)
{
  const axom::IndexType n = static_cast<axom::IndexType>(sizes.size());
  axom::ReduceSum<ExecSpace, axom::IndexType> facetCount(0);
  axom::for_all<ExecSpace>(n, [=] AXOM_HOST_DEVICE(axom::IndexType i) {
    const auto p = static_cast<axom::IndexType>(sizes[i]);
    facetCount += facetsPerZone<DIM>(p);
  });
  return facetCount.get();
}

/*!
 * @brief Bump-backed single-domain marching cubes implementation.
 *
 * @tparam DIM Spatial dimension, 2 or 3.
 * @tparam ExecSpace Axom execution space.
 *
 * Retains a reference to the input Blueprint domain and caches its contour output.
 */
template <int DIM, typename ExecSpace>
class MarchingCubesBumpImpl : public MarchingCubesSingleDomain::ImplBase
{
public:
  static constexpr auto MemorySpace = execution_space<ExecSpace>::memory_space;
  static constexpr int SelectedDimensions = axom::bump::views::select_dimensions(DIM);
  static constexpr int ShapeTypes = (DIM == 3)
    ? axom::bump::views::select_shapes(axom::bump::views::Hex_ShapeID)
    : axom::bump::views::select_shapes(axom::bump::views::Quad_ShapeID);

  MarchingCubesBumpImpl(int allocatorID) : m_allocatorID(allocatorID) { }

  /*!
   * @brief Validate and retain a reference to the input domain.
   *
   * @param[in] dom Blueprint single-domain mesh retained by reference.
   * @param[in] topologyName Name of the topology to contour in \a dom.
   * @param[in] maskFieldName Name of the optional int32 element-associated mask field.
   *
   * scanCrossings() extracts the contour after the field and isovalue are set.
   */
  void setDomain(const conduit::Node& dom,
                 const std::string& topologyName,
                 const std::string& maskFieldName) override
  {
    m_dom = &dom;
    m_topologyName = topologyName;
    m_maskFieldName = maskFieldName;

    if(!m_maskFieldName.empty())
    {
      const conduit::Node& n_mask =
        dom.fetch_existing(axom::fmt::format("fields/{}", m_maskFieldName));
      SLIC_ERROR_IF(n_mask.fetch_existing("association").as_string() != "element",
                    "MarchingCubes mask fields must be element-associated.");
      SLIC_ERROR_IF(!n_mask.has_path("values"),
                    "MarchingCubes mask field is missing a values node.");
      SLIC_ERROR_IF(!n_mask.fetch_existing("values").dtype().is_int32(),
                    "MarchingCubes mask field values must be int32.");
    }

    const conduit::Node& n_topo =
      dom.fetch_existing(axom::fmt::format("topologies/{}", topologyName));
    const std::string topoType = n_topo.fetch_existing("type").as_string();

    // MeshViewUtil supports only structured topologies with explicit coordsets.
    // Use its faster crossing prefilter only in that case.
    const std::string coordsetType =
      dom
        .fetch_existing(
          axom::fmt::format("coordsets/{}", n_topo.fetch_existing("coordset").as_string()))
        .fetch_existing("type")
        .as_string();
    m_useMeshViewUtilPath = (topoType == "structured") && (coordsetType == "explicit");

    // The adaptor requires float64 coordinates. Report type errors at the input path.
    const std::string csPath =
      axom::fmt::format("coordsets/{}/values", n_topo.fetch_existing("coordset").as_string());
    for(const char* comp : {"x", "y", "z"})
    {
      validateFieldIsFloat64(axom::fmt::format("{}/{}", csPath, comp), "coordset component");
    }
    if(!m_fcnFieldName.empty())
    {
      validateFieldIsFloat64(axom::fmt::format("fields/{}/values", m_fcnFieldName),
                             "function field");
    }
    if(topoType == "unstructured")
    {
      const std::string shape = n_topo.fetch_existing("elements/shape").as_string();
      const char* expected = (DIM == 3) ? "hex" : "quad";
      SLIC_ERROR_IF(shape != expected,
                    axom::fmt::format("MarchingCubes Bump backend supports unstructured "
                                      "single-shape '{}' in {}D, but got shape '{}'.",
                                      expected,
                                      DIM,
                                      shape));
    }
    else
    {
      SLIC_ERROR_IF(
        topoType != "uniform" && topoType != "rectilinear" && topoType != "structured",
        axom::fmt::format("MarchingCubes Bump backend does not support topology type '{}'.",
                          topoType));
    }
  }

  /*!
   * @brief Set and validate the float64 nodal function field.
   *
   * @param[in] fcnFieldName Name of the vertex-associated scalar field to contour.
   */
  void setFunctionField(const std::string& fcnFieldName) override
  {
    m_fcnFieldName = fcnFieldName;
    if(m_dom != nullptr && !m_fcnFieldName.empty())
    {
      validateFieldIsFloat64(axom::fmt::format("fields/{}/values", m_fcnFieldName),
                             "function field");
    }
  }

  /*!
   * @brief Validate that an existing Blueprint array is float64.
   * @param[in] path Path to the array within the cached input domain.
   * @param[in] what Description of the array used in error messages.
   */
  void validateFieldIsFloat64(const std::string& path, const std::string& what) const
  {
    if(m_dom == nullptr || !m_dom->has_path(path))
    {
      return;  // The caller checks for missing arrays.
    }
    const conduit::Node& n = m_dom->fetch_existing(path);
    SLIC_ERROR_IF(!n.dtype().is_float64(),
                  axom::fmt::format("MarchingCubes Bump backend requires a float64 {} at '{}', "
                                    "but found '{}'.",
                                    what,
                                    path,
                                    n.dtype().name()));
  }

  void setContourValue(double contourVal) override { m_contourVal = contourVal; }

  void setMaskValue(int maskVal) override { m_maskVal = maskVal; }

  MarchingCubesBackend getBackend() const override { return MarchingCubesBackend::bump; }

  /*!
   * @brief Store the legacy scan setting without affecting Bump extraction.
   * @param[in] dataPar Legacy scan strategy, ignored by the Bump backend.
   */
  void setDataParallelism(MarchingCubesDataParallelism dataPar) override
  {
    m_dataParallelism = dataPar;
  }

  //! @brief No-op for the Bump backend. scanCrossings() performs extraction.
  void markCrossings() override { }

  /*!
   * @brief Extract and cache the contour to determine its facet count.
   *
   * MarchingCubes needs the count before allocating its shared output arrays.
   */
  void scanCrossings() override
  {
    clearDomain();
    runExtraction();
    m_extractionRan = true;
  }

  //! @brief Copy cached Bump output into MarchingCubes' output arrays.
  void computeFacets() override { fillLegacyOutputBuffers(); }

  axom::IndexType getContourCellCount() const override { return m_facetCount; }

  axom::IndexType getContourNodeCount() const override
  {
    if(m_facetCount == 0)
    {
      return 0;
    }

    const conduit::Node& n_topos = m_output.fetch_existing("topologies");
    SLIC_ASSERT(n_topos.number_of_children() == 1);
    const conduit::Node& n_topo = n_topos.child(0);
    const std::string coordsetName = n_topo.fetch_existing("coordset").as_string();
    const conduit::Node& n_coords =
      m_output.fetch_existing(axom::fmt::format("coordsets/{}", coordsetName));
    return static_cast<axom::IndexType>(
      n_coords.fetch_existing("values/x").dtype().number_of_elements());
  }

  /*!
   * @brief Check whether cached Blueprint output is available.
   *
   * @return True after extraction until the output is cleared or moved, even for an empty contour.
   */
  bool hasContourMeshBlueprint() const override { return m_extractionRan; }

  void copyContourMeshBlueprint(conduit::Node& bpMesh, bool triangulate) const override
  {
    SLIC_ERROR_IF(!m_extractionRan,
                  "MarchingCubes Bump backend has no Blueprint contour output. "
                  "Call computeIsocontour() before requesting it.");
    axom::bump::utilities::copy<ExecSpace>(bpMesh, m_output, m_allocatorID);
    if(triangulate)
    {
      triangulateBlueprintMesh<DIM, ExecSpace>(bpMesh, m_allocatorID);
    }
  }

  void relinquishContourMeshBlueprint(conduit::Node& bpMesh) override
  {
    SLIC_ERROR_IF(!m_extractionRan,
                  "MarchingCubes Bump backend has no Blueprint contour output. "
                  "Call computeIsocontour() before requesting it.");
    bpMesh.reset();
    bpMesh.swap(m_output);
    m_facetCount = 0;
    m_extractionRan = false;
  }

  void clearDomain() override
  {
    m_output.reset();
    m_facetCount = 0;
    m_extractionRan = false;
  }

#if !defined(__CUDACC__)
private:
#endif
  /*!
   * @brief Adjust the isovalue to match legacy corner classification.
   *
   * @tparam FieldType Scalar type used by Bump's field intersector.
   * @param[in] contourVal Requested isocontour value.
   * @return The converted value shifted one representable value toward negative infinity.
   *
   * Bump uses a strict comparison. Lowering the threshold preserves the legacy
   * greater-than-or-equal comparison.
   */
  template <typename FieldType>
  static FieldType isoValueForBump(double contourVal)
  {
    const auto value = static_cast<FieldType>(contourVal);
    return std::nextafter(value, -std::numeric_limits<FieldType>::infinity());
  }

  template <typename SelectionPredicate>
  void buildSelectedZones(axom::IndexType nZones,
                          SelectionPredicate isSelected,
                          conduit::Node& n_options,
                          axom::Array<axom::IndexType>& selectedZones) const
  {
    axom::Array<axom::IndexType> maskFlags(nZones, nZones, m_allocatorID);
    auto maskFlagsView = maskFlags.view();

    axom::ReduceSum<ExecSpace, axom::IndexType> selectedCountReduce(0);
    axom::for_all<ExecSpace>(nZones, [=] AXOM_HOST_DEVICE(axom::IndexType zoneIndex) {
      const axom::IndexType selected = isSelected(zoneIndex) ? 1 : 0;
      maskFlagsView[zoneIndex] = selected;
      selectedCountReduce += selected;
    });

    const axom::IndexType selectedCount = selectedCountReduce.get();
    selectedZones = axom::Array<axom::IndexType>(selectedCount, selectedCount, m_allocatorID);
    if(selectedCount == 0)
    {
      return;
    }

    axom::Array<axom::IndexType> selectedOffsets(nZones, nZones, m_allocatorID);
    auto selectedOffsetsView = selectedOffsets.view();
    axom::exclusive_scan<ExecSpace>(maskFlagsView, selectedOffsetsView);

    auto selectedZonesView = selectedZones.view();
    axom::for_all<ExecSpace>(nZones, [=] AXOM_HOST_DEVICE(axom::IndexType zoneIndex) {
      if(maskFlagsView[zoneIndex] != 0)
      {
        selectedZonesView[selectedOffsetsView[zoneIndex]] = zoneIndex;
      }
    });

    n_options["selectedZones"].set_external(selectedZones.data(), selectedZones.size());
  }

  /*!
   * @brief Select cells that cross the isovalue and match the optional mask.
   *
   * @tparam TopologyView Bump topology view type.
   * @tparam CoordsetView Bump coordset view type.
   *
   * @param[in] topologyView View of the input topology.
   * @param[in] coordsetView View of the input coordinates.
   * @param[in] n_topo Input Blueprint topology node.
   * @param[in] n_coords Input Blueprint coordset node.
   * @param[in] n_fields Input Blueprint fields node.
   * @param[in,out] n_options CutField options to receive the external \c selectedZones array.
   * @param[out] crossingZones Selected zone ids. Keep this storage alive while CutField
   *             uses \a n_options.
   * @return True if at least one cell crosses the isovalue and matches the mask.
   *
   * Use FieldIntersector to match the extractor's corner classification.
   */
  template <typename TopologyView, typename CoordsetView>
  bool attachCrossingSelectedZonesOption(const TopologyView& topologyView,
                                         const CoordsetView& coordsetView,
                                         const conduit::Node& n_topo,
                                         const conduit::Node& n_coords,
                                         const conduit::Node& n_fields,
                                         conduit::Node& n_options,
                                         axom::Array<axom::IndexType>& crossingZones) const
  {
    AXOM_ANNOTATE_SCOPE("MarchingCubesBumpImpl::attachCrossingSelectedZonesOption");
    namespace bumpx = axom::bump::extraction;

    bumpx::FieldIntersector<ExecSpace, TopologyView, CoordsetView> intersector;
    intersector.setAllocatorID(m_allocatorID);
    intersector.initialize(topologyView, coordsetView, n_options, n_topo, n_coords, n_fields);
    const auto intersectorView = intersector.view();

    const TopologyView deviceTopologyView(topologyView);
    const auto isCrossing = [=] AXOM_HOST_DEVICE(axom::IndexType zoneIndex) {
      const auto zone = deviceTopologyView.zone(zoneIndex);
      const auto ids = zone.getIds();
      const auto caseNumber = intersectorView.determineTableCase(zoneIndex, ids);
      const auto allPositive = (axom::IndexType {1} << ids.size()) - axom::IndexType {1};
      return caseNumber != 0 && caseNumber != allPositive;
    };

    const axom::IndexType nZones = topologyView.numberOfZones();
    if(m_maskFieldName.empty())
    {
      buildSelectedZones(nZones, isCrossing, n_options, crossingZones);
    }
    else
    {
      const conduit::Node& n_mask =
        m_dom->fetch_existing(axom::fmt::format("fields/{}", m_maskFieldName));
      const auto maskIndexing = axom::bump::makeElementFieldIndexing(topologyView, n_mask);
      const auto maskView =
        axom::bump::utilities::make_array_view<int>(n_mask.fetch_existing("values"));
      const int maskVal = m_maskVal;
      buildSelectedZones(
        nZones,
        [=] AXOM_HOST_DEVICE(axom::IndexType zoneIndex) {
          return maskView[maskIndexing[zoneIndex]] == maskVal && isCrossing(zoneIndex);
        },
        n_options,
        crossingZones);
    }
    return !crossingZones.empty();
  }

  /*!
   * @brief Select crossing cells on structured meshes with explicit coordinates.
   *
   * @tparam IsoFieldType Scalar type used by Bump's field intersector.
   *
   * @param[in] isoForBump Threshold from isoValueForBump(). Use the same corner test
   *            as FieldIntersector so this filter never drops a zone that CutField would cut.
   * @param[in,out] n_options CutField options to receive the external \c selectedZones array.
   * @param[out] crossingZones Selected zone ids. Keep this storage alive while CutField
   *             uses \a n_options.
   * @return True if at least one cell crosses the isovalue and matches the mask.
   *
   * MeshViewUtil supplies logical indexing, which avoids the generic topology and
   * FieldIntersector path used by attachCrossingSelectedZonesOption().
   */
  template <typename IsoFieldType>
  bool attachStructuredCrossingSelectedZonesOption(IsoFieldType isoForBump,
                                                   conduit::Node& n_options,
                                                   axom::Array<axom::IndexType>& crossingZones) const
  {
    AXOM_ANNOTATE_SCOPE("MarchingCubesBumpImpl::attachStructuredCrossingSelectedZonesOption");

    axom::quest::MeshViewUtil<DIM, MemorySpace> mvu(*m_dom, m_topologyName);
    const auto fcnView = mvu.template getConstFieldView<double>(m_fcnFieldName, false);
    axom::ArrayView<const int, DIM, MemorySpace> maskView;
    if(!m_maskFieldName.empty())
    {
      maskView = mvu.template getConstFieldView<int>(m_maskFieldName, false);
    }

    const auto cellShape = mvu.getCellShape();
    const axom::IndexType nZones = mvu.getCellCount();

    if constexpr(std::is_same_v<ExecSpace, axom::SEQ_EXEC>)
    {
      /*
        Iterate over logical indices. Calling topoMap.toMultiIndex() for every zone
        costs DIM integer divisions, while nested loops update the flat index by addition.

        Cache each node's sign in a byte. Adjacent zones share corners, so this
        avoids repeated strided reads of the double field.
      */
      AXOM_ANNOTATE_BEGIN("MarchingCubesBumpImpl::crossingZoneAllocation");
      crossingZones = axom::Array<axom::IndexType>(0, 0, m_allocatorID);
      crossingZones.reserve(nZones);
      AXOM_ANNOTATE_END("MarchingCubesBumpImpl::crossingZoneAllocation");
      AXOM_ANNOTATE_BEGIN("MarchingCubesBumpImpl::crossingClassificationAndCompaction");
      {
        // Node-sign plane cache: signs for logical k and k+1 (3D), or the single plane (2D).
        // Indexed [j * pi + i] over NODE counts.
        const axom::IndexType pi = cellShape[0] + 1;
        const axom::IndexType pj = cellShape[1] + 1;
        const axom::IndexType planeSize = pi * pj;
        axom::Array<std::uint8_t> signPlanes(2 * planeSize, 2 * planeSize);
        auto signs = signPlanes.view();

        auto fillPlane = [&](axom::IndexType which, axom::IndexType k) {
          std::uint8_t* dst = signs.data() + which * planeSize;
          for(axom::IndexType j = 0; j < pj; ++j)
          {
            for(axom::IndexType i = 0; i < pi; ++i)
            {
              if constexpr(DIM == 2)
              {
                AXOM_UNUSED_VAR(k);
                dst[j * pi + i] = static_cast<IsoFieldType>(fcnView(i, j)) > isoForBump ? 1 : 0;
              }
              else
              {
                dst[j * pi + i] = static_cast<IsoFieldType>(fcnView(i, j, k)) > isoForBump ? 1 : 0;
              }
            }
          }
        };

        const axom::IndexType nk = (DIM == 3) ? cellShape[DIM - 1] : 1;
        fillPlane(0, 0);

        for(axom::IndexType k = 0; k < nk; ++k)
        {
          if constexpr(DIM == 3)
          {
            // Plane k is already in slot (k % 2); fill k+1 into the other slot.
            fillPlane((k + 1) % 2, k + 1);
          }
          const std::uint8_t* lo = signs.data() + (DIM == 3 ? (k % 2) : 0) * planeSize;
          const std::uint8_t* hi = signs.data() + (DIM == 3 ? ((k + 1) % 2) : 0) * planeSize;

          for(axom::IndexType j = 0; j < cellShape[1]; ++j)
          {
            const axom::IndexType row = j * pi;
            const axom::IndexType rowUp = (j + 1) * pi;
            for(axom::IndexType i = 0; i < cellShape[0]; ++i)
            {
              bool useZone = maskView.empty();
              if(!useZone)
              {
                if constexpr(DIM == 2)
                {
                  useZone = (maskView(i, j) == m_maskVal);
                }
                else
                {
                  useZone = (maskView(i, j, k) == m_maskVal);
                }
              }
              if(!useZone)
              {
                continue;
              }

              int nPos = lo[row + i] + lo[row + i + 1] + lo[rowUp + i] + lo[rowUp + i + 1];
              int nCorners = 4;
              if constexpr(DIM == 3)
              {
                nPos += hi[row + i] + hi[row + i + 1] + hi[rowUp + i] + hi[rowUp + i + 1];
                nCorners = 8;
              }

              if(nPos != 0 && nPos != nCorners)
              {
                if constexpr(DIM == 2)
                {
                  crossingZones.push_back(i + j * cellShape[0]);
                }
                else
                {
                  crossingZones.push_back(i + cellShape[0] * (j + cellShape[1] * k));
                }
              }
            }
          }
        }
        AXOM_ANNOTATE_END("MarchingCubesBumpImpl::crossingClassificationAndCompaction");
        AXOM_ANNOTATE_BEGIN("MarchingCubesBumpImpl::crossingScratchRelease");
      }
      AXOM_ANNOTATE_END("MarchingCubesBumpImpl::crossingScratchRelease");

      if(!crossingZones.empty())
      {
        n_options["selectedZones"].set_external(crossingZones.data(), crossingZones.size());
      }
      return !crossingZones.empty();
    }

    axom::IndexType crossingCountValue = 0;
    {
      AXOM_ANNOTATE_BEGIN("MarchingCubesBumpImpl::crossingFlagAllocation");
      axom::Array<axom::IndexType> crossingFlags(axom::ArrayOptions::Uninitialized(),
                                                 nZones,
                                                 nZones,
                                                 m_allocatorID);
      AXOM_ANNOTATE_END("MarchingCubesBumpImpl::crossingFlagAllocation");
      auto crossingFlagsView = crossingFlags.view();

      // Copy member values to locals so the device lambda captures values rather than `this`.
      const IsoFieldType isoVal = isoForBump;
      const int maskVal = m_maskVal;
      AXOM_ANNOTATE_BEGIN("MarchingCubesBumpImpl::crossingClassification");
      AXOM_ANNOTATE_BEGIN("MarchingCubesBumpImpl::crossingClassificationKernel");
      if constexpr(DIM == 2)
      {
        axom::for_all<ExecSpace>(cellShape, [=] AXOM_HOST_DEVICE(axom::IndexType i, axom::IndexType j) {
          const axom::IndexType zoneIndex = i + cellShape[0] * j;
          const bool useZone = maskView.empty() || maskView(i, j) == maskVal;
          unsigned int caseMask = 0;
          if(useZone)
          {
            caseMask |= (static_cast<IsoFieldType>(fcnView(i, j)) > isoVal) << 0;
            caseMask |= (static_cast<IsoFieldType>(fcnView(i + 1, j)) > isoVal) << 1;
            caseMask |= (static_cast<IsoFieldType>(fcnView(i + 1, j + 1)) > isoVal) << 2;
            caseMask |= (static_cast<IsoFieldType>(fcnView(i, j + 1)) > isoVal) << 3;
          }
          const axom::IndexType crosses =
            (caseMask != 0 && caseMask != 0xF) ? axom::IndexType {1} : axom::IndexType {};
          crossingFlagsView[zoneIndex] = crosses;
        });
      }
      else
      {
        axom::for_all<ExecSpace>(
          cellShape,
          [=] AXOM_HOST_DEVICE(axom::IndexType i, axom::IndexType j, axom::IndexType k) {
            const axom::IndexType zoneIndex = i + cellShape[0] * (j + cellShape[1] * k);
            const bool useZone = maskView.empty() || maskView(i, j, k) == maskVal;
            unsigned int caseMask = 0;
            if(useZone)
            {
              caseMask |= (static_cast<IsoFieldType>(fcnView(i, j, k)) > isoVal) << 0;
              caseMask |= (static_cast<IsoFieldType>(fcnView(i + 1, j, k)) > isoVal) << 1;
              caseMask |= (static_cast<IsoFieldType>(fcnView(i, j + 1, k)) > isoVal) << 2;
              caseMask |= (static_cast<IsoFieldType>(fcnView(i + 1, j + 1, k)) > isoVal) << 3;
              caseMask |= (static_cast<IsoFieldType>(fcnView(i, j, k + 1)) > isoVal) << 4;
              caseMask |= (static_cast<IsoFieldType>(fcnView(i + 1, j, k + 1)) > isoVal) << 5;
              caseMask |= (static_cast<IsoFieldType>(fcnView(i, j + 1, k + 1)) > isoVal) << 6;
              caseMask |= (static_cast<IsoFieldType>(fcnView(i + 1, j + 1, k + 1)) > isoVal) << 7;
            }
            const axom::IndexType crosses =
              (caseMask != 0 && caseMask != 0xFF) ? axom::IndexType {1} : axom::IndexType {};
            crossingFlagsView[zoneIndex] = crosses;
          });
      }
      AXOM_ANNOTATE_END("MarchingCubesBumpImpl::crossingClassificationKernel");
      AXOM_ANNOTATE_END("MarchingCubesBumpImpl::crossingClassification");

      AXOM_ANNOTATE_BEGIN("MarchingCubesBumpImpl::crossingScan");
      axom::inclusive_scan_inplace<ExecSpace>(crossingFlagsView);
      AXOM_ANNOTATE_END("MarchingCubesBumpImpl::crossingScan");

      AXOM_ANNOTATE_BEGIN("MarchingCubesBumpImpl::crossingCountReadback");
      if(nZones > 0)
      {
        axom::copy(&crossingCountValue,
                   crossingFlagsView.data() + nZones - 1,
                   sizeof(crossingCountValue));
      }
      AXOM_ANNOTATE_END("MarchingCubesBumpImpl::crossingCountReadback");

      AXOM_ANNOTATE_BEGIN("MarchingCubesBumpImpl::crossingZoneAllocation");
      crossingZones = axom::Array<axom::IndexType>(axom::ArrayOptions::Uninitialized(),
                                                   crossingCountValue,
                                                   crossingCountValue,
                                                   m_allocatorID);
      AXOM_ANNOTATE_END("MarchingCubesBumpImpl::crossingZoneAllocation");

      auto crossingZonesView = crossingZones.view();
      AXOM_ANNOTATE_BEGIN("MarchingCubesBumpImpl::crossingCompaction");
      axom::for_all<ExecSpace>(nZones, [=] AXOM_HOST_DEVICE(axom::IndexType zoneIndex) {
        const auto crossingEnd = crossingFlagsView[zoneIndex];
        const bool crosses =
          zoneIndex == 0 ? crossingEnd != 0 : crossingEnd != crossingFlagsView[zoneIndex - 1];
        if(crosses)
        {
          crossingZonesView[crossingEnd - 1] = zoneIndex;
        }
      });
      AXOM_ANNOTATE_END("MarchingCubesBumpImpl::crossingCompaction");

      AXOM_ANNOTATE_BEGIN("MarchingCubesBumpImpl::crossingScratchRelease");
    }
    AXOM_ANNOTATE_END("MarchingCubesBumpImpl::crossingScratchRelease");

    if(!crossingZones.empty())
    {
      n_options["selectedZones"].set_external(crossingZones.data(), crossingZones.size());
    }
    return crossingCountValue > 0;
  }

  /*!
   * @brief Run CutField and cache its Blueprint output.
   *
   * Input arrays must be accessible from \c ExecSpace.
   */
  void runExtraction()
  {
    SLIC_ASSERT(m_dom != nullptr);
    SLIC_ASSERT(!m_fcnFieldName.empty());

    namespace bumpviews = axom::bump::views;
    namespace bumpx = axom::bump::extraction;

    const conduit::Node& n_topo =
      m_dom->fetch_existing(axom::fmt::format("topologies/{}", m_topologyName));
    const std::string coordsetName = n_topo.fetch_existing("coordset").as_string();
    const conduit::Node& n_coords =
      m_dom->fetch_existing(axom::fmt::format("coordsets/{}", coordsetName));

    conduit::Node n_options;
    n_options["field"] = m_fcnFieldName;
    // Ask Bump to record the input zone that produced each output element.
    std::string originalElementsField = kOriginalElementsField;
    const conduit::Node& n_fields = m_dom->fetch_existing("fields");
    while(n_fields.has_child(originalElementsField))
    {
      originalElementsField += "_";
    }
    n_options["originalElementsField"] = originalElementsField;
    // Do not interpolate other input fields into the contour.
    n_options["fields"].set(conduit::DataType::object());

    conduit::Node& n_out = m_output;

    // Dispatch only this dimension and the supported unstructured shapes.
    // Track dispatch and extraction separately to distinguish unsupported input from empty output.
    bool dispatched = false;
    bool extracted = false;
    bumpviews::dispatch_coordset<SelectedDimensions>(n_coords, [&](auto coordsetView) {
      using CoordsetView = decltype(coordsetView);
      bumpviews::dispatch_topology<SelectedDimensions, ShapeTypes>(
        n_topo,
        [&](const std::string& AXOM_UNUSED_PARAM(shape), auto topologyView) {
          using TopologyView = decltype(topologyView);
          dispatched = true;

          using Intersector = bumpx::FieldIntersector<ExecSpace, TopologyView, CoordsetView>;
          using Cut = bumpx::CutField<ExecSpace, TopologyView, CoordsetView, Intersector>;

          Intersector intersector;
          intersector.setAllocatorID(m_allocatorID);
          Cut iso(topologyView, coordsetView, intersector);
          iso.setAllocatorID(m_allocatorID);

          // Use the same shifted threshold for selection and extraction.
          using IsoFieldType =
            typename bumpx::FieldIntersector<ExecSpace, TopologyView, CoordsetView>::FieldType;
          const IsoFieldType isoForBump = isoValueForBump<IsoFieldType>(m_contourVal);
          n_options["value"] = static_cast<double>(isoForBump);

          axom::Array<axom::IndexType> selectedZones;
          const bool hasCrossingZones = m_useMeshViewUtilPath
            ? attachStructuredCrossingSelectedZonesOption<IsoFieldType>(isoForBump,
                                                                        n_options,
                                                                        selectedZones)
            : attachCrossingSelectedZonesOption(topologyView,
                                                coordsetView,
                                                n_topo,
                                                n_coords,
                                                n_fields,
                                                n_options,
                                                selectedZones);
          if(!hasCrossingZones)
          {
            m_facetCount = 0;
            return;
          }

          {
            AXOM_ANNOTATE_SCOPE("MarchingCubesBumpImpl::CutField::execute");
            iso.execute(*m_dom, n_options, n_out);

            // Restore the public parent cell field name.
            const std::string privateField = axom::fmt::format("fields/{}", originalElementsField);
            if(n_out.has_path(privateField))
            {
              n_out["fields"].rename_child(originalElementsField, kPublicOriginalElementsField);
            }
          }
          extracted = true;
        });
    });

    SLIC_ERROR_IF(
      !dispatched,
      axom::fmt::format("MarchingCubes Bump backend could not build views for topology '{}' "
                        "of type '{}' with coordset '{}' of type '{}' in {}D.",
                        m_topologyName,
                        n_topo.fetch_existing("type").as_string(),
                        coordsetName,
                        n_coords.fetch_existing("type").as_string(),
                        DIM));

    if(!extracted)
    {
      // No selected zone crosses the isovalue, so the contour is empty.
      m_output.reset();
      m_facetCount = 0;
      return;
    }

    {
      AXOM_ANNOTATE_SCOPE("MarchingCubesBumpImpl::computeTriangulatedFacetCount");
      m_facetCount = computeTriangulatedFacetCount(n_out);
    }
  }

  /*!
   * @brief Count the facets in Bump's contour output.
   *
   * @param[in] n_out Bump CutField output domain with explicit element sizes.
   * @return One facet per segment in 2D. In 3D, a polygon with \c p corners contributes \c p-2 triangles.
   */
  axom::IndexType computeTriangulatedFacetCount(const conduit::Node& n_out) const
  {
    const std::string newTopoName = onlyTopologyName(n_out);
    const conduit::Node& n_elems =
      n_out.fetch_existing(axom::fmt::format("topologies/{}/elements", newTopoName));

    if(n_elems.has_child("sizes"))
    {
      const conduit::Node& n_sizes = n_elems.fetch_existing("sizes");
      axom::IndexType facets = 0;
      axom::bump::views::nodeToArrayView(n_sizes, [&](auto sizes) {
        facets = computeTriangulatedFacetCountView<DIM, ExecSpace>(sizes);
      });
      return facets;
    }

    SLIC_ERROR(
      axom::fmt::format("MarchingCubes Bump backend cut output topology '{}' has no 'sizes' array. "
                        "The adaptor requires explicit sizes on Bump's cut output.",
                        newTopoName));
    return 0;
  }

  /*!
   * @brief Copy cached Bump output into MarchingCubes' fixed-stride arrays.
   *
   * Fan-triangulate 3D polygons and reuse Bump's welded vertices.
   */
  void fillLegacyOutputBuffers()
  {
    AXOM_ANNOTATE_SCOPE("MarchingCubesBumpImpl::triangulateAndAdapt");
    if(m_facetCount == 0)
    {
      return;
    }

    adaptCutFieldOutput<DIM, ExecSpace>(m_output,
                                        m_facetNodeIds,
                                        m_facetNodeCoords,
                                        m_facetParentIds,
                                        m_facetIndexOffset,
                                        m_nodeIndexOffset,
                                        m_facetCount,
                                        m_allocatorID);
  }

  /*!
   * @brief Return the single topology name in a Bump output node.
   * @param[in] n_out Bump output domain containing exactly one topology.
   * @return The name of that topology.
   */
  static std::string onlyTopologyName(const conduit::Node& n_out)
  {
    const conduit::Node& n_topos = n_out.fetch_existing("topologies");
    SLIC_ASSERT(n_topos.number_of_children() == 1);
    return n_topos.child(0).name();
  }

private:
  int m_allocatorID = axom::INVALID_ALLOCATOR_ID;

  const conduit::Node* m_dom {nullptr};
  std::string m_topologyName;
  std::string m_fcnFieldName;
  std::string m_maskFieldName;

  //! @brief True for structured topologies with explicit coordinates, which use the fast prefilter.
  bool m_useMeshViewUtilPath {false};

  //! @brief Cached Bump Blueprint contour.
  conduit::Node m_output;

  //! @brief Fixed-stride facet count after fan triangulation.
  axom::IndexType m_facetCount {};

  //! @brief True after extraction, even for an empty contour.
  bool m_extractionRan {false};
};

}  // namespace axom::quest::detail::marching_cubes
