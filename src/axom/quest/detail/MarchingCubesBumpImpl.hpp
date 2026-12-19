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
 * computeFacets() copies that output into the fixed-stride MarchingCubes arrays.
 * In 3D it splits polygons into triangle fans.
 */

#pragma once

#include "axom/config.hpp"

#ifndef AXOM_USE_CONDUIT
  #error "MarchingCubesBumpImpl.hpp requires conduit"
#endif
#ifndef AXOM_USE_BUMP
  #error "MarchingCubesBumpImpl.hpp requires bump"
#endif

#include "axom/core/Array.hpp"
#include "axom/core/ArrayView.hpp"
#include "axom/core/execution/execution_space.hpp"
#include "axom/core/execution/for_all.hpp"
#include "axom/core/execution/reductions.hpp"
#include "axom/core/memory_management.hpp"
#include "axom/slic/interface/slic_macros.hpp"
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
#include "axom/bump/views/view_utilities.hpp"
#include "axom/bump/utilities/blueprint_utilities.hpp"
#include "axom/bump/utilities/conduit_traits.hpp"
#include "axom/bump/utilities/conduit_memory.hpp"

#include "conduit_node.hpp"
#include "conduit_blueprint.hpp"

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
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
 * @brief Corner ids of the x-min and x-max sides of a quad or hex,
 *        listed so that \c xMin[i] of one zone is \c xMax[i] of its x-min neighbor.
 */
template <typename ShapeTraits>
struct PackedZoneSides;

template <>
struct PackedZoneSides<axom::bump::views::QuadTraits>
{
  static constexpr int xMin[] = {0, 3};
  static constexpr int xMax[] = {1, 2};
};

template <>
struct PackedZoneSides<axom::bump::views::HexTraits>
{
  static constexpr int xMin[] = {0, 3, 4, 7};
  static constexpr int xMax[] = {1, 2, 5, 6};
};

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
  using ShapeTraits =
    std::conditional_t<DIM == 3, axom::bump::views::HexTraits, axom::bump::views::QuadTraits>;
  using Sides = PackedZoneSides<ShapeTraits>;
  static constexpr int NumCorners = ShapeTraits::numberOfNodes();

public:
  static constexpr int SelectedDimensions = axom::bump::views::select_dimensions(DIM);
  static constexpr int ShapeTypes = axom::bump::views::select_shapes(ShapeTraits::id());

  static constexpr bool IsSeq = std::is_same_v<ExecSpace, axom::SEQ_EXEC>;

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
      SLIC_ERROR_IF(axom::quest::util::fieldAssociation(n_mask) != "element",
                    "MarchingCubes mask fields must be element-associated.");
      SLIC_ERROR_IF(!n_mask.has_path("values"),
                    "MarchingCubes mask field is missing a values node.");
      SLIC_ERROR_IF(!n_mask.fetch_existing("values").dtype().is_int32(),
                    "MarchingCubes mask field values must be int32.");
      validateFieldTopology(m_maskFieldName, "mask field");
    }

    const conduit::Node& n_topo =
      dom.fetch_existing(axom::fmt::format("topologies/{}", topologyName));
    const std::string topoType = axom::quest::util::topologyType(n_topo);

    // The adaptor requires float64 coordinates. Report type errors at the input path.
    const std::string csPath =
      axom::fmt::format("coordsets/{}/values", axom::quest::util::topologyCoordset(n_topo));
    for(const char* comp : {"x", "y", "z"})
    {
      validateFieldIsFloat64(axom::fmt::format("{}/{}", csPath, comp), "coordset component");
    }
    if(!m_fcnFieldName.empty())
    {
      validateFieldIsFloat64(axom::fmt::format("fields/{}/values", m_fcnFieldName),
                             "function field");
      validateFieldTopology(m_fcnFieldName, "function field");
    }
    if(topoType == "unstructured")
    {
      const std::string shape = axom::quest::util::unstructuredTopologyShape(n_topo);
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
      validateFieldTopology(m_fcnFieldName, "function field");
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

  /*!
   * @brief Validate that an existing field references the contoured topology.
   * @param[in] fieldName Name of the field within the cached input domain.
   * @param[in] what Description of the field used in error messages.
   *
   * Crossing selection uses the contoured topology, and CutField resolves the topology
   * from the function field, so both must name the same topology.
   */
  void validateFieldTopology(const std::string& fieldName, const char* what) const
  {
    const std::string path = axom::fmt::format("fields/{}", fieldName);
    if(m_dom == nullptr || !m_dom->has_path(path))
    {
      return;  // The caller checks for missing fields.
    }
    const conduit::Node& n_field = m_dom->fetch_existing(path);
    const std::string topology =
      n_field.has_child("topology") ? axom::quest::util::fieldTopology(n_field) : std::string();
    SLIC_ERROR_IF(topology != m_topologyName,
                  axom::fmt::format("MarchingCubes {} '{}' references topology '{}', "
                                    "but the contoured topology is '{}'.",
                                    what,
                                    fieldName,
                                    topology,
                                    m_topologyName));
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
    const std::string coordsetName = axom::quest::util::topologyCoordset(n_topo);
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

  //--------------------------------------------------------------------------
  // Crossing-zone selection
  //
  // Pass CutField the crossing zone ids in ascending order.
  // Match FieldIntersector by casting each corner value to IsoFieldType before testing
  // whether it is strictly above isoForBump. A zone crosses if only some corners are above it.
  //--------------------------------------------------------------------------

  /*!
   * @brief Select cells that cross the isovalue and match the optional mask.
   *
   * @tparam IsoFieldType Scalar type used by Bump's field intersector.
   * @tparam TopologyView Bump topology view type.
   *
   * @param[in] topologyView View of the input topology.
   * @param[in] isoForBump Threshold from isoValueForBump().
   * @param[in,out] n_options CutField options to receive the external \c selectedZones array.
   * @param[out] crossingZones Selected zone ids. Keep this storage alive while CutField
   *             uses \a n_options.
   * @return True if at least one cell crosses the isovalue and matches the mask.
   */
  template <typename IsoFieldType, typename TopologyView>
  bool attachCrossingSelectedZonesOption(const TopologyView& topologyView,
                                         IsoFieldType isoForBump,
                                         conduit::Node& n_options,
                                         axom::Array<axom::IndexType>& crossingZones) const
  {
    AXOM_ANNOTATE_SCOPE("MarchingCubesBumpImpl::attachCrossingSelectedZonesOption");

    if(!isAccessible(topologyView, "topology", m_topologyName))
    {
      return false;
    }

    const conduit::Node& n_topo =
      m_dom->fetch_existing(axom::fmt::format("topologies/{}", m_topologyName));
    const conduit::Node& n_field =
      m_dom->fetch_existing(axom::fmt::format("fields/{}", m_fcnFieldName));
    // Topology node ids index the field values directly, so reject mismatched padded layouts.
    axom::bump::utilities::validateVertexFieldIndexing(n_topo, n_field, m_fcnFieldName);
    const auto fieldView =
      axom::bump::utilities::make_array_view<double>(n_field.fetch_existing("values"));
    if(!isAccessible(fieldView, "function field", m_fcnFieldName))
    {
      return false;
    }

    if(m_maskFieldName.empty())
    {
      selectCrossingZones(
        topologyView,
        n_topo,
        fieldView,
        isoForBump,
        [] AXOM_HOST_DEVICE(axom::IndexType) { return true; },
        crossingZones);
    }
    else
    {
      const conduit::Node& n_mask =
        m_dom->fetch_existing(axom::fmt::format("fields/{}", m_maskFieldName));
      const auto maskIndexing = axom::bump::makeElementFieldIndexing(topologyView, n_mask);
      const auto maskView =
        axom::bump::utilities::make_array_view<int>(n_mask.fetch_existing("values"));
      if(!isAccessible(maskView, "mask field", m_maskFieldName))
      {
        return false;
      }
      const int maskVal = m_maskVal;
      selectCrossingZones(
        topologyView,
        n_topo,
        fieldView,
        isoForBump,
        [=] AXOM_HOST_DEVICE(axom::IndexType zoneIndex) {
          return maskView[maskIndexing[zoneIndex]] == maskVal;
        },
        crossingZones);
    }

    if(!crossingZones.empty())
    {
      n_options["selectedZones"].set_external(crossingZones.data(), crossingZones.size());
    }
    return !crossingZones.empty();
  }

  /*!
   * @brief Report an error if \a view is not accessible from \c ExecSpace.
   *
   * Crossing selection reads these views before CutField checks its inputs.
   *
   * @return True if \c ExecSpace can access the view's memory.
   */
  template <typename ViewType>
  static bool isAccessible(const ViewType& view, const char* what, const std::string& name)
  {
    const bool accessible = axom::bump::views::hasCompatibleMemory<ExecSpace>(view);
    SLIC_ERROR_IF(!accessible,
                  axom::fmt::format("MarchingCubes Bump {} '{}' is not compatible with the "
                                    "execution space.",
                                    what,
                                    name));
    return accessible;
  }

  /*!
   * @brief Fill \a crossingZones with the ids of zones that pass \a useZone and cross the isovalue.
   *
   * SEQ caches node signs for structured grids, reads packed quad and hex corners directly,
   * and uses the topology view for other unstructured meshes.
   * Other policies flag crossing zones and compact the flags with a parallel scan.
   */
  template <typename IsoFieldType, typename TopologyView, typename FieldView, typename ZonePredicate>
  void selectCrossingZones(const TopologyView& topologyView,
                           const conduit::Node& n_topo,
                           FieldView fieldView,
                           IsoFieldType isoForBump,
                           ZonePredicate useZone,
                           axom::Array<axom::IndexType>& crossingZones) const
  {
    if constexpr(!IsSeq)
    {
      selectCrossingZonesParallel(topologyView, fieldView, isoForBump, useZone, crossingZones);
    }
    else if constexpr(requires { topologyView.logicalDimensions(); })
    {
      selectStructuredCrossingZonesSeq(topologyView, fieldView, isoForBump, useZone, crossingZones);
    }
    else
    {
      using ConnectivityType = typename TopologyView::ConnectivityType;
      const axom::IndexType nZones = topologyView.numberOfZones();
      if(const auto* nodeIds = packedConnectivity<ConnectivityType>(n_topo, fieldView))
      {
        selectPackedCrossingZonesSeq(nZones, nodeIds, fieldView.data(), isoForBump, useZone, crossingZones);
        return;
      }
      appendCrossingZonesSeq(
        nZones,
        useZone,
        [&](axom::IndexType zoneIndex) {
          return zoneCrossesIsovalue(topologyView, fieldView, isoForBump, zoneIndex);
        },
        crossingZones);
    }
  }

  //! @brief Return true if a zone has some, but not all, corners above the isovalue.
  template <typename IsoFieldType, typename TopologyView, typename FieldView>
  AXOM_HOST_DEVICE static bool zoneCrossesIsovalue(const TopologyView& topologyView,
                                                   FieldView fieldView,
                                                   IsoFieldType isoForBump,
                                                   axom::IndexType zoneIndex)
  {
    const auto zone = topologyView.zone(zoneIndex);
    const auto ids = zone.getIds();
    axom::IndexType nAbove = 0;
    for(axom::IndexType corner = 0; corner < ids.size(); ++corner)
    {
      nAbove += static_cast<IsoFieldType>(fieldView[ids[corner]]) > isoForBump;
    }
    return nAbove != 0 && nAbove != ids.size();
  }

  /*!
   * @brief Select crossing zones on any topology with a parallel execution space.
   *
   * Write a 0/1 flag per zone and scan the flags in place. The last entry is the count,
   * and a crossing zone's entry is its output position plus one.
   */
  template <typename IsoFieldType, typename TopologyView, typename FieldView, typename ZonePredicate>
  void selectCrossingZonesParallel(const TopologyView& topologyView,
                                   FieldView fieldView,
                                   IsoFieldType isoForBump,
                                   ZonePredicate useZone,
                                   axom::Array<axom::IndexType>& crossingZones) const
  {
    const axom::IndexType nZones = topologyView.numberOfZones();
    axom::Array<axom::IndexType> flags(axom::ArrayOptions::Uninitialized(),
                                       nZones,
                                       nZones,
                                       m_allocatorID);
    auto flagsView = flags.view();

    const TopologyView deviceTopologyView(topologyView);
    axom::for_all<ExecSpace>(nZones, [=] AXOM_HOST_DEVICE(axom::IndexType zoneIndex) {
      flagsView[zoneIndex] = useZone(zoneIndex) &&
        zoneCrossesIsovalue(deviceTopologyView, fieldView, isoForBump, zoneIndex);
    });
    axom::inclusive_scan_inplace<ExecSpace>(flagsView);

    axom::IndexType nCrossing = 0;
    if(nZones > 0)
    {
      axom::copy(&nCrossing, flagsView.data() + nZones - 1, sizeof(nCrossing));
    }

    crossingZones = axom::Array<axom::IndexType>(axom::ArrayOptions::Uninitialized(),
                                                 nCrossing,
                                                 nCrossing,
                                                 m_allocatorID);
    auto crossingZonesView = crossingZones.view();
    axom::for_all<ExecSpace>(nZones, [=] AXOM_HOST_DEVICE(axom::IndexType zoneIndex) {
      const auto end = flagsView[zoneIndex];
      if(end != (zoneIndex == 0 ? 0 : flagsView[zoneIndex - 1]))
      {
        crossingZonesView[end - 1] = zoneIndex;
      }
    });
  }

  /// @brief Append zones that pass both predicates without a flag array or scan.
  template <typename ZonePredicate, typename Classifier>
  void appendCrossingZonesSeq(axom::IndexType nZones,
                              ZonePredicate useZone,
                              Classifier crosses,
                              axom::Array<axom::IndexType>& crossingZones) const
  {
    crossingZones = axom::Array<axom::IndexType>(0, 0, m_allocatorID);
    for(axom::IndexType zoneIndex = 0; zoneIndex < nZones; ++zoneIndex)
    {
      if(useZone(zoneIndex) && crosses(zoneIndex))
      {
        crossingZones.push_back(zoneIndex);
      }
    }
  }

  /*!
   * @brief Select crossing zones on a structured topology with SEQ_EXEC.
   *
   * Walk the zones in logical order, keeping two rows of node signs in 2D
   * or two planes in 3D. Each field value is read and compared once.
   */
  template <typename IsoFieldType, typename TopologyView, typename FieldView, typename ZonePredicate>
  void selectStructuredCrossingZonesSeq(const TopologyView& topologyView,
                                        FieldView fieldView,
                                        IsoFieldType isoForBump,
                                        ZonePredicate useZone,
                                        axom::Array<axom::IndexType>& crossingZones) const
  {
    const auto& zoneDims = topologyView.logicalDimensions();

    // Array computes the shape product in IndexType. Allow for two slices and
    // the extra node along each axis before expanding the zone dimensions.
    constexpr auto maxSliceSize = std::numeric_limits<axom::IndexType>::max() / 2;
    if(zoneDims[0] >= maxSliceSize || (DIM == 3 && zoneDims[1] >= maxSliceSize / (zoneDims[0] + 1)))
    {
      SLIC_ERROR("MarchingCubes sign buffer exceeds the axom::IndexType range.");
      return;
    }

    // Advance along the last logical axis, respecting offsets and strides in the field.
    const auto nodeIndexing = topologyView.indexing().expand();
    const axom::IndexType nodeBase = nodeIndexing.localToGlobal(0);
    const axom::IndexType rowStride = nodeIndexing.jStride();
    axom::IndexType sliceStride = rowStride;
    if constexpr(DIM == 3)
    {
      sliceStride = nodeIndexing.kStride();
    }

    const axom::IndexType ni = zoneDims[0] + 1;
    const axom::IndexType nodeRows = (DIM == 3) ? zoneDims[1] + 1 : 1;
    const axom::IndexType zoneRows = (DIM == 3) ? zoneDims[1] : 1;

    axom::Array<std::uint8_t, 3> signs({{2, nodeRows, ni}}, m_allocatorID);
    using SignSlice = axom::ArrayView<std::uint8_t, 2>;
    SignSlice lo = signs[0];
    SignSlice hi = signs[1];

    auto fillSlice = [&](SignSlice& slice, axom::IndexType s) {
      for(axom::IndexType j = 0; j < nodeRows; ++j)
      {
        const axom::IndexType row = nodeBase + j * rowStride + s * sliceStride;
        auto* signRow = slice[j].data();
        for(axom::IndexType i = 0; i < ni; ++i)
        {
          signRow[i] = (static_cast<IsoFieldType>(fieldView[row + i]) > isoForBump) ? 1 : 0;
        }
      }
    };

    crossingZones = axom::Array<axom::IndexType>(0, 0, m_allocatorID);

    fillSlice(lo, 0);
    axom::IndexType zoneIndex = 0;
    for(axom::IndexType s = 0; s < zoneDims[DIM - 1]; ++s)
    {
      fillSlice(hi, s + 1);
      for(axom::IndexType j = 0; j < zoneRows; ++j)
      {
        // The sign rows are contiguous even when the input field is strided.
        const auto* loRow = lo[j].data();
        const auto* hiRow = hi[j].data();
        for(axom::IndexType i = 0; i < zoneDims[0]; ++i, ++zoneIndex)
        {
          if(!useZone(zoneIndex))
          {
            continue;
          }
          const auto countAbove = [i](const std::uint8_t* row) { return row[i] + row[i + 1]; };
          int nAbove = countAbove(loRow) + countAbove(hiRow);
          if constexpr(DIM == 3)
          {
            nAbove += countAbove(loRow + ni) + countAbove(hiRow + ni);
          }
          if(nAbove != 0 && nAbove != NumCorners)
          {
            crossingZones.push_back(zoneIndex);
          }
        }
      }
      std::swap(lo, hi);
    }
  }

  /*!
   * @brief Return packed quad or hex connectivity, or nullptr to use the topology view.
   *
   * The packed path requires unit-stride field values and connectivity, with the node ids
   * of zone i starting at i * NumCorners. The topology view reads offsets only when sizes are
   * also present, so check the offsets in that case. Quads and hexes have fixed sizes.
   */
  template <typename ConnectivityType, typename FieldView>
  static const ConnectivityType* packedConnectivity(const conduit::Node& n_topo,
                                                    const FieldView& fieldView)
  {
    namespace utils = axom::bump::utilities;
    const conduit::Node& n_elems = n_topo.fetch_existing("elements");
    const auto connectivity =
      utils::make_array_view<ConnectivityType>(n_elems.fetch_existing("connectivity"));
    if(fieldView.minStride() != 1 || connectivity.minStride() != 1)
    {
      return nullptr;
    }
    if(n_elems.has_child("sizes") && n_elems.has_child("offsets"))
    {
      const auto offsets =
        utils::make_array_view<ConnectivityType>(n_elems.fetch_existing("offsets"));
      for(axom::IndexType zoneIndex = 0; zoneIndex < offsets.size(); ++zoneIndex)
      {
        const auto expectedOffset = static_cast<std::size_t>(zoneIndex) * NumCorners;
        if(static_cast<std::size_t>(offsets[zoneIndex]) != expectedOffset)
        {
          return nullptr;
        }
      }
    }
    return connectivity.data();
  }

  //! @brief Check whether the current zone's x-min side matches the previous zone's x-max side.
  template <typename ConnectivityType>
  static bool sharesSideWithPrevious(const ConnectivityType* previous, const ConnectivityType* current)
  {
    if(previous == nullptr)
    {
      return false;
    }
    bool shared = true;
    for(int i = 0; i < static_cast<int>(std::size(Sides::xMin)); ++i)
    {
      shared = shared && current[Sides::xMin[i]] == previous[Sides::xMax[i]];
    }
    return shared;
  }

  /*!
   * @brief Select crossing zones on a packed unstructured quad or hex mesh with SEQ_EXEC.
   *
   * @param[in] nZones Number of zones.
   * @param[in] nodeIds Packed connectivity, a fixed number of node ids per zone.
   * @param[in] values Unit-stride nodal field values.
   *
   * When the side node ids match, reuse the previous zone's x-max count for the current x-min side.
   * This saves half of the field loads and comparisons. Check the ids before each reuse so the
   * result does not depend on mesh order.
   *
   * Use side reuse only if matches reach 75% of the mask-eligible zones in the first 64 zones.
   * Otherwise, classify all corners directly.
   *
   * @note Keep sampling and the side-reuse loop together.
   *       Clang did not inline the stateful classifier in the shared append loop, which erased most of the speedup.
   *       Moving sampling into a helper changed register allocation and made selection about 6% slower.
   */
  template <typename ConnectivityType, typename IsoFieldType, typename ZonePredicate>
  void selectPackedCrossingZonesSeq(axom::IndexType nZones,
                                    const ConnectivityType* nodeIds,
                                    const double* values,
                                    IsoFieldType isoForBump,
                                    ZonePredicate useZone,
                                    axom::Array<axom::IndexType>& crossingZones) const
  {
    constexpr int nSideCorners = static_cast<int>(std::size(Sides::xMin));
    static_assert(2 * nSideCorners == NumCorners, "x-min and x-max sides must cover every corner");

    const auto zoneCorners = [nodeIds](axom::IndexType zoneIndex) {
      return nodeIds + static_cast<std::size_t>(zoneIndex) * NumCorners;
    };
    const auto sampleSize = axom::utilities::min(nZones, axom::IndexType {64});
    const ConnectivityType* previous = nullptr;
    int eligible = 0;
    int matches = 0;
    for(axom::IndexType zoneIndex = 0; zoneIndex < sampleSize; ++zoneIndex)
    {
      if(useZone(zoneIndex))
      {
        const auto* corners = zoneCorners(zoneIndex);
        matches += sharesSideWithPrevious(previous, corners);
        previous = corners;
        ++eligible;
      }
    }

    const auto above = [=](ConnectivityType id) {
      return static_cast<IsoFieldType>(values[id]) > isoForBump;
    };
    const auto countAbove = [=](const ConnectivityType* corners, const int(&side)[nSideCorners]) {
      int n = 0;
      for(int i = 0; i < nSideCorners; ++i)
      {
        n += above(corners[side[i]]);
      }
      return n;
    };
    if(eligible > 1 && 4 * matches >= 3 * eligible)
    {
      crossingZones = axom::Array<axom::IndexType>(0, 0, m_allocatorID);
      previous = nullptr;
      int previousXMaxAbove = 0;
      for(axom::IndexType zoneIndex = 0; zoneIndex < nZones; ++zoneIndex)
      {
        if(!useZone(zoneIndex))
        {
          continue;
        }
        const auto* corners = zoneCorners(zoneIndex);
        const int xMinAbove = sharesSideWithPrevious(previous, corners)
          ? previousXMaxAbove
          : countAbove(corners, Sides::xMin);
        const int xMaxAbove = countAbove(corners, Sides::xMax);
        previous = corners;
        previousXMaxAbove = xMaxAbove;

        const int nAbove = xMinAbove + xMaxAbove;
        if(nAbove != 0 && nAbove != NumCorners)
        {
          crossingZones.push_back(zoneIndex);
        }
      }
    }
    else
    {
      appendCrossingZonesSeq(
        nZones,
        useZone,
        [=](axom::IndexType zoneIndex) {
          const auto* corners = zoneCorners(zoneIndex);
          int nAbove = 0;
          for(int corner = 0; corner < NumCorners; ++corner)
          {
            nAbove += above(corners[corner]);
          }
          return nAbove != 0 && nAbove != NumCorners;
        },
        crossingZones);
    }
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
    const std::string coordsetName = axom::quest::util::topologyCoordset(n_topo);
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

          // On CPU policies, read the float64 field directly and convert values to float on demand.
          // CutField visits only the selected zones, so copying the whole field costs more.
          // TODO: Consider applying this to device policies
          constexpr bool readFieldAsDouble = !axom::execution_space<ExecSpace>::onDevice();
          using FieldStorageType = std::conditional_t<readFieldAsDouble, double, float>;
          using Intersector =
            bumpx::FieldIntersector<ExecSpace, TopologyView, CoordsetView, FieldStorageType>;
          using Cut = bumpx::CutField<ExecSpace, TopologyView, CoordsetView, Intersector>;

          Intersector intersector;
          intersector.setAllocatorID(m_allocatorID);
          Cut iso(topologyView, coordsetView, intersector);
          iso.setAllocatorID(m_allocatorID);

          // Use the same shifted threshold for selection and extraction.
          using IsoFieldType = typename Intersector::FieldType;
          const IsoFieldType isoForBump = isoValueForBump<IsoFieldType>(m_contourVal);
          n_options["value"] = static_cast<double>(isoForBump);

          axom::Array<axom::IndexType> selectedZones;
          const bool hasCrossingZones =
            attachCrossingSelectedZonesOption(topologyView, isoForBump, n_options, selectedZones);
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
                        axom::quest::util::topologyType(n_topo),
                        coordsetName,
                        axom::quest::util::coordsetType(n_coords),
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

  //! @brief Cached Bump Blueprint contour.
  conduit::Node m_output;

  //! @brief Fixed-stride facet count after fan triangulation.
  axom::IndexType m_facetCount {};

  //! @brief True after extraction, even for an empty contour.
  bool m_extractionRan {false};
};

}  // namespace axom::quest::detail::marching_cubes
