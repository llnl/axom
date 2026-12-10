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
#include "axom/quest/detail/MarchingCubesSingleDomain.hpp"
#include "axom/quest/detail/MarchingCubesBumpAdaptor.hpp"

// Bump extraction and views.
#include "axom/bump/extraction/CutField.hpp"
#include "axom/bump/extraction/FieldIntersector.hpp"
#include "axom/bump/IndexingPolicies.hpp"
#include "axom/bump/views/NodeArrayView.hpp"
#include "axom/bump/views/UnstructuredTopologySingleShapeView.hpp"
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
#include <vector>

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

//! @brief True for Bump structured topology views (uniform, rectilinear and structured).
template <typename TopologyView>
struct IsStructuredTopologyView : std::false_type
{ };

template <typename IndexPolicy>
struct IsStructuredTopologyView<axom::bump::views::StructuredTopologyView<IndexPolicy>>
  : std::true_type
{ };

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
      SLIC_ERROR_IF(axom::quest::util::fieldAssociation(n_mask) != "element",
                    "MarchingCubes mask fields must be element-associated.");
      SLIC_ERROR_IF(!n_mask.has_path("values"),
                    "MarchingCubes mask field is missing a values node.");
      SLIC_ERROR_IF(!n_mask.fetch_existing("values").dtype().is_int32(),
                    "MarchingCubes mask field values must be int32.");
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
   *
   * Corners are classified as in FieldIntersector (value cast to IsoFieldType, then a strict comparison),
   * so this never drops a zone that CutField would cut. The float64 field is read directly,
   * which avoids FieldIntersector's conversion of the whole field.
   */
  template <typename IsoFieldType, typename TopologyView>
  bool attachCrossingSelectedZonesOption(const TopologyView& topologyView,
                                         IsoFieldType isoForBump,
                                         conduit::Node& n_options,
                                         axom::Array<axom::IndexType>& crossingZones) const
  {
    AXOM_ANNOTATE_SCOPE("MarchingCubesBumpImpl::attachCrossingSelectedZonesOption");

    const conduit::Node& n_topo =
      m_dom->fetch_existing(axom::fmt::format("topologies/{}", m_topologyName));
    const conduit::Node& n_field =
      m_dom->fetch_existing(axom::fmt::format("fields/{}", m_fcnFieldName));
    // Topology node ids index the field values directly, so reject mismatched padded layouts.
    axom::bump::utilities::validateVertexFieldIndexing(n_topo, n_field, m_fcnFieldName);
    const auto fieldView =
      axom::bump::utilities::make_array_view<double>(n_field.fetch_existing("values"));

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
   * @brief Fill \a crossingZones with the ids of zones that pass \a useZone and cross the isovalue.
   *
   * Structured topologies on SEQ_EXEC use a cache of node signs. Unstructured SEQ_EXEC
   * appends crossing zones directly. Other execution spaces compact flags with a scan.
   */
  template <typename IsoFieldType, typename TopologyView, typename FieldView, typename ZonePredicate>
  void selectCrossingZones(const TopologyView& topologyView,
                           const conduit::Node& n_topo,
                           FieldView fieldView,
                           IsoFieldType isoForBump,
                           ZonePredicate useZone,
                           axom::Array<axom::IndexType>& crossingZones) const
  {
    if constexpr(std::is_same_v<ExecSpace, axom::SEQ_EXEC> &&
                 IsStructuredTopologyView<TopologyView>::value)
    {
      selectStructuredCrossingZonesSeq(topologyView, fieldView, isoForBump, useZone, crossingZones);
    }
    else if constexpr(std::is_same_v<ExecSpace, axom::SEQ_EXEC>)
    {
      const axom::IndexType nZones = topologyView.numberOfZones();
      using ConnectivityType = typename TopologyView::ConnectivityType;
      using HexView = axom::bump::views::UnstructuredTopologySingleShapeView<
        axom::bump::views::HexShape<ConnectivityType>>;
      if constexpr(std::is_same_v<TopologyView, HexView>)
      {
        if(fieldView.minStride() == 1 && !n_topo.has_path("elements/sizes") &&
           !n_topo.has_path("elements/offsets"))
        {
          const auto connectivity = axom::bump::utilities::make_array_view<ConnectivityType>(
            n_topo.fetch_existing("elements/connectivity"));
          if(connectivity.minStride() == 1)
          {
            appendPackedHexCrossingZonesSeq(nZones,
                                            connectivity.data(),
                                            fieldView.data(),
                                            isoForBump,
                                            useZone,
                                            crossingZones);
            return;
          }
        }
      }
      appendCrossingZonesSeq(
        nZones,
        useZone,
        [&](axom::IndexType zone_index) {
          return zoneCrossesIsovalue(topologyView, fieldView, isoForBump, zone_index);
        },
        crossingZones);
    }
    else
    {
      selectCrossingZonesParallel(topologyView, fieldView, isoForBump, useZone, crossingZones);
    }
  }

  /// Check whether the previous hex's right face matches the current hex's left face.
  template <typename ConnectivityType>
  static bool packedHexFacesMatch(const ConnectivityType* previous, const ConnectivityType* current)
  {
    return previous && current[0] == previous[1] && current[3] == previous[2] &&
      current[4] == previous[5] && current[7] == previous[6];
  }

  /// Reuse the previous eligible hex's face count when the four node IDs match.
  /// Sample a short prefix to keep the direct classifier for other orderings and sparse masks.
  template <typename ConnectivityType, typename IsoFieldType, typename ZonePredicate>
  void appendPackedHexCrossingZonesSeq(axom::IndexType n_zones,
                                       const ConnectivityType* node_ids,
                                       const double* values,
                                       IsoFieldType isoForBump,
                                       ZonePredicate useZone,
                                       axom::Array<axom::IndexType>& crossingZones) const
  {
    constexpr auto num_corners = axom::bump::views::HexTraits::numberOfNodes();
    const auto sample_size = axom::utilities::min(n_zones, axom::IndexType {64});
    const ConnectivityType* previous = nullptr;
    int eligible = 0;
    int matches = 0;
    for(axom::IndexType zone_index = 0; zone_index < sample_size; ++zone_index)
    {
      if(useZone(zone_index))
      {
        const auto* corners = node_ids + zone_index * num_corners;
        matches += packedHexFacesMatch(previous, corners);
        previous = corners;
        ++eligible;
      }
    }

    const auto above = [=](ConnectivityType id) {
      return static_cast<IsoFieldType>(values[id]) > isoForBump;
    };
    if(eligible > 1 && 4 * matches >= 3 * eligible)
    {
      crossingZones = axom::Array<axom::IndexType>(0, 0, m_allocatorID);
      previous = nullptr;
      int previous_right = 0;
      for(axom::IndexType zone_index = 0; zone_index < n_zones; ++zone_index)
      {
        if(!useZone(zone_index))
        {
          continue;
        }
        const auto* corners = node_ids + zone_index * num_corners;
        const int left = packedHexFacesMatch(previous, corners)
          ? previous_right
          : above(corners[0]) + above(corners[3]) + above(corners[4]) + above(corners[7]);
        const int right =
          above(corners[1]) + above(corners[2]) + above(corners[5]) + above(corners[6]);
        previous = corners;
        previous_right = right;
        const int n_above = left + right;
        if(n_above != 0 && n_above != num_corners)
        {
          crossingZones.push_back(zone_index);
        }
      }
    }
    else
    {
      appendCrossingZonesSeq(
        n_zones,
        useZone,
        [=](axom::IndexType zone_index) {
          const auto* corners = node_ids + zone_index * num_corners;
          int n_above = 0;
          for(int corner = 0; corner < num_corners; ++corner)
          {
            n_above += above(corners[corner]);
          }
          return n_above != 0 && n_above != num_corners;
        },
        crossingZones);
    }
  }

  template <typename ZonePredicate, typename Classifier>
  void appendCrossingZonesSeq(axom::IndexType n_zones,
                              ZonePredicate useZone,
                              Classifier crosses,
                              axom::Array<axom::IndexType>& crossingZones) const
  {
    crossingZones = axom::Array<axom::IndexType>(0, 0, m_allocatorID);
    for(axom::IndexType zone_index = 0; zone_index < n_zones; ++zone_index)
    {
      if(useZone(zone_index) && crosses(zone_index))
      {
        crossingZones.push_back(zone_index);
      }
    }
  }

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

  /*!
   * @brief Select crossing zones on a structured topology with SEQ_EXEC.
   *
   * Walk the zones in logical order and cache each node's sign for two node planes.
   * Adjacent zones share corners, so each field value is read and compared once per plane,
   * and node ids come from additions instead of a flat-to-logical conversion per zone.
   */
  template <typename IsoFieldType, typename TopologyView, typename FieldView, typename ZonePredicate>
  void selectStructuredCrossingZonesSeq(const TopologyView& topologyView,
                                        FieldView fieldView,
                                        IsoFieldType isoForBump,
                                        ZonePredicate useZone,
                                        axom::Array<axom::IndexType>& crossingZones) const
  {
    const auto& zoneDims = topologyView.logicalDimensions();
    const auto nodeIndexing = topologyView.indexing().expand();

    // Field index of node (i, j, k) is nodeBase + i + j * jp + k * kp.
    typename TopologyView::LogicalIndex origin;
    for(int d = 0; d < DIM; ++d)
    {
      origin[d] = 0;
    }
    const axom::IndexType nodeBase = nodeIndexing.globalToGlobal(nodeIndexing.localToGlobal(origin));
    const axom::IndexType jp = nodeIndexing.jStride();
    axom::IndexType kp = 0;
    if constexpr(DIM == 3)
    {
      kp = nodeIndexing.kStride();
    }

    // Sign planes are indexed [j * ni + i] over nodes.
    const axom::IndexType ni = zoneDims[0] + 1;
    const axom::IndexType planeSize = ni * (zoneDims[1] + 1);
    std::vector<std::uint8_t> signs(2 * planeSize);
    std::uint8_t* lo = signs.data();
    std::uint8_t* hi = signs.data() + planeSize;
    auto fillPlane = [&](std::uint8_t* plane, axom::IndexType k) {
      for(axom::IndexType j = 0; j <= zoneDims[1]; ++j)
      {
        const axom::IndexType row = nodeBase + j * jp + k * kp;
        for(axom::IndexType i = 0; i < ni; ++i)
        {
          plane[j * ni + i] = (static_cast<IsoFieldType>(fieldView[row + i]) > isoForBump) ? 1 : 0;
        }
      }
    };

    const axom::IndexType nZones = topologyView.numberOfZones();
    crossingZones = axom::Array<axom::IndexType>(0, 0, m_allocatorID);
    crossingZones.reserve(nZones);

    const axom::IndexType nk = (DIM == 3) ? zoneDims[DIM - 1] : 1;
    fillPlane(lo, 0);
    axom::IndexType zoneIndex = 0;
    for(axom::IndexType k = 0; k < nk; ++k)
    {
      if constexpr(DIM == 3)
      {
        fillPlane(hi, k + 1);
      }
      for(axom::IndexType j = 0; j < zoneDims[1]; ++j)
      {
        for(axom::IndexType i = 0; i < zoneDims[0]; ++i, ++zoneIndex)
        {
          if(!useZone(zoneIndex))
          {
            continue;
          }
          const axom::IndexType c = j * ni + i;
          int nAbove = lo[c] + lo[c + 1] + lo[c + ni] + lo[c + ni + 1];
          int nCorners = 4;
          if constexpr(DIM == 3)
          {
            nAbove += hi[c] + hi[c + 1] + hi[c + ni] + hi[c + ni + 1];
            nCorners = 8;
          }
          if(nAbove != 0 && nAbove != nCorners)
          {
            crossingZones.push_back(zoneIndex);
          }
        }
      }
      std::swap(lo, hi);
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

          using Intersector =
            std::conditional_t<DIM == 3 && std::is_same_v<ExecSpace, axom::SEQ_EXEC> &&
                                 !IsStructuredTopologyView<TopologyView>::value,
                               bumpx::FieldIntersector<ExecSpace, TopologyView, CoordsetView, double>,
                               bumpx::FieldIntersector<ExecSpace, TopologyView, CoordsetView>>;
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
