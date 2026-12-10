// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core.hpp"
#include "axom/bump/extraction/FieldOptions.hpp"
#include "axom/bump/utilities/blueprint_utilities.hpp"
#include "axom/bump/utilities/utilities.hpp"
#include "axom/bump/utilities/conduit_traits.hpp"
#include "axom/bump/utilities/conduit_memory.hpp"
#include "axom/bump/views/NodeArrayView.hpp"
#include "axom/slic.hpp"

#include <conduit/conduit.hpp>

namespace axom
{
namespace bump
{
namespace extraction
{

/*!
 * \brief This class helps TableBasedExtractor determine intersection cases and
 *        weights using a field designated by the options.
 * \tparam FieldStorageType Type of values in the input view, converted to float on access.
 */
template <typename ExecSpace, typename TopologyView, typename CoordsetView, typename FieldStorageType = float>
class FieldIntersector
{
public:
  using FieldType = float;
  using ConnectivityType = typename TopologyView::ConnectivityType;
  using ConnectivityView = axom::ArrayView<ConnectivityType>;

  FieldIntersector() : m_allocator_id(axom::execution_space<ExecSpace>::allocatorID()) { }

  /*!
   * \brief Set the allocator id to use when allocating memory.
   *
   * \param allocator_id The allocator id to use when allocating memory.
   */
  void setAllocatorID(int allocator_id)
  {
    SLIC_ERROR_IF(!axom::isValidAllocatorID(allocator_id), "Invalid allocator id.");
    SLIC_ERROR_IF(!axom::execution_space<ExecSpace>::usesAllocId(allocator_id),
                  "Allocator id is not compatible with execution space.");
    m_allocator_id = allocator_id;
  }

  /*!
   * \brief Get the allocator id to use when allocating memory.
   *
   * \return The allocator id to use when allocating memory.
   */
  int getAllocatorID() const { return m_allocator_id; }

  /*!
   * \brief This is a view class for FieldIntersector that can be used in device code.
   */
  struct View
  {
    /*!
     * \brief Given a zone index and the node ids that comprise the zone, return
     *        the appropriate table case, taking into account the field and value.
     *
     * \param zone_index The zone index.
     * \param node_ids A view containing node ids for the zone.
     */
    AXOM_HOST_DEVICE
    axom::IndexType determineTableCase(axom::IndexType AXOM_UNUSED_PARAM(zone_index),
                                       const ConnectivityView& node_ids) const
    {
      axom::IndexType case_number = 0, num_ids = node_ids.size();
      for(IndexType i = 0; i < num_ids; i++)
      {
        const auto id = node_ids[i];
        const auto distance = static_cast<FieldType>(m_fieldView[id]) - m_fieldValue;
        case_number |= (distance > 0) ? (1 << i) : 0;
      }
      return case_number;
    }

    /*!
     * \brief Compute the weight of a clip value along an edge (id0, id1) using the clip field and value.
     *
     * \param id0 The mesh node at the start of the edge.
     * \param id1 The mesh node at the end of the edge.
     *
     * \return A parametric position t [0,1] where we locate \a clipValues in [d0,d1].
     */
    AXOM_HOST_DEVICE
    FieldType computeWeight(axom::IndexType AXOM_UNUSED_PARAM(zone_index),
                            ConnectivityType id0,
                            ConnectivityType id1) const
    {
      const auto d0 = static_cast<FieldType>(m_fieldView[id0]);
      const auto d1 = static_cast<FieldType>(m_fieldView[id1]);
      constexpr FieldType tiny = 1.e-09;
      return axom::utilities::clampVal(
        axom::utilities::abs(m_fieldValue - d0) / (axom::utilities::abs(d1 - d0) + tiny),
        FieldType(0),
        FieldType(1));
    }

    axom::ArrayView<FieldStorageType> m_fieldView {};
    FieldType m_fieldValue {};
  };

  /*!
   * \brief Initialize the intersector.
   *
   * \param[in] topologyView (unused) View of the input topology.
   * \param[in] coordsetView (unused) View of the input coordset.
   * \param[in] n_options Extraction options.
   * \param[in] n_topology Input topology.
   * \param[in] n_coordset (unused) Input coordset.
   * \param[in] n_fields Input fields.
   */
  void initialize(const TopologyView& AXOM_UNUSED_PARAM(topologyView),
                  const CoordsetView& AXOM_UNUSED_PARAM(coordsetView),
                  const conduit::Node& n_options,
                  const conduit::Node& n_topology,
                  const conduit::Node& AXOM_UNUSED_PARAM(n_coordset),
                  const conduit::Node& n_fields)
  {
    namespace utils = axom::bump::utilities;
    const int allocator_id = getAllocatorID();

    // Get the field name and value.
    FieldOptions opts(n_options);
    m_view.m_fieldValue = opts.value();

    // Make sure the clipField is the right data type and store access to it in the view.
    const conduit::Node& n_field = n_fields.fetch_existing(opts.field());
    const conduit::Node& n_field_values = n_field["values"];
    const std::string association = utils::fieldAssociation(n_field);
    SLIC_ERROR_IF(association != "vertex",
                  axom::fmt::format("The clip field '{}' must be vertex-associated, but its "
                                    "association is '{}'.",
                                    opts.field(),
                                    association));

    // A mismatched padded layout would make topology node ids address the wrong values.
    utils::validateVertexFieldIndexing(n_topology, n_field, opts.field());

    SLIC_ASSERT(!n_field_values.dtype().is_object());
    if(n_field_values.dtype().id() == utils::cpp2conduit<FieldStorageType>::id)
    {
      // Make a view.
      m_view.m_fieldView = utils::make_array_view<FieldStorageType>(n_field_values);
    }
    else
    {
      // Convert to the storage type.
      const IndexType n = static_cast<IndexType>(n_field_values.dtype().number_of_elements());
      m_fieldData =
        axom::Array<FieldStorageType>(axom::ArrayOptions::Uninitialized(), n, n, allocator_id);
      m_view.m_fieldView = m_fieldData.view();
      views::nodeToArrayView(n_field_values,
                             [&](auto clip_field_view_src) { copyValues(clip_field_view_src); });
    }
  }

  /*!
   * \brief Determine the name of the topology on which to operate.
   * \param n_input The input mesh node.
   * \param n_options The options.
   * \return The name of the toplogy on which to operate.
   */
  std::string getTopologyName(const conduit::Node& n_input, const conduit::Node& n_options) const
  {
    // Get the topo name.
    FieldOptions opts(n_options);
    const conduit::Node& n_fields = n_input.fetch_existing("fields");
    const conduit::Node& n_field = n_fields.fetch_existing(opts.field());
    return utilities::fieldTopology(n_field);
  }

  /*!
   * \brief Return a new instance of the view.
   * \return A new instance of the view.
   */
  View view() const { return m_view; }

// The following members are private (unless using CUDA)
#if !defined(__CUDACC__)
private:
#endif

  /*!
   * \brief Copy values from srcView into m_fieldData.
   *
   * \param src_view The source data view.
   */
  template <typename DataView>
  void copyValues(DataView src_view)
  {
    auto clip_field_view = m_fieldData.view();
    axom::for_all<ExecSpace>(src_view.size(), [=] AXOM_HOST_DEVICE(axom::IndexType index) {
      clip_field_view[index] = static_cast<FieldStorageType>(src_view[index]);
    });
  }

  axom::Array<FieldStorageType> m_fieldData {};
  View m_view {};
  int m_allocator_id;
};

}  // end namespace extraction
}  // end namespace bump
}  // end namespace axom
