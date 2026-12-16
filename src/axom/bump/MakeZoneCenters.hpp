// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core.hpp"
#include "axom/bump/utilities/conduit_memory.hpp"
#include "axom/bump/utilities/conduit_traits.hpp"
#include "axom/bump/utilities/blueprint_utilities.hpp"
#include "axom/bump/views/view_utilities.hpp"
#include "axom/primal/geometry/Point.hpp"
#include "axom/primal/geometry/Vector.hpp"
#include "axom/sidre/core/ConduitMemory.hpp"
#include "axom/slic.hpp"

#include <conduit/conduit.hpp>

namespace axom
{
namespace bump
{

/*!
 * \brief Makes a centroids field using the input topology and coordset views.
 *
 * \tparam ExecSpace The execution space for the algorithm.
 * \tparam TopologyView The topology view type.
 * \tparam CoordsetView The coordset view type.
 *
 */
template <typename ExecSpace, typename TopologyView, typename CoordsetView>
class MakeZoneCenters
{
public:
  /*!
   * \brief Constructor
   *
   * \param topologyView The view for the input topology.
   * \param coordsetView The view for the input coordset.
   */
  MakeZoneCenters(const TopologyView& topologyView, const CoordsetView& coordsetView)
    : m_topologyView(topologyView)
    , m_coordsetView(coordsetView)
    , m_allocator_id(axom::execution_space<ExecSpace>::allocatorID())
  { }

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
   * \brief Create a new field from the input topology and place it in \a n_output.
   *
   * \param n_topology The node that contains the input topology.
   * \param n_coordset The input coordset that we're blending.
   * \param[out] n_outputField The output node that will contain the new zone centers field.
   *
   * \note The coordset view must agree with the coordset in n_coordset. We pass both
   *       a view and the coordset node since the view may not be able to contain
   *       some coordset metadata and remain trivially copyable.
   */
  void execute(const conduit::Node& n_topology,
               const conduit::Node& n_coordset,
               conduit::Node& n_outputField) const
  {
    const auto numZones = m_topologyView.numberOfZones();
    const int allocatorID = getAllocatorID();
    // Select all zones.
    axom::Array<axom::IndexType> selectedZones(numZones, numZones, allocatorID);
    auto selectedZonesView = selectedZones.view();
    axom::for_all<ExecSpace>(numZones, [=] AXOM_HOST_DEVICE(axom::IndexType index) {
      selectedZonesView[index] = index;
    });
    // Make the zone centers.
    execute(selectedZonesView, n_topology, n_coordset, n_outputField);
  }

  /*!
   * \brief Create a new field from the input topology and place it in \a n_output.
   *
   * \param selectedZonesView A view that contains a list of selected zones.
   * \param n_topology The node that contains the input topology.
   * \param n_coordset The input coordset that we're blending.
   * \param[out] n_outputField The output node that will contain the new zone centers field.
   *
   * \note The coordset view must agree with the coordset in n_coordset. We pass both
   *       a view and the coordset node since the view may not be able to contain
   *       some coordset metadata and remain trivially copyable.
   *
   * \note When passing selectedZones that is a subset of the zones in the mesh,
   *       be aware that the generated field may not be the right length for the
   *       input topology. This is okay because we may be using this routine to
   *       generate a field that is repurposed some other way.
   */
  void execute(axom::ArrayView<axom::IndexType> selectedZonesView,
               const conduit::Node& n_topology,
               const conduit::Node& n_coordset,
               conduit::Node& n_outputField) const
  {
    using value_type = typename CoordsetView::value_type;
    using PointType = typename CoordsetView::PointType;
    using VectorType = axom::primal::Vector<value_type, PointType::DIMENSION>;
    namespace utils = axom::bump::utilities;

    SLIC_ERROR_IF(!axom::bump::views::hasCompatibleMemory<ExecSpace>(m_topologyView),
                  "Topology is not compatible with execution space.");
    SLIC_ERROR_IF(!axom::bump::views::hasCompatibleMemory<ExecSpace>(m_coordsetView),
                  "Coordset is not compatible with execution space.");
    SLIC_ERROR_IF(!axom::bump::views::hasCompatibleMemory<ExecSpace>(selectedZonesView),
                  "Selected zones are not compatible with execution space.");

    // Get the axis names for the output components.
    std::vector<std::string> axes(utils::coordsetAxes(n_coordset));

    const auto nComponents = axes.size();
    SLIC_ASSERT(PointType::DIMENSION == nComponents);

    const auto conduitAllocatorId =
      axom::sidre::ConduitMemory::axomAllocIdToConduit(getAllocatorID());

    n_outputField.reset();
    n_outputField["association"] = "element";
    n_outputField["topology"] = n_topology.name();
    conduit::Node& n_values = n_outputField["values"];

    // Determine output size.
    const auto outputSize = selectedZonesView.size();

    // Make output nodes using axis names from the input coordset. Make array views too.
    axom::StackArray<axom::ArrayView<value_type>, PointType::DIMENSION> compViews;
    for(size_t i = 0; i < nComponents; i++)
    {
      // Allocate data in the Conduit node and make a view.
      conduit::Node& comp = n_values[axes[i]];
      comp.set_allocator(conduitAllocatorId);
      comp.set(conduit::DataType(utils::cpp2conduit<value_type>::id, outputSize));
      compViews[i] = utils::make_array_view<value_type>(comp);
    }

    const TopologyView deviceTopoView(m_topologyView);
    const CoordsetView deviceCoordsetView(m_coordsetView);

    // Blend the nodes in each zone to make a center point.
    axom::for_all<ExecSpace>(outputSize, [=] AXOM_HOST_DEVICE(axom::IndexType zi) {
      const auto zoneIndex = selectedZonesView[zi];
      const auto zone = deviceTopoView.zone(zoneIndex);
      const axom::IndexType nnodes = zone.numberOfNodes();

      VectorType blended {};

      // Blend points for this zone.
      for(IndexType i = 0; i < nnodes; i++)
      {
        const auto index = zone.getId(i);
        blended += VectorType(deviceCoordsetView[index]);
      }
      blended = blended / static_cast<value_type>(nnodes);

      // Store the point into the Conduit component arrays.
      for(int comp = 0; comp < PointType::DIMENSION; comp++)
      {
        compViews[comp][zi] = blended[comp];
      }
    });
  }

private:
  TopologyView m_topologyView;
  CoordsetView m_coordsetView;
  int m_allocator_id;
};

}  // end namespace bump
}  // end namespace axom
