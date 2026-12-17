// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core.hpp"
#include "axom/slic.hpp"
#include "axom/bump/utilities/utilities.hpp"
#include "axom/bump/BlendData.hpp"

#include <cstdint>
#include <type_traits>

namespace axom::bump::extraction
{
/*!
 * \brief This class encapsulates the logic for building blend groups.
 *
 * \tparam ExecSpace The execution space where the algorithm will run.
 * \tparam NamingPolicyView The type of a view that can access functionality in the naming policy that is used to make nodeids.
 * \tparam EdgeOnly Each blend group consists of exactly two edge endpoints.
 *
 * \note The class only contains views to data so it can be copied into lambdas.
 */
template <typename ExecSpace, typename NamingPolicyView, bool EdgeOnly = false>
class BlendGroupBuilder
{
public:
  using KeyType = typename NamingPolicyView::KeyType;
  // Edge counts are scanned in place before the packed storage size is checked.
  using GroupCount = std::conditional_t<EdgeOnly, std::int64_t, IndexType>;

  BlendGroupBuilder() : m_state(), m_allocator_id(axom::execution_space<ExecSpace>::allocatorID())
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
   * \brief This struct holds the views that represent data for blend groups.
   */
  struct State
  {
    // clang-format off
    IndexType m_nzones {};
    NamingPolicyView m_namingView {};

    axom::ArrayView<GroupCount> m_blendGroupsView {};       // Counts per zone, then cumulative ends for edge pairs.
    axom::ArrayView<IndexType> m_blendGroupsLenView {};     // total size of blend group data for each zone.
    axom::ArrayView<IndexType> m_blendOffsetView {};        // The offset of each zone's blend groups.
    axom::ArrayView<IndexType> m_blendGroupOffsetsView {};  // Start of each zone's blend group data.

    axom::ArrayView<KeyType>   m_blendNamesView {};         // Blend group names
    axom::ArrayView<IndexType> m_blendGroupSizesView {};    // Size of individual blend group.
    axom::ArrayView<IndexType> m_blendGroupStartView {};    // Start of individual blend group's data in m_blendIdsView/m_blendCoeffView.
    axom::ArrayView<IndexType> m_blendIdsView {};           // blend group ids.
    axom::ArrayView<float>     m_blendCoeffView {};         // blend group weights.

    axom::ArrayView<KeyType>   m_blendUniqueNamesView {};   // Unique names of blend groups.
    axom::ArrayView<IndexType> m_blendUniqueIndicesView {}; // Indices of the unique names in blend group definitions.
    axom::ArrayView<IndexType> m_uniqueIndexOfGroupView {}; // Optional: unique name index of each blend group.
    // clang-format on

    AXOM_HOST_DEVICE
    IndexType groupOffset(IndexType zoneIndex) const
    {
      if constexpr(EdgeOnly)
      {
        return zoneIndex == 0 ? 0 : static_cast<IndexType>(m_blendGroupsView[zoneIndex - 1]);
      }
      return m_blendGroupOffsetsView[zoneIndex];
    }
  };

  /*!
   * \brief Access the state views.
   * \return A reference to the state.
   */
  State& state() { return m_state; }
  const State& state() const { return m_state; }

  /*!
   * \brief Provide a hint to the naming policy view so it can do narrowing.
   *
   * \param nnodes The number of nodes in the input mesh.
   */
  void setNamingPolicy(const NamingPolicyView& view) { m_state.m_namingView = view; }

  /*!
   * \brief Set the number of zones.
   *
   * \param blendGroupsView The view that holds the number of blend groups for each zone.
   * \param blendGroupsLenView The view that holds the size of the blend group data for each zone.
   */
  void setBlendGroupSizes(const axom::ArrayView<GroupCount>& blendGroupsView,
                          const axom::ArrayView<IndexType>& blendGroupsLenView)
  {
    m_state.m_nzones = blendGroupsView.size();
    m_state.m_blendGroupsView = blendGroupsView;
    m_state.m_blendGroupsLenView = blendGroupsLenView;
  }

  /*!
   * \brief Compute the total sizes of blend group storage.
   * \note For edge pairs this also replaces the per-zone counts with cumulative ends.
   *       Call once after filling the counts.
   *
   * \param[out] bgSum The total number of blend groups for all zones.
   * \param[out] bgLenSum The total size of blend group data for all zones.
   * \return False if the packed edge storage would exceed the IndexType range.
   */
  bool computeBlendGroupSizes(IndexType& bgSum, IndexType& bgLenSum)
  {
    AXOM_ANNOTATE_SCOPE("computeBlendGroupSizes");
    auto localBlendGroupsView = m_state.m_blendGroupsView;
    if constexpr(EdgeOnly)
    {
      GroupCount count = 0;
      if(!localBlendGroupsView.empty())
      {
        axom::inclusive_scan_inplace<ExecSpace>(localBlendGroupsView);
        axom::copy(&count, localBlendGroupsView.data() + m_state.m_nzones - 1, sizeof(count));
      }
      if(count > axom::numeric_limits<IndexType>::max() / 2)
      {
        return false;
      }
      bgSum = static_cast<IndexType>(count);
      bgLenSum = 2 * bgSum;
    }
    else
    {
      axom::ReduceSum<ExecSpace, IndexType> blendGroups_sum(0);
      axom::ReduceSum<ExecSpace, IndexType> blendGroupLen_sum(0);
      const auto localBlendGroupsLenView = m_state.m_blendGroupsLenView;
      axom::for_all<ExecSpace>(m_state.m_nzones, [=] AXOM_HOST_DEVICE(axom::IndexType zoneIndex) {
        blendGroups_sum += localBlendGroupsView[zoneIndex];
        blendGroupLen_sum += localBlendGroupsLenView[zoneIndex];
      });
      bgSum = blendGroups_sum.get();
      bgLenSum = blendGroupLen_sum.get();
    }
    return true;
  }

  /*!
   * \brief Set the views for the blend group offsets and then fill them using a scan.
   *
   * \param blendOffsetView The offsets to each blend group for views sized: view[blendGroupSum].
   * \param blendGroupOffsetsView The offsets to each zone's blend groups data.
   */
  void setBlendGroupOffsets(const axom::ArrayView<IndexType>& blendOffsetView,
                            const axom::ArrayView<IndexType>& blendGroupOffsetsView)
  {
    m_state.m_blendOffsetView = blendOffsetView;
    m_state.m_blendGroupOffsetsView = blendGroupOffsetsView;
  }

  /*!
   * \brief Compute offsets for variable-size groups.
   *
   * \note Edge pairs already have cumulative ends from computeBlendGroupSizes().
   */
  void computeBlendGroupOffsets()
  {
    AXOM_ANNOTATE_SCOPE("computeBlendGroupOffsets");
    if constexpr(!EdgeOnly)
    {
      axom::exclusive_scan<ExecSpace>(m_state.m_blendGroupsLenView, m_state.m_blendOffsetView);
      axom::exclusive_scan<ExecSpace>(m_state.m_blendGroupsView, m_state.m_blendGroupOffsetsView);
    }
  }

  /*!
   * \brief Set the views that we'll use for blend groups.
   * \note Edge-only builders ignore the size and start views.
   *       Each group occupies two consecutive entries in the id and weight arrays.
   */
  void setBlendViews(const axom::ArrayView<KeyType>& blendNames,
                     const axom::ArrayView<IndexType>& blendGroupSizes,
                     const axom::ArrayView<IndexType>& blendGroupStart,
                     const axom::ArrayView<IndexType>& blendIds,
                     const axom::ArrayView<float>& blendCoeff)
  {
    m_state.m_blendNamesView = blendNames;
    m_state.m_blendIdsView = blendIds;
    m_state.m_blendCoeffView = blendCoeff;
    if constexpr(EdgeOnly)
    {
      SLIC_ASSERT(blendIds.size() == blendCoeff.size());
      SLIC_ASSERT(blendIds.size() % 2 == 0 && blendIds.size() / 2 == blendNames.size());
      SLIC_ASSERT(blendIds.minStride() == 1 && blendCoeff.minStride() == 1);
    }
    else
    {
      m_state.m_blendGroupSizesView = blendGroupSizes;
      m_state.m_blendGroupStartView = blendGroupStart;
    }
  }

  /*!
   * \brief Set the unique blend group names and their index mappings.
   *
   * \param uniqueNames A view containing unique, sorted blend group names.
   * \param uniqueIndices A view containing the original blend group index for each unique name.
   * \param uniqueIndexOfGroup Optional index of each blend group in \a uniqueNames.
   *        Omitting this view clears any previous mapping and restores binary search.
   */
  void setUniqueNames(const axom::ArrayView<KeyType>& uniqueNames,
                      const axom::ArrayView<IndexType>& uniqueIndices,
                      const axom::ArrayView<IndexType>& uniqueIndexOfGroup = {})
  {
    m_state.m_blendUniqueNamesView = uniqueNames;
    m_state.m_blendUniqueIndicesView = uniqueIndices;
    m_state.m_uniqueIndexOfGroupView = uniqueIndexOfGroup;
  }

  /*!
   * \brief Get the blend names view.
   * \return The blend names view.
   */
  const axom::ArrayView<KeyType>& blendNames() const { return m_state.m_blendNamesView; }

  /*!
   * \brief This class helps us manage blend group creation and usage for blend groups within a single zone.
   */
  class zone_blend_groups
  {
  public:
    /*!
     * \brief Return the number of blend groups for this zone.
     * \return The number of blend groups for this zone.
     */
    AXOM_HOST_DEVICE
    inline IndexType numGroups() const
    {
      const auto count = m_state->m_blendGroupsView[m_zoneIndex];
      if constexpr(EdgeOnly)
      {
        return static_cast<IndexType>(count) - m_state->groupOffset(m_zoneIndex);
      }
      else
      {
        return count;
      }
    }

    /*!
     * \brief Set the number of blend groups and total size of the blend groups for a zone.
     * \pre Counts have not yet been scanned.
     *
     * \param zoneIndex The index of the zone we're initializing.
     * \param nBlendGroups The number of blend groups in this zone.
     * \param blendGroupSize The size of all of the blend groups in this zone.
     */
    AXOM_HOST_DEVICE
    inline void setNumGroups(IndexType nBlendGroups, IndexType blendGroupsSize)
    {
      m_state->m_blendGroupsView[m_zoneIndex] = nBlendGroups;
      if constexpr(!EdgeOnly)
      {
        m_state->m_blendGroupsLenView[m_zoneIndex] = blendGroupsSize;
      }
    }

    /*!
     * \brief Start creating a new blend group within the allocated space for this zone.
     */
    AXOM_HOST_DEVICE
    inline void beginGroup() { m_numIds = 0; }

    /*!
     * \brief Add a new blend point in the current blend group.
     *
     * \param id The node id that will be used for blending.
     * \param weight The weight that will be used for blending.
     */
    AXOM_HOST_DEVICE
    inline void add(IndexType id, float weight)
    {
      SLIC_ASSERT(!EdgeOnly || m_numIds < 2);
      const auto offset = m_startOffset + m_numIds;
      m_state->m_blendIdsView[offset] = id;
      m_state->m_blendCoeffView[offset] = weight;
      ++m_numIds;
    }

    /*!
     * \brief End the current blend group, storing its name, size, etc.
     */
    AXOM_HOST_DEVICE
    inline void endGroup()
    {
      if constexpr(EdgeOnly)
      {
        SLIC_ASSERT(m_numIds == 2);
      }
      else
      {
        m_state->m_blendGroupStartView[m_blendGroupId] = m_startOffset;
        m_state->m_blendGroupSizesView[m_blendGroupId] = m_numIds;
      }

      // Store "name" of blend group.
      KeyType blendName =
        m_state->m_namingView.makeName(m_state->m_blendIdsView.data() + m_startOffset, m_numIds);

      m_state->m_blendNamesView[m_blendGroupId] = blendName;
#if defined(AXOM_DEBUG) && !defined(AXOM_DEVICE_CODE)
      const float w = weightSum();
      constexpr float EPS = 1.e-5;
      if(w < (1. - EPS) || w > (1. + EPS))
      {
        SLIC_ERROR(fmt::format("Invalid blend group weights w={}.", w));
        print(std::cout);
      }
#endif
      m_startOffset += m_numIds;
      m_blendGroupId++;
    }

    /*!
     * \brief Return the sum of the weights for the current blend group.
     * \note The blendGroup must have finished construction.
     * \return The sum of weights, which should be about 1.
     */
    AXOM_HOST_DEVICE
    inline float weightSum() const
    {
      const auto numIds = size();
      float w = 0.f;
      for(IndexType i = 0; i < numIds; i++)
      {
        w += weight(i);
      }
      return w;
    }

    /*!
     * \brief Return the size for the current blend group.
     * \note The blendGroup must have finished construction.
     * \return The size of the current blend group.
     */
    AXOM_HOST_DEVICE
    inline IndexType size() const
    {
      return EdgeOnly ? 2 : m_state->m_blendGroupSizesView[m_blendGroupId];
    }

    /*!
     * \brief Return the index'th weight in the blend group.
     * \note The blendGroup must have finished construction.
     * \return The index'th weight.
     */
    AXOM_HOST_DEVICE
    inline float weight(int index) const { return m_state->m_blendCoeffView[start() + index]; }

    /*!
     * \brief Return the index'th weight in the blend group.
     * \note The blendGroup must have finished construction.
     * \return The index'th weight.
     */
    AXOM_HOST_DEVICE
    inline IndexType id(int index) const { return m_state->m_blendIdsView[start() + index]; }

    /*!
     * \brief Return the name of the current blend group.
     * \return The name of the current blend group.
     */
    AXOM_HOST_DEVICE
    inline KeyType name() const { return m_state->m_blendNamesView[m_blendGroupId]; }

    /*!
     * \brief Return index of the current blend group in the unique blend groups.
     * \return The unique index of the current blend group.
     */
    AXOM_HOST_DEVICE
    inline IndexType uniqueBlendGroupIndex() const
    {
      if(!m_state->m_uniqueIndexOfGroupView.empty())
      {
        return m_state->m_uniqueIndexOfGroupView[m_blendGroupId];
      }
      return axom::utilities::binary_search(m_state->m_blendUniqueNamesView, name());
    }

    /*!
     * \brief Advance to the next blend group.
     */
    AXOM_HOST_DEVICE
    inline void operator++() { m_blendGroupId++; }

    /*!
     * \brief Advance to the next blend group.
     */
    AXOM_HOST_DEVICE
    inline void operator++(int) { m_blendGroupId++; }

#if !defined(AXOM_DEVICE_CODE)
    /*!
     * \brief Print the current blend group to a stream.
     * \param os The stream to which the blend group will print.
     */
    void print(std::ostream& os) const
    {
      const auto n = size();
      const auto offset = start();
      os << "-\n";
      os << " zoneIndex: " << m_zoneIndex << std::endl;
      os << " blendGroupId: " << m_blendGroupId << std::endl;
      os << " size: " << n << std::endl;
      os << " offset: " << offset << std::endl;

      const IndexType* ids = m_state->m_blendIdsView.data() + offset;
      os << " ids: [";
      for(int bi = 0; bi < n; bi++)
      {
        if(bi > 0) os << ", ";
        os << ids[bi];
      }
      os << "]";
      os << "\n";
      const float* weights = m_state->m_blendCoeffView.data() + offset;
      os << " weights: [";
      for(int bi = 0; bi < n; bi++)
      {
        if(bi > 0) os << ", ";
        os << weights[bi];
      }
      os << "]\n";
      os << " name: " << m_state->m_blendNamesView[m_blendGroupId];
      os << "\n";
    }
#endif

    /*!
     * \brief Return the current blend group's ids.
     * \return The current blend group's ids.
     * \note This method should not be used if blend groups are still being constructed.
     */
    axom::ArrayView<IndexType> ids() const
    {
      return axom::ArrayView<IndexType>(m_state->m_blendIdsView.data() + start(), size());
    }

    /*!
     * \brief Return the current blend group's ids.
     * \return The current blend group's ids.
     * \note This method should not be used if blend groups are still being constructed.
     */
    axom::ArrayView<float> weights() const
    {
      return axom::ArrayView<float>(m_state->m_blendCoeffView.data() + start(), size());
    }

  private:
    friend class BlendGroupBuilder;

    AXOM_HOST_DEVICE IndexType start() const
    {
      return EdgeOnly ? 2 * m_blendGroupId : m_state->m_blendGroupStartView[m_blendGroupId];
    }

    IndexType m_zoneIndex;     // The zone that owns this set of blend groups.
    IndexType m_blendGroupId;  // The global blend group index within this current zone.
    IndexType m_startOffset;   // The data offset for the first ids/weights in this blend group.
    IndexType m_numIds {0};    // Number of entries written to the current group.
    State* m_state;            // Pointer to the main state.
  };

  /*!
   * \brief Return a zone_blend_groups object for the current zone so we can add blend groups.
   *
   * \param zoneIndex The zone whose blend groups we want to edit.
   *
   * \note This method must be marked const because we can call it from host/device lambdas.
   *       we pass a non-const State reference to the zone_blend_groups that we construct
   *       so we can write into the blend group data.
   */
  AXOM_HOST_DEVICE
  zone_blend_groups blendGroupsForZone(IndexType zoneIndex) const
  {
    zone_blend_groups groups;
    // The zone that owns this set of blend groups.
    groups.m_zoneIndex = zoneIndex;

    // Global blend group id for the first blend group in this zone.
    groups.m_blendGroupId = m_state.groupOffset(zoneIndex);
    groups.m_startOffset =
      EdgeOnly ? 2 * groups.m_blendGroupId : m_state.m_blendOffsetView[zoneIndex];

    groups.m_state = const_cast<State*>(&m_state);
    return groups;
  }

  /*!
   * \brief Filter out single node blend groups from the unique names.
   *
   * \param[out] newUniqueNames An array that will contain the data for the
   *                            new unique names, if we need to make it.
   * \param[out] newUniqueIndices An array that will contain the data for the
   *                              new unique indices, if we need to make it.
   *
   * \note If names are removed, the per-group index mapping is discarded
   *       and uniqueBlendGroupIndex() searches the new unique names instead.
   */
  void filterUnique(axom::Array<KeyType>& newUniqueNames,
                    axom::Array<axom::IndexType>& newUniqueIndices)
  {
    AXOM_ANNOTATE_SCOPE("filterUnique");
    if constexpr(EdgeOnly)
    {
      return;
    }
    const auto nIndices = m_state.m_blendUniqueIndicesView.size();

    if(nIndices > 0)
    {
      using MaskType = typename axom::bump::utilities::mask_traits<ExecSpace, int>::type;
      const int allocatorID = getAllocatorID();

      // Make a mask of selected indices have more than one id in their blend group.
      axom::Array<MaskType> mask(nIndices, nIndices, allocatorID);
      auto maskView = mask.view();
      axom::ReduceSum<ExecSpace, int> mask_reduce(0);
      State deviceState(m_state);
      axom::for_all<ExecSpace>(nIndices, [=] AXOM_HOST_DEVICE(axom::IndexType index) {
        const auto uniqueIndex = deviceState.m_blendUniqueIndicesView[index];
        const int m = (deviceState.m_blendGroupSizesView[uniqueIndex] > 1) ? 1 : 0;
        maskView[index] = static_cast<MaskType>(m);
        mask_reduce += m;
      });
      // If we need to filter, do it.
      const int mask_count = mask_reduce.get();

      if(mask_count < nIndices)
      {
        // Make offsets.
        axom::Array<int> offset(nIndices, nIndices, allocatorID);
        auto offsetView = offset.view();
        axom::exclusive_scan<ExecSpace>(maskView, offsetView);

        // Make new unique data where we compress out blend groups that had 1 node.
        newUniqueNames = axom::Array<KeyType>(mask_count, mask_count, allocatorID);
        newUniqueIndices = axom::Array<IndexType>(mask_count, mask_count, allocatorID);

        auto newUniqueNamesView = newUniqueNames.view();
        auto newUniqueIndicesView = newUniqueIndices.view();
        axom::for_all<ExecSpace>(nIndices, [=] AXOM_HOST_DEVICE(axom::IndexType index) {
          if(maskView[index] > 0)
          {
            const auto offset = offsetView[index];
            newUniqueNamesView[offset] = deviceState.m_blendUniqueNamesView[index];
            newUniqueIndicesView[offset] = deviceState.m_blendUniqueIndicesView[index];
          }
        });

        setUniqueNames(newUniqueNamesView, newUniqueIndicesView);
      }
    }
  }

  /*!
   * \brief Make a BlendData object from the views in this object.
   *
   * \return A BlendData object suitable for making new fields and coordsets.
   */
  axom::bump::BlendData makeBlendData() const
  {
    axom::bump::BlendData blend;

    blend.m_selectedIndicesView =
      m_state.m_blendUniqueIndicesView;  // We'll use these to select just the unique indices
    blend.m_blendGroupSizesView = m_state.m_blendGroupSizesView;
    blend.m_blendGroupStartView = m_state.m_blendGroupStartView;
    blend.m_blendIdsView = m_state.m_blendIdsView;
    blend.m_blendCoeffView = m_state.m_blendCoeffView;

    return blend;
  }

private:
  State m_state;
  int m_allocator_id;
};

}  // end namespace axom::bump::extraction
