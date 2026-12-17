// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core.hpp"

namespace axom::bump
{
/*!
 * \brief This class contains views of blend data. BlendData contains the recipe
 *        for taking existing node values (e.g. coordinates, fields) and making
 *        new values that consist of node values that have been blended together
 *        in some way such as when it is necessary to introduce a new node along
 *        an edge or a new interior point.
 *
 *        The BlendData can be created and reused to make new coordsets and fields.
 *
 *        Field data are sampled using m_originalIdsView which is a compact list
 *        of the original node ids that we want to preserve without any blending.
 *
 *        This stream is followed by a second stream of data made using the field
 *        and the blend groups. Each blend group has m_blendGroupSizesView[i] elements,
 *        starts at m_blendGroupStartView[i] and uses values from the m_blendIdsView,
 *        m_blendCoeffView members to blend the data values.
 *        For packed edge pairs, the sizes and starts are implicit and both views are empty.
 *
 * Example:
 * \verbatim
 *  Quad 0123    Make new points A,B,C using BlendGroup
 *
 *  3        2   A is 50% along the segment 0,1
 *  *--------*   B is in the center of quad 0123
 *  |        C   C is 75% along the segment 1,2
 *  |    B   |
 *  |        |   There are 3 blend groups (A,B,C)
 *  *----A---*
 *  0        1   blendGroupSizesView = {2, 4, 2};
 *               blendGroupStartView = {0, 2, 6};
 *               blendIdsView = {0, 1,       // A
 *                               0, 1, 2, 3, // B
 *                               1, 2};      // C
 *               blendCoeffView = {0.5, 0.5,               // A
 *                                 0.25, 0.25, 0.25, 0.25, // B
 *                                 0.25, 0.75};            // C
 * \endverbatim
 *   
 * \endcode
 */
struct BlendData
{
  using IndexView = axom::ArrayView<IndexType>;
  using CoeffView = axom::ArrayView<float>;

  IndexView m_originalIdsView {};      //!< Indices of original node ids.
  IndexView m_selectedIndicesView {};  //!< Indices of the selected blend groups.
  IndexView m_blendGroupSizesView {};  //!< Number of ids/weights in each blend group.
  IndexView m_blendGroupStartView {};  //!< Starting offset for a blend group in ids.
  IndexView m_blendIdsView {};         //!< Ids that make up blend groups.
  CoeffView m_blendCoeffView {};       //!< Weights that make up blend groups.

  /// Packed edges omit both the group size and start views.
  AXOM_HOST_DEVICE bool hasFixedSizeEdges() const { return m_blendGroupSizesView.empty(); }

  AXOM_HOST_DEVICE IndexType groupSize(IndexType i) const
  {
    return hasFixedSizeEdges() ? 2 : m_blendGroupSizesView[i];
  }

  AXOM_HOST_DEVICE IndexType groupStart(IndexType i) const
  {
    return hasFixedSizeEdges() ? 2 * i : m_blendGroupStartView[i];
  }
};

/*!
 * \brief Return the number of blend groups in the BlendData (the number of values produced from the BlendData)
 *
 * \param blend The BlendData we're querying.
 *
 * \return The number of blend groups in the BlendData.
 */
AXOM_HOST_DEVICE
inline axom::IndexType numberOfValues(const BlendData& blend)
{
  return blend.hasFixedSizeEdges() ? blend.m_blendIdsView.size() / 2
                                   : blend.m_blendGroupSizesView.size();
}

}  // end namespace axom::bump
