// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core.hpp"
#include "axom/slic.hpp"
#include "axom/bump/views/BasicIndexing.hpp"
#include "axom/bump/views/Shapes.hpp"

namespace axom
{
namespace bump
{
namespace views
{

/*!
 * \brief This class provides a view for Conduit/Blueprint single shape unstructured grids.
 *
 * \tparam IndexT The index type that will be used for connectivity, etc.
 * \tparam ShapeT The shape type.
 */
template <typename ShapeT>
class UnstructuredTopologySingleShapeView
{
public:
  using ShapeType = ShapeT;
  using ConnectivityType = typename ShapeType::ConnectivityType;
  using ConnectivityView = axom::ArrayView<ConnectivityType>;
  using IndexingPolicy = BasicIndexing;

  /*!
   * \brief Constructor
   *
   * \param conn The mesh connectivity.
   */
  AXOM_HOST_DEVICE
  UnstructuredTopologySingleShapeView(const ConnectivityView& conn)
    : m_connectivityView(conn)
    , m_sizesView()
    , m_offsetsView()
    , m_indexing()
  {
    static_assert(!ShapeType::is_variable_size());
    m_indexing.m_size = numberOfZones();
  }

  /*!
   * \brief Constructor
   *
   * \param conn The mesh connectivity.
   * \param sizes The number of nodes in each zone.
   * \param offsets The offset to each zone in the connectivity.
   */
  AXOM_HOST_DEVICE
  UnstructuredTopologySingleShapeView(const ConnectivityView& conn,
                                      const ConnectivityView& sizes,
                                      const ConnectivityView& offsets)
    : m_connectivityView(conn)
    , m_sizesView(sizes)
    , m_offsetsView(offsets)
    , m_indexing(sizes.size())
  {
#if !defined(AXOM_DEVICE_CODE)
    SLIC_ERROR_IF(m_offsetsView.size() != m_sizesView.size(),
                  "Array views for sizes,offsets are different sizes.");
#endif
  }

  /*!
   * \brief Return the dimension of the shape.
   *
   * \return The dimension of the shape.
   */
  AXOM_HOST_DEVICE static constexpr int dimension() { return ShapeType::dimension(); }

  /*!
   * \brief Return the number of zones.
   *
   * \return The number of zones.
   */
  AXOM_HOST_DEVICE inline IndexType numberOfZones() const
  {
    IndexType nz = 0;
    if constexpr(ShapeType::is_variable_size())
    {
      nz = m_sizesView.size();
    }
    else
    {
      const auto sizesSize = m_sizesView.size();
      const auto connSize = m_connectivityView.size();
      nz = (sizesSize != 0) ? sizesSize : (connSize / ShapeType::numberOfNodes());
    }
    return nz;
  }

  /*!
   * \brief Return the size of the connectivity.
   *
   * \return The size of the connectivity.
   */
  AXOM_HOST_DEVICE inline IndexType connectivitySize() const { return m_connectivityView.size(); }

  /*!
   * \brief Return the size of the connectivity.
   *
   * \return The size of the connectivity.
   */
  AXOM_HOST_DEVICE inline const IndexingPolicy& indexing() const { return m_indexing; }

  /*!
   * \brief Return a zone.
   *
   * \param zoneIndex The requested zone.
   *
   * \return The requested zone.
   */
  /// @{
  template <bool _variable_size = ShapeType::is_variable_size()>
  AXOM_HOST_DEVICE typename std::enable_if<_variable_size, ShapeType>::type zone(
    axom::IndexType zoneIndex) const
  {
    SLIC_ASSERT(zoneIndex < numberOfZones());

    return ShapeType(ConnectivityView(m_connectivityView.data() + m_offsetsView[zoneIndex],
                                      m_sizesView[zoneIndex]));
  }

  template <bool _variable_size = ShapeType::is_variable_size()>
  AXOM_HOST_DEVICE typename std::enable_if<!_variable_size, ShapeType>::type zone(
    axom::IndexType zoneIndex) const
  {
    SLIC_ASSERT(zoneIndex < numberOfZones());

    if(m_sizesView.empty())
    {
      return ShapeType(ConnectivityView(m_connectivityView.data() + ShapeType::zoneOffset(zoneIndex),
                                        ShapeType::numberOfNodes()));
    }

    return ShapeType(ConnectivityView(m_connectivityView.data() + m_offsetsView[zoneIndex],
                                      m_sizesView[zoneIndex]));
  }
  /// @}

  /*!
   * \brief Checks whether the view contains data whose allocators match using the supplied function.
   *
   * \param usesAllocId A function that returns whether an allocator matches.
   *
   * \return True if the view data are compatible; false otherwise.
   */
  AXOM_HOST bool hasCompatibleMemory(std::function<bool(int)> usesAllocId) const
  {
    const auto compatible = [usesAllocId](const auto& view) {
      return view.empty() ? true : usesAllocId(view.getAllocatorID());
    };
    return compatible(m_connectivityView) &&
           compatible(m_sizesView) &&
           compatible(m_offsetsView);
  }

private:
  ConnectivityView m_connectivityView;
  ConnectivityView m_sizesView;
  ConnectivityView m_offsetsView;
  IndexingPolicy m_indexing;
};

}  // end namespace views
}  // end namespace bump
}  // end namespace axom
