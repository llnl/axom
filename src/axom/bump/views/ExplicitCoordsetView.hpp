// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core/ArrayView.hpp"
#include "axom/slic.hpp"
#include "axom/primal/geometry/Point.hpp"

#include <functional>

namespace axom
{
namespace bump
{
namespace views
{
/*!
 * \brief This class provides a view for Conduit/Blueprint explicit coordsets.
 */
template <typename DataType, int NDIMS>
class ExplicitCoordsetView
{ };

/*!
 * \brief This class provides a view for Conduit/Blueprint 2d explicit coordsets.
 */
template <typename DataType>
class ExplicitCoordsetView<DataType, 2>
{
public:
  using IndexType = axom::IndexType;
  using value_type = DataType;
  using PointType = axom::primal::Point<DataType, 2>;

  AXOM_HOST_DEVICE constexpr static int dimension() { return 2; }

  /*!
   * \brief Constructor
   */
  AXOM_HOST_DEVICE
  ExplicitCoordsetView() : m_coordinates() { }

  /*!
   * \brief Constructor
   *
   * \param x The first coordinate component.
   * \param y The second coordinate component.
   */
  AXOM_HOST_DEVICE
  ExplicitCoordsetView(const axom::ArrayView<DataType>& x, const axom::ArrayView<DataType>& y)
    : m_coordinates {x, y}
  {
#if !defined(AXOM_DEVICE_CODE)
    SLIC_ERROR_IF(x.size() != y.size(), "Coordinate size mismatch.");
#endif
  }

  /*!
   * \brief Return the number of nodes in the coordset.
   *
   * \return The number of nodes in the coordset.
   */
  /// @{
  AXOM_HOST_DEVICE
  IndexType size() const { return m_coordinates[0].size(); }

  AXOM_HOST_DEVICE
  IndexType numberOfNodes() const { return m_coordinates[0].size(); }
  /// @}

  /*!
   * \brief Return the requested point from the coordset.
   *
   * \param vertex_index The index of the point to return.
   *
   * \return A point that corresponds to \a vertex_index.
   */
  AXOM_HOST_DEVICE
  PointType getPoint(IndexType vertex_index) const
  {
    SLIC_ASSERT_MSG(vertex_index < size(), axom::fmt::format("Out of range index {}.", vertex_index));

    const DataType X[2] = {m_coordinates[0][vertex_index], m_coordinates[1][vertex_index]};
    return PointType(X);
  }

  /*!
   * \brief Return the requested point from the coordset.
   *
   * \param vertex_index The index of the point to return.
   *
   * \return A point that corresponds to \a vertex_index.
   */
  AXOM_HOST_DEVICE
  PointType operator[](IndexType vertex_index) const { return getPoint(vertex_index); }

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
    return compatible(m_coordinates[0]) &&
           compatible(m_coordinates[1]);
  }

private:
  axom::ArrayView<DataType> m_coordinates[2];
};

/*!
 * \brief This class provides a view for Conduit/Blueprint 3d explicit coordsets.
 */
template <typename DataType>
class ExplicitCoordsetView<DataType, 3>
{
public:
  using IndexType = axom::IndexType;
  using value_type = DataType;
  using PointType = axom::primal::Point<DataType, 3>;

  AXOM_HOST_DEVICE constexpr static int dimension() { return 3; }

  /*!
   * \brief Constructor
   */
  AXOM_HOST_DEVICE
  ExplicitCoordsetView() : m_coordinates() { }

  /*!
   * \brief Constructor
   *
   * \param x The first coordinate component.
   * \param y The second coordinate component.
   * \param z The third coordinate component.
   */
  AXOM_HOST_DEVICE
  ExplicitCoordsetView(const axom::ArrayView<DataType>& x,
                       const axom::ArrayView<DataType>& y,
                       const axom::ArrayView<DataType>& z)
    : m_coordinates {x, y, z}
  {
#if !defined(AXOM_DEVICE_CODE)
    SLIC_ERROR_IF(x.size() != y.size() || x.size() != z.size(), "Coordinate size mismatch.");
#endif
  }

  /*!
   * \brief Return the number of nodes in the coordset.
   *
   * \return The number of nodes in the coordset.
   */
  /// @{
  AXOM_HOST_DEVICE
  IndexType size() const { return m_coordinates[0].size(); }

  AXOM_HOST_DEVICE
  IndexType numberOfNodes() const { return m_coordinates[0].size(); }
  /// @}

  /*!
   * \brief Return the requested point from the coordset.
   *
   * \param vertex_index The index of the point to return.
   *
   * \return A point that corresponds to \a vertex_index.
   */
  AXOM_HOST_DEVICE
  PointType getPoint(IndexType vertex_index) const
  {
    SLIC_ASSERT_MSG(vertex_index < size(), axom::fmt::format("Out of range index {}.", vertex_index));

    const DataType X[3] = {m_coordinates[0][vertex_index],
                           m_coordinates[1][vertex_index],
                           m_coordinates[2][vertex_index]};
    return PointType(X);
  }

  /*!
   * \brief Return the requested point from the coordset.
   *
   * \param vertex_index The index of the point to return.
   *
   * \return A point that corresponds to \a vertex_index.
   */
  AXOM_HOST_DEVICE
  PointType operator[](IndexType vertex_index) const { return getPoint(vertex_index); }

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
    return compatible(m_coordinates[0]) &&
           compatible(m_coordinates[1]) &&
           compatible(m_coordinates[2]);
  }

private:
  axom::ArrayView<DataType> m_coordinates[3];
};

}  // end namespace views
}  // end namespace bump
}  // end namespace axom
