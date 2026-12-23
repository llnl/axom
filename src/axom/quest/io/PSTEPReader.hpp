// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/config.hpp"

#ifndef AXOM_USE_OPENCASCADE
  #error PSTEPReader should only be included when Axom is configured with opencascade
#endif

#include "axom/core/Macros.hpp"
#include "axom/quest/io/STEPReader.hpp"

#include "mpi.h"

namespace axom::quest
{

/*!
 * \class PSTEPReader
 *
 * \brief Reads a STEP file on rank 0 and broadcasts the patches to all ranks.
 *
 * Both read() and getTriangleMesh() are collective on the reader's communicator.
 * Only rank 0 needs to call setFileName(). It keeps the BRep and file units.
 * Call getFileUnits(), getBRepStats() and getBRepBoundingBox() on rank 0.
 */
class PSTEPReader : public STEPReader
{
public:
  PSTEPReader() = delete;
  explicit PSTEPReader(MPI_Comm comm);
  ~PSTEPReader() override = default;

  /*!
   * \brief Calls STEPReader::read() on rank 0 and broadcasts the result.
   *
   * On success, all ranks get the same patches, trimming curves, patch IDs, wire indices
   * and periodicity flags. Empty patches sit at the same indices on every rank.
   * Use getNonemptyPatchIndices() on any rank to iterate over the patches that are not empty.
   * A failed read clears the patches on all ranks.
   *
   * \param[in] validate_model If true, rank 0 runs the checks in STEPReader::read().
   * \return Rank 0's read status on every rank, with 0 indicating success.
   */
  [[nodiscard]] int read(bool validate_model) override;

  /*!
   * \brief Triangulates the BRep on rank 0 and broadcasts the mesh and
   * \c patch_index cell field to all ranks.
   *
   * \copydetails STEPReader::getTriangleMesh
   */
  [[nodiscard]] int getTriangleMesh(axom::mint::UnstructuredMesh<axom::mint::SINGLE_SHAPE>* mesh,
                                    double linear_deflection = 0.1,
                                    double angular_deflection = 0.5,
                                    bool is_relative = false,
                                    bool trimmed = true) override;

protected:
  /// Broadcast rank 0's read status and, on success, its patches, patch IDs, wire indices
  /// and periodicity flags. Other ranks discard their previous model regardless of the read status.
  int broadcastReadResult(int rc);

private:
  /// MPI broadcasts an integer from rank 0 and returns the value to all ranks
  /// (other ranks do not need to supply a value)
  int bcast_int(int value = 0);

  /// MPI broadcasts an integer from rank 0 and returns the value to all ranks
  /// (other ranks do not need to supply a value)
  axom::IndexType bcast_index(axom::IndexType value = axom::IndexType {});

  /// MPI broadcasts a bool from rank 0 and returns the value to all ranks
  /// (other ranks do not need to supply a value)
  bool bcast_bool(bool value = false);

  /// MPI broadcasts the values of an ArrayView<ValueType, ARR_DIM>
  /// Assumes all ranks already have the correct size in \a arr
  template <typename ValueType, int DIM>
  void bcast_data(axom::ArrayView<ValueType, DIM> arr)
  {
    static_assert(
      std::is_same_v<ValueType, double> || std::is_same_v<ValueType, int> ||
        std::is_same_v<ValueType, axom::IndexType>,
      "PSTEPReader::bcast_data only supports ValueType of double, int, or axom::IndexType");

    MPI_Bcast(arr.data(), arr.size(), axom::mpi_traits<ValueType>::type, 0, m_comm);
  }

  /// MPI broadcasts an Array<double, ARR_DIM> or Array<PointType, ARR_DIM> for ARR_DIM==1 or ARR_DIM==2
  template <typename ArrayType>
  void bcast_array(ArrayType& arr)
  {
    // Check that we have a 1D or 2D axom::Array
    constexpr int ARR_DIM = axom::detail::ArrayTraits<ArrayType>::dimension;
    static_assert(ARR_DIM == 1 || ARR_DIM == 2);

    // Check that the value_type of the array is either double, int, or Point<double, DIM>
    using value_type = typename ArrayType::value_type;
    static_assert(std::is_same_v<value_type, double> || std::is_same_v<value_type, int> ||
                  primal::detail::is_point_v<value_type>);

    const bool is_root = (m_my_rank == 0);

    // first, send/receive the size(s)
    if(is_root)
    {
      if constexpr(ARR_DIM == 1)
      {
        bcast_int(arr.size());
      }
      else if constexpr(ARR_DIM == 2)
      {
        bcast_int(arr.shape()[0]);
        bcast_int(arr.shape()[1]);
      }
    }
    else
    {
      arr.clear();
      if constexpr(ARR_DIM == 1)
      {
        const int size = bcast_int();
        arr.resize(ArrayOptions::Uninitialized {}, size);
      }
      else if constexpr(ARR_DIM == 2)
      {
        const int size0 = bcast_int();
        const int size1 = bcast_int();
        arr.resize(ArrayOptions::Uninitialized {}, size0, size1);
      }
    }

    // then, send/receive the data
    if constexpr(std::is_same_v<value_type, double> || std::is_same_v<value_type, int>)
    {
      // handles Array<double,1>, Array<double,2>, Array<int,1>, and Array<int,2>
      bcast_data(arr.view());
    }
    else if constexpr(primal::detail::is_point_v<value_type>)
    {
      // handles 1D or 2D array of primal::Point
      // since the data is contiguous, we cast the values to a 1D ArrayView<double>
      static constexpr int POINT_DIM = value_type::DIMENSION;
      const int numVals = arr.size() * POINT_DIM;
      double* dataPtr = nullptr;
      if constexpr(ARR_DIM == 1)  // 1D array of points
      {
        dataPtr = !arr.empty() ? arr[0].data() : nullptr;
      }
      else if constexpr(ARR_DIM == 2)  // 2D array of points
      {
        dataPtr = !arr.empty() ? &arr(0, 0)[0] : nullptr;
      }
      axom::ArrayView<double> flatView(dataPtr, numVals);
      bcast_data(flatView);
    }
    else
    {
      SLIC_ERROR("Unsupported ArrayType dimensionality in PSTEPReader::bcast_array");
    }
  }

private:
  MPI_Comm m_comm {MPI_COMM_NULL};
  int m_my_rank {0};
  int m_num_ranks {-1};

  DISABLE_COPY_AND_ASSIGNMENT(PSTEPReader);
  DISABLE_MOVE_AND_ASSIGNMENT(PSTEPReader);
};

}  // namespace axom::quest
