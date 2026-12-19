// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/core.hpp"
#include "axom/slic.hpp"
#include "axom/bump/utilities/utilities.hpp"

#include <cstdint>
#include <unordered_map>
#include <utility>
#include <vector>

// Uncomment this to print debug data.
// #define AXOM_DEBUG_UNIQUE

namespace axom::bump
{

#if defined(AXOM_DEBUG_UNIQUE)
namespace detail
{
/*!
 * \brief Print a container.
 *
 * \param name The name to print for the container.
 * \param container The container (usually a view) whose data will be printed.
 */
template <typename ExecSpace, typename ContainerType>
void printContainer(const std::string& name, const ContainerType& container)
{
  using value_type = typename ContainerType::value_type;
  using printed_type =
    typename std::conditional<std::is_same_v<value_type, char>, int, value_type>::type;

  if constexpr(axom::execution_space<ExecSpace>::onDevice())
  {
    axom::Array<value_type> hostData(container.size(), container.size());
    axom::copy(hostData.data(), container.data(), sizeof(value_type) * container.size());
    printContainer<axom::SEQ_EXEC>(name, hostData);
  }
  else
  {
    std::cout << name << "=[";
    for(axom::IndexType i = 0; i < container.size(); i++)
    {
      if(i > 0)
      {
        std::cout << ", ";
      }
      std::cout << static_cast<printed_type>(container[i]);
    }
    std::cout << "]\n";
  }
}

/*!
 * \brief Print a map.
 *
 * \param name The name to print for the container.
 * \param container The container whose data will be printed.
 */
template <typename MapType>
void printMap(const std::string& name, const MapType& container, bool printKey)
{
  std::cout << name << "=[";
  for(auto it = container.begin(); it != container.end(); it++)
  {
    if(it != container.begin())
    {
      std::cout << ", ";
    }
    if(printKey)
      std::cout << it->first;
    else
      std::cout << it->second;
  }
  std::cout << "]\n";
}

}  // end namespace detail
#endif

/*!
 * \brief Makes a unique array of values from values that could contain multiple
 *        instances of a key.
 *
 * \tparam ExecSpace The execution space.
 * \tparam KeyType   The data type for the keys.
 *
 */
template <typename ExecSpace, typename KeyType>
struct Unique
{
  /*!
   * \brief This function makes a unique array of values from an input list of keys. The
   *        output set of unique keys is sorted.
   *
   * \param[in] keys_orig_view The input view that contains the input keys to be made unique.
   * \param[out] skeys     A sorted unique array of keys produced from \a keys_orig_view.
   *                       If there were duplicates in \a keys_orig_view then the size
   *                       will be smaller since duplicates will have been removed.
   * \param[out] sindices  An array of indices that indicate where in the original
   *                       view the keys came from (the index of the key that was used
   *                       the unique key). This array contains the same number of elements
   *                       as \a skeys. This array is useful when the calling algorithm
   *                       needs to select data out of other arrays associated with the
   *                       keys.
   *
   * \note key_orig_view is passed by value so it does not require a local copy to capture it.
   */
  static void execute(const axom::ArrayView<KeyType> keys_orig_view,
                      axom::Array<KeyType>& skeys,
                      axom::Array<axom::IndexType>& sindices,
                      int allocator_id = axom::execution_space<ExecSpace>::allocatorID())
  {
    const int allocatorID = allocator_id;

    // Make a copy of the keys and make original indices.
    const auto n = keys_orig_view.size();
    axom::Array<KeyType> keys(axom::ArrayOptions::Uninitialized(), n, n, allocatorID);
    axom::Array<axom::IndexType> indices(axom::ArrayOptions::Uninitialized(), n, n, allocatorID);
    auto keys_view = keys.view();
    auto indices_view = indices.view();
    axom::for_all<ExecSpace>(n, [=] AXOM_HOST_DEVICE(axom::IndexType i) {
      keys_view[i] = keys_orig_view[i];
      indices_view[i] = i;
    });
#if defined(AXOM_DEBUG_UNIQUE)
    // Input values
    detail::printContainer<ExecSpace>("keys", keys_view);
    detail::printContainer<ExecSpace>("indices", indices_view);
#endif
    // Sort the keys, indices in place.
    axom::stable_sort_pairs<ExecSpace>(keys_view, indices_view);

    // Make a mask array for where differences occur.
    using MaskType = typename axom::bump::utilities::mask_traits<ExecSpace, axom::IndexType>::type;
    axom::Array<MaskType> mask(axom::ArrayOptions::Uninitialized(), n, n, allocatorID);
    auto mask_view = mask.view();
    axom::ReduceSum<ExecSpace, axom::IndexType> mask_sum(0);
    axom::for_all<ExecSpace>(n, [=] AXOM_HOST_DEVICE(axom::IndexType i) {
      const MaskType m =
        (i >= 1) ? ((keys_view[i] != keys_view[i - 1]) ? MaskType {1} : MaskType {0}) : MaskType {1};
      mask_view[i] = m;
      mask_sum += static_cast<axom::IndexType>(m);
    });

    // Do a scan on the mask array to build an offset array.
    axom::Array<axom::IndexType> offsets(axom::ArrayOptions::Uninitialized(), n, n, allocatorID);
    auto offsets_view = offsets.view();
    axom::exclusive_scan<ExecSpace>(mask_view, offsets_view);

#if defined(AXOM_DEBUG_UNIQUE)
    // Post-sorting values.
    detail::printContainer<ExecSpace>("sorted_keys", keys_view);
    detail::printContainer<ExecSpace>("sorted_indices", indices_view);
    detail::printContainer<ExecSpace>("mask", mask_view);
    detail::printContainer<ExecSpace>("offsets", offsets_view);
#endif

    // Allocate the output arrays.
    const axom::IndexType newsize = mask_sum.get();
    skeys = axom::Array<KeyType>(axom::ArrayOptions::Uninitialized(), newsize, newsize, allocatorID);
    sindices =
      axom::Array<axom::IndexType>(axom::ArrayOptions::Uninitialized(), newsize, newsize, allocatorID);

    // Iterate over the mask/offsets to store values at the right
    // offset in the new array.
    auto skeys_view = skeys.view();
    auto sindices_view = sindices.view();
    axom::for_all<ExecSpace>(n, [=] AXOM_HOST_DEVICE(axom::IndexType i) {
      if(mask_view[i])
      {
        skeys_view[offsets_view[i]] = keys_view[i];
        sindices_view[offsets_view[i]] = indices_view[i];
      }
    });

#if defined(AXOM_DEBUG_UNIQUE)
    // Output values
    detail::printContainer<ExecSpace>("skeys", skeys_view);
    detail::printContainer<ExecSpace>("sindices", sindices_view);
#endif
  }
};

//------------------------------------------------------------------------------
/// Partial specialization for SEQ_EXEC.
template <typename KeyType>
struct Unique<axom::SEQ_EXEC, KeyType>
{
  /*!
   * \brief This function makes a unique array of values from an input list of keys.
   *
   * \param[in] keys_orig_view The input view that contains the input keys to be made unique.
   * \param[out] skeys     A sorted unique array of keys produced from keys_orig_view.
   * \param[out] sindices  An array of indices that indicate where in the original view the keys came from.
   *
   */
  static void execute(const axom::ArrayView<KeyType>& keys_orig_view,
                      axom::Array<KeyType>& skeys,
                      axom::Array<axom::IndexType>& sindices,
                      int allocator_id = axom::execution_space<axom::SEQ_EXEC>::allocatorID())
  {
    execute(keys_orig_view, skeys, sindices, nullptr, allocator_id);
  }

  /*!
   * \brief Make unique keys and also return the position of each input key in \a skeys.
   *
   * \param[out] uniqueIndexOfKey If not null, resized to the number of input keys so that
   *              \c skeys[(*uniqueIndexOfKey)[i]] == keys_orig_view[i].
   *              This replaces a binary search of \a skeys per key.
   */
  static void execute(const axom::ArrayView<KeyType>& keys_orig_view,
                      axom::Array<KeyType>& skeys,
                      axom::Array<axom::IndexType>& sindices,
                      axom::Array<axom::IndexType>* uniqueIndexOfKey,
                      int allocator_id)
  {
    const int allocatorID = allocator_id;
    const axom::IndexType n = keys_orig_view.size();

    std::unordered_map<KeyType, axom::IndexType> unique_map;
    std::vector<axom::IndexType> first_index;
    if(uniqueIndexOfKey == nullptr)
    {
      // Store first occurrences directly and let the map grow with the distinct keys.
      for(axom::IndexType index = 0; index < n; ++index)
      {
        unique_map.try_emplace(keys_orig_view[index], index);
      }
    }
    else
    {
      // Record a slot per distinct key so we can remap each input after sorting.
      unique_map.reserve(static_cast<std::size_t>(n));
      *uniqueIndexOfKey =
        axom::Array<axom::IndexType>(axom::ArrayOptions::Uninitialized(), n, n, allocatorID);
      for(axom::IndexType index = 0; index < n; ++index)
      {
        const auto [it, inserted] =
          unique_map.try_emplace(keys_orig_view[index],
                                 static_cast<axom::IndexType>(first_index.size()));
        if(inserted)
        {
          first_index.push_back(index);
        }
        (*uniqueIndexOfKey)[index] = it->second;
      }
    }

    // Sort the distinct keys with their first indices or slots.
    std::vector<std::pair<KeyType, axom::IndexType>> unique_vector(unique_map.begin(),
                                                                   unique_map.end());
    std::sort(unique_vector.begin(),
              unique_vector.end(),
              [](const std::pair<KeyType, axom::IndexType>& a,
                 const std::pair<KeyType, axom::IndexType>& b) { return a.first < b.first; });

    // Allocate the output arrays and populate them
    const axom::IndexType newsize = unique_vector.size();
    skeys = axom::Array<KeyType>(axom::ArrayOptions::Uninitialized(), newsize, newsize, allocatorID);
    sindices =
      axom::Array<axom::IndexType>(axom::ArrayOptions::Uninitialized(), newsize, newsize, allocatorID);

    for(axom::IndexType index = 0; index < newsize; ++index)
    {
      skeys[index] = unique_vector[index].first;
      if(uniqueIndexOfKey == nullptr)
      {
        sindices[index] = unique_vector[index].second;
      }
      else
      {
        const auto slot = unique_vector[index].second;
        sindices[index] = first_index[slot];
        // Reuse first_index to map a slot to its sorted position.
        first_index[slot] = index;
      }
    }

    if(uniqueIndexOfKey != nullptr)
    {
      for(axom::IndexType index = 0; index < n; ++index)
      {
        (*uniqueIndexOfKey)[index] = first_index[(*uniqueIndexOfKey)[index]];
      }
    }
  }
};

}  // end namespace axom::bump
