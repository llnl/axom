// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/*!
 * \file blueprint_utilities.hpp
 *
 * \brief Quest wrappers for Blueprint metadata access.
 */

#include "axom/config.hpp"

#if defined(AXOM_USE_CONDUIT)

  #include "axom/slic.hpp"
  #include <conduit/conduit_blueprint_mesh_utils.hpp>

  #if defined(AXOM_USE_BUMP)
    #include "axom/bump/utilities/blueprint_utilities.hpp"
    #include "axom/bump/utilities/conduit_memory.hpp"
  #endif

  #include "conduit_node.hpp"

  #include <string>

namespace axom::quest::util
{
/*!
 * \brief Read a Conduit leaf node as an `int` on the host.
 *
 * \param n The Conduit leaf node to read.
 *
 * \return The node value converted to `int`.
 */
inline int hostReadInt(const conduit::Node& n)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::hostReadInt(n);
  #else
  return n.to_int();
  #endif
}
/*!
 * \brief Read a Conduit leaf node as an IndexType on the host, converting as needed.
 *
 * \param n The Conduit leaf node to read.
 *
 * \return The node value converted to `axom::IndexType`.
 */
inline axom::IndexType hostReadIndexType(const conduit::Node& n)
{
  axom::IndexType value = 0;
  #if defined(AXOM_USE_BUMP)
  if(n.dtype().is_int32())
    value = static_cast<axom::IndexType>(axom::bump::utilities::hostReadInt(n));
  else if(n.dtype().is_int64())
    value = static_cast<axom::IndexType>(axom::bump::utilities::hostRead<conduit::int64>(n));
  #else
  value = n.to_value();
  #endif
  return value;
}

/*!
 * \brief Find a referenced Blueprint sibling node using a device-safe read of the
 *        reference string.
 *
 * \param[in] node    The node containing the Blueprint reference child.
 * \param[in] refKey  The name of the reference child, such as `"coordset"` or
 *                    `"topology"`.
 *
 * \return A pointer to the referenced node, or `nullptr` if the reference child
 *         or referenced node does not exist.
 *
 * This mirrors `conduit::blueprint::mesh::utils::find_reference_node()`, but it
 * reads the reference string with `hostReadString()` so it remains safe when the
 * referenced leaf storage is device-resident.
 */
inline const conduit::Node* findReferenceNode(const conduit::Node& node, const std::string& refKey)
{
  SLIC_ERROR_IF(refKey.empty(), "Reference key must not be empty.");

  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::findReferenceNode(node, refKey);
  #else
  return conduit::blueprint::mesh::utils::find_reference_node(node, refKey);
  #endif
}

/*!
 * \brief Find a referenced Blueprint sibling node using a device-safe read of the
 *        reference string.
 *
 * \param[in,out] node  The node containing the Blueprint reference child.
 * \param[in] refKey    The name of the reference child, such as `"coordset"` or
 *                      `"topology"`.
 *
 * \return A pointer to the referenced node, or `nullptr` if the reference child
 *         or referenced node does not exist.
 */
inline conduit::Node* findReferenceNode(conduit::Node& node, const std::string& refKey)
{
  return const_cast<conduit::Node*>(
    findReferenceNode(static_cast<const conduit::Node&>(node), refKey));
}

/*!
 * \brief Get the coordset type string.
 *
 * \param n_coordset The coordset node.
 * 
 * \return The string for "type".
 *
 * \note We use hostReadString in case the string is in device memory.
 */
inline std::string coordsetType(const conduit::Node& n_coordset)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::coordsetType(n_coordset);
  #else
  return n_coordset.fetch_existing("type").as_string();
  #endif
}

/*!
 * \brief Get the topology type string.
 *
 * \param n_topo The topology node.
 * 
 * \return The string for "type".
 *
 * \note We use hostReadString in case the string is in device memory.
 */
inline std::string topologyType(const conduit::Node& n_topo)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::topologyType(n_topo);
  #else
  return n_topo.fetch_existing("type").as_string();
  #endif
}

/*!
 * \brief Get the topology coordset string.
 *
 * \param n_topo The topology node.
 * 
 * \return The string for "coordset".
 *
 * \note We use hostReadString in case the string is in device memory.
 */
inline std::string topologyCoordset(const conduit::Node& n_topo)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::topologyCoordset(n_topo);
  #else
  return n_topo.fetch_existing("coordset").as_string();
  #endif
}

/*!
 * \brief Return the topology dimension.
 *
 * \param n_topo The topology node.
 * 
 * \return The topology dimension.
 */
inline int topologyDimension(const conduit::Node& n_topo)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::topologyDimension(n_topo);
  #else
  return conduit::blueprint::mesh::utils::topology::dims(n_topo);
  #endif
}

/*!
 * \brief Get the unstructured topology shape string.
 *
 * \param n_topo The topology node.
 * 
 * \return The string for elements/shape.
 *
 * \note We use hostReadString in case the string is in device memory.
 */
inline std::string unstructuredTopologyShape(const conduit::Node& n_topo)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::unstructuredTopologyShape(n_topo);
  #else
  return n_topo.fetch_existing("elements/shape").as_string();
  #endif
}

/*!
 * \brief Get the matset topology string.
 *
 * \param n_matset The matset node.
 * 
 * \return The string for "topology".
 *
 * \note We use hostReadString in case the string is in device memory.
 */
inline std::string matsetTopology(const conduit::Node& n_matset)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::matsetTopology(n_matset);
  #else
  return n_matset.fetch_existing("topology").as_string();
  #endif
}

/*!
 * \brief Get the field association string.
 *
 * \param n_field The field node.
 * 
 * \return The string for "association".
 *
 * \note We use hostReadString in case the string is in device memory.
 */
inline std::string fieldAssociation(const conduit::Node& n_field)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::fieldAssociation(n_field);
  #else
  return n_field.fetch_existing("association").as_string();
  #endif
}

/*!
 * \brief Get the field topology string.
 *
 * \param n_field The field node.
 * 
 * \return The string for "topology".
 *
 * \note We use hostReadString in case the string is in device memory.
 */
inline std::string fieldTopology(const conduit::Node& n_field)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::fieldTopology(n_field);
  #else
  return n_field.fetch_existing("topology").as_string();
  #endif
}

}  // namespace axom::quest::util

#endif  // defined(AXOM_USE_CONDUIT)
