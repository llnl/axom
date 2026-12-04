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
inline int hostReadInt(const conduit::Node& n)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::hostReadInt(n);
  #else
  return n.to_int();
  #endif
}

inline const conduit::Node* findReferenceNode(const conduit::Node& node, const std::string& refKey)
{
  SLIC_ERROR_IF(refKey.empty(), "Reference key must not be empty.");

  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::findReferenceNode(node, refKey);
  #else
  return conduit::blueprint::mesh::utils::find_reference_node(node, refKey);
  #endif
}

inline conduit::Node* findReferenceNode(conduit::Node& node, const std::string& refKey)
{
  return const_cast<conduit::Node*>(
    findReferenceNode(static_cast<const conduit::Node&>(node), refKey));
}

inline std::string coordsetType(const conduit::Node& n_coordset)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::coordsetType(n_coordset);
  #else
  return n_coordset.fetch_existing("type").as_string();
  #endif
}

inline std::string topologyType(const conduit::Node& n_topo)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::topologyType(n_topo);
  #else
  return n_topo.fetch_existing("type").as_string();
  #endif
}

inline std::string topologyCoordset(const conduit::Node& n_topo)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::topologyCoordset(n_topo);
  #else
  return n_topo.fetch_existing("coordset").as_string();
  #endif
}

inline std::string unstructuredTopologyShape(const conduit::Node& n_topo)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::unstructuredTopologyShape(n_topo);
  #else
  return n_topo.fetch_existing("elements/shape").as_string();
  #endif
}

inline std::string matsetTopology(const conduit::Node& n_matset)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::matsetTopology(n_matset);
  #else
  return n_matset.fetch_existing("topology").as_string();
  #endif
}

inline std::string fieldAssociation(const conduit::Node& n_field)
{
  #if defined(AXOM_USE_BUMP)
  return axom::bump::utilities::fieldAssociation(n_field);
  #else
  return n_field.fetch_existing("association").as_string();
  #endif
}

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
