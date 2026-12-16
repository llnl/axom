// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/config.hpp"

// Implementation requires Conduit.
#ifndef AXOM_USE_CONDUIT
  #error "MarchingCubesSingleDomain.cpp requires conduit"
#endif
#include "conduit_blueprint.hpp"

#include "axom/quest/detail/MarchingCubesSingleDomain.hpp"
#include "axom/quest/util/blueprint_utilities.hpp"
#include "axom/fmt.hpp"

#include <type_traits>

namespace axom::quest::detail::marching_cubes
{
namespace utils = axom::quest::util;

MarchingCubesSingleDomain::MarchingCubesSingleDomain(MarchingCubes& mc)
  : m_mc(mc)
  , m_runtimePolicy(mc.m_runtimePolicy)
  , m_allocatorID(mc.m_allocatorID)
  , m_dataParallelism(mc.m_dataParallelism)
  , m_dom(nullptr)
  , m_ndim(0)
  , m_topologyName()
  , m_fcnFieldName()
  , m_fcnPath()
  , m_maskFieldName()
  , m_maskPath()
{
  return;
}

void MarchingCubesSingleDomain::setDomain(const conduit::Node& dom,
                                          const std::string& topologyName,
                                          const std::string& maskField)
{
  m_topologyName = topologyName;

  SLIC_ASSERT_MSG(!conduit::blueprint::mesh::is_multi_domain(dom),
                  "Internal error.  Attempt to set a multi-domain mesh in "
                  "MarchingCubesSingleDomain.");

  SLIC_ERROR_IF(!dom.has_path("topologies/" + m_topologyName),
                axom::fmt::format("MarchingCubes: the domain has no topology '{}'.", m_topologyName));

  const conduit::Node& n_topo = dom.fetch_existing("topologies/" + m_topologyName);
  // Bump validates topology types in its implementation.
  if(m_mc.m_backend != MarchingCubesBackend::bump)
  {
    const std::string topologyType = utils::topologyType(n_topo);
    SLIC_ERROR_IF(topologyType != "structured",
                  axom::fmt::format("MarchingCubes requires a structured topology, "
                                    "but topology '{}' has type '{}'.",
                                    m_topologyName,
                                    topologyType));
  }

  const std::string coordsetPath = "coordsets/" + utils::topologyCoordset(n_topo);
  SLIC_ERROR_IF(!dom.has_path(coordsetPath),
                axom::fmt::format("MarchingCubes: the domain has no '{}' for topology '{}'.",
                                  coordsetPath,
                                  m_topologyName));

  m_maskFieldName = maskField;
  if(!m_maskFieldName.empty())
  {
    m_maskPath = "fields/" + m_maskFieldName;
    SLIC_ERROR_IF(
      !dom.has_path(m_maskPath + "/values"),
      axom::fmt::format("MarchingCubes: the domain has no mask field '{}'.", m_maskFieldName));
  }
  else
  {
    m_maskPath.clear();
  }

  m_dom = &dom;

  m_ndim = axom::quest::util::topologyDimension(n_topo);
  SLIC_ERROR_IF(m_ndim < 2 || m_ndim > 3,
                axom::fmt::format("MarchingCubes supports 2D and 3D meshes, "
                                  "but topology '{}' is {}D.",
                                  m_topologyName,
                                  m_ndim));

  // Bump validates coordinate layouts during dispatch.
  if(m_mc.m_backend != MarchingCubesBackend::bump)
  {
    SLIC_ERROR_IF(
      conduit::blueprint::mcarray::is_interleaved(dom.fetch_existing(coordsetPath + "/values")),
      "The legacy MarchingCubes backend requires a contiguous coordinate layout.");
  }

  m_impl = newMarchingCubesImpl();

  m_impl->setDomain(dom, topologyName, maskField);
  m_impl->setDataParallelism(m_dataParallelism);
}

std::unique_ptr<MarchingCubesSingleDomain::ImplBase> MarchingCubesSingleDomain::newMarchingCubesImpl()
{
  SLIC_ASSERT(m_ndim >= 2 && m_ndim <= 3);
  auto makeImplementation = [this](auto dimension) -> std::unique_ptr<ImplBase> {
    if(m_runtimePolicy == MarchingCubes::RuntimePolicy::seq)
    {
      return newMarchingCubesSeqImpl(dimension);
    }
#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
    else if(m_runtimePolicy == MarchingCubes::RuntimePolicy::omp)
    {
      return newMarchingCubesOpenMPImpl(dimension);
    }
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
    else if(m_runtimePolicy == MarchingCubes::RuntimePolicy::cuda)
    {
      return newMarchingCubesCudaImpl(dimension);
    }
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
    else if(m_runtimePolicy == MarchingCubes::RuntimePolicy::hip)
    {
      return newMarchingCubesHipImpl(dimension);
    }
#endif
    SLIC_ERROR(
      axom::fmt::format("MarchingCubesSingleDomain has no implementation for runtime policy {}",
                        m_runtimePolicy));
    return nullptr;
  };

  return m_ndim == 2 ? makeImplementation(std::integral_constant<int, 2> {})
                     : makeImplementation(std::integral_constant<int, 3> {});
}

int32_t MarchingCubesSingleDomain::getDomainId(int32_t defaultId) const
{
  int rval = defaultId;
  if(m_dom->has_path("state/domain_id"))
  {
    rval = utils::hostReadInt(m_dom->fetch_existing("state/domain_id"));
  }
  return rval;
}

}  // end namespace axom::quest::detail::marching_cubes
