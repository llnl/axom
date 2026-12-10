// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

/*!
 * \file MarchingCubesSingleDomain.hpp
 *
 * \brief Implements Marching Cubes for one Blueprint domain.
 */

#include "axom/config.hpp"

// Implementation requires Conduit.
#ifndef AXOM_USE_CONDUIT
  #error "MarchingCubesSingleDomain.hpp requires conduit"
#endif

// Axom includes
#include "axom/core/execution/runtime_policy.hpp"
#include "axom/fmt.hpp"
#include "axom/slic.hpp"
#include "axom/mint/mesh/UnstructuredMesh.hpp"
#include "axom/quest/MarchingCubes.hpp"
#include "axom/quest/util/blueprint_utilities.hpp"

// Conduit includes
#include "conduit_node.hpp"

// C++ includes
#include <memory>
#include <string>
#include <type_traits>

namespace axom::quest::detail::marching_cubes
{
template <int DIM, typename ExecSpace, typename SequentialLoopPolicy>
class MarchingCubesImpl;

/*!
 * @brief Applies Marching Cubes to one Blueprint domain.
 *
 * MarchingCubes uses this internal class for each local domain.
 * \sa MarchingCubes
 */
class MarchingCubesSingleDomain
{
public:
  using RuntimePolicy = axom::runtime_policy::Policy;
  /*!
   * \brief Construct a single-domain worker for \a mc.
   * \param[in] mc Owning MarchingCubes object that supplies execution settings and output arrays.
   */
  MarchingCubesSingleDomain(MarchingCubes& mc);

  /*!
   * @brief Set the Blueprint domain.
   * \param [in] dom Blueprint single-domain mesh containing the scalar field.
   * \param [in] topologyName Name of the Blueprint topology to use in \a dom.
   * \param [in] maskField Optional cell-based std::int32_t mask field.
   *             Cells whose values differ from the current mask value are skipped.
   *
   * Array data in \a dom must be accessible to the runtime policy passed to
   * the MarchingCubes constructor.
   *
   * This object retains references to data in \a dom. Do not modify or destroy
   * that data until setDomain() is called again or this object is destroyed.
   *
   * The legacy backend requires non-interleaved coordinates.
   * The Bump backend accepts any layout supported by its coordset views.
   */
  void setDomain(const conduit::Node& dom,
                 const std::string& topologyName,
                 const std::string& maskField);

  int spatialDimension() const { return m_ndim; }

  /*!
   * @brief Select the nodal scalar field to contour.
   * @param [in] fcnField Name of the vertex-associated scalar field.
  */
  void setFunctionField(const std::string& fcnField)
  {
    m_fcnFieldName = fcnField;
    m_fcnPath = "fields/" + fcnField;
    SLIC_ERROR_IF(!m_dom->has_path(m_fcnPath + "/values"),
                  axom::fmt::format("MarchingCubes: the domain has no field '{}'.", fcnField));

    const std::string association =
      axom::quest::util::fieldAssociation(m_dom->fetch_existing(m_fcnPath));
    SLIC_ERROR_IF(association != "vertex",
                  axom::fmt::format("MarchingCubes requires a vertex-associated field, "
                                    "but field '{}' has association '{}'.",
                                    fcnField,
                                    association));
    m_impl->setFunctionField(fcnField);
  }

  void setContourValue(double contourVal)
  {
    m_contourVal = contourVal;
    if(m_impl)
    {
      m_impl->setContourValue(m_contourVal);
    }
  }

  void setMaskValue(double maskVal)
  {
    m_maskVal = maskVal;
    if(m_impl)
    {
      m_impl->setMaskValue(m_maskVal);
    }
  }

  // Methods trivially delegated to implementation.
  void markCrossings() { m_impl->markCrossings(); }
  void scanCrossings() { m_impl->scanCrossings(); }
  void computeFacets() { m_impl->computeFacets(); }

  /*!
   * @brief Return \c state/domain_id, or \a defaultId when the domain omits it.
   * @param[in] defaultId Domain id to use when \c state/domain_id is absent.
   * @return The domain's id, or \a defaultId if it has no explicit id.
   */
  int32_t getDomainId(int32_t defaultId) const;

  /*!
   * @brief Return the number of cells in the generated contour mesh.
   * @return The number of contour facets generated for this domain.
   */
  axom::IndexType getContourCellCount() const { return m_impl->getContourCellCount(); }

  /*!
   * @brief Return the number of nodes in the generated contour mesh.
   * @return The number of contour nodes generated for this domain.
   */
  axom::IndexType getContourNodeCount() const { return m_impl->getContourNodeCount(); }

  /*!
   * @brief Runtime interface for implementations templated on dimension and execution space.
   *
   * This interface lets \c m_impl hold the implementation chosen at runtime.
   */
  struct ImplBase
  {
    /*!
     * @brief Set up the input domain.
     *
     * @param[in] dom Blueprint single-domain input mesh.
     * @param[in] topologyName Name of the topology to contour in \a dom.
     * @param[in] maskPath Name of the optional element-associated mask field.
     */
    virtual void setDomain(const conduit::Node& dom,
                           const std::string& topologyName,
                           const std::string& maskPath = {}) = 0;

    virtual void setFunctionField(const std::string& fcnFieldName) = 0;
    virtual void setContourValue(double contourVal) = 0;
    virtual void setMaskValue(int maskVal) = 0;

    virtual void setDataParallelism(MarchingCubesDataParallelism dataPar) = 0;

    /*!
     * @brief Return the backend this implementation provides.
     * @return The backend implemented by this worker.
     */
    virtual MarchingCubesBackend getBackend() const = 0;

    ///@{
    //! @name Distinct phases in contour generation.

    /*!
     * @brief Mark parent cells that cross the contour value.
     */
    virtual void markCrossings() = 0;

    //! @brief Determine output counts and offsets.
    virtual void scanCrossings() = 0;

    //! @brief Generate the contour data.
    virtual void computeFacets() = 0;
    ///@}

    ///@{
    //!@name Output methods

    /*!
     * @brief Return the number of generated contour facets.
     * @return The number of facets generated for this domain.
     */
    virtual axom::IndexType getContourCellCount() const = 0;

    /*!
     * @brief Return the number of generated contour nodes.
     * @return The number of nodes generated for this domain.
     */
    virtual axom::IndexType getContourNodeCount() const = 0;

    /*!
     * @brief Check whether cached Blueprint output is available.
     * @return True if cached Blueprint contour output is available, even if empty.
     */
    virtual bool hasContourMeshBlueprint() const { return false; }

    /*!
     * @brief Copy the implementation's Blueprint contour.
     *
     * @param[out] bpMesh Output Blueprint single-domain contour mesh.
     * @param[in] triangulate Whether to fan-triangulate 3D polygonal faces.
     *
     * Check hasContourMeshBlueprint() first. The legacy backend has no Blueprint output.
     */
    virtual void copyContourMeshBlueprint(conduit::Node& bpMesh, bool triangulate) const
    {
      AXOM_UNUSED_VAR(triangulate);
      bpMesh.reset();
    }

    /*!
     * @brief Move the implementation's Blueprint contour.
     *
     * @param[out] bpMesh Output Blueprint single-domain contour mesh.
     *
     * Check hasContourMeshBlueprint() first. The legacy backend has no Blueprint output.
     */
    virtual void relinquishContourMeshBlueprint(conduit::Node& bpMesh) { bpMesh.reset(); }
    ///@}

    void setOutputBuffers(axom::ArrayView<axom::IndexType, 2>& facetNodeIds,
                          axom::ArrayView<double, 2>& facetNodeCoords,
                          axom::ArrayView<axom::IndexType, 1>& facetParentIds,
                          axom::IndexType facetIndexOffset,
                          axom::IndexType nodeIndexOffset)
    {
      m_facetNodeIds = facetNodeIds;
      m_facetNodeCoords = facetNodeCoords;
      m_facetParentIds = facetParentIds;
      m_facetIndexOffset = facetIndexOffset;
      m_nodeIndexOffset = nodeIndexOffset;
    }

    virtual ~ImplBase() = default;

    virtual void clearDomain() = 0;

    MarchingCubesDataParallelism m_dataParallelism = MarchingCubesDataParallelism::byPolicy;

    double m_contourVal = 0.0;
    int m_maskVal = 1;
    axom::ArrayView<axom::IndexType, 2> m_facetNodeIds;
    axom::ArrayView<double, 2> m_facetNodeCoords;
    axom::ArrayView<IndexType> m_facetParentIds;
    axom::IndexType m_facetIndexOffset = -1;
    axom::IndexType m_nodeIndexOffset = -1;
  };

  ImplBase& getImpl() { return *m_impl; }
  const ImplBase& getImpl() const { return *m_impl; }

private:
  /*!
   * \brief Cache a Blueprint single-domain mesh.
   *
   * \param[in] dom Blueprint domain retained by reference.
   */
  void setDomain(const conduit::Node& dom);

  /*!
   * @brief Create the backend implementation selected at runtime.
   * @return A new worker for the selected backend, execution policy and dimension.
   */
  std::unique_ptr<ImplBase> newMarchingCubesImpl();
  std::unique_ptr<ImplBase> newMarchingCubesSeqImpl(std::integral_constant<int, 2>);
  std::unique_ptr<ImplBase> newMarchingCubesSeqImpl(std::integral_constant<int, 3>);
#if defined(AXOM_RUNTIME_POLICY_USE_OPENMP)
  std::unique_ptr<ImplBase> newMarchingCubesOpenMPImpl(std::integral_constant<int, 2>);
  std::unique_ptr<ImplBase> newMarchingCubesOpenMPImpl(std::integral_constant<int, 3>);
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_CUDA)
  std::unique_ptr<ImplBase> newMarchingCubesCudaImpl(std::integral_constant<int, 2>);
  std::unique_ptr<ImplBase> newMarchingCubesCudaImpl(std::integral_constant<int, 3>);
#endif
#if defined(AXOM_RUNTIME_POLICY_USE_HIP)
  std::unique_ptr<ImplBase> newMarchingCubesHipImpl(std::integral_constant<int, 2>);
  std::unique_ptr<ImplBase> newMarchingCubesHipImpl(std::integral_constant<int, 3>);
#endif

  /*!
   * @brief Create the implementation for one execution policy and dimension.
   *
   * @tparam DIM Spatial dimension, 2 or 3.
   * @tparam ExecSpace Execution space for data-parallel phases.
   * @tparam SequentialExecSpace Execution space for the legacy sequential-loop phase.
   * @return A new worker for the selected backend and supplied policy types.
   *
   * Defined in MarchingCubesSingleDomainPolicy.hpp and instantiated once per policy and dimension.
   */
  template <int DIM, typename ExecSpace, typename SequentialExecSpace>
  std::unique_ptr<ImplBase> newMarchingCubesPolicyImpl();

private:
  //! @brief Owning multi-domain MarchingCubes object.
  MarchingCubes& m_mc;

  RuntimePolicy m_runtimePolicy;
  int m_allocatorID {axom::INVALID_ALLOCATOR_ID};

  //! @brief Choice of full or partial data-parallelism, or byPolicy.
  MarchingCubesDataParallelism m_dataParallelism {MarchingCubesDataParallelism::byPolicy};

  //! \brief Nonowning pointer to the input Blueprint domain.
  const conduit::Node* m_dom {nullptr};
  int m_ndim;

  //! @brief Name of Blueprint topology in m_dom.
  std::string m_topologyName;

  std::string m_fcnFieldName;
  //! @brief Path to nodal scalar function in m_dom.
  std::string m_fcnPath;

  std::string m_maskFieldName;
  //! @brief Path to mask in m_dom.
  std::string m_maskPath;

  double m_contourVal {0.0};
  int m_maskVal {1};

  std::unique_ptr<ImplBase> m_impl;
};

}  // namespace axom::quest::detail::marching_cubes
