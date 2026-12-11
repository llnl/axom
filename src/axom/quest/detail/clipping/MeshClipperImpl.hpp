// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/config.hpp"

#include "axom/core/execution/atomics.hpp"
#include "axom/quest/MeshClipperStrategy.hpp"
#include "axom/quest/MeshClipper.hpp"
#include "axom/spin/BVH.hpp"
#include "axom/primal/geometry/CoordinateTransformer.hpp"
#include "axom/primal/geometry/Triangle.hpp"
#include "axom/primal/operators/compute_bounding_box.hpp"

namespace axom
{
namespace quest
{
namespace experimental
{
namespace detail
{

/*!
 * @brief Implementation of MeshClipper::Impl
 *
 * This class should be thought of as a part of the MeshClipper code,
 * even though it's in a different file.  Abstract base class
 * MeshClipper::Impl defines interfaces for MeshClipper methods that
 * should be implemented in a specific execution space.  This class
 * implements those methods with the execution space as a template
 * parameter.
 */
template <typename ExecSpace>
class MeshClipperImpl : public MeshClipper::Impl
{
public:
  using LabelType = MeshClipper::LabelType;
  using Point3DType = primal::Point<double, 3>;
  using Plane3DType = primal::Plane<double, 3>;
  using BoundingBoxType = primal::BoundingBox<double, 3>;
  using TetrahedronType = primal::Tetrahedron<double, 3>;
  using OctahedronType = primal::Octahedron<double, 3>;
  using CoordTransformer = primal::experimental::CoordinateTransformer<double>;

  MeshClipperImpl(MeshClipper& clipper) : MeshClipper::Impl(clipper) { }

  void initVolumeOverlaps(const axom::ArrayView<MeshClipperStrategy::LabelType>& labels,
                          axom::ArrayView<double> ovlap) override
  {
    const axom::IndexType cellCount = getShapeMesh().getCellCount();
    SLIC_ASSERT(labels.size() == cellCount);
    SLIC_ASSERT(ovlap.size() == cellCount);

    auto cellVolumes = getShapeMesh().getCellVolumes();

    /*
     * Overlap volumes is cell volume for cells inside geometry.
     * and zero for cells outside geometry.
     * Cells on boundary are zeroed for accumulating by clipping process.
    */
    axom::for_all<ExecSpace>(cellCount, [=] AXOM_HOST_DEVICE(axom::IndexType i) {
      auto& l = labels[i];
      ovlap[i] = l == LabelType::LABEL_IN ? cellVolumes[i] : 0.0;
    });

    return;
  }

  void zeroVolumeOverlaps(axom::ArrayView<double> ovlap) override
  {
    SLIC_ASSERT(ovlap.size() == getShapeMesh().getCellCount());
    ovlap.fill(0.0);
    return;
  }

  void addVolumesOfInteriorTets(axom::ArrayView<const axom::IndexType> cellsOnBdry,
                                axom::ArrayView<const LabelType> tetLabels,
                                axom::ArrayView<double> ovlap) override
  {
    auto meshTets = getShapeMesh().getCellsAsTets();

    const axom::IndexType hexCount = cellsOnBdry.size();

    SLIC_ASSERT(tetLabels.size() == NUM_TETS_PER_HEX * hexCount);

    axom::for_all<ExecSpace>(hexCount, [=] AXOM_HOST_DEVICE(axom::IndexType ih) {
      const axom::IndexType hexId = cellsOnBdry[ih];
      const LabelType* tetLabelsForHex = &tetLabels[NUM_TETS_PER_HEX * ih];
      for(int it = 0; it < NUM_TETS_PER_HEX; ++it)
      {
        if(tetLabelsForHex[it] == LabelType::LABEL_IN)
        {
          const axom::IndexType tetId = hexId * NUM_TETS_PER_HEX + it;
          const auto& tet = meshTets[tetId];
          ovlap[hexId] += tet.volume();
        }
      }
    });
  }

  /*!
   * @brief Make a list of indices where labels have value LABEL_ON,
   * stored in the same allocator id as the labels.
   */
  void collectOnIndices(const axom::ArrayView<LabelType>& labels,
                        axom::Array<axom::IndexType>& onIndices) override
  {
    if(labels.empty())
    {
      if(onIndices.getAllocatorID() != labels.getAllocatorID())
      {
        onIndices = axom::Array<IndexType>(0, 0, labels.getAllocatorID());
      }
      else
      {
        onIndices.resize(ArrayOptions::Uninitialized(), 0);
      }
      return;
    };

    AXOM_ANNOTATE_SCOPE("MeshClipper:collect_indices");
    /*!
     * 1. Generate tmpLabels, having a value of 1 where labels is LABEL_ON and zero elsewhere.
     * 2. Inclusive scan on tmpLabels to generate values that step up at LABEL_ON cells.
     * 3. Find unlabeled cells by seeing where tmpLabels changes values.
     *    (Handle first cell separately, then loop from second cell on.)
     *    Note that tmpLabels holds non-decreasing values.  By populating
     *    onIndices based on where tmpLabels changes, we never write to
     *    the same index more than once.  Write conflicts are thus avoided.
     *    Thanks to Jason Burmark for recommending this approach.
     */

    const axom::IndexType labelCount = labels.size();

    axom::Array<axom::IndexType> tmpLabels(ArrayOptions::Uninitialized(),
                                           1 + labels.size(),
                                           0,
                                           labels.getAllocatorID());
    tmpLabels.fill(0, 1, 0);
    auto tmpLabelsView = tmpLabels.view();
    axom::ReduceSum<ExecSpace, IndexType> onCountReduce {0};
    axom::for_all<ExecSpace>(labelCount, [=] AXOM_HOST_DEVICE(axom::IndexType ci) {
      bool isOn = labels[ci] == LabelType::LABEL_ON;
      tmpLabelsView[1 + ci] = isOn;
      onCountReduce += isOn;
    });

    axom::inclusive_scan_inplace<ExecSpace>(tmpLabelsView);

    // Space for output index list
    axom::IndexType onCount = onCountReduce.get();
    if(onIndices.getAllocatorID() != labels.getAllocatorID())
    {
      onIndices = axom::Array<axom::IndexType> {axom::ArrayOptions::Uninitialized(),
                                                onCount,
                                                0,
                                                labels.getAllocatorID()};
    }
    else
    {
      onIndices.resize(axom::ArrayOptions::Uninitialized(), onCount);
    }

    auto onIndicesView = onIndices.view();
    axom::for_all<ExecSpace>(1, 1 + labelCount, [=] AXOM_HOST_DEVICE(axom::IndexType i) {
      if(tmpLabelsView[i] != tmpLabelsView[i - 1])
      {
        onIndicesView[tmpLabelsView[i] - 1] = i - 1;
      }
    });
  }

  void remapTetIndices(axom::ArrayView<const axom::IndexType> cellIndices,
                       axom::ArrayView<axom::IndexType> tetIndices) override
  {
    if(tetIndices.empty())
    {
      return;
    }

    axom::for_all<ExecSpace>(tetIndices.size(), [=] AXOM_HOST_DEVICE(axom::IndexType i) {
      auto tetIdIn = tetIndices[i];
      auto cellIdFake = tetIdIn / NUM_TETS_PER_HEX;
      auto cellIdTrue = cellIndices[cellIdFake];
      auto tetIdInCell = tetIdIn % NUM_TETS_PER_HEX;
      auto tetIdOut = cellIdTrue * NUM_TETS_PER_HEX + tetIdInCell;
      tetIndices[i] = tetIdOut;
    });
  }

  // Work space for clip counters.
  struct ClippingStats
  {
    axom::ReduceSum<ExecSpace, IndexType> inSum {0};
    axom::ReduceSum<ExecSpace, IndexType> onSum {0};
    axom::ReduceSum<ExecSpace, IndexType> outSum {0};
    axom::ReduceSum<ExecSpace, IndexType> missSum {0};
    ClippingStats() : inSum(0), onSum(0), outSum(0), missSum(0) { }
    void copyTo(conduit::Node& stats)
    {
      // Place clip counts in statistics container.
      IndexType clipsInCount = inSum.get();
      IndexType clipsOnCount = onSum.get();
      IndexType clipsOutCount = outSum.get();
      IndexType clipsMissCount = missSum.get();
      stats["clipsIn"].set(clipsInCount);
      stats["clipsOn"].set(clipsOnCount);
      stats["clipsOut"].set(clipsOutCount);
      stats["clipsMiss"].set(clipsMissCount);
      stats["clipsSum"] = clipsInCount + clipsOnCount + clipsOutCount;
    }
  };

  /*
   * Clip tets from the mesh with tets or octs from the clipping
   * geometry.
   */
  void computeClipVolumes3D(axom::ArrayView<double> ovlap, conduit::Node& statistics) override
  {
    ShapeMesh& shapeMesh = getShapeMesh();
    const IndexType tetCount = shapeMesh.getCellCount() * ShapeMesh::NUM_TETS_PER_HEX;
    axom::Array<IndexType> tetIndices(ArrayOptions::Uninitialized(),
                                      tetCount,
                                      0,
                                      shapeMesh.getAllocatorID());
    auto tetIndicesView = tetIndices.view();
    axom::for_all<ExecSpace>(tetCount,
                             [=] AXOM_HOST_DEVICE(IndexType ti) { tetIndicesView[ti] = ti; });
    computeClipVolumes3DTets(tetIndicesView, ovlap, statistics);
  }

  /*
   * Clip tets from the mesh with tets or octs from the clipping
   * geometry.  This implementation is like the above except that it
   * limits clipping to a subset of mesh cells labeled as potentially
   * on the boundary.
   */
  void computeClipVolumes3D(const axom::ArrayView<axom::IndexType>& cellIndices,
                            axom::ArrayView<double> ovlap,
                            conduit::Node& statistics) override

  {
    ShapeMesh& shapeMesh = getShapeMesh();
    const IndexType cellCount = cellIndices.size();
    const IndexType tetCount = cellCount * ShapeMesh::NUM_TETS_PER_HEX;
    axom::Array<IndexType> tetIndices(ArrayOptions::Uninitialized(),
                                      tetCount,
                                      0,
                                      shapeMesh.getAllocatorID());
    auto tetIndicesView = tetIndices.view();
    axom::for_all<ExecSpace>(cellCount, [=] AXOM_HOST_DEVICE(IndexType ic) {
      const IndexType cellId = cellIndices[ic];
      const IndexType tetIdStart = cellId * ShapeMesh::NUM_TETS_PER_HEX;
      const IndexType itStart = ic * ShapeMesh::NUM_TETS_PER_HEX;
      for(int j = 0; j < ShapeMesh::NUM_TETS_PER_HEX; ++j)
      {
        tetIndicesView[itStart + j] = tetIdStart + j;
      }
    });
    computeClipVolumes3DTets(tetIndicesView, ovlap, statistics);
  }

  /*
   * Clip tets from the mesh with tets or octs from the clipping
   * geometry.  This implementation is like the two above except that
   * it limits clipping to a subset of mesh tets labeled as
   * potentially on the boundary.
   */
  void computeClipVolumes3DTets(const axom::ArrayView<axom::IndexType>& tetIndices,
                                axom::ArrayView<double> ovlap,
                                conduit::Node& statistics) override

  {
    AXOM_ANNOTATE_SCOPE("MeshClipperImpl::computeClipVolumes3DTets");

    auto meshTets = getShapeMesh().getCellsAsTets();

    /*
     * Geometry as discrete tets or octs, and their bounding boxes.
     */
    axom::Array<axom::primal::Tetrahedron<double, 3>> geomAsTets;
    axom::Array<axom::primal::Octahedron<double, 3>> geomAsOcts;
    axom::Array<BoundingBoxType> pieceBbs;
    spin::BVH<3, ExecSpace, double> bvh;
    bool useTets = getDiscreteGeometry(geomAsTets, geomAsOcts, pieceBbs, bvh);
    auto geomTetsView = geomAsTets.view();
    auto geomOctsView = geomAsOcts.view();

    const axom::IndexType tetCount = tetIndices.size();
    const auto bvhTraverser = bvh.getTraverser();

    ClippingStats clipStats;
    const auto screenLevel = myClipper().getScreenLevel();

    // Host execution fuses BVH traversal and clipping to avoid materializing
    // collision candidates.
    if constexpr(!axom::execution_space<ExecSpace>::onDevice())
    {
      constexpr IndexType MIN_PIECES_FOR_BOX_TRAVERSAL = 32;
      const IndexType pieceCount = useTets ? geomTetsView.size() : geomOctsView.size();
      const bool useBoxTraversal = pieceCount >= MIN_PIECES_FOR_BOX_TRAVERSAL;
      AXOM_ANNOTATE_SCOPE(useBoxTraversal ? "MeshClipper:fused_clip_box_traversal"
                                          : "MeshClipper:fused_clip_exact_traversal");
      axom::ReduceSum<ExecSpace, IndexType> candidateCountReduce(0);
      axom::for_all<ExecSpace>(tetCount, [=] AXOM_HOST(axom::IndexType iTet) {
        const auto tetId = tetIndices[iTet];
        const auto cellId = tetId / NUM_TETS_PER_HEX;
        const auto& meshTet = meshTets[tetId];
        BoundingBoxType meshTetBox;
        if(useBoxTraversal)
        {
          meshTetBox = primal::compute_bounding_box(meshTet);
        }
        Point3DType unitTet[] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
        CoordTransformer toUnitTet(&meshTet[0], unitTet);
        double overlap = 0.0;
        IndexType candidateCount = 0;

        auto traversePred = [&](const IndexType&, const BoundingBoxType& bvhBbox) -> bool {
          return useBoxTraversal ? meshTetBox.intersectsWith(bvhBbox)
                                 : tetBoxCollision(meshTet, bvhBbox, toUnitTet);
        };

        auto clipCollision = [&](std::int32_t currentNode, const std::int32_t* leafNodes) {
          const auto pieceId = leafNodes[currentNode];
          if(useTets)
          {
            const auto& piece = geomTetsView[pieceId];
            if(tetTetCollision(meshTet, piece, toUnitTet))
            {
              ++candidateCount;
              computeMeshTetGeomPieceOverlap(meshTet, piece, toUnitTet, &overlap, clipStats, screenLevel);
            }
          }
          else
          {
            const auto& piece = geomOctsView[pieceId];
            if(tetOctCollision(meshTet, piece, toUnitTet))
            {
              ++candidateCount;
              computeMeshTetGeomPieceOverlap(meshTet, piece, toUnitTet, &overlap, clipStats, screenLevel);
            }
          }
        };

        bvhTraverser.traverse_tree(iTet, clipCollision, traversePred);
        candidateCountReduce += candidateCount;
        if(overlap > 0.0)
        {
          axom::atomicAdd<ExecSpace>(ovlap.data() + cellId, overlap);
        }
      });

      clipStats.copyTo(statistics);
      statistics["clipsCandidates"].set(candidateCountReduce.get());
    }
    else
    {
      // Device execution materializes candidates before clipping them.
      /*
       * Predicate for traversing the BVH. We enter BVH nodes whose
       * bounding boxes intersect the query tetrahedron.
       */
      auto traversePredTetId = [=] AXOM_HOST_DEVICE(const IndexType& queryTetId,
                                                    const BoundingBoxType& bvhBbox) -> bool {
        const auto& queryTet = meshTets[tetIndices[queryTetId]];
        return tetBoxCollision(queryTet, bvhBbox);
      };

      /*
       * Find which shape bounding boxes intersect hexahedron bounding boxes
       */

      AXOM_ANNOTATE_BEGIN("MeshClipper:find_candidates");
      const int allocId = getShapeMesh().getAllocatorID();
      axom::Array<IndexType> counts(ArrayOptions::Uninitialized(), tetCount, 0, allocId);
      axom::Array<IndexType> offsets(ArrayOptions::Uninitialized(), tetCount, 0, allocId);
      auto countsView = counts.view();
      auto offsetsView = offsets.view();

      /*
       * First pass: count the geometry pieces each selected tet may intersect.
       */
      AXOM_ANNOTATE_BEGIN("MeshClipper:count_candidates");
      axom::ReduceSum<ExecSpace, IndexType> totalCountReduce(0);
      axom::for_all<ExecSpace>(tetCount, [=] AXOM_HOST_DEVICE(axom::IndexType iTet) {
        axom::IndexType count = 0;
        auto countCollisions = [&](std::int32_t currentNode, const std::int32_t* leafNodes) {
          // countCollisions is only called at the leaves.
          auto& tetId = tetIndices[iTet];
          const auto& meshTet = meshTets[tetId];

          auto pieceId = leafNodes[currentNode];
          if(useTets)
          {
            const auto& piece = geomTetsView[pieceId];
            if(tetTetCollision(meshTet, piece))
            {
              ++count;
            }
          }
          else
          {
            const auto& piece = geomOctsView[pieceId];
            if(tetOctCollision(meshTet, piece))
            {
              ++count;
            }
          }
        };
        bvhTraverser.traverse_tree(iTet, countCollisions, traversePredTetId);
        countsView[iTet] = count;
        totalCountReduce += count;
      });
      AXOM_ANNOTATE_END("MeshClipper:count_candidates");

      // Compute the offsets array using a prefix scan of counts.
      AXOM_ANNOTATE_BEGIN("MeshClipper:scan_candidate_counts");
      axom::exclusive_scan<ExecSpace>(counts, offsets);
      const IndexType nCollisions = totalCountReduce.get();
      AXOM_ANNOTATE_END("MeshClipper:scan_candidate_counts");

      /*
       * Allocate 2 arrays to hold info about the meshTet/geometry piece collisions.
       * - candidates: geometry pieces in a potential collision, actually their indices.
       * - candToTetIdId: indicates the meshTets in the collision,
       *   where candToTetIdId[i] corresponds to meshTets[tetIndices[i]].
       */
      axom::Array<IndexType> candidates(ArrayOptions::Uninitialized(), nCollisions, 0, allocId);
      axom::Array<IndexType> candidateToTet(ArrayOptions::Uninitialized(), nCollisions, 0, allocId);
      auto candidatesView = candidates.view();
      auto candToTetIdIdView = candidateToTet.view();

      /*
       * Second pass: Populate tet-candidate piece collision arrays.
       */
      AXOM_ANNOTATE_BEGIN("MeshClipper:populate_candidates");
      axom::for_all<ExecSpace>(tetCount, [=] AXOM_HOST_DEVICE(axom::IndexType iTet) {
        auto offset = offsetsView[iTet];

        /*
           * Record indices of the tet and the candidate that collided.
           * Unless tet and candidate can be shown not to collide.
           */
        auto recordCollision = [&](std::int32_t currentNode, const std::int32_t* leafs) {
          auto& tetId = tetIndices[iTet];
          const auto& meshTet = meshTets[tetId];
          auto pieceId = leafs[currentNode];
          bool record = false;
          if(useTets)
          {
            const auto& piece = geomTetsView[pieceId];
            if(tetTetCollision(meshTet, piece))
            {
              record = true;
            }
          }
          else
          {
            const auto& piece = geomOctsView[pieceId];
            if(tetOctCollision(meshTet, piece))
            {
              record = true;
            }
          }
          if(record)
          {
            candToTetIdIdView[offset] = iTet;
            candidatesView[offset] = pieceId;
            ++offset;
          }
        };

        bvhTraverser.traverse_tree(iTet, recordCollision, traversePredTetId);
      });
      AXOM_ANNOTATE_END("MeshClipper:populate_candidates");
      AXOM_ANNOTATE_END("MeshClipper:find_candidates");

      SLIC_DEBUG(axom::fmt::format(
        "Running clip loop on {} candidate pieces for the select {} tets of the full {} mesh cells",
        candidates.size(),
        tetCount,
        getShapeMesh().getCellCount()));

      /*
       * Now we have the candidates.  Do the clip loop.
       */
      AXOM_ANNOTATE_BEGIN("MeshClipper:clipLoop");
      if(useTets)
      {
        axom::for_all<ExecSpace>(candidates.size(), [=] AXOM_HOST_DEVICE(axom::IndexType iCand) {
          auto tetIdId = candToTetIdIdView[iCand];
          auto tetId = tetIndices[tetIdId];
          auto cellId = tetId / NUM_TETS_PER_HEX;
          auto pieceId = candidatesView[iCand];
          const auto& meshTet = meshTets[tetId];
          const TetrahedronType& geomPiece = geomTetsView[pieceId];
          computeMeshTetGeomPieceOverlap(meshTet,
                                         geomPiece,
                                         ovlap.data() + cellId,
                                         clipStats,
                                         screenLevel);
        });
      }
      else  // useOcts
      {
        axom::for_all<ExecSpace>(candidates.size(), [=] AXOM_HOST_DEVICE(axom::IndexType iCand) {
          auto tetIdId = candToTetIdIdView[iCand];
          auto tetId = tetIndices[tetIdId];
          auto cellId = tetId / NUM_TETS_PER_HEX;
          auto pieceId = candidatesView[iCand];
          const auto& meshTet = meshTets[tetId];
          const OctahedronType& geomPiece = geomOctsView[pieceId];
          computeMeshTetGeomPieceOverlap(meshTet,
                                         geomPiece,
                                         ovlap.data() + cellId,
                                         clipStats,
                                         screenLevel);
        });
      }
      AXOM_ANNOTATE_END("MeshClipper:clipLoop");

      clipStats.copyTo(statistics);
      statistics["clipsCandidates"].set(static_cast<IndexType>(candidates.size()));
    }
  }  // end of computeClipVolumes3DTets() function

  /*!
   * @brief Get the geometry in discrete pieces,
   *   which can be tets or octs, and place them in a search tree.
   * @return true if geometry is composed of tetrahedra, false if octahedra.
   */
  bool getDiscreteGeometry(axom::Array<axom::primal::Tetrahedron<double, 3>>& geomAsTets,
                           axom::Array<axom::primal::Octahedron<double, 3>>& geomAsOcts,
                           axom::Array<BoundingBoxType>& pieceBbs,
                           spin::BVH<3, ExecSpace, double>& bvh)
  {
    auto& strategy = getStrategy();
    ShapeMesh& shapeMesh = getShapeMesh();
    int allocId = shapeMesh.getAllocatorID();

    AXOM_ANNOTATE_BEGIN("MeshClipper:get_geometry");
    const bool useOcts = strategy.getGeometryAsOcts(shapeMesh, geomAsOcts);
    const bool useTets = strategy.getGeometryAsTets(shapeMesh, geomAsTets);
    AXOM_ANNOTATE_END("MeshClipper:get_geometry");

    if(useTets)
    {
      SLIC_ASSERT(geomAsTets.getAllocatorID() == allocId);
    }
    else
    {
      SLIC_ASSERT(geomAsOcts.getAllocatorID() == allocId);
    }
    if(useTets == useOcts)
    {
      SLIC_ERROR(
        axom::fmt::format("Problem with MeshClipperStrategy implementation '{}'."
                          "  Implementations that don't provide a specializedClip function"
                          " must provide exactly one of either getGeometryAsOcts() or"
                          " getGeometryAsTets().   This implementation provides {}.",
                          strategy.name(),
                          int(useOcts) + int(useTets)));
    }

    SLIC_DEBUG(axom::fmt::format("Geometry {} has {} discrete {}s",
                                 strategy.name(),
                                 useTets ? geomAsTets.size() : geomAsOcts.size(),
                                 useTets ? "tet" : "oct"));

    /*
     * Get the bounding boxes for the discrete geometry pieces.
     */
    const axom::IndexType bbCount = useTets ? geomAsTets.size() : geomAsOcts.size();
    pieceBbs = axom::Array<BoundingBoxType>(bbCount, bbCount, allocId);
    axom::ArrayView<BoundingBoxType> pieceBbsView = pieceBbs.view();

    if(useTets)
    {
      auto geomTetsView = geomAsTets.view();
      axom::for_all<ExecSpace>(pieceBbsView.size(), [=] AXOM_HOST_DEVICE(axom::IndexType i) {
        if(!geomTetsView[i].degenerate())
        {
          pieceBbsView[i] = primal::compute_bounding_box<double, 3>(geomTetsView[i]);
        }
      });
    }
    else
    {
      auto geomOctsView = geomAsOcts.view();
      axom::for_all<ExecSpace>(pieceBbsView.size(), [=] AXOM_HOST_DEVICE(axom::IndexType i) {
        pieceBbsView[i] = primal::compute_bounding_box<double, 3>(geomOctsView[i]);
      });
    }

    bvh.setAllocatorID(allocId);
    bvh.setTolerance(EPS);
    bvh.setScaleFactor(BVH_SCALE_FACTOR);
    bvh.initialize(pieceBbsView, pieceBbsView.size());

    return useTets;
  }

  /*!
   * @brief Volume of a tetrahedron from discretized geometry.
   */
  AXOM_HOST_DEVICE static inline double geomPieceVolume(const TetrahedronType& tet)
  {
    return tet.volume();
  }

  /*!
   * @brief Volume of a octahedron from discretized geometry.
   *
   * Assumes octahedron is convex.
   */
  AXOM_HOST_DEVICE static inline double geomPieceVolume(const OctahedronType& oct)
  {
    // Oct vertex indices of the four tets that the oct decomposes into.
    IndexType tIds[4][4] = {{0, 3, 1, 2}, {0, 3, 2, 4}, {0, 3, 4, 5}, {0, 3, 5, 1}};
    double octVol = 0.0;
    for(int i = 0; i < 4; ++i)
    {
      TetrahedronType tet(oct[tIds[i][0]], oct[tIds[i][1]], oct[tIds[i][2]], oct[tIds[i][3]]);
      double tetVol = tet.signedVolume();
      octVol -= tetVol;  // Octs from the discretized geometries are inverted w.r.t. tIDs.
    }
    SLIC_ASSERT(octVol > 0.0);
    return octVol;
  }

  /*!
   * \brief Compute overlap volume between a reference tet (from the shape mesh)
   * and a piece (tet or oct) of the discretized geometry.
   *
   * Because primal::clip is so expensive, we do a conservative
   * overlap check on @c meshTet and @c geomPiece to avoid clipping.
   *
   * \tparam TetOrOctType either a TetrahedronType or OctahedronType,
   * the two types a geometry can be discretized into.
   * \param [in] meshTet the reference tetrahedron from the shape mesh
   * \param [in] geomPiece the tetrahedron or octahedron from the clipping geometry
   * \param [in,out] overlapVolume the accumulated overlap volume
   * \param [in,out] clipStats the clipping statistics to update
   * \param [in] screenLevel the requested conservative screening level
   * \return whether the geometry piece is inside, outside, or on the reference tet
   */
  template <typename TetOrOctType>
  AXOM_HOST_DEVICE static inline LabelType computeMeshTetGeomPieceOverlap(
    const TetrahedronType& meshTet,
    const TetOrOctType& geomPiece,
    double* overlapVolume,
    const ClippingStats& clipStats,
    int screenLevel)
  {
    constexpr bool tryFixOrientation = false;
    if(screenLevel >= 3)
    {
      LabelType geomLabel = labelPieceInOutOfTet(meshTet, geomPiece);
      if(geomLabel == LabelType::LABEL_OUT)
      {
        clipStats.outSum += 1;
        return geomLabel;
      }
      if(geomLabel == LabelType::LABEL_IN)
      {
        auto contribVol = geomPieceVolume(geomPiece);
        axom::atomicAdd<ExecSpace>(overlapVolume, contribVol);
        clipStats.inSum += 1;
        return geomLabel;
      }
    }

    clipStats.onSum += 1;
    const auto poly = primal::clip<double>(meshTet, geomPiece, EPS, tryFixOrientation);
    if(poly.numVertices() >= 4)
    {
      // Poly is valid
      auto contribVol = poly.volume();
      SLIC_ASSERT(contribVol >= 0);
      axom::atomicAdd<ExecSpace>(overlapVolume, contribVol);
    }
    else
    {
      clipStats.missSum += 1;
    }

    return LabelType::LABEL_ON;
  }

  /*!
   * \brief Compute overlap volume between a reference tet (from the shape mesh)
   * and a piece (tet or oct) of the discretized geometry using a precomputed
   * transformation.
   *
   * The fused host path invokes this operation for every collision candidate. Reusing
   * \p toUnitTet avoids reconstructing the affine transformation for each candidate.
   *
   * \tparam TetOrOctType either a TetrahedronType or OctahedronType
   * \param [in] meshTet the reference tetrahedron from the shape mesh
   * \param [in] geomPiece the tetrahedron or octahedron from the clipping geometry
   * \param [in] toUnitTet the precomputed map from \p meshTet to the unit tetrahedron
   * \param [in,out] overlapVolume the accumulated overlap volume
   * \param [in,out] clipStats the clipping statistics to update
   * \param [in] screenLevel the requested conservative screening level
   * \return whether the geometry piece is inside, outside, or on the reference tet
   */
  template <typename TetOrOctType>
  AXOM_HOST_DEVICE static inline LabelType computeMeshTetGeomPieceOverlap(
    const TetrahedronType& meshTet,
    const TetOrOctType& geomPiece,
    const CoordTransformer& toUnitTet,
    double* overlapVolume,
    const ClippingStats& clipStats,
    int screenLevel)
  {
    if(screenLevel >= 3)
    {
      const LabelType geomLabel = labelPieceInOutOfTet(toUnitTet, geomPiece);
      if(geomLabel == LabelType::LABEL_OUT)
      {
        clipStats.outSum += 1;
        return geomLabel;
      }
      if(geomLabel == LabelType::LABEL_IN)
      {
        axom::atomicAdd<ExecSpace>(overlapVolume, geomPieceVolume(geomPiece));
        clipStats.inSum += 1;
        return geomLabel;
      }
    }

    return computeMeshTetGeomPieceOverlap(meshTet, geomPiece, overlapVolume, clipStats, 0);
  }

  /*!
   * \brief Compute whether a tetrahedron or octahedron is inside,
   * outside or on the boundary of a reference tetrahedron,
   * and conservatively label it as on, if not known.
   *
   * \tparam TetOrOctType either a TetrahedronType or OctahedronType
   * \param [in] tet the reference tetrahedron
   * \param [in] piece the tetrahedron or octahedron to classify
   * \return whether \p piece is inside, outside, or on \p tet
   */
  template <typename TetOrOctType>
  AXOM_HOST_DEVICE static inline LabelType labelPieceInOutOfTet(const TetrahedronType& tet,
                                                                const TetOrOctType& piece)
  {
    Point3DType unitTet[] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    CoordTransformer toUnitTet(&tet[0], unitTet);
    return labelPieceInOutOfTet(toUnitTet, piece);
  }

  /*!
   * \brief Compute whether a tetrahedron or octahedron is inside, outside or on
   * the boundary of a reference tetrahedron using a precomputed transformation.
   *
   * Reusing \p toUnitTet avoids reconstructing the affine transformation when several
   * geometry pieces are tested against the same mesh tetrahedron.
   *
   * \tparam TetOrOctType either a TetrahedronType or OctahedronType
   * \param [in] toUnitTet the precomputed map from the reference tet to the unit tetrahedron
   * \param [in] piece the tetrahedron or octahedron to classify
   * \return whether \p piece is inside, outside, or on the reference tetrahedron
   */
  template <typename TetOrOctType>
  AXOM_HOST_DEVICE static inline LabelType labelPieceInOutOfTet(const CoordTransformer& toUnitTet,
                                                                const TetOrOctType& piece)
  {
    /*
     * Count (transformed) piece vertices above/below unitTet as unitTet
     * rests on its 4 sides.  Sides 0-2 are perpendicular to the axes.
     * Side 3 is the diagonal side.
     */
    int vsAbove[4] = {0, 0, 0, 0};
    int vsBelow[4] = {0, 0, 0, 0};
    int vsTetSide[4] = {0, 0, 0, 0};
    for(int i = 0; i < TetOrOctType::NUM_VERTS; ++i)
    {
      auto pVert = toUnitTet.getTransformed(piece[i]);
      // h4 is height of pVert above the diagonal face, scaled by sqrt(3).
      // h4 of 1 is right at the unitTet's height of sqrt(3).
      double h4 = 1 - (pVert[0] + pVert[1] + pVert[2]);
      vsAbove[0] += pVert[0] >= 1;
      vsAbove[1] += pVert[1] >= 1;
      vsAbove[2] += pVert[2] >= 1;
      vsAbove[3] += h4 >= 1;
      vsBelow[0] += pVert[0] <= 0;
      vsBelow[1] += pVert[1] <= 0;
      vsBelow[2] += pVert[2] <= 0;
      vsBelow[3] += h4 <= 0;
      vsTetSide[0] += pVert[0] >= 0;
      vsTetSide[1] += pVert[1] >= 0;
      vsTetSide[2] += pVert[2] >= 0;
      vsTetSide[3] += h4 >= 0;
    }
    if(vsAbove[0] == TetOrOctType::NUM_VERTS || vsAbove[1] == TetOrOctType::NUM_VERTS ||
       vsAbove[2] == TetOrOctType::NUM_VERTS || vsAbove[3] == TetOrOctType::NUM_VERTS ||
       vsBelow[0] == TetOrOctType::NUM_VERTS || vsBelow[1] == TetOrOctType::NUM_VERTS ||
       vsBelow[2] == TetOrOctType::NUM_VERTS || vsBelow[3] == TetOrOctType::NUM_VERTS)
    {
      return LabelType::LABEL_OUT;
    }
    if(vsTetSide[0] == TetOrOctType::NUM_VERTS && vsTetSide[1] == TetOrOctType::NUM_VERTS &&
       vsTetSide[2] == TetOrOctType::NUM_VERTS && vsTetSide[3] == TetOrOctType::NUM_VERTS)
    {
      return LabelType::LABEL_IN;
    }
    return LabelType::LABEL_ON;
  }

  /*!
   * \brief Determine whether a tetrahedron and bounding box possibly intersect.
   *
   * \param [in] tet the tetrahedron to test
   * \param [in] box the bounding box to test
   * \return true when the inputs may intersect; false when they are disjoint
   * \note The result may be a false positive but is never a false negative.
   * This guarantee applies to positive-volume overlap; boundary-only contact may be rejected.
   */
  AXOM_HOST_DEVICE static inline bool tetBoxCollision(const TetrahedronType& tet,
                                                      const BoundingBoxType& box)
  {
    if(box.contains(tet[0]) || box.contains(tet[1]) || box.contains(tet[2]) || box.contains(tet[3]))
    {
      return true;
    }

    Point3DType unitTet[] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    CoordTransformer toUnitTet(&tet[0], unitTet);
    return tetBoxCollision(box, toUnitTet);
  }

  /*!
   * \brief Determine whether a tetrahedron and bounding box possibly intersect using a
   * precomputed transformation.
   *
   * The fused host traversal calls this overload for each visited BVH node. Reusing
   * \p toUnitTet avoids reconstructing the affine transformation at every node.
   *
   * \param [in] tet the tetrahedron to test
   * \param [in] box the bounding box to test
   * \param [in] toUnitTet the precomputed map from \p tet to the unit tetrahedron
   * \return true when the inputs may intersect; false when they are disjoint
   * \note The result may be a false positive but is never a false negative.
   * This guarantee applies to positive-volume overlap; boundary-only contact may be rejected.
   */
  AXOM_HOST_DEVICE static inline bool tetBoxCollision(const TetrahedronType& tet,
                                                      const BoundingBoxType& box,
                                                      const CoordTransformer& toUnitTet)
  {
    if(box.contains(tet[0]) || box.contains(tet[1]) || box.contains(tet[2]) || box.contains(tet[3]))
    {
      return true;
    }
    return tetBoxCollision(box, toUnitTet);
  }

  /*!
   * \brief Determine whether a tetrahedron and bounding box possibly intersect using the tet's
   * precomputed unit-tet transformation.
   *
   * This overload contains the shared transformed-corner test so callers can reuse
   * \p toUnitTet across BVH nodes without duplicating the collision logic.
   *
   * \param [in] box the bounding box to test
   * \param [in] toUnitTet the precomputed map from the reference tet to the unit tetrahedron
   * \return true when the inputs may intersect; false when they are disjoint
   * \note The result may be a false positive but is never a false negative.
   * This guarantee applies to positive-volume overlap; boundary-only contact may be rejected.
   */
  AXOM_HOST_DEVICE static inline bool tetBoxCollision(const BoundingBoxType& box,
                                                      const CoordTransformer& toUnitTet)
  {
    int vsAbove[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    int vsBelow[8] = {0, 0, 0, 0, 0, 0, 0, 0};
    for(int i = 0; i < 8; ++i)
    {
      Point3DType boxVert {(i & 1) == 0 ? box.getMin()[0] : box.getMax()[0],
                           (i & 2) == 0 ? box.getMin()[1] : box.getMax()[1],
                           (i & 4) == 0 ? box.getMin()[2] : box.getMax()[2]};
      toUnitTet.transform(boxVert.array());
      // h4 is height of boxVert above the diagonal face, scaled by sqrt(3).
      // h4 of 1 is right at the unitTet's height of sqrt(3).
      double h4 = 1 - (boxVert[0] + boxVert[1] + boxVert[2]);
      vsAbove[0] += boxVert[0] >= 1;
      vsAbove[1] += boxVert[1] >= 1;
      vsAbove[2] += boxVert[2] >= 1;
      vsAbove[3] += h4 >= 1;
      vsBelow[0] += boxVert[0] <= 0;
      vsBelow[1] += boxVert[1] <= 0;
      vsBelow[2] += boxVert[2] <= 0;
      vsBelow[3] += h4 <= 0;
    }
    if(vsAbove[0] == 8 || vsAbove[1] == 8 || vsAbove[2] == 8 || vsAbove[3] == 8 ||
       vsBelow[0] == 8 || vsBelow[1] == 8 || vsBelow[2] == 8 || vsBelow[3] == 8)
    {
      return false;
    }
    return true;
  }

  /*!
   * \brief Determine whether a tetrahedron and the convex hull of an octahedron
   * possibly intersect.
   *
   * \param [in] tet the tetrahedron to test
   * \param [in] oct the octahedron to test
   * \return true when the inputs may intersect; false when they are disjoint
   * \note The result may be a false positive but is never a false negative.
   * This guarantee applies to positive-volume overlap; boundary-only contact may be rejected.
   */
  AXOM_HOST_DEVICE static inline bool tetOctCollision(const TetrahedronType& tet,
                                                      const OctahedronType& oct)
  {
    Point3DType unitTet[] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    CoordTransformer toUnitTet(&tet[0], unitTet);
    return tetOctCollision(tet, oct, toUnitTet);
  }

  /*!
   * \brief Determine whether a tetrahedron and the convex hull of an octahedron possibly intersect
   * using a precomputed transformation.
   *
   * Reusing \p toUnitTet avoids reconstructing the affine transformation for each
   * octahedron candidate encountered by the fused host traversal.
   *
   * \param [in] tet the tetrahedron to test
   * \param [in] oct the octahedron to test
   * \param [in] toUnitTet the precomputed map from \p tet to the unit tetrahedron
   * \return true when the inputs may intersect; false when they are disjoint
   * \note The result may be a false positive but is never a false negative.
   * This guarantee applies to positive-volume overlap; boundary-only contact may be rejected.
   */
  AXOM_HOST_DEVICE static inline bool tetOctCollision(const TetrahedronType& tet,
                                                      const OctahedronType& oct,
                                                      const CoordTransformer& toUnitTet)
  {
    int octVertsAbove[OctahedronType::NUM_VERTS] = {0, 0, 0, 0, 0, 0};
    int octVertsBelow[OctahedronType::NUM_VERTS] = {0, 0, 0, 0, 0, 0};
    for(int i = 0; i < OctahedronType::NUM_VERTS; ++i)
    {
      auto octVert = toUnitTet.getTransformed(oct[i]);
      // h4 is height of octVert above the diagonal face, scaled by sqrt(3).
      // h4 of 1 is right at the unitTet's height of sqrt(3).
      double h4 = 1 - (octVert[0] + octVert[1] + octVert[2]);
      octVertsAbove[0] += octVert[0] >= 1;
      octVertsAbove[1] += octVert[1] >= 1;
      octVertsAbove[2] += octVert[2] >= 1;
      octVertsAbove[3] += h4 >= 1;
      octVertsBelow[0] += octVert[0] <= 0;
      octVertsBelow[1] += octVert[1] <= 0;
      octVertsBelow[2] += octVert[2] <= 0;
      octVertsBelow[3] += h4 <= 0;
    }
    if(octVertsAbove[0] == OctahedronType::NUM_VERTS ||
       octVertsAbove[1] == OctahedronType::NUM_VERTS ||
       octVertsAbove[2] == OctahedronType::NUM_VERTS ||
       octVertsAbove[3] == OctahedronType::NUM_VERTS ||
       octVertsBelow[0] == OctahedronType::NUM_VERTS ||
       octVertsBelow[1] == OctahedronType::NUM_VERTS ||
       octVertsBelow[2] == OctahedronType::NUM_VERTS || octVertsBelow[3] == OctahedronType::NUM_VERTS)
    {
      return false;
    }

    // Indices of the vertices of each of the 8 faces of the octagon, oriented inside.
    using ThreeIds = int[3];
    ThreeIds octFIds[8] =
      {{0, 2, 4}, {0, 5, 1}, {2, 1, 3}, {4, 3, 5}, {1, 5, 3}, {3, 4, 2}, {5, 0, 4}, {1, 2, 0}};
    for(int fi = 0; fi < 8; ++fi)
    {
      // Construct  plane of face fi of the oct.
      const ThreeIds& fIds = octFIds[fi];
      auto& v0 = oct[fIds[0]];
      auto& v1 = oct[fIds[1]];
      auto& v2 = oct[fIds[2]];
      const auto normal = primal::Triangle<double, 3>(v0, v1, v2).normal();
      if(normal.squared_norm() < EPS)
      {
        continue;
      }  // Skip degenerate face
      axom::primal::Plane<double, 3> octBase(normal, v0);

      // Compute height range of vertices not in face fi.
      primal::BoundingBox<double, 1> heightRange(primal::Point<double, 1> {0.0});
      const ThreeIds& nonFids = octFIds[(fi + 4) % 8];  // 3 oct vertices not part of face fi.
      for(int vi = 0; vi < 3; ++vi)
      {
        const auto& vert = oct[nonFids[vi]];
        heightRange.addPoint(primal::Point<double, 1> {octBase.signedDistance(vert)});
      }

      // Number of tet vertices outside the octahedron's height range.
      int tetVertsAbove = 0;
      int tetVertsBelow = 0;
      for(int ti = 0; ti < 4; ++ti)
      {
        const auto& tetVert = tet[ti];
        double tetVertHeight = octBase.signedDistance(tetVert);
        tetVertsAbove += tetVertHeight >= heightRange.getMax()[0];
        tetVertsBelow += tetVertHeight <= heightRange.getMin()[0];
      }

      if(tetVertsAbove == TetrahedronType::NUM_VERTS || tetVertsBelow == TetrahedronType::NUM_VERTS)
      {
        return false;
      }
    }
    return true;
  }

  /*!
   * \brief Determine whether two tetrahedra possibly intersect.
   *
   * \param [in] tetA the first tetrahedron
   * \param [in] tetB the second tetrahedron
   * \param [in] flip whether to test \p tetA against the planes of \p tetB when needed
   * \return true when the inputs may intersect; false when they are disjoint
   * \note The result may be a false positive but is never a false negative.
   * This guarantee applies to positive-volume overlap; boundary-only contact may be rejected.
   */
  AXOM_HOST_DEVICE static inline bool tetTetCollision(const TetrahedronType& tetA,
                                                      const TetrahedronType& tetB,
                                                      bool flip = true)
  {
    Point3DType unitTet[] = {{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
    CoordTransformer toUnitTet(&tetA[0], unitTet);
    return tetTetCollision(tetA, tetB, toUnitTet, flip);
  }

  /*!
   * \brief Determine whether two tetrahedra possibly intersect using a precomputed
   * transformation for \p tetA.
   *
   * Reusing \p toUnitTet avoids reconstructing the affine transformation for each
   * tetrahedron candidate encountered by the fused host traversal.
   *
   * \param [in] tetA the first tetrahedron
   * \param [in] tetB the second tetrahedron
   * \param [in] toUnitTet the precomputed map from \p tetA to the unit tetrahedron
   * \param [in] flip whether to test \p tetA against the planes of \p tetB when needed
   * \return true when the inputs may intersect; false when they are disjoint
   * \note The result may be a false positive but is never a false negative.
   * This guarantee applies to positive-volume overlap; boundary-only contact may be rejected.
   */
  AXOM_HOST_DEVICE static inline bool tetTetCollision(const TetrahedronType& tetA,
                                                      const TetrahedronType& tetB,
                                                      const CoordTransformer& toUnitTet,
                                                      bool flip = true)
  {
    int vsAbove[TetrahedronType::NUM_VERTS] = {0, 0, 0, 0};
    int vsBelow[TetrahedronType::NUM_VERTS] = {0, 0, 0, 0};
    for(int i = 0; i < TetrahedronType::NUM_VERTS; ++i)
    {
      const auto bVert = toUnitTet.getTransformed(tetB[i].array());
      // h4 is height of bVert above the diagonal face, scaled by sqrt(3).
      // h4 of 1 is right at the unitTet's height of sqrt(3).
      double h4 = 1 - (bVert[0] + bVert[1] + bVert[2]);
      vsAbove[0] += bVert[0] >= 1;
      vsAbove[1] += bVert[1] >= 1;
      vsAbove[2] += bVert[2] >= 1;
      vsAbove[3] += h4 >= 1;
      vsBelow[0] += bVert[0] <= 0;
      vsBelow[1] += bVert[1] <= 0;
      vsBelow[2] += bVert[2] <= 0;
      vsBelow[3] += h4 <= 0;
    }
    if(vsAbove[0] == TetrahedronType::NUM_VERTS || vsAbove[1] == TetrahedronType::NUM_VERTS ||
       vsAbove[2] == TetrahedronType::NUM_VERTS || vsAbove[3] == TetrahedronType::NUM_VERTS)
    {
      return false;
    }

    if(flip)
    {
      // Cannot claim no-intersection checking whether tetB above or below tetA.
      // So try checking whether tetA is above or below tetB.
      return tetTetCollision(tetB, tetA, false);
    }

    return true;
  }

  void getLabelCounts(axom::ArrayView<const LabelType> labels,
                      IndexType& inCount,
                      IndexType& onCount,
                      IndexType& outCount) override
  {
    AXOM_ANNOTATE_SCOPE("MeshClipper::getLabelCounts");
    axom::ReduceSum<ExecSpace, IndexType> inSum(0);
    axom::ReduceSum<ExecSpace, IndexType> onSum(0);
    axom::ReduceSum<ExecSpace, IndexType> outSum(0);
    axom::for_all<ExecSpace>(labels.size(), [=] AXOM_HOST_DEVICE(axom::IndexType cellId) {
      const auto& label = labels[cellId];
      if(label == LabelType::LABEL_OUT)
      {
        outSum += 1;
      }
      else if(label == LabelType::LABEL_IN)
      {
        inSum += 1;
      }
      else
      {
        onSum += 1;
      }
    });
    inCount = inSum.get();
    onCount = onSum.get();
    outCount = outSum.get();
  }

private:
  static constexpr double EPS = 1e-10;
  static constexpr double BVH_SCALE_FACTOR = 1.0;
};

}  // end namespace detail
}  // namespace experimental
}  // end namespace quest
}  // end namespace axom
