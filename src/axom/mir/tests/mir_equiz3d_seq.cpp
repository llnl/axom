// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "gtest/gtest.h"

#include "axom/slic.hpp"
#include "axom/bump/tests/blueprint_testing_helpers.hpp"
#include "axom/mir/tests/mir_equiz3d_impl.hpp"
#include "axom/bump/views/dispatch_unstructured_topology.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <utility>
#include <vector>

axom::blueprint::testing::TestApplication TestApp;

TEST(mir_equiz3d_seq, equiz_hex_unibuffer_seq)
{
  AXOM_ANNOTATE_SCOPE("equiz_hex_unibuffer_seq");
  braid3d_mat_test<seq_exec>("hexs", "unibuffer", "equiz_hex_unibuffer");
}

namespace
{
using Face = std::vector<std::array<double, 3>>;

conduit::Node makeCleanNeighborInput()
{
  conduit::Node mesh;

  // Build a 3x3x3 grid of hexes with shared vertices. The deliberate zone
  // ordering below gives the two cells checked by the test ids 10 and 13.
  // Both cells are clean, but only 13 is adjacent to mixed cells.
  std::vector<double> x, y, z;
  for(int k = 0; k < 4; ++k)
  {
    for(int j = 0; j < 4; ++j)
    {
      for(int i = 0; i < 4; ++i)
      {
        x.push_back(i);
        y.push_back(j);
        z.push_back(k);
      }
    }
  }
  mesh["coordsets/MMESH/type"] = "explicit";
  mesh["coordsets/MMESH/values/x"].set(x);
  mesh["coordsets/MMESH/values/y"].set(y);
  mesh["coordsets/MMESH/values/z"].set(z);

  auto node = [](int i, int j, int k) { return i + 4 * j + 16 * k; };
  std::vector<conduit::index_t> connectivity;
  std::vector<int> materialIds, sizes, offsets, indices;
  std::vector<double> volumeFractions;
  // Zone id = 9*i + 3*k + (2-j), so cells 10 and 13 are stacked across z=1.
  for(int i = 0; i < 3; ++i)
  {
    for(int k = 0; k < 3; ++k)
    {
      for(int j = 2; j >= 0; --j)
      {
        const int zone = static_cast<int>(sizes.size());
        const std::array<conduit::index_t, 8> hex {node(i, j, k + 1),
                                                   node(i + 1, j, k + 1),
                                                   node(i + 1, j, k),
                                                   node(i, j, k),
                                                   node(i, j + 1, k + 1),
                                                   node(i + 1, j + 1, k + 1),
                                                   node(i + 1, j + 1, k),
                                                   node(i, j + 1, k)};
        connectivity.insert(connectivity.end(), hex.begin(), hex.end());
        offsets.push_back(static_cast<int>(materialIds.size()));

        // Both 10 and 13 are clean cells, but only cell 13 is adjacent to mixed cells.
        // Their shared face must still agree after MIR processes the mesh.
        const bool mixed = zone == 7 || zone == 8 || zone == 16 || zone == 17;

        const bool use_material_2 = zone == 1 || zone == 2 || zone == 4 || zone == 5 ||
          zone == 10 || zone == 11 || zone == 13 || zone == 14;

        sizes.push_back(mixed ? 2 : 1);

        if(mixed)
        {
          materialIds.insert(materialIds.end(), {1, 2});
          volumeFractions.insert(volumeFractions.end(), {0.5, 0.5});
        }
        else
        {
          materialIds.push_back(use_material_2 ? 2 : 1);
          volumeFractions.push_back(1.);
        }
      }
    }
  }

  mesh["topologies/MMESH/type"] = "unstructured";
  mesh["topologies/MMESH/coordset"] = "MMESH";
  mesh["topologies/MMESH/elements/shape"] = "hex";
  mesh["topologies/MMESH/elements/connectivity"].set(connectivity);
  mesh["matsets/MMATERIAL/topology"] = "MMESH";
  mesh["matsets/MMATERIAL/material_map/first"] = 1;
  mesh["matsets/MMATERIAL/material_map/second"] = 2;

  // Use an indexed unibuffer matset: each offset points into the material
  // arrays, and each index names that entry in the shared buffer.
  mesh["matsets/MMATERIAL/material_ids"].set(materialIds);
  mesh["matsets/MMATERIAL/volume_fractions"].set(volumeFractions);
  mesh["matsets/MMATERIAL/sizes"].set(sizes);
  mesh["matsets/MMATERIAL/offsets"].set(offsets);

  for(int i = 0; i < static_cast<int>(materialIds.size()); ++i)
  {
    indices.push_back(i);
  }
  mesh["matsets/MMATERIAL/indices"].set(indices);
  return mesh;
}

std::vector<Face> sharedFacePartition(const conduit::Node& mesh, int source)
{
  const auto& values = mesh["coordsets/MMESH/values"];
  const auto originals = mesh["fields/originalElements/values"].as_index_t_accessor();
  const auto x = values["x"].as_double_accessor();
  const auto y = values["y"].as_double_accessor();
  const auto z = values["z"].as_double_accessor();
  std::vector<Face> partition;
  constexpr int shapes = views::select_shapes(views::Tet_ShapeID,
                                              views::Pyramid_ShapeID,
                                              views::Wedge_ShapeID,
                                              views::Hex_ShapeID,
                                              views::Mixed_ShapeID);

  // The `source` cell has several output faces of different topologies.
  // We collect every face on the tested face on z=1.
  views::typed_dispatch_unstructured_topology<conduit::index_t, shapes>(
    mesh["topologies/MMESH"],
    [&](const auto& AXOM_UNUSED_PARAM(shape_name), const auto& topology) {
      for(conduit::index_t cell = 0; cell < originals.number_of_elements(); ++cell)
      {
        // Skip all non-source cells
        if(originals[cell] != source)
        {
          continue;
        };

        // Iterate over the faces of the cell
        const auto zone = topology.zone(cell);
        for(int f = 0; f < zone.numberOfFaces(); ++f)
        {
          conduit::index_t ids[8];
          axom::IndexType nids = 0;
          zone.getFace(f, ids, nids);

          // Restrict the result to the common square, not the whole z plane.
          bool onSharedPlane = true;

          // Collect the coordinates for faces on the z=1 plane
          Face face;
          for(axom::IndexType corner = 0; corner < nids; ++corner)
          {
            const auto id = ids[corner];
            const double px = x[id], py = y[id], pz = z[id];
            face.push_back({px, py, pz});

            onSharedPlane &= std::abs(pz - 1.) < 1.e-6 && px > 1. - 1.e-6 && px < 2. + 1.e-6 &&
              py > 1. - 1.e-6 && py < 2. + 1.e-6;
          }

          // Skip faces that aren't on the z=1 plane
          if(!onSharedPlane)
          {
            continue;
          }

          // Ignore degenerate faces, if any
          if(face.size() >= 3)
          {
            partition.push_back(std::move(face));
          }
        }
      }
    });
  return partition;
}
}  // namespace

TEST(mir_equiz3d_seq, clean_neighbor_face_conformity)
{
  conduit::Node input = makeCleanNeighborInput();
  // These files are written only when the test executable receives --visualize.
  TestApp.saveVisualization("clean_neighbor_face_conformity_orig", input);

  // Construct the views required by EquiZ from the Blueprint input mesh.
  auto coordsetView = views::make_explicit_coordset<double, 3>::view(input["coordsets/MMESH"]);
  auto connView =
    utils::make_array_view<conduit::index_t>(input["topologies/MMESH/elements/connectivity"]);
  using TopologyView = views::UnstructuredTopologySingleShapeView<views::HexShape<conduit::index_t>>;
  TopologyView topologyView(connView);
  using MatsetView = views::UnibufferMaterialView<int, double, 3>;
  MatsetView matsetView;
  const auto& matset = input["matsets/MMATERIAL"];
  matsetView.set(utils::make_array_view<int>(matset["material_ids"]),
                 utils::make_array_view<double>(matset["volume_fractions"]),
                 utils::make_array_view<int>(matset["sizes"]),
                 utils::make_array_view<int>(matset["offsets"]),
                 utils::make_array_view<int>(matset["indices"]));

  // Perform the 3D Equi-Z algorithm
  using MIR = axom::mir::EquiZAlgorithm<seq_exec, TopologyView, decltype(coordsetView), MatsetView>;
  MIR mir(topologyView, coordsetView, matsetView);
  conduit::Node options, output;
  options["topology"] = "MMESH";
  options["matset"] = "MMATERIAL";
  mir.execute(input, options, output);
  TestApp.saveVisualization("clean_neighbor_face_conformity", output);

  // These neighboring input cells are both pure material 2. Cell 13 is
  // reconstructed because it touches mixed cells, while cell 10 is copied.
  // However, both sides must still partition their original shared face identically.
  auto lower = sharedFacePartition(output, 10);
  auto upper = sharedFacePartition(output, 13);
  ASSERT_FALSE(lower.empty());
  ASSERT_FALSE(upper.empty());

  // Face and vertex order do not matter, but the same faces must appear on
  // both sides. Compare raw coordinates with the tolerance used to find them.
  for(auto* partition : {&lower, &upper})
  {
    for(auto& face : *partition) std::sort(face.begin(), face.end());
    std::sort(partition->begin(), partition->end());
  }
  ASSERT_EQ(lower.size(), upper.size());
  constexpr double tolerance = 1.e-6;
  for(size_t face = 0; face < lower.size(); ++face)
  {
    ASSERT_EQ(lower[face].size(), upper[face].size());
    for(size_t corner = 0; corner < lower[face].size(); ++corner)
    {
      for(int dim = 0; dim < 3; ++dim)
      {
        EXPECT_NEAR(lower[face][corner][dim], upper[face][corner][dim], tolerance);
      }
    }
  }
}

int main(int argc, char* argv[])
{
  ::testing::InitGoogleTest(&argc, argv);
  return TestApp.execute(argc, argv);
}
