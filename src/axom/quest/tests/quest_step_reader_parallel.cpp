// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/config.hpp"
#include "axom/core.hpp"
#include "axom/mint.hpp"
#include "axom/quest/io/PSTEPReader.hpp"
#include "axom/slic.hpp"

#include "gtest/gtest.h"
#include "mpi.h"

namespace quest = axom::quest;
namespace mint = axom::mint;
namespace fs = axom::utilities::filesystem;

namespace
{
using TriangleMesh = mint::UnstructuredMesh<mint::SINGLE_SHAPE>;

int myRank = -1;

std::string stepPath(const char* filename)
{
  return fs::joinPath(AXOM_DATA_DIR, fs::joinPath("quest/step", filename));
}

// Keep fatal assertions local to this check so all ranks reach the next read.
void checkRead(quest::PSTEPReader& reader, const char* filename, bool validate)
{
  SCOPED_TRACE(filename);
  const auto path = stepPath(filename);
  reader.setFileName(myRank == 0 ? path : "");
  ASSERT_EQ(reader.read(validate), 0);
  ASSERT_GT(reader.numPatches(), 0);
  EXPECT_EQ(reader.getNonemptyPatchIndices().size(), reader.numPatches());
  EXPECT_EQ(reader.getFileUnits().empty(), myRank != 0);
  EXPECT_EQ(reader.getBRepStats().empty(), myRank != 0);

  // Rank 0 already used the serial reader. Check the reconstruction on each receiver.
  if(myRank == 0)
  {
    return;
  }

  quest::STEPReader reference;
  reference.setFileName(path);
  ASSERT_EQ(reference.read(false), 0);
  ASSERT_EQ(reader.numPatches(), reference.numPatches());
  EXPECT_EQ(reader.getPatchIds(), reference.getPatchIds());
  for(int i = 0; i < reader.numPatches(); ++i)
  {
    SCOPED_TRACE(i);
    EXPECT_EQ(reader.getPatchArray()[i], reference.getPatchArray()[i]);
    EXPECT_EQ(reader.getTrimmingCurveWireIds(i), reference.getTrimmingCurveWireIds(i));
    EXPECT_EQ(reader.patchWasOriginallyPeriodic_u(i), reference.patchWasOriginallyPeriodic_u(i));
    EXPECT_EQ(reader.patchWasOriginallyPeriodic_v(i), reference.patchWasOriginallyPeriodic_v(i));
  }
}

// Triangulate the model in \a reader and compare each rank against a serial triangulation
void checkTriangleMesh(quest::PSTEPReader& reader, const char* filename, bool trimmed)
{
  SCOPED_TRACE(trimmed ? "trimmed" : "untrimmed");
  auto triangulate = [trimmed](quest::STEPReader& step_reader, TriangleMesh& mesh) {
    return step_reader.getTriangleMesh(&mesh, 0.1, 0.5, false, trimmed);
  };
  auto patchIndices = [](const TriangleMesh& mesh) {
    const int* field = mesh.getFieldPtr<int>("patch_index", mint::CELL_CENTERED);
    return axom::ArrayView<const int>(field, mesh.getNumberOfCells());
  };

  TriangleMesh mesh(3, mint::TRIANGLE);
  ASSERT_EQ(triangulate(reader, mesh), 0);
  const auto num_nodes = mesh.getNumberOfNodes();
  const auto num_cells = mesh.getNumberOfCells();
  ASSERT_GT(num_cells, 0);
  ASSERT_TRUE(mesh.hasField("patch_index", mint::CELL_CENTERED));
  for(const int index : patchIndices(mesh))
  {
    EXPECT_TRUE(index >= 0 && index < reader.numPatches()) << index;
  }

  // Rank 0 already used the serial reader. Check the reconstruction on each receiver.
  if(myRank == 0)
  {
    return;
  }

  quest::STEPReader reference;
  reference.setFileName(stepPath(filename));
  ASSERT_EQ(reference.read(false), 0);
  TriangleMesh expected(3, mint::TRIANGLE);
  ASSERT_EQ(triangulate(reference, expected), 0);
  ASSERT_EQ(num_nodes, expected.getNumberOfNodes());
  ASSERT_EQ(num_cells, expected.getNumberOfCells());
  for(int dim = 0; dim < 3; ++dim)
  {
    SCOPED_TRACE(dim);
    EXPECT_EQ(axom::ArrayView<const double>(mesh.getCoordinateArray(dim), num_nodes),
              axom::ArrayView<const double>(expected.getCoordinateArray(dim), num_nodes));
  }
  const auto conn_size = expected.getCellNodesSize();
  ASSERT_EQ(mesh.getCellNodesSize(), conn_size);
  EXPECT_EQ(axom::ArrayView<const axom::IndexType>(mesh.getCellNodesArray(), conn_size),
            axom::ArrayView<const axom::IndexType>(expected.getCellNodesArray(), conn_size));
  EXPECT_EQ(patchIndices(mesh), patchIndices(expected));
}

// Simulate a face the reader could not convert, without relying on a particular
// Open Cascade version failing to convert a STEP fixture.
class SkippedFaceReader : public quest::PSTEPReader
{
public:
  using PSTEPReader::PSTEPReader;

  int readWithSkippedFace()
  {
    int rc = -1;
    if(myRank == 0)
    {
      rc = STEPReader::read(false);
      if(rc == 0 && numPatches() > 1)
      {
        m_patches[1] = NURBSPatch {};
        m_trimmingCurveWireIds[1].clear();
      }
    }
    return broadcastReadResult(rc);
  }
};
}  // namespace

TEST(quest_step_reader_parallel, repeated_reads)
{
  quest::PSTEPReader reader(MPI_COMM_WORLD);
  // Both models have faces with multiple wires. The bobbin has faces on v-periodic surfaces.
  checkRead(reader, "nut.step", false);
  checkRead(reader, "bobbin.step", true);

  reader.setFileName("missing_step_reader_parallel.step");
  EXPECT_NE(reader.read(false), 0);
  EXPECT_TRUE(reader.getPatchArray().empty());
  EXPECT_TRUE(reader.getNonemptyPatchIndices().empty());
  EXPECT_TRUE(reader.getPatchIds().empty());
  EXPECT_TRUE(reader.getTrimmingCurveWireIds(0).empty());
  EXPECT_TRUE(reader.getFileUnits().empty());
  EXPECT_TRUE(reader.getBRepStats().empty());

  // bearings has faces on u-periodic surfaces and checks a read after a failure.
  checkRead(reader, "bearings.step", false);
}

TEST(quest_step_reader_parallel, broadcast_preserves_skipped_face)
{
  // SkippedFaceReader replaces patch 1 of the tetrahedron with an empty patch on rank 0.
  SkippedFaceReader reader(MPI_COMM_WORLD);
  reader.setFileName(fs::joinPath(AXOM_DATA_DIR, "quest/step/tet.step"));
  ASSERT_EQ(reader.readWithSkippedFace(), 0);
  ASSERT_EQ(reader.numPatches(), 4);
  ASSERT_EQ(reader.getPatchIds().size(), 4);
  EXPECT_EQ(reader.getNonemptyPatchIndices(), (quest::STEPReader::IndexArray {0, 2, 3}));
  for(int i = 0; i < reader.numPatches(); ++i)
  {
    SCOPED_TRACE(i);
    const auto& patch = reader.getPatchArray()[i];
    EXPECT_EQ(reader.getPatchIds()[i], i);
    EXPECT_EQ(reader.hasPatchGeometry(i), i != 1);
    EXPECT_EQ(patch.isValidNURBS(), i != 1);
    EXPECT_EQ(patch.getNumTrimmingCurves(), i == 1 ? 0 : 3);
    EXPECT_EQ(reader.getTrimmingCurveWireIds(i).size(), patch.getNumTrimmingCurves());
  }
}

TEST(quest_step_reader_parallel, triangle_mesh)
{
  quest::PSTEPReader reader(MPI_COMM_WORLD);

  // Rank 0 has no BRep before the first read, so every rank gets the failed status.
  TriangleMesh unread(3, mint::TRIANGLE);
  EXPECT_NE(reader.getTriangleMesh(&unread), 0);
  EXPECT_EQ(unread.getNumberOfNodes(), 0);
  EXPECT_EQ(unread.getNumberOfCells(), 0);

  checkRead(reader, "nut.step", false);
  checkTriangleMesh(reader, "nut.step", true);
  checkTriangleMesh(reader, "nut.step", false);
}

int main(int argc, char* argv[])
{
  axom::utilities::raii::MPIWrapper mpi_raii_wrapper(argc, argv);
  ::testing::InitGoogleTest(&argc, argv);
  axom::slic::SimpleLogger logger;
  myRank = mpi_raii_wrapper.my_rank();
  axom::slic::setIsRoot(myRank == 0);
  SCOPED_TRACE(::testing::Message() << "MPI rank " << myRank);

  // Report a failure on any rank through the same exit status on every rank.
  int result = RUN_ALL_TESTS();
  MPI_Allreduce(MPI_IN_PLACE, &result, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
  return result;
}
