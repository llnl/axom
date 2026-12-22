// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#include "axom/config.hpp"
#include "axom/core.hpp"
#include "axom/quest/io/PSTEPReader.hpp"
#include "axom/slic.hpp"

#include "gtest/gtest.h"
#include "mpi.h"

namespace quest = axom::quest;
namespace fs = axom::utilities::filesystem;

namespace
{
int myRank = -1;

// Keep fatal assertions local to this check so all ranks reach the next read.
void checkRead(quest::PSTEPReader& reader, const char* filename, bool validate)
{
  SCOPED_TRACE(filename);
  const auto path = fs::joinPath(AXOM_DATA_DIR, fs::joinPath("quest/step", filename));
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

// Simulate a skipped face before the broadcast without relying on a particular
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
  // These models include multiple wires and periodic patches in U and V.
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

  checkRead(reader, "bearings.step", false);
}

TEST(quest_step_reader_parallel, broadcast_preserves_skipped_face)
{
  // SkippedFaceReader replaces patch 1 of the tetrahedron with an empty slot on rank 0.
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
