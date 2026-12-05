// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

#pragma once

#include "axom/lumberjack/NonCollectiveRootCommunicator.hpp"
#include "gtest/gtest.h"
#include "mpi.h"

#include <string_view>
#include <cstddef>

// The MPI_COMM_WORLD barrier does not guarantee that sends on the communicator's
// duplicated MPI communicator are visible to MPI_Iprobe. A single push() may
// therefore miss messages still in flight. Poll until the expected messages arrive,
// with a timeout so missing messages fail the subsequent assertions instead of hanging.
void waitForNonCollectiveMessages(axom::lumberjack::NonCollectiveRootCommunicator& communicator,
                                  std::vector<const char*>& receivedPackedMessages,
                                  std::size_t expectedMessages)
{
  const double deadline = MPI_Wtime() + 10.0;
  do
  {
    communicator.push(nullptr, receivedPackedMessages);
  } while(receivedPackedMessages.size() < expectedMessages && MPI_Wtime() < deadline);
}

TEST(lumberjack_NonCollectiveRootCommunicator, noncollective_communication)
{
  MPI_Barrier(MPI_COMM_WORLD);

  int commSize = -1;
  MPI_Comm_size(MPI_COMM_WORLD, &commSize);

  const int ranksLimit = 5;
  axom::lumberjack::NonCollectiveRootCommunicator c;

  c.initialize(MPI_COMM_WORLD, ranksLimit);

  std::string message = std::to_string(c.rank());

  std::vector<const char*> receivedPackedMessages;
  const int numMessagesToReceive = ((commSize % 2) == 0) ? ((commSize / 2) - 1) : (commSize / 2);

  // send message only from even ranks that are non-zero
  if((c.rank() % 2) == 0 && c.rank() != 0)
  {
    c.push(message.c_str(), receivedPackedMessages);
  }

  MPI_Barrier(MPI_COMM_WORLD);

  // receive messages from rank 0 after barrier
  if(c.rank() == 0)
  {
    waitForNonCollectiveMessages(c, receivedPackedMessages, numMessagesToReceive);
  }

  if(c.rank() != 0)
  {
    EXPECT_EQ((int)receivedPackedMessages.size(), 0);
  }
  else
  {
    EXPECT_EQ((int)receivedPackedMessages.size(), numMessagesToReceive);
    for(int i = 1; i <= numMessagesToReceive; ++i)
    {
      std::string currMessage = std::to_string(i * 2);
      bool found = false;
      for(auto& rm : receivedPackedMessages)
      {
        if(std::string_view {rm} == currMessage)
        {
          found = true;
        }
      }
      EXPECT_EQ(found, true) << "Message not received: " << currMessage << std::endl;
    }
  }

  MPI_Barrier(MPI_COMM_WORLD);

  c.finalize();

  MPI_Barrier(MPI_COMM_WORLD);

  // cleanup allocated memory from received messages
  for(auto& rm : receivedPackedMessages)
  {
    delete[] rm;
  }

  receivedPackedMessages.clear();
}

TEST(lumberjack_NonCollectiveRootCommunicator, multiple_communicators)
{
  MPI_Barrier(MPI_COMM_WORLD);

  int commSize = -1;
  MPI_Comm_size(MPI_COMM_WORLD, &commSize);

  const int ranksLimit = 5;
  axom::lumberjack::NonCollectiveRootCommunicator c1;
  axom::lumberjack::NonCollectiveRootCommunicator c2;

  c1.initialize(MPI_COMM_WORLD, ranksLimit);
  c2.initialize(MPI_COMM_WORLD, ranksLimit);

  std::vector<const char*> receivedPackedMessages_c1;
  std::vector<const char*> receivedPackedMessages_c2;
  const std::string c1_message = "c1";
  const std::string c2_message = "c2";

  if(c1.rank() == 1)
  {
    c1.push(c1_message.c_str(), receivedPackedMessages_c1);
  }

  if(c2.rank() == 1)
  {
    c2.push(c2_message.c_str(), receivedPackedMessages_c2);
  }

  MPI_Barrier(MPI_COMM_WORLD);

  /*
    Sending/receiving messages from c1 should not 
    interfere with sending/receiving from c2.
    This tests that ordering of sends should not affect 
    the order of messages being received.
  */

  if(commSize > 1 && c1.rank() == 0)
  {
    waitForNonCollectiveMessages(c1, receivedPackedMessages_c1, 1);

    EXPECT_EQ(receivedPackedMessages_c1.size(), 1);
    if(!receivedPackedMessages_c1.empty())
    {
      EXPECT_EQ(std::string_view {receivedPackedMessages_c1[0]}, "c1");
    }
  }

  MPI_Barrier(MPI_COMM_WORLD);

  if(commSize > 1 && c2.rank() == 0)
  {
    waitForNonCollectiveMessages(c2, receivedPackedMessages_c2, 1);
    EXPECT_EQ(receivedPackedMessages_c2.size(), 1);
    if(!receivedPackedMessages_c2.empty())
    {
      EXPECT_EQ(std::string_view {receivedPackedMessages_c2[0]}, "c2");
    }
  }

  MPI_Barrier(MPI_COMM_WORLD);

  c1.finalize();
  c2.finalize();

  MPI_Barrier(MPI_COMM_WORLD);

  // cleanup allocated memory from received messages
  for(auto& rm : receivedPackedMessages_c1)
  {
    delete[] rm;
  }

  for(auto& rm : receivedPackedMessages_c2)
  {
    delete[] rm;
  }

  receivedPackedMessages_c1.clear();
  receivedPackedMessages_c2.clear();
}
