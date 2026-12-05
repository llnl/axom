// Copyright (c) Lawrence Livermore National Security, LLC and other
// Axom Project Contributors. See top-level LICENSE and COPYRIGHT
// files for dates and other details.
//
// SPDX-License-Identifier: (BSD-3-Clause)

/*!
 ******************************************************************************
 *
 * \file MPIUtility.cpp
 *
 * \brief Implementation of the MPI utility methods.
 *
 ******************************************************************************
 */

#include "axom/lumberjack/MPIUtility.hpp"

#include <string_view>

namespace axom
{
namespace lumberjack
{
constexpr int LJ_TAG = 32766;

const char* mpiBlockingReceiveMessages(MPI_Comm comm)
{
  char* charArray = nullptr;
  int messageSize = -1;
  MPI_Status mpiStatus;

  // Get size and source of MPI message
  MPI_Probe(MPI_ANY_SOURCE, LJ_TAG, comm, &mpiStatus);
  MPI_Get_count(&mpiStatus, MPI_CHAR, &messageSize);

  // Setup where to receive the char array
  charArray = new char[messageSize + 1];
  charArray[messageSize] = '\0';

  // Receive packed Message
  MPI_Recv(charArray, messageSize, MPI_CHAR, mpiStatus.MPI_SOURCE, LJ_TAG, comm, &mpiStatus);

  return charArray;
}

const char* mpiBlockingReceiveIfMessagesExist(MPI_Comm comm)
{
  char* charArray = nullptr;
  int messageSize = -1;
  MPI_Status mpiStatus;

  // Get size and source of MPI message
  int mpiFlag = 0;
  MPI_Iprobe(MPI_ANY_SOURCE, LJ_TAG, comm, &mpiFlag, &mpiStatus);

  if(mpiFlag == 1)
  {
    MPI_Get_count(&mpiStatus, MPI_CHAR, &messageSize);

    // Setup where to receive the char array
    charArray = new char[messageSize + 1];
    charArray[messageSize] = '\0';

    // Receive packed Message
    MPI_Recv(charArray, messageSize, MPI_CHAR, mpiStatus.MPI_SOURCE, LJ_TAG, comm, &mpiStatus);
  }

  return charArray;
}

MPI_Request mpiNonBlockingSendMessagesWithRequest(MPI_Comm comm,
                                                  int destinationRank,
                                                  const char* packedMessagesToBeSent)
{
  MPI_Request mpiRequest = MPI_REQUEST_NULL;
  MPI_Isend(const_cast<char*>(packedMessagesToBeSent),
            static_cast<int>(std::string_view {packedMessagesToBeSent}.size()),
            MPI_CHAR,
            destinationRank,
            LJ_TAG,
            comm,
            &mpiRequest);
  return mpiRequest;
}

void mpiNonBlockingSendMessages(MPI_Comm comm, int destinationRank, const char* packedMessagesToBeSent)
{
  MPI_Request mpiRequest =
    mpiNonBlockingSendMessagesWithRequest(comm, destinationRank, packedMessagesToBeSent);
  MPI_Request_free(&mpiRequest);
}

}  // end namespace lumberjack
}  // end namespace axom
