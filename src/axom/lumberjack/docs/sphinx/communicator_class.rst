.. _communicator_class_label:

Communicator Class
==================

The Communicator class is an abstract base class that defines the interface for
all Communicator classes.  Concrete instances need to inherit from this class and
implement these functions to be used when the Lumberjack class does any communication
work.

Functions
---------

========================= ===================
Name                      Description
========================= ===================
initialize                Starts up the Communicator. Must be called before anything else.
finalize                  Cleans up the Communicator. Must be called when finished.
comm                      Returns the MPI Communicator object stored in this class.
rank                      Returns the rank of the current node.
ranksLimit                Getter/Setter for the limit on individually stored ranks.
numPushesToFlush          Returns the number of individual pushes to completely flush all Messages.
push                      Pushes all currently held Messages once up structure.
isOutputNode              Returns whether this node should output messages.
startTime                 Returns the time of initialization of this communicator.
========================= ===================

Concrete Instances
------------------

.. _binarytreecommunicator_class_label:

BinaryTreeCommunicator
^^^^^^^^^^^^^^^^^^^^^^

.. note:: This is the recommended Communicator.

This Communicator uses a standard Binary Tree design to scalably pass Messages between nodes.
Rank 0 is the root of the Binary Tree and the only node allowed to output messages. For each single
push, the child nodes send their currently held messages to their parents without waiting to
receive messages themselves.  For a full push, this communicator takes the log of nodes to completely flush
all currently held messages to the root node.

.. _rootcommunicator_class_label:

RootCommunicator
^^^^^^^^^^^^^^^^

.. note:: This Communicator is useful for debugging purposes, but will not scale as well as the recommended BinaryTreeCommunicator.

This Communicator has all nodes directly connecting to the root node which
is rank 0.  The root node is the only node allowed to output messages.
Each single push, the child nodes send their currently held messages
to the root.  After each push the tree is completely flushed.

.. _noncollectiverootcommunicator_class_label:

NonCollectiveRootCommunicator
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. note:: This Communicator logs messages non-collectively, which is useful for error-handling.  Note that it will not scale as well as the recommended BinaryTreeCommunicator.

This communicator provides best-effort error logging when a job is about to
abort and other ranks may be unavailable. For example, an arbitrary rank may
detect a runtime error and try to send its diagnostic to root for output to a
file. Other ranks may still be working, be stuck, or have failed, so they cannot
be relied on to enter the same logging call. A collective push could hang
waiting for those ranks. Non-collective pushes allow the reporting rank to
attempt delivery independently, and non-blocking sends allow it to proceed
toward abort even if root cannot receive the message.

Initialize the communicator on all ranks before entering code that may report
errors. Non-collective behavior applies to message pushes; setup and normal
cleanup still require participation across ranks.

This Communicator has all nodes directly connecting to the root node which
is rank 0.  The root node is the only node allowed to output messages.
Each single push, the child nodes send their currently held messages
to the root.  Unlike the RootCommunicator above, the messages are pushed by
individual ranks rather than collectively by all ranks.  The root rank
receives messages sent from other ranks with this communicator when it
calls push.

A reporting rank can call ``pushMessagesOnce()`` independently of other ranks,
but returning from that call does not confirm that root received its messages.
Root receives available messages when it calls a push. If root can continue
servicing messages, additional pushes may receive later arrivals. There is no
requirement to poll indefinitely during error handling.

With this communicator, ``pushMessagesFully()`` has the same delivery
limitations as ``pushMessagesOnce()``. Neither a full push nor an MPI barrier
guarantees that all messages are ready for output on root.

For normal logging where all ranks can participate and a complete flush is
required, use BinaryTreeCommunicator or RootCommunicator.

.. warning::

   This communicator sends messages non-collectively.  Therefore, the user is
   responsible for ensuring all sent messages have been received by the root rank.

   Messages may not be received or output before the job aborts, even with
   repeated pushes. Do not rely on this communicator for guaranteed diagnostics
   when root or other ranks are unavailable. Complete delivery requires
   application-level coordination; the communicator provides no confirmation
   that every sent message has reached root. Calling ``finalize()`` does not
   flush pending messages or guarantee their delivery.
