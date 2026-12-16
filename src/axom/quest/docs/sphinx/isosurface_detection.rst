.. ## Copyright (c) Lawrence Livermore National Security, LLC and other
.. ## Axom Project Contributors. See top-level LICENSE and COPYRIGHT
.. ## files for dates and other details.
.. ##
.. ## SPDX-License-Identifier: (BSD-3-Clause)

.. _isosurface-detection:

********************
Isosurface detection
********************

Quest's ``MarchingCubes`` class extracts an isocontour of a vertex-associated scalar
field on a Conduit Blueprint mesh: line segments in 2D and triangles in 3D.
Each output cell records the input cell and domain that produced it.

Two backends are available. The default *legacy* backend supports structured meshes.
The *Bump* backend also supports uniform, rectilinear and unstructured meshes,
and can return its contour as a Blueprint mesh. See `Choosing a backend`_.

.. Note::

   The legacy backend implements the original algorithm:

   William E. Lorensen and Harvey E. Cline (1 August 1987).
   "Marching cubes: A high resolution 3D surface construction algorithm".
   *ACM SIGGRAPH Computer Graphics*. 21 (**4**): 163-169

.. Note::

   When a cell contains a saddle point of the field, its contour topology is ambiguous.
   Each backend resolves these cases consistently, but the two backends may choose differently.

.. figure:: figs/planar_and_spherical_isosurfaces.png
   :width: 400px

   Planar and spherical isocontours generated from
   :math:`f(\mathbf{r}) = f_0 + \mathbf{r} \cdot \mathbf{n}` and
   :math:`g(\mathbf{r}) = |\textbf{r} - \textbf{r}_0|`, respectively.
   Colors denote domain indices in the multi-domain cubic mesh.

Running the example
-------------------

``src/axom/quest/examples/quest_marching_cubes_example.cpp`` contours a field in a
Blueprint mesh file. First list the mesh's scalar fields. The ``Marching Cubes``
column shows which fields the selected backend can contour and explains any restrictions.
Choose an eligible field and pass its name to ``--field``.

.. code-block:: bash

   ./examples/quest_marching_cubes_ex -m mdmesh.2x2x1.root --list-fields
   ./examples/quest_marching_cubes_ex -m mdmesh.2x2x1.root -f gyroid_fcn --contourVal 1.25

If the topology is not named ``mesh``, set ``--topology`` to its name.
Use ``--useBumpBackend`` for both listing and contouring on uniform, rectilinear,
or supported unstructured meshes.
Use ``src/tools/gen-cartesian-blueprint-mesh.py --field all`` to generate
a mesh with scalar fields.

Using MarchingCubes
-------------------

Relevant header files:

.. sourcecode:: C++

   #include "axom/core.hpp"
   #include "axom/quest/MarchingCubes.hpp"
   #include "axom/mint/mesh/UnstructuredMesh.hpp"

Create a ``MarchingCubes`` object, give it the mesh and the field, and compute
the contour:

.. sourcecode:: C++

   axom::quest::MarchingCubes mc(
     axom::runtime_policy::Policy::seq,
     axom::getDefaultAllocatorID(),
     axom::quest::MarchingCubesDataParallelism::byPolicy);
   mc.setBackend(axom::quest::MarchingCubesBackend::bump);  // Optional. Default: legacy
   mc.setMesh(blueprintMesh, "mesh");
   mc.setFunctionField("scalarFieldName");
   mc.computeIsocontour(0.5);

* ``blueprintMesh`` is a single-domain or multi-domain Blueprint mesh.
  A rank may have any number of domains, including zero.
  ``MarchingCubes`` keeps references to its data, so keep the mesh unchanged
  until you are done with ``mc``.
* The runtime policy selects sequential, OpenMP, CUDA or HIP execution.
  The mesh data must be accessible from that policy, for example in device memory
  for CUDA or HIP. Output arrays use the allocator passed to the constructor.
* ``MarchingCubesDataParallelism`` tunes the legacy backend. ``byPolicy`` is a good default,
  and the Bump backend ignores it.
* Call ``setBackend`` before ``setMesh``. If you change the backend later, call ``setMesh`` again.

To contour only some cells, pass the name of an ``int32`` element-associated field
as the third argument of ``setMesh``. ``computeIsocontour`` then processes only
the cells whose value equals the one set by ``setMaskValue`` (1 by default).
Each ``computeIsocontour`` call appends to the output. Call ``clearOutput`` to start over.

Getting the contour
^^^^^^^^^^^^^^^^^^^

``populateContourMesh`` copies the contour to an ``axom::mint::UnstructuredMesh`` in host memory.
It can also add two cell fields, whose names you choose (pass an empty string to skip one):

#. the flat ID of the input cell that produced each contour cell, and
#. the input domain's ``state/domain_id``, or its local index when that value is absent.

.. sourcecode:: C++

   axom::mint::UnstructuredMesh<axom::mint::SINGLE_SHAPE>
     contourMesh(3, axom::mint::TRIANGLE);
   mc.populateContourMesh(contourMesh, "cellIds", "domainIds");

To avoid the copy, read the same data in the constructor's memory space with
``getContourNodeCoords``, ``getContourFacetCorners``, ``getContourFacetParents`` and
``getContourFacetDomainIds``, or take ownership of the arrays with ``relinquishContourData``.

With the Bump backend, ``populateContourMeshBlueprint`` copies the contour to a Blueprint mesh,
and ``relinquishContourDataBlueprint`` moves it without copying.
The result has one domain per input domain with a nonempty contour.
In 3D its cells are polygons unless you ask ``populateContourMeshBlueprint`` to triangulate them.
These methods need exactly one ``computeIsocontour`` call since the last ``clearOutput``.

Choosing a backend
------------------

Legacy backend
  The default. It requires a ``structured`` topology with an ``explicit`` coordset,
  including ghost-padded (strided) structured meshes.

Bump backend
  Requires a build with Bump. It accepts everything the legacy backend does,
  plus ``uniform`` and ``rectilinear`` topologies and unstructured meshes of
  quadrilaterals in 2D or hexahedra in 3D. Coordinates and the contoured field
  must be ``float64``. For a structured mesh, the topology's first stride must
  be 1. If the vertex field specifies offsets or strides, its layout must match
  the topology's node layout.

The backends' results differ in these ways:

* *Shared vertices.* Bump's contour cells share vertices with neighboring cells in the same domain.
  The legacy backend gives each contour cell its own vertices.
* *Precision.* Bump interpolates contour vertices in single precision, so their positions
  can differ slightly from the legacy backend's.
* *Polygons.* In 3D, Bump's contour cells can be polygons. The array and Mint outputs
  split them into triangles, so their triangulation may differ from the legacy backend's.

MPI-parallel runs
-----------------

Each rank contours its own domains, with no communication between ranks.
The array and Mint outputs number contour nodes and cells per rank, and the Blueprint
output numbers them per domain. Applications that need globally unique IDs must assign them.
