# Copyright (c) Lawrence Livermore National Security, LLC and other
# Axom Project Contributors. See top-level LICENSE and COPYRIGHT
# files for dates and other details.
#
# SPDX-License-Identifier: (BSD-3-Clause)
#------------------------------------------------------------------------------
# Quest examples
#------------------------------------------------------------------------------

set(quest_example_depends quest fmt cli11)

blt_list_append(TO quest_example_depends ELEMENTS RAJA IF RAJA_FOUND)

set(quest_data_dir  ${AXOM_DATA_DIR}/quest)
set(shaping_data_dir  ${AXOM_DATA_DIR}/shaping)

# In/out octree containment example -------------------------------------------
axom_add_executable(
    NAME        quest_containment_driver_ex
    SOURCES     containment_driver.cpp
    OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
    DEPENDS_ON  ${quest_example_depends}
    FOLDER      axom/quest/examples
    )

if(AXOM_ENABLE_TESTS AND AXOM_DATA_DIR)

    set(_optional_caliper)
    if(CALIPER_FOUND)
        set(_optional_caliper "--caliper" "report")
    endif()

    # this test requires MPI when available (but only 1 rank)
    set(_input_file "${AXOM_DATA_DIR}/quest/sphere_binary.stl")
    axom_add_test(
        NAME    quest_containment_sphere_ex
        COMMAND quest_containment_driver_ex
                 --input ${_input_file}
                 ${_optional_caliper}
        NUM_MPI_TASKS 1
    )

    if(C2C_FOUND)
        set(_input_file "${AXOM_DATA_DIR}/contours/unit_square.contour")
        axom_add_test(
            NAME     quest_containment_on_surface_regression_ex
            COMMAND  quest_containment_driver_ex
                      --input ${_input_file}
                      --min -0.234 -0.43
                      --max 1.58 1.715
                      -n3
                      -l3
                      ${_optional_caliper}
            NUM_MPI_TASKS 1
        )
    endif()

    unset(_input_file)
    unset(_optional_caliper)
endif()

# BVH two pass example --------------------------------------------------------
axom_add_executable(
    NAME        quest_bvh_two_pass_ex
    SOURCES     quest_bvh_two_pass.cpp
    OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
    DEPENDS_ON  ${quest_example_depends}
    FOLDER      axom/quest/examples
    )

# Add unit tests
if(AXOM_ENABLE_TESTS AND AXOM_DATA_DIR)

    # Run the quest_bvh_two_pass example with different raja policies

    set(input_file "${AXOM_DATA_DIR}/quest/unit_cube.stl")

    foreach(_policy ${AXOM_EXECUTION_POLICIES})
        # sets the number of threads for the omp policy; leave empty for non-omp policies
        set(_num_threads)
        if(_policy STREQUAL "omp")
            set(_num_threads ${AXOM_TEST_NUM_OMP_THREADS})
        endif()

        set(_testname "quest_bvh_two_pass_example_${_policy}")
        axom_add_test(
          NAME ${_testname}
          COMMAND quest_bvh_two_pass_ex
                  --file ${input_file}
                  --exec_space ${_policy}
          NUM_OMP_THREADS ${_num_threads})

        set_tests_properties(${_testname} PROPERTIES
            PASS_REGULAR_EXPRESSION  "Found 4 actual collisions")
    endforeach()
endif()

# Read ProE example -----------------------------------------------------------
axom_add_executable(
    NAME        quest_proe_bbox_ex
    SOURCES     quest_proe_bbox.cpp
    OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
    DEPENDS_ON  ${quest_example_depends}
    FOLDER      axom/quest/examples
    )

# BVH Blueprint candidate example -------------------------------------------------
if (AXOM_ENABLE_MPI AND CONDUIT_FOUND AND UMPIRE_FOUND)
    axom_add_executable(
        NAME        quest_candidates_example_ex
        SOURCES     quest_candidates_example.cpp
        OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
        DEPENDS_ON  ${quest_example_depends} conduit::conduit conduit::conduit_mpi umpire::umpire
        FOLDER      axom/quest/examples
        )

    # Add unit tests; the (current) input meshes are in the hdf5 format
    if(AXOM_ENABLE_TESTS AND AXOM_DATA_DIR AND HDF5_FOUND)

        # Run the candidates example with the different spatial indices and raja policies

        # Use same file for input and query
        set(input_file "${AXOM_DATA_DIR}/quest/ucart10.cycle_000000.root")
        set(query_file "${AXOM_DATA_DIR}/quest/ucart10_shifted.cycle_000000.root")

        set(_methods "bvh" "implicit")

        foreach(_method ${_methods})
            foreach(_policy ${AXOM_EXECUTION_POLICIES})
                # sets the number of threads for the omp policy; leave empty for non-omp policies
                set(_num_threads)
                if(_policy STREQUAL "omp")
                    set(_num_threads ${AXOM_TEST_NUM_OMP_THREADS})
                endif()

                set(_testname "quest_candidates_example_${_method}_${_policy}")
                axom_add_test(
                  NAME ${_testname}
                  COMMAND quest_candidates_example_ex
                          --infile ${input_file}
                          --queryfile ${query_file}
                          --method ${_method}
                          --policy ${_policy}
                  NUM_OMP_THREADS ${_num_threads})

                # Match either one comma or none for portability
                set_tests_properties(${_testname} PROPERTIES
                    PASS_REGULAR_EXPRESSION  "Mesh had 6[,]?859 candidate pairs")
            endforeach()
        endforeach()
    endif()

endif()

# Shaping example -------------------------------------------------------------
set(shaping_driver_dependencies ${quest_example_depends})
if(AXOM_ENABLE_MPI AND MFEM_FOUND AND MFEM_USE_MPI)
  set(AXOM_HAS_MFEM_WITH_MPI TRUE)
  list(APPEND shaping_driver_dependencies mfem)
endif()
if(CONDUIT_FOUND)
  list(APPEND shaping_driver_dependencies conduit)
endif()

if((AXOM_HAS_MFEM_WITH_MPI OR (CONDUIT_FOUND AND AXOM_ENABLE_BUMP)) AND AXOM_ENABLE_SIDRE AND AXOM_ENABLE_KLEE)
    axom_add_executable(
        NAME        quest_shaping_driver_ex
        SOURCES     shaping_driver.cpp
        OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
        DEPENDS_ON  ${shaping_driver_dependencies}
        FOLDER      axom/quest/examples
        )
endif()
# Existing tests require MFEM or C2C input.
if(AXOM_HAS_MFEM_WITH_MPI AND AXOM_ENABLE_SIDRE AND AXOM_ENABLE_KLEE)
    if(AXOM_ENABLE_TESTS AND AXOM_DATA_DIR)
        # 2D shaping tests
        set(_nranks 1)
        if(C2C_FOUND)
            set(_testname quest_shaping_driver_ex_sampling_circles)
            axom_add_test(
                NAME ${_testname}
                COMMAND  quest_shaping_driver_ex 
                            -i ${shaping_data_dir}/circles.yaml
                            --method sampling
                            inline_mesh --min -6 -6 --max 6 6 --resolution 25 25 -d 2
                NUM_MPI_TASKS ${_nranks})
            # Analytic area for annulus w/ outer/inner radii 5 and 2.5 is ~58.905
            set_tests_properties(${_testname} PROPERTIES 
                PASS_REGULAR_EXPRESSION  "Volume of material 'steel' is 58.")

            set(_testname quest_shaping_driver_ex_sampling_circles_opposite)
            axom_add_test(
                NAME ${_testname}
                COMMAND  quest_shaping_driver_ex 
                        -i ${shaping_data_dir}/circles_opposite.yaml
                        --method sampling
                        inline_mesh --min -6 -6 --max 6 6 --resolution 25 25 -d 2
                NUM_MPI_TASKS ${_nranks})
            # Analytic area for annulus w/ outer/inner radii 5 and 2.5 is ~65.97
            set_tests_properties(${_testname} PROPERTIES 
                PASS_REGULAR_EXPRESSION  "Volume of material 'steel' is 65.")

            if(CONDUIT_FOUND AND AXOM_ENABLE_BUMP)
                foreach(_backing sidre conduit)
                    set(_testname quest_shaping_driver_ex_sampling_circles_blueprint_${_backing})
                    axom_add_test(
                        NAME ${_testname}
                        COMMAND  quest_shaping_driver_ex
                                -i ${shaping_data_dir}/circles.yaml
                                --method sampling
                                --verbose
                                inline_mesh_blueprint --backing ${_backing} --min -6 -6 --max 6 6 --resolution 25 25 -d 2
                        NUM_MPI_TASKS ${_nranks})
                    # Analytic area for annulus w/ outer/inner radii 5 and 2.5 is ~58.905
                    set_tests_properties(${_testname} PROPERTIES
                        PASS_REGULAR_EXPRESSION  "Volume of material 'steel' is 58.")
                endforeach()
            endif()

            set(_testname quest_shaping_driver_ex_sampling_balls_and_jacks)
            axom_add_test(
                NAME ${_testname}
                COMMAND  quest_shaping_driver_ex 
                        -i ${shaping_data_dir}/balls_and_jacks.yaml
                        --method sampling
                        --background-material air
                        inline_mesh --min -10 0 --max 60 50 --resolution 25 25 -d 2
                NUM_MPI_TASKS ${_nranks})
            # background: 3500; balls: ~373; jacks: ~230; air ~2897
            set_tests_properties(${_testname} PROPERTIES 
                PASS_REGULAR_EXPRESSION  "Volume of material 'air' is 2,?895.")

            set(_testname quest_shaping_driver_ex_sampling_ball_impact)
            axom_add_test(
                NAME ${_testname}
                COMMAND  quest_shaping_driver_ex 
                        -i ${shaping_data_dir}/ball_impact.yaml
                        --method sampling
                        --background-material air
                        inline_mesh --min -10 0 --max 40 30 --resolution 25 25 -d 2
                NUM_MPI_TASKS ${_nranks})
            # steel ball: semi-cirle of radius 5.5 has area ~47.516
            set_tests_properties(${_testname} PROPERTIES 
                PASS_REGULAR_EXPRESSION  "Volume of material 'steel' is 47.")

            # Tests 3D mesh against 2D contours
            set(_testname quest_shaping_driver_ex_sampling_ball_impact_3d)
            axom_add_test(
                NAME ${_testname}
                COMMAND  quest_shaping_driver_ex 
                        -i ${shaping_data_dir}/ball_impact.yaml
                        --method sampling
                        --background-material air
                        inline_mesh --min -30 -30 -10 --max 30 30 40 --resolution 16 16 16 -d3
                NUM_MPI_TASKS ${_nranks})
            # steel ball: cirle of radius 5.5 has analytic volume ~696.91
            set_tests_properties(${_testname} PROPERTIES 
                PASS_REGULAR_EXPRESSION  "Volume of material 'steel' is 6[89][0-9].")
        endif()

        # Tests 2D stl mesh with intersection-based shaper
        set(_testname quest_shaping_driver_ex_star_stl_2d)
        axom_add_test(
            NAME ${_testname}
            COMMAND  quest_shaping_driver_ex
                    -i ${shaping_data_dir}/flat_star.yaml
                    --method intersection
                    inline_mesh --min 0 0 --max 1 1 --resolution 4 4 -d 2
            NUM_MPI_TASKS ${_nranks})
        # steel triangle: star composed of 16 right triangles with
        # leg length 0.25 has analytic volume 0.5
        set_tests_properties(${_testname} PROPERTIES
            PASS_REGULAR_EXPRESSION  "Volume of material 'steel' is 0.5")

        # Tests 2D c2c contour
        if(C2C_FOUND)
            foreach(_policy ${AXOM_EXECUTION_POLICIES})
                # sets the number of threads for the omp policy; leave empty for non-omp policies
                set(_num_threads)
                if(_policy STREQUAL "omp")
                    set(_num_threads ${AXOM_TEST_NUM_OMP_THREADS})
                endif()

                set(_testname quest_shaping_driver_ex_semi_circle_2d_${_policy})

                axom_add_test(
                    NAME ${_testname}
                    COMMAND  quest_shaping_driver_ex
                            -i ${shaping_data_dir}/revolved_circle.yaml
                            --policy ${_policy}
                            --segments-per-knot-span 50
                            --method intersection
                            inline_mesh --min 0 0 --max 3 3 --resolution 3 3 -d 2
                    NUM_MPI_TASKS ${_nranks}
                    NUM_OMP_THREADS ${_num_threads})
                # steel unit semi-circle with an area of pi/2
                set_tests_properties(${_testname} PROPERTIES
                    PASS_REGULAR_EXPRESSION  "Volume of material 'steel' is 1.57")
            endforeach()

            # Test 2D C2C assembly input on an MFEM mesh
            set(_testname quest_shaping_driver_ex_heroic_roses_assembly)
            axom_add_test(
                NAME ${_testname}
                COMMAND  quest_shaping_driver_ex
                         -i ${shaping_data_dir}/heroic_roses_assembly.yaml
                         --method sampling
                         inline_mesh --min 0 0 --max 300 400 --resolution 150 200 -d 2
                NUM_MPI_TASKS ${_nranks})
            set_tests_properties(${_testname} PROPERTIES
                PASS_REGULAR_EXPRESSION  "Volume of material 'black' is 37,?301.")

            # Test heroic_roses.yaml
            set(_testname quest_shaping_driver_ex_heroic_roses)
            axom_add_test(
                NAME ${_testname}
                COMMAND  quest_shaping_driver_ex
                         -i ${shaping_data_dir}/heroic_roses.yaml
                         --method sampling
                         inline_mesh --min 0 0 --max 300 400 --resolution 150 200 -d 2
                NUM_MPI_TASKS ${_nranks})
            set_tests_properties(${_testname} PROPERTIES
                PASS_REGULAR_EXPRESSION  "Volume of material 'black' is 37,?301.")
        endif()

        # Test 2D MFEM mesh (linearize contours)
        set(_testname quest_shaping_driver_ex_heroic_roses_mfem)
        axom_add_test(
            NAME ${_testname}
            COMMAND  quest_shaping_driver_ex
                     -i ${shaping_data_dir}/heroic_roses_mfem.yaml
                     --method sampling
                     inline_mesh --min 0 0 --max 300 400 --resolution 150 200 -d 2
            NUM_MPI_TASKS ${_nranks})
        set_tests_properties(${_testname} PROPERTIES
            PASS_REGULAR_EXPRESSION  "Volume of material 'black' is 36,?66[0-9].")

        # Test 2D MFEM mesh (winding number)
        set(_testname quest_shaping_driver_ex_heroic_roses_mfem_cp)
        axom_add_test(
            NAME ${_testname}
            COMMAND  quest_shaping_driver_ex 
                     -i ${shaping_data_dir}/heroic_roses_mfem_cp.yaml
                     --method sampling --sampling windingnumber
                     inline_mesh --min 0 0 --max 300 400 --resolution 150 200 -d 2
            NUM_MPI_TASKS ${_nranks})
        set_tests_properties(${_testname} PROPERTIES
            PASS_REGULAR_EXPRESSION  "Volume of material 'black' is 36,?65[0-9].")

        # 3D shaping tests
        set(_nranks 3)
        set(_testname quest_shaping_driver_ex_sampling_sphere)
        axom_add_test(
            NAME ${_testname}
            COMMAND  quest_shaping_driver_ex 
                    -i ${shaping_data_dir}/sphere.yaml
                    --method sampling
                    inline_mesh --min -6 -6 -6 --max 6 6 6 --resolution 16 16 16 -d 3
            NUM_MPI_TASKS ${_nranks})
        # sphere of radius 5 has volume: 4/3 pi * r^3 ~523.6
        # input sphere is discretized and mesh is coarse; accuracy is within ~1%
        set_tests_properties(${_testname} PROPERTIES 
            PASS_REGULAR_EXPRESSION  "Volume of material 'steel' is 519.")

        set(_testname quest_shaping_driver_ex_sampling_spheres)
        axom_add_test(
            NAME ${_testname}
            COMMAND  quest_shaping_driver_ex 
                    -i ${shaping_data_dir}/spheres.yaml
                    --method sampling
                    --background-material void
                    inline_mesh --min -6 -6 -6 --max 6 6 6 --resolution 16 16 16 -d 3
            NUM_MPI_TASKS ${_nranks})
        # bbox volume: 12^3 = 1728; sphere(r=5): ~523.6; sphere(r=2): 33.5
        # expected analytic volume when fully resolved: ~1237.9
        set_tests_properties(${_testname} PROPERTIES 
            PASS_REGULAR_EXPRESSION  "Volume of material 'void' is 1,?239.")

        set(_testname quest_shaping_driver_ex_sampling_plane)
        axom_add_test(
            NAME ${_testname}
            COMMAND  quest_shaping_driver_ex 
                    -i ${shaping_data_dir}/plane.yaml
                    --method sampling
                    --background-material air
                    inline_mesh --min -430 -45 -35 --max 430 855 210 --resolution 16 16 16 -d 3
            NUM_MPI_TASKS ${_nranks})
        # background: 860*900*245=189,630,000; airplane volume from meshlab: 7,420,578.5
        # expected volume when fully resolved: 182,209,421.5
        # actual value is accurate to about 1% at coarse resolution
        set_tests_properties(${_testname} PROPERTIES 
            PASS_REGULAR_EXPRESSION  "Volume of material 'air' is 182,?227,?963")
    endif()
endif()
# Blueprint-only shaping test
if(CONDUIT_FOUND AND AXOM_ENABLE_BUMP AND AXOM_ENABLE_SIDRE AND AXOM_ENABLE_KLEE AND AXOM_ENABLE_TESTS AND AXOM_DATA_DIR)
    set(_nranks 1)
    foreach(_backing sidre conduit)
        set(_testname quest_shaping_driver_ex_sampling_blueprint_3D_${_backing})
        axom_add_test(NAME ${_testname}
                      COMMAND  quest_shaping_driver_ex 
                                -i ${shaping_data_dir}/spheres.yaml
                                --verbose
                                --method sampling
                                --sampling inout
                                --background-material void
                                inline_mesh_blueprint --backing ${_backing} --min -6 -6 -6 --max 6 6 6 --resolution 16 16 16 -d 3
                                --sampling-resolution 5 5 5
                                --quadrature-type gausslegendre
                      NUM_MPI_TASKS ${_nranks})
        # bbox volume: 12^3 = 1728; sphere(r=5): ~523.6; sphere(r=2): 33.5
        # expected analytic volume when fully resolved: ~1237.9
        # NOTE: the answer depends on the quadrature type. This answer is for gausslegendre.
        set_tests_properties(${_testname} PROPERTIES 
                             PASS_REGULAR_EXPRESSION  "Volume of material 'void' is 1,?239.")
    endforeach()
endif()

# Distributed closest point example -------------------------------------------
if(AXOM_ENABLE_MPI AND AXOM_ENABLE_SIDRE AND HDF5_FOUND)
    axom_add_executable(
            NAME        quest_distributed_distance_query_ex
            SOURCES     quest_distributed_distance_query_example.cpp
            OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
            DEPENDS_ON  ${quest_example_depends}
            FOLDER      axom/quest/examples
            )

    if(AXOM_ENABLE_TESTS AND AXOM_DATA_DIR)
        set(_nranks 3)

        # Run the distributed closest point example on N ranks for each enabled policy.
        # Query meshes match the original DCP example. Object meshes were
        # generated with src/tools/gen-multidom-point-mesh.py.
        set(_meshes "mdmesh.2x1" "mdmesh.2x3" "mdmesh.2x2x1" "mdmeshg.2x2x1")
        foreach(_mesh ${_meshes})
            string(REGEX MATCH "\\.[0-9]+(x[0-9]+)+$" _sizes "${_mesh}")
            string(REGEX MATCHALL "[0-9]+" _sizes ${_sizes})
            list(LENGTH _sizes _ndim)

            if(_ndim EQUAL 2)
                set(_dim 2)
                set(_shape circle)
                set(_object_mesh ${quest_data_dir}/dcp_object_circle.root)
            elseif(_ndim EQUAL 3)
                set(_dim 3)
                set(_shape sphere)
                set(_object_mesh ${quest_data_dir}/dcp_object_sphere.root)
            endif()

            foreach(_pol ${AXOM_EXECUTION_POLICIES})
                # sets the number of threads for the omp policy; leave empty for non-omp policies
                set(_num_threads)
                if(_pol STREQUAL "omp")
                    set(_num_threads ${AXOM_TEST_NUM_OMP_THREADS})
                endif()

                set(_test "quest_distributed_closest_point_run_${_dim}D_${_pol}_${_mesh}")
                axom_add_test(
                    NAME    ${_test}
                    COMMAND quest_distributed_distance_query_ex
                                --mesh-file ${quest_data_dir}/${_mesh}.root
                                --object-mesh-file ${_object_mesh}
                                --dist-threshold .3
                                --dynamic-distance-filtering
                                --policy ${_pol}
                                --distance-file dcp_closest_point_${_dim}d_${_pol}_${_mesh}
                    NUM_MPI_TASKS ${_nranks}
                    NUM_OMP_THREADS ${_num_threads})
                set_tests_properties(${_test}
                    PROPERTIES
                    PASS_REGULAR_EXPRESSION "Analytic verification for '${_shape}' found 0 errors")

                if(_pol STREQUAL "seq" AND
                   (_mesh STREQUAL "mdmesh.2x1" OR _mesh STREQUAL "mdmesh.2x2x1"))
                    # Keep fallback coverage for the non-dynamic filtering path
                    # with one 2D and one 3D seq case.
                    set(_static_test "${_test}_no_dynamic_distance_filtering")
                    axom_add_test(
                        NAME    ${_static_test}
                        COMMAND quest_distributed_distance_query_ex
                                    --mesh-file ${quest_data_dir}/${_mesh}.root
                                    --object-mesh-file ${_object_mesh}
                                    --dist-threshold .3
                                    --no-dynamic-distance-filtering
                                    --policy ${_pol}
                                    --distance-file dcp_closest_point_${_dim}d_${_pol}_${_mesh}_no_dynamic
                        NUM_MPI_TASKS ${_nranks}
                        NUM_OMP_THREADS ${_num_threads})
                    set_tests_properties(${_static_test}
                        PROPERTIES
                        PASS_REGULAR_EXPRESSION "Analytic verification for '${_shape}' found 0 errors")
                endif()
            endforeach()
        endforeach()

        foreach(_pol ${AXOM_EXECUTION_POLICIES})
            # sets the number of threads for the omp policy; leave empty for non-omp policies
            set(_num_threads)
            if(_pol STREQUAL "omp")
                set(_num_threads ${AXOM_TEST_NUM_OMP_THREADS})
            endif()

            set(_test "quest_distributed_closest_point_run_2D_${_pol}_single_domain_object")
            axom_add_test(
                NAME    ${_test}
                COMMAND quest_distributed_distance_query_ex
                            --mesh-file ${quest_data_dir}/mdmesh.2x1.root
                            --object-mesh-file ${quest_data_dir}/dcp_object_circle_single_domain.root
                            --dist-threshold .3
                            --policy ${_pol}
                            --distance-file dcp_closest_point_2d_${_pol}_single_domain_object
                NUM_MPI_TASKS ${_nranks}
                NUM_OMP_THREADS ${_num_threads})
            set_tests_properties(${_test}
                PROPERTIES
                PASS_REGULAR_EXPRESSION "Analytic verification for 'circle' found 0 errors")
        endforeach()

        # One object rank, one replica, and one rank without object points.
        if("seq" IN_LIST AXOM_EXECUTION_POLICIES)
            set(_test "quest_distributed_closest_point_partial_replication")
            axom_add_test(
                NAME    ${_test}
                COMMAND quest_distributed_distance_query_ex
                            --mesh-file ${quest_data_dir}/mdmesh.2x1.root
                            --object-mesh-file ${quest_data_dir}/dcp_object_circle_single_domain.root
                            --dist-threshold .3
                            --max-replication-factor 1
                            --policy seq
                            --distance-file dcp_closest_point_2d_seq_partial_replication
                NUM_MPI_TASKS ${_nranks})
            set_tests_properties(${_test}
                PROPERTIES
                PASS_REGULAR_EXPRESSION "Analytic verification for 'circle' found 0 errors")

            # Six object domains on eight ranks: only two domains get replicas.
            set(_test "quest_distributed_closest_point_multidomain_partial_replication")
            axom_add_test(
                NAME    ${_test}
                COMMAND quest_distributed_distance_query_ex
                            --mesh-file ${quest_data_dir}/mdmesh.2x1.root
                            --object-mesh-file ${quest_data_dir}/dcp_object_circle.root
                            --dist-threshold .3
                            --max-replication-factor 2
                            --policy seq
                            --distance-file dcp_closest_point_2d_seq_multidomain_partial_replication
                NUM_MPI_TASKS 8)
            set_tests_properties(${_test}
                PROPERTIES
                PASS_REGULAR_EXPRESSION "Analytic verification for 'circle' found 0 errors")
        endif()

        if("seq" IN_LIST AXOM_EXECUTION_POLICIES)
            set(_test "quest_distributed_closest_point_memory_instrumentation")
            axom_add_test(
                NAME    ${_test}
                COMMAND quest_distributed_distance_query_ex
                            --mesh-file ${quest_data_dir}/mdmesh.2x1.root
                            --object-mesh-file ${quest_data_dir}/dcp_object_circle.root
                            --dist-threshold .3
                            --policy seq
                            --track-memory
                            --trim-after-query
                            --sample-memory-ms 1
                            --distance-file dcp_closest_point_2d_seq_memory_instrumentation
                NUM_MPI_TASKS ${_nranks})
            set_tests_properties(${_test}
                PROPERTIES
                PASS_REGULAR_EXPRESSION "peak RSS during phase")
        endif()

        unset(_dim)
        unset(_mesh)
        unset(_meshes)
        unset(_ndim)
        unset(_num_threads)
        unset(_object_mesh)
        unset(_pol)
        unset(_nranks)
        unset(_shape)
        unset(_sizes)
        unset(_test)
        unset(_static_test)
    endif()
endif()

# Gregory mesh example ---------------------------------------------
if(CONDUIT_FOUND AND AXOM_ENABLE_BUMP)
    axom_add_executable(
        NAME        quest_gregory_mesh_ex
        SOURCES     quest_gregory_mesh_example.cpp
        OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
        DEPENDS_ON  ${quest_example_depends} conduit::conduit
        FOLDER      axom/quest/examples)
endif()

# Marching cubes example -------------------------------------------
if(CONDUIT_FOUND AND AXOM_ENABLE_BUMP)
    set(quest_marching_cubes_depends ${quest_example_depends} conduit::conduit bump)
    blt_list_append(TO quest_marching_cubes_depends IF AXOM_ENABLE_MPI ELEMENTS conduit::conduit_mpi)

    axom_add_executable(
            NAME        quest_marching_cubes_ex
            SOURCES     quest_marching_cubes_example.cpp
            OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
            DEPENDS_ON  ${quest_marching_cubes_depends}
            FOLDER      axom/quest/examples
            )

    # The input files are hdf5
    if(AXOM_ENABLE_TESTS AND AXOM_DATA_DIR AND HDF5_FOUND)
        set(_mc_nranks 1)
        if(AXOM_ENABLE_MPI)
            set(_mc_nranks 3)
        endif()

        # Run the example with each stored scalar field, mesh, and enabled policy.
        # Three ranks also cover the case where a rank has no mesh domains.
        set(_meshes "mdmesh.2x1" "mdmesh.2x3" "mdmesh.2x2x1" "mdmeshg.2x2x1")
        set(_mc_fields "dist_to_plane" "dist_to_center" "gyroid_fcn")
        set(_mc_list_test "quest_marching_cubes_list_fields")
        axom_add_test(
            NAME    ${_mc_list_test}
            COMMAND quest_marching_cubes_ex
                        --mesh-file ${quest_data_dir}/mdmesh.2x1.root
                        --list-fields
            NUM_MPI_TASKS ${_mc_nranks})
        set_tests_properties(${_mc_list_test}
            PROPERTIES PROCESSORS ${_mc_nranks}
                       REQUIRED_FILES "${quest_data_dir}/mdmesh.2x1.root"
                       PASS_REGULAR_EXPRESSION "dist_to_plane +\\| mesh +\\| float64 +\\| vertex +\\| \\[0, 2\\.6\\] +\\| yes"
                       FAIL_REGULAR_EXPRESSION "\\[ERROR\\]")

        # The mdmesh* files were generated by these commands:
        # src/tools/gen-cartesian-blueprint-mesh.py -ml=0,0 -mu=2,2 -ms=100,100 -dc=2,1 \
        #   --field all --center=1,.4 --normal=1,.4 --scale=3,3 --offset=1.25 -o mdmesh.2x1
        # src/tools/gen-cartesian-blueprint-mesh.py -ml=0,0 -mu=2,2 -ms=100,100 -dc=2,3 \
        #   --field all --center=1,.4 --normal=1,.4 --scale=3,3 --offset=1.25 -o mdmesh.2x3
        # src/tools/gen-cartesian-blueprint-mesh.py -ml=0,0,0 -mu=2,2,2 -ms=20,20,15 -dc=2,2,1 \
        #   --field all --center=1,.4,1.2 --normal=1,.4,1.2 --scale=3,3,1.5 --offset=1.25 \
        #   -o mdmesh.2x2x1
        # src/tools/gen-cartesian-blueprint-mesh.py -ml=0,0,0 -mu=2,2,2 -ms=20,20,15 -dc=2,2,1 \
        #   --strided --field all --center=1,.4,1.2 --normal=1,.4,1.2 --scale=3,3,1.5 \
        #   --offset=1.25 -o mdmeshg.2x2x1
        foreach(_pol ${AXOM_EXECUTION_POLICIES})
            # sets the number of threads for the omp policy; leave empty for non-omp policies
            set(_num_threads)
            if(_pol STREQUAL "omp")
                set(_num_threads ${AXOM_TEST_NUM_OMP_THREADS})
            endif()

            foreach(_mesh ${_meshes})
                # Determine problem dimension by mesh filename.
                string(REGEX MATCH "\\.[0-9]+(x[0-9]+)+$" _sizes "${_mesh}")
                string(REGEX MATCHALL "[0-9]+" _sizes ${_sizes})
                list(LENGTH _sizes _ndim)

                foreach(_field ${_mc_fields})
                    foreach(_backend legacy bump)
                        set(_backend_args)
                        if(_backend STREQUAL "bump")
                            set(_backend_args --useBumpBackend)
                        endif()

                        set(_test "quest_marching_cubes_${_backend}_run_${_ndim}D_${_pol}_${_mesh}_${_field}")
                        axom_add_test(
                            NAME    ${_test}
                            COMMAND quest_marching_cubes_ex
                                        --policy ${_pol}
                                        --mesh-file ${quest_data_dir}/${_mesh}.root
                                        --field ${_field}
                                        --contourVal 1.25
                                        --output ${_test}
                                        ${_backend_args}
                            NUM_MPI_TASKS ${_mc_nranks}
                            NUM_OMP_THREADS ${_num_threads})
                        # CTest ignores the exit code when PASS_REGULAR_EXPRESSION is set;
                        # require a nonempty contour and reject any logged error explicitly.
                        set_tests_properties(${_test}
                            PROPERTIES PROCESSORS ${_mc_nranks}
                                       REQUIRED_FILES "${quest_data_dir}/${_mesh}.root"
                                       PASS_REGULAR_EXPRESSION "Contour mesh has \\{min:[0-9]+, max:[0-9]+, sum:[1-9][0-9]*,"
                                       FAIL_REGULAR_EXPRESSION "\\[ERROR\\]")
                    endforeach()
                endforeach()
            endforeach()
        endforeach()

        # Contour an unstructured hex mesh with the Bump backend. mc_uhex.root was generated with:
        # src/tools/gen-cartesian-blueprint-mesh.py -ml 0,0,0 -mu 1,1,1 -ms 12,12,12 -dc 1,1,1 \
        #   --topology unstructured --field sphere --center 0.5,0.5,0.5 --radius 0.25 \
        #   --protocol hdf5 -o mc_uhex
        set(_mesh "${quest_data_dir}/mc_uhex.root")
        set(_test "quest_marching_cubes_list_fields_unstructured")
        axom_add_test(
            NAME    ${_test}
            COMMAND quest_marching_cubes_ex
                        --mesh-file ${_mesh}
                        --list-fields
            NUM_MPI_TASKS 1)
        set_tests_properties(${_test}
            PROPERTIES REQUIRED_FILES "${_mesh}"
                       PASS_REGULAR_EXPRESSION "fcn +\\| mesh +\\| float64 +\\| vertex +\\| .* +\\| no: requires --useBumpBackend"
                       FAIL_REGULAR_EXPRESSION "\\[ERROR\\]")

        set(_test "quest_marching_cubes_list_fields_unstructured_bump")
        axom_add_test(
            NAME    ${_test}
            COMMAND quest_marching_cubes_ex
                        --mesh-file ${_mesh}
                        --useBumpBackend
                        --list-fields
            NUM_MPI_TASKS 1)
        set_tests_properties(${_test}
            PROPERTIES REQUIRED_FILES "${_mesh}"
                       PASS_REGULAR_EXPRESSION "fcn +\\| mesh +\\| float64 +\\| vertex +\\| .* +\\| yes"
                       FAIL_REGULAR_EXPRESSION "\\[ERROR\\]")

        foreach(_pol ${AXOM_EXECUTION_POLICIES})
            set(_test "quest_marching_cubes_bump_run_3D_${_pol}_unstructured_hex")
            axom_add_test(
                NAME    ${_test}
                COMMAND quest_marching_cubes_ex
                            --policy ${_pol}
                            --useBumpBackend
                            --mesh-file ${_mesh}
                            --field fcn
                            --contourVal 0
                            --output ${_test}
                            --blueprint-contour-file ${_test}_blueprint
                NUM_MPI_TASKS 1)
            set_tests_properties(${_test}
                PROPERTIES REQUIRED_FILES "${_mesh}"
                           PASS_REGULAR_EXPRESSION "Contour mesh has \\{min:[0-9]+, max:[0-9]+, sum:[1-9][0-9]*,"
                           FAIL_REGULAR_EXPRESSION "\\[ERROR\\]")
        endforeach()

        # An empty contour has no Blueprint domains to write.
        set(_test "quest_marching_cubes_empty_blueprint")
        axom_add_test(
            NAME    ${_test}
            COMMAND quest_marching_cubes_ex
                        --useBumpBackend --mesh-file ${_mesh} --field fcn --contourVal 99
                        --output ${_test} --blueprint-contour-file ${_test}_blueprint
            NUM_MPI_TASKS 1)
        set_tests_properties(${_test}
            PROPERTIES REQUIRED_FILES "${_mesh}"
                       PASS_REGULAR_EXPRESSION "Empty contour.*no Blueprint output"
                       FAIL_REGULAR_EXPRESSION "\\[ERROR\\];Wrote Blueprint contour")

        set(_test "quest_marching_cubes_conflicting_outputs")
        axom_add_test(
            NAME    ${_test}
            COMMAND quest_marching_cubes_ex
                        --useBumpBackend --mesh-file ${_mesh} --field fcn
                        --output ${_test} --blueprint-contour-file ./${_test}
            NUM_MPI_TASKS 1)
        set_tests_properties(${_test}
            PROPERTIES REQUIRED_FILES "${_mesh}"
                       PASS_REGULAR_EXPRESSION "must differ from --output")

        set(_test "quest_marching_cubes_skip_blueprint")
        axom_add_test(
            NAME    ${_test}
            COMMAND quest_marching_cubes_ex
                        --useBumpBackend --mesh-file ${_mesh} --field fcn
                        --skip-contour-output --blueprint-contour-file ${_test}
            NUM_MPI_TASKS 1)
        set_tests_properties(${_test}
            PROPERTIES REQUIRED_FILES "${_mesh}"
                       PASS_REGULAR_EXPRESSION "excludes --(skip-contour-output|blueprint-contour-file)")

        # Legacy scratch arrays must honor a host pool even when Axom defaults to malloc.
        if(UMPIRE_FOUND)
            set(_test "quest_marching_cubes_host_pool")
            set(_mesh "${quest_data_dir}/mdmesh.2x1.root")
            axom_add_test(
                NAME    ${_test}
                COMMAND quest_marching_cubes_ex
                            --policy seq
                            --useDevicePool
                            --mesh-file ${_mesh}
                            --field dist_to_plane
                            --contourVal 1.25
                            --skip-contour-output
                NUM_MPI_TASKS 1)
            set_tests_properties(${_test}
                PROPERTIES REQUIRED_FILES "${_mesh}"
                           PASS_REGULAR_EXPRESSION "Contour mesh has \\{min:[0-9]+, max:[0-9]+, sum:[1-9][0-9]*,"
                           FAIL_REGULAR_EXPRESSION "\\[ERROR\\];Incorrect allocator ID")
        endif()

        unset(_backend)
        unset(_backend_args)
        unset(_field)
        unset(_mc_fields)
        unset(_mc_list_test)
        unset(_mc_nranks)
        unset(_mesh)
        unset(_meshes)
        unset(_ndim)
        unset(_num_threads)
        unset(_pol)
        unset(_sizes)
        unset(_test)
    endif()

endif()

# Point in cell example -------------------------------------------------------
if(MFEM_FOUND)
    axom_add_executable(
        NAME        quest_point_in_cell_benchmark_ex
        SOURCES     point_in_cell_benchmark.cpp
        OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
        DEPENDS_ON  ${quest_example_depends} mfem
        FOLDER      axom/quest/examples
        )
endif()

# Delaunay triangulation example ----------------------------------------------
axom_add_executable(
    NAME        quest_delaunay_triangulation_ex
    SOURCES     delaunay_triangulation.cpp
    OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
    DEPENDS_ON  ${quest_example_depends}
    FOLDER      axom/quest/examples
    )

if(AXOM_ENABLE_TESTS)
    foreach(d 2 3)
        axom_add_test(
            NAME quest_delaunay_${d}_test
            COMMAND quest_delaunay_triangulation_ex -d ${d} -o delaunay_mesh_${d}d -n 100
            )
    endforeach()
endif()

# Scattered interpolation example --------------------------------------------
if(AXOM_ENABLE_SIDRE)
    axom_add_executable(
        NAME        quest_scattered_interpolation_ex
        SOURCES     scattered_interpolation.cpp
        OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
        DEPENDS_ON  ${quest_example_depends}
        FOLDER      axom/quest/examples
        )

    if(AXOM_ENABLE_TESTS)
        foreach(d 2 3)
            axom_add_test(
                NAME quest_scattered_interpolation_${d}_test
                COMMAND quest_scattered_interpolation_ex -d ${d} -n 10000 -q 20000
                )
        endforeach()

        axom_add_test(
            NAME quest_scattered_interpolation_grid_2d_test
            COMMAND quest_scattered_interpolation_ex -d 2 --grid-res 20 20 -q 200
            )

        axom_add_test(
            NAME quest_scattered_interpolation_grid_3d_test
            COMMAND quest_scattered_interpolation_ex -d 3 --grid-res 3 3 3 -q 200
            )
    endif()
endif()


# Quest signed distance and inout interface examples (C++ and Fortran) --------

axom_add_executable(
    NAME       quest_signed_distance_interface_ex
    SOURCES    quest_signed_distance_interface.cpp
    OUTPUT_DIR ${EXAMPLE_OUTPUT_DIRECTORY}
    DEPENDS_ON ${quest_example_depends}
    FOLDER      axom/quest/examples
    )

axom_add_executable(
    NAME        quest_inout_interface_ex
    SOURCES     quest_inout_interface.cpp
    OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
    DEPENDS_ON  ${quest_example_depends}
    FOLDER      axom/quest/examples
    )

if(AXOM_ENABLE_TESTS AND AXOM_DATA_DIR)
    set(_num_ranks 1)
    if(AXOM_ENABLE_MPI)
        set(_num_ranks 2)
    endif()

    axom_add_test(
        NAME quest_inout_interface_3D_test
        COMMAND quest_inout_interface_ex -i ${quest_data_dir}/sphere_binary.stl
        NUM_MPI_TASKS ${_num_ranks}
        )
    if(C2C_FOUND)
        axom_add_test(
            NAME quest_inout_interface_2D_test
            COMMAND quest_inout_interface_ex -i ${AXOM_DATA_DIR}/contours/unit_circle.contour
            NUM_MPI_TASKS ${_num_ranks}
            )
    endif()
endif()

if (ENABLE_FORTRAN)

    set(quest_fortran_examples quest_signed_distance_interface)
    
    if("${AXOM_CONFIG_NAME}" STREQUAL "GNU-Debug-shared-mpi-openmp")
        # The gcc-11 docker image does not work, turning off for now
        set(_has_inout_fortran_example FALSE)
    elseif("${CMAKE_Fortran_COMPILER}" MATCHES "amdflang$" AND
       CMAKE_BUILD_TYPE MATCHES "(Debug|RelWithDebInfo)")
        # The inout Fortran example fails to compile with hipcc/amdflang in debug configurations
        set(_has_inout_fortran_example FALSE)
    else()
        set(_has_inout_fortran_example TRUE)
        blt_list_append(TO quest_fortran_examples ELEMENTS quest_inout_interface)
    endif()

    foreach(_t ${quest_fortran_examples})
        set(_example_name "${_t}_F_ex")
        axom_add_executable(
            NAME       ${_example_name}
            SOURCES    ${_t}.F
            OUTPUT_DIR ${EXAMPLE_OUTPUT_DIRECTORY}
            DEPENDS_ON ${quest_example_depends}
            FOLDER     axom/quest/examples)

        # When CUDA is enabled, BLT will determine the correct linker, so don't override it here
        if(NOT AXOM_ENABLE_CUDA)
            if ("${CMAKE_Fortran_COMPILER_ID}" STREQUAL "Intel" OR "${CMAKE_CXX_COMPILER_ID}" STREQUAL "IntelLLVM")
                set_target_properties(${_example_name}
                                      PROPERTIES LINKER_LANGUAGE Fortran)
            else()
                set_target_properties(${_example_name}
                                      PROPERTIES LINKER_LANGUAGE CXX)
            endif()
        endif()
    endforeach()

    if(AXOM_ENABLE_TESTS AND AXOM_DATA_DIR AND ${_has_inout_fortran_example})
        set(_num_ranks 1)
        if(AXOM_ENABLE_MPI)
            set(_num_ranks 2)
        endif()
        axom_add_test(
            NAME quest_inout_interface_F_test
            COMMAND quest_inout_interface_F_ex ${quest_data_dir}/sphere_binary.stl
            NUM_MPI_TASKS ${_num_ranks})
    endif()
endif()

# Quest winding number example ------------------------------------------------

if( MFEM_FOUND)
    axom_add_executable(
        NAME        quest_winding_number_2d_ex
        SOURCES     quest_winding_number_2d.cpp
        OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
        DEPENDS_ON  axom mfem cli11 fmt
        FOLDER      axom/quest/examples
        )
endif()

if(MFEM_FOUND AND OPENCASCADE_FOUND)
    axom_add_executable(
        NAME        quest_winding_number_3d_ex
        SOURCES     quest_winding_number_3d.cpp
        OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
        DEPENDS_ON  axom mfem cli11 fmt opencascade
        FOLDER      axom/quest/examples
        )

    if(AXOM_ENABLE_TESTS AND AXOM_DATA_DIR)
        # 3D query regression-style runs over several STEP models.
        # Keep query grids small enough that Debug builds run quickly.
        # These tests validate that we produce stable summary stats for the winding/inout fields.
        set(_wn3d_step_models connector sliced_cylinder teardrop tet boxed_sphere)
        foreach(_model ${_wn3d_step_models})
            # Keep float comparisons fairly strict: match several significant digits in scientific notation.
            # NOTE: CTest treats PASS_REGULAR_EXPRESSION lists as "any-of", so we must use a
            # single regex string (per model) that matches the INOUT_STATS.
            set(_res_i 10)
            set(_res_j 10)
            set(_res_k 10)
            set(_pass_regex "INOUT_STATS:.*pos_dofs=.*neg_dofs=")
            if(_model STREQUAL "connector")
                set(_res_i 5)
                set(_res_j 5)
                set(_res_k 5)
                string(CONCAT _pass_regex
                    "INOUT_STATS:.*"
                    "pos_dofs=14.*"
                    "neg_dofs=0")
            elseif(_model STREQUAL "sliced_cylinder")
                string(CONCAT _pass_regex
                    "INOUT_STATS:.*"
                    "pos_dofs=445.*"
                    "neg_dofs=0")
            elseif(_model STREQUAL "teardrop")
                string(CONCAT _pass_regex
                    "INOUT_STATS:.*"
                    "pos_dofs=293.*"
                    "neg_dofs=0")
            elseif(_model STREQUAL "tet")
                string(CONCAT _pass_regex
                    "INOUT_STATS:.*"
                    "pos_dofs=65.*"
                    "neg_dofs=0")
            elseif(_model STREQUAL "boxed_sphere")
                string(CONCAT _pass_regex
                    "INOUT_STATS:.*"
                    "pos_dofs=473.*"
                    "neg_dofs=0")
            endif()

            set(_testname "quest_winding_number_3d_${_model}_res${_res_i}")
            axom_add_test(
                NAME ${_testname}
                COMMAND quest_winding_number_3d_ex
                        --input ${quest_data_dir}/step/${_model}.step
                        --output-prefix wn3d_${_model}_res${_res_i}
                        --no-vis
                        --stats
                        --policy seq
                        query_mesh --res ${_res_i} ${_res_j} ${_res_k} --order 1)
            set_tests_properties(${_testname} PROPERTIES
                PASS_REGULAR_EXPRESSION "${_pass_regex}")
        endforeach()
    endif()
endif()


if(OPENCASCADE_FOUND)
    axom_add_executable(
        NAME        quest_step_moments_ex
        SOURCES     quest_step_moments.cpp
        OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
        DEPENDS_ON  axom cli11 fmt opencascade
        FOLDER      axom/quest/examples
    )

    axom_add_executable(
        NAME        quest_step_file_ex
        SOURCES     quest_step_file.cpp
        OUTPUT_DIR  ${EXAMPLE_OUTPUT_DIRECTORY}
        DEPENDS_ON  axom cli11 fmt opencascade
        FOLDER      axom/quest/examples
    )

    if(AXOM_ENABLE_TESTS AND AXOM_DATA_DIR)
        set(_num_ranks 1)
        if(AXOM_ENABLE_MPI)
            set(_num_ranks 2)
        endif()

        axom_add_test(
            NAME quest_step_moments_revolved_sphere
            COMMAND quest_step_moments_ex -f ${quest_data_dir}/step/revolved_sphere.step
                                         --integral both
                                         --order 1
                                         --npts 16)
        set_tests_properties(quest_step_moments_revolved_sphere PROPERTIES
            PASS_REGULAR_EXPRESSION "SUMMARY surface_m0=3\\.14159265358979[0-9]*e\\+02 volume_m0=5\\.23598775598298[0-9]*e\\+02")

        axom_add_test(
            NAME quest_step_file_sliced_cylinder
            COMMAND quest_step_file_ex  -f ${quest_data_dir}/step/sliced_cylinder.step
                                        -o step_sliced_cylinder
                                        --output-trimmed vtk
                                        --output-untrimmed stl
                                        --output-svg
                                        --deflection 1e-2
                                        --angular-deflection .1
            NUM_MPI_TASKS ${_num_ranks})
        set_tests_properties(quest_step_file_sliced_cylinder PROPERTIES
            PASS_REGULAR_EXPRESSION  "5 patches .* 18 trimming curves")

        axom_add_test(
            NAME quest_step_file_tet
            COMMAND quest_step_file_ex  -f ${quest_data_dir}/step/tet.step -o step_tet
            NUM_MPI_TASKS ${_num_ranks})
        set_tests_properties(quest_step_file_tet PROPERTIES
            PASS_REGULAR_EXPRESSION  "4 patches .* 12 trimming curves")

        axom_add_test(
            NAME quest_step_file_boxed_sphere
            COMMAND quest_step_file_ex  -f ${quest_data_dir}/step/boxed_sphere.step -o step_boxed_sphere
            NUM_MPI_TASKS ${_num_ranks})
        set_tests_properties(quest_step_file_boxed_sphere PROPERTIES
            PASS_REGULAR_EXPRESSION  "192 patches .* 968 trimming curves")

    endif()
endif()
