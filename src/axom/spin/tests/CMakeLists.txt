# Copyright (c) Lawrence Livermore National Security, LLC and other
# Axom Project Contributors. See top-level LICENSE and COPYRIGHT
# files for dates and other details.
#
# SPDX-License-Identifier: (BSD-3-Clause)
#------------------------------------------------------------------------------
# Unit tests for Spin component
#------------------------------------------------------------------------------

set(spin_tests
    spin_bvh_ordering.cpp
    spin_bvh_stack.cpp
    spin_hilbert_fsm.cpp
    spin_hilbert_index.cpp
    spin_hilbert_tables.cpp
    spin_implicit_grid.cpp
    spin_morton.cpp
    spin_octree.cpp
    spin_rectangular_lattice.cpp
    spin_spatial_octree.cpp
    spin_uniform_grid.cpp
   )

set(spin_tests_depends
    spin
    gtest
    fmt
    )

# Set the number of threads for tests using the OpenMP execution space
set(_num_threads)
if(AXOM_ENABLE_OPENMP)
    set(_num_threads ${AXOM_TEST_NUM_OMP_THREADS})
endif()

foreach ( test ${spin_tests} )

    get_filename_component( test_name ${test} NAME_WE )

    axom_add_executable(
      NAME       ${test_name}_test
      SOURCES    ${test}
      HEADERS    hilbert_reference.hpp
      OUTPUT_DIR ${TEST_OUTPUT_DIRECTORY}
      DEPENDS_ON ${spin_tests_depends}
      FOLDER     axom/spin/tests
      )

    axom_add_test(
      NAME    ${test_name}
      COMMAND ${test_name}_test
      NUM_OMP_THREADS ${_num_threads}
      )

endforeach()

if (AXOM_ENABLE_MINT)

    axom_add_executable(
      NAME       spin_bvh_test
      SOURCES    spin_bvh.cpp
      OUTPUT_DIR ${TEST_OUTPUT_DIRECTORY}
      DEPENDS_ON ${spin_tests_depends} mint
      FOLDER     axom/spin/tests
      )

    axom_add_test(
      NAME            spin_bvh
      COMMAND         spin_bvh_test
      NUM_OMP_THREADS ${_num_threads}
      )

endif()

#------------------------------------------------------------------------------
# Check that the checked-in Hilbert tables match their generator script.
# spin_hilbert_tables verifies every entry against the scalar reference;
# this test catches a script change that was not followed by regeneration.
#------------------------------------------------------------------------------
if (EXISTS "${Python_EXECUTABLE}")

    axom_add_test(
      NAME    spin_hilbert_tables_generated
      COMMAND ${Python_EXECUTABLE}
              ${PROJECT_SOURCE_DIR}/axom/spin/internal/generate_hilbert_tables.py --check
      )

endif()
