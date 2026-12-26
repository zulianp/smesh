cmake_minimum_required(VERSION 3.20)

project(smesh VERSION 0.1.0 LANGUAGES C CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
set(SMESH_PUBLIC_SUBMODULES "")
include(cmake/SMESHOptions.cmake)
include(cmake/SMESHDependencies.cmake)
include(cmake/SMESHSanitizer.cmake)
include(cmake/SMESHNumbers.cmake)
include(cmake/SMESHUtils.cmake)

if(SMESH_ENABLE_PYTHON)
    include(cmake/SMESHPython.cmake)
endif()

set(SMESH_LIBRARY_SCAN_DIRS
    "src/base"
    "src/compression"
    "src/drivers"
    "src/frontend"
    "src/graph"
    "src/io"
    "src/mesh"
    "src/mesh/conversions"
    "src/mesh/geometry"
    "src/mesh/hierarchy"
    "src/mesh/ordering"
    "src/mesh/semistructured"
    "src/mesh/semistructured/graph"
    "src/mesh/semistructured/hierarchy"
    "src/mesh/semistructured/hierarchy/sshex8"
    "src/mesh/semistructured/hierarchy/ssquad4"
    "src/mesh/semistructured/hierarchy/sstet4"
    "src/mesh/surface"
    "src/mesh/refinement"
    "src/mesh/sets"
    "src/points"
    "src/profile"
    "src/quadrature"
    "src/shape"
    "src/sorting"
    "src/utils"
    "src/outofcore"
    "src/grid"
    "src/arrays"
)

if(SMESH_ENABLE_MPI)
    list(APPEND SMESH_LIBRARY_SCAN_DIRS "src/distributed")
    list(APPEND SMESH_LIBRARY_SCAN_DIRS "src/distributed/sorting")
endif()

set(_smesh_library_files "")
set(_smesh_library_include_dirs "")
foreach(_dir IN LISTS SMESH_LIBRARY_SCAN_DIRS)
    if(NOT IS_ABSOLUTE "${_dir}")
        set(_dir "${CMAKE_CURRENT_SOURCE_DIR}/${_dir}")
    endif()

    file(GLOB _dir_files
        LIST_DIRECTORIES false
        CONFIGURE_DEPENDS
        "${_dir}/*.c"
        "${_dir}/*.cc"
        "${_dir}/*.cpp"
        "${_dir}/*.cxx"
        "${_dir}/*.h"
        "${_dir}/*.hh"
        "${_dir}/*.hpp"
        "${_dir}/*.hxx"
        "${_dir}/*.inl"
    )

    if(SMESH_ENABLE_CUDA)
        # Add CUDA files to the library if CUDA is enabled
        file(GLOB_RECURSE _dir_cuda_files
            LIST_DIRECTORIES false
            CONFIGURE_DEPENDS
            "${_dir}/cuda/*.c"
            "${_dir}/cuda/*.cc"
            "${_dir}/cuda/*.cpp"
            "${_dir}/cuda/*.cxx"
            "${_dir}/cuda/*.cu"
            "${_dir}/cuda/*.cuh"
            "${_dir}/*.cu"
            "${_dir}/*.cuh"
        )
        message(STATUS "CUDA files: ${_dir_cuda_files}")
        list(APPEND _dir_files ${_dir_cuda_files})
    else()
        file(GLOB_RECURSE _dir_fallback_files
        LIST_DIRECTORIES false
        CONFIGURE_DEPENDS
        "${_dir}/*.fallback.cpp")
        # message(STATUS "Fallback files: ${_dir_fallback_files}")
        list(APPEND _dir_files ${_dir_fallback_files})
    endif()

    list(APPEND _smesh_library_include_dirs "${_dir}")
    foreach(_file IN LISTS _dir_files)
        if(_file MATCHES "\\.(h|hh|hpp|hxx|inl|cuh)$")
            get_filename_component(_file_dir "${_file}" DIRECTORY)
            list(APPEND _smesh_library_include_dirs "${_file_dir}")
        endif()
    endforeach()
    list(APPEND _smesh_library_files ${_dir_files})

    
endforeach()

list(REMOVE_DUPLICATES _smesh_library_include_dirs)
set(_smesh_library_build_include_dirs "")
foreach(_inc_dir IN LISTS _smesh_library_include_dirs)
    list(APPEND _smesh_library_build_include_dirs "$<BUILD_INTERFACE:${_inc_dir}>")
endforeach()


list(FILTER _smesh_library_files EXCLUDE REGEX "\\.exe\\.(c|cc|cpp|cxx)$")
list(REMOVE_DUPLICATES _smesh_library_files)
set(_smesh_public_headers ${_smesh_library_files})
list(FILTER _smesh_public_headers INCLUDE REGEX "\\.(h|hh|hpp|hxx|inl|cuh)$")

if(SMESH_ENABLE_HIP)
    set(_smesh_device_sources ${_smesh_library_files})
    list(FILTER _smesh_device_sources INCLUDE REGEX "\\.cu$")
    set_source_files_properties(${_smesh_device_sources} PROPERTIES LANGUAGE HIP)
endif()

add_library(smesh ${_smesh_library_files})
target_link_libraries(smesh
    PUBLIC
        ${SMESH_PUBLIC_SUBMODULES}
        ${SMESH_DEP_LIBRARIES}
    PRIVATE
        ${SMESH_SUBMODULES}
)

# Dependency include paths (kept PRIVATE unless they leak through public headers).
if(SMESH_DEP_INCLUDES OR SMESH_BUILD_INCLUDES)
    target_include_directories(smesh PRIVATE ${SMESH_DEP_INCLUDES} ${SMESH_BUILD_INCLUDES})
endif()

add_library(smesh::smesh ALIAS smesh)

set_target_properties(smesh PROPERTIES
    CXX_STANDARD 17
    CXX_STANDARD_REQUIRED YES
    CXX_EXTENSIONS YES
    POSITION_INDEPENDENT_CODE ON
)

# Ensure any target that links `smesh` (and thus includes smesh headers) is
# compiled with C++17. This fixes build failures on toolchains defaulting to
# C++14 (e.g. `if constexpr` requires C++17).
target_compile_features(smesh PUBLIC cxx_std_17)

target_include_directories(smesh
    PUBLIC
        ${_smesh_library_build_include_dirs}
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

set(_smesh_driver_targets "")
if(SMESH_ENABLE_DRIVERS)
    set(_smesh_driver_scan_dirs "${CMAKE_CURRENT_SOURCE_DIR}/src/drivers")
    # The benchmarks measure MPI: exchange, I/O, and the distributed mesh.
    if(SMESH_ENABLE_MPI)
        list(APPEND _smesh_driver_scan_dirs "${CMAKE_CURRENT_SOURCE_DIR}/src/benchmark/drivers")
    endif()
    foreach(_smesh_driver_scan_dir IN LISTS _smesh_driver_scan_dirs)
        if(NOT EXISTS "${_smesh_driver_scan_dir}")
            continue()
        endif()

        file(GLOB_RECURSE _smesh_driver_sources
            LIST_DIRECTORIES false
            CONFIGURE_DEPENDS
            "${_smesh_driver_scan_dir}/*.exe.cpp"
        )

        foreach(_driver_source IN LISTS _smesh_driver_sources)
            file(RELATIVE_PATH _driver_rel "${_smesh_driver_scan_dir}" "${_driver_source}")

            get_filename_component(_driver_target "${_driver_rel}" NAME_WE) # => foo.exe
            string(REGEX REPLACE "\\.exe$" "" _driver_target "${_driver_target}")

            if("${_driver_target}" IN_LIST _smesh_driver_targets)
                string(REGEX REPLACE "\\.exe\\.cpp$" "" _driver_target "${_driver_rel}")
                string(REPLACE "/" "_" _driver_target "${_driver_target}")
                string(REPLACE "\\" "_" _driver_target "${_driver_target}")
            endif()

            add_executable("${_driver_target}" "${_driver_source}")
            target_link_libraries("${_driver_target}" PRIVATE smesh)
            if(TARGET matrixio::matrixio)
                target_link_libraries("${_driver_target}" PRIVATE matrixio::matrixio)
            endif()
            if(SMESH_DEP_INCLUDES OR SMESH_BUILD_INCLUDES)
                target_include_directories("${_driver_target}" PRIVATE ${SMESH_DEP_INCLUDES} ${SMESH_BUILD_INCLUDES})
            endif()
            list(APPEND _smesh_driver_targets "${_driver_target}")
        endforeach()
    endforeach()

    if(SMESH_ENABLE_SSDF AND TARGET refine_adaptive_surface)
        # Build-tree only: ssdf is not part of the smesh export set.
        target_link_libraries(refine_adaptive_surface PRIVATE "$<BUILD_INTERFACE:${SMESH_SSDF_TARGET}>")
        target_compile_definitions(refine_adaptive_surface PRIVATE SMESH_HAS_SSDF=1)
        message(STATUS "refine_adaptive_surface: distance queries via ${SMESH_SSDF_TARGET}")
    endif()
endif()


if(SMESH_ENABLE_MPI AND SMESH_ENABLE_DEMO)
    set(_smesh_demo_scan_dir "${CMAKE_CURRENT_SOURCE_DIR}/demo")
    set(_smesh_demo_targets "")
    if(EXISTS "${_smesh_demo_scan_dir}")
        file(GLOB_RECURSE _smesh_demo_sources
            LIST_DIRECTORIES false
            CONFIGURE_DEPENDS
            "${_smesh_demo_scan_dir}/*.exe.cpp"
        )

        foreach(_demo_source IN LISTS _smesh_demo_sources)
            file(RELATIVE_PATH _demo_rel "${_smesh_demo_scan_dir}" "${_demo_source}")

            get_filename_component(_demo_target "${_demo_rel}" NAME_WE) # => foo.exe
            string(REGEX REPLACE "\\.exe$" "" _demo_target "${_demo_target}")

            if("${_demo_target}" IN_LIST _smesh_demo_targets
            OR "${_demo_target}" IN_LIST _smesh_driver_targets)
                string(REGEX REPLACE "\\.exe\\.cpp$" "" _demo_target "${_demo_rel}")
                string(REPLACE "/" "_" _demo_target "${_demo_target}")
                string(REPLACE "\\" "_" _demo_target "${_demo_target}")
            endif()

            add_executable("${_demo_target}" "${_demo_source}")
            target_link_libraries("${_demo_target}" PRIVATE smesh)
            if(TARGET matrixio::matrixio)
                target_link_libraries("${_demo_target}" PRIVATE matrixio::matrixio)
            endif()
            if(SMESH_DEP_INCLUDES OR SMESH_BUILD_INCLUDES)
                target_include_directories("${_demo_target}" PRIVATE ${SMESH_DEP_INCLUDES} ${SMESH_BUILD_INCLUDES})
            endif()
            list(APPEND _smesh_demo_targets "${_demo_target}")
        endforeach()
    endif()

endif()

set(_smesh_install_dependency_targets "")
if(TARGET smesh_mpi_sort)
    list(APPEND _smesh_install_dependency_targets smesh_mpi_sort)
endif()

install(
    TARGETS smesh ${_smesh_driver_targets} ${_smesh_demo_targets} ${_smesh_install_dependency_targets}
    EXPORT smeshTargets
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    INCLUDES DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

if(TARGET smesh_mpi_sort AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/external/mpi-sort/include/mpi-sort.h")
    install(
        FILES "${CMAKE_CURRENT_SOURCE_DIR}/external/mpi-sort/include/mpi-sort.h"
        DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
    )
endif()


install(
    EXPORT smeshTargets
    NAMESPACE smesh::
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/smesh
)

set(_smesh_config_hpp_in "${CMAKE_CURRENT_SOURCE_DIR}/src/base/smesh_config.hpp.in")
set(_smesh_config_hpp_out "${CMAKE_CURRENT_BINARY_DIR}/smesh_config.hpp")
configure_file("${_smesh_config_hpp_in}" "${_smesh_config_hpp_out}" @ONLY)

target_include_directories(smesh
    PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_BINARY_DIR}>
)

install(
    FILES "${_smesh_config_hpp_out}"
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

install(
    FILES ${_smesh_public_headers}
    DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}
)

set(SMESH_PACKAGE_NEEDS_BLAS OFF)
if(SMESH_ENABLE_BLAS AND NOT APPLE)
    set(SMESH_PACKAGE_NEEDS_BLAS ON)
endif()

configure_package_config_file(
    ${CMAKE_CURRENT_SOURCE_DIR}/cmake/smeshConfig.cmake.in
    ${CMAKE_CURRENT_BINARY_DIR}/smeshConfig.cmake
    INSTALL_DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/smesh
)

write_basic_package_version_file(
    ${CMAKE_CURRENT_BINARY_DIR}/smeshConfigVersion.cmake
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion
)


smesh_install_python_scripts(${CMAKE_CURRENT_SOURCE_DIR}/python)


install(
    FILES
        ${CMAKE_CURRENT_BINARY_DIR}/smeshConfig.cmake
        ${CMAKE_CURRENT_BINARY_DIR}/smeshConfigVersion.cmake
    DESTINATION ${CMAKE_INSTALL_LIBDIR}/cmake/smesh
)


if(SMESH_ENABLE_TESTING)
    enable_testing()
    message(STATUS "Building tests")
    set(_smesh_test_sources "")
    foreach(_test_scan_root IN ITEMS src tests)
        if(EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/${_test_scan_root}")
            file(GLOB_RECURSE _test_root_sources
                LIST_DIRECTORIES false
                CONFIGURE_DEPENDS
                "${CMAKE_CURRENT_SOURCE_DIR}/${_test_scan_root}/*.c"
                "${CMAKE_CURRENT_SOURCE_DIR}/${_test_scan_root}/*.cc"
                "${CMAKE_CURRENT_SOURCE_DIR}/${_test_scan_root}/*.cpp"
                "${CMAKE_CURRENT_SOURCE_DIR}/${_test_scan_root}/*.cxx"
            )
            list(FILTER _test_root_sources INCLUDE REGEX "/tests?/")
            list(APPEND _smesh_test_sources ${_test_root_sources})
        endif()
    endforeach()

    list(REMOVE_DUPLICATES _smesh_test_sources)

    if(NOT SMESH_ENABLE_MPI)
        # `src/distributed` is only compiled into the library when MPI is
        # enabled (see SMESH_LIBRARY_SCAN_DIRS), so its tests cannot build
        # either.
        list(FILTER _smesh_test_sources EXCLUDE REGEX "/src/distributed/")
    endif()

    # Tests that compare a distributed mesh with a serial one where they have several ranks: run as the *_mpi_test.
    set(_smesh_tests_on_ranks
        block_selective_read_test
        communicator_allgather_test
        geom_map_test
        hex8_cube_create_distributed_test
        multiblock_ss_packed_test
        owned_elements_owned_nodes_test
        packed_mesh_distributed_test
        parallel_create_mesh_test
        parallel_multiblock_read_test
        parallel_multiblock_topology_test
        parallel_sfc_test
        parallel_ss_sideset_test
        parallel_to_semistructured_test
        parallel_transforms_test
        random_distribution_roundtrip_test
        skin_sideset_serial_parallel_test
        smesh_2d_parity_test
        smesh_parametrization_test
    )

    foreach(_test_source IN LISTS _smesh_test_sources)
        get_filename_component(_test_target "${_test_source}" NAME_WE)

        add_executable("${_test_target}" "${_test_source}")
        target_link_libraries("${_test_target}" PRIVATE smesh ${SMESH_DEP_LIBRARIES} ${SMESH_SUBMODULES} ${SMESH_TEST_SUBMODULES})
        if(_test_target MATCHES "^thread_scratch")
            # They start std::threads.
            find_package(Threads REQUIRED)
            target_link_libraries("${_test_target}" PRIVATE Threads::Threads)
        endif()
        if(SMESH_ENABLE_MPI AND (_test_target MATCHES "_mpi_test$" OR _test_target IN_LIST _smesh_tests_on_ranks))
            # Run once per rank count (SMESH_MPI_TEST_NPROCS), e.g. smz_roundtrip_mpi_test_np3.
            foreach(_np IN LISTS SMESH_MPI_TEST_NPROCS)
                add_test(NAME "${_test_target}_np${_np}"
                    COMMAND ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${_np} ${MPIEXEC_PREFLAGS}
                            $<TARGET_FILE:${_test_target}> ${MPIEXEC_POSTFLAGS})
                set_tests_properties("${_test_target}_np${_np}" PROPERTIES LABELS "mpi" PROCESSORS ${_np})
                if(_test_target STREQUAL "exchange_pending_gather_mpi_test")
                    # A pending gather is completed at teardown, its peers' messages matching: a
                    # hang is a failure.
                    set_tests_properties("${_test_target}_np${_np}" PROPERTIES TIMEOUT 120)
                endif()
                if(_test_target STREQUAL "collective_symmetry_mpi_test")
                    # Ranks holding nothing, or something different, take the same collectives:
                    # a hang is a failure.
                    set_tests_properties("${_test_target}_np${_np}" PROPERTIES TIMEOUT 120)
                endif()
                if(_test_target STREQUAL "mpi_handles_freed_mpi_test")
                    # 77: the interposition saw none of smesh's MPI calls, so it can prove nothing.
                    set_tests_properties("${_test_target}_np${_np}" PROPERTIES SKIP_RETURN_CODE 77)
                endif()
            endforeach()
        elseif(_test_target STREQUAL "device_communicator_failure_probe")
            # Death tests: the device communicator's set-up failing on rank 1 (its allocation, NCCL's
            # set-up, the first reduction) by SMESH_DEVICE_COMMUNICATOR_FAIL must end the job with
            # that forced failure's message, never hang. Skipped (77) when two ranks of a node would
            # share a device. The launch runs under timeout, which ends the launcher and so its ranks
            # (execute_process's own timeout would end only its child); a run that lasts its limit
            # (SMESH_HANG, given only with timeout) fails, whatever its exit (124, or 137 when killed).
            if(SMESH_ENABLE_MPI AND SMESH_ENABLE_NCCL)
                find_program(SMESH_TIMEOUT_EXECUTABLE timeout)
                set(_timeout_prefix)
                set(_hang)
                if(SMESH_TIMEOUT_EXECUTABLE)
                    set(_timeout_prefix ${SMESH_TIMEOUT_EXECUTABLE} --kill-after=10 50)
                    set(_hang -DSMESH_HANG=50)
                endif()
                foreach(_np 2 4)
                    foreach(_stage alloc init connect)
                        set(_command ${CMAKE_COMMAND} -E env SMESH_DEVICE_COMMUNICATOR_FAIL=1:${_stage}
                                     ${_timeout_prefix}
                                     ${MPIEXEC_EXECUTABLE} ${MPIEXEC_NUMPROC_FLAG} ${_np} ${MPIEXEC_PREFLAGS}
                                     $<TARGET_FILE:${_test_target}> ${MPIEXEC_POSTFLAGS})
                        list(JOIN _command "|" _command)
                        add_test(NAME "${_test_target}_${_stage}_np${_np}"
                            COMMAND ${CMAKE_COMMAND} "-DSMESH_COMMAND=${_command}"
                                    "-DSMESH_EXPECT=forced \\(SMESH_DEVICE_COMMUNICATOR_FAIL\\)"
                                    "-DSMESH_SKIP=device_communicator_failure_probe: skipped"
                                    ${_hang} -DSMESH_TIMEOUT=70
                                    -P ${CMAKE_CURRENT_SOURCE_DIR}/cmake/smesh_expect_abort.cmake)
                        set_tests_properties("${_test_target}_${_stage}_np${_np}" PROPERTIES
                            LABELS "mpi" PROCESSORS ${_np} TIMEOUT 120 SKIP_RETURN_CODE 77
                            SKIP_REGULAR_EXPRESSION "device_communicator_failure_probe: skipped")
                    endforeach()
                endforeach()
            endif()
        else()
            add_test(NAME "${_test_target}" COMMAND "${_test_target}")
            if(_test_source MATCHES "/src/compression/")
                set_property(TEST "${_test_target}" APPEND PROPERTY LABELS "smz")
            endif()
        endif()
    endforeach()
endif()
