
macro(SMESH_FETCHCONTENT_USE_LOCAL_OR_DOWNLOAD_if_AVAILABLE dep_name)
    string(TOUPPER "${dep_name}" _dep_name_uc)
    if(NOT DEFINED FETCHCONTENT_BASE_DIR)
        set(FETCHCONTENT_BASE_DIR "${CMAKE_BINARY_DIR}/_deps")
    endif()

    set(_SMESH_FETCHCONTENT_SOURCE_DIR "${FETCHCONTENT_BASE_DIR}/${dep_name}-src")
    if(EXISTS "${_SMESH_FETCHCONTENT_SOURCE_DIR}" AND NOT IS_DIRECTORY "${_SMESH_FETCHCONTENT_SOURCE_DIR}")
        message(FATAL_ERROR "Expected ${dep_name} source directory path but found a file: ${_SMESH_FETCHCONTENT_SOURCE_DIR}")
    endif()

    if(EXISTS "${_SMESH_FETCHCONTENT_SOURCE_DIR}")
        set("FETCHCONTENT_SOURCE_DIR_${_dep_name_uc}" "${_SMESH_FETCHCONTENT_SOURCE_DIR}")
        set("FETCHCONTENT_UPDATES_DISCONNECTED_${_dep_name_uc}" TRUE)
    endif()
endmacro()

function(SMESH_MPISORT_SOURCES_AVAILABLE out_var mpi_sort_dir)
    set(_smesh_mpi_sort_required_sources
        "${mpi_sort_dir}/include/mpi-sort.h"
        "${mpi_sort_dir}/lib/radix.cxx"
        "${mpi_sort_dir}/lib/sparse.c"
        "${mpi_sort_dir}/lib/dispatch.c"
        "${mpi_sort_dir}/lib/common.c"
        "${mpi_sort_dir}/lib/drange.c"
        "${mpi_sort_dir}/lib/xtract.c"
        "${mpi_sort_dir}/lib/lsort.cxx"
        "${mpi_sort_dir}/lib/a2av.c")

    set(_smesh_mpi_sort_available TRUE)
    foreach(_smesh_mpi_sort_source IN LISTS _smesh_mpi_sort_required_sources)
        if(NOT EXISTS "${_smesh_mpi_sort_source}")
            set(_smesh_mpi_sort_available FALSE)
            break()
        endif()
    endforeach()

    set("${out_var}" "${_smesh_mpi_sort_available}" PARENT_SCOPE)
endfunction()

function(SMESH_REQUIRE_MPISORT_SOURCES mpi_sort_dir)
    SMESH_MPISORT_SOURCES_AVAILABLE(_smesh_mpi_sort_available "${mpi_sort_dir}")
    if(NOT _smesh_mpi_sort_available)
        message(FATAL_ERROR
            "Incomplete mpi-sort checkout at ${mpi_sort_dir}. "
            "Run `git submodule update --init --recursive external/mpi-sort` "
            "before configuring with SMESH_ENABLE_MPI.")
    endif()
endfunction()

if(SMESH_ENABLE_RYAML)
    set(RYML_REPO_URL https://github.com/biojppm/rapidyaml CACHE STRING "")
    set(RYML_BRANCH_NAME v0.16.0 CACHE STRING "")
    include(FetchContent)
    SMESH_FETCHCONTENT_USE_LOCAL_OR_DOWNLOAD_if_AVAILABLE(ryml)
    FetchContent_Declare(ryml
        GIT_REPOSITORY ${RYML_REPO_URL}
        GIT_TAG ${RYML_BRANCH_NAME}
        GIT_SHALLOW FALSE  # ensure submodules are checked out
    )
    FetchContent_MakeAvailable(ryml)
    list(APPEND SMESH_SUBMODULES ryml::ryml)
endif()

# ##############################################################################
if(WIN32)
    set(GLOB_REPO_URL https://github.com/p-ranav/glob.git CACHE STRING "")
    set(GLOB_BRANCH_NAME master CACHE STRING "")
    include(FetchContent)
    FetchContent_Declare(Glob
        GIT_REPOSITORY ${GLOB_REPO_URL}
        GIT_TAG ${GLOB_BRANCH_NAME}
        GIT_SHALLOW FALSE  # ensure submodules are checked out
    )
    FetchContent_MakeAvailable(Glob)
    list(APPEND SMESH_SUBMODULES Glob)
endif()


# ##############################################################################

if(SMESH_ENABLE_BLAS)
    if(APPLE)
        # Add Accelerate framework for macOS BLAS/LAPACK
        find_library(ACCELERATE_FRAMEWORK Accelerate REQUIRED)
        list(APPEND SMESH_DEP_LIBRARIES ${ACCELERATE_FRAMEWORK})
    else()
        find_package(BLAS REQUIRED)
        list(APPEND SMESH_DEP_LIBRARIES BLAS::BLAS)
    endif()
endif()

# ##############################################################################

if(SMESH_ENABLE_LAPACK)
    find_package(LAPACK REQUIRED)
    list(APPEND SMESH_DEP_LIBRARIES  LAPACK::LAPACK)
endif()

# ##############################################################################

if(SMESH_ENABLE_AVX512_SORT)
	include_directories("${CMAKE_CURRENT_SOURCE_DIR}/external/x86-simd-sort/src") 
endif()

# ##############################################################################

# if(SMESH_ENABLE_CUDA)
#     enable_language(CUDA)
#     if(NOT DEFINED CMAKE_CUDA_STANDARD)
#         set(CMAKE_CUDA_STANDARD 17)
#         set(CMAKE_CUDA_STANDARD_REQUIRED ON)
#     endif()

#     if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
#         set(CMAKE_CUDA_ARCHITECTURES 90)
#     endif()
# endif()


if(SMESH_ENABLE_HIP AND NOT SMESH_ENABLE_CUDA)
    message(FATAL_ERROR "SMESH_ENABLE_HIP=ON selects the backend of the device path, "
                        "which SMESH_ENABLE_CUDA=ON turns on: set both.")
endif()

if(SMESH_ENABLE_HIP)
    # The platform must be known before the AMD architectures below are cached. Given, it is
    # CMAKE_HIP_PLATFORM (a parent project that enabled HIP has set it). Not given, enable_language
    # takes it from `hipconfig --platform` (CMake's CMakeDetermineHIPCompiler.cmake, spirv from
    # CMake 4.3), which ROCm's hipconfig answers from the HIP_PLATFORM environment variable when that
    # is set. If either says spirv (chipStar: HIP on SPIR-V, Intel GPUs) the configure stops here and
    # asks for the platform, as SFEM and SCCD do.
    set(_smesh_hip_platform_given "${CMAKE_HIP_PLATFORM}")
    if(NOT CMAKE_HIP_PLATFORM)
        set(_smesh_hipconfig_platform "")
        execute_process(COMMAND hipconfig --platform
            OUTPUT_VARIABLE _smesh_hipconfig_output OUTPUT_STRIP_TRAILING_WHITESPACE
            RESULT_VARIABLE _smesh_hipconfig_result
            ERROR_QUIET)
        if(_smesh_hipconfig_result EQUAL 0)
            set(_smesh_hipconfig_platform "${_smesh_hipconfig_output}")
        endif()
        if("$ENV{HIP_PLATFORM}" STREQUAL "spirv" OR _smesh_hipconfig_platform STREQUAL "spirv")
            message(FATAL_ERROR "The HIP platform is chipStar's SPIR-V (HIP_PLATFORM: '$ENV{HIP_PLATFORM}', "
                                "hipconfig --platform: '${_smesh_hipconfig_platform}'), but CMAKE_HIP_PLATFORM was "
                                "not given: configure with -DCMAKE_HIP_PLATFORM=spirv")
        endif()
    endif()

    if(CMAKE_HIP_PLATFORM STREQUAL "spirv")
        # chipStar: one portable SPIR-V binary, no architecture list. CMake knows the platform from 4.3.
        if(CMAKE_VERSION VERSION_LESS 4.3)
            message(FATAL_ERROR "CMAKE_HIP_PLATFORM=spirv (chipStar) needs CMake 4.3 or later; this is ${CMAKE_VERSION}")
        endif()
        if(CMAKE_HIP_ARCHITECTURES MATCHES "gfx")
            message(FATAL_ERROR "CMAKE_HIP_ARCHITECTURES (${CMAKE_HIP_ARCHITECTURES}) are AMD targets, left in the cache by "
                                "a configure for the AMD platform: configure a new build directory with -DCMAKE_HIP_PLATFORM=spirv")
        endif()
    elseif(NOT DEFINED CMAKE_HIP_ARCHITECTURES)
        # The .cu sources are compiled as HIP (see CMakeLists.txt). The architectures
        # must be set before enable_language.
        set(CMAKE_HIP_ARCHITECTURES "${SMESH_HIP_ARCHITECTURES}" CACHE STRING "HIP architectures")
    endif()

    enable_language(HIP)
    if(CMAKE_HIP_PLATFORM STREQUAL "spirv" AND NOT _smesh_hip_platform_given STREQUAL "spirv")
        # Detected as spirv by enable_language after the AMD architectures were cached. The check
        # above catches this first; this one stays for a CMake that detects the platform otherwise.
        message(FATAL_ERROR "The HIP compiler is chipStar's (CMAKE_HIP_PLATFORM detected as spirv), but the "
                            "platform was not given: configure a new build directory with -DCMAKE_HIP_PLATFORM=spirv")
    endif()
    if(CMAKE_HIP_PLATFORM STREQUAL "spirv")
        # CMake compiles HIP for chipStar with -nogpulib, which leaves chipStar's device library
        # (lib/hip-device-lib: __syncthreads, atomics, shuffles) out of the device code: the kernels
        # then fail to load ("Unresolved Symbol"). Without the flag clang links it, as hipcc does.
        # (As sfem does: a standalone build otherwise cannot run its device tests.)
        string(REPLACE " -nogpulib" "" CMAKE_HIP_COMPILE_OBJECT "${CMAKE_HIP_COMPILE_OBJECT}")
        message(STATUS "smesh: building the device path with HIP for SPIR-V (chipStar)")
    else()
        message(STATUS "smesh: building the device path with HIP for ${CMAKE_HIP_ARCHITECTURES}")
    endif()

    if(NOT DEFINED CMAKE_HIP_STANDARD)
      set(CMAKE_HIP_STANDARD 17)
      set(CMAKE_HIP_STANDARD_REQUIRED ON)
    endif()

    find_package(hip REQUIRED)

    # Executables made of C++ sources are linked by the C++ compiler, as SCCD's
    # are. By default the HIP objects in the static library would hand every
    # executable that links it to the HIP compiler, whose linker produces
    # position-independent executables from objects the host compiler built
    # without -fPIE, and the link fails.
    set(CMAKE_HIP_LINKER_PREFERENCE_PROPAGATES OFF)

    # hip::host carries the runtime and the platform define that host code
    # including smesh_gpu_runtime.h needs, so it is public.
    list(APPEND SMESH_DEP_LIBRARIES hip::host)
elseif(SMESH_ENABLE_CUDA)
    if(NOT DEFINED CMAKE_CUDA_HOST_COMPILER AND DEFINED CMAKE_CXX_COMPILER)
        set(CMAKE_CUDA_HOST_COMPILER "${CMAKE_CXX_COMPILER}" CACHE FILEPATH "CUDA host compiler")
    endif()

    if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
        set(CMAKE_CUDA_ARCHITECTURES 90 CACHE STRING "CUDA architectures")
    endif()

    enable_language(CUDA)

    if(NOT DEFINED CMAKE_CUDA_STANDARD)
      set(CMAKE_CUDA_STANDARD 17)
      set(CMAKE_CUDA_STANDARD_REQUIRED ON)
    endif()

    set(SMESH_DEP_INCLUDES "${SMESH_DEP_INCLUDES};${CMAKE_CUDA_TOOLKIT_INCLUDE_DIRECTORIES}")
    #set(SMESH_DEP_LIBRARIES "${SMESH_DEP_LIBRARIES};${CMAKE_CUDA_IMPLICIT_LINK_DIRECTORIES}")

    include(CheckLanguage)
    check_language(CUDA)

    find_package(CUDAToolkit REQUIRED)

    list(APPEND SMESH_DEP_LIBRARIES "CUDA::cudart")

    set(_SMESH_CUDA_MODULES "CUDA::cusparse;CUDA::cublas;CUDA::nvToolsExt")
    set(SMESH_ENABLE_CUBLAS TRUE)
    set(SMESH_ENABLE_CUSPARSE TRUE)

    set(SMESH_CUDA_MATH_LIBS_FOUND FALSE)

    foreach(CUDA_MODULE ${_SMESH_CUDA_MODULES})
        if(TARGET ${CUDA_MODULE})
            list(APPEND SMESH_DEP_LIBRARIES "${CUDA_MODULE}")
            set(SMESH_CUDA_MATH_LIBS_FOUND TRUE)
        else()
            message(WARNING "[Warning] CUDAToolkit does not have module ${CUDA_MODULE} in a standard location!")
            
        endif()
    endforeach()

    if(NOT SMESH_CUDA_MATH_LIBS_FOUND)
        message("Trying with: CRAY_CUDATOOLKIT_POST_LINK_OPTS=$ENV{CRAY_CUDATOOLKIT_POST_LINK_OPTS}")
        message("Trying with: CRAY_CUDATOOLKIT_INCLUDE_OPTS=$ENV{CRAY_CUDATOOLKIT_INCLUDE_OPTS}")
        list(APPEND SMESH_DEP_LIBRARIES "$ENV{CRAY_CUDATOOLKIT_POST_LINK_OPTS} -lcublas -lcusparse")
        include_directories($ENV{CRAY_CUDATOOLKIT_INCLUDE_OPTS})
    endif()

    #https://github.com/NVIDIA/thrust/blob/main/thrust/cmake/README.md
    find_package(Thrust CONFIG)
    if(Thrust_FOUND)
        thrust_create_target(Thrust)
        list(APPEND SMESH_DEP_LIBRARIES Thrust)
    else()
        message(WARNING "Thrust not found!")
    endif()

     if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
        set(CMAKE_CUDA_ARCHITECTURES 90)
    endif()
endif()

# ##############################################################################

if(SMESH_ENABLE_OPENMP)
    if(OPENMP_DIR)
        set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -Xpreprocessor -fopenmp")
        set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Xpreprocessor -fopenmp")
        list(APPEND SMESH_DEP_INCLUDES "${OPENMP_DIR}/include")
        list(APPEND SMESH_DEP_LIBRARIES "-L${OPENMP_DIR}/lib -lomp" )
    else()
        find_package(OpenMP REQUIRED)
        if(OpenMP_FOUND)
            message(STATUS "OpenMP: ${OpenMP_INCLUDES}")
            set(SMESH_DEP_LIBRARIES "${SMESH_DEP_LIBRARIES};OpenMP::OpenMP_C;OpenMP::OpenMP_CXX")
            set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} ${OpenMP_C_FLAGS}")
            set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} ${OpenMP_CXX_FLAGS}")
        endif()
    endif()
endif()

# ##############################################################################

if(SMESH_ENABLE_METIS)
  find_package(METIS REQUIRED)
  if(METIS_FOUND)
    list(APPEND SMESH_BUILD_INCLUDES ${METIS_INCLUDES})
    list(APPEND SMESH_DEP_LIBRARIES ${METIS_LIBRARIES})
    set(SMESH_ENABLE_METIS ON)
  else()
    message(FATAL_ERROR "[Warning] Metis not found")
  endif()
endif()

if(SMESH_ENABLE_MPI)
    find_package(MPI REQUIRED COMPONENTS C CXX)
    list(APPEND SMESH_PUBLIC_SUBMODULES MPI::MPI_CXX MPI::MPI_C)

    set(MATRIXIO_REPO_URL https://github.com/zulianp/matrix.io.git CACHE STRING "")
    set(MATRIXIO_BRANCH_NAME main CACHE STRING "")
    include(FetchContent)
    SMESH_FETCHCONTENT_USE_LOCAL_OR_DOWNLOAD_if_AVAILABLE(matrixio)
    
    FetchContent_Declare(matrixio
        GIT_REPOSITORY ${MATRIXIO_REPO_URL}
        GIT_TAG ${MATRIXIO_BRANCH_NAME}
        GIT_SHALLOW FALSE  # ensure submodules are checked out
    )
    
    # matrixio is consumed as a build-time dependency; enable its install/export
    # rules so smesh's own export set can be generated without errors.
    set(MATRIXIO_INSTALL ON CACHE BOOL "" FORCE)
    set(MATRIXIO_BUILD_EXTRAS OFF CACHE BOOL "" FORCE)
    set(MATRIXIO_BUILD_TOOLS OFF CACHE BOOL "" FORCE)

    FetchContent_MakeAvailable(matrixio)
    if(NOT TARGET matrixio::matrixio)
        if(TARGET matrixio)
            add_library(matrixio::matrixio ALIAS matrixio)
        else()
            message(FATAL_ERROR "matrixio was fetched, but neither matrixio::matrixio nor matrixio target exists")
        endif()
    endif()
    list(APPEND SMESH_SUBMODULES matrixio::matrixio)

    set(_smesh_mpi_sort_dir "${CMAKE_CURRENT_SOURCE_DIR}/external/mpi-sort")
    SMESH_REQUIRE_MPISORT_SOURCES("${_smesh_mpi_sort_dir}")
    if(NOT SMESH_ENABLE_MPISORT)
        foreach(_mpi_sort_obj IN ITEMS
            smesh_mpi_sort_radix_uint8
            smesh_mpi_sort_radix_uint16
            smesh_mpi_sort_sparse_uint16
            smesh_mpi_sort_sparse_uint32
            smesh_mpi_sort_sparse_uint64)
            add_library("${_mpi_sort_obj}" OBJECT)
            target_include_directories("${_mpi_sort_obj}" PRIVATE
                "${_smesh_mpi_sort_dir}/include"
                "${_smesh_mpi_sort_dir}/lib")
            target_compile_options("${_mpi_sort_obj}" PRIVATE
                -w) # Vendored third-party code: silence warnings
            target_link_libraries("${_mpi_sort_obj}" PRIVATE MPI::MPI_C MPI::MPI_CXX)
            set_target_properties("${_mpi_sort_obj}" PROPERTIES POSITION_INDEPENDENT_CODE ON)
        endforeach()

        target_sources(smesh_mpi_sort_radix_uint8 PRIVATE "${_smesh_mpi_sort_dir}/lib/radix.cxx")
        target_compile_definitions(smesh_mpi_sort_radix_uint8 PRIVATE _TUNED_ KEY_T=uint8_t _BITCOUNT_=8)

        target_sources(smesh_mpi_sort_radix_uint16 PRIVATE "${_smesh_mpi_sort_dir}/lib/radix.cxx")
        target_compile_definitions(smesh_mpi_sort_radix_uint16 PRIVATE _TUNED_ KEY_T=uint16_t _BITCOUNT_=16)

        target_sources(smesh_mpi_sort_sparse_uint16 PRIVATE "${_smesh_mpi_sort_dir}/lib/sparse.c")
        target_compile_definitions(smesh_mpi_sort_sparse_uint16 PRIVATE _KEYBITS_=16)

        target_sources(smesh_mpi_sort_sparse_uint32 PRIVATE "${_smesh_mpi_sort_dir}/lib/sparse.c")
        target_compile_definitions(smesh_mpi_sort_sparse_uint32 PRIVATE _KEYBITS_=32)

        target_sources(smesh_mpi_sort_sparse_uint64 PRIVATE "${_smesh_mpi_sort_dir}/lib/sparse.c")
        target_compile_definitions(smesh_mpi_sort_sparse_uint64 PRIVATE _KEYBITS_=64)

        add_library(smesh_mpi_sort STATIC
            "${_smesh_mpi_sort_dir}/lib/dispatch.c"
            "${_smesh_mpi_sort_dir}/lib/common.c"
            "${_smesh_mpi_sort_dir}/lib/drange.c"
            "${_smesh_mpi_sort_dir}/lib/xtract.c"
            "${_smesh_mpi_sort_dir}/lib/lsort.cxx"
            "${_smesh_mpi_sort_dir}/lib/a2av.c"
            $<TARGET_OBJECTS:smesh_mpi_sort_radix_uint8>
            $<TARGET_OBJECTS:smesh_mpi_sort_radix_uint16>
            $<TARGET_OBJECTS:smesh_mpi_sort_sparse_uint16>
            $<TARGET_OBJECTS:smesh_mpi_sort_sparse_uint32>
            $<TARGET_OBJECTS:smesh_mpi_sort_sparse_uint64>)
        target_include_directories(smesh_mpi_sort PUBLIC
            $<BUILD_INTERFACE:${_smesh_mpi_sort_dir}/include>
            $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
        target_include_directories(smesh_mpi_sort PRIVATE "${_smesh_mpi_sort_dir}/lib")
        target_compile_options(smesh_mpi_sort PRIVATE
            -w) # Vendored third-party code: silence warnings
        target_link_libraries(smesh_mpi_sort PUBLIC MPI::MPI_C MPI::MPI_CXX)
        set_target_properties(smesh_mpi_sort PROPERTIES POSITION_INDEPENDENT_CODE ON)
        list(APPEND SMESH_SUBMODULES smesh_mpi_sort)
    endif()
endif()

# ##############################################################################
# NCCL, optional: communication of device buffers within a node (DeviceCommunicator), queued on
# the stream instead of passing through the host, for runs that enable it
# (Communicator::enable_device). Found with SMESH_ENABLE_MPI and SMESH_ENABLE_CUDA.
# SMESH_ENABLE_NCCL=OFF leaves it out; ON uses it when found, and is turned off otherwise.

if(SMESH_ENABLE_NCCL AND SMESH_ENABLE_HIP)
    message(STATUS "smesh: NCCL is not used in a HIP build: device communication within a node unavailable")
    set(SMESH_ENABLE_NCCL OFF)
elseif(SMESH_ENABLE_NCCL AND SMESH_ENABLE_MPI AND SMESH_ENABLE_CUDA)
    find_path(SMESH_NCCL_INCLUDE_DIR nccl.h
        HINTS ENV NCCL_HOME ENV NCCL_ROOT ${CUDAToolkit_INCLUDE_DIRS}
        PATH_SUFFIXES include)
    find_library(SMESH_NCCL_LIBRARY nccl
        HINTS ENV NCCL_HOME ENV NCCL_ROOT ${CUDAToolkit_LIBRARY_DIR}
        PATH_SUFFIXES lib lib64)
    if(SMESH_NCCL_INCLUDE_DIR AND SMESH_NCCL_LIBRARY)
        set(SMESH_ENABLE_NCCL ON)
        message(STATUS "NCCL: ${SMESH_NCCL_LIBRARY}")
        list(APPEND SMESH_DEP_INCLUDES "${SMESH_NCCL_INCLUDE_DIR}")
        list(APPEND SMESH_DEP_LIBRARIES "${SMESH_NCCL_LIBRARY}")
    else()
        message(STATUS "NCCL not found (set NCCL_HOME): device communication within a node unavailable")
        set(SMESH_ENABLE_NCCL OFF)
    endif()
else()
    set(SMESH_ENABLE_NCCL OFF)
endif()

# zstd and lz4, optional: byte stages of the compressed array files (src/compression). ON uses
# the library when found and turns the option off otherwise. Headers are only included by
# src/compression/smesh_byte_codec.cpp; consumers just link the library.
foreach(_smesh_bytelib IN ITEMS ZSTD LZ4)
    if(SMESH_ENABLE_${_smesh_bytelib})
        string(TOLOWER ${_smesh_bytelib} _smesh_bytelib_lc)
        find_path(SMESH_${_smesh_bytelib}_INCLUDE_DIR ${_smesh_bytelib_lc}.h
            HINTS ENV ${_smesh_bytelib}_ROOT ENV ${_smesh_bytelib}_HOME
            PATHS /opt/homebrew /usr/local
            PATH_SUFFIXES include)
        find_library(SMESH_${_smesh_bytelib}_LIBRARY ${_smesh_bytelib_lc}
            HINTS ENV ${_smesh_bytelib}_ROOT ENV ${_smesh_bytelib}_HOME
            PATHS /opt/homebrew /usr/local
            PATH_SUFFIXES lib lib64)
        if(SMESH_${_smesh_bytelib}_INCLUDE_DIR AND SMESH_${_smesh_bytelib}_LIBRARY)
            message(STATUS "${_smesh_bytelib}: ${SMESH_${_smesh_bytelib}_LIBRARY}")
            list(APPEND SMESH_DEP_INCLUDES "${SMESH_${_smesh_bytelib}_INCLUDE_DIR}")
            list(APPEND SMESH_DEP_LIBRARIES "${SMESH_${_smesh_bytelib}_LIBRARY}")
        else()
            message(STATUS "${_smesh_bytelib} not found (set ${_smesh_bytelib}_ROOT): compressed files cannot use it")
            set(SMESH_ENABLE_${_smesh_bytelib} OFF)
        endif()
    endif()
endforeach()


# ##############################################################################

find_package(Doxygen QUIET)

if(DOXYGEN_FOUND)
    # Generate docs into repo-root api/html (not build/api/html).
    set(SMESH_DOXYGEN_OUTPUT_DIRECTORY "${PROJECT_SOURCE_DIR}/api")

    # Keep inputs tight: sources + top-level docs (space-separated list).
    set(SMESH_DOXYGEN_INPUT
        "${PROJECT_SOURCE_DIR}/src ${PROJECT_SOURCE_DIR}/README.md ${PROJECT_SOURCE_DIR}/tetstream_codec.py"
    )

    # Graphviz is optional; enable dot graphs when available.
    find_program(_smesh_dot_exe dot)
    if(_smesh_dot_exe)
        set(SMESH_DOXYGEN_HAVE_DOT YES)
    else()
        set(SMESH_DOXYGEN_HAVE_DOT NO)
    endif()

    set(_smesh_doxyfile_in  "${PROJECT_SOURCE_DIR}/cmake/Doxyfile.in")
    set(_smesh_doxyfile_out "${CMAKE_BINARY_DIR}/Doxyfile.txt")
    configure_file("${_smesh_doxyfile_in}" "${_smesh_doxyfile_out}" @ONLY)

    add_custom_target(docs
        COMMAND "${DOXYGEN_EXECUTABLE}" "${_smesh_doxyfile_out}"
        WORKING_DIRECTORY "${CMAKE_BINARY_DIR}"
        DEPENDS "${_smesh_doxyfile_out}"
        BYPRODUCTS
            "${SMESH_DOXYGEN_OUTPUT_DIRECTORY}/html/index.html"
        COMMENT "Generating API docs (Doxygen) -> ${SMESH_DOXYGEN_OUTPUT_DIRECTORY}/html"
        VERBATIM
    )

    if(SMESH_ENABLE_INSTALL_DOCS)
        # Pick a reasonable doc install destination even when CMAKE_INSTALL_DOCDIR is empty.
        if("${CMAKE_INSTALL_DOCDIR}" STREQUAL "")
            set(_smesh_install_docdir "${CMAKE_INSTALL_DATAROOTDIR}/doc/${PROJECT_NAME}")
        else()
            set(_smesh_install_docdir "${CMAKE_INSTALL_DOCDIR}")
        endif()

        # Ensure docs exist (and are current) when installing.
        install(CODE
            "execute_process(COMMAND \"${CMAKE_COMMAND}\" --build \"${CMAKE_BINARY_DIR}\" --target docs RESULT_VARIABLE _smesh_docs_res)\n"
            "if(NOT _smesh_docs_res EQUAL 0)\n"
            "  message(FATAL_ERROR \"Failed to build Doxygen docs via target 'docs'.\")\n"
            "endif()\n"
            COMPONENT docs
        )

        # Installs to: <prefix>/${CMAKE_INSTALL_DOCDIR}/api/html/...
        install(
            DIRECTORY "${SMESH_DOXYGEN_OUTPUT_DIRECTORY}/html"
            DESTINATION "${_smesh_install_docdir}/api"
            COMPONENT docs
        )
    endif()
endif()

if(SMESH_ENABLE_INSTALL_DOCS AND NOT DOXYGEN_FOUND)
    message(FATAL_ERROR "SMESH_ENABLE_INSTALL_DOCS requires Doxygen, but it was not found.")
endif()


if(SMESH_ENABLE_MPISORT)
if(NOT SMESH_ENABLE_MPI)
    message(FATAL_ERROR "SMESH_ENABLE_MPISORT requires SMESH_ENABLE_MPI")
endif()

set(_SMESH_MPISORT_DIR "${CMAKE_CURRENT_SOURCE_DIR}/external/mpi-sort")
if(EXISTS "${_SMESH_MPISORT_DIR}/include/mpi-sort.h")
    SMESH_REQUIRE_MPISORT_SOURCES("${_SMESH_MPISORT_DIR}")
    foreach(_mpi_sort_obj IN ITEMS
        smesh_mpi_sort_radix_uint8
        smesh_mpi_sort_radix_uint16
        smesh_mpi_sort_sparse_uint16
        smesh_mpi_sort_sparse_uint32
        smesh_mpi_sort_sparse_uint64)
        add_library("${_mpi_sort_obj}" OBJECT)
        target_include_directories("${_mpi_sort_obj}" PRIVATE
            "${_SMESH_MPISORT_DIR}/include"
            "${_SMESH_MPISORT_DIR}/lib")
        target_compile_options("${_mpi_sort_obj}" PRIVATE
            -w) # Vendored third-party code: silence warnings
        target_link_libraries("${_mpi_sort_obj}" PRIVATE MPI::MPI_C MPI::MPI_CXX)
        set_target_properties("${_mpi_sort_obj}" PROPERTIES POSITION_INDEPENDENT_CODE ON)
    endforeach()

    target_sources(smesh_mpi_sort_radix_uint8 PRIVATE "${_SMESH_MPISORT_DIR}/lib/radix.cxx")
    target_compile_definitions(smesh_mpi_sort_radix_uint8 PRIVATE _TUNED_ KEY_T=uint8_t _BITCOUNT_=8)

    target_sources(smesh_mpi_sort_radix_uint16 PRIVATE "${_SMESH_MPISORT_DIR}/lib/radix.cxx")
    target_compile_definitions(smesh_mpi_sort_radix_uint16 PRIVATE _TUNED_ KEY_T=uint16_t _BITCOUNT_=16)

    target_sources(smesh_mpi_sort_sparse_uint16 PRIVATE "${_SMESH_MPISORT_DIR}/lib/sparse.c")
    target_compile_definitions(smesh_mpi_sort_sparse_uint16 PRIVATE _KEYBITS_=16)

    target_sources(smesh_mpi_sort_sparse_uint32 PRIVATE "${_SMESH_MPISORT_DIR}/lib/sparse.c")
    target_compile_definitions(smesh_mpi_sort_sparse_uint32 PRIVATE _KEYBITS_=32)

    target_sources(smesh_mpi_sort_sparse_uint64 PRIVATE "${_SMESH_MPISORT_DIR}/lib/sparse.c")
    target_compile_definitions(smesh_mpi_sort_sparse_uint64 PRIVATE _KEYBITS_=64)

    add_library(smesh_mpi_sort STATIC
        "${_SMESH_MPISORT_DIR}/lib/dispatch.c"
        "${_SMESH_MPISORT_DIR}/lib/common.c"
        "${_SMESH_MPISORT_DIR}/lib/drange.c"
        "${_SMESH_MPISORT_DIR}/lib/xtract.c"
        "${_SMESH_MPISORT_DIR}/lib/lsort.cxx"
        "${_SMESH_MPISORT_DIR}/lib/a2av.c"
        $<TARGET_OBJECTS:smesh_mpi_sort_radix_uint8>
        $<TARGET_OBJECTS:smesh_mpi_sort_radix_uint16>
        $<TARGET_OBJECTS:smesh_mpi_sort_sparse_uint16>
        $<TARGET_OBJECTS:smesh_mpi_sort_sparse_uint32>
        $<TARGET_OBJECTS:smesh_mpi_sort_sparse_uint64>)
    target_include_directories(smesh_mpi_sort PUBLIC
        $<BUILD_INTERFACE:${_SMESH_MPISORT_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
    target_include_directories(smesh_mpi_sort PRIVATE "${_SMESH_MPISORT_DIR}/lib")
    target_compile_options(smesh_mpi_sort PRIVATE
        -w) # Vendored third-party code: silence warnings
    target_link_libraries(smesh_mpi_sort PUBLIC MPI::MPI_C MPI::MPI_CXX)
    set_target_properties(smesh_mpi_sort PROPERTIES POSITION_INDEPENDENT_CODE ON)
else()
    add_library(smesh_mpi_sort INTERFACE)
    if(IS_DIRECTORY "${_SMESH_MPISORT_DIR}")
        target_include_directories(smesh_mpi_sort INTERFACE
            $<BUILD_INTERFACE:${_SMESH_MPISORT_DIR}/include>
            $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
    endif()
    target_link_libraries(smesh_mpi_sort INTERFACE MPI::MPI_C MPI::MPI_CXX)
endif()

list(APPEND SMESH_SUBMODULES smesh_mpi_sort)

endif()

# ##############################################################################

# Optional. An in-tree or previously imported target wins; otherwise the
# standard config search (ssdf_DIR / CMAKE_PREFIX_PATH) is required.
set(SMESH_SSDF_TARGET "")
if(SMESH_ENABLE_SSDF)
    if(NOT TARGET ssdf::ssdf AND NOT TARGET ssdf)
        find_package(ssdf CONFIG REQUIRED)
    endif()

    if(TARGET ssdf::ssdf)
        set(SMESH_SSDF_TARGET ssdf::ssdf)
    elseif(TARGET ssdf)
        set(SMESH_SSDF_TARGET ssdf)
    else()
        message(FATAL_ERROR "SMESH_ENABLE_SSDF is ON, but no ssdf target is available")
    endif()
endif()
