cmake_minimum_required(VERSION 3.21)
project(cfl-idr-with-la LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(CFL_IDR_BUILD_EXECUTABLE "Build main executable" ${PROJECT_IS_TOP_LEVEL})
option(CFL_IDR_BUILD_TESTS "Build tests" ${PROJECT_IS_TOP_LEVEL})

if(PROJECT_IS_TOP_LEVEL)
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
endif()

# Dependencies: use targets from another project or pull them in yourself
if(TARGET GraphBLAS)
    set(GRAPHBLAS_TARGET GraphBLAS)
else()
    find_package(GraphBLAS QUIET)
    if(TARGET SuiteSparse::GraphBLAS)
        set(GRAPHBLAS_TARGET SuiteSparse::GraphBLAS)
    elseif(TARGET GraphBLAS)
        set(GRAPHBLAS_TARGET GraphBLAS)
    else()
        find_library(GRAPHBLAS_LIB graphblas REQUIRED)
        find_path(GRAPHBLAS_INC GraphBLAS.h PATH_SUFFIXES suitesparse REQUIRED)
        add_library(GraphBLAS UNKNOWN IMPORTED)
        set_target_properties(GraphBLAS PROPERTIES
            IMPORTED_LOCATION "${GRAPHBLAS_LIB}"
            INTERFACE_INCLUDE_DIRECTORIES "${GRAPHBLAS_INC}"
        )
        set(GRAPHBLAS_TARGET GraphBLAS)
    endif()
endif()

if(NOT TARGET LAGraph)
    set(LAGRAPH_DIR "" CACHE PATH "Path to LAGraph source directory")
    if(NOT LAGRAPH_DIR)
        message(FATAL_ERROR "Please set LAGRAPH_DIR: cmake -DLAGRAPH_DIR=/path/to/lagraph ..")
    endif()

    set(LAGRAPH_BUILD_TESTS OFF CACHE BOOL "" FORCE)
    set(LAGRAPH_BUILD_BENCHMARKS OFF CACHE BOOL "" FORCE)
    set(LAGRAPH_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)

    add_subdirectory(${LAGRAPH_DIR} lagraph_build)
endif()

add_subdirectory(src)

if(CFL_IDR_BUILD_EXECUTABLE)
    add_executable(cfl-idr-with-la src/main.c)
    target_link_libraries(cfl-idr-with-la PRIVATE cfl_lib)
endif()

if(CFL_IDR_BUILD_TESTS)
    include(CTest)
    add_subdirectory(tests)
endif()

# Installation and export
if(NOT PROJECT_IS_TOP_LEVEL)
    install(TARGETS cfl_lib
        EXPORT cfl-idr-with-laTargets
        LIBRARY DESTINATION lib
        ARCHIVE DESTINATION lib
        RUNTIME DESTINATION bin
    )
    install(FILES include/cfl_idr.h DESTINATION include/cfl-idr-with-la)

    install(EXPORT cfl-idr-with-laTargets
        FILE cfl-idr-with-laTargets.cmake
        NAMESPACE cfl-idr-with-la::
        DESTINATION lib/cmake/cfl-idr-with-la
    )

    export(TARGETS cfl_lib
        NAMESPACE cfl-idr-with-la::
        FILE ${CMAKE_CURRENT_BINARY_DIR}/cfl-idr-with-laTargets.cmake
    )
endif()
