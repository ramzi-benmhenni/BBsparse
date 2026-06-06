cmake_minimum_required(VERSION 3.15)
project(BBsparse CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_compile_definitions(ARMA_DONT_USE_WRAPPER)

if(MINGW OR CMAKE_CXX_COMPILER_ID STREQUAL "GNU" OR CMAKE_CXX_COMPILER_ID MATCHES "Clang")
    add_compile_options("-mcmodel=large" "-pthread" "-femulated-tls")
    add_link_options("-mcmodel=large" "-pthread" "-femulated-tls")
endif()

# Find Armadillo
find_package(Armadillo REQUIRED)

# Include directories
include_directories(
    ${CMAKE_CURRENT_SOURCE_DIR}/include
    ${CMAKE_CURRENT_SOURCE_DIR}/src
    ${ARMADILLO_INCLUDE_DIRS}
    ${CMAKE_CURRENT_SOURCE_DIR}/L0_optimization/src
)

# Optional CPLEX support
option(USE_CPLEX "Build with IBM ILOG CPLEX support" OFF)
if(USE_CPLEX)
    add_compile_definitions(USE_CPLEX)
endif()

# Library target
set(LIB_SOURCES
    src/Util.cpp
    src/Homotopy.cpp
    src/ActiveSet.cpp
    src/CplexWrapper.cpp
    src/BBSparseSolver.cpp
    src/legacy/Util.cpp
    src/legacy/Homotopy.cpp
    src/legacy/ActiveSet.cpp
    src/legacy/CplexWrapper.cpp
    src/legacy/BBSparseSolver.cpp
)
add_library(bbsparse STATIC ${LIB_SOURCES})

# Executable target
add_executable(bbsparse_homotopy L0_optimization/src/L0_opt_branch_and_bound_homotopy.cpp)

if(WIN32)
    target_link_libraries(bbsparse_homotopy PRIVATE bbsparse "$ENV{CONDA_PREFIX}/Library/bin/liblapack.dll" "$ENV{CONDA_PREFIX}/Library/bin/libblas.dll")
else()
    target_link_libraries(bbsparse_homotopy PRIVATE bbsparse ${ARMADILLO_LIBRARIES})
endif()

# Python bindings
find_package(pybind11 REQUIRED)
pybind11_add_module(bbsparse_py src/bindings.cpp)
target_link_libraries(bbsparse_py PRIVATE bbsparse)
set_target_properties(bbsparse_py PROPERTIES OUTPUT_NAME "bbsparse")

if(WIN32)
    target_link_libraries(bbsparse_py PRIVATE "$ENV{CONDA_PREFIX}/Library/bin/liblapack.dll" "$ENV{CONDA_PREFIX}/Library/bin/libblas.dll")
endif()

