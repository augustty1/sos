cmake_minimum_required(VERSION 3.18)
project(sos_polynomial CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

# Core library, everything that does not depend on an SDP solver.
# It needs only GMP.
set(CORE_SOURCES
    src/algebra/monomial.cpp
    src/algebra/mvpolynomial.cpp
    src/gram/monomial_basis.cpp
    src/gram/gram_index.cpp
    src/gram/gram_system.cpp
    src/sdp/sdp_problem.cpp
    src/sdp/sdp_solution.cpp
    src/io/display.cpp
)

add_library(sos_core STATIC ${CORE_SOURCES})
target_include_directories(sos_core PUBLIC include)
target_link_libraries(sos_core PUBLIC gmpxx gmp)

# SCIP, from its installed CMake package.
find_package(SCIP CONFIG REQUIRED)
if(TARGET libscip AND NOT TARGET SCIP::SCIP)
    add_library(SCIP::SCIP ALIAS libscip)
endif()

# SCIP-SDP has no CMake package, find its library and headers.
find_library(SCIPSDP_LIB NAMES scipsdp REQUIRED)
find_path(SCIPSDP_INCLUDE_DIR NAMES scip/scipsdpdefplugins.h REQUIRED)

# SCIPpp is not installed, its sources are compiled here. Give a local clone
# with -DSCIPPP_SOURCE_DIR=<path>, or leave it empty to download tag 1.4.0.
set(SCIPPP_SOURCE_DIR "" CACHE PATH "Local clone of SCIPpp (optional)")
if(NOT SCIPPP_SOURCE_DIR)
    include(FetchContent)
    FetchContent_Declare(scippp_src
        GIT_REPOSITORY https://github.com/scipopt/SCIPpp.git
        GIT_TAG        1.4.0
        GIT_SHALLOW    TRUE
        SOURCE_SUBDIR  do_not_build)    # download only, we compile the sources below
    FetchContent_MakeAvailable(scippp_src)
    set(SCIPPP_SOURCE_DIR ${scippp_src_SOURCE_DIR})
endif()
if(NOT EXISTS ${SCIPPP_SOURCE_DIR}/include/scippp/model.hpp)
    message(FATAL_ERROR "SCIPPP_SOURCE_DIR is not a SCIPpp clone: ${SCIPPP_SOURCE_DIR}")
endif()

set(scippp_version "local")
configure_file(${SCIPPP_SOURCE_DIR}/source/version.cpp.in
               ${CMAKE_CURRENT_BINARY_DIR}/scippp_version.cpp)
file(GLOB SCIPPP_SOURCES ${SCIPPP_SOURCE_DIR}/source/*.cpp)

add_library(ScipPP STATIC ${SCIPPP_SOURCES} ${CMAKE_CURRENT_BINARY_DIR}/scippp_version.cpp)
# SYSTEM, warnings inside SCIPpp's headers are not reported in our files.
target_include_directories(ScipPP SYSTEM PUBLIC ${SCIPPP_SOURCE_DIR}/include)
target_link_libraries(ScipPP PUBLIC SCIP::SCIP)
# third-party code: do not report its own warnings
target_compile_options(ScipPP PRIVATE -w)

# The solver. PRIVATE, SCIP, SCIP-SDP and SCIPpp are not passed on to
# whoever links sos_scip, only sos_core is.
add_library(sos_scip STATIC src/sdp/scip_solver.cpp)
target_include_directories(sos_scip SYSTEM PRIVATE ${SCIPSDP_INCLUDE_DIR})
target_link_libraries(sos_scip
    PUBLIC  sos_core
    PRIVATE ScipPP ${SCIPSDP_LIB} SCIP::SCIP)

add_executable(sos app/main.cpp)
target_link_libraries(sos PRIVATE sos_core sos_scip)
