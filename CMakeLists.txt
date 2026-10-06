cmake_minimum_required(VERSION 3.21)

file(STRINGS "${CMAKE_CURRENT_LIST_DIR}/lib/rtb/Filter/Version.h" filterVersionLines
     REGEX "^#define RTB_FILTER_VERSION_(MAJOR|MINOR|PATCH) ")
set(filterVersionComponents)
foreach(filterVersionComponent IN ITEMS MAJOR MINOR PATCH)
    set(filterVersionValue "")
    foreach(filterVersionLine IN LISTS filterVersionLines)
        if(filterVersionLine MATCHES "^#define RTB_FILTER_VERSION_${filterVersionComponent} +([0-9]+)")
            set(filterVersionValue "${CMAKE_MATCH_1}")
        endif()
    endforeach()
    if(filterVersionValue STREQUAL "")
        message(FATAL_ERROR "Filter: lib/rtb/Filter/Version.h defines no "
                            "RTB_FILTER_VERSION_${filterVersionComponent}")
    endif()
    list(APPEND filterVersionComponents "${filterVersionValue}")
endforeach()
list(JOIN filterVersionComponents "." filterVersionFromHeader)

project(Filter
        VERSION      ${filterVersionFromHeader}
        DESCRIPTION  "Header-only filters for real-time biomechanics"
        HOMEPAGE_URL "https://github.com/RealTimeBiomechanics/Filter"
        LANGUAGES    CXX)

include(GNUInstallDirs)

# Off when this project is embedded: a host build wants the headers and nothing else.
option(FILTER_BUILD_TESTING "Build the tests" ${PROJECT_IS_TOP_LEVEL})
option(FILTER_BUILD_EXAMPLES "Build the examples" ${PROJECT_IS_TOP_LEVEL})
option(FILTER_INSTALL "Generate install rules" ${PROJECT_IS_TOP_LEVEL})

# Separate from FILTER_BUILD_TESTING: these stage an install and build other projects against it.
option(FILTER_BUILD_PACKAGING_TESTS "Build the consumer packaging tests" ${FILTER_BUILD_TESTING})

# Off even at top level: the benchmarks take minutes and nothing depends on them.
option(FILTER_BUILD_BENCHMARKS "Build the benchmarks" OFF)

# Off by default and for every consumer: the library never links libtorch. On builds the test suite and
# the example that run the filters on torch::Tensor, against find_package(Torch).
option(FILTER_BUILD_TORCH_TESTS "Build the torch::Tensor tests and example (needs libtorch)" OFF)
if(FILTER_BUILD_TORCH_TESTS)
    if(NOT FILTER_BUILD_TESTING)
        message(FATAL_ERROR "Filter: FILTER_BUILD_TORCH_TESTS needs FILTER_BUILD_TESTING")
    endif()
    find_package(Torch REQUIRED)
endif()

# On because a consumer translation unit may be reading M_PI out of the <cmath> we pull in for it;
# the headers themselves stopped needing it at 1.0.
option(FILTER_DEFINE_USE_MATH_DEFINES "Keep defining _USE_MATH_DEFINES for consumers" ON)

if(PROJECT_IS_TOP_LEVEL)
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
endif()

include("${CMAKE_CURRENT_LIST_DIR}/cmake/CheckHeaderList.cmake")

add_subdirectory(lib)

if(FILTER_BUILD_TESTING)
    enable_testing()
    add_subdirectory(test)
endif()

if(FILTER_BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()

if(FILTER_BUILD_BENCHMARKS)
    add_subdirectory(benchmark)
endif()

if(FILTER_INSTALL)
    include("${CMAKE_CURRENT_LIST_DIR}/cmake/Install.cmake")
endif()

if(PROJECT_IS_TOP_LEVEL AND FILTER_INSTALL AND NOT TARGET uninstall)
    configure_file("${CMAKE_CURRENT_SOURCE_DIR}/cmake/cmake_uninstall.cmake.in"
                   "${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake"
                   @ONLY)
    add_custom_target(uninstall
                      COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake)
endif()
