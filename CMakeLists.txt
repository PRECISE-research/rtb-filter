cmake_minimum_required(VERSION 3.21)

# The version is written down in lib/rtb/Filter/Version.h and read back here, rather than set here
# and configured into a header. That is the direction that survives vendoring: the headers are what
# gets copied into a consumer's tree -- one surveyed consumer carries a copy with no CMake at all --
# so a version that lived only in this file would be missing from exactly the copies that most need
# to say what they are. version.projectVersionMatchesTheHeader fails if the two ever disagree.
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
    # A silently empty component would make project() see 1..0 and carry on, so say which one.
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

# Off when this project is pulled in through add_subdirectory or FetchContent, so that embedding
# a header-only library does not build its tests or examples, or add install rules to the host
# project.
option(FILTER_BUILD_TESTING "Build the tests" ${PROJECT_IS_TOP_LEVEL})
option(FILTER_BUILD_EXAMPLES "Build the examples" ${PROJECT_IS_TOP_LEVEL})
option(FILTER_INSTALL "Generate install rules" ${PROJECT_IS_TOP_LEVEL})

# Separate from FILTER_BUILD_TESTING because these tests stage an install and configure and build
# other projects against it, which costs more than the rest of the suite put together and needs a
# working compiler for a second project rather than only for this one.
option(FILTER_BUILD_PACKAGING_TESTS "Build the consumer packaging tests" ${FILTER_BUILD_TESTING})

# Off even at top level, unlike the options above: the benchmarks vendor the pre-1.0 implementation to
# measure against, they take minutes to run, and nothing depends on them.
option(FILTER_BUILD_BENCHMARKS "Build the benchmarks" OFF)

# The headers take their constants from <numbers> and no longer need _USE_MATH_DEFINES. It stays
# on because a consumer translation unit may be reading M_PI out of the <cmath> we pull in for it,
# and losing that is a compile error in code that never asked us for anything. The option is how a
# consumer stops inheriting it; 1.x defaults it on.
option(FILTER_DEFINE_USE_MATH_DEFINES "Keep defining _USE_MATH_DEFINES for consumers" ON)

if(PROJECT_IS_TOP_LEVEL)
    # The compile database clang-tidy and clangd read.
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
endif()

# Defines filter_check_header_list, which lib/CMakeLists.txt calls on its own header lists. Included
# by path rather than through CMAKE_MODULE_PATH, so that nothing depends on a search order.
include("${CMAKE_CURRENT_LIST_DIR}/cmake/CheckHeaderList.cmake")

add_subdirectory(lib)

if(FILTER_BUILD_TESTING)
    # Here and not inside test/, because CTest only picks up tests registered from the directory
    # enable_testing() was called in or below it.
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

# Target names are global: a host project that already has an uninstall target would fail to
# configure if this one were created unconditionally.
if(PROJECT_IS_TOP_LEVEL AND FILTER_INSTALL AND NOT TARGET uninstall)
    configure_file("${CMAKE_CURRENT_SOURCE_DIR}/cmake/cmake_uninstall.cmake.in"
                   "${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake"
                   @ONLY)
    add_custom_target(uninstall
                      COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake)
endif()
