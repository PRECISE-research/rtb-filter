cmake_minimum_required(VERSION 3.21)
project(FilterConsumer LANGUAGES CXX)

# A stand-in for a downstream project, configured three ways from one source. The C++ standard is
# deliberately NOT set here: main.cpp compiles only if cxx_std_20 arrived through the target.

set(CONSUME_MODE "find_package" CACHE STRING "find_package, add_subdirectory or fetchcontent")
set_property(CACHE CONSUME_MODE PROPERTY STRINGS find_package add_subdirectory fetchcontent)
set(FILTER_STAGED_PREFIX "" CACHE PATH "Install prefix to find the package in (find_package mode)")
set(FILTER_SOURCE_DIR "" CACHE PATH "The library's source tree (add_subdirectory and fetchcontent)")
set(FILTER_VERSION_REQUEST "" CACHE STRING "The version argument to pass to find_package")
set(FILTER_VERSION_REQUEST_EXPECTATION "accepted" CACHE STRING
    "Whether the package is expected to accept FILTER_VERSION_REQUEST: accepted or rejected")
set_property(CACHE FILTER_VERSION_REQUEST_EXPECTATION PROPERTY STRINGS accepted rejected)
option(EXPECT_USE_MATH_DEFINES "Assert that the target defines _USE_MATH_DEFINES" ON)

if(CONSUME_MODE STREQUAL "find_package")
    if(NOT FILTER_STAGED_PREFIX)
        message(FATAL_ERROR "find_package mode needs -DFILTER_STAGED_PREFIX=<install prefix>")
    endif()
    if(NOT FILTER_VERSION_REQUEST_EXPECTATION MATCHES "^(accepted|rejected)$")
        message(FATAL_ERROR "FILTER_VERSION_REQUEST_EXPECTATION="
                            "\"${FILTER_VERSION_REQUEST_EXPECTATION}\" is not accepted or rejected")
    endif()

    # <Package>_DIR in the environment is a search hint find_package uses anyway: measured, a
    # request the staged package REJECTED was then satisfied by a pre-1.0 install elsewhere.
    unset(ENV{Filter_DIR})

    # Asked without a version, which find_package answers from the config file alone, so that "the
    # prefix holds nothing" is separated from "the version was refused".
    find_package(Filter CONFIG QUIET PATHS "${FILTER_STAGED_PREFIX}" NO_DEFAULT_PATH)
    if(NOT Filter_FOUND)
        message(FATAL_ERROR "no Filter package under \"${FILTER_STAGED_PREFIX}\" at all, so no "
                            "version request made here would mean anything")
    endif()
    set(filterStagedVersion "${Filter_VERSION}")
    message(STATUS "the staged prefix holds Filter ${filterStagedVersion}")

    # The search is half of what these tests measure, and a cached Filter_DIR skips it.
    unset(Filter_DIR CACHE)

    if(FILTER_VERSION_REQUEST_EXPECTATION STREQUAL "rejected")
        # The verdict is the exit status rather than a message for the test to match, so that
        # anything else going wrong here fails the test instead of satisfying it.
        find_package(Filter ${FILTER_VERSION_REQUEST} CONFIG QUIET
                     PATHS "${FILTER_STAGED_PREFIX}" NO_DEFAULT_PATH)
        if(Filter_FOUND)
            message(FATAL_ERROR "the package at \"${FILTER_STAGED_PREFIX}\" accepted "
                                "find_package(Filter ${FILTER_VERSION_REQUEST}), which it is "
                                "supposed to refuse")
        endif()
        message(STATUS "Filter ${filterStagedVersion} refused the request for "
                       "${FILTER_VERSION_REQUEST}")
        return()
    endif()

    find_package(Filter ${FILTER_VERSION_REQUEST} CONFIG REQUIRED
                 PATHS "${FILTER_STAGED_PREFIX}" NO_DEFAULT_PATH)
elseif(CONSUME_MODE STREQUAL "add_subdirectory")
    if(NOT IS_DIRECTORY "${FILTER_SOURCE_DIR}")
        message(FATAL_ERROR "add_subdirectory mode needs -DFILTER_SOURCE_DIR=<the library's source tree>")
    endif()
    add_subdirectory("${FILTER_SOURCE_DIR}" filter)
    set(filterEmbeddedSourceDir "${FILTER_SOURCE_DIR}")
elseif(CONSUME_MODE STREQUAL "fetchcontent")
    include(FetchContent)
    # Asserted rather than assumed: a test that quietly reached the network would fail offline.
    if(NOT FETCHCONTENT_SOURCE_DIR_FILTER)
        message(FATAL_ERROR "fetchcontent mode needs -DFETCHCONTENT_SOURCE_DIR_FILTER=<source tree>; "
                            "this test never goes to the network")
    endif()
    FetchContent_Declare(Filter
                         GIT_REPOSITORY "https://github.com/RealTimeBiomechanics/Filter.git"
                         GIT_TAG        master)
    FetchContent_MakeAvailable(Filter)
    set(filterEmbeddedSourceDir "${filter_SOURCE_DIR}")
else()
    message(FATAL_ERROR "CONSUME_MODE=\"${CONSUME_MODE}\" is not find_package, add_subdirectory or fetchcontent")
endif()

# project() sets <name>_VERSION in its own scope and no other, so it is empty here once embedded.
if(filterEmbeddedSourceDir)
    get_directory_property(Filter_VERSION DIRECTORY "${filterEmbeddedSourceDir}" DEFINITION Filter_VERSION)
endif()
if(NOT Filter_VERSION)
    message(FATAL_ERROR "consuming by ${CONSUME_MODE} left Filter_VERSION unset")
endif()

if(EXPECT_USE_MATH_DEFINES)
    set(consumerExpectsUseMathDefines 1)
else()
    set(consumerExpectsUseMathDefines 0)
endif()

add_executable(consumer main.cpp)

# rtb::Filter is the only spelling an installed package exports.
target_link_libraries(consumer PRIVATE rtb::Filter)
target_compile_definitions(consumer PRIVATE
                           CONSUMER_MODE="${CONSUME_MODE}"
                           CONSUMER_PACKAGE_VERSION="${Filter_VERSION}"
                           CONSUMER_EXPECTS_USE_MATH_DEFINES=${consumerExpectsUseMathDefines})

# No warning flags: main.cpp uses every deprecated spelling on purpose, so it warns on purpose.

enable_testing()
add_test(NAME consumer COMMAND consumer)
