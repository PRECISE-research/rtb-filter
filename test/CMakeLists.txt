# One executable per subject, one CTest entry per case, no third-party framework: the conventions'
# test shape. A suite is added by dropping ONE fragment into test/cases/; nothing here is edited for
# it, which is what lets several people add suites at the same time without colliding.

# Creates the executable for one test subject and registers one CTest test per case.
#
#   filter_add_test_suite(testLegacyBehaviour SOURCES testLegacyBehaviour.cpp CASES cascadeSizes ...)
#
# The CTest name is "<suite>.<case>", where <suite> is the target name without the leading "test" and
# with a lower-case first letter, so the example above registers legacyBehaviour.cascadeSizes.
# CASES is mandatory: a suite that registers no case asserts nothing that ctest would notice.
function(filter_add_test_suite target)
    cmake_parse_arguments(arg "" "" "SOURCES;CASES" ${ARGN})
    if(arg_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "filter_add_test_suite(${target}): unexpected ${arg_UNPARSED_ARGUMENTS}")
    endif()
    if(NOT arg_SOURCES)
        message(FATAL_ERROR "filter_add_test_suite(${target}): SOURCES is required")
    endif()
    if(NOT arg_CASES)
        message(FATAL_ERROR "filter_add_test_suite(${target}): CASES is required")
    endif()

    add_executable(${target} ${arg_SOURCES})
    target_link_libraries(${target} PRIVATE rtb::Filter)
    # So that a test writes #include "support/Check.h" whichever directory its source sits in.
    target_include_directories(${target} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
    # The library itself is still C++11 and stays there until its own headers move; the tests are
    # C++20, which is what the library becomes.
    set_target_properties(${target} PROPERTIES
                          CXX_STANDARD 20
                          CXX_STANDARD_REQUIRED ON
                          CXX_EXTENSIONS OFF)
    # Warning flags belong on the targets this project compiles. Putting them on the INTERFACE
    # library would push them onto every consumer's build instead.
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4)
    else()
        target_compile_options(${target} PRIVATE -Wall)
    endif()

    string(REGEX REPLACE "^test" "" suite "${target}")
    string(SUBSTRING "${suite}" 0 1 suiteHead)
    string(SUBSTRING "${suite}" 1 -1 suiteTail)
    string(TOLOWER "${suiteHead}" suiteHead)
    foreach(case IN LISTS arg_CASES)
        add_test(NAME "${suiteHead}${suiteTail}.${case}" COMMAND ${target} ${case})
    endforeach()
endfunction()

# Compile-only coverage that every public header stands on its own. Not a suite: it registers no
# test, because it asserts nothing.
add_subdirectory(headerSelfContained)

# CONFIGURE_DEPENDS so that adding a fragment re-runs CMake by itself; sorted so that the order the
# suites are registered in does not depend on the filesystem.
file(GLOB filterTestCaseFragments CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/cases/*.cmake")
list(SORT filterTestCaseFragments)
foreach(fragment IN LISTS filterTestCaseFragments)
    include("${fragment}")
endforeach()
