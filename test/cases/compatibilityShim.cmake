filter_add_test_suite(testCompatibilityShim
    SOURCES testCompatibilityShim.cpp
    CASES   oldNamespaceStillResolves
            usingNamespaceStillCompiles
            oldFreeFunctionsStillResolve
            oldSpellingsGiveTheSameNumbers
            oldClassAliasStillResolves)

# The positive control that the shim actually warns. testCompatibilityShim.cpp proves the old
# spellings still compile and still give the same numbers, and it has to switch the diagnostic off
# to stay warning-clean, so on its own it would pass just as happily with the attribute deleted.
#
# EXCLUDE_FROM_ALL, so that the ordinary build stays warning-free: the one warning this project
# wants is produced on demand, by the test, and read by the test.
add_executable(shimWarningProbe EXCLUDE_FROM_ALL shimWarningProbe.cpp)
target_link_libraries(shimWarningProbe PRIVATE rtb::Filter)
set_target_properties(shimWarningProbe PROPERTIES
                      CXX_STANDARD 20
                      CXX_STANDARD_REQUIRED ON
                      CXX_EXTENSIONS OFF)
if(MSVC)
    target_compile_options(shimWarningProbe PRIVATE /W4)
else()
    target_compile_options(shimWarningProbe PRIVATE -Wall)
endif()

# Clang 19.1.5 accepts [[deprecated]] on a namespace and then never reports a use of it -- measured
# with clang-cl 19.1.5 at /W4 with -Wdeprecated-declarations, on both the qualified spelling and the
# using-directive, while the same command line warns about a deprecated function. There is nothing
# for the probe to find on that compiler, so it is registered only where the diagnostic exists. The
# shim itself is checked everywhere by testCompatibilityShim.
if(CMAKE_CXX_COMPILER_ID MATCHES "^(MSVC|GNU)$")
    add_test(NAME compatibilityShim.oldSpellingWarns
             COMMAND ${CMAKE_COMMAND}
                     -D "probeSource=${CMAKE_CURRENT_SOURCE_DIR}/shimWarningProbe.cpp"
                     -D "buildDir=${CMAKE_BINARY_DIR}"
                     -D "probeTarget=shimWarningProbe"
                     -D "configuration=$<CONFIG>"
                     -P "${CMAKE_CURRENT_SOURCE_DIR}/runShimWarningProbe.cmake")
    # C4996 is what MSVC calls it; GCC names the attribute in the message text.
    set_tests_properties(compatibilityShim.oldSpellingWarns PROPERTIES
                         PASS_REGULAR_EXPRESSION "C4996|deprecated")
else()
    message(STATUS "compatibilityShim.oldSpellingWarns is not registered: "
                   "${CMAKE_CXX_COMPILER_ID} does not diagnose a deprecated namespace")
endif()
