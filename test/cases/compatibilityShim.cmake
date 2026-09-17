filter_add_test_suite(testCompatibilityShim
    SOURCES testCompatibilityShim.cpp
    CASES   oldNamespaceStillResolves
            usingNamespaceStillCompiles
            oldFreeFunctionsStillResolve
            oldSpellingsGiveTheSameNumbers
            oldClassAliasStillResolves
            deprecatedMembersStillForward
            oldButterMatchesLegacyCascadeGoldens)

# The positive controls that the shim actually warns. testCompatibilityShim.cpp proves the old
# spellings still compile and still give the same numbers, and it has to switch the diagnostic off
# to stay warning-clean, so on its own it would pass just as happily with every attribute deleted.
#
# EXCLUDE_FROM_ALL, so that the ordinary build stays warning-free: the warnings this project wants
# are produced on demand, by a test, and read by that test.
function(filter_add_warning_probe target source)
    add_executable(${target} EXCLUDE_FROM_ALL ${source})
    target_link_libraries(${target} PRIVATE rtb::Filter)
    set_target_properties(${target} PROPERTIES
                          CXX_STANDARD 20
                          CXX_STANDARD_REQUIRED ON
                          CXX_EXTENSIONS OFF)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4)
    else()
        target_compile_options(${target} PRIVATE -Wall)
    endif()
endfunction()

# Registers a CTest test that rebuilds one probe and insists the compiler said something. C4996 is
# what MSVC calls it; GCC and Clang name the attribute in the message text.
function(filter_add_warning_probe_test name target)
    add_test(NAME ${name}
             COMMAND ${CMAKE_COMMAND}
                     -D "probeSource=${CMAKE_CURRENT_SOURCE_DIR}/${ARGN}"
                     -D "buildDir=${CMAKE_BINARY_DIR}"
                     -D "probeTarget=${target}"
                     -D "configuration=$<CONFIG>"
                     -P "${CMAKE_CURRENT_SOURCE_DIR}/runShimWarningProbe.cmake")
    # Each probe test runs the build tool in this build tree, and two of them at once contend for
    # its log: under "ctest -j8" one run in five failed with "opening build log: Permission denied".
    set_tests_properties(${name} PROPERTIES
                         PASS_REGULAR_EXPRESSION "C4996|deprecated"
                         RESOURCE_LOCK filterProbeBuildTree)
endfunction()

filter_add_warning_probe(shimWarningProbe shimWarningProbe.cpp)
filter_add_warning_probe(renamedMemberWarningProbe renamedMemberWarningProbe.cpp)

filter_add_warning_probe_test(compatibilityShim.oldSpellingWarns shimWarningProbe shimWarningProbe.cpp)

# The probe target is called renamedMemberWarningProbe and not something with "deprecated" in it,
# because the build tool prints the object path and the pass expression would match that instead of
# the diagnostic.
filter_add_warning_probe_test(compatibilityShim.deprecatedMembersWarn
                              renamedMemberWarningProbe renamedMemberWarningProbe.cpp)
