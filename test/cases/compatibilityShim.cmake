filter_add_test_suite(testCompatibilityShim
    SOURCES testCompatibilityShim.cpp
    CASES   oldNamespaceStillResolves
            usingNamespaceStillCompiles
            oldFreeFunctionsStillResolve
            oldSpellingsGiveTheSameNumbers
            oldClassAliasStillResolves
            deprecatedMembersStillForward
            oldButterMatchesLegacyCascadeGoldens)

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

# PHRASES is a '|'-separated list, and runShimWarningProbe.cmake fails unless EVERY entry appears in
# some diagnostic; the verdict is the exit status. PASS_REGULAR_EXPRESSION cannot do this job and
# must not be set beside it: measured, a list there passes when ANY entry matches, and a test that
# has one at all is judged on the match rather than on the exit status.
#
# The phrases come from the deprecation MESSAGES, which are ours and identical everywhere, and not
# from the names, which the three compilers spell differently.
function(filter_add_warning_probe_test name target)
    cmake_parse_arguments(PARSE_ARGV 2 arg "" "PHRASES;SOURCE" "")
    if(arg_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "filter_add_warning_probe_test(${name}): unexpected ${arg_UNPARSED_ARGUMENTS}")
    endif()
    add_test(NAME ${name}
             COMMAND ${CMAKE_COMMAND}
                     -D "probeSource=${CMAKE_CURRENT_SOURCE_DIR}/${arg_SOURCE}"
                     -D "buildDir=${CMAKE_BINARY_DIR}"
                     -D "probeTarget=${target}"
                     -D "configuration=$<CONFIG>"
                     -D "requiredPhrases=${arg_PHRASES}"
                     -P "${CMAKE_CURRENT_SOURCE_DIR}/runShimWarningProbe.cmake")
    # Each probe test runs the build tool in this build tree, and two of them at once contend for
    # its log: under "ctest -j8" one run in five failed with "opening build log: Permission denied".
    set_tests_properties(${name} PROPERTIES RESOURCE_LOCK filterProbeBuildTree)
endfunction()

filter_add_warning_probe(shimWarningProbe shimWarningProbe.cpp)
filter_add_warning_probe(renamedMemberWarningProbe renamedMemberWarningProbe.cpp)
filter_add_warning_probe(oldEntryPointWarningProbe oldEntryPointWarningProbe.cpp)

filter_add_warning_probe_test(compatibilityShim.oldSpellingWarns shimWarningProbe
                              SOURCE shimWarningProbe.cpp
                              PHRASES "rtb::Filter is now rtb::filter")

# The probe targets have no "deprecated" in their names: the build tool prints the object path.
filter_add_warning_probe_test(compatibilityShim.deprecatedMembersWarn
                              renamedMemberWarningProbe
                              SOURCE renamedMemberWarningProbe.cpp
                              PHRASES "use evaluateAt|use getDenominatorCoefficient|use getNumeratorCoefficient")

filter_add_warning_probe_test(compatibilityShim.oldEntryPointsWarn
                              oldEntryPointWarningProbe
                              SOURCE oldEntryPointWarningProbe.cpp
                              PHRASES "now returns a true Nth-order Butterworth|use rtb::filter::butterworthLowPass(2, fc, fs)|took an already pre-warped|set the cutoff with setParameters and call filter(value, timeSeconds)|pass() assumes a 1 ms time step")
