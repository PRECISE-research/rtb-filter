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

# Registers a CTest test that rebuilds one probe and insists the compiler named every deprecation
# the probe uses. C4996 is what MSVC calls it; GCC and Clang name the attribute in the message text.
#
# PHRASES is a '|'-separated list, and runShimWarningProbe.cmake fails unless EVERY entry appears in
# some diagnostic. It carries the whole assertion, and the verdict is the exit status.
# PASS_REGULAR_EXPRESSION cannot do this job and must not be set beside it, for two reasons measured
# here: a list there passes when ANY one entry matches, and a test that has one at all is judged on
# the match and not on the exit status, so the script's own failure was reported as a pass.
# "C4996|deprecated" therefore stayed green on a probe with an attribute deleted, twice over.
#
# The phrases are taken from the deprecation MESSAGES rather than from the names, because the three
# compilers spell the name differently -- MSVC prints 'rtb::filter::Polynomial<double>::solveFor' and
# GCC the whole signature -- while the message is ours and identical everywhere.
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

# The probe targets are called renamedMemberWarningProbe and oldEntryPointWarningProbe, and not
# something with "deprecated" in them, because the build tool prints the object path and the pass
# expression would match that instead of the diagnostic.
filter_add_warning_probe_test(compatibilityShim.deprecatedMembersWarn
                              renamedMemberWarningProbe
                              SOURCE renamedMemberWarningProbe.cpp
                              PHRASES "use evaluateAt|use getDenominatorCoefficient|use getNumeratorCoefficient")

filter_add_warning_probe_test(compatibilityShim.oldEntryPointsWarn
                              oldEntryPointWarningProbe
                              SOURCE oldEntryPointWarningProbe.cpp
                              PHRASES "now returns a true Nth-order Butterworth|use rtb::filter::butterworthLowPass(2, fc, fs)|took an already pre-warped|set the cutoff with setParameters and call filter(value, timeSeconds)|pass() assumes a 1 ms time step")
