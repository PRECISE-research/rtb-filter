# Rebuilds one warning probe and prints the diagnostic lines the compiler emitted. Run by the
# compatibilityShim.*Warns tests, whose PASS_REGULAR_EXPRESSION is what turns "the compiler reported
# it" into a pass.
#
# The source is touched first because a compiler prints its warnings only when it compiles, and a
# target that is already up to date prints nothing: without the touch the test would pass the first
# time and report an empty log for ever after.
#
# Only the matching lines are printed, and never the whole log. The build tool prints the object
# path as it goes, so a probe whose file name contained the word the pass expression looks for made
# the test pass with every attribute deleted. Filtering here means the pass expression can only ever
# see lines the compiler wrote about the code. On a build failure the output goes to a file for the
# same reason.

foreach(required probeSource buildDir probeTarget)
    if(NOT DEFINED ${required})
        message(FATAL_ERROR "runShimWarningProbe.cmake: ${required} is required")
    endif()
endforeach()

file(TOUCH_NOCREATE "${probeSource}")

set(buildCommand ${CMAKE_COMMAND} --build "${buildDir}" --target "${probeTarget}")
if(DEFINED configuration AND NOT configuration STREQUAL "")
    list(APPEND buildCommand --config "${configuration}")
endif()

execute_process(COMMAND ${buildCommand}
                OUTPUT_VARIABLE buildOutput
                ERROR_VARIABLE buildErrors
                RESULT_VARIABLE buildResult)

set(combined "${buildOutput}${buildErrors}")

if(NOT buildResult EQUAL 0)
    file(WRITE "${buildDir}/${probeTarget}.log" "${combined}")
    message(FATAL_ERROR
            "${probeTarget} did not build (exit ${buildResult}); compiler output is in "
            "${buildDir}/${probeTarget}.log")
endif()

# A diagnostic line carries the message text, and MSVC's message here contains a semicolon, which
# CMake would otherwise read as a list separator and turn into a line break.
string(REPLACE ";" "@@semicolon@@" guarded "${combined}")
string(REGEX MATCHALL "[^\r\n]*warning[^\r\n]*" diagnostics "${guarded}")

if(NOT diagnostics)
    file(WRITE "${buildDir}/${probeTarget}.log" "${combined}")
    message(FATAL_ERROR
            "${probeTarget} built and the compiler reported nothing; output is in "
            "${buildDir}/${probeTarget}.log")
endif()

foreach(line IN LISTS diagnostics)
    string(REPLACE "@@semicolon@@" ";" line "${line}")
    string(STRIP "${line}" line)
    message("${line}")
endforeach()
