# Rebuilds the shimWarningProbe target and prints what the compiler said. Run by the CTest test
# compatibilityShim.oldSpellingWarns, whose PASS_REGULAR_EXPRESSION is what turns "the compiler
# reported the deprecation" into a pass.
#
# The source is touched first because a compiler prints its warnings only when it compiles, and a
# target that is already up to date prints nothing: without the touch the test would pass the first
# time and report an empty log for ever after.
#
# On a build failure the output goes to a file instead of the console. Printing it would let an
# error message that happens to quote the word satisfy the pass expression, which would turn a
# broken probe into a green test.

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

if(NOT buildResult EQUAL 0)
    file(WRITE "${buildDir}/shimWarningProbe.log" "${buildOutput}${buildErrors}")
    message(FATAL_ERROR
            "shimWarningProbe did not build (exit ${buildResult}); compiler output is in "
            "${buildDir}/shimWarningProbe.log")
endif()

message("${buildOutput}${buildErrors}")
