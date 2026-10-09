# Rebuilds one warning probe and prints the diagnostic lines the compiler emitted.
#
# The source is touched first, because a target that is already up to date prints nothing.
#
# Only the matching lines are printed: the build tool prints the object path as it goes.
#
# requiredPhrases is a '|'-separated list, and EVERY entry has to appear in some diagnostic line.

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

# MSVC's message here contains a semicolon, which CMake would read as a list separator.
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

# Plain text and not a regular expression, and no phrase may contain a semicolon.
if(DEFINED requiredPhrases AND NOT requiredPhrases STREQUAL "")
    string(REPLACE "|" ";" filterRequiredPhraseList "${requiredPhrases}")
    foreach(phrase IN LISTS filterRequiredPhraseList)
        set(filterPhraseFound FALSE)
        foreach(line IN LISTS diagnostics)
            string(REPLACE "@@semicolon@@" ";" line "${line}")
            string(FIND "${line}" "${phrase}" filterPhrasePosition)
            if(NOT filterPhrasePosition EQUAL -1)
                set(filterPhraseFound TRUE)
                break()
            endif()
        endforeach()
        if(NOT filterPhraseFound)
            file(WRITE "${buildDir}/${probeTarget}.log" "${combined}")
            message(FATAL_ERROR
                    "${probeTarget} built and warned, but no diagnostic contains \"${phrase}\", so "
                    "that deprecation is not reaching a caller; output is in "
                    "${buildDir}/${probeTarget}.log")
        endif()
    endforeach()
endif()
