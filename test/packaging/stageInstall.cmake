# Stages the install the consumer tests are measured against.
#
#   cmake -D buildDir=<build tree> -D prefix=<staged prefix> [-D config=Release]
#         -P stageInstall.cmake
#
# The prefix is emptied first, and that is the whole reason this is a script rather than a bare
# "cmake --install" in add_test. cmake --install only ever writes and overwrites: a file it stops
# installing stays behind from the previous run. Measured, with rtb/Filter/All.h removed from the
# installed file list: against a prefix staged by an earlier run, every one of the ten packaging
# tests still passed, because the consumer was compiling a header this build had not installed. With
# the prefix emptied first, the same mutation fails the four tests that read the install.

if(NOT DEFINED buildDir OR NOT EXISTS "${buildDir}")
    message(FATAL_ERROR "stageInstall: buildDir=\"${buildDir}\" does not name the build tree")
endif()
if(NOT DEFINED prefix OR prefix STREQUAL "")
    message(FATAL_ERROR "stageInstall: prefix=<directory to stage into> is required")
endif()
if(NOT IS_ABSOLUTE "${prefix}")
    # A relative prefix would be removed relative to whatever directory ctest happened to run this
    # from, which is not a mistake worth making recoverable.
    message(FATAL_ERROR "stageInstall: prefix=\"${prefix}\" must be an absolute path")
endif()

set(installCommand ${CMAKE_COMMAND} --install "${buildDir}" --prefix "${prefix}")
if(DEFINED config AND NOT config STREQUAL "")
    list(APPEND installCommand --config "${config}")
endif()

file(REMOVE_RECURSE "${prefix}")
message(STATUS "staging: ${installCommand}")
execute_process(COMMAND ${installCommand} RESULT_VARIABLE installResult)
if(NOT installResult EQUAL 0)
    message(FATAL_ERROR "stageInstall: the install failed with ${installResult}")
endif()
