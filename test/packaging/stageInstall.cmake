#   cmake -D buildDir=<build tree> -D prefix=<staged prefix> [-D config=Release]
#         -P stageInstall.cmake
#
# The prefix is emptied first, which is why this is a script and not a bare "cmake --install":
# measured, with All.h dropped from the installed list, a prefix left over from an earlier run still
# passed all ten packaging tests.

if(NOT DEFINED buildDir OR NOT EXISTS "${buildDir}")
    message(FATAL_ERROR "stageInstall: buildDir=\"${buildDir}\" does not name the build tree")
endif()
if(NOT DEFINED prefix OR prefix STREQUAL "")
    message(FATAL_ERROR "stageInstall: prefix=<directory to stage into> is required")
endif()
if(NOT IS_ABSOLUTE "${prefix}")
    # A relative prefix would be removed relative to wherever ctest happened to run this from.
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
