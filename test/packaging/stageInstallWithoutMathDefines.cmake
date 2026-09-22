# Stages a second install of this library, configured with FILTER_DEFINE_USE_MATH_DEFINES off.
#
#   cmake -D sourceDir=<the library's source tree> -D buildDir=<a build tree of its own>
#         -D prefix=<staged prefix> [-D generator=Ninja] [-D makeProgram=...] [-D compiler=...]
#         [-D buildType=Release] [-D config=Release]
#         -P stageInstallWithoutMathDefines.cmake
#
# _USE_MATH_DEFINES is a property of the exported target, and the option's OFF setting is only
# visible from outside after an install: this build's own staged prefix has the option on, because
# that is what 1.x defaults to and what every other consumer test measures. The in-tree
# add_subdirectory consumer covers the option itself but not the step that writes the property into
# FilterTargets.cmake, so a definition that escaped the guard on its way into the export would
# reach every find_package consumer with nothing to notice.
#
# Nothing is compiled here. The library is an INTERFACE target, so a configure and an install are
# the whole of it.

if(NOT DEFINED sourceDir OR NOT EXISTS "${sourceDir}/CMakeLists.txt")
    message(FATAL_ERROR "stageInstallWithoutMathDefines: sourceDir=\"${sourceDir}\" does not name "
                        "the library's source tree")
endif()
foreach(required IN ITEMS buildDir prefix)
    if(NOT DEFINED ${required} OR "${${required}}" STREQUAL "")
        message(FATAL_ERROR "stageInstallWithoutMathDefines: ${required}=<directory> is required")
    endif()
    if(NOT IS_ABSOLUTE "${${required}}")
        # Relative would be resolved against whatever directory ctest happened to run this from,
        # and one of these two is about to be deleted.
        message(FATAL_ERROR "stageInstallWithoutMathDefines: ${required}=\"${${required}}\" must be "
                            "an absolute path")
    endif()
endforeach()

set(configureCommand ${CMAKE_COMMAND} -S "${sourceDir}" -B "${buildDir}"
                     -D FILTER_DEFINE_USE_MATH_DEFINES=OFF
                     -D FILTER_INSTALL=ON
                     -D FILTER_BUILD_TESTING=OFF
                     -D FILTER_BUILD_EXAMPLES=OFF)
if(DEFINED generator AND NOT generator STREQUAL "")
    list(APPEND configureCommand -G "${generator}")
endif()
if(DEFINED makeProgram AND NOT makeProgram STREQUAL "")
    list(APPEND configureCommand -D "CMAKE_MAKE_PROGRAM=${makeProgram}")
endif()
if(DEFINED compiler AND NOT compiler STREQUAL "")
    # The child cmake starts from an empty cache and, on Windows, the compiler is reachable only
    # through the environment this build was launched in.
    list(APPEND configureCommand -D "CMAKE_CXX_COMPILER=${compiler}")
endif()
if(DEFINED buildType AND NOT buildType STREQUAL "")
    list(APPEND configureCommand -D "CMAKE_BUILD_TYPE=${buildType}")
endif()

set(installCommand ${CMAKE_COMMAND} --install "${buildDir}" --prefix "${prefix}")
if(DEFINED config AND NOT config STREQUAL "")
    list(APPEND installCommand --config "${config}")
endif()

# Emptied first, for the reason stageInstall.cmake gives: cmake --install only ever writes, so a
# file it stops installing stays behind from the run before.
file(REMOVE_RECURSE "${prefix}")
foreach(step IN ITEMS configure install)
    if(step STREQUAL "configure")
        set(command ${configureCommand})
    else()
        set(command ${installCommand})
    endif()
    message(STATUS "staging without _USE_MATH_DEFINES: ${command}")
    execute_process(COMMAND ${command} RESULT_VARIABLE stepResult)
    if(NOT stepResult EQUAL 0)
        message(FATAL_ERROR "stageInstallWithoutMathDefines: the ${step} failed with ${stepResult}")
    endif()
endforeach()
