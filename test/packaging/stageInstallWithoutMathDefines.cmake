#   cmake -D sourceDir=<the library's source tree> -D buildDir=<a build tree of its own>
#         -D prefix=<staged prefix> [-D generator=Ninja] [-D makeProgram=...] [-D compiler=...]
#         [-D buildType=Release] [-D config=Release]
#         -P stageInstallWithoutMathDefines.cmake
#
# The option's OFF setting is only visible from outside after an install, and this build's own
# staged prefix has it on. Nothing is compiled here.

if(NOT DEFINED sourceDir OR NOT EXISTS "${sourceDir}/CMakeLists.txt")
    message(FATAL_ERROR "stageInstallWithoutMathDefines: sourceDir=\"${sourceDir}\" does not name "
                        "the library's source tree")
endif()
foreach(required IN ITEMS buildDir prefix)
    if(NOT DEFINED ${required} OR "${${required}}" STREQUAL "")
        message(FATAL_ERROR "stageInstallWithoutMathDefines: ${required}=<directory> is required")
    endif()
    if(NOT IS_ABSOLUTE "${${required}}")
        # Relative would resolve against wherever ctest ran this, and one of the two is deleted.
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
    # The child cmake starts from an empty cache and cannot rediscover the compiler on Windows.
    list(APPEND configureCommand -D "CMAKE_CXX_COMPILER=${compiler}")
endif()
if(DEFINED buildType AND NOT buildType STREQUAL "")
    list(APPEND configureCommand -D "CMAKE_BUILD_TYPE=${buildType}")
endif()

set(installCommand ${CMAKE_COMMAND} --install "${buildDir}" --prefix "${prefix}")
if(DEFINED config AND NOT config STREQUAL "")
    list(APPEND installCommand --config "${config}")
endif()

# Emptied first, for the reason stageInstall.cmake gives.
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
