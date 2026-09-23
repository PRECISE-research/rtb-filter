# With FILTER_INSTALL off there is nothing to measure, and ctest exits 0 when it finds no tests.
if(NOT FILTER_INSTALL)
    message(STATUS "Filter: FILTER_INSTALL is off, so the packaging tests are not registered; they "
                   "measure an installed package and the install rules are what write one")
    return()
endif()

# The one cmake/Install.cmake configures and installs, not a second copy made for the occasion.
set(filterVersionFile "${PROJECT_BINARY_DIR}/FilterConfigVersion.cmake")

# One version request, its expected verdict, and optionally EXACT, a RANGE_MAX endpoint and mode,
# or a VERSION_FILE other than the one this build installs.
function(filter_add_package_version_test case requested expected)
    set(versionFile "${filterVersionFile}")
    if("VERSION_FILE" IN_LIST ARGN)
        list(FIND ARGN "VERSION_FILE" versionFileIndex)
        math(EXPR versionFileValueIndex "${versionFileIndex} + 1")
        list(GET ARGN ${versionFileValueIndex} versionFile)
    endif()
    set(scriptArguments -D "versionFile=${versionFile}"
                        -D "requested=${requested}"
                        -D "expected=${expected}")
    if("EXACT" IN_LIST ARGN)
        list(APPEND scriptArguments -D "exact=TRUE")
    endif()
    if("RANGE_MAX" IN_LIST ARGN)
        list(FIND ARGN "RANGE_MAX" rangeMaxIndex)
        math(EXPR rangeMaxValueIndex "${rangeMaxIndex} + 1")
        math(EXPR rangeMaxModeIndex "${rangeMaxIndex} + 2")
        list(GET ARGN ${rangeMaxValueIndex} rangeMax)
        list(GET ARGN ${rangeMaxModeIndex} rangeMaxMode)
        list(APPEND scriptArguments -D "rangeMax=${rangeMax}" -D "rangeMaxMode=${rangeMaxMode}")
    endif()
    add_test(NAME "packageVersion.${case}"
             COMMAND ${CMAKE_COMMAND} ${scriptArguments}
                     -P "${CMAKE_CURRENT_SOURCE_DIR}/checkPackageVersion.cmake")
endfunction()

# 0.2 is here because a 0.x request is accepted as a class, and the versionless case because
# find_package never consults the verdict when nothing was asked for.
filter_add_package_version_test(acceptsNoVersionRequest "" accepted)
filter_add_package_version_test(acceptsTheSurveyedZeroPointOneRequest 0.1 accepted)
filter_add_package_version_test(acceptsAnyOtherZeroPointXRequest 0.2 accepted)
filter_add_package_version_test(acceptsItsOwnMajorRequest 1.0 accepted)
filter_add_package_version_test(acceptsItsOwnFullVersionRequest 1.0.0 accepted)
filter_add_package_version_test(rejectsANewerMinorRequest 1.1 rejected)
filter_add_package_version_test(rejectsTheNextMajorRequest 2.0 rejected)

# EXACT means what it says even for the 0.x rule.
filter_add_package_version_test(acceptsItsOwnVersionExactly 1.0.0 accepted EXACT)
filter_add_package_version_test(rejectsAnExactZeroPointOneRequest 0.1 rejected EXACT)

# "Same major, and not newer than installed" cannot be observed at 1.0.0: measured, with the major
# check deleted, all 21 packaging tests still passed. A function rather than block(), which is 3.25.
function(filter_configure_version_file_at version out)
    set(PROJECT_VERSION "${version}")
    configure_file("${PROJECT_SOURCE_DIR}/cmake/FilterConfigVersion.cmake.in" "${out}" @ONLY)
endfunction()
set(filterNextMajorVersionFile "${CMAKE_CURRENT_BINARY_DIR}/NextMajorConfigVersion.cmake")
filter_configure_version_file_at(2.0.0 "${filterNextMajorVersionFile}")

filter_add_package_version_test(atTheNextMajorAcceptsItsOwnMajor 2.0 accepted
                                VERSION_FILE "${filterNextMajorVersionFile}")
filter_add_package_version_test(atTheNextMajorAcceptsItsOwnVersionExactly 2.0.0 accepted
                                EXACT VERSION_FILE "${filterNextMajorVersionFile}")
filter_add_package_version_test(atTheNextMajorRejectsTheMajorBelowIt 1.5 rejected
                                VERSION_FILE "${filterNextMajorVersionFile}")

# acceptsARangeThatSpansMajors is the one answer this file gives that SameMajorVersion does not:
# measured, the generated file refuses 1.0...3.0 against a 1.0.0 package and this one accepts it.
filter_add_package_version_test(acceptsARangeThatContainsIt 1.0 accepted RANGE_MAX 2.0 EXCLUDE)
filter_add_package_version_test(acceptsARangeThatSpansMajors 1.0 accepted RANGE_MAX 3.0 INCLUDE)
filter_add_package_version_test(rejectsARangeThatEndsBelowIt 0.1 rejected RANGE_MAX 1.0 EXCLUDE)

# The three consumption modes are the only coverage of the INSTALLED package.

# --config is what a multi-config generator needs and what a single-config one refuses when empty.
get_property(filterIsMultiConfig GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
if(filterIsMultiConfig)
    set(filterInstallConfig $<CONFIG>)
    set(filterBuildConfigArguments --build-config $<CONFIG>)
    set(filterTestConfigArguments -C $<CONFIG>)
    set(filterConsumerBuildType)
elseif(CMAKE_BUILD_TYPE)
    set(filterInstallConfig ${CMAKE_BUILD_TYPE})
    set(filterBuildConfigArguments --build-config ${CMAKE_BUILD_TYPE})
    set(filterTestConfigArguments)
    set(filterConsumerBuildType -DCMAKE_BUILD_TYPE=${CMAKE_BUILD_TYPE})
else()
    set(filterInstallConfig "")
    set(filterBuildConfigArguments)
    set(filterTestConfigArguments)
    set(filterConsumerBuildType)
endif()

set(filterStagedPrefix "${CMAKE_BINARY_DIR}/stage")

# A fixture, so that ctest stages it first and once however the consumer tests are selected.
add_test(NAME packaging.install
         COMMAND ${CMAKE_COMMAND}
                 -D "buildDir=${CMAKE_BINARY_DIR}"
                 -D "prefix=${filterStagedPrefix}"
                 -D "config=${filterInstallConfig}"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/stageInstall.cmake")
set_tests_properties(packaging.install PROPERTIES
                     FIXTURES_SETUP FilterInstalled
                     RESOURCE_LOCK filterStagedPrefix)

# The compiler and the build tool are handed down explicitly: the child cmake starts from an empty
# cache, and on Windows both are reachable only through the environment this build was launched in.
# PREFIX is an install prefix other than the one this build stages.
function(filter_add_consumer_test name mode requested mathDefines)
    cmake_parse_arguments(PARSE_ARGV 4 arg "" "PREFIX" "")
    if(arg_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "filter_add_consumer_test(${name}): unexpected ${arg_UNPARSED_ARGUMENTS}")
    endif()
    if(NOT arg_PREFIX)
        set(arg_PREFIX "${filterStagedPrefix}")
    endif()

    set(consumerOptions -DCONSUME_MODE=${mode}
                        -DEXPECT_USE_MATH_DEFINES=${mathDefines}
                        -DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}
                        ${filterConsumerBuildType})
    if(mode STREQUAL "find_package")
        list(APPEND consumerOptions "-DFILTER_STAGED_PREFIX=${arg_PREFIX}"
                                    "-DFILTER_VERSION_REQUEST=${requested}")
    elseif(mode STREQUAL "add_subdirectory")
        list(APPEND consumerOptions "-DFILTER_SOURCE_DIR=${PROJECT_SOURCE_DIR}"
                                    "-DFILTER_DEFINE_USE_MATH_DEFINES=${mathDefines}")
    else()
        list(APPEND consumerOptions "-DFETCHCONTENT_SOURCE_DIR_FILTER=${PROJECT_SOURCE_DIR}"
                                    "-DFILTER_DEFINE_USE_MATH_DEFINES=${mathDefines}")
    endif()

    add_test(NAME ${name}
             COMMAND ${CMAKE_CTEST_COMMAND} --build-and-test
                     "${CMAKE_CURRENT_SOURCE_DIR}/consumer"
                     "${CMAKE_CURRENT_BINARY_DIR}/${name}"
                     --build-generator "${CMAKE_GENERATOR}"
                     --build-makeprogram "${CMAKE_MAKE_PROGRAM}"
                     ${filterBuildConfigArguments}
                     --build-options ${consumerOptions}
                     --test-command ${CMAKE_CTEST_COMMAND} ${filterTestConfigArguments}
                                    --output-on-failure --no-tests=error)
endfunction()

# The option's own value and not the literal ON: hard-coded, this failed the whole suite when a
# packager turned the documented option off.
filter_add_consumer_test(packaging.findPackage find_package 1.0 ${FILTER_DEFINE_USE_MATH_DEFINES})
set_tests_properties(packaging.findPackage PROPERTIES
                     FIXTURES_REQUIRED FilterInstalled
                     RESOURCE_LOCK filterStagedPrefix)

# Through the whole of find_package, not just the version file's variables.
filter_add_consumer_test(packaging.findPackageAsZeroPointOne find_package 0.1
                         ${FILTER_DEFINE_USE_MATH_DEFINES})
set_tests_properties(packaging.findPackageAsZeroPointOne PROPERTIES
                     FIXTURES_REQUIRED FilterInstalled
                     RESOURCE_LOCK filterStagedPrefix)

# No install, so no lock; FETCHCONTENT_SOURCE_DIR_FILTER keeps the fetch off the network.
filter_add_consumer_test(packaging.addSubdirectory add_subdirectory "" ON)
filter_add_consumer_test(packaging.fetchContent fetchcontent "" ON)

# The other half of the option: with it off, the definition must not reach the consumer.
filter_add_consumer_test(packaging.addSubdirectoryWithoutMathDefines add_subdirectory "" OFF)

# And once through an install, the only shape that goes through the export.
set(filterNoMathDefinesPrefix "${CMAKE_BINARY_DIR}/stageNoMathDefines")
add_test(NAME packaging.installWithoutMathDefines
         COMMAND ${CMAKE_COMMAND}
                 -D "sourceDir=${PROJECT_SOURCE_DIR}"
                 -D "buildDir=${CMAKE_CURRENT_BINARY_DIR}/noMathDefinesBuild"
                 -D "prefix=${filterNoMathDefinesPrefix}"
                 -D "generator=${CMAKE_GENERATOR}"
                 -D "makeProgram=${CMAKE_MAKE_PROGRAM}"
                 -D "compiler=${CMAKE_CXX_COMPILER}"
                 -D "buildType=${CMAKE_BUILD_TYPE}"
                 -D "config=${filterInstallConfig}"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/stageInstallWithoutMathDefines.cmake")
set_tests_properties(packaging.installWithoutMathDefines PROPERTIES
                     FIXTURES_SETUP FilterInstalledWithoutMathDefines
                     RESOURCE_LOCK filterNoMathDefinesPrefix)

filter_add_consumer_test(packaging.findPackageWithoutMathDefines find_package 1.0 OFF
                         PREFIX "${filterNoMathDefinesPrefix}")
set_tests_properties(packaging.findPackageWithoutMathDefines PROPERTIES
                     FIXTURES_REQUIRED FilterInstalledWithoutMathDefines
                     RESOURCE_LOCK filterNoMathDefinesPrefix)

# Configure-only, and judged on the exit status: matching CMake's diagnostic is a trap, because
# "requested version" appears in the could-not-find-the-package message as well.
function(filter_add_version_request_test case requested expectation)
    add_test(NAME "packaging.${case}"
             COMMAND ${CMAKE_COMMAND}
                     -S "${CMAKE_CURRENT_SOURCE_DIR}/consumer"
                     -B "${CMAKE_CURRENT_BINARY_DIR}/version-${case}"
                     -G "${CMAKE_GENERATOR}"
                     "-DCMAKE_MAKE_PROGRAM=${CMAKE_MAKE_PROGRAM}"
                     "-DCMAKE_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
                     ${filterConsumerBuildType}
                     -DCONSUME_MODE=find_package
                     "-DFILTER_STAGED_PREFIX=${filterStagedPrefix}"
                     "-DFILTER_VERSION_REQUEST=${requested}"
                     "-DFILTER_VERSION_REQUEST_EXPECTATION=${expectation}")
    set_tests_properties("packaging.${case}" PROPERTIES
                         FIXTURES_REQUIRED FilterInstalled
                         RESOURCE_LOCK filterStagedPrefix)
endfunction()

filter_add_version_request_test(findPackageAsZeroPointTwo 0.2 accepted)
filter_add_version_request_test(findPackageAsItsOwnVersion 1.0.0 accepted)
filter_add_version_request_test(findPackageRejectsANewerMinor 1.1 rejected)
filter_add_version_request_test(findPackageRejectsTheNextMajor 2.0 rejected)
