# What the installed package does, rather than what the library computes: which version requests
# find_package accepts.
#
# These read files that only the install rules produce, so with FILTER_INSTALL off there is nothing
# for them to measure. Turning install rules off is an ordinary thing for a packager or a CI job to
# do and nothing else here depends on them, so it is not a reason to refuse the configure: the tests
# step aside. Loudly, because ctest exits 0 when it finds no tests and a log full of green says the
# same thing whether these ran or were never registered.
if(NOT FILTER_INSTALL)
    message(STATUS "Filter: FILTER_INSTALL is off, so the packaging tests are not registered; they "
                   "measure an installed package and the install rules are what write one")
    return()
endif()

# The one cmake/Install.cmake configures and installs, so that these test the file consumers get
# and not a second copy of it made for the occasion.
set(filterVersionFile "${PROJECT_BINARY_DIR}/FilterConfigVersion.cmake")

# One version request, its expected verdict, and optionally EXACT, a RANGE_MAX endpoint, or a
# VERSION_FILE other than the one this build installs.
#
#   filter_add_package_version_test(acceptsAZeroPointOneRequest 0.1 accepted)
#   filter_add_package_version_test(rejectsAnExactZeroPointOneRequest 0.1 rejected EXACT)
#   filter_add_package_version_test(rejectsARangeEndingAtIt 0.1 rejected RANGE_MAX 1.0 EXCLUDE)
#   filter_add_package_version_test(rejectsTheMajorBelowIt 1.5 rejected VERSION_FILE "${other}")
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

# The five requests the downstream survey found, plus the two a 1.x package must refuse. 0.1 is the
# one three biospine packages have written down; nobody was found asking for 0.2, but a 0.x request
# is accepted as a class rather than as a special case for one number, and a test that says so is
# what stops the rule being narrowed to 0.1 by someone who reads only the comment.
#
# The versionless case is the file's own answer and not find_package's: measured against a staged
# install, a version file hard-coded to PACKAGE_VERSION_COMPATIBLE FALSE still satisfies
# find_package(Filter CONFIG REQUIRED), because CMake does not consult the verdict when nothing was
# asked for. It is asserted anyway, because the file is what a later edit changes and a hand-written
# one can just as easily fail loudly on a request it did not expect.
filter_add_package_version_test(acceptsNoVersionRequest "" accepted)
filter_add_package_version_test(acceptsTheSurveyedZeroPointOneRequest 0.1 accepted)
filter_add_package_version_test(acceptsAnyOtherZeroPointXRequest 0.2 accepted)
filter_add_package_version_test(acceptsItsOwnMajorRequest 1.0 accepted)
filter_add_package_version_test(acceptsItsOwnFullVersionRequest 1.0.0 accepted)
filter_add_package_version_test(rejectsANewerMinorRequest 1.1 rejected)
filter_add_package_version_test(rejectsTheNextMajorRequest 2.0 rejected)

# EXACT means what it says even for the 0.x rule: 1.0.0 is compatible with a 0.1 request, and it is
# not equal to it.
filter_add_package_version_test(acceptsItsOwnVersionExactly 1.0.0 accepted EXACT)
filter_add_package_version_test(rejectsAnExactZeroPointOneRequest 0.1 rejected EXACT)

# The rules at a version this package does not have yet.
#
# "Same major, and not newer than installed" cannot be observed at 1.0.0: every request whose major
# is not 1 is either 0.x, which the compatibility rule accepts outright, or numerically newer than
# 1.0.0, which the "not newer" clause refuses on its own. Measured -- with the major check deleted
# from the file, all 21 packaging and packageVersion tests still passed. The first release where the
# check decides anything is 2.0, which is also the release that deletes the 0.x rule, so a suite that
# waits for it would be silent about both changes at once. A copy of the same template configured at
# 2.0.0 asks the questions now.
#
# A function rather than block(), which needs CMake 3.25 while the floor here is 3.21: this is how
# PROJECT_VERSION is overridden for the configure_file and nowhere else.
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

# Ranges. The lower endpoint arrives as an ordinary request, so these are here for the upper one.
#
# acceptsARangeThatSpansMajors is the one answer this file gives that
# write_basic_package_version_file(SameMajorVersion) does not: measured, with only the version file
# swapped, the generated one refuses 1.0...3.0 against a 1.0.0 package because the upper endpoint
# carries another major, and this one accepts it because 1.0.0 is inside the range. Pinned so that
# the divergence stays a decision on the record rather than an accident of how the file was written.
filter_add_package_version_test(acceptsARangeThatContainsIt 1.0 accepted RANGE_MAX 2.0 EXCLUDE)
filter_add_package_version_test(acceptsARangeThatSpansMajors 1.0 accepted RANGE_MAX 3.0 INCLUDE)
filter_add_package_version_test(rejectsARangeThatEndsBelowIt 0.1 rejected RANGE_MAX 1.0 EXCLUDE)

# ---------------------------------------------------------------------------------------------
# The three consumption modes, each building consumer/ as a project of its own.
#
# This is the only coverage of the INSTALLED package. Everything else in the suite compiles against
# the source directory with the whole of lib/ on the include path, which hides a header that was
# never listed for installation, a .tpp that did not travel with its header, and any property of the
# target -- the C++ standard, the include directory, _USE_MATH_DEFINES -- that did not survive
# export. Those are visible only from outside, and only after an install.

# --config is what a multi-config generator needs and what a single-config one refuses when the
# value is empty: "--config ''" would swallow the next argument. Spelled out for all three cases
# rather than guarded at the point of use.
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

# The install the three consumers are measured against, staged inside the build tree so that nothing
# outside it is written and no elevated prefix is needed. A fixture rather than a plain test, so
# that ctest runs it first and once however the consumer tests are selected -- "ctest -R findPackage"
# stages the install too. stageInstall.cmake empties the prefix first, and says why.
add_test(NAME packaging.install
         COMMAND ${CMAKE_COMMAND}
                 -D "buildDir=${CMAKE_BINARY_DIR}"
                 -D "prefix=${filterStagedPrefix}"
                 -D "config=${filterInstallConfig}"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/stageInstall.cmake")
set_tests_properties(packaging.install PROPERTIES
                     FIXTURES_SETUP FilterInstalled
                     RESOURCE_LOCK filterStagedPrefix)

# The consumer project is configured, built and run by ctest itself. The compiler and the build tool
# are handed down explicitly: the child cmake starts from an empty cache, and on Windows both are
# reachable only through the environment this build was launched in, which a fresh configure has no
# way to rediscover.
#
#   requested   the version argument the consumer passes to find_package, "" for none
#   mathDefines what FILTER_DEFINE_USE_MATH_DEFINES is to be for this consumer, and therefore what
#               main.cpp asserts about _USE_MATH_DEFINES
#   PREFIX      an install prefix other than the one this build stages (find_package mode)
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

# find_package, with a version argument, because that is how every surveyed consumer writes it and
# because a version argument is what makes the package's own version file part of the test.
#
# The expectation is the option's own value and not the literal ON, because these two measure the
# install staged from THIS build, which honours FILTER_DEFINE_USE_MATH_DEFINES. Hard-coded ON, they
# failed the whole suite when a packager turned the documented option off: the installed target then
# carries no INTERFACE_COMPILE_DEFINITIONS and main.cpp's assertion is the opposite of the truth.
# The embedded cases below hand the option down to the child build instead, so there the literal is
# the value.
filter_add_consumer_test(packaging.findPackage find_package 1.0 ${FILTER_DEFINE_USE_MATH_DEFINES})
set_tests_properties(packaging.findPackage PROPERTIES
                     FIXTURES_REQUIRED FilterInstalled
                     RESOURCE_LOCK filterStagedPrefix)

# 0.1 is what three biospine packages have written down. It goes through the whole of find_package
# rather than through checkPackageVersion.cmake, which only reads the version file's variables.
filter_add_consumer_test(packaging.findPackageAsZeroPointOne find_package 0.1
                         ${FILTER_DEFINE_USE_MATH_DEFINES})
set_tests_properties(packaging.findPackageAsZeroPointOne PROPERTIES
                     FIXTURES_REQUIRED FilterInstalled
                     RESOURCE_LOCK filterStagedPrefix)

# The embedded modes need no install, so they do not take the lock and run alongside each other.
# FETCHCONTENT_SOURCE_DIR_FILTER points FetchContent at this source tree, so the fetchcontent case
# exercises the FetchContent code path without a network.
filter_add_consumer_test(packaging.addSubdirectory add_subdirectory "" ON)
filter_add_consumer_test(packaging.fetchContent fetchcontent "" ON)

# The other half of the _USE_MATH_DEFINES option: with it off, the definition must not reach the
# consumer. Once embedded, where the library is configured in the consumer's own build and the
# option can simply be handed to it...
filter_add_consumer_test(packaging.addSubdirectoryWithoutMathDefines add_subdirectory "" OFF)

# ...and once through an install, which is the shape the surveyed consumers use and the only one
# that goes through the export. The option's ON setting reaches them through
# INTERFACE_COMPILE_DEFINITIONS in FilterTargets.cmake; its OFF setting is the absence of that
# property, and nothing above would notice a definition that escaped the option's guard on the way
# into the export, because every other find_package consumer here runs with the option on. A second
# configure and install of the library is what it costs; nothing is compiled by it.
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

# The rest of the version requests, through the real find_package against the real staged package,
# configure-only: whether a version is accepted is settled before a single object is compiled, and
# building the same main.cpp four more times would measure nothing the two tests above do not.
#
# The expected verdict is handed to the consumer, which fails its own configure when it gets the
# other one, so every case here passes on the exit status alone and there is nothing an unrelated
# failure can satisfy. Matching CMake's diagnostic instead is the obvious alternative and is a trap:
# measured, "requested version" appears in the could-not-find-the-package message as well, and the
# only reason a PASS_REGULAR_EXPRESSION of it does not match an empty prefix is that CMake wraps the
# line between "(requested" and "version 1.1)". That test would have gone green against a prefix the
# fixture had never staged.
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
