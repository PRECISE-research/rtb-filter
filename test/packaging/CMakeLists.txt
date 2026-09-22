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
