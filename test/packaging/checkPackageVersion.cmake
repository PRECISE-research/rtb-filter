# Puts one version request to FilterConfigVersion.cmake and says whether it was accepted.
#
#   cmake -D versionFile=<path> -D requested=0.1 -D expected=accepted [-D exact=TRUE]
#         [-D rangeMax=2.0 -D rangeMaxMode=EXCLUDE] -P checkPackageVersion.cmake
#
# find_package sets the PACKAGE_FIND_VERSION variables, includes the version file and reads
# PACKAGE_VERSION_COMPATIBLE, PACKAGE_VERSION_EXACT and PACKAGE_VERSION_UNSUITABLE back out; this
# does the same thing, in a script, so that every request in the survey can be asked in a fraction
# of a second and without an install. What it cannot check is that CMake's own search then behaves
# -- that is what packaging.findPackage does, with a real find_package against a staged prefix.

if(NOT DEFINED versionFile OR NOT EXISTS "${versionFile}")
    message(FATAL_ERROR "checkPackageVersion: versionFile=\"${versionFile}\" does not name a file")
endif()
if(NOT DEFINED expected)
    message(FATAL_ERROR "checkPackageVersion: expected=accepted or expected=rejected is required")
endif()
if(NOT expected MATCHES "^(accepted|rejected)$")
    message(FATAL_ERROR "checkPackageVersion: expected=\"${expected}\" is not accepted or rejected")
endif()
if(NOT DEFINED requested)
    set(requested "")
endif()
if(NOT DEFINED exact)
    set(exact FALSE)
endif()

# The variables find_package defines before it includes the version file. The four components are 0
# when the request does not carry them, which is what CMake documents and what a version file that
# reads PACKAGE_FIND_VERSION_MAJOR is entitled to assume.
set(PACKAGE_FIND_NAME "Filter")
set(PACKAGE_FIND_VERSION "${requested}")
set(PACKAGE_FIND_VERSION_MAJOR 0)
set(PACKAGE_FIND_VERSION_MINOR 0)
set(PACKAGE_FIND_VERSION_PATCH 0)
set(PACKAGE_FIND_VERSION_TWEAK 0)
set(PACKAGE_FIND_VERSION_COUNT 0)
if(NOT requested STREQUAL "")
    string(REPLACE "." ";" requestedComponents "${requested}")
    list(LENGTH requestedComponents PACKAGE_FIND_VERSION_COUNT)
    set(componentNames MAJOR MINOR PATCH TWEAK)
    foreach(componentIndex RANGE 3)
        if(componentIndex LESS PACKAGE_FIND_VERSION_COUNT)
            list(GET componentNames ${componentIndex} componentName)
            list(GET requestedComponents ${componentIndex} componentValue)
            set(PACKAGE_FIND_VERSION_${componentName} "${componentValue}")
        endif()
    endforeach()
endif()

# A version range request. CMake leaves the lower endpoint in the PACKAGE_FIND_VERSION variables set
# above, so that a version file which knows nothing about ranges still answers something sensible,
# and adds the range itself in these. Only the upper endpoint varies here: find_package has no
# syntax for an exclusive lower one.
if(DEFINED rangeMax)
    if(NOT DEFINED rangeMaxMode)
        set(rangeMaxMode "INCLUDE")
    endif()
    if(NOT rangeMaxMode MATCHES "^(INCLUDE|EXCLUDE)$")
        message(FATAL_ERROR "checkPackageVersion: rangeMaxMode=\"${rangeMaxMode}\" is not INCLUDE or EXCLUDE")
    endif()
    if(rangeMaxMode STREQUAL "INCLUDE")
        set(PACKAGE_FIND_VERSION_RANGE "${requested}...${rangeMax}")
    else()
        set(PACKAGE_FIND_VERSION_RANGE "${requested}...<${rangeMax}")
    endif()
    set(PACKAGE_FIND_VERSION_RANGE_MIN "INCLUDE")
    set(PACKAGE_FIND_VERSION_RANGE_MAX "${rangeMaxMode}")
    set(PACKAGE_FIND_VERSION_MIN "${requested}")
    set(PACKAGE_FIND_VERSION_MIN_MAJOR "${PACKAGE_FIND_VERSION_MAJOR}")
    set(PACKAGE_FIND_VERSION_MAX "${rangeMax}")
    string(REGEX MATCH "^[0-9]+" PACKAGE_FIND_VERSION_MAX_MAJOR "${rangeMax}")
endif()

# Unset rather than merely FALSE, so that a version file which never mentions one of them is read
# the way find_package reads it.
unset(PACKAGE_VERSION)
unset(PACKAGE_VERSION_COMPATIBLE)
unset(PACKAGE_VERSION_EXACT)
unset(PACKAGE_VERSION_UNSUITABLE)

include("${versionFile}")

set(outcome "accepted")
if(NOT PACKAGE_VERSION_COMPATIBLE)
    set(outcome "rejected")
elseif(PACKAGE_VERSION_UNSUITABLE)
    set(outcome "rejected")
elseif(exact AND NOT PACKAGE_VERSION_EXACT)
    set(outcome "rejected")
endif()

if(DEFINED PACKAGE_FIND_VERSION_RANGE)
    set(request "\"${PACKAGE_FIND_VERSION_RANGE}\"")
elseif(exact)
    set(request "\"${requested}\" EXACT")
elseif(requested STREQUAL "")
    set(request "no version")
else()
    set(request "\"${requested}\"")
endif()

message(STATUS "find_package(Filter ${request}) against ${PACKAGE_VERSION}: ${outcome}"
               " (compatible=${PACKAGE_VERSION_COMPATIBLE} exact=${PACKAGE_VERSION_EXACT})")

if(NOT outcome STREQUAL expected)
    message(FATAL_ERROR "expected ${expected}, got ${outcome}")
endif()
