include(CMakePackageConfigHelpers)

# Header-only, so the package is the same on every architecture and lives under share/.
set(filterPackageDir "${CMAKE_INSTALL_DATADIR}/cmake/Filter")

install(TARGETS rtb_filter EXPORT FilterTargets)
install(EXPORT FilterTargets NAMESPACE rtb:: DESTINATION "${filterPackageDir}")
# NOTICE travels with LICENSE.txt: Apache-2.0 section 4(d) asks a redistributor to carry the
# attribution notices of a NOTICE file that is part of the distribution, and an installed package is
# all a packager ships. It is also where README.md sends a reader for the van den Bogert 2013
# attribution, and a link into a source tree the consumer never sees is no attribution at all.
install(FILES "${PROJECT_SOURCE_DIR}/LICENSE.txt" "${PROJECT_SOURCE_DIR}/NOTICE"
        DESTINATION "${CMAKE_INSTALL_DATAROOTDIR}/licenses/Filter")

configure_package_config_file("${CMAKE_CURRENT_LIST_DIR}/FilterConfig.cmake.in"
                              "${PROJECT_BINARY_DIR}/FilterConfig.cmake"
                              INSTALL_DESTINATION "${filterPackageDir}")

# Not write_basic_package_version_file: no built-in COMPATIBILITY mode accepts the 0.x requests
# three consumers have written down, and the compatibility namespace means 1.0.0 really does satisfy
# them. FilterConfigVersion.cmake.in says why, and test/packaging checks every request the survey
# found against the file this configures.
configure_file("${CMAKE_CURRENT_LIST_DIR}/FilterConfigVersion.cmake.in"
               "${PROJECT_BINARY_DIR}/FilterConfigVersion.cmake"
               @ONLY)

install(FILES "${PROJECT_BINARY_DIR}/FilterConfig.cmake"
              "${PROJECT_BINARY_DIR}/FilterConfigVersion.cmake"
        DESTINATION "${filterPackageDir}")

# The pre-1.0 location, kept as a redirect. The version file goes with it: find_package with a
# version argument rejects a package directory that has none. The redirect is a relative path so
# that the installed tree stays relocatable, which cannot be had when either directory is absolute;
# pre-1.0 installs never were, so nothing can be pinned to such a location.
if(IS_ABSOLUTE "${CMAKE_INSTALL_LIBDIR}" OR IS_ABSOLUTE "${filterPackageDir}")
    message(STATUS "Filter: absolute install directories, the lib/Filter package redirect is skipped")
else()
    file(RELATIVE_PATH filterRedirectPath
         "/${CMAKE_INSTALL_LIBDIR}/Filter"
         "/${filterPackageDir}")
    configure_file("${CMAKE_CURRENT_LIST_DIR}/FilterConfigRedirect.cmake.in"
                   "${PROJECT_BINARY_DIR}/redirect/FilterConfig.cmake"
                   @ONLY)
    install(FILES "${PROJECT_BINARY_DIR}/redirect/FilterConfig.cmake"
                  "${PROJECT_BINARY_DIR}/FilterConfigVersion.cmake"
            DESTINATION "${CMAKE_INSTALL_LIBDIR}/Filter")
endif()

# find_package(Filter) against the build tree, without installing.
export(EXPORT FilterTargets NAMESPACE rtb:: FILE "${PROJECT_BINARY_DIR}/FilterTargets.cmake")
