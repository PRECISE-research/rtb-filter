cmake_minimum_required(VERSION 3.21)
project(Filter
        VERSION      0.2.0
        DESCRIPTION  "Header-only filters for real-time biomechanics"
        HOMEPAGE_URL "https://github.com/RealTimeBiomechanics/Filter"
        LANGUAGES    CXX)

include(GNUInstallDirs)

# Off when this project is pulled in through add_subdirectory or FetchContent, so that embedding
# a header-only library does not build its tests or add install rules to the host project.
option(FILTER_BUILD_TESTING "Build the tests" ${PROJECT_IS_TOP_LEVEL})
option(FILTER_INSTALL "Generate install rules" ${PROJECT_IS_TOP_LEVEL})

if(PROJECT_IS_TOP_LEVEL)
    # The compile database clang-tidy and clangd read.
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
endif()

add_subdirectory(lib)

if(FILTER_BUILD_TESTING)
    add_subdirectory(tests)
endif()

if(FILTER_INSTALL)
    set(ConfigPackageLocation ${CMAKE_INSTALL_LIBDIR}/Filter)

    include(CMakePackageConfigHelpers)
    configure_package_config_file(FilterConfig.cmake.in
                                  ${CMAKE_CURRENT_BINARY_DIR}/FilterConfigForInstall.cmake
                                  INSTALL_DESTINATION ${ConfigPackageLocation}
                                  PATH_VARS CMAKE_INSTALL_INCLUDEDIR)

    write_basic_package_version_file(${CMAKE_CURRENT_BINARY_DIR}/FilterConfigVersion.cmake
                                     VERSION 0.1
                                     COMPATIBILITY ExactVersion)

    install(FILES ${CMAKE_CURRENT_BINARY_DIR}/FilterConfigForInstall.cmake
            DESTINATION ${ConfigPackageLocation}
            RENAME FilterConfig.cmake)

    install(FILES ${CMAKE_CURRENT_BINARY_DIR}/FilterConfigVersion.cmake
            DESTINATION ${ConfigPackageLocation})

    install(EXPORT Filter_Exports NAMESPACE rtb::
            DESTINATION ${ConfigPackageLocation})
endif()

# Target names are global: a host project that already has an uninstall target would fail to
# configure if this one were created unconditionally.
if(PROJECT_IS_TOP_LEVEL AND FILTER_INSTALL AND NOT TARGET uninstall)
    configure_file("${CMAKE_CURRENT_SOURCE_DIR}/cmake_uninstall.cmake.in"
                   "${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake"
                   @ONLY)
    add_custom_target(uninstall
                      COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake)
endif()
