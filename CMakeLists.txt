cmake_minimum_required(VERSION 3.21)
project(Filter
        VERSION      0.2.0
        DESCRIPTION  "Header-only filters for real-time biomechanics"
        HOMEPAGE_URL "https://github.com/RealTimeBiomechanics/Filter"
        LANGUAGES    CXX)

include(GNUInstallDirs)

# Off when this project is pulled in through add_subdirectory or FetchContent, so that embedding
# a header-only library does not build its tests or examples, or add install rules to the host
# project.
option(FILTER_BUILD_TESTING "Build the tests" ${PROJECT_IS_TOP_LEVEL})
option(FILTER_BUILD_EXAMPLES "Build the examples" ${PROJECT_IS_TOP_LEVEL})
option(FILTER_INSTALL "Generate install rules" ${PROJECT_IS_TOP_LEVEL})

# The headers take their constants from <numbers> and no longer need _USE_MATH_DEFINES. It stays
# on because a consumer translation unit may be reading M_PI out of the <cmath> we pull in for it,
# and losing that is a compile error in code that never asked us for anything. The option is how a
# consumer stops inheriting it; 1.x defaults it on.
option(FILTER_DEFINE_USE_MATH_DEFINES "Keep defining _USE_MATH_DEFINES for consumers" ON)

if(PROJECT_IS_TOP_LEVEL)
    # The compile database clang-tidy and clangd read.
    set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
endif()

add_subdirectory(lib)

if(FILTER_BUILD_TESTING)
    # Here and not inside test/, because CTest only picks up tests registered from the directory
    # enable_testing() was called in or below it.
    enable_testing()
    add_subdirectory(test)
endif()

if(FILTER_BUILD_EXAMPLES)
    add_subdirectory(examples)
endif()

if(FILTER_INSTALL)
    include("${CMAKE_CURRENT_LIST_DIR}/cmake/Install.cmake")
endif()

# Target names are global: a host project that already has an uninstall target would fail to
# configure if this one were created unconditionally.
if(PROJECT_IS_TOP_LEVEL AND FILTER_INSTALL AND NOT TARGET uninstall)
    configure_file("${CMAKE_CURRENT_SOURCE_DIR}/cmake/cmake_uninstall.cmake.in"
                   "${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake"
                   @ONLY)
    add_custom_target(uninstall
                      COMMAND ${CMAKE_COMMAND} -P ${CMAKE_CURRENT_BINARY_DIR}/cmake_uninstall.cmake)
endif()
