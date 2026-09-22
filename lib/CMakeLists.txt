#Author: Elena Ceseracciu

# One entry per line, alphabetically, so that two people adding a header land on different lines.
set(Filter_HEADERS rtb/Filter/AdaptiveLineCanceller.h
                   rtb/Filter/All.h
                   rtb/Filter/Biquad.h
                   rtb/Filter/CombFilter.h
                   rtb/Filter/Denormals.h
                   rtb/Filter/DeprecatedNamespace.h
                   rtb/Filter/Designer.h
                   rtb/Filter/DirectFormFilter.h
                   rtb/Filter/Filter.h
                   rtb/Filter/FrequencyResponse.h
                   rtb/Filter/LmsFilter.h
                   rtb/Filter/Polynomial.h
                   rtb/Filter/SosFilter.h
                   rtb/Filter/SosFilterBank.h
                   rtb/Filter/StateSpaceFilter.h
                   rtb/Filter/TransferFunction.h
                   rtb/Filter/Types.h
                   rtb/Filter/Version.h)

# Template definitions, included by their own headers. Marked HEADER_FILE_ONLY so that no
# generator tries to compile them on their own.
set(Filter_TEMPLATE_IMPLEMENTATION rtb/Filter/AdaptiveLineCanceller.tpp
                                   rtb/Filter/CombFilter.tpp
                                   rtb/Filter/Designer.tpp
                                   rtb/Filter/DirectFormFilter.tpp
                                   rtb/Filter/FrequencyResponse.tpp
                                   rtb/Filter/LmsFilter.tpp
                                   rtb/Filter/Polynomial.tpp
                                   rtb/Filter/SosFilter.tpp
                                   rtb/Filter/SosFilterBank.tpp
                                   rtb/Filter/StateSpaceFilter.tpp
                                   rtb/Filter/TransferFunction.tpp)

set_source_files_properties(${Filter_TEMPLATE_IMPLEMENTATION} PROPERTIES HEADER_FILE_ONLY TRUE)

# The two lists above are what gets installed and the directory is what gets compiled, so a
# disagreement between them is a package that is broken only for consumers. rtb/Filter/All.h is a
# third list of the same names, checked here too. See cmake/CheckHeaderList.cmake.
filter_check_header_list("${CMAKE_CURRENT_SOURCE_DIR}/rtb/Filter"
                         "${Filter_HEADERS};${Filter_TEMPLATE_IMPLEMENTATION}"
                         UMBRELLA "${CMAKE_CURRENT_SOURCE_DIR}/rtb/Filter/All.h"
                         NOT_IN_UMBRELLA rtb/Filter/Filter.h)

# test/headerSelfContained builds one translation unit per public header from this list, so a header
# added above is covered without anybody remembering to add it there too.
set(Filter_HEADERS "${Filter_HEADERS}" PARENT_SCOPE)

source_group("Header files" FILES ${Filter_HEADERS})
source_group("Implementation files" FILES ${Filter_TEMPLATE_IMPLEMENTATION})

# Target names are global, and "Filter" is too likely to collide once this project is embedded.
# rtb::Filter is what an installed package exports, so the alias lets add_subdirectory and
# FetchContent consumers write the same name. The bare Filter alias is the pre-1.0 in-tree
# spelling, and gives way to a host that already owns that name.
add_library(rtb_filter INTERFACE)
add_library(rtb::Filter ALIAS rtb_filter)
if(NOT TARGET Filter)
    add_library(Filter ALIAS rtb_filter)
endif()
set_target_properties(rtb_filter PROPERTIES EXPORT_NAME Filter)

# A floor, not a cap, and unlike a flag in CMAKE_CXX_FLAGS it reaches whoever links the target.
# C++20 is the floor because the headers use <numbers>.
target_compile_features(rtb_filter INTERFACE cxx_std_20)
if(FILTER_DEFINE_USE_MATH_DEFINES)
    target_compile_definitions(rtb_filter INTERFACE "_USE_MATH_DEFINES")
endif()

target_include_directories(rtb_filter INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

# Only so that the headers show up in an IDE; a host project has no use for it.
if(PROJECT_IS_TOP_LEVEL)
    add_custom_target(rtb_filter_ide SOURCES ${Filter_HEADERS} ${Filter_TEMPLATE_IMPLEMENTATION})
endif()

if(FILTER_INSTALL)
    install(FILES ${Filter_HEADERS} ${Filter_TEMPLATE_IMPLEMENTATION}
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/rtb/Filter)
endif()
