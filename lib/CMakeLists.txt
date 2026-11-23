#Author: Elena Ceseracciu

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
                   rtb/Filter/Sample.h
                   rtb/Filter/SosFilter.h
                   rtb/Filter/SosFilterBank.h
                   rtb/Filter/StateSpaceFilter.h
                   rtb/Filter/TensorSample.h
                   rtb/Filter/TransferFunction.h
                   rtb/Filter/Types.h
                   rtb/Filter/Version.h)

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
                                   rtb/Filter/TensorSample.tpp
                                   rtb/Filter/TransferFunction.tpp)

# TensorSample.h is public and installed like the others, but it includes libtorch: nothing compiles
# it unless FILTER_BUILD_TORCH_TESTS is on, and All.h leaves it out.
set(Filter_TORCH_HEADERS rtb/Filter/TensorSample.h)

set_source_files_properties(${Filter_TEMPLATE_IMPLEMENTATION} PROPERTIES HEADER_FILE_ONLY TRUE)

# The lists are what gets installed and the directory is what gets compiled, so a disagreement is a
# package that is broken only for consumers. All.h is a third copy of the same names.
filter_check_header_list("${CMAKE_CURRENT_SOURCE_DIR}/rtb/Filter"
                         "${Filter_HEADERS};${Filter_TEMPLATE_IMPLEMENTATION}"
                         UMBRELLA "${CMAKE_CURRENT_SOURCE_DIR}/rtb/Filter/All.h"
                         NOT_IN_UMBRELLA rtb/Filter/Filter.h rtb/Filter/TensorSample.h)

set(Filter_HEADERS "${Filter_HEADERS}" PARENT_SCOPE)
set(Filter_TORCH_HEADERS "${Filter_TORCH_HEADERS}" PARENT_SCOPE)

source_group("Header files" FILES ${Filter_HEADERS})
source_group("Implementation files" FILES ${Filter_TEMPLATE_IMPLEMENTATION})

# The bare Filter alias is the pre-1.0 spelling, and gives way to a host that owns that name.
add_library(rtb_filter INTERFACE)
add_library(rtb::Filter ALIAS rtb_filter)
if(NOT TARGET Filter)
    add_library(Filter ALIAS rtb_filter)
endif()
set_target_properties(rtb_filter PROPERTIES EXPORT_NAME Filter)

target_compile_features(rtb_filter INTERFACE cxx_std_20)
if(FILTER_DEFINE_USE_MATH_DEFINES)
    target_compile_definitions(rtb_filter INTERFACE "_USE_MATH_DEFINES")
endif()

target_include_directories(rtb_filter INTERFACE
    $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}>
    $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)

if(PROJECT_IS_TOP_LEVEL)
    add_custom_target(rtb_filter_ide SOURCES ${Filter_HEADERS} ${Filter_TEMPLATE_IMPLEMENTATION})
endif()

if(FILTER_INSTALL)
    install(FILES ${Filter_HEADERS} ${Filter_TEMPLATE_IMPLEMENTATION}
            DESTINATION ${CMAKE_INSTALL_INCLUDEDIR}/rtb/Filter)
endif()
