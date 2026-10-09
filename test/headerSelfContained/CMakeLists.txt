# One translation unit per public header, including just that header twice: the first include is
# the self-containment check, the second the guard check. Building them is the whole of it. The
# headers that include libtorch are checked by a target of their own, below, and only when torch is.
set(filterPlainHeaders ${Filter_HEADERS})
list(REMOVE_ITEM filterPlainHeaders ${Filter_TORCH_HEADERS})
set(filterSelfContainedSources)
foreach(header IN LISTS filterPlainHeaders)
    get_filename_component(headerName "${header}" NAME_WE)
    set(generated "${CMAKE_CURRENT_BINARY_DIR}/selfContained${headerName}.cpp")
    file(CONFIGURE OUTPUT "${generated}"
         CONTENT "#include \"${header}\"\n#include \"${header}\"\n")
    list(APPEND filterSelfContainedSources "${generated}")
endforeach()

if(NOT filterSelfContainedSources)
    message(FATAL_ERROR "headerSelfContained: Filter_HEADERS is empty, so nothing would be checked")
endif()

add_library(testHeaderSelfContained OBJECT ${filterSelfContainedSources})
target_link_libraries(testHeaderSelfContained PRIVATE rtb::Filter)
set_target_properties(testHeaderSelfContained PROPERTIES
                      CXX_STANDARD 20
                      CXX_STANDARD_REQUIRED ON
                      CXX_EXTENSIONS OFF)
if(MSVC)
    target_compile_options(testHeaderSelfContained PRIVATE /W4)
else()
    target_compile_options(testHeaderSelfContained PRIVATE -Wall)
endif()

# The same units without _USE_MATH_DEFINES, which is what says the constants come from <numbers>.
# It borrows the include directories rather than linking rtb::Filter, which carries the definition.
add_library(testHeaderSelfContainedNoMathDefines OBJECT ${filterSelfContainedSources})
target_include_directories(testHeaderSelfContainedNoMathDefines PRIVATE
                           $<TARGET_PROPERTY:rtb_filter,INTERFACE_INCLUDE_DIRECTORIES>)
set_target_properties(testHeaderSelfContainedNoMathDefines PROPERTIES
                      CXX_STANDARD 20
                      CXX_STANDARD_REQUIRED ON
                      CXX_EXTENSIONS OFF)
if(MSVC)
    target_compile_options(testHeaderSelfContainedNoMathDefines PRIVATE /W4 /U_USE_MATH_DEFINES)
else()
    target_compile_options(testHeaderSelfContainedNoMathDefines PRIVATE -Wall -U_USE_MATH_DEFINES)
endif()

if(FILTER_BUILD_TORCH_TESTS)
    set(filterSelfContainedTorchSources)
    foreach(header IN LISTS Filter_TORCH_HEADERS)
        get_filename_component(headerName "${header}" NAME_WE)
        set(generated "${CMAKE_CURRENT_BINARY_DIR}/selfContained${headerName}.cpp")
        file(CONFIGURE OUTPUT "${generated}"
             CONTENT "#include \"${header}\"\n#include \"${header}\"\n")
        list(APPEND filterSelfContainedTorchSources "${generated}")
    endforeach()
    if(NOT filterSelfContainedTorchSources)
        message(FATAL_ERROR "headerSelfContained: Filter_TORCH_HEADERS is empty, so nothing would be checked")
    endif()

    add_library(testHeaderSelfContainedTorch OBJECT ${filterSelfContainedTorchSources})
    target_link_libraries(testHeaderSelfContainedTorch PRIVATE rtb::Filter torch)
    set_target_properties(testHeaderSelfContainedTorch PROPERTIES
                          CXX_STANDARD 20
                          CXX_STANDARD_REQUIRED ON
                          CXX_EXTENSIONS OFF)
    if(MSVC)
        target_compile_options(testHeaderSelfContainedTorch PRIVATE /W4)
    else()
        target_compile_options(testHeaderSelfContainedTorch PRIVATE -Wall)
    endif()
endif()
