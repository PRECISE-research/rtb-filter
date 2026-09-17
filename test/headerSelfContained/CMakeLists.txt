# A header that compiles only after some other header has been included compiles by luck of the
# consumer's include order, and the library's own tests never notice because they include several
# headers at once. One translation unit per public header includes just that header, twice: the
# first include is the self-containment check, the second is the guard check.
#
# These assert nothing, so per the conventions they are not registered with add_test. Building them
# is the check, and they are part of the default target.
set(filterSelfContainedSources)
foreach(header IN LISTS Filter_HEADERS)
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
