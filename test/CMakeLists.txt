# The CTest name is "<suite>.<case>", where <suite> is the target name without the leading "test"
# and with a lower-case first letter: testLegacyBehaviour registers legacyBehaviour.cascadeSizes.
#
# TORCH marks a suite that runs the filters on torch::Tensor: it registers nothing unless
# FILTER_BUILD_TORCH_TESTS is on, and then links libtorch.
function(filter_add_test_suite target)
    cmake_parse_arguments(arg "TORCH" "" "SOURCES;CASES" ${ARGN})
    if(arg_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "filter_add_test_suite(${target}): unexpected ${arg_UNPARSED_ARGUMENTS}")
    endif()
    if(NOT arg_SOURCES)
        message(FATAL_ERROR "filter_add_test_suite(${target}): SOURCES is required")
    endif()
    if(NOT arg_CASES)
        message(FATAL_ERROR "filter_add_test_suite(${target}): CASES is required")
    endif()
    if(arg_TORCH AND NOT FILTER_BUILD_TORCH_TESTS)
        return()
    endif()

    add_executable(${target} ${arg_SOURCES})
    target_link_libraries(${target} PRIVATE rtb::Filter)
    target_include_directories(${target} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")
    set_target_properties(${target} PROPERTIES
                          CXX_STANDARD 20
                          CXX_STANDARD_REQUIRED ON
                          CXX_EXTENSIONS OFF)
    # On the targets this project compiles: on the INTERFACE library they would reach consumers.
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4)
    else()
        target_compile_options(${target} PRIVATE -Wall)
    endif()
    # Every suite, not only the torch ones: several assert bit equality between the library and a
    # reference compiled in the same file, and a compiler that contracts one of the two into fused
    # multiply-adds moves its last bit. GCC contracts by default wherever the target has FMA, which
    # an x86-64-v3 toolchain does; torch never fuses.
    target_compile_options(${target} PRIVATE $<$<CXX_COMPILER_ID:GNU,Clang>:-ffp-contract=off>)
    if(arg_TORCH)
        target_link_libraries(${target} PRIVATE torch)
    endif()

    string(REGEX REPLACE "^test" "" suite "${target}")
    string(SUBSTRING "${suite}" 0 1 suiteHead)
    string(SUBSTRING "${suite}" 1 -1 suiteTail)
    string(TOLOWER "${suiteHead}" suiteHead)
    foreach(case IN LISTS arg_CASES)
        add_test(NAME "${suiteHead}${suiteTail}.${case}" COMMAND ${target} ${case})
    endforeach()
endfunction()

add_subdirectory(headerSelfContained)

# CONFIGURE_DEPENDS so that adding a fragment re-runs CMake; sorted so that the registration order
# does not depend on the filesystem.
file(GLOB filterTestCaseFragments CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/cases/*.cmake")
list(SORT filterTestCaseFragments)
foreach(fragment IN LISTS filterTestCaseFragments)
    include("${fragment}")
endforeach()

if(FILTER_BUILD_PACKAGING_TESTS)
    add_subdirectory(packaging)
endif()
