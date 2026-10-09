# One example per thing the library is reached for, each self-contained and each a registered test.
#
# EVERY EXAMPLE ASSERTS SOMETHING and returns non-zero when the answer is wrong, which is what lets
# it be registered with add_test: an example that stops being right is then a red test rather than a
# file nobody opens.
#
# Any CSV is written only when an output path is passed on the command line, so the registered runs
# write no files and can share a working directory.
#
# Warning flags go on the targets this project compiles and not on the INTERFACE library, which
# would push them onto every consumer's build.
#
# TORCH marks an example that runs on torch::Tensor: it is built only when FILTER_BUILD_TORCH_TESTS
# is on, and then links libtorch.
function(filter_add_example name)
    cmake_parse_arguments(arg "TORCH" "" "" ${ARGN})
    if(arg_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "filter_add_example(${name}): unexpected ${arg_UNPARSED_ARGUMENTS}")
    endif()
    if(arg_TORCH AND NOT FILTER_BUILD_TORCH_TESTS)
        return()
    endif()

    add_executable(${name} ${name}.cpp)
    target_link_libraries(${name} PRIVATE rtb::Filter)
    # Stated here as well as on the library, so that an example is compiled the same way whether or
    # not it links the target.
    set_target_properties(${name} PROPERTIES
                          CXX_STANDARD 20
                          CXX_STANDARD_REQUIRED ON
                          CXX_EXTENSIONS OFF)
    if(MSVC)
        target_compile_options(${name} PRIVATE /W4)
    else()
        target_compile_options(${name} PRIVATE -Wall)
    endif()
    if(arg_TORCH)
        target_link_libraries(${name} PRIVATE torch)
        # The example asserts bit equality with a double reference compiled in the same file, and
        # contracting that reference into fused multiply-adds moves its last bit; torch never fuses.
        target_compile_options(${name} PRIVATE $<$<CXX_COMPILER_ID:GNU,Clang>:-ffp-contract=off>)
    endif()
    # enable_testing() runs only when FILTER_BUILD_TESTING is on, and an add_test without it
    # registers nothing rather than failing, so this guard is what keeps the two options
    # independent.
    if(FILTER_BUILD_TESTING)
        add_test(NAME example.${name} COMMAND ${name})
    endif()
endfunction()

filter_add_example(frequencyResponse)
filter_add_example(lmsNoiseCanceller)
filter_add_example(lowPassDesignAndApply)
filter_add_example(mainsInterference)
filter_add_example(matlabCoefficients)
filter_add_example(multiChannelBank)
filter_add_example(quickstart)
filter_add_example(realTimeLoop)
filter_add_example(tensorZeroLagLowPass TORCH)
filter_add_example(variableRateStateSpace)
filter_add_example(zeroLagOffline)
