# One example per thing the library is reached for, each self-contained and each a registered test.
#
# EVERY EXAMPLE ASSERTS SOMETHING and returns non-zero when the answer is wrong, which is what lets
# it be registered with add_test: the conventions do not register a program that only prints. So an
# example that stops compiling, stops running, or quietly stops being right is a red test rather
# than a file nobody opens. The pre-1.0 demo that lived here printed CSVs and always exited 0, and
# the proof it carried -- that an unmodified pre-1.0 consumer still compiles through the deprecated
# rtb::Filter shim -- is now in test/testCompatibilityShim.cpp and in the packaging consumer, which
# assert it instead of leaving it to be noticed.
#
# Any CSV is written only when an output path is passed on the command line, so the registered runs
# write no files and can share a working directory.
#
# Warning flags belong on the targets this project compiles and not on the INTERFACE library, which
# would push them onto every consumer's build. Nothing here writes a deprecated spelling, so the
# flags stay clean without exceptions.
function(filter_add_example name)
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
    # enable_testing() runs at the top level only when FILTER_BUILD_TESTING is on, and an add_test
    # without it registers nothing at all rather than failing, so the guard is what makes the two
    # options independent: examples on and testing off builds them and registers none.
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
filter_add_example(variableRateStateSpace)
filter_add_example(zeroLagOffline)
