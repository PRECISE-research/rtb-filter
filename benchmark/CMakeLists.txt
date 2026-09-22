# One executable, off by default, and deliberately NOT registered with add_test: a timing number
# depends on what else the machine is doing, so gating a build on one buys a red CI on a busy
# runner. The regression gates that hold under any load are in test/testRealTimeSafety.cpp.

# Benchmark.cpp is a second translation unit and has to stay one: it holds the sink the timed
# bodies feed, and it is only a barrier for as long as the compiler translating benchmarkFilter.cpp
# cannot see the body of consume().
add_executable(benchmarkFilter benchmarkFilter.cpp Benchmark.cpp)
target_link_libraries(benchmarkFilter PRIVATE rtb::Filter)

# So that benchmarkFilter.cpp writes #include "Benchmark.h" and #include "legacy/Filter.h".
target_include_directories(benchmarkFilter PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}")

# Stated here as well as on the library, so that the benchmark is compiled the same way whether or
# not it links the target.
set_target_properties(benchmarkFilter PROPERTIES
                      CXX_STANDARD 20
                      CXX_STANDARD_REQUIRED ON
                      CXX_EXTENSIONS OFF)

# The vendored pre-1.0 headers read M_PI and M_SQRT2 out of <cmath>, which on MSVC exist only when
# _USE_MATH_DEFINES is defined first. Stated on this target rather than relied upon from the
# library, because FILTER_DEFINE_USE_MATH_DEFINES is an option a consumer is meant to be able to
# turn off and the baseline has to go on compiling when it is.
target_compile_definitions(benchmarkFilter PRIVATE "_USE_MATH_DEFINES")

if(MSVC)
    target_compile_options(benchmarkFilter PRIVATE /W4)
else()
    target_compile_options(benchmarkFilter PRIVATE -Wall)
endif()
