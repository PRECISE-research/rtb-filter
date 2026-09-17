# The demo prints CSV files for a person to plot and asserts nothing, so per the conventions it is
# not registered with add_test.
#
# It carries no warning flags on purpose. It is the pre-1.0 demo kept byte for byte so that it goes
# on compiling and producing the same numbers while the library underneath it is reworked, and it
# still trips -Wall on its own account: four "/* within comment" sites in its commented-out block.
# The headers it includes are clean under GCC -Wall. The flags come here once the demo itself is
# rewritten.
add_executable(plotResponses plotResponses.cpp)
target_link_libraries(plotResponses PRIVATE rtb::Filter)
