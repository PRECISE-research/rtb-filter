# The demo prints CSV files for a person to plot and asserts nothing, so per the conventions it is
# not registered with add_test.
#
# It carries no warning flags on purpose. It is the pre-1.0 demo kept byte for byte so that it goes
# on compiling and producing the same numbers while the library underneath it is reworked, and it
# still trips -Wall on its own account: four "/* within comment" sites in its commented-out block.
# The headers it includes are clean under GCC -Wall. The flags come here once the demo itself is
# rewritten.
#
# It writes "using namespace rtb::Filter;" and is left that way deliberately: an unmodified pre-1.0
# consumer that still compiles and still prints the same numbers is what says the compatibility shim
# works. GCC 11.4 reports that line as -Wdeprecated-declarations, which is on by default and is the
# one warning this build has. MSVC says nothing about it here, because C4996 is a level 3 warning
# and no /W flag is set on this target; the probe target in test/ is where the MSVC diagnostic is
# asserted. Both move to rtb::filter when the demo is rewritten.
add_executable(plotResponses plotResponses.cpp)
target_link_libraries(plotResponses PRIVATE rtb::Filter)
