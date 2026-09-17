# The demo prints CSV files for a person to plot and asserts nothing, so per the conventions it is
# not registered with add_test.
#
# It carries no warning flags on purpose. It is the pre-1.0 demo kept byte for byte so that it goes
# on compiling and producing the same numbers while the library underneath it is reworked, and both
# it and the headers it includes still trip -Wall: four "/* within comment" sites in its own
# commented-out block, and four members declared out of initialisation order in the headers
# (Filter.h:47 and :48, Polynomial.h:62, TransferFunction.h:68), which GCC reports from six
# constructors. The flags go on the code this refresh owns; they come here once those sites are
# gone.
add_executable(plotResponses plotResponses.cpp)
target_link_libraries(plotResponses PRIVATE rtb::Filter)
