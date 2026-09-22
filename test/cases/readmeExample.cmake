# The README's 30-second example, checked against the file it is copied from.
#
# It is not a filter_add_test_suite: it asserts on a document rather than on the library's numbers,
# so there is no executable and no case list. The comparison itself is in
# test/checkReadmeExample.cmake, which runs as a script under cmake -P.
#
# LABELS "docs" so that "ctest -L docs" is the documentation checks and "ctest -LE docs" is
# everything that does not depend on a document being written yet.
#
# THIS TEST IS RED UNTIL THE README LANDS, and that is the point: ctest exits 0 on a test that was
# never registered, so a check that waited for its input to appear would be indistinguishable from
# one nobody wrote. It fails naming the file and the two markers it is looking for.
add_test(NAME docs.readmeExample
         COMMAND ${CMAKE_COMMAND}
                 -D "readme=${PROJECT_SOURCE_DIR}/README.md"
                 -D "example=${PROJECT_SOURCE_DIR}/examples/lowPassDesignAndApply.cpp"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/checkReadmeExample.cmake")
set_tests_properties(docs.readmeExample PROPERTIES LABELS "docs")
