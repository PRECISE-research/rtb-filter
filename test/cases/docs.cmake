# The documentation's own test. Not a filter_add_test_suite: there is nothing to compile, and what it
# asserts is about the repository's files rather than about the library's numbers.
#
# It reads the source tree rather than anything the build produced, so it needs no fixture and runs in
# a few milliseconds.
add_test(NAME docs.links
         COMMAND ${CMAKE_COMMAND}
                 -D "docRoot=${PROJECT_SOURCE_DIR}"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/checkDocLinks.cmake")
set_tests_properties(docs.links PROPERTIES LABELS "docs")
