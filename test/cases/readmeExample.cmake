# Red until the README lands, and that is the point: ctest exits 0 on a test that was never
# registered, so a check that waited for its input would be indistinguishable from one nobody wrote.
add_test(NAME docs.readmeExample
         COMMAND ${CMAKE_COMMAND}
                 -D "readme=${PROJECT_SOURCE_DIR}/README.md"
                 -D "example=${PROJECT_SOURCE_DIR}/examples/quickstart.cpp"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/checkReadmeExample.cmake")
set_tests_properties(docs.readmeExample PROPERTIES LABELS "docs")
