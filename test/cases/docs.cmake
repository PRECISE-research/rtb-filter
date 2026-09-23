add_test(NAME docs.links
         COMMAND ${CMAKE_COMMAND}
                 -D "docRoot=${PROJECT_SOURCE_DIR}"
                 -P "${CMAKE_CURRENT_SOURCE_DIR}/checkDocLinks.cmake")
set_tests_properties(docs.links PROPERTIES LABELS "docs")
