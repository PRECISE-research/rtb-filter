# Every relative link in the documentation points at a file that exists.
#
#   cmake -D docRoot=<repository root> -P checkDocLinks.cmake
#
# External links are NOT checked: a test that reaches the network fails in every offline build.

if(NOT DEFINED docRoot)
    message(FATAL_ERROR "checkDocLinks: docRoot must be defined, e.g. -D docRoot=<repository root>")
endif()

set(documents "${docRoot}/README.md" "${docRoot}/CHANGELOG.md")
file(GLOB_RECURSE docPages "${docRoot}/doc/*.md")
list(APPEND documents ${docPages})
list(SORT documents)

set(brokenLinks "")
set(linksChecked 0)

foreach(document IN LISTS documents)
    if(NOT EXISTS "${document}")
        list(APPEND brokenLinks "${document} (the document itself is missing)")
        continue()
    endif()
    get_filename_component(documentDirectory "${document}" DIRECTORY)
    file(RELATIVE_PATH documentName "${docRoot}" "${document}")
    file(READ "${document}" documentText)

    # The "]" becomes a marker first, because a list element that STARTS with "]" does not split
    # on the semicolons around it. The patterns are bracket arguments: a quoted one rejects "\]".
    string(REPLACE "](" "@LINK@(" markedText "${documentText}")
    string(REGEX MATCHALL [=[@LINK@\([^)]+\)]=] links "${markedText}")
    foreach(link IN LISTS links)
        string(REGEX REPLACE [=[^@LINK@\((.*)\)$]=] [[\1]] target "${link}")
        if(target MATCHES "^(https?|mailto|ftp):" OR target MATCHES "^#")
            continue()
        endif()
        string(REGEX REPLACE "#.*$" "" targetPath "${target}")
        if(targetPath STREQUAL "")
            continue()
        endif()
        math(EXPR linksChecked "${linksChecked} + 1")
        # Fenced code blocks are read too, so a page illustrating a broken link must avoid "](".
        if(NOT EXISTS "${documentDirectory}/${targetPath}")
            list(APPEND brokenLinks "${documentName} -> ${target}")
        endif()
    endforeach()
endforeach()

# Nothing to check is a failure of this test rather than a clean bill of health.
if(linksChecked EQUAL 0)
    message(FATAL_ERROR "checkDocLinks: no internal links were found under ${docRoot}")
endif()

if(brokenLinks)
    list(JOIN brokenLinks "\n    " brokenText)
    list(LENGTH brokenLinks brokenCount)
    message(FATAL_ERROR
            "checkDocLinks: ${brokenCount} of ${linksChecked} internal links do not resolve:\n"
            "    ${brokenText}")
endif()

message(STATUS "checkDocLinks: ${linksChecked} internal links resolve")
