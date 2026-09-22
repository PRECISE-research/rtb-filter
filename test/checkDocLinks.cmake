# Every relative link in the documentation points at a file that exists.
#
# Run as a script, not included: cmake -D docRoot=<repository root> -P checkDocLinks.cmake
#
# A CMake script rather than Python, because the suite is meant to run without a Python interpreter --
# the goldens are committed as headers for the same reason -- and a broken cross-reference is exactly
# the kind of rot that a document nobody rebuilds accumulates silently.
#
# External links are NOT checked. A test that reaches the network fails for reasons that have nothing
# to do with this repository, and it would fail in every offline build.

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

    # A markdown inline link is "](target)", and the target runs to the closing parenthesis. The "]"
    # becomes a marker first, because a CMake list element that STARTS with "]" does not split on the
    # semicolons around it -- measured on CMake 3.26.3, set(y "](a);](b)") is one element, so a
    # MATCHALL that kept the bracket handed the whole file back as a single link.
    #
    # The two patterns are bracket arguments so that they reach the matcher as written: in a quoted
    # argument CMake reads "\r" and "\n" as escapes of its own and rejects "\]" outright.
    string(REPLACE "](" "@LINK@(" markedText "${documentText}")
    string(REGEX MATCHALL [=[@LINK@\([^)]+\)]=] links "${markedText}")
    foreach(link IN LISTS links)
        string(REGEX REPLACE [=[^@LINK@\((.*)\)$]=] [[\1]] target "${link}")
        # A URL is somebody else's to keep working, and a bare fragment names a heading in this file.
        if(target MATCHES "^(https?|mailto|ftp):" OR target MATCHES "^#")
            continue()
        endif()
        string(REGEX REPLACE "#.*$" "" targetPath "${target}")
        if(targetPath STREQUAL "")
            continue()
        endif()
        math(EXPR linksChecked "${linksChecked} + 1")
        # EXISTS is true of a directory as well as of a file, so a link to one -- [lib](../lib) --
        # resolves, which is the answer a reader following it would get.
        #
        # Links inside fenced code blocks are checked too, because this reads the text rather than
        # rendered markdown. That is coverage worth having, since a snippet is as able to name a
        # moved file as a sentence is; the cost is that a page illustrating a link that is MEANT to
        # be broken would fail here and would have to spell it without the "](".
        if(NOT EXISTS "${documentDirectory}/${targetPath}")
            list(APPEND brokenLinks "${documentName} -> ${target}")
        endif()
    endforeach()
endforeach()

# Nothing to check means the documents moved, the glob missed them, or the regex stopped matching.
# Any of those is a failure of this test rather than a clean bill of health.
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
