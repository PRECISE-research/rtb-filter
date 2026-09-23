# Lifts the code fence out of README.md and compares it with the example file, character for
# character, from the first line that is not the licence banner.
#
#   cmake -D readme=<path> -D example=<path> -P checkReadmeExample.cmake

if(NOT DEFINED readme OR NOT DEFINED example)
    message(FATAL_ERROR "checkReadmeExample: needs -D readme=<path to README.md> and "
                        "-D example=<path to the example>")
endif()

# The opening marker names the file, so a README quoting a different example fails loudly.
get_filename_component(exampleName "${example}" NAME)
set(beginMarker "<!-- example: examples/${exampleName} -->")
set(endMarker "<!-- end example -->")

# Quoted in every diagnostic below, which is read by whoever is editing the README.
set(shape "\n  ${beginMarker}\n  ```cpp\n  <${example}, without its licence banner>\n  ```\n  ${endMarker}\n")

if(NOT EXISTS "${example}")
    message(FATAL_ERROR "checkReadmeExample: ${example} does not exist")
endif()
if(NOT EXISTS "${readme}")
    message(FATAL_ERROR "checkReadmeExample: ${readme} does not exist, so there is no README "
                        "example to check. It is expected to carry:${shape}")
endif()

file(READ "${readme}" readmeText)
file(READ "${example}" exampleText)
# Only for a tree checked out without .gitattributes: a difference no reader could see.
string(REPLACE "\r\n" "\n" readmeText "${readmeText}")
string(REPLACE "\r\n" "\n" exampleText "${exampleText}")

# The fence carries the code and not the licence banner, so a leading /* ... */ block and the blank
# lines after it are dropped, only as far as its first "*/": a greedy regex would run to the last.
string(FIND "${exampleText}" "*/" bannerEndsAt)
set(bannerLineCount 0)
if(exampleText MATCHES "^/\\*" AND NOT bannerEndsAt EQUAL -1)
    math(EXPR afterBanner "${bannerEndsAt} + 2")
    string(SUBSTRING "${exampleText}" ${afterBanner} -1 afterBannerText)
    string(REGEX REPLACE "^[ \t]*\n+" "" strippedText "${afterBannerText}")
    # So that the line number a mismatch reports below is still a line number in the FILE.
    string(LENGTH "${exampleText}" wholeLength)
    string(LENGTH "${strippedText}" strippedLength)
    math(EXPR droppedLength "${wholeLength} - ${strippedLength}")
    string(SUBSTRING "${exampleText}" 0 ${droppedLength} droppedText)
    string(REGEX MATCHALL "\n" droppedNewlines "${droppedText}")
    list(LENGTH droppedNewlines bannerLineCount)
    set(exampleText "${strippedText}")
endif()

string(FIND "${readmeText}" "${beginMarker}" beginAt)
if(beginAt EQUAL -1)
    message(FATAL_ERROR "checkReadmeExample: ${readme} does not contain the opening marker\n"
                        "  ${beginMarker}\nThe example is expected to be written as:${shape}")
endif()
string(FIND "${readmeText}" "${endMarker}" endAt)
if(endAt EQUAL -1)
    message(FATAL_ERROR "checkReadmeExample: ${readme} contains the opening marker but not the "
                        "closing one\n  ${endMarker}\nThe example is expected to be written "
                        "as:${shape}")
endif()
if(endAt LESS beginAt)
    message(FATAL_ERROR "checkReadmeExample: in ${readme} the closing marker ${endMarker} comes "
                        "before the opening marker ${beginMarker}")
endif()

string(LENGTH "${beginMarker}" beginMarkerLength)
math(EXPR bodyAt "${beginAt} + ${beginMarkerLength}")
math(EXPR bodyLength "${endAt} - ${bodyAt}")
string(SUBSTRING "${readmeText}" ${bodyAt} ${bodyLength} betweenMarkers)

# CMake's regex is greedy, so the closing ``` this matches is the last before the end marker.
if(NOT betweenMarkers MATCHES "\n```[A-Za-z0-9+#.-]*\n(.*)\n```")
    message(FATAL_ERROR "checkReadmeExample: no fenced code block between the markers in ${readme}."
                        " The example is expected to be written as:${shape}")
endif()
# The final newline the fence's closing line consumed.
set(fenced "${CMAKE_MATCH_1}\n")

if(fenced STREQUAL exampleText)
    message(STATUS "checkReadmeExample: the README fence is ${example}")
    return()
endif()

# A character offset rather than a line list, because CMake would read a line of C++ as a list.
string(LENGTH "${fenced}" fencedLength)
string(LENGTH "${exampleText}" exampleLength)
set(shorter ${fencedLength})
if(exampleLength LESS shorter)
    set(shorter ${exampleLength})
endif()
set(firstDifference ${shorter})
foreach(offset RANGE 0 ${shorter})
    if(offset EQUAL shorter)
        break()
    endif()
    string(SUBSTRING "${fenced}" ${offset} 1 fencedCharacter)
    string(SUBSTRING "${exampleText}" ${offset} 1 exampleCharacter)
    if(NOT fencedCharacter STREQUAL exampleCharacter)
        set(firstDifference ${offset})
        break()
    endif()
endforeach()

string(SUBSTRING "${exampleText}" 0 ${firstDifference} prefix)
string(REGEX MATCHALL "\n" prefixNewlines "${prefix}")
list(LENGTH prefixNewlines prefixLineCount)
math(EXPR lineNumber "${prefixLineCount} + 1 + ${bannerLineCount}")

math(EXPR fencedTailLength "${fencedLength} - ${firstDifference}")
math(EXPR exampleTailLength "${exampleLength} - ${firstDifference}")
string(SUBSTRING "${fenced}" ${firstDifference} ${fencedTailLength} fencedTail)
string(SUBSTRING "${exampleText}" ${firstDifference} ${exampleTailLength} exampleTail)

# By FIND: string(REGEX MATCH) makes an empty match an error rather than an empty result.
foreach(side fenced example)
    set(tail "${${side}Tail}")
    string(FIND "${tail}" "\n" newlineAt)
    if(newlineAt EQUAL -1)
        set(restOfLine "${tail}")
    else()
        string(SUBSTRING "${tail}" 0 ${newlineAt} restOfLine)
    endif()
    if(restOfLine STREQUAL "")
        set(restOfLine "(nothing: the line ends here)")
    endif()
    set(${side}RestOfLine "${restOfLine}")
endforeach()

message(FATAL_ERROR
        "checkReadmeExample: the fence in ${readme} is not ${example}. They are ${fencedLength} and "
        "${exampleLength} characters and first differ at line ${lineNumber} of the example, where "
        "the README has\n  ${fencedRestOfLine}\nand the file has\n  ${exampleRestOfLine}\n"
        "Copy the file into the fence; it is the file that is compiled and tested.")
