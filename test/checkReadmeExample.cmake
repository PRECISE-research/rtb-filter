# The README's quickstart is a file under examples/, and this script is what keeps it that way: it
# lifts the code fence out of README.md and compares it with the file, character for character,
# from the first line that is not the licence banner.
#
# A README example that is a paraphrase of a file nobody compiles is the one piece of documentation
# that is certain to rot, because nothing reads it and nothing builds it. Here the fence IS the
# file: it compiles under /W4 and -Wall like everything else in examples/, it runs as an
# example.<name> test, and it asserts its own answer. The only thing left to go wrong is
# the copy, and that is what this checks.
#
#   cmake -D readme=<path> -D example=<path> -P checkReadmeExample.cmake
#
# It reports by exiting non-zero with a message naming what is wrong, so it is registered as an
# ordinary CTest test rather than reading as a configure-time check.

if(NOT DEFINED readme OR NOT DEFINED example)
    message(FATAL_ERROR "checkReadmeExample: needs -D readme=<path to README.md> and "
                        "-D example=<path to the example>")
endif()

# The opening marker names the file, so a README that quotes a different example than the test
# was pointed at fails loudly instead of matching by accident.
get_filename_component(exampleName "${example}" NAME)
set(beginMarker "<!-- example: examples/${exampleName} -->")
set(endMarker "<!-- end example -->")

# What a person has to write in the README for this to pass, quoted in every diagnostic below
# because a failure here is read by whoever is editing the README and not by whoever wrote this.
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
# .gitattributes checks every file out with LF on every platform, so this only matters for a tree
# that was written without it. Stripping the CRs is what keeps the comparison from reporting a
# difference that no reader of either file could see.
string(REPLACE "\r\n" "\n" readmeText "${readmeText}")
string(REPLACE "\r\n" "\n" exampleText "${exampleText}")

# The fence carries the code and not the licence. Every source file in this tree opens with the
# same fourteen-line Apache banner, and fourteen lines of licence is not what a reader who came for
# a thirty-second example should meet first -- so a leading /* ... */ block, and the blank lines
# after it, are dropped from what the fence has to match. It is dropped HERE and not by keeping the
# banner out of the example, because the example is a source file of this project like any other.
# Only a block comment that starts the file counts, and only as far as its first "*/": a greedy
# regex would run to the last one in the file.
string(FIND "${exampleText}" "*/" bannerEndsAt)
set(bannerLineCount 0)
if(exampleText MATCHES "^/\\*" AND NOT bannerEndsAt EQUAL -1)
    math(EXPR afterBanner "${bannerEndsAt} + 2")
    string(SUBSTRING "${exampleText}" ${afterBanner} -1 afterBannerText)
    string(REGEX REPLACE "^[ \t]*\n+" "" strippedText "${afterBannerText}")
    # How many lines went with it, so that the line number a mismatch reports below is still a line
    # number in the FILE, which is what whoever has to fix it is looking at.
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

# The fence, with or without a language tag. CMake's regex is greedy and has no lazy form, so the
# closing ``` this matches is the LAST one before the end marker, which is the right one as long as
# the markers hold a single fence -- which is what they are for.
if(NOT betweenMarkers MATCHES "\n```[A-Za-z0-9+#.-]*\n(.*)\n```")
    message(FATAL_ERROR "checkReadmeExample: no fenced code block between the markers in ${readme}."
                        " The example is expected to be written as:${shape}")
endif()
# The final newline the fence's closing line consumed. A source file ends with one and the fence
# does not carry it separately.
set(fenced "${CMAKE_MATCH_1}\n")

if(fenced STREQUAL exampleText)
    message(STATUS "checkReadmeExample: the README fence is ${example}")
    return()
endif()

# Which character first differs, and which line that is on. A character offset rather than a line
# list because a line of C++ is full of semicolons and CMake would read a list of them as one list
# of fragments.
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

# What is left of that line on each side. By FIND rather than by a regex, because the remainder is
# empty whenever the difference is the end of a line -- a line deleted from the fence is exactly
# that case -- and string(REGEX MATCH) makes an empty match an error rather than an empty result.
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
