# filter_check_header_list(<directory> <listed files>
#                          [UMBRELLA <header> [NOT_IN_UMBRELLA <listed headers>]])
#
# Fails the configure when the header lists in lib/CMakeLists.txt and the include directory
# disagree: a header on disk that nobody listed compiles in the build tree and is absent from the
# install tree, so the package is broken only for consumers and only after it ships. UMBRELLA is
# checked against the same list, minus NOT_IN_UMBRELLA and itself, and <listed files> are paths
# relative to the calling directory.
function(filter_check_header_list directory listed)
    cmake_parse_arguments(PARSE_ARGV 2 arg "" "UMBRELLA" "NOT_IN_UMBRELLA")
    if(arg_UNPARSED_ARGUMENTS)
        message(FATAL_ERROR "filter_check_header_list: unexpected ${arg_UNPARSED_ARGUMENTS}")
    endif()
    if(arg_NOT_IN_UMBRELLA AND NOT arg_UMBRELLA)
        message(FATAL_ERROR "filter_check_header_list: NOT_IN_UMBRELLA without UMBRELLA")
    endif()
    if(NOT IS_DIRECTORY "${directory}")
        message(FATAL_ERROR "filter_check_header_list: \"${directory}\" is not a directory")
    endif()

    # CONFIGURE_DEPENDS, or the check fires on whichever later configure comes first.
    file(GLOB onDisk CONFIGURE_DEPENDS "${directory}/*.h" "${directory}/*.tpp")
    if(NOT onDisk)
        message(FATAL_ERROR "filter_check_header_list: no .h or .tpp files in \"${directory}\", "
                            "so this check would pass by having nothing to compare")
    endif()

    set(listedAbsolute)
    foreach(entry IN LISTS listed)
        get_filename_component(entryAbsolute "${entry}" ABSOLUTE BASE_DIR "${CMAKE_CURRENT_SOURCE_DIR}")
        list(APPEND listedAbsolute "${entryAbsolute}")
    endforeach()

    set(unlisted "${onDisk}")
    list(REMOVE_ITEM unlisted ${listedAbsolute})
    set(missing "${listedAbsolute}")
    list(REMOVE_ITEM missing ${onDisk})

    # A file listed twice shows up in neither difference above: set subtraction does not count.
    set(duplicated)
    set(seen)
    foreach(entry IN LISTS listedAbsolute)
        if("${entry}" IN_LIST seen)
            list(APPEND duplicated "${entry}")
        else()
            list(APPEND seen "${entry}")
        endif()
    endforeach()
    list(REMOVE_DUPLICATES duplicated)

    set(complaint "")
    filter_append_header_complaint(complaint "on disk but not in the header lists" "${unlisted}")
    filter_append_header_complaint(complaint "in the header lists but not on disk" "${missing}")
    filter_append_header_complaint(complaint "listed more than once" "${duplicated}")
    if(NOT complaint STREQUAL "")
        message(FATAL_ERROR
                "Filter: the header lists and ${directory} disagree.${complaint}\n"
                "Filter_HEADERS and Filter_TEMPLATE_IMPLEMENTATION in lib/CMakeLists.txt are what "
                "gets installed; the directory is what gets compiled.")
    endif()

    if(arg_UMBRELLA)
        filter_check_umbrella_header("${arg_UMBRELLA}" "${listed}" "${arg_NOT_IN_UMBRELLA}")
    endif()
endfunction()

# The umbrella drifts the same way with none of the symptoms. Its .tpp entries are skipped, and
# names are compared without their directory, which is how it spells its siblings.
function(filter_check_umbrella_header umbrella listed excluded)
    if(NOT EXISTS "${umbrella}")
        message(FATAL_ERROR "filter_check_umbrella_header: \"${umbrella}\" does not exist")
    endif()

    get_filename_component(umbrellaName "${umbrella}" NAME)
    set(excludedNames "${umbrellaName}")
    foreach(entry IN LISTS excluded)
        get_filename_component(entryName "${entry}" NAME)
        list(APPEND excludedNames "${entryName}")
    endforeach()

    set(expected)
    foreach(entry IN LISTS listed)
        get_filename_component(entryName "${entry}" NAME)
        if(entryName MATCHES "\\.h$" AND NOT entryName IN_LIST excludedNames)
            list(APPEND expected "${entryName}")
        endif()
    endforeach()
    if(NOT expected)
        message(FATAL_ERROR "filter_check_umbrella_header: nothing is expected in ${umbrellaName}, "
                            "so this check would pass by having nothing to compare")
    endif()

    file(STRINGS "${umbrella}" includeLines REGEX "^#include \"")
    set(included)
    foreach(line IN LISTS includeLines)
        string(REGEX REPLACE "^#include \"([^\"]+)\".*$" "\\1" includedPath "${line}")
        get_filename_component(includedName "${includedPath}" NAME)
        list(APPEND included "${includedName}")
    endforeach()

    set(missing "${expected}")
    if(included)
        list(REMOVE_ITEM missing ${included})
    endif()

    # A header the umbrella is told to leave out is reported on its own.
    set(reinstated)
    set(unexpected)
    foreach(name IN LISTS included)
        if(name IN_LIST excludedNames)
            list(APPEND reinstated "${name}")
        elseif(NOT name IN_LIST expected)
            list(APPEND unexpected "${name}")
        endif()
    endforeach()

    set(complaint "")
    filter_append_header_complaint(complaint "public headers missing from ${umbrellaName}"
                                   "${missing}")
    filter_append_header_complaint(complaint "included by ${umbrellaName} but not a public header"
                                   "${unexpected}")
    filter_append_header_complaint(complaint "included by ${umbrellaName}, which leaves them out"
                                   "${reinstated}")
    if(NOT complaint STREQUAL "")
        list(JOIN excludedNames ", " excludedText)
        message(FATAL_ERROR
                "Filter: ${umbrella} and the header lists disagree.${complaint}\n"
                "The umbrella is every public header in Filter_HEADERS except ${excludedText}.")
    endif()
endfunction()

# One section of the diagnostic, appended to <out> only when <files> is non-empty.
function(filter_append_header_complaint out heading files)
    if(NOT files)
        return()
    endif()
    set(text "${${out}}\n  ${heading}:")
    foreach(file IN LISTS files)
        get_filename_component(name "${file}" NAME)
        string(APPEND text "\n    ${name}")
    endforeach()
    set(${out} "${text}" PARENT_SCOPE)
endfunction()
