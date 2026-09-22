filter_add_test_suite(testVersion
    SOURCES testVersion.cpp
    CASES   macrosAgreeWithTheConstants
            combinedVersionEncodesTheComponents
            versionStringSpellsTheComponents
            projectVersionMatchesTheHeader)

# What CMake made of lib/rtb/Filter/Version.h, handed to the one test that compares the two. On this
# target only: a definition on the library would reach every consumer, and a consumer has the header
# itself.
target_compile_definitions(testVersion PRIVATE
                           FILTER_TEST_PROJECT_VERSION="${PROJECT_VERSION}"
                           FILTER_TEST_PROJECT_VERSION_MAJOR=${PROJECT_VERSION_MAJOR}
                           FILTER_TEST_PROJECT_VERSION_MINOR=${PROJECT_VERSION_MINOR}
                           FILTER_TEST_PROJECT_VERSION_PATCH=${PROJECT_VERSION_PATCH})
