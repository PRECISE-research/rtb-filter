filter_add_test_suite(testVersion
    SOURCES testVersion.cpp
    CASES   macrosAgreeWithTheConstants
            combinedVersionEncodesTheComponents
            versionStringSpellsTheComponents
            projectVersionMatchesTheHeader)

# On this test target only: a definition on the library would reach every consumer.
target_compile_definitions(testVersion PRIVATE
                           FILTER_TEST_PROJECT_VERSION="${PROJECT_VERSION}"
                           FILTER_TEST_PROJECT_VERSION_MAJOR=${PROJECT_VERSION_MAJOR}
                           FILTER_TEST_PROJECT_VERSION_MINOR=${PROJECT_VERSION_MINOR}
                           FILTER_TEST_PROJECT_VERSION_PATCH=${PROJECT_VERSION_PATCH})
