filter_add_test_suite(testStateSpaceFilter
    SOURCES testStateSpaceFilter.cpp
    CASES   legacyModeReproducesPreOneZero
            legacyModeRejectsPrewarp
            rejectsBadCutoff
            deprecatedEntryPointsUseTheStoredParameters)
