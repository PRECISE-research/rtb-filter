filter_add_test_suite(testTypes
    SOURCES testTypes.cpp
    CASES   goldenDesignsAreStable
            detectsUnstableSections
            firstOrderSections
            streamsBothTypes)
