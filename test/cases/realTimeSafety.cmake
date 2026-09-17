filter_add_test_suite(testRealTimeSafety
    SOURCES testRealTimeSafety.cpp
    CASES   filterDoesNotAllocate
            stateSpaceFilterDoesNotAllocate
            setupDoesAllocate)
