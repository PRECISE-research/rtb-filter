filter_add_test_suite(testInstantiation
    SOURCES testInstantiation.cpp
    CASES   instantiatesForDouble
            instantiatesForFloat
            streamsEveryType
            rejectsNonFloatingPointTypes)
