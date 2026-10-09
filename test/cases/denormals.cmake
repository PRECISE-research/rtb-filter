filter_add_test_suite(testDenormals
    SOURCES testDenormals.cpp
    CASES   subnormalArithmeticIsFlushed
            modeIsRestoredAfterTheScope
            biquadOnlyChangesInTheSubnormalRange)
