filter_add_test_suite(testTransferFunction
    SOURCES testTransferFunction.cpp
    CASES   rejectsZeroLeadingDenominator
            rejectsTinyLeadingDenominator
            rejectsNonFiniteCoefficients
            multiplyPropagatesSamplingFrequency
            multiplyRejectsMismatchedSamplingFrequency
            responseMatchesScipyReal
            responseMatchesScipyComplex
            getBodeThrowsWithoutSamplingFrequency
            gainIsFlooredAtTransmissionZero
            realCoefficientAccess
            constAccessorsCompile)
