filter_add_test_suite(testTransferFunction
    SOURCES testTransferFunction.cpp
    CASES   rejectsZeroLeadingDenominator
            rejectsTinyLeadingDenominator
            rejectsNonFiniteCoefficients
            normalisesToA0
            multiplyPropagatesSamplingFrequency
            multiplyRejectsMismatchedSamplingFrequency
            responseMatchesScipyReal
            responseMatchesScipyComplex
            getBodeThrowsWithoutSamplingFrequency
            gainIsFlooredAtTransmissionZero
            realCoefficientAccess
            constAccessorsCompile)
