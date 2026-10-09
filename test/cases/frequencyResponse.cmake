filter_add_test_suite(testFrequencyResponse
    SOURCES testFrequencyResponse.cpp
    CASES   freqzMatchesScipySos
            freqzMatchesScipyTransferFunction
            logSpacedGridCoversThePassband
            linearSpacingIsUniform
            gainFloor
            cascadeResponseIsTheProductOfSections
            groupDelayAtDcMatchesFormula
            groupDelayIsACentralDifference
            phaseIsUnwrapped
            phaseIsUnavailableBelowTheGainFloor
            measuredResponseMatchesFreqz
            floatAgreesWithDouble
            streamsTheResponse
            responseAtHzIsPeriodicAndConjugateSymmetric
            rejectsBadGrid
            rejectsMissingSamplingFrequency
            rejectsNonFiniteCoefficients
            rejectsBadGroupDelayRequest)
