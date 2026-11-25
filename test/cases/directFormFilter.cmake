filter_add_test_suite(testDirectFormFilter
    SOURCES testDirectFormFilter.cpp
    CASES   impulseResponseMatchesScipy
            stepResponseMatchesScipy
            noiseResponseMatchesScipy
            firFilterIsExact
            singleTapFir
            acceptsRealComplexCoefficients
            rejectsComplexCoefficients
            rejectsNonFiniteCoefficients
            rejectsDegenerateTransferFunction
            processDoesNotResetState
            processIsInPlaceSafe
            chunkedProcessEqualsOnePass
            steadyStateInitReproducesAConstant
            passDefaultsToZeroState
            nonFiniteSeedFallsBackToRest
            linearityAndTimeInvariance
            holdsLastOutputOnNonFiniteInput
            floatAgreesWithDouble
            floatDivergesOnTheExpandedNotch
            movedFromFilterPassesInputThrough)
