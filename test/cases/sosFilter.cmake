filter_add_test_suite(testSosFilter
    SOURCES testSosFilter.cpp
    CASES   impulseResponseMatchesScipy
            stepResponseMatchesScipy
            noiseResponseMatchesScipy
            stepConvergesToUnity
            steadyStateInitMatchesScipyZi
            processDoesNotResetState
            processIsInPlaceSafe
            passResetsState
            nonFiniteSeedFallsBackToRest
            rejectsEmptySections
            rejectsBadSampleRate
            rejectsNonFiniteCoefficients
            rejectsUnstableSection
            holdsLastOutputOnNonFiniteInput
            floatAgreesWithDouble
            toTransferFunctionRoundTrips
            streamsBothTypes)
