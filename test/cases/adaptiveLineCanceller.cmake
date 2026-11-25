filter_add_test_suite(testAdaptiveLineCanceller
    SOURCES testAdaptiveLineCanceller.cpp
    CASES   matchesEquivalentNotch
            bandwidthMatchesFormula
            cancelsMultipleHarmonics
            recoversAmplitudeAndPhase
            cancelsAnyFundamental
            driftingFundamentalIsStillCancelled
            leakageBiasesTheWeightsLow
            blockProcessMatchesSampleLoop
            resetAndReconfigureRestartTheState
            phaseWrapsWithoutDrift
            holdsLastOutputOnNonFiniteInput
            rejectsStepSizeOutOfRange
            rejectsHarmonicAboveNyquist
            rejectsInvalidParameters
            rejectsInvalidHelperArguments
            floatAgreesWithDouble
            streamsBothTypes
            movedFromCancellerPassesInputThrough)
