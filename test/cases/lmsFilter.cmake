filter_add_test_suite(testLmsFilter
    SOURCES testLmsFilter.cpp
    CASES   nlmsIdentifiesAnFirSystem
            lmsIdentifiesAnFirSystem
            lmsDivergesAboveTheStepBound
            nlmsRejectsStepSizeOutOfRange
            rejectsBadParameters
            leakageShrinksTheWeights
            regularisationFloorsTheNlmsStep
            nlmsCancelsCorrelatedNoise
            powerRefreshKeepsTheRunningSumExact
            repairsAnOverflowedReferencePower
            warmStartFromSetWeights
            holdsLastOutputOnNonFiniteInput
            processMatchesSampleLoop
            resetStateReturnsToRest
            floatAgreesWithDouble
            streamsBothTypes)
