filter_add_test_suite(testBiquad
    SOURCES testBiquad.cpp
    CASES   impulseResponseMatchesScipy
            stepResponseMatchesScipy
            noiseResponseMatchesScipy
            steadyStateInitMatchesScipyZi
            processMatchesSampleLoop
            responseMatchesScipyGrid
            floatAgreesWithDouble
            setCoefficientsKeepsTheState)
