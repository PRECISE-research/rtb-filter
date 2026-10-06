filter_add_test_suite(testTensor TORCH
    SOURCES testTensor.cpp
    CASES   instantiatesForTensor
            convertsADesignBitForBit
            rejectsInvalidTensorParameters
            matchesScipyOnEveryGolden
            matchesDoubleBitForBit
            perChannelCoefficientsBroadcast
            steadyStateMatchesDoubleAndScipyZi
            holdsNonFiniteElementwise
            refusesAnotherLayout
            refusesCoefficientsThatGrowTheSample
            floatTensorMatchesFloat
            biquadMatchesDoubleBitForBit
            streamsTensorFilters
            filtfiltMatchesScipyAndDouble
            filtfiltDoesNotDisturbStreamingState
            gradientIsTheImpulseResponse
            gradientsMatchCentralDifferences
            nonFiniteInputNeverReachesTheGradient)
