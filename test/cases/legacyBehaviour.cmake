filter_add_test_suite(testLegacyBehaviour
    SOURCES testLegacyBehaviour.cpp
    CASES   cascadeSizes
            cascadeGainAtCutoff
            cascadeMinusThreeDbPoints
            secondOrderMatchesScipy
            stateSpaceLegacyResponse
            expandedDirectFormLosesDcGain
            frequencyResponseSignConvention
            passStartsFromZeroState)
