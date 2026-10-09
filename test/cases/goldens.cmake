filter_add_test_suite(testGoldens
    SOURCES testGoldens.cpp
    CASES   arraySizesAreConsistent
            responseGridIsMonotonic
            lowPassDesignsHaveUnitDcGain
            highPassDesignsHaveZeroDcGain
            allDesignSectionsAreStable
            designEdgeGainsAreMinusThreeDecibels
            legacyCascadeGainMatchesSectionCount
            stateSpaceResponsesArePlausible
            combNullsAreAtTheHarmonics
            polynomialProductsMatchTheirFactors
            filteringInputsMatchTheSignalHelpers
            frequencyResponseCounterExampleIsAsymmetric)
