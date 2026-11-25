filter_add_test_suite(testCombFilter
    SOURCES testCombFilter.cpp
    CASES   responseMatchesClosedForm
            measuredResponseMatchesClosedForm
            notchingFeedbackKillsHarmonics
            peakingPassesHarmonics
            notchBandwidthMatchesFormula
            feedforwardIsLinearPhase
            notchingRemovesDc
            poleRadiusIsStable
            cancelsSyntheticMains
            rejectsNonIntegerDelay
            rejectsFeedbackOutOfRange
            rejectsBadDesign
            holdsLastOutputOnNonFiniteInput
            processDoesNotResetState
            processIsInPlaceSafe
            floatAgreesWithDouble
            streamsBothTypes
            defaultFilterIsUsable
            movedFromFilterPassesInputThrough)
