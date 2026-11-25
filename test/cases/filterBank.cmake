filter_add_test_suite(testFilterBank
    SOURCES testFilterBank.cpp
    CASES   bankMatchesIndependentFilters
            resetPerChannel
            processFrameIsInPlaceSafe
            channelCountChangeResetsState
            nonFiniteInputIsHeldPerChannel
            rejectsBadSetUp
            bothTypesAndStreams
            movedFromBankHasNoChannels)
