filter_add_test_suite(testFiltfilt
    SOURCES testFiltfilt.cpp
    CASES   matchesScipySosFiltFilt
            defaultPadLengthMatchesScipy
            matchesScipyUnderEveryPadMode
            constantInputIsExact
            rampErrorMatchesDocumentedTable
            filtfiltDoesNotDisturbStreamingState
            rejectsSignalShorterThanPad)
