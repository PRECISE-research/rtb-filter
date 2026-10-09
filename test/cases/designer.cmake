filter_add_test_suite(testDesigner
    SOURCES testDesigner.cpp
    CASES   lowPassMatchesScipy
            gainAtCutoffIsMinusThreeDb
            oddOrdersAreSupported
            allSectionsAreStable
            passbandIsMaximallyFlat
            floatDesignsAreUsable
            rejectsZeroOrder
            rejectsNonPositiveCutoff
            rejectsCutoffAtOrAboveNyquist
            rejectsNonPositiveSampleRate
            butterIsATrueNthOrderButterworth
            highPassMatchesScipy
            bandPassMatchesScipy
            bandStopMatchesScipy
            bandEdgesAreMinusThreeDb
            oddPrototypeOrderKeepsBothRealPoleRoots
            responseSelectorDesignsAllFour
            rejectsInvertedBand
            notchMatchesAnalytic
            harmonicNotchBankPreservesDc
            harmonicNotchBankAcceptsNonIntegerFundamental
            multiPassCorrection
            zeroLagDesignHitsMinusThreeDb
            dcGroupDelayFormula
            cascadedMatchesLegacyGain)
