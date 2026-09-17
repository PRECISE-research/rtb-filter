filter_add_test_suite(testStateSpaceFilter
    SOURCES testStateSpaceFilter.cpp
    CASES   legacyModeReproducesPreOneZero
            legacyModeRejectsPrewarp
            rejectsBadCutoff
            correctedModeMatchesTheReplica
            cutoffIsMinusThreeDbAtF0
            polesAreButterworth
            dcGroupDelayMatchesPublishedValue
            derivativesMatchAnalyticResponse
            duplicateTimestampIsANoOp
            prewarpMakesCutoffExact
            gapLongerThanHalfACutoffPeriodReseeds
            resetStateHonoursItsArguments
            filterTimeStepIsAPeerOfFilter
            outOfOrderResetPolicy
            outOfOrderIgnorePolicy
            outOfOrderThrowPolicy
            nonFiniteInputIsHeld
            processMatchesTheSampleLoop
            nonUniformTimestampsAgreeWithUniform
            cutoffChangeMidStreamIsContinuous
            epochSizedTimestampsWork
            deprecatedEntryPointsUseTheStoredParameters)
