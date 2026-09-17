filter_add_test_suite(testCheckHelpers
    SOURCES testCheckHelpers.cpp
    CASES   checkReportsATrueCondition
            checkReportsAFalseCondition
            checkCloseAcceptsWithinTolerance
            checkCloseRejectsOutsideTolerance
            checkCloseRejectsNotANumber
            checkClosePrintsSeventeenDigits
            checkCloseRelScalesWithMagnitude
            checkThrowsAcceptsTheNamedPhrase
            checkThrowsRejectsAWrongPhrase
            checkThrowsRejectsANonThrowingCallable
            checkThrowsDoesNotCatchOtherExceptionTypes)
