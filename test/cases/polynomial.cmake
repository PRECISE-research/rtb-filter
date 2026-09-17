filter_add_test_suite(testPolynomial
    SOURCES testPolynomial.cpp
    CASES   evaluateMatchesNumpy
            evaluateIsHorner
            evaluateConstantPolynomial
            evaluateAtZero
            rejectsEmptyCoefficients
            getCoefficientOutOfRangeThrows
            multiplyMatchesConvolve
            multiplyByZeroPolynomial
            addIsCommutative
            addToNegation
            streamsEveryCoefficient
            trimsTrailingZeros
            keepsPastedMatlabCoefficients
            zerosFactory
            followsTheRuleOfZero)
