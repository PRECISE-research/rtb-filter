filter_add_test_suite(testPolynomial
    SOURCES testPolynomial.cpp
    CASES   evaluateMatchesNumpy
            evaluateIsHorner
            evaluateConstantPolynomial
            evaluateAtZero
            rejectsEmptyCoefficients
            multiplyMatchesConvolve
            multiplyByZeroPolynomial
            streamsEveryCoefficient
            trimsTrailingZeros
            keepsPastedMatlabCoefficients)
