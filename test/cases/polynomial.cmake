filter_add_test_suite(testPolynomial
    SOURCES testPolynomial.cpp
    CASES   evaluateMatchesNumpy
            evaluateIsHorner
            evaluateConstantPolynomial
            evaluateAtZero)
