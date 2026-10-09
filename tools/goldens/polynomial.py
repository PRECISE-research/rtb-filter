"""numpy.polyval and numpy.convolve on fixed-seed complex polynomials.

Both oracles are numpy's. They are what the library's polynomial evaluation and product are checked
against, so they must not come from the library itself.
"""

import numpy

from . import grid
from . import writer

headerName = "Polynomial.h"

caseCount = 20
minimumDegree = 1
maximumDegree = 8


def generate():
    rng = numpy.random.default_rng(grid.polynomialSeed)

    pieces = []
    pieces.append(writer.emitComment(
        "Coefficients are stored ascending, constant term first, the way the library stores them,\n"
        "and each complex number is a real, imaginary pair. value is numpy.polyval of the same\n"
        "polynomial at point."))
    pieces.append("""    struct EvaluationCase {
        const double* coefficients;
        std::size_t coefficientCount;
        double pointReal;
        double pointImaginary;
        double valueReal;
        double valueImaginary;
    };
""")
    rows = []
    for index in range(caseCount):
        degree = int(rng.integers(minimumDegree, maximumDegree + 1))
        coefficients = rng.standard_normal(degree + 1) + 1j * rng.standard_normal(degree + 1)
        point = complex(rng.standard_normal(), rng.standard_normal())
        # numpy.polyval wants the highest power first; the library stores the lowest first.
        value = numpy.polyval(coefficients[::-1], point)
        pieces.append(writer.emitComplexArray("evaluation%dCoefficients" % index, coefficients))
        rows.append("        { evaluation%dCoefficients, %d, %s, %s, %s, %s },"
                    % (index, len(coefficients), writer.formatDouble(point.real),
                       writer.formatDouble(point.imag), writer.formatDouble(value.real),
                       writer.formatDouble(value.imag)))
    pieces.append("")
    pieces.append(writer.emitSizeConstant("evaluationCaseCount", len(rows)))
    pieces.append("    inline constexpr EvaluationCase evaluationCases[]{")
    pieces.extend(rows)
    pieces.append("    };")
    pieces.append("")

    pieces.append(writer.emitComment(
        "numpy.convolve of two ascending complex coefficient vectors, which is the polynomial\n"
        "product. The product size is always firstCount + secondCount - 1."))
    pieces.append("""    struct ProductCase {
        const double* first;
        std::size_t firstCount;
        const double* second;
        std::size_t secondCount;
        const double* product;
        std::size_t productCount;
    };
""")
    rows = []
    for index in range(caseCount):
        firstDegree = int(rng.integers(minimumDegree, maximumDegree + 1))
        secondDegree = int(rng.integers(minimumDegree, maximumDegree + 1))
        first = rng.standard_normal(firstDegree + 1) + 1j * rng.standard_normal(firstDegree + 1)
        second = rng.standard_normal(secondDegree + 1) + 1j * rng.standard_normal(secondDegree + 1)
        product = numpy.convolve(first, second)
        pieces.append(writer.emitComplexArray("product%dFirst" % index, first))
        pieces.append(writer.emitComplexArray("product%dSecond" % index, second))
        pieces.append(writer.emitComplexArray("product%dResult" % index, product))
        rows.append("        { product%dFirst, %d, product%dSecond, %d, product%dResult, %d },"
                    % (index, len(first), index, len(second), index, len(product)))
    pieces.append("")
    pieces.append(writer.emitSizeConstant("productCaseCount", len(rows)))
    pieces.append("    inline constexpr ProductCase productCases[]{")
    pieces.extend(rows)
    pieces.append("    };")

    return writer.emitHeader(
        guardName="goldens_Polynomial_h",
        moduleName="polynomial",
        description="numpy.polyval and numpy.convolve on fixed-seed complex polynomials.",
        includes=["<cstddef>"],
        body="\n".join(pieces))
