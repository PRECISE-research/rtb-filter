/* -------------------------------------------------------------------------- *
 * Copyright (c) 2010-2016 C. Pizzolato, M. Reggiani                          *
 *                                                                            *
 * Licensed under the Apache License, Version 2.0 (the "License");            *
 * you may not use this file except in compliance with the License.           *
 * You may obtain a copy of the License at:                                   *
 * http://www.apache.org/licenses/LICENSE-2.0                                 *
 *                                                                            *
 * Unless required by applicable law or agreed to in writing, software        *
 * distributed under the License is distributed on an "AS IS" BASIS,          *
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.   *
 * See the License for the specific language governing permissions and        *
 * limitations under the License.                                             *
 * -------------------------------------------------------------------------- */

// Polynomial evaluation only. The rest of Polynomial's contract -- the non-empty invariant,
// trimming by magnitude, the rule of zero, the multiply and add goldens -- is asserted when those
// behaviours are fixed, one case per commit; a case written here now would have to assert today's
// defects and then be rewritten.
//
// The oracle is numpy, never the library: a golden taken from the code under test would only say
// that it has not changed, not that it is right.

#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <string>
#include <vector>

#include "rtb/Filter/Polynomial.h"
#include "support/Check.h"
#include "support/goldens/Polynomial.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    typedef std::complex<double> Complex;

    // The goldens store a complex vector as consecutive real, imaginary pairs.
    [[nodiscard]] std::vector<Complex> fromInterleaved(const double* values, std::size_t count) {
        std::vector<Complex> coefficients;
        coefficients.reserve(count);
        for (std::size_t i = 0; i < count; ++i)
            coefficients.push_back(Complex(values[2 * i], values[2 * i + 1]));
        return coefficients;
    }

    [[nodiscard]] std::string describe(Complex value) {
        std::ostringstream stream;
        stream << std::setprecision(std::numeric_limits<double>::max_digits10)
               << "(" << value.real() << ", " << value.imag() << ")";
        return stream.str();
    }

    // The answer is a point in the complex plane, so what matters is the distance between the two
    // points relative to the size of the answer. Asserting the real and the imaginary part
    // separately would demand fourteen digits of a component that is small only because its two
    // halves cancelled, which is a property of the number and not of the evaluation.
    [[nodiscard]] double relativeDistance(Complex got, Complex want) {
        const double scale = std::abs(want);
        return (scale > 0.0) ? std::abs(got - want) / scale : std::abs(got - want);
    }

    // What evaluateAt did before Horner's rule landed: one std::pow per term. It lives here as a
    // second, independent implementation, so that the comparison measures a disagreement between
    // two ways of computing the same sum rather than only that evaluateAt still returns yesterday's
    // number. It is deliberately never called at the origin, where it returns NaN on libstdc++.
    [[nodiscard]] Complex naivePowerSum(const std::vector<Complex>& coefficients, Complex point) {
        Complex sum{ 0 };
        for (std::size_t i = 0; i < coefficients.size(); ++i)
            sum += coefficients[i] * std::pow(point, static_cast<double>(i));
        return sum;
    }

    int runEvaluateMatchesNumpy() {
        bool failed{ false };
        // Twenty fixed-seed complex polynomials of degree 1 to 8, each at a fixed complex point,
        // against numpy.polyval. Worst measured relative distance is 2.6e-16 on MSVC 14.44 and the
        // same 2.6e-16 on GCC 11.4, so 1e-14 leaves about forty ulp of headroom: enough that a
        // libm difference between compilers cannot fire it, small enough that a real error will.
        for (std::size_t c = 0; c < goldens::evaluationCaseCount; ++c) {
            const goldens::EvaluationCase& golden = goldens::evaluationCases[c];
            const std::vector<Complex> coefficients(fromInterleaved(golden.coefficients, golden.coefficientCount));
            Polynomial<double> polynomial(coefficients);
            const std::string label = "case " + std::to_string(c) + ", degree "
                                    + std::to_string(golden.coefficientCount - 1);
            // None of these has a zero leading coefficient, so nothing should have been trimmed.
            // If it were, the polynomial being evaluated is not the one numpy was given.
            failed |= check(polynomial.getSize() == golden.coefficientCount,
                            label + ": every coefficient survived construction");
            const Complex got = polynomial.evaluateAt(Complex(golden.pointReal, golden.pointImaginary));
            const Complex want(golden.valueReal, golden.valueImaginary);
            failed |= checkClose(relativeDistance(got, want), 0.0, 1e-14,
                                 label + ": evaluateAt agrees with numpy.polyval, relative distance");
        }
        return failed ? 1 : 0;
    }

    int runEvaluateIsHorner() {
        bool failed{ false };
        // Horner against the power sum on the same twenty polynomials. They have to agree to within
        // the round-off the two orderings differ by -- worst measured 1.5e-15 relative on MSVC and
        // 1.4e-15 on GCC -- which is what says the rewrite reassociated the sum and did not change
        // what is being summed. A loop that ran the wrong way, or dropped a coefficient, moves this
        // by far more than 1e-13.
        for (std::size_t c = 0; c < goldens::evaluationCaseCount; ++c) {
            const goldens::EvaluationCase& golden = goldens::evaluationCases[c];
            const std::vector<Complex> coefficients(fromInterleaved(golden.coefficients, golden.coefficientCount));
            Polynomial<double> polynomial(coefficients);
            const Complex point(golden.pointReal, golden.pointImaginary);
            failed |= checkClose(relativeDistance(polynomial.evaluateAt(point), naivePowerSum(coefficients, point)),
                                 0.0, 1e-13,
                                 "case " + std::to_string(c) + ": Horner and the power sum agree, relative distance");
        }

        // Where the two do not agree, and why the rewrite was worth making. 3 - 2z + 5z^2 at z = i
        // is exactly -2 - 2i, and every step Horner takes on it -- multiply by i, add a small
        // integer -- is exact in binary floating point, so the tolerance is zero. The power sum
        // reaches the same place through exp and log and lands three ulp away in the imaginary
        // part: measured -1.9999999999999993 on both MSVC 14.44 and GCC 11.4. That number is
        // printed rather than asserted, because it belongs to two libm implementations and not to
        // this library.
        const std::vector<Complex> small{ Complex(3.0, 0.0), Complex(-2.0, 0.0), Complex(5.0, 0.0) };
        Polynomial<double> smallPolynomial(small);
        const Complex atI = smallPolynomial.evaluateAt(Complex(0.0, 1.0));
        failed |= checkClose(atI.real(), -2.0, 0.0, "3 - 2z + 5z^2 at z = i has real part exactly -2");
        failed |= checkClose(atI.imag(), -2.0, 0.0, "and imaginary part exactly -2");
        std::cout << "\tthe power sum at the same point: "
                  << describe(naivePowerSum(small, Complex(0.0, 1.0))) << std::endl;
        return failed ? 1 : 0;
    }

    int runEvaluateConstantPolynomial() {
        bool failed{ false };
        // One coefficient means that coefficient everywhere. Horner starts from zero and has to run
        // its multiply-add exactly once: a loop that ran zero times returns 0, and one that ran
        // twice multiplies in a spurious power of the point. Both show up here and nowhere else,
        // because every other case has a point-dependent answer that hides a spurious factor.
        Polynomial<double> constant({ 5.0 });
        failed |= check(constant.getSize() == 1, "a one-coefficient polynomial has size 1");
        failed |= check(constant.getOrder() == 0, "and order 0");
        const Complex points[]{ Complex(0.0, 0.0), Complex(1.0, 0.0), Complex(-3.25, 0.0),
                                Complex(0.0, 2.0), Complex(1e8, -1e8) };
        for (const Complex& point : points) {
            const Complex got = constant.evaluateAt(point);
            failed |= checkClose(got.real(), 5.0, 0.0, "the constant 5 evaluates to 5 at " + describe(point));
            failed |= checkClose(got.imag(), 0.0, 0.0, "and stays real at " + describe(point));
        }

        // A complex constant, so the case cannot pass by returning only a real part.
        Polynomial<double> complexConstant(std::vector<Complex>{ Complex(-0.75, 1.5) });
        const Complex gotComplex = complexConstant.evaluateAt(Complex(4.0, -9.0));
        failed |= checkClose(gotComplex.real(), -0.75, 0.0, "the constant (-0.75, 1.5) keeps its real part");
        failed |= checkClose(gotComplex.imag(), 1.5, 0.0, "and its imaginary part");
        return failed ? 1 : 0;
    }

    int runEvaluateAtZero() {
        bool failed{ false };
        // The value at the origin is the constant term, by definition, and Horner delivers it
        // exactly: its last step is r*0 + c0. The power sum could not. Its i = 0 term is pow(0, 0),
        // which libstdc++ computes as exp(0*log(0)) = exp(NaN), so on GCC 11.4 EVERY polynomial
        // evaluated at zero came back NaN -- measured (-nan, -nan) for 3 - 2z + 5z^2 -- while MSVC
        // 14.44 returned the right answer. A defect that only one of the two compilers had is
        // exactly the kind that survives for years, so it gets a case of its own.
        for (std::size_t c = 0; c < goldens::evaluationCaseCount; ++c) {
            const goldens::EvaluationCase& golden = goldens::evaluationCases[c];
            const std::vector<Complex> coefficients(fromInterleaved(golden.coefficients, golden.coefficientCount));
            Polynomial<double> polynomial(coefficients);
            const Complex got = polynomial.evaluateAt(Complex(0.0, 0.0));
            const std::string label = "case " + std::to_string(c);
            failed |= check(std::isfinite(got.real()) && std::isfinite(got.imag()),
                            label + ": the value at the origin is finite");
            failed |= checkClose(got.real(), coefficients[0].real(), 0.0,
                                 label + ": and is exactly the constant term, real part");
            failed |= checkClose(got.imag(), coefficients[0].imag(), 0.0,
                                 label + ": and imaginary part");
        }
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "evaluateMatchesNumpy", &runEvaluateMatchesNumpy },
        { "evaluateIsHorner", &runEvaluateIsHorner },
        { "evaluateConstantPolynomial", &runEvaluateConstantPolynomial },
        { "evaluateAtZero", &runEvaluateAtZero },
    };

    int usage(const char* program) {
        std::cerr << "usage: " << program << " <case>\ncases:\n";
        for (const Case& c : cases)
            std::cerr << "    " << c.name << "\n";
        return 2;
    }
}// namespace

int main(int argc, char* argv[]) {
    if (argc != 2)
        return usage(argv[0]);
    for (const Case& c : cases) {
        if (std::strcmp(argv[1], c.name) == 0)
            return c.run();
    }
    std::cerr << "unknown case: " << argv[1] << "\n";
    return usage(argv[0]);
}
