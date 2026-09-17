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

// The oracle is numpy, or an identity that holds for every polynomial, never the library: a golden
// taken from the code under test would only say that it has not changed, not that it is right.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <initializer_list>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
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


    int runRejectsEmptyCoefficients() {
        bool failed{ false };
        // Every way in has to refuse an empty list, because the class has one invariant -- at least
        // one coefficient -- and one constructor that let it through was enough: size_ - 1 on an
        // empty vector is SIZE_MAX, so getOrder() reported 18446744073709551615 and a filter built
        // from such a polynomial sized its state from it.
        const std::vector<double> noReal;
        const std::vector<Complex> noComplex;
        const std::initializer_list<double> emptyRealList{};
        const std::initializer_list<Complex> emptyComplexList{};

        failed |= checkThrows([&]{ Polynomial<double> p(noReal); static_cast<void>(p.getSize()); },
                              "must not be empty",
                              "Polynomial(std::vector<double>{}) throws");
        failed |= checkThrows([&]{ Polynomial<double> p(noComplex); static_cast<void>(p.getSize()); },
                              "must not be empty",
                              "Polynomial(std::vector<Complex>{}) throws");
        failed |= checkThrows([&]{ Polynomial<double> p(emptyRealList); static_cast<void>(p.getSize()); },
                              "must not be empty",
                              "Polynomial(initializer_list<double>{}) throws");
        failed |= checkThrows([&]{ Polynomial<double> p(emptyComplexList); static_cast<void>(p.getSize()); },
                              "must not be empty",
                              "Polynomial(initializer_list<Complex>{}) throws");

        // The other half of the invariant: one coefficient is enough, and order 0 is a number and
        // not SIZE_MAX. A case that only asserted the throws would pass on a class that refused
        // everything.
        Polynomial<double> smallest({ 7.0 });
        failed |= check(smallest.getSize() == 1 && smallest.getOrder() == 0,
                        "one coefficient is accepted and has order 0");
        return failed ? 1 : 0;
    }

    int runGetCoefficientOutOfRangeThrows() {
        bool failed{ false };
        // getCoefficient indexes through at(), which is why it is not noexcept: an index the
        // polynomial does not have is a throw rather than a read past the end of a vector. Written
        // with its own try/catch rather than through the harness's checkThrows, because that helper
        // catches std::invalid_argument only and the type is the point here -- a bounds error is
        // not a value error, and the library's set-up contract is about the latter.
        const Polynomial<double> quadratic({ 1.0, 2.0, 3.0 });
        failed |= check(quadratic.getCoefficient(2) == Complex(3.0, 0.0),
                        "the last coefficient of a 3-coefficient polynomial reads back");

        bool threwOutOfRange{ false };
        bool threwSomethingElse{ false };
        try {
            static_cast<void>(quadratic.getCoefficient(3));
        } catch (const std::out_of_range&) {
            threwOutOfRange = true;
        } catch (const std::exception&) {
            threwSomethingElse = true;
        }
        failed |= check(threwOutOfRange, "and one past the end throws std::out_of_range");
        failed |= check(!threwSomethingElse, "and nothing of another type");

        // Which matters more than it looks, because the trimming rule makes an index that was valid
        // for the array the caller pasted invalid for the polynomial built from it: { 1, -1, 0 } has
        // two coefficients, not three.
        const Polynomial<double> trimmed({ 1.0, -1.0, 0.0 });
        failed |= check(trimmed.getSize() == 2,
                        "{ 1, -1, 0 } keeps two coefficients, got " + std::to_string(trimmed.getSize()));
        bool trimmedThrew{ false };
        try {
            static_cast<void>(trimmed.getCoefficient(2));
        } catch (const std::out_of_range&) {
            trimmedThrew = true;
        }
        failed |= check(trimmedThrew,
                        "and index 2, which the pasted array had, throws on the polynomial");
        return failed ? 1 : 0;
    }

    int runMultiplyMatchesConvolve() {
        bool failed{ false };
        // Twenty fixed-seed complex pairs against numpy.convolve. The product of an m-coefficient
        // and an n-coefficient polynomial has m + n - 1 coefficients, and no golden product here
        // ends in a zero, so a size that comes back short means a coefficient was dropped and one
        // that comes back long means a temporary was not trimmed.
        double worst{ 0.0 };
        for (std::size_t c = 0; c < goldens::productCaseCount; ++c) {
            const goldens::ProductCase& golden = goldens::productCases[c];
            const Polynomial<double> first(fromInterleaved(golden.first, golden.firstCount));
            const Polynomial<double> second(fromInterleaved(golden.second, golden.secondCount));
            const Polynomial<double> product(multiply(first, second));
            const std::string label = "case " + std::to_string(c);
            failed |= check(product.getSize() == golden.productCount,
                            label + ": the product has firstCount + secondCount - 1 coefficients");
            if (product.getSize() != golden.productCount)
                continue;
            for (std::size_t k = 0; k < golden.productCount; ++k) {
                const Complex want(golden.product[2 * k], golden.product[2 * k + 1]);
                worst = std::max(worst, relativeDistance(product.getCoefficient(k), want));
            }
            // operator* is the same product spelled differently, so it has to give bit for bit the
            // same answer and not merely a close one.
            const Polynomial<double> viaOperator(first * second);
            for (std::size_t k = 0; k < golden.productCount; ++k) {
                failed |= check(viaOperator.getCoefficient(k) == product.getCoefficient(k),
                                label + ": operator* and multiply agree exactly at coefficient "
                                      + std::to_string(k));
            }
        }
        // Worst measured relative distance 3.3e-15 on MSVC 14.44 and the same on GCC 11.4: a coefficient
        // is a sum of up to nine complex products, so a few ulp is the floor, and 1e-13 is far
        // below the size of a dropped or misplaced term.
        failed |= checkClose(worst, 0.0, 1e-13,
                             "every product coefficient agrees with numpy.convolve, worst relative distance");
        return failed ? 1 : 0;
    }

    int runMultiplyByZeroPolynomial() {
        bool failed{ false };
        // p * {0}. The previous multiply trimmed its temporary with find_if, which runs off the end
        // when every coefficient is zero: it returned rend(), whose base() is begin(), so the result
        // was left with NO coefficients at all -- order SIZE_MAX, and operator<< dereferencing
        // end() - 1 on an empty vector. The answer is the zero polynomial: one coefficient, order 0.
        const Polynomial<double> zero({ 0.0 });
        const Polynomial<double> cubic({ 1.0, -2.0, 3.0, 4.0 });

        const Polynomial<double> product(multiply(cubic, zero));
        failed |= check(product.getSize() == 1, "p * {0} has exactly one coefficient");
        failed |= check(product.getOrder() == 0, "and order 0, not SIZE_MAX");
        failed |= checkClose(product.getCoefficient(0).real(), 0.0, 0.0, "and that coefficient is zero");
        failed |= checkClose(product.getCoefficient(0).imag(), 0.0, 0.0, "with no imaginary part");

        failed |= check(multiply(zero, cubic).getSize() == 1, "{0} * p is the same polynomial");
        failed |= check(multiply(zero, zero).getSize() == 1, "and so is {0} * {0}");

        // The value is what says the size is right for the right reason: the zero polynomial is zero
        // everywhere, and one that had kept a spurious leading coefficient would not be.
        const Complex points[]{ Complex(0.0, 0.0), Complex(2.5, -1.25), Complex(0.0, 3.0) };
        for (const Complex& point : points) {
            failed |= checkClose(std::abs(product.evaluateAt(point)), 0.0, 0.0,
                                 "p * {0} evaluates to zero at " + describe(point));
        }

        // It streams, which is the part that was undefined behaviour rather than a wrong number.
        std::ostringstream stream;
        stream << product;
        failed |= check(stream.str() == "[(0,0)]", "and it streams as [(0,0)], got " + stream.str());
        return failed ? 1 : 0;
    }

    int runAddIsCommutative() {
        bool failed{ false };
        // add fills one vector from two of different lengths, and every other assertion on it in
        // the tree adds two polynomials of the SAME length -- the one case in which its two loops
        // are interchangeable, so none of them can see a mistake in either bound. Measured: a
        // second loop bounded by min(size) rather than by p2's size returns { 2 } for
        // add({ 1 }, { 1, 2, 3 }) and the whole suite stays green.
        //
        // The oracle is the defining identity of addition, (p + q)(z) = p(z) + q(z), taken off the
        // real axis, together with coefficients written out by hand.
        const Polynomial<double> shorter({ 1.0 });
        const Polynomial<double> longer({ 1.0, 2.0, 3.0 });

        const Polynomial<double> shortFirst(add<double>(shorter, longer));
        const Polynomial<double> longFirst(add<double>(longer, shorter));
        failed |= check(shortFirst.getSize() == 3,
                        "a constant plus a quadratic keeps all three coefficients, got "
                            + std::to_string(shortFirst.getSize()));
        failed |= check(longFirst.getSize() == 3,
                        "whichever way round the two are written, got "
                            + std::to_string(longFirst.getSize()));
        const double want[]{ 2.0, 2.0, 3.0 };
        for (std::size_t i = 0; i < 3; ++i) {
            failed |= checkClose(shortFirst.getCoefficient(i).real(), want[i], 0.0,
                                 "coefficient " + std::to_string(i) + " of { 1 } + { 1, 2, 3 }");
            failed |= check(longFirst.getCoefficient(i) == shortFirst.getCoefficient(i),
                            "and add commutes at coefficient " + std::to_string(i));
        }

        // Unequal the other way round, and with zeros inside the longer one, so that neither loop
        // is the one that happens to cover the whole answer.
        const Polynomial<double> twoTerms({ 2.0, -1.0 });
        const Polynomial<double> fourTerms({ 5.0, 0.0, 0.0, 7.0 });
        const Polynomial<double> sum(add<double>(twoTerms, fourTerms));
        failed |= check(sum.getSize() == 4,
                        "{ 2, -1 } + { 5, 0, 0, 7 } has four coefficients, got "
                            + std::to_string(sum.getSize()));
        for (const Complex& z : { Complex(0.5, 0.25), Complex(-1.3, 0.0), Complex(0.0, 2.0) }) {
            // Relative to the size of the answer: the two sides sum the same terms in different
            // orders, so the difference is a fraction of an ulp of the result and not of 1.
            const Complex separately{ twoTerms.evaluateAt(z) + fourTerms.evaluateAt(z) };
            const double tolerance{ 1e-15 * std::max(1.0, std::abs(separately)) };
            failed |= checkClose(std::abs(sum.evaluateAt(z) - separately), 0.0, tolerance,
                                 "and (p + q)(z) is p(z) + q(z) at z = " + describe(z));
        }
        return failed ? 1 : 0;
    }

    int runAddToNegation() {
        bool failed{ false };
        // p + (-p) is the zero polynomial, which is ONE coefficient: this pins add against the
        // trimming rule as well as against itself, and it is the only assertion in the suite that
        // reaches add through a result whose length is not either operand's.
        const Polynomial<double> p({ 1.0, -2.0, 3.0, 4.0 });
        const Polynomial<double> negated(multiply<double>(p, { -1.0 }));
        const Polynomial<double> zero(add<double>(p, negated));
        failed |= check(zero.getSize() == 1 && zero.getOrder() == 0,
                        "p + (-p) collapses to one coefficient of order 0, got size "
                            + std::to_string(zero.getSize()) + " order " + std::to_string(zero.getOrder()));
        failed |= checkClose(std::abs(zero.getCoefficient(0)), 0.0, 0.0,
                             "and that coefficient is exactly zero");
        for (const Complex& z : { Complex(1.0, 0.0), Complex(0.0, -1.0), Complex(2.5, 1.5) }) {
            failed |= checkClose(std::abs(zero.evaluateAt(z)), 0.0, 0.0,
                                 "and it is zero at z = " + describe(z));
        }

        // Adding that zero polynomial back to p leaves p, which is again an addition of two
        // different lengths -- 1 and 4 -- with the short one on the left.
        const Polynomial<double> unchanged(add<double>(zero, p));
        failed |= check(unchanged.getSize() == p.getSize(),
                        "adding the zero polynomial to p keeps p's four coefficients, got "
                            + std::to_string(unchanged.getSize()));
        for (std::size_t i = 0; i < p.getSize() && i < unchanged.getSize(); ++i) {
            failed |= check(unchanged.getCoefficient(i) == p.getCoefficient(i),
                            "and coefficient " + std::to_string(i) + " is untouched");
        }
        return failed ? 1 : 0;
    }

    int runStreamsEveryCoefficient() {
        bool failed{ false };
        // One coefficient, two, and complex ones: the separator is the part an index loop gets right
        // and iterator arithmetic against end() - 1 only gets right while the vector is not empty.
        std::ostringstream one;
        one << Polynomial<double>({ 5.0 });
        failed |= check(one.str() == "[(5,0)]",
                        "a one-coefficient polynomial streams as [(5,0)], got " + one.str());

        std::ostringstream two;
        two << Polynomial<double>({ 1.0, 2.0 });
        failed |= check(two.str() == "[(1,0), (2,0)]",
                        "two coefficients are separated by a comma, got " + two.str());

        std::ostringstream complexCoefficients;
        complexCoefficients << Polynomial<double>(
            std::vector<Complex>{ Complex(1.0, -2.0), Complex(0.0, 3.0) });
        failed |= check(complexCoefficients.str() == "[(1,-2), (0,3)]",
                        "and so are complex ones, got " + complexCoefficients.str());
        return failed ? 1 : 0;
    }


    int runTrimsTrailingZeros() {
        bool failed{ false };
        // The degree of a polynomial is the index of its highest NON-ZERO coefficient. The previous
        // rule looked at the sum of every coefficient instead, and skipped trimming entirely when
        // that sum was zero, so two polynomials that differ only in a sign disagreed about their
        // own order: {1, -2, 0} was trimmed to order 1 and {1, -1, 0} stayed at order 2.
        struct Trim {
            std::vector<double> coefficients;
            std::size_t order;
            std::size_t size;
            const char* what;
        };
        const Trim trims[]{
            { { 1.0, -2.0, 0.0 }, 1, 2, "{1, -2, 0} has order 1" },
            { { 1.0, -1.0, 0.0 }, 1, 2, "{1, -1, 0} has order 1, whatever its coefficients sum to" },
            { { 1.0, -1.0, 0.0, 0.0, 0.0 }, 1, 2, "and so does {1, -1, 0, 0, 0}" },
            { { 0.0, 0.0, 0.0 }, 0, 1, "{0, 0, 0} collapses to the single coefficient 0" },
            { { 0.0 }, 0, 1, "{0} is already that polynomial" },
            { { 5.0 }, 0, 1, "{5} has order 0" },
            { { 0.0, 1.0 }, 1, 2, "a zero constant term is not a trailing zero" },
            { { 1.0, 0.0, 1.0 }, 2, 3, "and neither is a zero in the middle" },
        };
        for (const Trim& trim : trims) {
            const Polynomial<double> polynomial(trim.coefficients);
            failed |= check(polynomial.getOrder() == trim.order && polynomial.getSize() == trim.size,
                            std::string(trim.what) + ", got order " + std::to_string(polynomial.getOrder())
                                + " and size " + std::to_string(polynomial.getSize()));
        }

        // Trimming must not change what the polynomial IS, only how many coefficients it is stored
        // in, so the value at a point has to survive it. p(z) = 1 - z has p(2) = -1 whether or not a
        // zero z^2 term is written down.
        const Polynomial<double> trimmed({ 1.0, -1.0, 0.0 });
        failed |= checkClose(trimmed.evaluateAt(Complex(2.0, 0.0)).real(), -1.0, 0.0,
                             "1 - z still evaluates to -1 at z = 2 after the trailing zero is dropped");
        failed |= checkClose(trimmed.evaluateAt(Complex(0.0, 1.0)).imag(), -1.0, 0.0,
                             "and to 1 - i at z = i, imaginary part");

        // The same rule, reached through complex coefficients: an exactly zero complex coefficient
        // goes, a coefficient with a tiny non-zero imaginary part stays, because it is not zero.
        const Polynomial<double> complexTrim(std::vector<Complex>{ Complex(1.0, 1.0), Complex(0.0, 0.0) });
        failed |= check(complexTrim.getSize() == 1, "a trailing (0, 0) is trimmed");
        const Polynomial<double> keeps(std::vector<Complex>{ Complex(1.0, 0.0), Complex(0.0, 1e-300) });
        failed |= check(keeps.getSize() == 2, "a trailing (0, 1e-300) is not");
        return failed ? 1 : 0;
    }

    int runKeepsPastedMatlabCoefficients() {
        bool failed{ false };
        // The coefficient arrays downstream users paste in from MATLAB, up to the 7 taps of a 6th
        // order design. Nothing here may be trimmed: every array ends in a non-zero coefficient, so
        // the polynomial has to keep every tap it was given, and the assertions below are properties
        // of the design rather than of this library -- a band-stop passes DC and stops its own
        // centre frequency, a band-pass does the opposite -- so a dropped tap shows up as a filter
        // that no longer does its job and not merely as a different number.
        //
        // The 6th-order band-pass numerator is what the old sum-of-coefficients guard turned on:
        // {g, 0, -3g, 0, 3g, 0, -g} is antisymmetric and its coefficients cancel, so the guard was
        // deciding whether to trim on a number that is round-off and nothing else -- measured
        // 1.1102230246251565e-16, one ulp of the largest term, and it could as easily have been 0.
        // Under the rule that replaces it the question does not arise: the array ends in -g.
        const std::vector<double> bandPassNumerator{
            0.64178696497079313, 0.0, -1.9253608949123793, 0.0, 1.9253608949123793, 0.0,
            -0.64178696497079313 };
        const std::vector<double> bandPassDenominator{
            1.0, -0.37677362280313598, -2.06288708521905, 0.45339360080785263, 1.5640831500659751,
            -0.15543608632371608, -0.4118391329500829 };
        const std::vector<double> bandStopNumerator{
            0.99754863962644047, -5.9824797689221523, 14.951983961438474, -19.934105663457874,
            14.951983961438478, -5.9824797689221567, 0.99754863962644136 };
        const std::vector<double> bandStopDenominator{
            1.0, -5.9922745898118759, 14.96421352073793, -19.934093650769078, 14.939748392971325,
            -5.9726969607212164, 0.99510328842056206 };
        // The three 3-tap arrays the survey quotes verbatim: a 4 Hz high-pass at 50 Hz, an EMG
        // high-pass at 2 kHz, and a 20 Hz high-pass at 2 kHz.
        const std::vector<double> highPassNumerators[]{
            { 0.6998, -1.3995, 0.6998 },
            { 0.87518309243813475, -1.7503661848762695, 0.87518309243813475 },
            { 0.9565, -1.9131, 0.9565 } };
        const std::vector<double> highPassDenominators[]{
            { 1.0, -1.3073, 0.4918 },
            { 1.0, -1.734725768809275, 0.76600660094326378 },
            { 1.0, -1.9112, 0.9150 } };

        const Polynomial<double> bandPassB(bandPassNumerator);
        const Polynomial<double> bandPassA(bandPassDenominator);
        const Polynomial<double> bandStopB(bandStopNumerator);
        const Polynomial<double> bandStopA(bandStopDenominator);
        failed |= check(bandPassB.getSize() == 7 && bandPassA.getSize() == 7,
                        "a 6th-order band-pass keeps all 7 numerator and 7 denominator taps");
        failed |= check(bandStopB.getSize() == 7 && bandStopA.getSize() == 7,
                        "and so does a 6th-order band-stop");

        // The sum of the numerator's coefficients IS its value at z = 1, and it is zero to within
        // one ulp: the number the discarded guard was branching on.
        failed |= checkClose(bandPassB.evaluateAt(Complex(1.0, 0.0)).real(), 0.0, 1e-15,
                             "the band-pass numerator's coefficients sum to zero to within one ulp");

        // H(z) on the unit circle. A band-pass is at unit gain in its passband and stops DC; a
        // band-stop is at unit gain at DC and stops its centre. Both hold only if every tap is
        // there, because dropping one changes the order of the filter.
        const double bandPassCentre{ 2.0 * std::numbers::pi * std::sqrt(20.0 * 450.0) / 1000.0 };
        const Complex atBandPassCentre{ std::polar(1.0, -bandPassCentre) };
        const double bandPassPassbandGain{
            std::abs(bandPassB.evaluateAt(atBandPassCentre) / bandPassA.evaluateAt(atBandPassCentre)) };
        const double bandPassDcGain{
            std::abs(bandPassB.evaluateAt(Complex(1.0, 0.0)) / bandPassA.evaluateAt(Complex(1.0, 0.0))) };
        failed |= checkClose(bandPassPassbandGain, 1.0, 1e-4,
                             "the band-pass is at unit gain at the geometric centre of its band");
        failed |= checkClose(bandPassDcGain, 0.0, 1e-12, "and stops DC");

        const double bandStopCentre{ 2.0 * std::numbers::pi * 50.0 / 10240.0 };
        const Complex atBandStopCentre{ std::polar(1.0, -bandStopCentre) };
        const double bandStopNotchGain{
            std::abs(bandStopB.evaluateAt(atBandStopCentre) / bandStopA.evaluateAt(atBandStopCentre)) };
        const double bandStopDcGain{
            std::abs(bandStopB.evaluateAt(Complex(1.0, 0.0)) / bandStopA.evaluateAt(Complex(1.0, 0.0))) };
        failed |= checkClose(bandStopDcGain, 1.0, 1e-4, "the band-stop passes DC");
        // Not zero, and not a reproducible number either. A 48-52 Hz notch at 10240 Hz has poles at
        // radius 0.9988, and the seven-tap numerator evaluated at the notch centre is an alternating
        // sum of terms of order 20 that cancels down to 1.7e-15 -- below one ulp of its own largest
        // term, so what is left is round-off and nothing else. Measured on these same coefficients:
        // 0.00138 from this Horner evaluation, 0.00287 from numpy.polyval, 0.00399 in 60-digit
        // arithmetic. The assertion is therefore a band and not a value, and 0.01 is above all
        // three; the printed number is the one this build got. What the case is really pinning is
        // that all seven taps are there, because dropping one changes the order of the filter and
        // moves the notch by far more than this.
        failed |= check(bandStopNotchGain < 0.01 && bandStopDcGain > 0.99,
                        "and stops 50 Hz, got " + atFullPrecision(bandStopNotchGain));

        for (std::size_t i = 0; i < 3; ++i) {
            const Polynomial<double> numerator(highPassNumerators[i]);
            const Polynomial<double> denominator(highPassDenominators[i]);
            const std::string label = "3-tap high-pass " + std::to_string(i);
            failed |= check(numerator.getSize() == 3 && denominator.getSize() == 3,
                            label + ": keeps all 3 taps");
            // A high-pass has a double zero at z = 1, so its numerator is nearly zero there and its
            // gain at Nyquist is one. Both are properties of the pasted design.
            //
            // "Nearly" is set by how many digits the consumer pasted, not by this library: the
            // 4-decimal arrays leave a DC gain of 5.4e-4 and 2.6e-2 (-31.6 dB), while the one
            // pasted at 17 digits lands at exactly 0. Asserting 1e-3 would fail on a design that is
            // doing exactly what its author asked for, so the bound is 3e-2 and the measured value
            // is printed.
            const double dcGain{
                std::abs(numerator.evaluateAt(Complex(1.0, 0.0)) / denominator.evaluateAt(Complex(1.0, 0.0))) };
            const double nyquistGain{
                std::abs(numerator.evaluateAt(Complex(-1.0, 0.0)) / denominator.evaluateAt(Complex(-1.0, 0.0))) };
            failed |= check(dcGain < 3e-2, label + ": stops DC, got " + atFullPrecision(dcGain));
            failed |= checkClose(nyquistGain, 1.0, 1e-3,
                                 label + ": and passes Nyquist at unit gain");
        }
        return failed ? 1 : 0;
    }


    int runZerosFactory() {
        bool failed{ false };
        // Polynomial::zeros(degree) replaces the implicit Polynomial(std::size_t). It keeps its
        // zeros, which no other polynomial in the library does, because it is a fixed-length
        // accumulator: handing degree + 1 zeros to a constructor would trim them back to one.
        const Polynomial<double> constant(Polynomial<double>::zeros(0));
        failed |= check(constant.getSize() == 1 && constant.getOrder() == 0,
                        "zeros(0) is one zero coefficient");

        const Polynomial<double> cubic(Polynomial<double>::zeros(3));
        failed |= check(cubic.getSize() == 4 && cubic.getOrder() == 3,
                        "zeros(3) has 4 coefficients and reports order 3, got size "
                            + std::to_string(cubic.getSize()));
        for (std::size_t i = 0; i < cubic.getSize(); ++i) {
            failed |= check(cubic.getCoefficient(i) == Complex(0.0, 0.0),
                            "zeros(3) coefficient " + std::to_string(i) + " is zero");
        }
        failed |= checkClose(std::abs(cubic.evaluateAt(Complex(3.0, -2.0))), 0.0, 0.0,
                             "and it is zero everywhere");

        // The trap the named factory closes. p{ 5 } is the constant 5; p(5) used to be six zero
        // coefficients, and the two spellings differ by two characters.
        const Polynomial<double> five({ 5.0 });
        failed |= checkClose(five.evaluateAt(Complex(0.0, 0.0)).real(), 5.0, 0.0,
                             "Polynomial<double>{ 5.0 } is still the constant 5");
        return failed ? 1 : 0;
    }

    // Compile-time half of the rule-of-zero case. A static_assert inside the case body would be
    // just as good a check, but stating them here as well means the file does not build at all if
    // one of them stops holding, which is the point of a compile-time assertion.
    static_assert(std::is_nothrow_move_constructible_v<Polynomial<double>>);
    static_assert(std::is_nothrow_move_assignable_v<Polynomial<double>>);
    static_assert(std::is_nothrow_move_constructible_v<Polynomial<float>>);
    static_assert(std::is_nothrow_move_assignable_v<Polynomial<float>>);
    // Constructible from a coefficient vector, but never implicitly converted from one.
    static_assert(std::is_constructible_v<Polynomial<double>, std::vector<double>>);
    static_assert(!std::is_convertible_v<std::vector<double>, Polynomial<double>>);
    static_assert(std::is_constructible_v<Polynomial<double>, std::vector<Complex>>);
    static_assert(!std::is_convertible_v<std::vector<Complex>, Polynomial<double>>);
    // The initializer-list constructors stay implicit: the surveyed call sites need them.
    static_assert(std::is_convertible_v<std::initializer_list<double>, Polynomial<double>>);
    static_assert(std::is_convertible_v<std::initializer_list<Complex>, Polynomial<double>>);
    // And the degree constructor is gone, so a size no longer converts to a polynomial.
    static_assert(!std::is_constructible_v<Polynomial<double>, std::size_t>);

    int runFollowsTheRuleOfZero() {
        bool failed{ false };
        // The hand-written copy constructor and copy assignment suppressed the implicit moves, so
        // every polynomial returned by value copied its coefficients. What has to survive deleting
        // them: the moves exist and cannot throw, and copying is still a copy and not a share.
        failed |= check(std::is_nothrow_move_constructible_v<Polynomial<double>>,
                        "Polynomial<double> is nothrow move constructible");
        failed |= check(std::is_nothrow_move_assignable_v<Polynomial<double>>,
                        "and nothrow move assignable");
        failed |= check(std::is_copy_constructible_v<Polynomial<double>>
                            && std::is_copy_assignable_v<Polynomial<double>>,
                        "and still copyable");
        failed |= check(!std::is_convertible_v<std::vector<double>, Polynomial<double>>
                            && !std::is_convertible_v<std::vector<Complex>, Polynomial<double>>,
                        "a coefficient vector does not convert to a Polynomial on its own");
        failed |= check(std::is_convertible_v<std::initializer_list<double>, Polynomial<double>>,
                        "but a braced list still does");
        failed |= check(!std::is_constructible_v<Polynomial<double>, std::size_t>,
                        "and a std::size_t does not build one at all");

        // Deep, not shared: divideByScalar on the original must leave the copy where it was. A
        // defaulted copy of a std::vector member gives this, and so did the hand-written one; the
        // case is here so that a future "optimisation" to a shared representation fails loudly.
        Polynomial<double> original({ 2.0, 4.0, 8.0 });
        const Polynomial<double> copied(original);
        Polynomial<double> assigned({ 1.0 });
        assigned = original;
        original.divideByScalar(Complex(2.0, 0.0));
        failed |= checkClose(original.getCoefficient(2).real(), 4.0, 0.0,
                             "the original was divided by 2");
        failed |= checkClose(copied.getCoefficient(2).real(), 8.0, 0.0,
                             "the copy kept its own coefficients");
        failed |= checkClose(assigned.getCoefficient(2).real(), 8.0, 0.0,
                             "and so did the assigned-to polynomial");

        // A move leaves a polynomial that is still a polynomial, because the coefficients came from
        // the source rather than being shared with it.
        Polynomial<double> source({ 1.0, 2.0, 3.0 });
        const Polynomial<double> moved(std::move(source));
        failed |= check(moved.getSize() == 3, "a moved-to polynomial has the source's coefficients");
        failed |= checkClose(moved.evaluateAt(Complex(2.0, 0.0)).real(), 17.0, 0.0,
                             "and 1 + 2z + 3z^2 at z = 2 is 17");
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
        { "rejectsEmptyCoefficients", &runRejectsEmptyCoefficients },
        { "getCoefficientOutOfRangeThrows", &runGetCoefficientOutOfRangeThrows },
        { "multiplyMatchesConvolve", &runMultiplyMatchesConvolve },
        { "multiplyByZeroPolynomial", &runMultiplyByZeroPolynomial },
        { "addIsCommutative", &runAddIsCommutative },
        { "addToNegation", &runAddToNegation },
        { "streamsEveryCoefficient", &runStreamsEveryCoefficient },
        { "trimsTrailingZeros", &runTrimsTrailingZeros },
        { "keepsPastedMatlabCoefficients", &runKeepsPastedMatlabCoefficients },
        { "zerosFactory", &runZerosFactory },
        { "followsTheRuleOfZero", &runFollowsTheRuleOfZero },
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
