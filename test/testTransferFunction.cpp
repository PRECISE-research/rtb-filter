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

// TransferFunction's set-up contract and its frequency response.
//
// The oracle for a response is scipy.signal.freqz, through the committed goldens, or an identity
// that holds for any rational transfer function -- H(1) is the sum of the numerator coefficients
// over the sum of the denominator's, a transmission zero is a zero. Never this library's own
// output: a golden taken from the code under test says only that it has not changed.

#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/TransferFunction.h"
#include "support/Check.h"
#include "support/goldens/FrequencyResponse.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    typedef std::complex<double> Complex;

    [[nodiscard]] std::vector<double> asVector(const double* values, std::size_t count) {
        return std::vector<double>(values, values + count);
    }

    // The largest real 4th-order low-pass the goldens carry, as scipy's (b, a) pair.
    [[nodiscard]] TransferFunction<double> realDesign() {
        return TransferFunction<double>(asVector(goldens::realNumerator, goldens::realNumeratorSize),
                                        asVector(goldens::realDenominator, goldens::realDenominatorSize),
                                        1000.0);
    }

    int runRejectsZeroLeadingDenominator() {
        bool failed{ false };
        // a0 = 0 means the recurrence has no y[n] term. normalize() used to test for it and then
        // silently skip the normalisation, leaving an object that answered every later question
        // about a filter nobody had designed.
        const Polynomial<double> numerator({ 1.0, 2.0 });
        const Polynomial<double> leadingZero({ 0.0, 2.0, 3.0, 4.0 });

        failed |= checkThrows([&]{ TransferFunction<double> tf(numerator, leadingZero); },
                              "leading coefficient",
                              "TransferFunction(b, a) with a0 = 0 throws");
        failed |= checkThrows([&]{ TransferFunction<double> tf(numerator, leadingZero, 1000.0); },
                              "leading coefficient",
                              "and so does the three-argument form");
        const std::vector<double> numeratorVector{ 1.0, 2.0 };
        const std::vector<double> leadingZeroVector{ 0.0, 2.0, 3.0, 4.0 };
        failed |= checkThrows([&]{ TransferFunction<double> tf(numeratorVector, leadingZeroVector); },
                              "leading coefficient",
                              "and the coefficient-vector spelling");
        // The message has to name the value, not merely the fact: "(0, 0)" is what a reader looks
        // for in their own coefficient array. It also has to say that a0 is ZERO rather than merely
        // small: those are two different mistakes and only one of them is a rounding problem.
        failed |= checkThrows([&]{ TransferFunction<double> tf(numerator, leadingZero); },
                              "a0=(0, 0)",
                              "and the message names a0");
        failed |= checkThrows([&]{ TransferFunction<double> tf(numerator, leadingZero); },
                              "must not be zero",
                              "and says it is zero, not that it is too small");

        // A denominator that is nothing but zero. It trims to the single coefficient {0}, so the
        // largest coefficient is zero too and a threshold relative to it cannot catch this: the
        // zero test is the only thing standing between it and a division by zero.
        failed |= checkThrows([&]{ TransferFunction<double> tf(numerator, Polynomial<double>({ 0.0 })); },
                              "must not be zero",
                              "an all-zero denominator throws");
        failed |= checkThrows([&]{ TransferFunction<double> tf(numerator,
                                                               Polynomial<double>({ 0.0, 0.0, 0.0 })); },
                              "must not be zero",
                              "and so does {0, 0, 0}, which trims to it");

        // The positive half. A denominator whose leading coefficient is non-zero is accepted, and
        // the normalisation it enables is what makes a0 exactly 1 afterwards.
        TransferFunction<double> accepted(numerator, Polynomial<double>({ 4.0, 2.0 }));
        failed |= checkClose(accepted.getDenominatorCoefficient(0).real(), 1.0, 0.0,
                             "a denominator that leads with 4 is accepted and normalised to a0 = 1");
        failed |= checkClose(accepted.getNumeratorCoefficient(0).real(), 0.25, 0.0,
                             "and the numerator is divided by the same 4");
        return failed ? 1 : 0;
    }

    int runRejectsTinyLeadingDenominator() {
        bool failed{ false };
        // Relative to the largest denominator coefficient, not absolute. An a0 that is eps of the
        // largest is a zero that round-off moved, and dividing the rest of the design by it
        // multiplies them by 1e16 or more.
        const Polynomial<double> numerator({ 1.0 });
        failed |= checkThrows([&]{ TransferFunction<double> tf(numerator, Polynomial<double>({ 1e-300, 1.0 })); },
                              "leading coefficient",
                              "a0 = 1e-300 against a unit coefficient throws");
        failed |= checkThrows([&]{ TransferFunction<double> tf(numerator, Polynomial<double>({ 1e-300, 1.0 })); },
                              "max|a|=1",
                              "and the message names what it was measured against");

        // Uniformly small is not small: every coefficient scaled by 1e-300 is the same filter, and
        // normalising by 1e-300 is exact. This is the assertion an absolute threshold would fail.
        TransferFunction<double> scaled(Polynomial<double>({ 1e-300, 2e-300 }),
                                        Polynomial<double>({ 1e-300, -5e-301 }));
        failed |= checkClose(scaled.getDenominatorCoefficient(1).real(), -0.5, 1e-15,
                             "a denominator scaled by 1e-300 throughout is accepted and normalises exactly");
        failed |= checkClose(scaled.getNumeratorCoefficient(1).real(), 2.0, 1e-15,
                             "and so does its numerator");

        // Just above and just below the threshold, so the case pins where the line is rather than
        // only that there is one. eps = 2.220446049250313e-16 for double.
        const double epsilon{ std::numeric_limits<double>::epsilon() };
        TransferFunction<double> justAbove(numerator, Polynomial<double>({ epsilon, 1.0 }));
        failed |= check(justAbove.getDenominatorSize() == 2, "a0 = eps * max|a| is accepted");
        failed |= checkThrows([&]{ TransferFunction<double> tf(numerator,
                                                               Polynomial<double>({ epsilon / 2.0, 1.0 })); },
                              "leading coefficient",
                              "and a0 = eps/2 * max|a| is not");

        // The other side of the same line, and the reason the message does not say "too small to
        // normalise by": a0 = 1 is exact and dividing by it is exact, so nothing here is too small
        // to divide by. What is wrong is that the rest of the denominator cannot see it.
        failed |= checkThrows([&]{ TransferFunction<double> tf(numerator,
                                                               Polynomial<double>({ 1.0, 1e300, 1e300 })); },
                              "below the rounding error of the largest one",
                              "a0 = 1 against 1e300 is refused, and not for being too small to divide by");
        failed |= checkThrows([&]{ TransferFunction<double> tf(numerator,
                                                               Polynomial<double>({ 1.0, 1e300, 1e300 })); },
                              "a0=(1, 0)",
                              "and the message names the a0 it is talking about");
        return failed ? 1 : 0;
    }

    int runRejectsNonFiniteCoefficients() {
        bool failed{ false };
        // A NaN or an infinity in a coefficient array comes from a design that has already gone
        // wrong -- a cutoff at or above Nyquist, a division by a zero somewhere upstream -- and
        // without this it only shows up much later, as a NaN in somebody's filtered signal.
        const double notANumber{ std::numeric_limits<double>::quiet_NaN() };
        const double infinity{ std::numeric_limits<double>::infinity() };
        const Polynomial<double> good({ 1.0, 2.0 });

        failed |= checkThrows([&]{ TransferFunction<double> tf(Polynomial<double>({ 1.0, notANumber }), good); },
                              "numerator coefficient must be finite",
                              "a NaN in the numerator throws");
        failed |= checkThrows([&]{ TransferFunction<double> tf(Polynomial<double>({ 1.0, notANumber }), good); },
                              "numerator[1]",
                              "and the message names the index");
        failed |= checkThrows([&]{ TransferFunction<double> tf(good, Polynomial<double>({ 1.0, infinity })); },
                              "denominator coefficient must be finite",
                              "an infinity in the denominator throws");
        failed |= checkThrows([&]{ TransferFunction<double> tf(good, Polynomial<double>({ 1.0, -infinity }), 1000.0); },
                              "denominator[1]",
                              "and so does a negative infinity, naming its index");
        failed |= checkThrows([&]{ TransferFunction<double> tf(
                                       Polynomial<double>(std::vector<Complex>{ Complex(1.0, 0.0),
                                                                                Complex(0.0, notANumber) }),
                                       good); },
                              "numerator coefficient must be finite",
                              "a NaN in an imaginary part throws too");

        // The positive half: every coefficient of a real design is finite, and it builds.
        TransferFunction<double> design(realDesign());
        failed |= check(design.getNumeratorSize() == goldens::realNumeratorSize
                            && design.getDenominatorSize() == goldens::realDenominatorSize,
                        "a 4th-order Butterworth is accepted whole");
        return failed ? 1 : 0;
    }


    int runMultiplyPropagatesSamplingFrequency() {
        bool failed{ false };
        // A cascade is sampled at the rate its sections were designed for. operator* used to build
        // its result with the two-argument constructor, which leaves the rate at zero, so a product
        // forgot something both of its operands knew.
        const std::vector<double> lowPassNumerator{ 0.0201, 0.0402, 0.0201 };
        const std::vector<double> lowPassDenominator{ 1.0, -1.5610, 0.6414 };
        const std::vector<double> highPassNumerator{ 0.9565, -1.9131, 0.9565 };
        const std::vector<double> highPassDenominator{ 1.0, -1.9112, 0.9150 };

        const TransferFunction<double> lowPass(lowPassNumerator, lowPassDenominator, 2000.0);
        const TransferFunction<double> highPass(highPassNumerator, highPassDenominator, 2000.0);
        const TransferFunction<double> bandPass(lowPass * highPass);
        failed |= checkClose(bandPass.getSamplingFrequency(), 2000.0, 0.0,
                             "two designs at 2000 Hz cascade into one at 2000 Hz");

        // Zero means "not stated", which is what the two-argument constructor leaves behind and
        // what every pasted-coefficient consumer has. The rate that IS stated wins.
        const TransferFunction<double> unstated(highPassNumerator, highPassDenominator);
        failed |= check(unstated.getSamplingFrequency() == 0.0,
                        "a two-argument transfer function states no sampling frequency");
        failed |= checkClose((lowPass * unstated).getSamplingFrequency(), 2000.0, 0.0,
                             "stated times unstated keeps the stated rate");
        failed |= checkClose((unstated * lowPass).getSamplingFrequency(), 2000.0, 0.0,
                             "and so does unstated times stated");
        failed |= check((unstated * unstated).getSamplingFrequency() == 0.0,
                        "unstated times unstated is still unstated");

        // The cascade is still the product of the two responses, so propagating the rate has not
        // moved a coefficient: in decibels the gain of a product is the sum of the gains, at every
        // point on the circle.
        const double points[]{ 0.0, 0.05, 0.4, 1.7, 3.0 };
        for (const double w : points) {
            failed |= checkClose(bandPass.getGainAt(w), lowPass.getGainAt(w) + highPass.getGainAt(w), 1e-9,
                                 "the cascade's gain is the sum of its sections' at w = "
                                     + atFullPrecision(w) + " dB");
        }
        return failed ? 1 : 0;
    }

    int runMultiplyRejectsMismatchedSamplingFrequency() {
        bool failed{ false };
        // Two designs at different rates are not a cascade of anything: the coefficients of one of
        // them mean different frequencies from the coefficients of the other, and quietly picking
        // either rate would make every later answer wrong by that ratio.
        const std::vector<double> numerator{ 0.9565, -1.9131, 0.9565 };
        const std::vector<double> denominator{ 1.0, -1.9112, 0.9150 };
        const TransferFunction<double> atOneKilohertz(numerator, denominator, 1000.0);
        const TransferFunction<double> atTwoKilohertz(numerator, denominator, 2000.0);

        failed |= checkThrows([&]{ const TransferFunction<double> product(atOneKilohertz * atTwoKilohertz);
                                   static_cast<void>(product.getSamplingFrequency()); },
                              "sampling",
                              "1000 Hz times 2000 Hz throws");
        failed |= checkThrows([&]{ const TransferFunction<double> product(atOneKilohertz * atTwoKilohertz);
                                   static_cast<void>(product.getSamplingFrequency()); },
                              "got 1000 and 2000",
                              "and the message names both rates");
        failed |= checkThrows([&]{ const TransferFunction<double> product(atTwoKilohertz * atOneKilohertz);
                                   static_cast<void>(product.getSamplingFrequency()); },
                              "got 2000 and 1000",
                              "in the order they were multiplied");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "rejectsZeroLeadingDenominator", &runRejectsZeroLeadingDenominator },
        { "rejectsTinyLeadingDenominator", &runRejectsTinyLeadingDenominator },
        { "rejectsNonFiniteCoefficients", &runRejectsNonFiniteCoefficients },
        { "multiplyPropagatesSamplingFrequency", &runMultiplyPropagatesSamplingFrequency },
        { "multiplyRejectsMismatchedSamplingFrequency", &runMultiplyRejectsMismatchedSamplingFrequency },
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
