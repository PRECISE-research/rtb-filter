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

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
#include <numbers>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/TransferFunction.h"
#include "support/Check.h"
#include "support/goldens/FrequencyResponse.h"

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

        // The positive half. A denominator whose leading coefficient is non-zero is accepted; what
        // the normalisation it enables then does to the coefficients is normalisesToA0's case.
        const TransferFunction<double> accepted(numerator, Polynomial<double>({ 4.0, 2.0 }));
        failed |= check(accepted.getDenominatorSize() == 2,
                        "a denominator that leads with 4 is accepted");
        return failed ? 1 : 0;
    }

    int runNormalisesToA0() {
        bool failed{ false };
        // A transfer function is stored with a0 = 1, because that is the form the recurrence
        // y[n] = sum_k b_k x[n-k] - sum_{k>0} a_k y[n-k] needs: it has divided through by a0
        // already. Scaling B and A by the same number does not change H(z), which is the identity
        // this case measures against -- the normalisation has to move every coefficient and no
        // answer.
        const Polynomial<double> numerator({ 1.0, 2.0 });
        const Polynomial<double> denominator({ 4.0, 2.0 });

        const TransferFunction<double> scaledByFour(numerator, denominator);
        failed |= checkClose(scaledByFour.getDenominatorCoefficient(0).real(), 1.0, 0.0,
                             "a denominator that leads with 4 is normalised to a0 = 1 exactly");
        failed |= checkClose(scaledByFour.getDenominatorCoefficient(1).real(), 0.5, 0.0,
                             "and the coefficient below it is divided by the same 4");
        failed |= checkClose(scaledByFour.getNumeratorCoefficient(0).real(), 0.25, 0.0,
                             "and so is the numerator's first coefficient");
        failed |= checkClose(scaledByFour.getNumeratorCoefficient(1).real(), 0.5, 0.0,
                             "and its second");

        // A negative leading coefficient normalises to +1 and puts its sign on everything else,
        // which is what dividing by it means and is not what clamping a0 to 1 would do.
        const TransferFunction<double> negativeLead(numerator, Polynomial<double>({ -2.0, 1.0 }));
        failed |= checkClose(negativeLead.getDenominatorCoefficient(0).real(), 1.0, 0.0,
                             "a denominator that leads with -2 normalises to a0 = +1");
        failed |= checkClose(negativeLead.getDenominatorCoefficient(1).real(), -0.5, 0.0,
                             "and the sign lands on the coefficient below it");
        failed |= checkClose(negativeLead.getNumeratorCoefficient(0).real(), -0.5, 0.0,
                             "and on the numerator");

        // A complex a0 divides by a complex number, so its imaginary part has to disappear rather
        // than merely shrink.
        const TransferFunction<double> complexLead(
            std::vector<Complex>{ Complex(1.0, 0.0) },
            std::vector<Complex>{ Complex(0.0, 2.0), Complex(1.0, 0.0) });
        failed |= checkClose(complexLead.getDenominatorCoefficient(0).real(), 1.0, 0.0,
                             "a denominator that leads with 2j normalises to a0 = 1");
        failed |= checkClose(complexLead.getDenominatorCoefficient(0).imag(), 0.0, 0.0,
                             "with nothing left in its imaginary part");

        // And no answer moves: B(z)/A(z) is invariant under scaling both by the same number, so the
        // normalised object has the same gain as the ratio of the polynomials it was handed. The
        // magnitude rather than the complex response, because the magnitude is where a scale factor
        // would show -- dividing only the denominator by 4 moves it by 20*log10(4) = 12 dB -- and
        // because it says the same thing under either sign convention for a real design.
        double worst{ 0.0 };
        for (const double w : { 0.0, 0.3, 1.1, 2.7, 3.0 }) {
            const Complex zInverse(std::cos(w), -std::sin(w));
            const Complex asHanded{ numerator.evaluateAt(zInverse) / denominator.evaluateAt(zInverse) };
            worst = std::max(worst,
                             std::abs(scaledByFour.getGainAt(w) - 20.0 * std::log10(std::abs(asHanded))));
        }
        failed |= checkClose(worst, 0.0, 1e-13,
                             "and the normalised gain is the gain of the ratio it was handed, worst distance in dB");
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

    // The cascade's sampling frequency, or a NaN when operator* refused the pair. Spelled out so
    // that an assertion about a cascade that should NOT throw fails by name rather than terminating
    // the case with an uncaught exception, which says far less about what moved.
    [[nodiscard]] double cascadedSamplingFrequency(const TransferFunction<double>& left,
                                                   const TransferFunction<double>& right) {
        try {
            return (left * right).getSamplingFrequency();
        } catch (const std::invalid_argument&) {
            return std::numeric_limits<double>::quiet_NaN();
        }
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

        // One rate computed and one written is the same rate. A consumer that recovers its rate
        // from a recording's own timestamps has 2000.0000000001094 on one side of a cascade and the
        // literal 2000 on the other, and an == comparison called that a disagreement and threw.
        // The drift is built here rather than pasted: a single division is correctly rounded and
        // comes back exact, so it takes an accumulated sum to produce one.
        double elapsed{ 0.0 };
        for (std::size_t i = 0; i < 2000; ++i)
            elapsed += 0.0005;
        const TransferFunction<double> computedRate(numerator, denominator, 2000.0 / elapsed);
        const TransferFunction<double> writtenRate(numerator, denominator, 2000.0);
        failed |= check(computedRate.getSamplingFrequency() != writtenRate.getSamplingFrequency(),
                        "2000 samples of 0.0005 s summed give a rate that is not bitwise 2000, got "
                            + atFullPrecision(computedRate.getSamplingFrequency()));
        const double leftFirst{ cascadedSamplingFrequency(computedRate, writtenRate) };
        failed |= check(leftFirst == computedRate.getSamplingFrequency(),
                        "and cascading the two keeps the left operand's rate rather than throwing, got "
                            + atFullPrecision(leftFirst));
        const double rightFirst{ cascadedSamplingFrequency(writtenRate, computedRate) };
        failed |= check(rightFirst == 2000.0,
                        "whichever way round they are written, got " + atFullPrecision(rightFirst));

        // Where the line is. 1e-9 relative apart is the same rate; 1e-8 apart is two rates, and
        // pinning both sides keeps the tolerance from growing into one that hides a real mismatch.
        const TransferFunction<double> justInside(numerator, denominator, 2000.0 * (1.0 + 5e-10));
        const double inside{ cascadedSamplingFrequency(writtenRate, justInside) };
        failed |= check(inside == 2000.0,
                        "half a part in 1e9 is the same rate, got " + atFullPrecision(inside));
        const TransferFunction<double> justOutside(numerator, denominator, 2000.0 * (1.0 + 1e-8));
        failed |= checkThrows([&]{ const TransferFunction<double> product(writtenRate * justOutside);
                                   static_cast<void>(product.getSamplingFrequency()); },
                              "must agree",
                              "and ten parts in 1e9 are two rates");

        // A non-finite rate is neither an agreement nor a disagreement, and saying "must agree ...,
        // got nan and nan" named the wrong problem: two NaNs do not differ, they are unusable.
        const double notANumber{ std::numeric_limits<double>::quiet_NaN() };
        TransferFunction<double> noRate(numerator, denominator);
        noRate.setSamplingFrequency(notANumber);
        failed |= checkThrows([&]{ const TransferFunction<double> product(noRate * noRate);
                                   static_cast<void>(product.getSamplingFrequency()); },
                              "must be a finite number",
                              "a NaN rate is refused for being unusable, not for disagreeing");
        failed |= checkThrows([&]{ const TransferFunction<double> product(writtenRate * noRate);
                                   static_cast<void>(product.getSamplingFrequency()); },
                              "must be a finite number",
                              "and so is a NaN against a good rate");
        return failed ? 1 : 0;
    }


    // b = {1, 0.5j}, a = {1, -0.3 + 0.2j}. Complex coefficients are not conjugate-symmetric, so
    // H(e^{-jw}) and H(e^{+jw}) are different numbers and the two conventions stop agreeing.
    [[nodiscard]] TransferFunction<double> complexDesign() {
        return TransferFunction<double>(
            fromInterleaved(goldens::complexNumerator, goldens::complexNumeratorSize),
            fromInterleaved(goldens::complexDenominator, goldens::complexDenominatorSize),
            1000.0);
    }

    // The response is a point in the complex plane, so the distance between the two points relative
    // to the size of the answer is what matters. Comparing the magnitude and the phase separately
    // would demand thirteen digits of a phase that is only well determined where the magnitude is.
    [[nodiscard]] double relativeDistance(Complex got, Complex want) {
        const double scale = std::abs(want);
        return (scale > 0.0) ? std::abs(got - want) / scale : std::abs(got - want);
    }

    int runResponseMatchesScipyReal() {
        bool failed{ false };
        // A real 4th-order Butterworth over the 32-point log grid. For real coefficients the two
        // sign conventions give conjugate responses and therefore the same magnitude, so these
        // numbers are exactly the ones that must NOT move: this case is the other half of
        // legacyBehaviour.frequencyResponseSignConvention.
        const TransferFunction<double> design(realDesign());
        // One grid point out of 32 is skipped, and it is worth knowing why. At w = 3.1410 the
        // golden magnitude is 1.2304309220784123e-21: the numerator {1.2e-7, 4.8e-7, 7.2e-7, 4.8e-7,
        // 1.2e-7} evaluated near z = -1 is an alternating sum that cancels to nothing, so its
        // relative error there is 100 % for any implementation. Both answers are a null, and that
        // is what is asserted instead.
        const double nullThreshold{ 1e-12 };
        double worst{ 0.0 };
        std::size_t compared{ 0 };
        for (std::size_t i = 0; i < goldens::responseGridPointCount; ++i) {
            const double radiansPerSample = goldens::responseGridRadiansPerSample[i];
            const Complex got(design.getResponseAt(radiansPerSample));
            if (goldens::realMagnitude[i] < nullThreshold) {
                failed |= check(std::abs(got) < nullThreshold,
                                "grid point " + std::to_string(i) + " is a null in both, got |H| = "
                                    + atFullPrecision(std::abs(got)));
                continue;
            }
            const Complex want(std::polar(goldens::realMagnitude[i], goldens::realPhaseRad[i]));
            worst = std::max(worst, relativeDistance(got, want));
            ++compared;
        }
        failed |= check(compared == goldens::responseGridPointCount - 1,
                        "31 of the 32 grid points are compared against scipy");
        // Worst measured 4.6e-10 relative, the same on MSVC 14.44 and GCC 11.4 and the same again
        // from an independent Horner in numpy, so it is the coefficients and not the evaluation.
        // A 4th-order Butterworth at 6 Hz for a 1 kHz rate has a denominator of
        // {1, -3.918, 5.757, -3.761, 0.922} whose value near DC is 1e-7 of its largest term: nine
        // digits go in the cancellation, whichever order the sum is taken in. That is the expanded
        // direct form losing accuracy, which is why designs are cascaded as second-order sections;
        // 1e-9 is above it and still four orders below any sign or convention error, which moves
        // the phase by twice itself.
        failed |= checkClose(worst, 0.0, 1e-9,
                             "the real response agrees with scipy.signal.freqz over the grid, worst relative distance");

        // The single point the goldens state separately, with the magnitude and the phase apart, so
        // that a failure says which of the two moved.
        failed |= checkCloseRel(std::abs(design.getResponseAt(goldens::counterExampleRadiansPerSample)),
                                goldens::realMagnitudeAtCounterExample, 1e-10,
                                "and |H| at 20 Hz agrees");
        failed |= checkClose(design.getPhaseAt(goldens::counterExampleRadiansPerSample),
                             goldens::realPhaseRadAtCounterExample, 1e-10,
                             "and so does the phase, which keeps its sign");
        return failed ? 1 : 0;
    }

    int runResponseMatchesScipyComplex() {
        bool failed{ false };
        // The case the sign convention was wrong for. With complex coefficients H(e^{-jw}) is not
        // the conjugate of H(e^{+jw}), so evaluating at the wrong point and negating the phase
        // afterwards no longer cancels: at exactly w = 2*pi*20/1000 the previous code returned
        // |H| = 1.5234253 and a phase of -0.2536208 rad where scipy gives 1.5334738 and +0.1229965.
        // Those two are a measurement of the previous code at that w, not of it at w = 0.12566.
        const TransferFunction<double> design(complexDesign());
        double worst{ 0.0 };
        for (std::size_t i = 0; i < goldens::responseGridPointCount; ++i) {
            const double radiansPerSample = goldens::responseGridRadiansPerSample[i];
            const Complex want(std::polar(goldens::complexMagnitude[i], goldens::complexPhaseRad[i]));
            worst = std::max(worst, relativeDistance(design.getResponseAt(radiansPerSample), want));
        }
        // Worst measured 2.9e-16 relative on MSVC 14.44 and on GCC 11.4: these are two-term
        // polynomials, so there is almost nothing to accumulate.
        failed |= checkClose(worst, 0.0, 1e-13,
                             "the complex response agrees with scipy.signal.freqz over the grid, worst relative distance");

        failed |= checkCloseRel(std::abs(design.getResponseAt(goldens::counterExampleRadiansPerSample)),
                                goldens::complexMagnitudeAtCounterExample, 1e-13,
                                "|H| at 20 Hz is scipy's 1.5334738 and not the previous 1.5234253");
        failed |= checkClose(design.getPhaseAt(goldens::counterExampleRadiansPerSample),
                             goldens::complexPhaseRadAtCounterExample, 1e-13,
                             "and the phase is +0.1229965 rad and not -0.2536208");
        failed |= check(design.getPhaseAt(goldens::counterExampleRadiansPerSample) > 0.0,
                        "which is on the other side of zero");

        // The decibel gain is the same response read differently, so it has to follow.
        failed |= checkClose(design.getGainAt(goldens::counterExampleRadiansPerSample),
                             20.0 * std::log10(goldens::complexMagnitudeAtCounterExample), 1e-12,
                             "and the gain in decibels follows the magnitude");
        return failed ? 1 : 0;
    }

    int runGetBodeThrowsWithoutSamplingFrequency() {
        bool failed{ false };
        // Without a sampling frequency the Bode grid has no points, and the loop simply produced
        // none: the caller got three empty vectors and no reason. Most transfer functions built
        // from pasted coefficients are in exactly that state.
        const std::vector<double> numerator{ 0.9565, -1.9131, 0.9565 };
        const std::vector<double> denominator{ 1.0, -1.9112, 0.9150 };
        const TransferFunction<double> unstated(numerator, denominator);
        std::vector<double> xValues, gain, phase;

        failed |= checkThrows([&]{ unstated.getBode(xValues, gain, phase); },
                              "sampling frequency above 2 Hz",
                              "getBode on a transfer function with no sampling frequency throws");
        failed |= checkThrows([&]{ unstated.getBode(xValues, gain, phase); },
                              "samplingFrequency=0",
                              "and the message names the value");
        TransferFunction<double> negative(numerator, denominator);
        negative.setSamplingFrequency(-1000.0);
        failed |= checkThrows([&]{ negative.getBode(xValues, gain, phase); },
                              "samplingFrequency=-1000",
                              "and a negative rate is refused by the same test");

        // The rates the grid is empty for rather than the rates it is missing for. The loop runs
        // i = 1 up to ceil(fs/2), so it produces nothing at all for any rate of 2 Hz or less, and
        // a guard that only tested fs > 0 left those three returning three empty vectors and no
        // reason -- the exact thing the guard exists to stop.
        for (const double rate : { 2.0, 1.0, 0.5 }) {
            TransferFunction<double> tooSlow(numerator, denominator);
            tooSlow.setSamplingFrequency(rate);
            failed |= checkThrows([&]{ tooSlow.getBode(xValues, gain, phase); },
                                  "samplingFrequency=" + atFullPrecision(rate),
                                  "fs = " + atFullPrecision(rate) + " has no grid point below Nyquist and throws");
        }
        // Just above the line there is a grid, and it has exactly the one point the rate allows.
        TransferFunction<double> justAboveTwo(numerator, denominator);
        justAboveTwo.setSamplingFrequency(2.5);
        justAboveTwo.getBode(xValues, gain, phase);
        failed |= check(xValues.size() == 1 && std::abs(xValues[0] - 1.0) == 0.0,
                        "fs = 2.5 gives exactly one point, at 1 Hz, got "
                            + std::to_string(xValues.size()));

        // And bounded above, because the loop counts to ceil(fs/2) in an integer. Measured on the
        // unguarded form, fs = 9e9 came back with 205032704 points from an undefined conversion.
        TransferFunction<double> tooFast(numerator, denominator);
        tooFast.setSamplingFrequency(9e9);
        failed |= checkThrows([&]{ tooFast.getBode(xValues, gain, phase); },
                              "samplingFrequency=9000000000",
                              "a rate past the top of the grid throws rather than truncating");
        TransferFunction<double> justOverTheTop(numerator, denominator);
        justOverTheTop.setSamplingFrequency(1.000000001e9);
        failed |= checkThrows([&]{ justOverTheTop.getBode(xValues, gain, phase); },
                              "at most 1000000000 Hz",
                              "and the line is at 1e9, named in the message");

        // The positive half, and the reason the evaluation was folded into one call per point: the
        // three vectors have to agree point by point with the observers they replaced. That is a
        // comparison against this library rather than against scipy, and it is worth saying what
        // makes it sound: getGainAt and getPhaseAt are themselves pinned against scipy.signal.freqz
        // in responseMatchesScipyReal and responseMatchesScipyComplex, so what is checked here is
        // only that getBode reads the same response the same way.
        const TransferFunction<double> stated(numerator, denominator, 2000.0);
        stated.getBode(xValues, gain, phase);
        failed |= check(xValues.size() == 999 && gain.size() == 999 && phase.size() == 999,
                        "getBode fills one point per hertz up to Nyquist, got "
                            + std::to_string(xValues.size()));
        double worstGain{ 0.0 };
        double worstPhase{ 0.0 };
        for (std::size_t i = 0; i < xValues.size(); ++i) {
            // Spelled exactly as getBode spells it. "2*pi*i/fs" and "2*pi/fs*i" are the same
            // number in algebra and differ in the last bits, which is enough to move the gain in
            // the stopband by 4e-13 and make a zero-tolerance comparison fail for no reason.
            const double radiansPerSample = 2 * std::numbers::pi / 2000.0 * xValues[i];
            worstGain = std::max(worstGain, std::abs(gain[i] - stated.getGainAt(radiansPerSample)));
            worstPhase = std::max(worstPhase, std::abs(phase[i] - stated.getPhaseAt(radiansPerSample)));
        }
        failed |= checkClose(worstGain, 0.0, 0.0, "and every gain is exactly getGainAt at that point");
        failed |= checkClose(worstPhase, 0.0, 0.0, "and every phase is exactly getPhaseAt");
        return failed ? 1 : 0;
    }


    int runGainIsFlooredAtTransmissionZero() {
        bool failed{ false };
        // A transmission zero makes |H| exactly zero, and 20*log10(0) is -inf. A notch at its own
        // centre, an FIR null and a comb tooth all land there, so the filters that do their job
        // best were the ones whose gain could not be plotted, averaged or compared. The floor is
        // 1e-20, which is -400 dB: 380 dB below anything a double-precision filter resolves.
        const double floorDecibels{ -400.0 };

        // A single zero at z = 1: H(1) = 1 - 1, exactly zero in any arithmetic.
        const TransferFunction<double> differencer(std::vector<double>{ 1.0, -1.0 },
                                                   std::vector<double>{ 1.0 });
        failed |= checkClose(std::abs(differencer.getResponseAt(0.0)), 0.0, 0.0,
                             "1 - z^-1 has a response of exactly zero at DC");
        const double atZero{ differencer.getGainAt(0.0) };
        failed |= check(std::isfinite(atZero), "and its gain there is a finite number");
        failed |= checkClose(atZero, floorDecibels, 1e-9, "which is the -400 dB floor");

        // Just off the zero the gain is the real thing and nowhere near the floor, so the floor is
        // a floor and not a clamp on everything.
        const double nearZero{ differencer.getGainAt(1e-4) };
        failed |= check(nearZero > -100.0 && nearZero < -60.0,
                        "a little away from the zero the gain is the real -80 dB, got "
                            + atFullPrecision(nearZero));
        failed |= checkClose(differencer.getGainAt(std::numbers::pi), 20.0 * std::log10(2.0), 1e-12,
                             "and at Nyquist it is 20*log10(2)");

        // getBode reads the same floor, because it shares the conversion. The transfer function
        // that is zero everywhere is the only one whose response is exactly zero at every grid
        // point: a notch designed to null one grid frequency does not, because 2*pi*i/fs is not
        // exactly pi/2 in binary and its response there comes out at 3e-16 rather than 0.
        const TransferFunction<double> silence(std::vector<double>{ 0.0 },
                                               std::vector<double>{ 1.0 }, 100.0);
        std::vector<double> xValues, gain, phase;
        silence.getBode(xValues, gain, phase);
        failed |= check(!gain.empty(), "getBode on the zero transfer function reports a grid");
        bool everyGainIsTheFloor{ !gain.empty() };
        for (std::size_t i = 0; i < gain.size(); ++i)
            everyGainIsTheFloor = everyGainIsTheFloor && std::isfinite(gain[i])
                                  && std::abs(gain[i] - floorDecibels) <= 1e-9;
        failed |= check(everyGainIsTheFloor,
                        "and every one of its " + std::to_string(gain.size())
                            + " gains is the finite -400 dB floor rather than -inf");

        // The notch that very nearly nulls a grid point, for contrast: -310 dB is a real number
        // that the floor must NOT round up to itself.
        const TransferFunction<double> quarterRateNotch(std::vector<double>{ 1.0, 0.0, 1.0 },
                                                        std::vector<double>{ 1.0 }, 100.0);
        const double atNearNull{ quarterRateNotch.getGainAt(2 * std::numbers::pi / 100.0 * 25.0) };
        failed |= check(atNearNull < -300.0 && atNearNull > floorDecibels,
                        "a near-null is left where it is, got " + atFullPrecision(atNearNull));
        return failed ? 1 : 0;
    }


    // How many coefficients the real view has, or 0 when the design refused to be read as real.
    // So that an assertion about a design that SHOULD be real fails by name and prints what it got,
    // instead of terminating the case with an uncaught exception.
    template <typename Rational>
    [[nodiscard]] std::size_t realViewSizes(const Rational& tf) {
        try {
            return tf.getRealNumerator().size() + tf.getRealDenominator().size();
        } catch (const std::invalid_argument&) {
            return 0;
        }
    }

    int runRealCoefficientAccess() {
        bool failed{ false };
        // Run-time filtering in this library is real-valued, so the coefficients a filter needs are
        // real numbers; Polynomial stays complex because analysis wants it. These two accessors are
        // the bridge, and what they do about an imaginary part is the decision worth pinning.
        const std::vector<double> numerator{ 0.9565, -1.9131, 0.9565 };
        const std::vector<double> denominator{ 1.0, -1.9112, 0.9150 };
        const TransferFunction<double> real(numerator, denominator, 2000.0);

        failed |= check(real.getRealNumerator().size() == 3 && real.getRealDenominator().size() == 3,
                        "a real design hands back all of its coefficients");
        for (std::size_t i = 0; i < 3; ++i) {
            failed |= checkClose(real.getRealNumerator()[i], numerator[i], 0.0,
                                 "numerator coefficient " + std::to_string(i) + " comes back exactly");
            failed |= checkClose(real.getRealDenominator()[i], denominator[i], 0.0,
                                 "and denominator coefficient " + std::to_string(i));
        }
        // By reference, so a caller can hold one without copying it on every call.
        failed |= check(&real.getRealNumerator() == &real.getRealNumerator(),
                        "and the same vector every time, not a copy");

        // An exactly zero imaginary part is real at any scale, and so is round-off below
        // 4096 ulp of T times max(1, |real|), which is 9.1e-13 for double: expanding conjugate pole
        // pairs leaves 1e-17 where zero belongs, and refusing that would refuse designs that are
        // real by construction.
        const TransferFunction<double> roundOff(
            std::vector<Complex>{ Complex(1.0, 0.0), Complex(2.0, 1e-17), Complex(1e-7, 1e-14) },
            std::vector<Complex>{ Complex(1.0, 0.0) });
        failed |= check(roundOff.getRealNumerator().size() == 3,
                        "imaginary round-off below the bound is dropped rather than refused");
        failed |= checkClose(roundOff.getRealNumerator()[1], 2.0, 0.0,
                             "and the real part is what comes back");

        // Above the bound it is a genuinely complex design, and dropping the imaginary part would
        // filter a signal with coefficients nobody wrote.
        const TransferFunction<double> genuinelyComplex(
            std::vector<Complex>{ Complex(1.0, 0.0), Complex(0.0, 0.5) },
            std::vector<Complex>{ Complex(1.0, 0.0), Complex(-0.3, 0.2) }, 1000.0);
        failed |= checkThrows([&]{ static_cast<void>(genuinelyComplex.getRealNumerator().size()); },
                              "genuinely complex coefficient",
                              "a complex numerator refuses to be read as real");
        failed |= checkThrows([&]{ static_cast<void>(genuinelyComplex.getRealNumerator().size()); },
                              "numerator[1]=(0, 0.5)",
                              "and the message names the index and the value");
        failed |= checkThrows([&]{ static_cast<void>(genuinelyComplex.getRealDenominator().size()); },
                              "denominator[1]=(-0.29999999999999999, 0.20000000000000001)",
                              "and so does the denominator's");
        // The bound is relative below 1, not absolute: 2e-12 against a real part of 1e-7 is over it.
        const TransferFunction<double> justOver(
            std::vector<Complex>{ Complex(1e-7, 2e-12) }, std::vector<Complex>{ Complex(1.0, 0.0) });
        failed |= checkThrows([&]{ static_cast<void>(justOver.getRealNumerator().size()); },
                              "numerator[0]",
                              "2e-12 of imaginary part is over the bound");

        // A complex transfer function is still a perfectly good object for analysis: only the real
        // view of it is refused.
        failed |= check(std::abs(genuinelyComplex.getResponseAt(0.1)) > 0.0,
                        "and the complex design still answers about its response");

        // The same rule in float, which is why the bound is in ulp and not a constant. Expanding a
        // Butterworth's poles one root at a time leaves up to 2.6e-8 of imaginary part in
        // complex64 -- 0.22 ulp of float, and 26000x over a 1e-12 bound -- so a constant tuned to
        // double refuses designs that are real by construction as soon as T is float.
        typedef std::complex<float> ComplexFloat;
        const TransferFunction<float> realInFloat(
            std::vector<ComplexFloat>{ ComplexFloat(1.0f, 0.0f), ComplexFloat(2.0f, 2.6e-8f) },
            std::vector<ComplexFloat>{ ComplexFloat(1.0f, 0.0f), ComplexFloat(-0.5f, 3.7e-9f) });
        const std::size_t floatSizes{ realViewSizes(realInFloat) };
        failed |= check(floatSizes == 4,
                        "a float design carrying its own expansion round-off is read as real, got "
                            + std::to_string(floatSizes) + " coefficients across the two");
        if (floatSizes == 4) {
            failed |= checkClose(realInFloat.getRealDenominator()[1], -0.5, 1e-7,
                                 "and the real part is what comes back");
        }
        // And float's bound is 4.9e-4, so something an order above it is still refused.
        const TransferFunction<float> complexInFloat(
            std::vector<ComplexFloat>{ ComplexFloat(1.0f, 0.0f), ComplexFloat(2.0f, 5e-3f) },
            std::vector<ComplexFloat>{ ComplexFloat(1.0f, 0.0f) });
        failed |= checkThrows([&]{ static_cast<void>(complexInFloat.getRealNumerator().size()); },
                              "numerator[1]",
                              "and 5e-3 of imaginary part in a float design is still complex");
        return failed ? 1 : 0;
    }

    int runConstAccessorsCompile() {
        bool failed{ false };
        // Every observer has to work on a const object: a const transfer function must be able to
        // answer questions about itself, and a getter that returned by value would let
        // tf.getNumerator() be modified and the write lost.
        const TransferFunction<double> design(realDesign());

        static_assert(std::is_same_v<decltype(design.getNumerator()), const Polynomial<double>&>);
        static_assert(std::is_same_v<decltype(design.getDenominator()), const Polynomial<double>&>);
        static_assert(std::is_same_v<decltype(design.getRealNumerator()), const std::vector<double>&>);
        static_assert(noexcept(design.getNumerator()));
        static_assert(noexcept(design.getDenominator()));

        failed |= check(design.getNumerator().getSize() == goldens::realNumeratorSize,
                        "a const transfer function hands back its numerator polynomial");
        failed |= check(design.getDenominator().getSize() == goldens::realDenominatorSize,
                        "and its denominator polynomial");
        failed |= check(&design.getNumerator() == &design.getNumerator(),
                        "by reference, not by value");

        // The polynomial and the coefficient observers are two views of one thing, so they have to
        // agree exactly.
        for (std::size_t i = 0; i < design.getNumeratorSize(); ++i) {
            failed |= check(design.getNumerator().getCoefficient(i) == design.getNumeratorCoefficient(i),
                            "numerator coefficient " + std::to_string(i) + " agrees between the two views");
            failed |= checkClose(design.getRealNumerator()[i],
                                 design.getNumeratorCoefficient(i).real(), 0.0,
                                 "and so does the real view");
        }
        // And evaluating the numerator polynomial at a point on the circle is the numerator of the
        // response, which is what having the polynomial by reference is for.
        const Complex zInverse(std::cos(0.3), -std::sin(0.3));
        failed |= check(design.getNumerator().evaluateAt(zInverse)
                            / design.getDenominator().evaluateAt(zInverse)
                        == design.getResponseAt(0.3),
                        "and the two polynomials rebuild the response exactly");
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
        { "normalisesToA0", &runNormalisesToA0 },
        { "multiplyPropagatesSamplingFrequency", &runMultiplyPropagatesSamplingFrequency },
        { "multiplyRejectsMismatchedSamplingFrequency", &runMultiplyRejectsMismatchedSamplingFrequency },
        { "responseMatchesScipyReal", &runResponseMatchesScipyReal },
        { "responseMatchesScipyComplex", &runResponseMatchesScipyComplex },
        { "getBodeThrowsWithoutSamplingFrequency", &runGetBodeThrowsWithoutSamplingFrequency },
        { "gainIsFlooredAtTransmissionZero", &runGainIsFlooredAtTransmissionZero },
        { "realCoefficientAccess", &runRealCoefficientAccess },
        { "constAccessorsCompile", &runConstAccessorsCompile },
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
