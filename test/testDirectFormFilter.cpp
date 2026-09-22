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

// The general (b, a) path.
//
// The oracle is scipy.signal.lfilter on the five golden coefficient sets -- two Butterworth
// low-passes, a 20-tap moving average, a single tap and the 6th-order 50 Hz notch at 10240 Hz a
// downstream package designs in MATLAB -- and NOT the direct form I this replaces. Gating the
// rewrite on the old implementation would have pinned its round-off; the old form already loses
// about seven digits at order 8, which is measured in testLegacyBehaviour.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
#include <span>
#include <sstream>
#include <string>
#include <vector>

#include "rtb/Filter/DirectFormFilter.h"
#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/TransferFunction.h"
#include "support/Check.h"
#include "support/Signals.h"
#include "support/goldens/Filtering.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    // Written as a function returning the object rather than spelled out at each call site:
    // "TransferFunction<double> d(Polynomial<double>(b), Polynomial<double>(a));" declares a
    // FUNCTION, not an object, and the error the compiler then reports is about the member access
    // three lines later and says nothing about parsing. In a return statement there is nothing to
    // disambiguate. One template serves both coefficient types, which are distinct and never
    // ambiguous.
    template <typename Coefficient>
    [[nodiscard]] TransferFunction<double> designFrom(const std::vector<Coefficient>& numerator,
                                                     const std::vector<Coefficient>& denominator) {
        return TransferFunction<double>(Polynomial<double>(numerator), Polynomial<double>(denominator));
    }

    template <std::floating_point T>
    [[nodiscard]] TransferFunction<T> designFromGolden(const goldens::TransferFunctionCase& golden) {
        return TransferFunction<T>(Polynomial<T>(fromGolden<T>(golden.numerator, golden.numeratorSize)),
                                   Polynomial<T>(fromGolden<T>(golden.denominator, golden.denominatorSize)));
    }

    // Per case, because the five designs are not equally conditioned and one tolerance for all of
    // them would either pass a broken notch or fail a correct Butterworth. Measured worst absolute
    // difference from scipy.signal.lfilter over the impulse, step and noise signals:
    //
    //   case                                          MSVC 14.44      GCC 11.4
    //   butterworth order 2, 6 Hz at 1000 Hz          0               0
    //   butterworth order 4, 6 Hz at 1000 Hz          0               0
    //   20-tap moving average                         1.110223e-16    1.110223e-16
    //   single-tap fir, gain 0.7                      0               0
    //   6th-order 50 Hz notch at 10240 Hz             0               0
    //
    // Four of the five are bit-for-bit on both compilers: this class runs the same transposed
    // recursion in the same accumulation order scipy does. The moving average is one ulp out because scipy takes a
    // separate code path when the denominator has a single tap.
    //
    // The tolerances are NOT those measurements. They are set to where a difference stops being
    // round-off and starts being a defect, which is a property of the case and not of the compiler:
    // 1e-12 for the three well-conditioned designs, and 1e-5 for the notch, whose coefficients span
    // enough magnitude that the same recursion in a different accumulation order moves it by 5.4e-6
    // and a fused multiply-add is free to do the same. A wrong sign, a dropped tap or an off-by-one
    // in the state moves every one of these cases by a number of order the signal itself.
    constexpr double caseTolerance[]{ 1e-12, 1e-12, 1e-12, 1e-12, 1e-5 };
    static_assert(std::size(caseTolerance) == goldens::transferFunctionCaseCount);

    int runTimeDomainCase(const char* what, const double* input, std::size_t length,
                          const double* goldens::TransferFunctionCase::*output) {
        bool failed{ false };
        for (std::size_t index = 0; index < goldens::transferFunctionCaseCount; ++index) {
            const goldens::TransferFunctionCase& golden = goldens::transferFunctionCases[index];
            DirectFormFilter<double> filter(designFromGolden<double>(golden));
            const double* want = golden.*output;
            double worst{ 0.0 };
            for (std::size_t i = 0; i < length; ++i)
                worst = std::max(worst, std::abs(filter.filter(input[i]) - want[i]));
            failed |= checkClose(worst, 0.0, caseTolerance[index],
                                 std::string(what) + " matches scipy.signal.lfilter for " + golden.name);
        }
        return failed ? 1 : 0;
    }

    int runImpulseResponseMatchesScipy() {
        return runTimeDomainCase("impulse response", goldens::impulseInput, goldens::impulseLength,
                                 &goldens::TransferFunctionCase::impulseResponse);
    }

    int runStepResponseMatchesScipy() {
        return runTimeDomainCase("step response", goldens::stepInput, goldens::stepLength,
                                 &goldens::TransferFunctionCase::stepResponse);
    }

    int runNoiseResponseMatchesScipy() {
        return runTimeDomainCase("noise response", goldens::noiseInput, goldens::noiseLength,
                                 &goldens::TransferFunctionCase::noiseResponse);
    }

    int runFirFilterIsExact() {
        bool failed{ false };
        // A 20-tap moving average has no feedback at all, so its output is a sum of twenty terms
        // that a double holds exactly for these inputs; anything that indexes the delay line wrongly
        // moves it by a twentieth of the signal, not by an ulp.
        const goldens::TransferFunctionCase& golden = goldens::transferFunctionCases[2];
        DirectFormFilter<double> filter(designFromGolden<double>(golden));
        failed |= check(filter.getOrder() == 19,
                        "a 20-tap FIR has 19 state words, measured " + std::to_string(filter.getOrder()));
        failed |= check(filter.getDenominatorCoefficients().size() == 20,
                        "and its denominator is zero-padded to the numerator's length, measured "
                            + std::to_string(filter.getDenominatorCoefficients().size()));
        double worst{ 0.0 };
        for (std::size_t i = 0; i < goldens::noiseLength; ++i)
            worst = std::max(worst, std::abs(filter.filter(goldens::noiseInput[i]) - golden.noiseResponse[i]));
        failed |= checkClose(worst, 0.0, 1e-15, "and it reproduces scipy.signal.lfilter to one ulp");

        // The identity a moving average has and nothing else does: after twenty equal samples the
        // output is that sample, exactly.
        filter.resetState();
        double last{ 0.0 };
        for (std::size_t i = 0; i < 40; ++i)
            last = filter.filter(700.0);
        failed |= checkClose(last, 700.0, 1e-12, "and the mean of twenty 700s is 700");
        return failed ? 1 : 0;
    }

    int runSingleTapFir() {
        bool failed{ false };
        // A pure gain: numerator of one, denominator of one, no state at all. The sample loop has a
        // branch for exactly this, and without it the recursion reads past the end of b.
        const goldens::TransferFunctionCase& golden = goldens::transferFunctionCases[3];
        DirectFormFilter<double> filter(designFromGolden<double>(golden));
        failed |= check(filter.getOrder() == 0,
                        "a single tap has no state words, measured " + std::to_string(filter.getOrder()));
        double worst{ 0.0 };
        for (std::size_t i = 0; i < goldens::noiseLength; ++i)
            worst = std::max(worst, std::abs(filter.filter(goldens::noiseInput[i]) - golden.noiseResponse[i]));
        failed |= checkClose(worst, 0.0, 0.0, "and it is scipy.signal.lfilter exactly, sample for sample");

        // The identity: a gain of 0.7 is a gain of 0.7 on the first sample as much as on the
        // thousandth, because there is nothing to settle. Asserted against 0.7*700 and not against
        // 490, at zero tolerance: 0.7 is not a binary fraction and the product is 489.99999999999994.
        filter.resetState();
        failed |= checkClose(filter.filter(700.0), 0.7 * 700.0, 0.0,
                             "a gain of 0.7 applied to 700 is 0.7*700 on the first sample");

        // And the degenerate one below it: the default-constructed filter is the identity.
        DirectFormFilter<double> identity;
        failed |= check(identity.getOrder() == 0, "a default-constructed filter has no state either");
        failed |= checkClose(identity.filter(-3.25), -3.25, 0.0, "and passes its input through unchanged");
        return failed ? 1 : 0;
    }

    int runAcceptsRealComplexCoefficients() {
        bool failed{ false };
        // The live case from cometa_middleware: the coefficient vectors are declared
        // std::vector<std::complex<double>> and filled with real-valued literals. Those coefficients
        // ARE real -- their imaginary part is exactly zero -- and rejecting them would break a
        // shipped consumer. This is the 20 Hz second-order Butterworth high-pass at 2000 Hz from
        // cometa_yarp.cpp:186-200, with its literals as they are written there.
        const std::vector<std::complex<double>> numerator{ { 0.9565, 0.0 }, { -1.9131, 0.0 }, { 0.9565, 0.0 } };
        const std::vector<std::complex<double>> denominator{ { 1.0000, 0.0 }, { -1.9112, 0.0 }, { 0.9150, 0.0 } };
        DirectFormFilter<double> fromComplex(designFrom(numerator, denominator));

        const std::vector<double> realNumerator{ 0.9565, -1.9131, 0.9565 };
        const std::vector<double> realDenominator{ 1.0000, -1.9112, 0.9150 };
        DirectFormFilter<double> fromReal(designFrom(realNumerator, realDenominator));

        std::size_t differences{ 0 };
        for (std::size_t i = 0; i < goldens::noiseLength; ++i) {
            if (fromComplex.filter(goldens::noiseInput[i]) != fromReal.filter(goldens::noiseInput[i]))
                ++differences;
        }
        failed |= check(differences == 0,
                        "coefficients held as std::complex with a zero imaginary part filter identically to "
                        "the same numbers held as doubles, differing samples " + std::to_string(differences));

        // What the coefficients say the settled output is: 700 times H(1), which is the ratio of the
        // two coefficient sums. The literals are rounded to four decimals, so the numerator sum is
        // -1e-4 rather than the 0 an exact high-pass would have, and the constant is attenuated by a
        // factor of 38 rather than removed. Asserting the analytic value rather than "about zero" is
        // what makes this say the coefficients arrived in the right ORDER as well as with the right
        // values: a filter that had lost a tap, or applied the numerator to the feedback path, would
        // not land on this number.
        const double numeratorSum = 0.9565 - 1.9131 + 0.9565;
        const double denominatorSum = 1.0000 - 1.9112 + 0.9150;
        fromComplex.resetState();
        double last{ 0.0 };
        for (std::size_t i = 0; i < 4000; ++i)
            last = fromComplex.filter(700.0);
        failed |= checkCloseRel(last, 700.0 * numeratorSum / denominatorSum, 1e-9,
                                "and the high-pass they describe settles on 700*H(1)");
        failed |= check(std::abs(last) < 20.0,
                        "which is 38 times smaller than the constant that went in, "
                            + atFullPrecision(last));
        return failed ? 1 : 0;
    }

    int runRejectsComplexCoefficients() {
        bool failed{ false };
        const std::vector<std::complex<double>> realDenominator{ { 1.0, 0.0 }, { -0.5, 0.0 } };

        // A genuinely complex numerator coefficient, named by index and by value.
        failed |= checkThrows(
            [&] {
                const std::vector<std::complex<double>> numerator{ { 1.0, 0.0 }, { 0.0, 0.5 } };
                DirectFormFilter<double> filter(designFrom(numerator, realDenominator));
            },
            "b[1]", "a complex numerator coefficient is rejected, naming its index");

        failed |= checkThrows(
            [&] {
                const std::vector<std::complex<double>> denominator{ { 1.0, 0.0 }, { -0.3, 0.2 } };
                const std::vector<std::complex<double>> numerator{ { 1.0, 0.0 } };
                DirectFormFilter<double> filter(designFrom(numerator, denominator));
            },
            "a[1]", "and so is a complex denominator coefficient");

        failed |= checkThrows(
            [&] {
                const std::vector<std::complex<double>> numerator{ { 1.0, 0.0 }, { 0.0, 0.5 } };
                DirectFormFilter<double> filter(designFrom(numerator, realDenominator));
            },
            "real-valued", "and the message says run-time filtering is real-valued");

        // The boundary. The test is |imag| > 1e-12 * max(1, |real|), so an imaginary part twelve
        // digits below a coefficient of order one is round-off from a bilinear transform and is
        // accepted; one digit above it is a coefficient that was meant to be complex.
        {
            const std::vector<std::complex<double>> numerator{ { 1.0, 1e-14 }, { 0.5, -1e-14 } };
            DirectFormFilter<double> tolerated(designFrom(numerator, realDenominator));
            failed |= checkClose(tolerated.getNumeratorCoefficients()[0], 1.0, 0.0,
                                 "an imaginary part of 1e-14 on a coefficient of 1 is round-off and is kept");
        }
        failed |= checkThrows(
            [&] {
                const std::vector<std::complex<double>> numerator{ { 1.0, 1e-10 }, { 0.5, 0.0 } };
                DirectFormFilter<double> filter(designFrom(numerator, realDenominator));
            },
            "b[0]", "while 1e-10 on the same coefficient is not");

        // setTransferFunction must reject what the constructor rejects, and must leave the filter
        // running the design it already had rather than half of the new one.
        DirectFormFilter<double> running(
            designFromGolden<double>(goldens::transferFunctionCases[0]));
        const double before = running.filter(1.0);
        failed |= checkThrows(
            [&] {
                const std::vector<std::complex<double>> numerator{ { 1.0, 0.0 }, { 0.0, 0.5 } };
                running.setTransferFunction(designFrom(numerator, realDenominator));
            },
            "b[1]", "setTransferFunction rejects it too");
        failed |= check(running.getNumeratorCoefficients().size() == 3,
                        "and the filter still holds the design it had, coefficients "
                            + std::to_string(running.getNumeratorCoefficients().size()));
        failed |= check(before > 0.0, "the design it had produced a positive first sample, "
                                          + atFullPrecision(before));
        return failed ? 1 : 0;
    }

    int runRejectsNonFiniteCoefficients() {
        bool failed{ false };
        const double infinity = std::numeric_limits<double>::infinity();
        const double notANumber = std::numeric_limits<double>::quiet_NaN();
        const std::vector<double> realDenominator{ 1.0, -0.5 };
        const std::vector<double> one{ 1.0 };

        failed |= checkThrows(
            [&] {
                const std::vector<double> numerator{ infinity, 1.0 };
                DirectFormFilter<double> filter(designFrom(numerator, realDenominator));
            },
            "numerator coefficient must be finite",
            "an infinite numerator coefficient is rejected, naming what is wrong with it");
        failed |= checkThrows(
            [&] {
                const std::vector<double> denominator{ 1.0, notANumber };
                DirectFormFilter<double> filter(designFrom(one, denominator));
            },
            "denominator coefficient must be finite", "and so is a NaN denominator coefficient");

        // The phrases name finiteness and not just the index, because the index alone does not
        // distinguish this from the complex-coefficient message: a NaN coefficient reaches the test
        // for a real one as "nan + nani" and is refused there too, with a diagnostic that sends the
        // reader to the wrong paragraph of the header. TransferFunction refuses a non-finite
        // coefficient first; this class keeps its own finiteness test for a transfer function built
        // some other way, worded so that the same phrase fits both.

        // The case that made this a defect rather than a tidy-up. A leading denominator coefficient
        // of 1e-320 is finite and not zero, so nothing the caller wrote is out of range, yet
        // normalising by it overflows b[0]. Without a test MSVC accepted the design and produced a
        // NaN from the first sample with isLastInputFinite() still reporting true, while GCC refused
        // it with the message for a complex coefficient -- std::complex propagates the NaN into the
        // imaginary part on one implementation and not on the other. TransferFunction now refuses a
        // leading coefficient that small before the division happens.
        failed |= checkThrows(
            [&] {
                const std::vector<double> denominator{ 1e-320, 1.0 };
                DirectFormFilter<double> filter(designFrom(one, denominator));
            },
            "below the rounding error",
            "a subnormal a[0] that would overflow the normalisation is refused");

        // The other side of the boundary, so that "not finite" cannot be read as "large": a
        // coefficient of 1e10 is a number, and a filter is built from it. What that filter then
        // does is the caller's business -- it has a pole at z = -1e10 and its output runs away,
        // which is the header's point about stability. (1e300 would be refused earlier, by
        // TransferFunction, because a0 = 1 is then below the rounding error of the largest
        // denominator coefficient.)
        {
            const std::vector<double> denominator{ 1.0, 1e10 };
            DirectFormFilter<double> huge(designFrom(one, denominator));
            failed |= check(huge.getDenominatorCoefficients()[1] == 1e10,
                            "a coefficient of 1e10 is finite and is kept, got "
                                + atFullPrecision(huge.getDenominatorCoefficients()[1]));
        }

        // Rejected on the way in, so a filter that was already running keeps the design it had.
        DirectFormFilter<double> running(designFromGolden<double>(goldens::transferFunctionCases[0]));
        failed |= checkThrows(
            [&] {
                const std::vector<double> numerator{ 1.0, infinity };
                running.setTransferFunction(designFrom(numerator, realDenominator));
            },
            "numerator coefficient must be finite", "setTransferFunction rejects it too");
        failed |= check(running.getNumeratorCoefficients().size() == 3,
                        "and the filter still holds the design it had, coefficients "
                            + std::to_string(running.getNumeratorCoefficients().size()));
        return failed ? 1 : 0;
    }

    int runRejectsDegenerateTransferFunction() {
        bool failed{ false };
        const std::vector<double> one{ 1.0 };
        const std::vector<double> none;

        // The phrase is the words and not the number, because an empty polynomial is refused in two
        // places and either is a correct answer: this class refuses it, and Polynomial is gaining a
        // non-empty invariant of its own. Both messages say "must not be empty".
        //
        // There is no companion case for an empty DENOMINATOR, and that is not an oversight: a
        // TransferFunction cannot be built with one. Its constructor normalises by the leading
        // denominator coefficient and reads it through at(), so an empty denominator throws
        // std::out_of_range from there before this class sees it. The check in setTransferFunction
        // stays all the same -- it is one comparison at set-up, and the invariant belongs to the
        // class that depends on it rather than to the argument's history.
        failed |= checkThrows(
            [&] {
                DirectFormFilter<double> filter(designFrom(none, one));
            },
            "must not be empty", "an empty numerator is rejected");

        // a[0] == 0 divides through by zero. TransferFunction refuses such a denominator itself, so
        // the polynomial never reaches this class; the check in setTransferFunction stays as a second
        // line for a transfer function that was built some other way, and the phrase asserted is the
        // one both refusals share.
        failed |= checkThrows(
            [&] {
                const std::vector<double> zeroLeading{ 0.0, 1.0 };
                DirectFormFilter<double> filter(designFrom(one, zeroLeading));
            },
            "coefficient must not be zero", "a zero leading denominator coefficient is rejected");
        return failed ? 1 : 0;
    }

    // The order-4 low-pass at 6 Hz and 1000 Hz: four state words, so a block form that lost or
    // reordered one shows, and narrow enough that the state is far from the output.
    [[nodiscard]] TransferFunction<double> fourStateDesign() {
        return designFromGolden<double>(goldens::transferFunctionCases[1]);
    }

    [[nodiscard]] std::vector<double> sampleBySample(const TransferFunction<double>& design,
                                                     const std::vector<double>& input) {
        DirectFormFilter<double> filter(design);
        std::vector<double> output(input.size());
        for (std::size_t i = 0; i < input.size(); ++i)
            output[i] = filter.filter(input[i]);
        return output;
    }

    int runProcessDoesNotResetState() {
        bool failed{ false };
        const TransferFunction<double> design(fourStateDesign());
        const std::vector<double> input(fromGolden<double>(goldens::noiseInput, goldens::noiseLength));
        const std::vector<double> reference(sampleBySample(design, input));

        // Three blocks of unequal length, which is what a real acquisition looks like.
        DirectFormFilter<double> filter(design);
        std::vector<double> blockA(input.begin(), input.begin() + 37);
        std::vector<double> blockB(input.begin() + 37, input.begin() + 200);
        std::vector<double> blockC(input.begin() + 200, input.end());
        std::vector<double> outA(blockA.size()), outB(blockB.size()), outC(blockC.size());
        filter.process(std::span<const double>(blockA), std::span<double>(outA));
        filter.process(std::span<const double>(blockB), std::span<double>(outB));
        filter.process(std::span<const double>(blockC), std::span<double>(outC));

        std::vector<double> joined;
        joined.insert(joined.end(), outA.begin(), outA.end());
        joined.insert(joined.end(), outB.begin(), outB.end());
        joined.insert(joined.end(), outC.begin(), outC.end());

        std::size_t differences{ 0 };
        for (std::size_t i = 0; i < reference.size(); ++i) {
            if (joined[i] != reference[i])
                ++differences;
        }
        failed |= check(joined.size() == reference.size(), "three blocks give one sample per input sample");
        failed |= check(differences == 0,
                        "and are bit-for-bit the sample loop's answer, so process does not reset, differing "
                        "samples " + std::to_string(differences));

        // The seam is where a reset would show, and it would show as a transient and not as a last
        // bit: sample 37 of a fresh filter is nowhere near sample 37 of a running one.
        DirectFormFilter<double> restarted(design);
        std::vector<double> restartedOut(blockB.size());
        restarted.process(std::span<const double>(blockB), std::span<double>(restartedOut));
        failed |= check(std::abs(restartedOut[0] - reference[37]) > 1e-6,
                        "while a filter that HAD been reset gives a different sample 37, difference "
                            + atFullPrecision(std::abs(restartedOut[0] - reference[37])));
        return failed ? 1 : 0;
    }

    int runProcessIsInPlaceSafe() {
        bool failed{ false };
        const TransferFunction<double> design(fourStateDesign());
        const std::vector<double> input(fromGolden<double>(goldens::noiseInput, goldens::noiseLength));
        const std::vector<double> reference(sampleBySample(design, input));

        DirectFormFilter<double> twoSpans(design);
        std::vector<double> samples(input);
        twoSpans.process(std::span<const double>(samples), std::span<double>(samples));
        std::size_t differences{ 0 };
        for (std::size_t i = 0; i < reference.size(); ++i) {
            if (samples[i] != reference[i])
                ++differences;
        }
        failed |= check(differences == 0,
                        "process(in, out) with in and out the same memory matches the sample loop, differing "
                        "samples " + std::to_string(differences));

        // The single-span overload is driven in two unequal blocks rather than in one call, so that
        // the case states BOTH halves of the contract for it: in-place correctness, and that it does
        // not reset. Over one call on a freshly constructed filter a reset is a no-op, and an added
        // resetState() there would leave the assertion above green.
        DirectFormFilter<double> oneSpan(design);
        std::vector<double> firstBlock(input.begin(), input.begin() + 37);
        std::vector<double> secondBlock(input.begin() + 37, input.end());
        oneSpan.process(std::span<double>(firstBlock));
        oneSpan.process(std::span<double>(secondBlock));
        std::vector<double> alsoSamples(firstBlock);
        alsoSamples.insert(alsoSamples.end(), secondBlock.begin(), secondBlock.end());
        differences = 0;
        for (std::size_t i = 0; i < reference.size(); ++i) {
            if (alsoSamples[i] != reference[i])
                ++differences;
        }
        failed |= check(alsoSamples.size() == reference.size(),
                        "the single-span overload gives one sample per input sample");
        failed |= check(differences == 0,
                        "and two blocks of it are bit-for-bit the sample loop, so it is in-place safe and does "
                        "not reset, differing samples " + std::to_string(differences));

        DirectFormFilter<double> restarted(design);
        std::vector<double> restartedSecond(input.begin() + 37, input.end());
        restarted.process(std::span<double>(restartedSecond));
        failed |= check(std::abs(restartedSecond[0] - reference[37]) > 1e-6,
                        "while a filter that HAD been reset gives a different sample 37, difference "
                            + atFullPrecision(std::abs(restartedSecond[0] - reference[37])));
        return failed ? 1 : 0;
    }

    int runChunkedProcessEqualsOnePass() {
        bool failed{ false };
        // The statement a caller actually relies on: how a signal is cut into buffers does not change
        // the answer. Every chunk size from 1 to 64 over all five golden designs, against pass() over
        // the whole signal in one call -- pass() resets first, and a filter constructed for the
        // chunked run starts at rest, so the two begin from the same state.
        std::size_t compared{ 0 };
        std::size_t differingSamples{ 0 };
        double worst{ 0.0 };
        const std::vector<double> input(fromGolden<double>(goldens::noiseInput, goldens::noiseLength));
        for (std::size_t index = 0; index < goldens::transferFunctionCaseCount; ++index) {
            const TransferFunction<double> design(
                designFromGolden<double>(goldens::transferFunctionCases[index]));
            DirectFormFilter<double> whole(design);
            const std::vector<double> oneCall(whole.pass(input));
            for (std::size_t chunk = 1; chunk <= 64; ++chunk) {
                DirectFormFilter<double> chunked(design);
                std::vector<double> output(input.size());
                for (std::size_t start = 0; start < input.size(); start += chunk) {
                    const std::size_t length = std::min(chunk, input.size() - start);
                    chunked.process(std::span<const double>(input.data() + start, length),
                                    std::span<double>(output.data() + start, length));
                }
                ++compared;
                for (std::size_t i = 0; i < input.size(); ++i) {
                    if (output[i] != oneCall[i]) {
                        ++differingSamples;
                        worst = std::max(worst, std::abs(output[i] - oneCall[i]));
                    }
                }
            }
        }
        std::cout << "\t" << compared << " chunkings compared, worst difference "
                  << atFullPrecision(worst) << std::endl;
        failed |= check(compared == 5 * 64,
                        "every chunk size from 1 to 64 was run on all five designs, measured "
                            + std::to_string(compared));
        failed |= check(differingSamples == 0,
                        "and every chunking is bit-for-bit one long pass, differing samples "
                            + std::to_string(differingSamples));
        return failed ? 1 : 0;
    }

    int runSteadyStateInitReproducesAConstant() {
        bool failed{ false };
        // The behaviour scipy.signal.lfilter_zi exists for, asserted as behaviour: a filter seeded
        // for a constant input produces that constant's settled value from the very first sample and
        // never moves off it. The oracle is the analytic one -- the settled value is x0 times the DC
        // gain, which is the ratio of the two coefficient sums -- so nothing here is compared
        // against this library's own output.
        //
        // Measured worst |y[i] - x0*H(1)| over 400 samples of a constant 700, MSVC 14.44 and
        // GCC 11.4 agreeing to the digit:
        //
        //   butterworth order 2, 6 Hz at 1000 Hz      4.5e-13    6.5e-16 of 700
        //   butterworth order 4, 6 Hz at 1000 Hz      9.6e-08    1.4e-10 of 700
        //   20-tap moving average                     1.1e-13    1.6e-16 of 700
        //   single-tap fir, gain 0.7                  0
        //   6th-order 50 Hz notch at 10240 Hz         2.3e-02    3.3e-05 of 700
        //
        // The bands below are those with a factor of ten. They widen with the conditioning of the
        // polynomial and not with anything about the seeding: the closed form solves the fixed point
        // exactly and the recursion then walks it, and the two round differently by as much as the
        // coefficients allow. A cascade of second-order sections holds the same constant to 4.4e-10.
        const double band[]{ 1e-11, 1e-6, 1e-11, 1e-12, 2e-1 };
        static_assert(std::size(band) == goldens::transferFunctionCaseCount);

        const double level = 700.0;
        for (std::size_t index = 0; index < goldens::transferFunctionCaseCount; ++index) {
            const goldens::TransferFunctionCase& golden = goldens::transferFunctionCases[index];
            DirectFormFilter<double> filter(designFromGolden<double>(golden));

            double numeratorSum{ 0.0 };
            double denominatorSum{ 0.0 };
            for (std::size_t i = 0; i < golden.numeratorSize; ++i)
                numeratorSum += golden.numerator[i];
            for (std::size_t i = 0; i < golden.denominatorSize; ++i)
                denominatorSum += golden.denominator[i];
            const double settled = level * numeratorSum / denominatorSum;

            filter.resetState(level);
            double worst{ 0.0 };
            for (std::size_t i = 0; i < 400; ++i)
                worst = std::max(worst, std::abs(filter.filter(level) - settled));
            failed |= checkClose(worst, 0.0, band[index],
                                 std::string("a seeded filter reproduces a constant 700 from the first sample "
                                             "for ")
                                     + golden.name);
        }

        // The negative control, and the transient this removes: from rest the same order-2 design
        // starts at 0.24 N and is 281.53 N out on average over the first hundred samples of a 700 N
        // constant. Without this the assertions above would pass for a seed that did nothing and an
        // input that happened to be zero.
        DirectFormFilter<double> fromRest(designFromGolden<double>(goldens::transferFunctionCases[0]));
        const std::vector<double> constant(makeConstant<double>(400, level));
        const std::vector<double> zeroState(fromRest.pass(constant, InitialState::Zero));
        double meanError{ 0.0 };
        for (std::size_t i = 0; i < 100; ++i)
            meanError += std::abs(zeroState[i] - level) / 100.0;
        std::cout << "\tfrom rest the first output is " << atFullPrecision(zeroState.front())
                  << " and the mean error over the first 100 samples is " << atFullPrecision(meanError)
                  << std::endl;
        failed |= check(std::abs(zeroState.front() - level) > 600.0,
                        "while from rest the first output is nowhere near 700");
        failed |= checkClose(meanError, 281.53, 0.1,
                             "and the zero-state start-up transient costs 281.5 N of mean error over the "
                             "first 100 samples");
        return failed ? 1 : 0;
    }

    int runPassDefaultsToZeroState() {
        bool failed{ false };
        // The default must not move: every surveyed consumer's first hundred samples depend on it.
        // Asserted as an identity rather than as a number -- the two-argument call with Zero and the
        // one-argument call have to be the same doubles, and both have to be the sample loop from
        // rest.
        const TransferFunction<double> design(fourStateDesign());
        const std::vector<double> input(makeConstant<double>(500, 700.0));
        const std::vector<double> reference(sampleBySample(design, input));

        DirectFormFilter<double> filter(design);
        const std::vector<double> defaulted(filter.pass(input));
        const std::vector<double> explicitZero(filter.pass(input, InitialState::Zero));
        const std::vector<double> seeded(filter.pass(input, InitialState::SteadyState));

        std::size_t defaultDifferences{ 0 };
        std::size_t zeroDifferences{ 0 };
        for (std::size_t i = 0; i < input.size(); ++i) {
            if (defaulted[i] != reference[i])
                ++defaultDifferences;
            if (explicitZero[i] != defaulted[i])
                ++zeroDifferences;
        }
        failed |= check(defaultDifferences == 0,
                        "pass(values) is bit-for-bit the sample loop from rest, differing samples "
                            + std::to_string(defaultDifferences));
        failed |= check(zeroDifferences == 0,
                        "and pass(values, InitialState::Zero) is bit-for-bit pass(values), differing samples "
                            + std::to_string(zeroDifferences));

        // And that the option is not a no-op, which is the half a wrong default would still pass.
        failed |= check(std::abs(seeded.front() - 700.0) < 1e-6,
                        "while the seeded pass is at 700 from its first sample, "
                            + atFullPrecision(seeded.front()));
        failed |= check(std::abs(defaulted.front() - 700.0) > 600.0,
                        "and the default pass is not, " + atFullPrecision(defaulted.front()));

        // An empty signal is not an error, and must not read values.front().
        const std::vector<double> empty;
        failed |= check(filter.pass(empty, InitialState::SteadyState).empty(),
                        "passing an empty signal returns an empty signal");
        return failed ? 1 : 0;
    }

    int runNonFiniteSeedFallsBackToRest() {
        bool failed{ false };
        const TransferFunction<double> design(fourStateDesign());
        const double notANumber = std::numeric_limits<double>::quiet_NaN();
        const double infinity = std::numeric_limits<double>::infinity();
        const std::vector<double> input(fromGolden<double>(goldens::noiseInput, goldens::noiseLength));

        // The oracle is the same filter reset to rest. A seed that cannot be used has to leave the
        // filter where resetState() would have left it, not merely somewhere finite.
        const std::vector<double> fromRest(sampleBySample(design, input));

        const double seeds[]{ notANumber, infinity, -infinity };
        const char* const seedNames[]{ "a NaN", "a positive infinity", "a negative infinity" };
        for (std::size_t s = 0; s < 3; ++s) {
            DirectFormFilter<double> filter(design);
            filter.resetState(seeds[s]);
            std::size_t notAtRest{ 0 };
            for (double state : filter.getState()) {
                if (state != 0.0)
                    ++notAtRest;
            }
            failed |= check(notAtRest == 0,
                            std::string("resetState(") + seedNames[s]
                                + ") leaves every state word at rest, words holding something else "
                                + std::to_string(notAtRest));
            std::size_t differences{ 0 };
            for (std::size_t i = 0; i < input.size(); ++i) {
                if (filter.filter(input[i]) != fromRest[i])
                    ++differences;
            }
            failed |= check(differences == 0,
                            "and everything filtered after it is bit-for-bit a zero-state pass, differing "
                            "samples " + std::to_string(differences));
        }

        // The offline path, which is where a first-sample dropout actually arrives: SteadyState is
        // the option a caller picks precisely because the first sample is trusted.
        std::vector<double> dropout(makeConstant<double>(50, 700.0));
        dropout.front() = notANumber;
        DirectFormFilter<double> offline(design);
        const std::vector<double> filtered(offline.pass(dropout, InitialState::SteadyState));
        std::size_t nonFinite{ 0 };
        for (double value : filtered) {
            if (!std::isfinite(value))
                ++nonFinite;
        }
        failed |= check(nonFinite == 0,
                        "a pass seeded from a dropout produces no non-finite sample at all, measured "
                            + std::to_string(nonFinite));
        failed |= check(std::abs(filtered[1]) < 1.0,
                        "and starts from rest rather than from the dropout, second sample "
                            + atFullPrecision(filtered[1]));
        return failed ? 1 : 0;
    }

    int runLinearityAndTimeInvariance() {
        bool failed{ false };
        // Two identities that hold for every linear time-invariant filter and for no filter with a
        // stray sample counter, a state that is not reset, or a term that does not scale.
        // The order-2 design, because these identities are asserted at round-off and this is where
        // round-off is still round-off. The same two on the order-4 case hold only to 7.4e-12: that
        // is the expanded 4th-order polynomial's conditioning, the very effect this header is about,
        // and banding the tolerance out to cover it would stop the case saying anything.
        const goldens::TransferFunctionCase& golden = goldens::transferFunctionCases[0];
        const TransferFunction<double> design(designFromGolden<double>(golden));
        const std::vector<double> first(fromGolden<double>(goldens::noiseInput, goldens::noiseLength));
        const std::vector<double> second(makeSine<double>(goldens::noiseLength, 17.0, 1000.0, 3.0, 0.4));

        DirectFormFilter<double> filter(design);
        const std::vector<double> firstOut(filter.pass(first));
        const std::vector<double> secondOut(filter.pass(second));
        std::vector<double> combined(first.size());
        for (std::size_t i = 0; i < first.size(); ++i)
            combined[i] = 2.5 * first[i] - 0.75 * second[i];
        const std::vector<double> combinedOut(filter.pass(combined));

        double worstLinearity{ 0.0 };
        for (std::size_t i = 0; i < first.size(); ++i)
            worstLinearity = std::max(worstLinearity,
                                      std::abs(combinedOut[i] - (2.5 * firstOut[i] - 0.75 * secondOut[i])));
        // Measured 3.5e-15 on MSVC 14.44 and 8.1e-15 on GCC 11.4, against outputs of order 0.1, so
        // the residual is the recursion's round-off amplified by a pole radius of 0.97. 1e-13 is
        // twelve times the worse of the two; a term that did not scale with its input moves this by
        // the size of the signal.
        failed |= checkClose(worstLinearity, 0.0, 1e-13, "the filter is linear in its input");

        // Time invariance: the same signal delayed by 40 samples gives the same output delayed by 40.
        const std::size_t delay = 40;
        std::vector<double> delayed(first.size() + delay, 0.0);
        for (std::size_t i = 0; i < first.size(); ++i)
            delayed[i + delay] = first[i];
        const std::vector<double> delayedOut(filter.pass(delayed));
        double worstShift{ 0.0 };
        for (std::size_t i = 0; i < first.size(); ++i)
            worstShift = std::max(worstShift, std::abs(delayedOut[i + delay] - firstOut[i]));
        // Exactly zero on both compilers: the same samples enter the same recursion in the same
        // order, so the outputs are the same doubles and not merely close ones.
        failed |= checkClose(worstShift, 0.0, 1e-14, "and time-invariant under a 40-sample delay");

        // The negative control for both: a filter that was NOT reset between the two passes does not
        // satisfy either identity. Without it a pass() that quietly stopped resetting would leave
        // the assertions above green on the first call and wrong on every later one.
        DirectFormFilter<double> continuing(design);
        std::vector<double> notReset(first.size());
        for (std::size_t i = 0; i < first.size(); ++i)
            continuing.filter(700.0);
        for (std::size_t i = 0; i < first.size(); ++i)
            notReset[i] = continuing.filter(first[i]);
        failed |= check(std::abs(notReset[0] - firstOut[0]) > 1.0,
                        "while a filter carrying somebody else's state gives a different first sample, "
                        "difference " + atFullPrecision(std::abs(notReset[0] - firstOut[0])));
        return failed ? 1 : 0;
    }

    int runHoldsLastOutputOnNonFiniteInput() {
        bool failed{ false };
        const goldens::TransferFunctionCase& golden = goldens::transferFunctionCases[1];
        const TransferFunction<double> design(designFromGolden<double>(golden));
        const double notANumber = std::numeric_limits<double>::quiet_NaN();
        const double infinity = std::numeric_limits<double>::infinity();

        // The whole of the policy in one comparison: a stream with dropouts spliced into it produces
        // exactly the stream without them, for every sample that was good.
        DirectFormFilter<double> clean(design);
        DirectFormFilter<double> interrupted(design);
        const double bad[]{ notANumber, infinity, -infinity };
        double worst{ 0.0 };
        for (std::size_t i = 0; i < goldens::noiseLength; ++i) {
            const double want = clean.filter(goldens::noiseInput[i]);
            const double got = interrupted.filter(goldens::noiseInput[i]);
            worst = std::max(worst, std::abs(got - want));
            if (i % 37 == 5) {
                const double held = interrupted.filter(bad[(i / 37) % 3]);
                failed |= checkClose(held, want, 0.0,
                                     "a non-finite sample at index " + std::to_string(i)
                                         + " returns the last valid output");
                failed |= check(!interrupted.isLastInputFinite(), "and isLastInputFinite says so");
            }
        }
        failed |= checkClose(worst, 0.0, 0.0,
                             "and every good sample is bit-for-bit what it would have been without them");
        failed |= check(interrupted.isLastInputFinite(),
                        "the flag is true again after the next finite sample");

        // The negative control: a filter with no such guard is destroyed by one NaN. Nothing in this
        // library does that any more, so the control is built by hand from the same design.
        const std::vector<double>& b = clean.getNumeratorCoefficients();
        const std::vector<double>& a = clean.getDenominatorCoefficients();
        std::vector<double> state(b.size() - 1, 0.0);
        std::size_t nonFiniteOutputs{ 0 };
        for (std::size_t i = 0; i < 20; ++i) {
            const double x = (i == 3) ? notANumber : 1.0;
            const double y = b[0] * x + state[0];
            for (std::size_t k = 0; k + 1 < state.size(); ++k)
                state[k] = b[k + 1] * x + state[k + 1] - a[k + 1] * y;
            state[state.size() - 1] = b[state.size()] * x - a[state.size()] * y;
            if (i > 3 && !std::isfinite(y))
                ++nonFiniteOutputs;
        }
        failed |= check(nonFiniteOutputs == 16,
                        "an unguarded copy of the same recursion is NaN for every one of the 16 samples "
                        "after the dropout, measured " + std::to_string(nonFiniteOutputs));
        return failed ? 1 : 0;
    }

    int runFloatAgreesWithDouble() {
        bool failed{ false };
        // float is a supported instantiation and the sample loop is the member most likely to have a
        // double hard-coded in it. Compared against the DOUBLE run rather than against a golden,
        // because what is asserted here is that the same arithmetic happens in the narrower type --
        // and how much accuracy that costs, which for an expanded polynomial is a great deal.
        //
        // Measured worst |float - double| relative to the case's own largest output, over the 256
        // noise samples, on MSVC 14.44 and GCC 11.4:
        //
        //   butterworth order 2, 6 Hz at 1000 Hz      1.4e-5
        //   butterworth order 4, 6 Hz at 1000 Hz      2.0e-2
        //   20-tap moving average                     1.5e-7
        //   single-tap fir, gain 0.7                  6.2e-8
        //   6th-order 50 Hz notch at 10240 Hz         3.0e+6   (diverges; asserted separately below)
        //
        // The two FIR cases are at float epsilon, which is what a correct narrow implementation
        // costs. The IIR cases are not, and the reason is the header's: the expanded polynomial has
        // to be evaluated in an arithmetic that can hold the differences between its coefficients,
        // and float cannot from about order 2 upwards. The bands below are those measurements with
        // a factor of five, and they are a statement about the STRUCTURE, not a tolerance anybody
        // should design against: a float cascade of second-order sections holds its DC gain to
        // 4.4e-4 at order 10.
        //
        // The notch is exempted from the sweep rather than given a band, and the exemption is a case
        // of its own: floatDivergesOnTheExpandedNotch, which asserts what it does instead.
        const double band[]{ 1e-4, 1e-1, 1e-6, 1e-6 };
        static_assert(std::size(band) + 1 == goldens::transferFunctionCaseCount);

        for (std::size_t index = 0; index + 1 < goldens::transferFunctionCaseCount; ++index) {
            const goldens::TransferFunctionCase& golden = goldens::transferFunctionCases[index];
            DirectFormFilter<double> wide(designFromGolden<double>(golden));
            DirectFormFilter<float> narrow(designFromGolden<float>(golden));
            double worst{ 0.0 };
            double scale{ 0.0 };
            for (std::size_t i = 0; i < goldens::noiseLength; ++i) {
                const double want = wide.filter(goldens::noiseInput[i]);
                const double got = static_cast<double>(narrow.filter(static_cast<float>(goldens::noiseInput[i])));
                worst = std::max(worst, std::abs(got - want));
                scale = std::max(scale, std::abs(want));
            }
            failed |= checkClose(worst / scale, 0.0, band[index],
                                 std::string("float tracks double to the measured band for ") + golden.name);
        }

        // The FIR half, which is the case float IS good for: a moving average in float is a
        // moving average, and its DC gain is 1 to six digits.
        DirectFormFilter<float> movingAverage(designFromGolden<float>(goldens::transferFunctionCases[2]));
        float settled{ 0.0f };
        for (std::size_t i = 0; i < 64; ++i)
            settled = movingAverage.filter(700.0f);
        failed |= checkCloseRel(static_cast<double>(settled), 700.0, 1e-6,
                                "while a 20-tap moving average in float still has unit DC gain");
        return failed ? 1 : 0;
    }

    int runFloatDivergesOnTheExpandedNotch() {
        bool failed{ false };
        // The case floatAgreesWithDouble exempts from its band sweep, and the other half of that
        // statement, so that the bands there cannot be read as "float is fine". The 6th-order
        // expanded notch in float does not merely lose digits: the recursion is unstable in that
        // arithmetic and its output runs away to a million times the double answer. A case that
        // only widened its tolerance would pass while saying the opposite.
        const goldens::TransferFunctionCase& notch =
            goldens::transferFunctionCases[goldens::transferFunctionCaseCount - 1];
        DirectFormFilter<double> wide(designFromGolden<double>(notch));
        DirectFormFilter<float> narrow(designFromGolden<float>(notch));
        double worst{ 0.0 };
        double scale{ 0.0 };
        for (std::size_t i = 0; i < goldens::noiseLength; ++i) {
            const double want = wide.filter(goldens::noiseInput[i]);
            const double got = static_cast<double>(narrow.filter(static_cast<float>(goldens::noiseInput[i])));
            worst = std::max(worst, std::abs(got - want));
            scale = std::max(scale, std::abs(want));
        }
        std::cout << "\tthe expanded 6th-order notch in float departs from the double run by "
                  << atFullPrecision(worst / scale) << " of the double run's own largest output" << std::endl;
        failed |= check(worst / scale > 1e2,
                        "the expanded 6th-order notch is not merely inaccurate in float but unstable, which "
                        "is what sends a design of that order to SosFilter");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "impulseResponseMatchesScipy", &runImpulseResponseMatchesScipy },
        { "stepResponseMatchesScipy", &runStepResponseMatchesScipy },
        { "noiseResponseMatchesScipy", &runNoiseResponseMatchesScipy },
        { "firFilterIsExact", &runFirFilterIsExact },
        { "singleTapFir", &runSingleTapFir },
        { "acceptsRealComplexCoefficients", &runAcceptsRealComplexCoefficients },
        { "rejectsComplexCoefficients", &runRejectsComplexCoefficients },
        { "rejectsNonFiniteCoefficients", &runRejectsNonFiniteCoefficients },
        { "rejectsDegenerateTransferFunction", &runRejectsDegenerateTransferFunction },
        { "processDoesNotResetState", &runProcessDoesNotResetState },
        { "processIsInPlaceSafe", &runProcessIsInPlaceSafe },
        { "chunkedProcessEqualsOnePass", &runChunkedProcessEqualsOnePass },
        { "steadyStateInitReproducesAConstant", &runSteadyStateInitReproducesAConstant },
        { "passDefaultsToZeroState", &runPassDefaultsToZeroState },
        { "nonFiniteSeedFallsBackToRest", &runNonFiniteSeedFallsBackToRest },
        { "linearityAndTimeInvariance", &runLinearityAndTimeInvariance },
        { "holdsLastOutputOnNonFiniteInput", &runHoldsLastOutputOnNonFiniteInput },
        { "floatAgreesWithDouble", &runFloatAgreesWithDouble },
        { "floatDivergesOnTheExpandedNotch", &runFloatDivergesOnTheExpandedNotch },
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
