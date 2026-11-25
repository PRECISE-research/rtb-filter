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

// The general (b, a) path. The oracle is scipy.signal.lfilter on the five golden coefficient sets
// and NOT the direct form I this replaces, whose round-off testLegacyBehaviour measures.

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
#include <utility>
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

    // A function, because "TransferFunction<double> d(Polynomial<double>(b), Polynomial<double>(a));"
    // declares a FUNCTION; in a return statement there is nothing to disambiguate.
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

    // Per case, because the five designs are not equally conditioned. Measured worst difference
    // from scipy.signal.lfilter over the impulse, step and noise signals: 0 on four of them and
    // 1.110223e-16 on the moving average, on MSVC 14.44 and GCC 11.4. The notch gets 1e-5 because
    // the same recursion in a different accumulation order moves it by 5.4e-6.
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
        // A 20-tap moving average has no feedback, so a misindexed delay line moves it by a
        // twentieth of the signal and not by an ulp.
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

        filter.resetState();
        double last{ 0.0 };
        for (std::size_t i = 0; i < 40; ++i)
            last = filter.filter(700.0);
        failed |= checkClose(last, 700.0, 1e-12, "and the mean of twenty 700s is 700");
        return failed ? 1 : 0;
    }

    int runSingleTapFir() {
        bool failed{ false };
        // A pure gain. The sample loop has a branch for it; without that it reads past the end of b.
        const goldens::TransferFunctionCase& golden = goldens::transferFunctionCases[3];
        DirectFormFilter<double> filter(designFromGolden<double>(golden));
        failed |= check(filter.getOrder() == 0,
                        "a single tap has no state words, measured " + std::to_string(filter.getOrder()));
        double worst{ 0.0 };
        for (std::size_t i = 0; i < goldens::noiseLength; ++i)
            worst = std::max(worst, std::abs(filter.filter(goldens::noiseInput[i]) - golden.noiseResponse[i]));
        failed |= checkClose(worst, 0.0, 0.0, "and it is scipy.signal.lfilter exactly, sample for sample");

        // 0.7 is not a binary fraction: 0.7*700 is 489.99999999999994, so 490 is the wrong oracle.
        filter.resetState();
        failed |= checkClose(filter.filter(700.0), 0.7 * 700.0, 0.0,
                             "a gain of 0.7 applied to 700 is 0.7*700 on the first sample");

        DirectFormFilter<double> identity;
        failed |= check(identity.getOrder() == 0, "a default-constructed filter has no state either");
        failed |= checkClose(identity.filter(-3.25), -3.25, 0.0, "and passes its input through unchanged");
        return failed ? 1 : 0;
    }

    int runAcceptsRealComplexCoefficients() {
        bool failed{ false };
        // The live case from cometa_middleware: real-valued literals in a
        // std::vector<std::complex<double>>, the 20 Hz Butterworth high-pass of cometa_yarp.cpp.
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

        // The literals are rounded to four decimals, so the numerator sum is -1e-4 rather than the
        // 0 an exact high-pass would have, and 700*H(1) is where a filter that had lost a tap or
        // applied the numerator to the feedback path would not land.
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

        // The test is |imag| > 1e-12 * max(1, |real|): twelve digits down is round-off from a
        // bilinear transform, one digit above that is a coefficient meant to be complex.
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

        // A leading denominator coefficient of 1e-320 is finite and not zero, yet normalising by it
        // overflows b[0]: MSVC accepted the design and produced NaN from the first sample with
        // isLastInputFinite() still true, while GCC refused it as a complex coefficient.
        failed |= checkThrows(
            [&] {
                const std::vector<double> denominator{ 1e-320, 1.0 };
                DirectFormFilter<double> filter(designFrom(one, denominator));
            },
            "below the rounding error",
            "a subnormal a[0] that would overflow the normalisation is refused");

        // The other side of the boundary, so that "not finite" cannot be read as "large": 1e10 is
        // a number and a filter is built from it, unstable pole and all.
        {
            const std::vector<double> denominator{ 1.0, 1e10 };
            DirectFormFilter<double> huge(designFrom(one, denominator));
            failed |= check(huge.getDenominatorCoefficients()[1] == 1e10,
                            "a coefficient of 1e10 is finite and is kept, got "
                                + atFullPrecision(huge.getDenominatorCoefficients()[1]));
        }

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

        // The phrase is the words and not the number: an empty numerator is refused both here and
        // by Polynomial, and both messages say "must not be empty". An empty DENOMINATOR cannot
        // reach this class at all, because TransferFunction reads its leading coefficient at().
        failed |= checkThrows(
            [&] {
                DirectFormFilter<double> filter(designFrom(none, one));
            },
            "must not be empty", "an empty numerator is rejected");

        // TransferFunction refuses a zero leading coefficient itself, so the phrase asserted is the
        // one both refusals share.
        failed |= checkThrows(
            [&] {
                const std::vector<double> zeroLeading{ 0.0, 1.0 };
                DirectFormFilter<double> filter(designFrom(one, zeroLeading));
            },
            "coefficient must not be zero", "a zero leading denominator coefficient is rejected");
        return failed ? 1 : 0;
    }

    // Four state words, so a block form that lost or reordered one shows.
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

        // A reset would show at the seam as a transient and not as a last bit.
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

        // Two unequal blocks, because over one call on a fresh filter a reset is a no-op.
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
        // pass() resets first and a filter built for the chunked run starts at rest, so the two
        // begin from the same state.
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
        // The oracle is analytic: the settled value is x0 times the DC gain, the ratio of the two
        // coefficient sums. Measured worst |y[i] - x0*H(1)| over 400 samples of a constant 700, on
        // MSVC 14.44 and GCC 11.4 alike: 4.5e-13, 9.6e-08, 1.1e-13, 0 and 2.3e-02. The bands below
        // are those with a factor of ten, and they widen with the polynomial's conditioning.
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

        // Without this the checks above would pass for a seed that did nothing and a zero input.
        // Measured: from rest the order-2 design starts at 0.24 N and is 281.53 N out on average.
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

        // The option is not a no-op, which is the half a wrong default would still pass.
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

        // The oracle is the same filter reset to rest, not merely somewhere finite.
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

        // The offline path, where a first-sample dropout actually arrives: SteadyState is picked
        // precisely because the first sample is trusted.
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
        // Two identities no filter with a stray sample counter, a state that is not reset or a term
        // that does not scale satisfies. The order-2 design, because the order-4 one holds them
        // only to 7.4e-12 -- the expanded polynomial's conditioning, not a defect.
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
        // Measured 3.5e-15 on MSVC 14.44 and 8.1e-15 on GCC 11.4 against outputs of order 0.1;
        // 1e-13 is twelve times the worse of the two.
        failed |= checkClose(worstLinearity, 0.0, 1e-13, "the filter is linear in its input");

        const std::size_t delay = 40;
        std::vector<double> delayed(first.size() + delay, 0.0);
        for (std::size_t i = 0; i < first.size(); ++i)
            delayed[i + delay] = first[i];
        const std::vector<double> delayedOut(filter.pass(delayed));
        double worstShift{ 0.0 };
        for (std::size_t i = 0; i < first.size(); ++i)
            worstShift = std::max(worstShift, std::abs(delayedOut[i + delay] - firstOut[i]));
        // Measured exactly zero on both compilers: the same samples, the same recursion, in order.
        failed |= checkClose(worstShift, 0.0, 1e-14, "and time-invariant under a 40-sample delay");

        // A pass() that quietly stopped resetting would leave both checks above green on the first
        // call and wrong on every later one.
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

        // The control, built by hand because nothing in this library is unguarded any more: one NaN
        // destroys the same recursion without the guard.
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
        // Compared against the DOUBLE run rather than a golden, because what is asserted is that
        // the same arithmetic happens in the narrower type. Measured worst |float - double|
        // relative to the case's own largest output: 1.4e-5, 2.0e-2, 1.5e-7 and 6.2e-8, on MSVC
        // 14.44 and GCC 11.4; the bands are those with a factor of five. The notch is exempted
        // here and asserted by floatDivergesOnTheExpandedNotch instead.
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
        // The 6th-order expanded notch in float does not merely lose digits: the recursion is
        // unstable there and runs away to a million times the double answer, so a case that only
        // widened its tolerance would pass while saying the opposite.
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

    int runMovedFromFilterPassesInputThrough() {
        bool failed{ false };
        // A move empties b_; the stateless branch of filter() used to read b_[0].
        DirectFormFilter<double> source;
        const DirectFormFilter<double> moved(std::move(source));
        failed |= checkClose(source.filter(0.25), 0.25, 0.0,  // NOLINT(bugprone-use-after-move)
                             "a moved-from filter returns its input unchanged");
        failed |= check(moved.getNumeratorCoefficients().size() == 1,
                        "and the filter it moved into keeps b = {1}");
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
        { "movedFromFilterPassesInputThrough", &runMovedFromFilterPassesInputThrough },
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
