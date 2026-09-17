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

// The cascade.
//
// The oracles are scipy.signal.sosfilt and scipy.signal.sosfilt_zi for every one of the fifteen
// golden designs, and two identities that hold for any correct implementation and fail loudly for
// the one this class exists to replace: the step response of a Butterworth low-pass converges to
// exactly 1 whatever its order, and a filter seeded with its own steady state produces no transient
// at all on a constant input. The same order-8 and order-10 designs run as one expanded polynomial
// give 1.24 and 1e141 instead, which is measured in testLegacyBehaviour.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
#include <numbers>
#include <span>
#include <sstream>
#include <string>
#include <vector>

#include "rtb/Filter/SosFilter.h"
#include "rtb/Filter/Types.h"
#include "support/Check.h"
#include "support/Signals.h"
#include "support/goldens/Designer.h"
#include "support/goldens/Filtering.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    // A golden design is sectionCount rows of six doubles laid out as scipy lays them out:
    // b0, b1, b2, a0, a1, a2. testTypes.cpp and testBiquad.cpp each have their own reader of the
    // same layout, on purpose: they differ in what they return and in the sample type, and a shared
    // header would be one more file for parallel work to collide on. Change the layout and all
    // three move. The same goes for runTimeDomainCase, which exists here and in testBiquad.cpp with
    // different signatures -- this one reads a file constant, that one takes its tolerance as an
    // argument.
    template <std::floating_point T>
    [[nodiscard]] SosParameters<T> parametersFromGolden(const double* sections, std::size_t sectionCount,
                                                        double sampleRateHz) {
        SosParameters<T> sos;
        sos.sampleRateHz = sampleRateHz;
        for (std::size_t k = 0; k < sectionCount; ++k) {
            const double* row = sections + 6 * k;
            sos.sections.push_back(BiquadCoefficients<T>{ static_cast<T>(row[0]), static_cast<T>(row[1]),
                                                          static_cast<T>(row[2]), static_cast<T>(row[4]),
                                                          static_cast<T>(row[5]) });
        }
        return sos;
    }

    // The golden filtering cases carry no sample rate of their own -- sosfilt does not need one --
    // so a nominal positive rate is supplied to satisfy the set-up contract. Nothing in a
    // time-domain comparison depends on its value.
    constexpr double nominalSampleRateHz = 1000.0;

    template <std::floating_point T>
    [[nodiscard]] SosParameters<T> parametersFromGolden(const goldens::SosFilterCase& golden) {
        return parametersFromGolden<T>(golden.sections, golden.sectionCount, nominalSampleRateHz);
    }

    // Measured worst absolute error against scipy.signal.sosfilt across all fifteen golden cascades:
    // exactly 0, for all three signals, on MSVC 14.44 and on GCC 11.4. scipy runs the same
    // transposed recursion section by section and in the same order, so every sample comes out bit
    // for bit identical. The tolerance is not 0 all the same: a compiler that fuses one of those
    // multiply-adds will move the last bit without anything being wrong. 1e-12 is where that stops
    // being round-off and starts being a defect -- the order-10 impulse response peaks at 1.2e-2,
    // so a single dropped or reordered section would show as 1e-3, nine orders of magnitude above.
    constexpr double timeDomainTolerance = 1e-12;

    int runTimeDomainCase(const char* what, const double* input, std::size_t length,
                          const double* goldens::SosFilterCase::*output) {
        bool failed{ false };
        double worst{ 0.0 };
        std::string worstName;
        for (std::size_t index = 0; index < goldens::sosFilterCaseCount; ++index) {
            const goldens::SosFilterCase& golden = goldens::sosFilterCases[index];
            SosFilter<double> filter(parametersFromGolden<double>(golden));
            const double* want = golden.*output;
            double caseWorst{ 0.0 };
            for (std::size_t i = 0; i < length; ++i)
                caseWorst = std::max(caseWorst, std::abs(filter.filter(input[i]) - want[i]));
            if (caseWorst > worst) {
                worst = caseWorst;
                worstName = golden.name;
            }
            failed |= checkClose(caseWorst, 0.0, timeDomainTolerance,
                                 std::string(what) + " matches scipy for " + golden.name);
        }
        std::cout << "\tworst absolute error across all " << goldens::sosFilterCaseCount
                  << " golden cascades: " << atFullPrecision(worst) << " (" << worstName << ")" << std::endl;
        return failed ? 1 : 0;
    }

    int runImpulseResponseMatchesScipy() {
        return runTimeDomainCase("impulse response", goldens::impulseInput, goldens::impulseLength,
                                 &goldens::SosFilterCase::impulseResponse);
    }

    int runStepResponseMatchesScipy() {
        return runTimeDomainCase("step response", goldens::stepInput, goldens::stepLength,
                                 &goldens::SosFilterCase::stepResponse);
    }

    int runNoiseResponseMatchesScipy() {
        return runTimeDomainCase("noise response", goldens::noiseInput, goldens::noiseLength,
                                 &goldens::SosFilterCase::noiseResponse);
    }

    int runStepConvergesToUnity() {
        bool failed{ false };
        // The golden low-pass designs at 6 Hz and 1000 Hz, orders 1 to 10, are the first ten cases.
        // 5000 samples is five seconds at that rate, and scipy's own sosfilt is within 2.3e-13 of 1
        // by then for every one of them, so the residual asserted below is the filter settling and
        // not the window being short.
        constexpr std::size_t settleSamples = 5000;
        std::size_t checked{ 0 };
        double worst{ 0.0 };
        for (std::size_t index = 0; index < goldens::sosFilterCaseCount; ++index) {
            const goldens::SosFilterCase& golden = goldens::sosFilterCases[index];
            if (std::strncmp(golden.name, "lowPass", 7) != 0
                || std::strstr(golden.name, "6 Hz at 1000 Hz") == nullptr)
                continue;
            ++checked;
            SosFilter<double> filter(parametersFromGolden<double>(golden));
            double last{ 0.0 };
            for (std::size_t i = 0; i < settleSamples; ++i)
                last = filter.filter(1.0);
            worst = std::max(worst, std::abs(last - 1.0));
            failed |= checkClose(last, 1.0, 1e-9,
                                 std::string("the step response of ") + golden.name + " converges to 1");
        }
        std::cout << "\t" << checked << " designs, worst |y - 1| after " << settleSamples << " samples "
                  << atFullPrecision(worst) << std::endl;
        // The orders this is about: 8 and 10 are where an expanded direct form gives 1.24 and 1e141.
        failed |= check(checked == 10, "orders 1 to 10 were all covered, measured " + std::to_string(checked));
        return failed ? 1 : 0;
    }

    int runSteadyStateInitMatchesScipyZi() {
        bool failed{ false };
        double worstZi{ 0.0 };
        double worstHold{ 0.0 };
        std::size_t lowPassChecked{ 0 };

        for (std::size_t index = 0; index < goldens::sosFilterCaseCount; ++index) {
            const goldens::SosFilterCase& golden = goldens::sosFilterCases[index];
            SosFilter<double> filter(parametersFromGolden<double>(golden));

            // scipy.signal.sosfilt_zi is the chained steady state for a UNIT input, one row of two
            // per section. Seeding every section with 1 instead of with the previous section's
            // settled output would match only the first row.
            filter.resetState(1.0);
            double caseWorst{ 0.0 };
            for (std::size_t k = 0; k < golden.sectionCount; ++k) {
                caseWorst = std::max(caseWorst,
                                     std::abs(filter.getSections()[k].getState1() - golden.initialState[2 * k]));
                caseWorst = std::max(caseWorst,
                                     std::abs(filter.getSections()[k].getState2() - golden.initialState[2 * k + 1]));
            }
            worstZi = std::max(worstZi, caseWorst);
            failed |= checkClose(caseWorst, 0.0, 1e-14,
                                 std::string("resetState(1) reproduces sosfilt_zi for ") + golden.name);

            // And the point of it: no transient at all. The output for a constant input is the same
            // number from the first sample onwards, whatever the design.
            const double level = 700.0;
            filter.resetState(level);
            const double first = filter.filter(level);
            double drift{ 0.0 };
            for (std::size_t i = 1; i < 400; ++i)
                drift = std::max(drift, std::abs(filter.filter(level) - first));
            worstHold = std::max(worstHold, drift);
            // Measured worst drift 4.4e-10 N on a level of 700 N, which is 6e-13 of the signal,
            // across all fifteen cascades on both compilers. 1e-8 is twenty times that. It is not
            // zero because the seeding solves the fixed point in closed form while the recursion
            // then walks it, and the two round differently.
            failed |= checkClose(drift, 0.0, 1e-8,
                                 std::string("a seeded cascade shows no transient on a constant 700 for ")
                                     + golden.name);

            // For a low-pass the settled value is the input itself, which is the statement a wrong
            // chaining would break while "no transient" still held.
            if (std::strncmp(golden.name, "lowPass", 7) == 0) {
                ++lowPassChecked;
                failed |= checkClose(first, level, 1e-8, "and a low-pass settles on the input itself");
            }
        }

        std::cout << "\tworst |state - sosfilt_zi| " << atFullPrecision(worstZi)
                  << ", worst drift on a constant 700 over 400 samples " << atFullPrecision(worstHold)
                  << std::endl;
        failed |= check(lowPassChecked == 12,
                        "twelve low-pass cascades were covered, measured " + std::to_string(lowPassChecked));

        // The negative half: from rest the first output is nowhere near settled. Without this the
        // assertions above would pass for a filter that ignored the seed and whose input happened
        // to be zero.
        SosFilter<double> fromRest(parametersFromGolden<double>(goldens::sosFilterCases[3]));
        const double firstFromRest = fromRest.filter(700.0);
        failed |= check(std::abs(firstFromRest - 700.0) > 100.0,
                        "while from a zero state the first output is far from settled, got "
                            + atFullPrecision(firstFromRest));
        return failed ? 1 : 0;
    }

    // The order-4 low-pass at 6 Hz and 1000 Hz: two sections, so a mistake that treats a cascade as
    // one section shows, and a design narrow enough that the state is far from the output.
    [[nodiscard]] SosParameters<double> twoSectionDesign() {
        return parametersFromGolden<double>(goldens::sosFilterCases[3]);
    }

    [[nodiscard]] std::vector<double> sampleBySample(const SosParameters<double>& design,
                                                      const std::vector<double>& input) {
        SosFilter<double> filter(design);
        std::vector<double> output(input.size());
        for (std::size_t i = 0; i < input.size(); ++i)
            output[i] = filter.filter(input[i]);
        return output;
    }

    int runProcessDoesNotResetState() {
        bool failed{ false };
        const SosParameters<double> design(twoSectionDesign());
        const std::vector<double> input(fromGolden<double>(goldens::noiseInput, goldens::noiseLength));
        const std::vector<double> reference(sampleBySample(design, input));

        // Three blocks of unequal length, which is what a real acquisition looks like.
        SosFilter<double> filter(design);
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
                        "and are bit-for-bit the one-call answer, so process does not reset, differing samples "
                            + std::to_string(differences));

        // The seam is where a reset would show, and it would show as a big number, not a last-bit
        // one: sample 37 of a fresh filter is a transient, not a continuation.
        SosFilter<double> restarted(design);
        std::vector<double> restartedOut(blockB.size());
        restarted.process(std::span<const double>(blockB), std::span<double>(restartedOut));
        failed |= check(std::abs(restartedOut[0] - reference[37]) > 1e-6,
                        "while a filter that HAD been reset gives a different sample 37, difference "
                            + atFullPrecision(std::abs(restartedOut[0] - reference[37])));
        return failed ? 1 : 0;
    }

    int runProcessIsInPlaceSafe() {
        bool failed{ false };
        const SosParameters<double> design(twoSectionDesign());
        const std::vector<double> input(fromGolden<double>(goldens::noiseInput, goldens::noiseLength));
        const std::vector<double> reference(sampleBySample(design, input));

        SosFilter<double> twoSpans(design);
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

        // The single-span overload is driven in two unequal blocks and not in one call, so that
        // the case states BOTH halves of the block contract for it: in-place correctness, and that
        // it does not reset. Over one call on a freshly constructed filter a reset is a no-op, and
        // an added resetState() there would leave the whole suite green.
        SosFilter<double> oneSpan(design);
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
                        "and two blocks of it are bit-for-bit the sample loop, so it is in-place safe and "
                        "does not reset, differing samples " + std::to_string(differences));

        // The seam is where a reset would show, and it shows as a transient and not as a last bit.
        SosFilter<double> restarted(design);
        std::vector<double> restartedSecond(input.begin() + 37, input.end());
        restarted.process(std::span<double>(restartedSecond));
        failed |= check(std::abs(restartedSecond[0] - reference[37]) > 1e-6,
                        "while a filter that HAD been reset gives a different sample 37, difference "
                            + atFullPrecision(std::abs(restartedSecond[0] - reference[37])));
        return failed ? 1 : 0;
    }

    int runPassResetsState() {
        bool failed{ false };
        const SosParameters<double> design(twoSectionDesign());
        const std::vector<double> input(fromGolden<double>(goldens::noiseInput, goldens::noiseLength));

        SosFilter<double> filter(design);
        const std::vector<double> firstPass(filter.pass(input));
        // Drive the filter somewhere else entirely, then pass the same data again. Without the
        // reset the second answer would start from that state and differ for a hundred samples.
        for (std::size_t i = 0; i < 500; ++i)
            filter.filter(700.0);
        const std::vector<double> secondPass(filter.pass(input));
        std::size_t differences{ 0 };
        for (std::size_t i = 0; i < input.size(); ++i) {
            if (firstPass[i] != secondPass[i])
                ++differences;
        }
        failed |= check(firstPass.size() == input.size(), "pass returns one sample per input sample");
        failed |= check(differences == 0,
                        "and gives the same answer however the filter was left, differing samples "
                            + std::to_string(differences));

        // The two initial states, on the input where they differ most: a constant 700. 2000 samples
        // is two seconds at 1000 Hz, which is long enough for the zero-state pass to have settled:
        // scipy's own order-4 step response is within 4.6e-14 of 1 by then. At 400 samples it is
        // still 1.18 N low, which is what makes the last assertion here worth making.
        const std::vector<double> constant(makeConstant<double>(2000, 700.0));
        const std::vector<double> fromZero(filter.pass(constant, InitialState::Zero));
        const std::vector<double> fromSteady(filter.pass(constant, InitialState::SteadyState));
        failed |= check(std::abs(fromZero.front() - 700.0) > 100.0,
                        "a zero-state pass starts far below a constant 700, first sample "
                            + atFullPrecision(fromZero.front()));
        failed |= checkClose(fromSteady.front(), 700.0, 1e-9,
                             "while a steady-state pass is there from the first sample");
        failed |= checkClose(fromSteady.back(), 700.0, 1e-9, "and stays there");
        failed |= checkClose(fromZero.back(), 700.0, 1e-6,
                             "and both agree once the transient is over");

        // An empty signal is not an error, and must not read values.front().
        const std::vector<double> empty;
        failed |= check(filter.pass(empty, InitialState::SteadyState).empty(),
                        "passing an empty signal returns an empty signal");
        return failed ? 1 : 0;
    }

    int runNonFiniteSeedFallsBackToRest() {
        bool failed{ false };
        const SosParameters<double> design(twoSectionDesign());
        const double notANumber = std::numeric_limits<double>::quiet_NaN();
        const double infinity = std::numeric_limits<double>::infinity();
        const std::vector<double> input(fromGolden<double>(goldens::noiseInput, goldens::noiseLength));

        // The oracle is the same filter reset to rest. A seed that cannot be used has to leave the
        // filter where resetState() would have left it -- not merely somewhere finite.
        const std::vector<double> fromRest(sampleBySample(design, input));

        const double seeds[]{ notANumber, infinity, -infinity };
        const char* const seedNames[]{ "a NaN", "a positive infinity", "a negative infinity" };
        for (std::size_t s = 0; s < 3; ++s) {
            SosFilter<double> filter(design);
            filter.resetState(seeds[s]);
            std::size_t notAtRest{ 0 };
            for (std::size_t k = 0; k < filter.getSectionCount(); ++k) {
                if (filter.getSections()[k].getState1() != 0.0 || filter.getSections()[k].getState2() != 0.0)
                    ++notAtRest;
            }
            failed |= check(notAtRest == 0,
                            std::string("resetState(") + seedNames[s]
                                + ") leaves every section at rest, sections holding something else "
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
        SosFilter<double> offline(design);
        const std::vector<double> filtered(offline.pass(dropout, InitialState::SteadyState));
        std::size_t nonFinite{ 0 };
        for (double value : filtered) {
            if (!std::isfinite(value))
                ++nonFinite;
        }
        failed |= check(nonFinite == 0,
                        "a steady-state pass whose first sample is a NaN produces no non-finite output at "
                        "all, measured " + std::to_string(nonFinite));
        failed |= checkClose(filtered.front(), 0.0, 0.0,
                             "and the value held for that first sample is the zero-state 0");
        failed |= check(offline.isLastInputFinite(),
                        "and isLastInputFinite is true afterwards, because the last sample was finite");

        SosFilter<double> zeroState(design);
        const std::vector<double> zeroStatePass(zeroState.pass(dropout, InitialState::Zero));
        std::size_t passDifferences{ 0 };
        for (std::size_t i = 0; i < filtered.size(); ++i) {
            if (filtered[i] != zeroStatePass[i])
                ++passDifferences;
        }
        failed |= check(passDifferences == 0,
                        "and the whole pass is bit-for-bit the zero-state one, differing samples "
                            + std::to_string(passDifferences));

        // Without this every assertion above would also hold for a resetState(T) that had stopped
        // seeding altogether: a FINITE first sample still seeds, and the pass is settled at once.
        const std::vector<double> clean(makeConstant<double>(50, 700.0));
        SosFilter<double> seeded(design);
        const std::vector<double> settled(seeded.pass(clean, InitialState::SteadyState));
        failed |= checkClose(settled.front(), 700.0, 1e-9,
                             "while a finite first sample still seeds, so that pass starts settled");
        return failed ? 1 : 0;
    }

    int runRejectsEmptySections() {
        bool failed{ false };
        SosParameters<double> empty;
        empty.sampleRateHz = 1000.0;
        failed |= checkThrows([&] { SosFilter<double> filter(empty); }, "sections must not be empty",
                              "the constructor rejects a design with no sections");
        failed |= checkThrows(
            [&] {
                SosFilter<double> filter;
                filter.setParameters(empty);
            },
            "sections must not be empty", "and so does setParameters");
        return failed ? 1 : 0;
    }

    int runRejectsBadSampleRate() {
        bool failed{ false };
        SosParameters<double> design(twoSectionDesign());
        design.sampleRateHz = 0.0;
        failed |= checkThrows([&] { SosFilter<double> filter(design); }, "sampleRateHz=0",
                              "a sample rate of zero is rejected and named");
        design.sampleRateHz = -1000.0;
        failed |= checkThrows([&] { SosFilter<double> filter(design); }, "sampleRateHz=-1000",
                              "a negative sample rate is rejected and named");
        design.sampleRateHz = std::numeric_limits<double>::quiet_NaN();
        failed |= checkThrows([&] { SosFilter<double> filter(design); }, "must be finite and positive",
                              "and so is a NaN sample rate");
        design.sampleRateHz = std::numeric_limits<double>::infinity();
        failed |= checkThrows([&] { SosFilter<double> filter(design); }, "must be finite and positive",
                              "and an infinite one");
        return failed ? 1 : 0;
    }

    int runRejectsNonFiniteCoefficients() {
        bool failed{ false };
        const double notANumber = std::numeric_limits<double>::quiet_NaN();
        const double infinity = std::numeric_limits<double>::infinity();

        // Each of the five coefficients in turn, in the SECOND section, so that the message has an
        // index to get wrong.
        const char* const names[]{ "b0", "b1", "b2", "a1", "a2" };
        for (std::size_t i = 0; i < 5; ++i) {
            SosParameters<double> design(twoSectionDesign());
            double* const fields[]{ &design.sections[1].b0, &design.sections[1].b1, &design.sections[1].b2,
                                    &design.sections[1].a1, &design.sections[1].a2 };
            *fields[i] = notANumber;
            failed |= checkThrows([&] { SosFilter<double> filter(design); },
                                  std::string("section 1 coefficient ") + names[i] + " is not finite",
                                  std::string("a NaN in ") + names[i] + " of section 1 is rejected and named");
        }

        SosParameters<double> infiniteGain(twoSectionDesign());
        infiniteGain.sections[0].b0 = infinity;
        failed |= checkThrows([&] { SosFilter<double> filter(infiniteGain); },
                              "section 0 coefficient b0 is not finite",
                              "an infinite b0 in section 0 is rejected and named");
        return failed ? 1 : 0;
    }

    int runRejectsUnstableSection() {
        bool failed{ false };
        // On the boundary: a2 = 1 puts both poles exactly on the unit circle, which never decays.
        SosParameters<double> onTheCircle(twoSectionDesign());
        onTheCircle.sections[1].a1 = 0.0;
        onTheCircle.sections[1].a2 = 1.0;
        failed |= checkThrows([&] { SosFilter<double> filter(onTheCircle); }, "section 1 is unstable",
                              "a section with its poles on the unit circle is rejected");
        // The whole tail of the message, not just "a2=1": that substring also matches a2=1.5, and
        // it matches a message that had stopped naming a1 at all or that named the wrong
        // coefficient there. Pinning "got ", a1, the separator and a2 keeps the assertion about the
        // message this code actually writes.
        failed |= checkThrows([&] { SosFilter<double> filter(onTheCircle); }, "got a1=0, a2=1",
                              "and the message names a1 and a2");

        // Outside it, on the other boundary: |a1| > 1 + a2.
        // -1.5 and 0.25 are exact in binary, so the message quotes them back unchanged and the
        // phrase below is not a hostage to the seventeenth digit of a decimal literal.
        SosParameters<double> outside(twoSectionDesign());
        outside.sections[0].a1 = -1.5;
        outside.sections[0].a2 = 0.25;
        failed |= checkThrows([&] { SosFilter<double> filter(outside); }, "section 0 is unstable",
                              "a section violating |a1| < 1 + a2 is rejected");
        failed |= checkThrows([&] { SosFilter<double> filter(outside); }, "got a1=-1.5, a2=0.25",
                              "and the message names a1 and a2");

        // And the design it came from is accepted, so the rejection is about the perturbation.
        SosFilter<double> accepted(twoSectionDesign());
        failed |= check(accepted.getSectionCount() == 2, "while the unperturbed design is accepted");
        return failed ? 1 : 0;
    }

    int runHoldsLastOutputOnNonFiniteInput() {
        bool failed{ false };
        const SosParameters<double> design(twoSectionDesign());
        const std::vector<double> input(fromGolden<double>(goldens::noiseInput, goldens::noiseLength));
        constexpr std::size_t badIndex = 100;

        // The oracle: the same signal with that one sample REMOVED. The contract says the state is
        // untouched, so every sample after the bad one must be exactly what it would have been had
        // the bad sample never been offered -- not merely close to it.
        std::vector<double> skipped(input);
        skipped.erase(skipped.begin() + badIndex);
        const std::vector<double> reference(sampleBySample(design, skipped));

        const double bad[]{ std::numeric_limits<double>::quiet_NaN(),
                            std::numeric_limits<double>::infinity(),
                            -std::numeric_limits<double>::infinity() };
        const char* const badNames[]{ "a NaN", "a positive infinity", "a negative infinity" };

        for (std::size_t b = 0; b < 3; ++b) {
            std::vector<double> corrupted(input);
            corrupted[badIndex] = bad[b];
            SosFilter<double> filter(design);
            std::vector<double> got(corrupted.size());
            bool finiteFlagWrong{ false };
            for (std::size_t i = 0; i < corrupted.size(); ++i) {
                got[i] = filter.filter(corrupted[i]);
                if (filter.isLastInputFinite() != (i != badIndex))
                    finiteFlagWrong = true;
            }

            failed |= checkClose(got[badIndex], reference[badIndex - 1], 0.0,
                                 std::string(badNames[b]) + " yields the last valid output, exactly");
            failed |= check(std::isfinite(got[badIndex]),
                            "which is a finite number rather than the bad sample passed through");
            failed |= check(!finiteFlagWrong,
                            "isLastInputFinite is false for that sample and true for every other one");

            std::size_t differences{ 0 };
            for (std::size_t i = 0; i < badIndex; ++i) {
                if (got[i] != reference[i])
                    ++differences;
            }
            for (std::size_t i = badIndex + 1; i < corrupted.size(); ++i) {
                if (got[i] != reference[i - 1])
                    ++differences;
            }
            failed |= check(differences == 0,
                            std::string("and every other sample is bit-for-bit what it would have been had ")
                                + badNames[b] + " been skipped, differing samples "
                                + std::to_string(differences));
        }

        // The negative control that says the hold is doing something: a filter that let the NaN in
        // would produce NaN for ever after, and this is what that looks like at the atom, which
        // deliberately does not check.
        Biquad<double> unguarded(design.sections[0]);
        unguarded.filter(std::numeric_limits<double>::quiet_NaN());
        failed |= check(!std::isfinite(unguarded.filter(1.0)),
                        "while the raw Biquad, which does not check, is poisoned for ever by one NaN");

        // The same hold through the block API, and what the flag means afterwards. It is the last
        // sample's verdict and not the block's, which is worth an assertion because the opposite
        // reading is the natural one and nothing else in the suite would catch it.
        std::vector<double> block(input.begin(), input.begin() + 200);
        block[80] = std::numeric_limits<double>::quiet_NaN();
        block[81] = std::numeric_limits<double>::infinity();
        std::vector<double> blockOut(block.size());
        SosFilter<double> blockwise(design);
        blockwise.process(std::span<const double>(block), std::span<double>(blockOut));
        std::size_t blockNonFinite{ 0 };
        for (double value : blockOut) {
            if (!std::isfinite(value))
                ++blockNonFinite;
        }
        failed |= check(blockNonFinite == 0,
                        "a block with two bad samples in the middle produces no non-finite output, measured "
                            + std::to_string(blockNonFinite));
        failed |= check(blockwise.isLastInputFinite(),
                        "and isLastInputFinite is TRUE afterwards, because it describes the block's last "
                        "sample and that one was finite");

        std::vector<double> endsBadly(block);
        endsBadly.back() = std::numeric_limits<double>::quiet_NaN();
        std::vector<double> endsBadlyOut(endsBadly.size());
        SosFilter<double> lastSampleBad(design);
        lastSampleBad.process(std::span<const double>(endsBadly), std::span<double>(endsBadlyOut));
        failed |= check(!lastSampleBad.isLastInputFinite(),
                        "while a block whose LAST sample is a NaN leaves it false");
        failed |= checkClose(endsBadlyOut.back(), endsBadlyOut[endsBadlyOut.size() - 2], 0.0,
                             "and that block's last output is the previous one held, exactly");

        // A non-finite first sample, before there is any output to hold, gives the initial held
        // value: zero from rest, and the seeded level after resetState(steadyValue).
        SosFilter<double> fresh(design);
        failed |= checkClose(fresh.filter(std::numeric_limits<double>::quiet_NaN()), 0.0, 0.0,
                             "a NaN before any valid sample yields 0 from a zero state");
        SosFilter<double> seeded(design);
        seeded.resetState(700.0);
        failed |= checkClose(seeded.filter(std::numeric_limits<double>::quiet_NaN()), 700.0, 1e-9,
                             "and the seeded level after resetState(700)");
        return failed ? 1 : 0;
    }

    int runFloatAgreesWithDouble() {
        bool failed{ false };
        const std::vector<float> floatInput(fromGolden<float>(goldens::noiseInput, goldens::noiseLength));
        double worstRelative{ 0.0 };
        std::string worstName;

        // The double side of this comparison is scipy's own sosfilt output and not a
        // SosFilter<double> run here: SosFilter<double> reproduces that golden bit for bit, so
        // running it as the reference would compare two of this library's own paths and assert
        // nothing about either. Against the golden the case is a statement about the float cascade.
        for (std::size_t index = 0; index < goldens::sosFilterCaseCount; ++index) {
            const goldens::SosFilterCase& golden = goldens::sosFilterCases[index];
            SosFilter<float> narrow(parametersFromGolden<float>(golden));
            double worst{ 0.0 };
            double scale{ 0.0 };
            for (std::size_t i = 0; i < floatInput.size(); ++i) {
                const double narrowOutput = static_cast<double>(narrow.filter(floatInput[i]));
                worst = std::max(worst, std::abs(narrowOutput - golden.noiseResponse[i]));
                scale = std::max(scale, std::abs(golden.noiseResponse[i]));
            }
            const double relative = (scale > 0.0) ? worst / scale : worst;
            if (relative > worstRelative) {
                worstRelative = relative;
                worstName = golden.name;
            }
            // Measured worst 3.5e-5 of the peak output, on the order-4 low-pass at 6 Hz and
            // 1000 Hz; 1e-3 is twenty-nine times that. float carries about 6e-8 of relative
            // resolution and a narrow design's transposed state runs far above its own output, so
            // what this bounds is amplified round-off and not a different answer.
            failed |= checkClose(relative, 0.0, 1e-3,
                                 std::string("float tracks scipy's double output for ") + golden.name
                                     + ", worst difference as a fraction of the peak output");
        }
        std::cout << "\tworst float-to-scipy difference " << atFullPrecision(worstRelative)
                  << " of the peak output (" << worstName << ")" << std::endl;
        // The other direction, and what says the float cascade was really the thing under test: the
        // worst difference has to be AT LEAST the size float round-off makes it. Measured 3.5e-5 of
        // the peak here; the same case with SosFilter<double> in place of SosFilter<float>, still
        // fed the float-narrowed samples, gives 9.8e-8, because then the only error left is the
        // input quantisation. 1e-6 sits between the two, thirty-five times below what float does
        // and ten times above what double does, and float's mantissa cannot grow.
        failed |= check(worstRelative > 1e-6,
                        "and the run really is in float, worst difference from the golden "
                            + atFullPrecision(worstRelative) + " of the peak output");

        // The DC gain is the statement that says whether a float design is usable at all. Measured
        // 1.1e-4 from 1 for this order-10 cascade, and 5.5e-4 for the order-8 design at 2000 Hz,
        // which is the worst of the golden low-pass cascades. 1e-3 is where a float cascade stops
        // being a filter.
        SosFilter<float> narrow(parametersFromGolden<float>(goldens::sosFilterCases[9]));
        float last{ 0.0f };
        for (std::size_t i = 0; i < 5000; ++i)
            last = narrow.filter(1.0f);
        failed |= checkClose(static_cast<double>(last), 1.0, 1e-3,
                             "and the float order-10 cascade still has a DC gain of 1");
        return failed ? 1 : 0;
    }

    int runToTransferFunctionRoundTrips() {
        bool failed{ false };
        std::size_t matched{ 0 };
        for (std::size_t d = 0; d < goldens::secondOrderDesignCount; ++d) {
            const goldens::SecondOrderDesign& expanded = goldens::secondOrderDesigns[d];
            // Find the same design as second-order sections. scipy's sos for an order-2 low-pass is
            // one section whose six numbers are bit-identical to its expanded (b, a), so expanding
            // the cascade back has to reproduce them exactly -- there is nothing to round.
            for (std::size_t i = 0; i < goldens::sosDesignCount; ++i) {
                const goldens::SosDesign& design = goldens::sosDesigns[i];
                if (std::strcmp(design.response, "lowPass") != 0 || design.order != 2
                    || design.firstHz != expanded.cutoffHz || design.sampleRateHz != expanded.sampleRateHz)
                    continue;
                ++matched;
                const SosFilter<double> filter(
                    parametersFromGolden<double>(design.sections, design.sectionCount, design.sampleRateHz));
                const TransferFunction<double> tf(filter.toTransferFunction());
                const bool sizesAreRight = tf.getNumeratorSize() == 3 && tf.getDenominatorSize() == 3;
                failed |= check(sizesAreRight,
                                std::string("the expanded form of ") + design.name
                                    + " has three coefficients each side");
                // The loop is guarded by the size it depends on: getNumeratorCoefficient throws
                // std::out_of_range, and a regression that shortened the numerator would end the
                // case on an uncaught exception after a single FAIL line instead of printing the
                // rest of its assertions.
                for (std::size_t k = 0; sizesAreRight && k < 3; ++k) {
                    failed |= checkClose(tf.getNumeratorCoefficient(k).real(), expanded.numerator[k], 0.0,
                                         "numerator coefficient " + std::to_string(k)
                                             + " is scipy's, exactly");
                    failed |= checkClose(tf.getDenominatorCoefficient(k).real(), expanded.denominator[k], 0.0,
                                         "denominator coefficient " + std::to_string(k)
                                             + " is scipy's, exactly");
                    failed |= checkClose(tf.getNumeratorCoefficient(k).imag(), 0.0, 0.0,
                                         "and both are real");
                }
                failed |= checkClose(tf.getSamplingFrequency(), design.sampleRateHz, 0.0,
                                     "and the sample rate comes across");
                break;
            }
        }
        failed |= check(matched == goldens::secondOrderDesignCount,
                        "all eight second-order designs were found in the section goldens, measured "
                            + std::to_string(matched));

        // A two-section cascade expands to a fourth-order polynomial: the sizes are the statement
        // that the sections were multiplied and not merely the last one returned.
        const SosFilter<double> cascade(twoSectionDesign());
        const TransferFunction<double> expandedCascade(cascade.toTransferFunction());
        failed |= check(expandedCascade.getNumeratorSize() == 5 && expandedCascade.getDenominatorSize() == 5,
                        "a two-section cascade expands to five coefficients each side");
        // And at order 4 the expansion is still the same filter, which is the point of saying that
        // it stops being one at order 8: the gain at the cutoff has to agree with the cascade's own
        // product of section responses. getGainAt returns decibels, so this compares -3.0103 dB
        // against -3.0103 dB.
        const double radiansPerSample = 2.0 * std::numbers::pi * 6.0 / 1000.0;
        const double fromCascade =
            20.0 * std::log10(std::abs(cascade.getResponseAt(radiansPerSample)));
        // Measured 2.3e-9 dB apart at order 4 -- already, at the order where the expansion is still
        // usable. That gap is the expansion losing digits, and it is why toTransferFunction is
        // documented as an analysis tool: the same operation at order 8 moves the DC gain by 24 per
        // cent. 1e-7 dB is a hundred times the measured gap and still a thousandth of the smallest
        // difference anybody designs for.
        failed |= checkClose(expandedCascade.getGainAt(radiansPerSample), fromCascade, 1e-7,
                             "and has the same gain at the cutoff as the cascade it came from");
        failed |= checkClose(fromCascade, -3.0102999566398120, 1e-6,
                             "which is the 3.0103 dB a Butterworth has at its own cutoff");
        return failed ? 1 : 0;
    }

    int runStreamsBothTypes() {
        bool failed{ false };
        SosFilter<double> filter(twoSectionDesign());
        filter.resetState(700.0);
        std::ostringstream stream;
        stream << filter;
        const std::string text(stream.str());
        std::cout << "\tSosFilter<double>: " << text << std::endl;
        failed |= check(text.find("SosFilter over") != std::string::npos, "the stream names the class");
        failed |= check(text.find("sections=2") != std::string::npos, "and the design it carries");
        failed |= check(text.find("state [1] s1=") != std::string::npos, "and the live state of each section");
        failed |= check(text.find("lastInputFinite=true") != std::string::npos, "and the non-finite flag");
        filter.filter(std::numeric_limits<double>::quiet_NaN());
        std::ostringstream afterBadSample;
        afterBadSample << filter;
        failed |= check(afterBadSample.str().find("lastInputFinite=false") != std::string::npos,
                        "which turns false after a NaN");

        // float has its own specialisation of operator<<, and nothing else here instantiates it.
        SosFilter<float> narrow(parametersFromGolden<float>(goldens::sosFilterCases[3]));
        std::ostringstream floatStream;
        floatStream << narrow;
        failed |= check(floatStream.str().find("state [0] s1=") != std::string::npos,
                        "and the float cascade streams its state too");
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
        { "stepConvergesToUnity", &runStepConvergesToUnity },
        { "steadyStateInitMatchesScipyZi", &runSteadyStateInitMatchesScipyZi },
        { "processDoesNotResetState", &runProcessDoesNotResetState },
        { "processIsInPlaceSafe", &runProcessIsInPlaceSafe },
        { "passResetsState", &runPassResetsState },
        { "nonFiniteSeedFallsBackToRest", &runNonFiniteSeedFallsBackToRest },
        { "rejectsEmptySections", &runRejectsEmptySections },
        { "rejectsBadSampleRate", &runRejectsBadSampleRate },
        { "rejectsNonFiniteCoefficients", &runRejectsNonFiniteCoefficients },
        { "rejectsUnstableSection", &runRejectsUnstableSection },
        { "holdsLastOutputOnNonFiniteInput", &runHoldsLastOutputOnNonFiniteInput },
        { "floatAgreesWithDouble", &runFloatAgreesWithDouble },
        { "toTransferFunctionRoundTrips", &runToTransferFunctionRoundTrips },
        { "streamsBothTypes", &runStreamsBothTypes },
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
