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

// The oracles are scipy.signal.sosfilt and sosfilt_zi over the fifteen golden designs, plus two
// identities: a Butterworth step converges to exactly 1, and a seeded filter shows no transient.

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

    // Six doubles per section, as scipy lays them out: b0, b1, b2, a0, a1, a2.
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

    // The golden cases carry no rate, and nothing here depends on one: the contract wants it.
    constexpr double nominalSampleRateHz = 1000.0;

    template <std::floating_point T>
    [[nodiscard]] SosParameters<T> parametersFromGolden(const goldens::SosFilterCase& golden) {
        return parametersFromGolden<T>(golden.sections, golden.sectionCount, nominalSampleRateHz);
    }

    // Measured worst absolute error against scipy.signal.sosfilt over all fifteen cascades and
    // all three signals: exactly 0 on MSVC 14.44 and GCC 11.4. Not 0, because a fused
    // multiply-add moves the last bit, while a dropped section would show as 1e-3.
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
        // scipy's own sosfilt is within 2.3e-13 of 1 after 5000 samples, so the 1e-9 below is the
        // filter settling and not the window being short.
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
        // Orders 8 and 10 are where an expanded direct form gives 1.24 and 1e141 instead.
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

            // sosfilt_zi is the CHAINED steady state: seeding every section with 1 instead of the
            // previous one's settled output matches only the first row.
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

            const double level = 700.0;
            filter.resetState(level);
            const double first = filter.filter(level);
            double drift{ 0.0 };
            for (std::size_t i = 1; i < 400; ++i)
                drift = std::max(drift, std::abs(filter.filter(level) - first));
            worstHold = std::max(worstHold, drift);
            // Measured worst drift 4.4e-10 N on a level of 700 N, on both compilers.
            failed |= checkClose(drift, 0.0, 1e-8,
                                 std::string("a seeded cascade shows no transient on a constant 700 for ")
                                     + golden.name);

            // A wrong chaining can still hold "no transient", but not "settles on the input".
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

        // Without this the assertions above would pass for a filter that ignored the seed.
        SosFilter<double> fromRest(parametersFromGolden<double>(goldens::sosFilterCases[3]));
        const double firstFromRest = fromRest.filter(700.0);
        failed |= check(std::abs(firstFromRest - 700.0) > 100.0,
                        "while from a zero state the first output is far from settled, got "
                            + atFullPrecision(firstFromRest));
        return failed ? 1 : 0;
    }

    // The order-4 low-pass at 6 Hz and 1000 Hz: two sections, so a mistake that treats a cascade as
    // one section shows, and narrow enough that the state is far from the output.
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

        // Two unequal blocks rather than one call: over one call on a freshly constructed filter a
        // reset is a no-op, and an added resetState() would leave the whole suite green.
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
        // Drive the filter somewhere else entirely, then pass the same data again.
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

        // 2000 samples is long enough for the zero-state pass to have settled: scipy's own order-4
        // step response is within 4.6e-14 of 1 by then, while at 400 samples it is still 1.18 N low.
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

        // An unusable seed has to leave the filter exactly where resetState() would have.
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

        // SteadyState is the option a caller picks because the first sample is trusted.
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

        // Otherwise every assertion above would hold for a resetState(T) that stopped seeding.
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

        // The SECOND section, so that the message has an index to get wrong.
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
        // a2 = 1 puts both poles exactly on the unit circle, which never decays.
        SosParameters<double> onTheCircle(twoSectionDesign());
        onTheCircle.sections[1].a1 = 0.0;
        onTheCircle.sections[1].a2 = 1.0;
        failed |= checkThrows([&] { SosFilter<double> filter(onTheCircle); }, "section 1 is unstable",
                              "a section with its poles on the unit circle is rejected");
        // The whole tail: "a2=1" also matches a2=1.5, and a message that stopped naming a1.
        failed |= checkThrows([&] { SosFilter<double> filter(onTheCircle); }, "got a1=0, a2=1",
                              "and the message names a1 and a2");

        // -1.5 and 0.25 are exact in binary, so the message quotes them back unchanged.
        SosParameters<double> outside(twoSectionDesign());
        outside.sections[0].a1 = -1.5;
        outside.sections[0].a2 = 0.25;
        failed |= checkThrows([&] { SosFilter<double> filter(outside); }, "section 0 is unstable",
                              "a section violating |a1| < 1 + a2 is rejected");
        failed |= checkThrows([&] { SosFilter<double> filter(outside); }, "got a1=-1.5, a2=0.25",
                              "and the message names a1 and a2");

        SosFilter<double> accepted(twoSectionDesign());
        failed |= check(accepted.getSectionCount() == 2, "while the unperturbed design is accepted");
        return failed ? 1 : 0;
    }

    int runHoldsLastOutputOnNonFiniteInput() {
        bool failed{ false };
        const SosParameters<double> design(twoSectionDesign());
        const std::vector<double> input(fromGolden<double>(goldens::noiseInput, goldens::noiseLength));
        constexpr std::size_t badIndex = 100;

        // The oracle is the same signal with that one sample REMOVED, so every later sample is
        // exactly what it would have been and not merely close.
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

        // The negative control: Biquad deliberately does not check, so one NaN poisons it for ever.
        Biquad<double> unguarded(design.sections[0]);
        unguarded.filter(std::numeric_limits<double>::quiet_NaN());
        failed |= check(!std::isfinite(unguarded.filter(1.0)),
                        "while the raw Biquad, which does not check, is poisoned for ever by one NaN");

        // After a block the flag is the last sample's verdict and not the block's.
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

        // The reference is scipy's own output: SosFilter<double> reproduces the golden bit for
        // bit, so it would compare two of this library's paths and assert nothing.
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
            // Measured worst 3.5e-5 of the peak output, on the order-4 low-pass at 6 Hz, 1 kHz.
            failed |= checkClose(relative, 0.0, 1e-3,
                                 std::string("float tracks scipy's double output for ") + golden.name
                                     + ", worst difference as a fraction of the peak output");
        }
        std::cout << "\tworst float-to-scipy difference " << atFullPrecision(worstRelative)
                  << " of the peak output (" << worstName << ")" << std::endl;
        // Says the run really was in float: 3.5e-5 of the peak here, against 9.8e-8 for
        // SosFilter<double> fed the same float-narrowed samples.
        failed |= check(worstRelative > 1e-6,
                        "and the run really is in float, worst difference from the golden "
                            + atFullPrecision(worstRelative) + " of the peak output");

        // Measured 1.1e-4 from 1 here and 5.5e-4 for the worst golden cascade; 1e-3 is where a
        // float cascade stops being a filter.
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
            // Tolerance zero below: scipy's sos for an order-2 low-pass is bit-identical to its
            // expanded (b, a), so there is nothing to round.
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
                // Guarded by the size it depends on, or a shortened numerator ends the case on an
                // uncaught exception after one FAIL line.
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

        // The sizes are what says the sections were multiplied and not merely the last returned.
        const SosFilter<double> cascade(twoSectionDesign());
        const TransferFunction<double> expandedCascade(cascade.toTransferFunction());
        failed |= check(expandedCascade.getNumeratorSize() == 5 && expandedCascade.getDenominatorSize() == 5,
                        "a two-section cascade expands to five coefficients each side");
        // getGainAt returns decibels, so this compares -3.0103 dB against -3.0103 dB.
        const double radiansPerSample = 2.0 * std::numbers::pi * 6.0 / 1000.0;
        const double fromCascade =
            20.0 * std::log10(std::abs(cascade.getResponseAt(radiansPerSample)));
        // Measured 2.3e-9 dB apart at order 4 already, as the expansion loses digits.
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

        // float has its own instantiation of operator<<, and nothing else here compiles it.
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
