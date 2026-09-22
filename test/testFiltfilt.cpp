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

// Zero-lag offline filtering.
//
// The oracle is scipy.signal.sosfiltfilt: the default odd padding on six designs and four signals
// from Filtering.h, and the other three pad modes plus the pad-length table from ZeroLag.h. The two
// cases that are not scipy's are identities that hold for any correct implementation -- a constant
// comes back exactly, and a filter used for a filtfilt is left exactly where it was.
//
// The pad-length table is deliberately unflattering. With scipy's default pad a ramp through a 6 Hz
// order-4 low-pass at 1000 Hz comes back 2.7 per cent out at its worst point, and the case asserts
// that number rather than a small one taken somewhere else.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
#include <span>
#include <string>
#include <vector>

#include "rtb/Filter/SosFilter.h"
#include "rtb/Filter/Types.h"
#include "support/Check.h"
#include "support/Signals.h"
#include "support/goldens/Filtering.h"
#include "support/goldens/ZeroLag.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    // A golden design is sectionCount rows of six doubles laid out as scipy lays them out:
    // b0, b1, b2, a0, a1, a2. testSosFilter.cpp, testBiquad.cpp and testTypes.cpp each have their
    // own reader of the same layout on purpose, and this is the fourth: they differ in what they
    // return, and a shared header would be one more file for parallel work to collide on.
    [[nodiscard]] SosParameters<double> parametersFromGolden(const double* sections,
                                                             std::size_t sectionCount) {
        SosParameters<double> sos;
        // The filtfilt goldens carry no sample rate of their own -- sosfiltfilt does not need one --
        // so a nominal positive rate satisfies the set-up contract. Nothing here depends on it.
        sos.sampleRateHz = 1000.0;
        for (std::size_t k = 0; k < sectionCount; ++k) {
            const double* row = sections + 6 * k;
            sos.sections.push_back(
                BiquadCoefficients<double>{ row[0], row[1], row[2], row[4], row[5] });
        }
        return sos;
    }

    // Scaled to the signal, with a floor of one, because the signals are not all of the same size:
    // the 700 N constant carries its round-off at 700 times the scale of the unit noise, and a flat
    // absolute tolerance would either be vacuous for the noise or wrong for the constant.
    //
    // Measured worst |got - scipy| / max(1, largest sample) over the six golden designs and the four
    // signals, MSVC 14.44 and GCC 11.4 agreeing: 5.2e-13, on the 48-52 Hz band-stop with the
    // constant, where the absolute difference is 3.7e-10 of a signal of 700. 1e-10 is two hundred
    // times that, and is where a difference stops being round-off and starts being a defect: a pad
    // length off by one, a pass run in the wrong direction, or a seeding dropped, each move the ends
    // of the signal by 1e-1 or more.
    constexpr double scipyTolerance = 1e-10;

    [[nodiscard]] double scaleOf(const double* values, std::size_t length) {
        double scale{ 1.0 };
        for (std::size_t i = 0; i < length; ++i)
            scale = std::max(scale, std::abs(values[i]));
        return scale;
    }

    int runMatchesScipySosFiltFilt() {
        bool failed{ false };
        double worst{ 0.0 };
        std::string worstName;
        std::size_t compared{ 0 };

        const double* const inputs[]{ goldens::constantInput, goldens::rampInput, goldens::sineInput,
                                      goldens::noiseInput };
        const char* const inputNames[]{ "constant", "ramp", "sine", "noise" };

        for (std::size_t index = 0; index < goldens::filtfiltCaseCount; ++index) {
            const goldens::FiltfiltCase& golden = goldens::filtfiltCases[index];
            const SosFilter<double> filter(parametersFromGolden(golden.sections, golden.sectionCount));

            // The pad length is part of what is being compared, not an input to it: the library has
            // to reproduce scipy's formula and not merely its filtering.
            failed |= check(filter.getDefaultPadLength() == golden.padLength,
                            std::string("the default pad length for ") + golden.name + " is "
                                + std::to_string(golden.padLength) + ", measured "
                                + std::to_string(filter.getDefaultPadLength()));

            const double* const outputs[]{ golden.constantOutput, golden.rampOutput, golden.sineOutput,
                                           golden.noiseOutput };
            for (std::size_t signal = 0; signal < 4; ++signal) {
                const std::vector<double> input(
                    fromGolden<double>(inputs[signal], goldens::offlineLength));
                const std::vector<double> got(filter.filtfilt(input));
                double caseWorst{ 0.0 };
                for (std::size_t i = 0; i < input.size(); ++i)
                    caseWorst = std::max(caseWorst, std::abs(got[i] - outputs[signal][i]));
                caseWorst /= scaleOf(outputs[signal], input.size());
                if (caseWorst > worst) {
                    worst = caseWorst;
                    worstName = std::string(golden.name) + " on " + inputNames[signal];
                }
                ++compared;
                failed |= check(got.size() == input.size(),
                                std::string("filtfilt returns one sample per input sample for ")
                                    + golden.name + " on " + inputNames[signal]);
                failed |= checkClose(caseWorst, 0.0, scipyTolerance,
                                     std::string("and matches scipy.signal.sosfiltfilt for ") + golden.name
                                         + " on " + inputNames[signal]);
            }
        }
        std::cout << "\t" << compared << " design-and-signal pairs, worst error relative to the signal "
                  << atFullPrecision(worst) << " (" << worstName << ")" << std::endl;
        failed |= check(compared == 24, "six designs times four signals were compared, measured "
                                            + std::to_string(compared));
        return failed ? 1 : 0;
    }

    int runDefaultPadLengthMatchesScipy() {
        bool failed{ false };
        // scipy's padlen is 3*(2*sections + 1 - min(#{b2 == 0}, #{a2 == 0})), and the subtraction is
        // the half the six even-order designs in matchesScipySosFiltFilt cannot see: they have no
        // first-order section, so the term is zero for every one of them and a library that dropped
        // it entirely would still match them sample for sample. These rows are orders 1 to 6 of the
        // same low-pass plus two odd-order high-passes, and five of the eight carry a section that
        // holds an unpaired real pole with b2 and a2 both zero.
        std::size_t withFirstOrderSection{ 0 };
        for (std::size_t index = 0; index < goldens::padLengthCaseCount; ++index) {
            const goldens::PadLengthCase& golden = goldens::padLengthCases[index];
            const SosFilter<double> filter(parametersFromGolden(golden.sections, golden.sectionCount));
            failed |= check(filter.getSectionCount() == golden.sectionCount,
                            std::string("the cascade for ") + golden.name + " has "
                                + std::to_string(golden.sectionCount) + " sections, measured "
                                + std::to_string(filter.getSectionCount()));
            failed |= check(filter.getDefaultPadLength() == golden.padLength,
                            std::string("and its default pad length is scipy's ")
                                + std::to_string(golden.padLength) + ", measured "
                                + std::to_string(filter.getDefaultPadLength()));
            if (golden.zeroSecondOrderNumerators > 0 || golden.zeroSecondOrderDenominators > 0)
                ++withFirstOrderSection;
        }
        failed |= check(withFirstOrderSection == 5,
                        "five of the eight designs carry a first-order section, so the subtraction in the "
                        "formula is exercised, measured " + std::to_string(withFirstOrderSection));

        // And that the pad length is not merely reported but USED: the same signal through the same
        // design gives a different answer at a different pad length, which is what makes the number
        // above worth being right about.
        const SosFilter<double> odd(
            parametersFromGolden(goldens::padLengthCases[2].sections, goldens::padLengthCases[2].sectionCount));
        const std::vector<double> ramp(fromGolden<double>(goldens::rampInput, goldens::padModeSignalLength));
        const std::vector<double> atDefault(odd.filtfilt(ramp));
        const std::vector<double> atTwelve(odd.filtfilt(ramp, PadMode::Odd, 12));
        const std::vector<double> atFifty(odd.filtfilt(ramp, PadMode::Odd, 50));
        std::size_t differences{ 0 };
        double spread{ 0.0 };
        for (std::size_t i = 0; i < ramp.size(); ++i) {
            if (atDefault[i] != atTwelve[i])
                ++differences;
            spread = std::max(spread, std::abs(atFifty[i] - atDefault[i]));
        }
        failed |= check(differences == 0,
                        "asking for pad length 0 is bit-for-bit asking for 12, which is what the formula "
                        "says for this design, differing samples " + std::to_string(differences));
        failed |= check(spread > 1e-4,
                        "while pad length 50 gives a different answer, difference " + atFullPrecision(spread));
        return failed ? 1 : 0;
    }

    int runMatchesScipyUnderEveryPadMode() {
        bool failed{ false };
        double worst{ 0.0 };
        std::string worstName;
        std::size_t compared{ 0 };

        for (std::size_t index = 0; index < goldens::padModeCaseCount; ++index) {
            const goldens::PadModeCase& golden = goldens::padModeCases[index];
            const PadMode padMode = (std::strcmp(golden.padMode, "even") == 0)       ? PadMode::Even
                                    : (std::strcmp(golden.padMode, "constant") == 0) ? PadMode::Constant
                                                                                     : PadMode::None;
            const SosFilter<double> filter(parametersFromGolden(golden.sections, golden.sectionCount));

            // The pad the golden was generated with, which for Even and Constant is scipy's default
            // for this design and for None is nothing at all. Asserted here because these calls take
            // the default pad length, so a disagreement would move every sample below and the
            // comparison would be against scipy's answer to a different question.
            const std::size_t wanted = (padMode == PadMode::None) ? 0 : filter.getDefaultPadLength();
            failed |= check(wanted == golden.padLength,
                            std::string("the pad length this call uses is the one scipy used for ")
                                + golden.name + " with " + golden.padMode + " padding, "
                                + std::to_string(wanted) + " against " + std::to_string(golden.padLength));

            const double* const outputs[]{ golden.rampOutput, golden.noiseOutput };
            const double* const inputs[]{ goldens::rampInput, goldens::noiseInput };
            const char* const inputNames[]{ "ramp", "noise" };
            for (std::size_t signal = 0; signal < 2; ++signal) {
                const std::vector<double> input(
                    fromGolden<double>(inputs[signal], goldens::padModeSignalLength));
                const std::vector<double> got(filter.filtfilt(input, padMode));
                double caseWorst{ 0.0 };
                for (std::size_t i = 0; i < input.size(); ++i)
                    caseWorst = std::max(caseWorst, std::abs(got[i] - outputs[signal][i]));
                caseWorst /= scaleOf(outputs[signal], input.size());
                if (caseWorst > worst) {
                    worst = caseWorst;
                    worstName = std::string(golden.name) + " " + golden.padMode + " on " + inputNames[signal];
                }
                ++compared;
                failed |= checkClose(caseWorst, 0.0, scipyTolerance,
                                     std::string("filtfilt with ") + golden.padMode + " padding matches scipy "
                                         "for " + golden.name + " on " + inputNames[signal]);
            }
        }
        std::cout << "\t" << compared << " pad-mode comparisons, worst error relative to the signal "
                  << atFullPrecision(worst) << " (" << worstName << ")" << std::endl;
        failed |= check(compared == 18,
                        "three pad modes times three designs times two signals, measured "
                            + std::to_string(compared));

        // The half a golden comparison alone would not say: the four modes are actually DIFFERENT.
        // If PadMode were ignored and every call ran Odd, the goldens above would fail -- but only
        // by the small amounts the modes differ by at the ends, so this states the size of it.
        const goldens::PadModeCase& reference = goldens::padModeCases[3];
        const SosFilter<double> filter(parametersFromGolden(reference.sections, reference.sectionCount));
        const std::vector<double> ramp(fromGolden<double>(goldens::rampInput, goldens::padModeSignalLength));
        const std::vector<double> odd(filter.filtfilt(ramp, PadMode::Odd));
        const PadMode others[]{ PadMode::Even, PadMode::Constant, PadMode::None };
        const char* const otherNames[]{ "even", "constant", "none" };
        for (std::size_t m = 0; m < 3; ++m) {
            const std::vector<double> other(filter.filtfilt(ramp, others[m]));
            double difference{ 0.0 };
            for (std::size_t i = 0; i < ramp.size(); ++i)
                difference = std::max(difference, std::abs(other[i] - odd[i]));
            failed |= check(difference > 1e-4,
                            std::string("odd padding and ") + otherNames[m]
                                + " padding give different answers, difference "
                                + atFullPrecision(difference));
        }

        // PadMode::None ignores a pad length, which is scipy's behaviour and not a simplification.
        const std::vector<double> noneDefault(filter.filtfilt(ramp, PadMode::None));
        const std::vector<double> noneWithLength(filter.filtfilt(ramp, PadMode::None, 100));
        std::size_t differences{ 0 };
        for (std::size_t i = 0; i < ramp.size(); ++i) {
            if (noneDefault[i] != noneWithLength[i])
                ++differences;
        }
        failed |= check(differences == 0,
                        "and PadMode::None ignores the pad length it is given, differing samples "
                            + std::to_string(differences));
        return failed ? 1 : 0;
    }

    int runConstantInputIsExact() {
        bool failed{ false };
        // The one input the steady-state seeding makes exact whatever the padding is: every padded
        // sample is the same number, so both passes start settled and stay settled. A 700 N force
        // plate held still is the recording this matters for.
        const double level = 700.0;
        const std::vector<double> constant(makeConstant<double>(600, level));
        double worst{ 0.0 };
        const PadMode modes[]{ PadMode::Odd, PadMode::Even, PadMode::Constant, PadMode::None };
        const char* const modeNames[]{ "odd", "even", "constant", "none" };
        for (std::size_t index = 0; index < goldens::filtfiltCaseCount; ++index) {
            const goldens::FiltfiltCase& golden = goldens::filtfiltCases[index];
            // A high-pass or a band-stop does not pass DC at unit gain, so the exact answer is the
            // cascade's DC gain squared times the level -- squared because a filtfilt applies the
            // magnitude twice. The gain is worked out here from the golden coefficients rather than
            // read out of the filter, so that the oracle stays independent of getResponseAt.
            const SosFilter<double> filter(parametersFromGolden(golden.sections, golden.sectionCount));
            double dcGain{ 1.0 };
            for (std::size_t k = 0; k < golden.sectionCount; ++k) {
                const double* row = golden.sections + 6 * k;
                dcGain *= (row[0] + row[1] + row[2]) / (row[3] + row[4] + row[5]);
            }
            const double settled = level * dcGain * dcGain;
            for (std::size_t m = 0; m < 4; ++m) {
                const std::vector<double> got(filter.filtfilt(constant, modes[m]));
                double caseWorst{ 0.0 };
                for (double value : got)
                    caseWorst = std::max(caseWorst, std::abs(value - settled));
                worst = std::max(worst, caseWorst);
                // Measured worst 5.9e-10 on a level of 700, which is 8.5e-13 of the signal, across
                // all six designs and all four pad modes on MSVC 14.44 and GCC 11.4. The tolerance
                // is a fraction of the level rather than an absolute number, because the error
                // scales with the signal and an absolute one would mean something different for a
                // force plate and for a normalised EMG. 1e-11 of 700 is twelve times the worst
                // measurement; a filtfilt that had lost its seeding is out by more than 100.
                failed |= checkClose(caseWorst, 0.0, 1e-11 * level,
                                     std::string("a constant 700 comes back exactly for ") + golden.name
                                         + " with " + modeNames[m] + " padding");
            }
        }
        std::cout << "\tworst |y - 700*H(1)^2| over all six designs and all four pad modes: "
                  << atFullPrecision(worst) << std::endl;

        // The negative control: without the steady-state seeding a constant does NOT come back
        // exactly, and the error is at the ends. A forward-and-back pass built by hand out of pass()
        // from a zero state is the same algorithm with the seeding taken out.
        SosFilter<double> plain(parametersFromGolden(goldens::filtfiltCases[1].sections,
                                                     goldens::filtfiltCases[1].sectionCount));
        std::vector<double> forward(plain.pass(constant, InitialState::Zero));
        std::reverse(forward.begin(), forward.end());
        std::vector<double> backward(plain.pass(forward, InitialState::Zero));
        std::reverse(backward.begin(), backward.end());
        double unseededWorst{ 0.0 };
        for (double value : backward)
            unseededWorst = std::max(unseededWorst, std::abs(value - level));
        failed |= check(unseededWorst > 100.0,
                        "while an unseeded forward-and-back pass is out by more than 100 N, measured "
                            + atFullPrecision(unseededWorst));
        return failed ? 1 : 0;
    }

    int runRampErrorMatchesDocumentedTable() {
        bool failed{ false };
        // The honest table. A zero-lag filter reproduces a LINEAR TREND only as well as its padding
        // extrapolates one, and scipy's default pad is 15 samples for this design. The oracle for
        // "reproduces" is the ramp itself, which is exact; the oracle for "and our numbers are
        // scipy's numbers" is the committed trace of scipy's own output at each pad length.
        const SosFilter<double> filter(
            parametersFromGolden(goldens::rampTableSections, goldens::rampTableSectionCount));
        const std::vector<double> ramp(fromGolden<double>(goldens::longRampInput, goldens::longRampLength));
        failed |= check(filter.getDefaultPadLength() == 15,
                        "the design in the table has a default pad length of 15, measured "
                            + std::to_string(filter.getDefaultPadLength()));

        for (std::size_t index = 0; index < goldens::rampPadCaseCount; ++index) {
            const goldens::RampPadCase& golden = goldens::rampPadCases[index];
            const std::vector<double> got(filter.filtfilt(ramp, PadMode::Odd, golden.padLength));

            double worstAgainstRamp{ 0.0 };
            for (std::size_t i = 0; i < ramp.size(); ++i)
                worstAgainstRamp = std::max(worstAgainstRamp, std::abs(got[i] - ramp[i]));
            // Asserted as a band around what scipy itself achieves, plus and minus one per cent: the
            // number is a property of the design and the pad length, and a library that reproduced
            // the ramp BETTER than scipy would not be reproducing sosfiltfilt.
            failed |= checkCloseRel(worstAgainstRamp, golden.maxAbsoluteError, 1e-2,
                                    "pad length " + std::to_string(golden.padLength)
                                        + " reproduces the ramp to the error scipy measures");

            double worstAgainstScipy{ 0.0 };
            for (std::size_t i = 0; i < goldens::rampTraceLength; ++i)
                worstAgainstScipy = std::max(
                    worstAgainstScipy,
                    std::abs(got[i * goldens::rampTraceDecimation] - golden.trace[i]));
            worstAgainstScipy /= scaleOf(golden.trace, goldens::rampTraceLength);
            failed |= checkClose(worstAgainstScipy, 0.0, scipyTolerance,
                                 "and sample for sample it is scipy's own output at that pad length");

            std::cout << "\tpad length " << golden.padLength << " (0 means the default): worst |y - ramp| "
                      << atFullPrecision(worstAgainstRamp) << ", which is "
                      << atFullPrecision(100.0 * worstAgainstRamp / ramp.back()) << " per cent of the "
                      << "signal's range" << std::endl;
        }

        // The ordering, which is the statement the table is for: a longer pad is monotonically
        // better, and the default is the worst of the four by three orders of magnitude.
        for (std::size_t index = 1; index < goldens::rampPadCaseCount; ++index) {
            failed |= check(goldens::rampPadCases[index].maxAbsoluteError
                                < goldens::rampPadCases[index - 1].maxAbsoluteError,
                            "a longer pad reproduces the ramp better, at index " + std::to_string(index));
        }
        failed |= check(goldens::rampPadCases[0].maxAbsoluteError > 0.5,
                        "and the default pad leaves an error of more than 0.5 in a signal that spans 20, "
                        "which is the number the documentation has to carry");
        return failed ? 1 : 0;
    }

    int runFiltfiltDoesNotDisturbStreamingState() {
        bool failed{ false };
        // filtfilt is const and works on a scratch copy, so a filter that is halfway through a live
        // recording can be asked for a zero-lag pass over what it has collected so far without the
        // live stream moving by a bit.
        const SosParameters<double> design(
            parametersFromGolden(goldens::filtfiltCases[2].sections, goldens::filtfiltCases[2].sectionCount));
        const std::vector<double> input(fromGolden<double>(goldens::noiseInput, goldens::noiseLength));

        SosFilter<double> streaming(design);
        SosFilter<double> undisturbed(design);
        for (std::size_t i = 0; i < 100; ++i) {
            streaming.filter(input[i]);
            undisturbed.filter(input[i]);
        }

        const std::vector<double> firstHundred(input.begin(), input.begin() + 100);
        const std::vector<double> zeroLag(streaming.filtfilt(firstHundred));
        failed |= check(zeroLag.size() == firstHundred.size(),
                        "the zero-lag pass returns one sample per input sample");

        std::size_t differences{ 0 };
        for (std::size_t k = 0; k < streaming.getSectionCount(); ++k) {
            if (streaming.getSections()[k].getState1() != undisturbed.getSections()[k].getState1()
                || streaming.getSections()[k].getState2() != undisturbed.getSections()[k].getState2())
                ++differences;
        }
        failed |= check(differences == 0,
                        "and every state word of the streaming filter is untouched by it, sections that "
                        "moved " + std::to_string(differences));

        std::size_t sampleDifferences{ 0 };
        for (std::size_t i = 100; i < input.size(); ++i) {
            if (streaming.filter(input[i]) != undisturbed.filter(input[i]))
                ++sampleDifferences;
        }
        failed |= check(sampleDifferences == 0,
                        "so the rest of the stream is bit-for-bit what it would have been, differing "
                        "samples " + std::to_string(sampleDifferences));

        // And the control that says the comparison could have failed: a resetState() on the same
        // filter DOES move the stream.
        streaming.resetState();
        failed |= check(streaming.filter(input[0]) != undisturbed.filter(input[0]),
                        "while a filter that HAD been reset produces a different next sample");
        return failed ? 1 : 0;
    }

    int runRejectsSignalShorterThanPad() {
        bool failed{ false };
        const SosFilter<double> filter(
            parametersFromGolden(goldens::rampTableSections, goldens::rampTableSectionCount));
        const std::vector<double> shortSignal(makeConstant<double>(10, 1.0));

        failed |= checkThrows([&] { const std::vector<double> y(filter.filtfilt(shortSignal)); },
                              "padLength",
                              "a signal shorter than the default pad is rejected, naming padLength");
        failed |= checkThrows([&] { const std::vector<double> y(filter.filtfilt(shortSignal)); },
                              "padLength=15", "and the message carries the length it used");
        failed |= checkThrows(
            [&] {
                const std::vector<double> y(filter.filtfilt(makeConstant<double>(200, 1.0), PadMode::Odd, 500));
            },
            "padLength=500", "an explicit pad longer than the signal is rejected too");

        // The boundary, both sides of it. scipy's rule is size > padLength and not size >= padLength,
        // so a signal of exactly the pad length is refused and one sample more is accepted.
        failed |= checkThrows(
            [&] { const std::vector<double> y(filter.filtfilt(makeConstant<double>(15, 1.0))); },
            "padLength=15", "a signal of exactly the pad length is refused");
        const std::vector<double> justLongEnough(filter.filtfilt(makeConstant<double>(16, 1.0)));
        failed |= check(justLongEnough.size() == 16,
                        "while one sample more is accepted, measured " + std::to_string(justLongEnough.size()));

        // An empty signal, and a filter with no design at all.
        failed |= checkThrows([&] { const std::vector<double> y(filter.filtfilt(std::vector<double>())); },
                              "padLength", "an empty signal is rejected");
        const SosFilter<double> unconfigured;
        failed |= checkThrows(
            [&] { const std::vector<double> y(unconfigured.filtfilt(makeConstant<double>(100, 1.0))); },
            "sectionCount=0", "and so is a filter that has no sections");
        // And it says so through the accessor as well. The formula answers 3 for an empty cascade,
        // which would tell a caller sizing its recording against getDefaultPadLength() that four
        // samples are enough for a filter that refuses every signal it is given.
        failed |= check(unconfigured.getDefaultPadLength() == 0,
                        "a filter with no sections reports a default pad length of 0, measured "
                            + std::to_string(unconfigured.getDefaultPadLength()));
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "matchesScipySosFiltFilt", &runMatchesScipySosFiltFilt },
        { "defaultPadLengthMatchesScipy", &runDefaultPadLengthMatchesScipy },
        { "matchesScipyUnderEveryPadMode", &runMatchesScipyUnderEveryPadMode },
        { "constantInputIsExact", &runConstantInputIsExact },
        { "rampErrorMatchesDocumentedTable", &runRampErrorMatchesDocumentedTable },
        { "filtfiltDoesNotDisturbStreamingState", &runFiltfiltDoesNotDisturbStreamingState },
        { "rejectsSignalShorterThanPad", &runRejectsSignalShorterThanPad },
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
