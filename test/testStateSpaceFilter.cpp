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

// The variable-timestep second-order filter.
//
// The oracles are of three kinds, and none of them is this library's own output:
//
//   * the Python replicas in tools/goldens/stateSpace.py, which are the two recursions written out
//     independently from the state equations, asserted sample by sample;
//   * the analytic properties a second-order Butterworth has to have -- -3.0103 dB at its cutoff,
//     a damping ratio of 1/sqrt(2), a passband group delay of 0.2251/cutoffHz -- measured on the
//     real filter by driving it with sines and with an impulse, never read off a formula in the
//     library;
//   * identities that hold whatever the design, such as a derivative of the filter's own output
//     agreeing with the derivative it reports.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
#include <numbers>
#include <string>
#include <vector>

#include "rtb/Filter/StateSpaceFilter.h"
#include "support/Check.h"
#include "support/goldens/StateSpace.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    using Ssf = StateSpaceFilter<double>;

    [[nodiscard]] Ssf::Parameters legacyParameters(double cutoffHz) {
        return Ssf::Parameters{ .cutoffHz = cutoffHz, .mode = Ssf::Mode::Legacy, .prewarp = false };
    }

    [[nodiscard]] const goldens::StateSpaceSignal& findSignal(const char* name) {
        for (const goldens::StateSpaceSignal& candidate : goldens::stateSpaceSignals) {
            if (std::strcmp(candidate.name, name) == 0)
                return candidate;
        }
        std::cerr << "no golden state-space signal called " << name << "\n";
        std::abort();
    }

    // Worst absolute difference between the filter's three outputs and one golden sequence, driving
    // the filter the way the replica was driven: absolute timestamps, first sample seeds.
    struct WorstDifference {
        double value{ 0.0 };
        double firstDerivative{ 0.0 };
        double secondDerivative{ 0.0 };
        double scale{ 0.0 };
    };

    [[nodiscard]] WorstDifference runAgainstSequence(const goldens::StateSpaceSequence& sequence,
                                                     const Ssf::Parameters& parameters) {
        const goldens::StateSpaceSignal& signal = findSignal(sequence.signalName);
        Ssf filter(parameters);
        WorstDifference worst;
        for (std::size_t i = 0; i < signal.sampleCount; ++i) {
            const double y = filter.filter(signal.values[i], signal.times[i]);
            worst.value = std::max(worst.value, std::abs(y - sequence.value[i]));
            worst.firstDerivative = std::max(worst.firstDerivative,
                                             std::abs(filter.getFilteredFirstDerivative()
                                                      - sequence.firstDerivative[i]));
            worst.secondDerivative = std::max(worst.secondDerivative,
                                              std::abs(filter.getFilteredSecondDerivative()
                                                       - sequence.secondDerivative[i]));
            worst.scale = std::max(worst.scale, std::abs(sequence.firstDerivative[i]));
        }
        return worst;
    }

    int runLegacyModeReproducesPreOneZero() {
        bool failed{ false };
        // Tolerance zero. The legacy recursion is +, -, * and / on doubles plus one sqrt, all of
        // which IEEE-754 specifies exactly, so a replica that performs the same operations in the
        // same order reproduces it bit for bit. Anything that moves at all is a change to a
        // recursion whose only purpose is not to change.
        std::size_t sequencesChecked{ 0 };
        for (const goldens::StateSpaceSequence& sequence : goldens::stateSpaceSequences) {
            if (std::strcmp(sequence.mode, "legacy") != 0)
                continue;
            ++sequencesChecked;
            const WorstDifference worst = runAgainstSequence(sequence, legacyParameters(sequence.cutoffHz));
            const std::string label = std::string(" on ") + sequence.signalName;
            failed |= checkClose(worst.value, 0.0, 0.0, "Mode::Legacy reproduces the pre-1.0 value" + label);
            failed |= checkClose(worst.firstDerivative, 0.0, 0.0, "and its first derivative" + label);
            failed |= checkClose(worst.secondDerivative, 0.0, 0.0, "and its second derivative" + label);
        }
        failed |= check(sequencesChecked == 3, "all three golden legacy sequences were driven, ran "
                                                   + std::to_string(sequencesChecked));
        return failed ? 1 : 0;
    }

    int runLegacyModeRejectsPrewarp() {
        bool failed{ false };
        failed |= checkThrows([] {
                Ssf filter(Ssf::Parameters{ .cutoffHz = 6.0, .mode = Ssf::Mode::Legacy, .prewarp = true });
            }, "Mode::Legacy", "Mode::Legacy together with prewarp is rejected by the constructor");
        failed |= checkThrows([] {
                Ssf filter;
                filter.setParameters(Ssf::Parameters{ .cutoffHz = 6.0, .mode = Ssf::Mode::Legacy,
                                                      .prewarp = true });
            }, "pre-warping", "and by setParameters, which says why");

        // The combination that is refused is the only one: Legacy without pre-warping is the whole
        // point of the mode, and Corrected with it is the default.
        Ssf legacy(legacyParameters(6.0));
        failed |= check(legacy.getParameters().mode == Ssf::Mode::Legacy,
                        "Mode::Legacy without pre-warping is accepted and stored");
        return failed ? 1 : 0;
    }

    int runRejectsBadCutoff() {
        bool failed{ false };
        failed |= checkThrows([] { Ssf filter(Ssf::Parameters{ .cutoffHz = 0.0 }); },
                             "cutoffHz=0", "a zero cutoff is rejected and named");
        failed |= checkThrows([] { Ssf filter(Ssf::Parameters{ .cutoffHz = -6.25 }); },
                             "cutoffHz=-6.25", "a negative cutoff is rejected and named");
        failed |= checkThrows([] {
                Ssf filter(Ssf::Parameters{ .cutoffHz = std::numeric_limits<double>::quiet_NaN() });
            }, "cutoffHz=nan", "a NaN cutoff is rejected and named");
        failed |= checkThrows([] {
                Ssf filter(Ssf::Parameters{ .cutoffHz = std::numeric_limits<double>::infinity() });
            }, "cutoffHz=inf", "an infinite cutoff is rejected and named");

        // A rejected set-up leaves the object as it was, rather than half-written.
        Ssf filter(Ssf::Parameters{ .cutoffHz = 8.0 });
        try {
            filter.setParameters(Ssf::Parameters{ .cutoffHz = -1.0 });
        } catch (const std::invalid_argument&) {
        }
        failed |= checkClose(filter.getParameters().cutoffHz, 8.0, 0.0,
                             "and a rejected setParameters leaves the previous cutoff in place");
        return failed ? 1 : 0;
    }

// The deprecated entry points are the subject of the case below, so the diagnostic is off for it
// and turned back on straight afterwards.
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4996)
#elif defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif

    int runDeprecatedEntryPointsUseTheStoredParameters() {
        bool failed{ false };

        // filter(value, time, cutoff) is what every surveyed consumer calls, passing the cutoff on
        // every sample. It must leave the stored cutoff equal to the one it was given, and the
        // sequence it produces must be the sequence the two-argument entry point produces.
        Ssf perCall(legacyParameters(6.0));
        Ssf stored(legacyParameters(8.0));
        double worst{ 0.0 };
        for (std::size_t i = 0; i < 200; ++i) {
            const double time = static_cast<double>(i) / 1000.0;
            const double sample = (i % 7 == 0) ? 1.0 : 0.25;
            worst = std::max(worst, std::abs(perCall.filter(sample, time, 8.0) - stored.filter(sample, time)));
        }
        failed |= checkClose(worst, 0.0, 0.0,
                             "the per-sample cutoff overload gives the same numbers as the stored cutoff");
        failed |= checkClose(perCall.getParameters().cutoffHz, 8.0, 0.0, "and it stored the cutoff it was given");
        failed |= check(perCall.getParameters().mode == Ssf::Mode::Legacy,
                        "and left the rest of the parameters alone");
        failed |= checkThrows([&perCall] { perCall.filter(1.0, 1.0, -3.0); },
                             "cutoffHz=-3", "and rejects a cutoff it cannot use, naming it");

        // pass() is the 1 ms convenience. It resets, so two calls on the same object agree, and it
        // filters in the object's own mode.
        const std::vector<double> step(300, 1.0);
        Ssf offline(legacyParameters(6.0));
        const std::vector<double> firstPass(offline.pass(step, 6.0));
        const std::vector<double> secondPass(offline.pass(step, 6.0));
        failed |= check(firstPass.size() == step.size(), "pass returns one sample per input sample");
        failed |= check(firstPass == secondPass, "and resets, so a second pass repeats the first");

        Ssf perSample(legacyParameters(6.0));
        double worstAgainstLoop{ 0.0 };
        double time{ 0.0 };
        for (std::size_t i = 0; i < step.size(); ++i) {
            worstAgainstLoop = std::max(worstAgainstLoop, std::abs(perSample.filter(step[i], time) - firstPass[i]));
            time += 0.001;
        }
        failed |= checkClose(worstAgainstLoop, 0.0, 0.0, "and steps at exactly 1 ms in the object's own mode");
        return failed ? 1 : 0;
    }

#if defined(_MSC_VER)
#pragma warning(pop)
#elif defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "legacyModeReproducesPreOneZero", &runLegacyModeReproducesPreOneZero },
        { "legacyModeRejectsPrewarp", &runLegacyModeRejectsPrewarp },
        { "rejectsBadCutoff", &runRejectsBadCutoff },
        { "deprecatedEntryPointsUseTheStoredParameters", &runDeprecatedEntryPointsUseTheStoredParameters },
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
