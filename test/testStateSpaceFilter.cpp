/* -------------------------------------------------------------------------- *
 * Copyright (c) 2010-2026 C. Pizzolato, M. Reggiani                          *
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

// The oracles are the Python replicas in tools/goldens/stateSpace.py, the analytic properties of a
// second-order Butterworth measured on the filter, and identities that hold whatever the design.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
#include <numbers>
#include <span>
#include <string>
#include <vector>

#include "rtb/Filter/StateSpaceFilter.h"
#include "support/Check.h"
#include "support/goldens/StateSpace.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    using Ssf = StateSpaceFilter<double>;

    // 20*log10(1/sqrt(2)), the gain a Butterworth has at its own cutoff.
    constexpr double minusThreeDecibels = -3.0102999566398120;

    [[nodiscard]] Ssf::Parameters legacyParameters(double cutoffHz) {
        return Ssf::Parameters{ .cutoffHz = cutoffHz, .mode = Ssf::Mode::Legacy, .prewarp = false };
    }

    [[nodiscard]] Ssf::Parameters correctedParameters(double cutoffHz, bool prewarp) {
        return Ssf::Parameters{ .cutoffHz = cutoffHz, .mode = Ssf::Mode::Corrected, .prewarp = prewarp };
    }

    [[nodiscard]] const goldens::StateSpaceResponse& findResponse(const char* mode, double cutoffHz,
                                                                  double sampleRateHz) {
        for (const goldens::StateSpaceResponse& row : goldens::stateSpaceResponses) {
            if (std::strcmp(row.mode, mode) == 0 && row.cutoffHz == cutoffHz
                && row.sampleRateHz == sampleRateHz)
                return row;
        }
        std::cerr << "no golden state-space response for " << mode << " at " << cutoffHz << " Hz\n";
        std::abort();
    }

    struct Fit {
        double magnitude{ 0.0 };
        double phaseRad{ 0.0 };
    };

    // The full two-by-two normal equations: the tail is not a whole number of periods, and
    // dropping the cross term costs three digits. 20000 samples is twenty time constants.
    [[nodiscard]] Fit fitResponse(const Ssf::Parameters& parameters, double sampleRateHz, double probeHz,
                                  int cycles) {
        Ssf filter(parameters);
        const int settleSamples = 20000;
        const int samplesPerCycle = static_cast<int>(std::floor(sampleRateHz / probeHz));
        const int sampleCount = settleSamples + cycles * samplesPerCycle;
        double sinSin{ 0.0 }, cosCos{ 0.0 }, sinCos{ 0.0 }, outSin{ 0.0 }, outCos{ 0.0 };
        for (int i = 0; i < sampleCount; ++i) {
            const double time = i / sampleRateHz;
            const double phase = 2.0 * std::numbers::pi * probeHz * time;
            const double y = filter.filter(std::sin(phase), time);
            if (i >= settleSamples) {
                const double sine = std::sin(phase);
                const double cosine = std::cos(phase);
                sinSin += sine * sine;
                cosCos += cosine * cosine;
                sinCos += sine * cosine;
                outSin += y * sine;
                outCos += y * cosine;
            }
        }
        const double determinant = sinSin * cosCos - sinCos * sinCos;
        const double alpha = (outSin * cosCos - outCos * sinCos) / determinant;
        const double beta = (outCos * sinSin - outSin * sinCos) / determinant;
        return Fit{ std::hypot(alpha, beta), std::atan2(beta, alpha) };
    }

    [[nodiscard]] double gainDbAt(const Ssf::Parameters& parameters, double sampleRateHz, double probeHz) {
        return 20.0 * std::log10(fitResponse(parameters, sampleRateHz, probeHz, 400).magnitude);
    }

    // Bisection on the measured gain, monotone through the cutoff for every design here.
    [[nodiscard]] double minusThreeDbHz(const Ssf::Parameters& parameters, double sampleRateHz) {
        double low = sampleRateHz * 1e-4;
        double high = sampleRateHz * 0.45;
        for (int iteration = 0; iteration < 40; ++iteration) {
            const double middle = 0.5 * (low + high);
            if (gainDbAt(parameters, sampleRateHz, middle) > minusThreeDecibels)
                low = middle;
            else
                high = middle;
        }
        return 0.5 * (low + high);
    }

    // Recovered from the filter's own impulse response rather than a coefficient it holds. Only
    // for cutoffHz/sampleRateHz <= 0.02: at 300 Hz and 1 kHz it returns 0.509 for a correct filter.
    [[nodiscard]] double dampingRatioFromImpulseResponse(const Ssf::Parameters& parameters,
                                                         double sampleRateHz) {
        Ssf filter(parameters);
        const std::size_t sampleCount = 400;
        std::vector<double> response(sampleCount);
        for (std::size_t n = 0; n < sampleCount; ++n) {
            const double sample = (n == 1) ? 1.0 : 0.0;
            response[n] = filter.filter(sample, static_cast<double>(n) / sampleRateHz);
        }
        double s11{ 0.0 }, s12{ 0.0 }, s22{ 0.0 }, r1{ 0.0 }, r2{ 0.0 };
        // From n = 4: one sample early, the input term is not yet zero and this returns 0.443.
        for (std::size_t n = 4; n < sampleCount; ++n) {
            const double first = response[n - 1];
            const double second = response[n - 2];
            s11 += first * first;
            s12 += first * second;
            s22 += second * second;
            r1 -= response[n] * first;
            r2 -= response[n] * second;
        }
        const double determinant = s11 * s22 - s12 * s12;
        const double a1 = (r1 * s22 - r2 * s12) / determinant;
        const double a2 = (r2 * s11 - r1 * s12) / determinant;
        const std::complex<double> root(std::sqrt(std::complex<double>(a1 * a1 - 4.0 * a2, 0.0)));
        const std::complex<double> pole(0.5 * (-a1 + root));
        const std::complex<double> exponent(std::log(pole) * sampleRateHz);
        return -exponent.real() / std::abs(exponent);
    }

    [[nodiscard]] const goldens::StateSpaceSignal& findSignal(const char* name) {
        for (const goldens::StateSpaceSignal& candidate : goldens::stateSpaceSignals) {
            if (std::strcmp(candidate.name, name) == 0)
                return candidate;
        }
        std::cerr << "no golden state-space signal called " << name << "\n";
        std::abort();
    }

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
        // Tolerance zero: IEEE-754 specifies every operation in the recursion exactly.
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

        Ssf filter(Ssf::Parameters{ .cutoffHz = 8.0 });
        try {
            filter.setParameters(Ssf::Parameters{ .cutoffHz = -1.0 });
        } catch (const std::invalid_argument&) {
        }
        failed |= checkClose(filter.getParameters().cutoffHz, 8.0, 0.0,
                             "and a rejected setParameters leaves the previous cutoff in place");
        return failed ? 1 : 0;
    }

    int runCorrectedModeMatchesTheReplica() {
        bool failed{ false };
        // Both pre-warped and plain, because pre-warping is the shipped default and would
        // otherwise be held only by the aggregate response measurements below.
        std::size_t sequencesChecked{ 0 };
        for (const goldens::StateSpaceSequence& sequence : goldens::stateSpaceSequences) {
            const bool prewarped = std::strcmp(sequence.mode, "correctedPrewarped") == 0;
            if (!prewarped && std::strcmp(sequence.mode, "corrected") != 0)
                continue;
            ++sequencesChecked;
            const WorstDifference worst =
                runAgainstSequence(sequence, correctedParameters(sequence.cutoffHz, prewarped));
            const std::string label = std::string(prewarped ? " pre-warped on " : " on ")
                                      + sequence.signalName;
            failed |= checkClose(worst.value, 0.0, 0.0, "the corrected value matches the replica" + label);
            failed |= checkClose(worst.firstDerivative, 0.0, 0.0, "and its first derivative" + label);
            failed |= checkClose(worst.secondDerivative, 0.0, 0.0, "and its second derivative" + label);
        }
        failed |= check(sequencesChecked == 5, "all five golden corrected sequences were driven, three "
                                               "plain and two pre-warped, ran "
                                                   + std::to_string(sequencesChecked));
        return failed ? 1 : 0;
    }

    int runCutoffIsMinusThreeDbAtF0() {
        bool failed{ false };
        // Unwarped, the bilinear transform moves the cutoff by O((cutoffHz/fs)^2), so -3.0103 dB
        // is asserted only where that is below the tolerance.
        double worstAgainstGolden{ 0.0 };
        std::size_t pairsChecked{ 0 };
        std::size_t pairsAtMinusThreeDb{ 0 };
        for (const goldens::StateSpaceResponse& row : goldens::stateSpaceResponses) {
            const bool prewarped = std::strcmp(row.mode, "correctedPrewarped") == 0;
            if (!prewarped && std::strcmp(row.mode, "corrected") != 0)
                continue;
            ++pairsChecked;
            const double measured = gainDbAt(correctedParameters(row.cutoffHz, prewarped), row.sampleRateHz,
                                             row.cutoffHz);
            worstAgainstGolden = std::max(worstAgainstGolden, std::abs(measured - row.gainAtCutoffDb));
            if (prewarped || row.cutoffHz / row.sampleRateHz <= 0.01) {
                ++pairsAtMinusThreeDb;
                failed |= checkClose(measured, minusThreeDecibels, 0.005,
                                     std::string(prewarped ? "pre-warped" : "plain")
                                         + " gain at the cutoff, " + atFullPrecision(row.cutoffHz)
                                         + " Hz at " + atFullPrecision(row.sampleRateHz) + " Hz");
            }
        }
        failed |= checkClose(worstAgainstGolden, 0.0, 1e-7,
                             "and every pair on the golden grid agrees with the replica response");
        failed |= check(pairsChecked == 42 && pairsAtMinusThreeDb == 29,
                        "the grid was walked: " + std::to_string(pairsChecked) + " pairs, "
                            + std::to_string(pairsAtMinusThreeDb) + " of them held to -3.0103 dB");
        return failed ? 1 : 0;
    }

    int runPolesAreButterworth() {
        bool failed{ false };
        // A second-order Butterworth has its poles at a damping ratio of 1/sqrt(2); the pre-1.0
        // recursion is critically damped, ratio 1.0.
        struct Grid {
            double cutoffHz;
            double sampleRateHz;
        };
        constexpr Grid grid[]{ { 2.0, 100.0 }, { 2.0, 1000.0 }, { 6.0, 1000.0 },
                               { 6.0, 2000.0 }, { 10.0, 1000.0 }, { 20.0, 2000.0 } };
        for (const Grid& point : grid) {
            const double zeta = dampingRatioFromImpulseResponse(correctedParameters(point.cutoffHz, false),
                                                                point.sampleRateHz);
            failed |= checkClose(zeta, 1.0 / std::numbers::sqrt2, 0.01,
                                 "damping ratio at " + atFullPrecision(point.cutoffHz) + " Hz, "
                                     + atFullPrecision(point.sampleRateHz) + " Hz");
        }
        return failed ? 1 : 0;
    }

    int runDcGroupDelayMatchesPublishedValue() {
        bool failed{ false };
        // 0.2251/cutoffHz is the published passband delay (van den Bogert et al. 2013), measured
        // from a sine twenty times below the cutoff, where the delay is still within 0.25 % of DC.
        std::size_t pairsChecked{ 0 };
        for (const goldens::StateSpaceResponse& row : goldens::stateSpaceResponses) {
            if (std::strcmp(row.mode, "corrected") != 0 || row.cutoffHz / row.sampleRateHz > 0.05)
                continue;
            ++pairsChecked;
            const double probeHz = row.cutoffHz / 20.0;
            const Fit fit = fitResponse(correctedParameters(row.cutoffHz, false), row.sampleRateHz,
                                        probeHz, 40);
            const double delaySeconds = -fit.phaseRad / (2.0 * std::numbers::pi * probeHz);
            failed |= checkCloseRel(delaySeconds, 0.2251 / row.cutoffHz, 0.02,
                                    "passband group delay at " + atFullPrecision(row.cutoffHz) + " Hz, "
                                        + atFullPrecision(row.sampleRateHz) + " Hz");
        }
        failed |= check(pairsChecked == 14, "the grid below f0/fs = 0.05 was walked, "
                                                + std::to_string(pairsChecked) + " pairs");
        return failed ? 1 : 0;
    }

    int runDerivativesMatchAnalyticResponse() {
        bool failed{ false };
        // The oracle is a least-squares fit of the filter's own value, differentiated analytically.
        const double sampleRateHz = 1000.0;
        const double probeHz = 1.0;
        const double omega = 2.0 * std::numbers::pi * probeHz;
        const int settleSamples = 20000;
        const int tailSamples = 4000;

        Ssf filter(correctedParameters(20.0, false));
        std::vector<double> phases, values, firstDerivatives, secondDerivatives;
        phases.reserve(tailSamples);
        values.reserve(tailSamples);
        firstDerivatives.reserve(tailSamples);
        secondDerivatives.reserve(tailSamples);
        for (int i = 0; i < settleSamples + tailSamples; ++i) {
            const double time = i / sampleRateHz;
            const double phase = omega * time;
            const double y = filter.filter(std::sin(phase), time);
            if (i >= settleSamples) {
                phases.push_back(phase);
                values.push_back(y);
                firstDerivatives.push_back(filter.getFilteredFirstDerivative());
                secondDerivatives.push_back(filter.getFilteredSecondDerivative());
            }
        }

        double sinSin{ 0.0 }, cosCos{ 0.0 }, sinCos{ 0.0 }, outSin{ 0.0 }, outCos{ 0.0 };
        for (std::size_t i = 0; i < phases.size(); ++i) {
            const double sine = std::sin(phases[i]);
            const double cosine = std::cos(phases[i]);
            sinSin += sine * sine;
            cosCos += cosine * cosine;
            sinCos += sine * cosine;
            outSin += values[i] * sine;
            outCos += values[i] * cosine;
        }
        const double determinant = sinSin * cosCos - sinCos * sinCos;
        const double alpha = (outSin * cosCos - outCos * sinCos) / determinant;
        const double beta = (outCos * sinSin - outSin * sinCos) / determinant;
        const double amplitude = std::hypot(alpha, beta);

        double worstValue{ 0.0 }, worstFirst{ 0.0 }, worstSecond{ 0.0 };
        for (std::size_t i = 0; i < phases.size(); ++i) {
            const double sine = std::sin(phases[i]);
            const double cosine = std::cos(phases[i]);
            const double fitted = alpha * sine + beta * cosine;
            worstValue = std::max(worstValue, std::abs(values[i] - fitted) / amplitude);
            worstFirst = std::max(worstFirst, std::abs(firstDerivatives[i] - omega * (alpha * cosine - beta * sine))
                                                  / (omega * amplitude));
            worstSecond = std::max(worstSecond, std::abs(secondDerivatives[i] + omega * omega * fitted)
                                                    / (omega * omega * amplitude));
        }
        failed |= checkClose(worstValue, 0.0, 1e-9, "the steady-state output is the sine the fit says it is");
        failed |= checkClose(worstFirst, 0.0, 1e-5, "the reported first derivative is its derivative");
        // Measured 6.6e-6, against 3.1e-3 for the backward difference this replaces.
        failed |= checkClose(worstSecond, 0.0, 1e-5, "and the reported second derivative is its second");
        return failed ? 1 : 0;
    }

    int runDuplicateTimestampIsANoOp() {
        bool failed{ false };
        // The pre-1.0 code computed the acceleration as 0/0 and left a NaN for the recording.
        Ssf filter(correctedParameters(6.0, false));
        for (std::size_t i = 0; i < 100; ++i)
            filter.filter(std::sin(0.3 * static_cast<double>(i)), static_cast<double>(i) / 1000.0);
        const double time = 99.0 / 1000.0;
        const double value = std::sin(0.3 * 99.0);
        const double beforeValue = filter.getFilteredValue();
        const double beforeFirst = filter.getFilteredFirstDerivative();
        const double beforeSecond = filter.getFilteredSecondDerivative();

        const double repeated = filter.filter(value, time);
        failed |= checkClose(repeated, beforeValue, 0.0, "repeating the sample leaves the value alone");
        failed |= checkClose(filter.getFilteredFirstDerivative(), beforeFirst, 0.0,
                             "and the first derivative alone");
        failed |= checkClose(filter.getFilteredSecondDerivative(), beforeSecond, 0.0,
                             "and the second derivative alone");
        failed |= check(std::isfinite(filter.getFilteredSecondDerivative()),
                        "and the second derivative is finite");

        failed |= checkClose(filter.getLastRawValue(), value, 0.0,
                             "and the repeat is the raw sample the next step averages against");

        filter.filter(value + 1.0, time);
        failed |= checkClose(filter.getFilteredValue(), beforeValue, 0.0,
                             "a different sample at the same timestamp cannot move the value either");
        failed |= checkClose(filter.getFilteredFirstDerivative(), beforeFirst, 0.0,
                             "nor the first derivative");
        failed |= check(std::isfinite(filter.getFilteredSecondDerivative()),
                        "and the second derivative it reports is finite");
        // The repeat becomes the previous raw input, so the sample after it moves by 1.03e-3.
        failed |= checkClose(filter.getLastRawValue(), value + 1.0, 0.0,
                             "but it does become the previous raw input");
        Ssf without(correctedParameters(6.0, false));
        for (std::size_t i = 0; i < 100; ++i)
            without.filter(std::sin(0.3 * static_cast<double>(i)), static_cast<double>(i) / 1000.0);
        const double nextWithRepeat = filter.filter(std::sin(0.3 * 100.0), 0.1);
        const double nextWithout = without.filter(std::sin(0.3 * 100.0), 0.1);
        failed |= check(std::abs(nextWithRepeat - nextWithout) > 1e-4,
                        "and moves the sample after it, by "
                            + atFullPrecision(std::abs(nextWithRepeat - nextWithout)));
        return failed ? 1 : 0;
    }

    int runPrewarpMakesCutoffExact() {
        bool failed{ false };
        // 300 Hz at 1 kHz is the extreme case a consumer reaches; unwarped it lands at 240.6 Hz.
        struct Grid {
            double cutoffHz;
            double sampleRateHz;
        };
        constexpr Grid grid[]{ { 300.0, 1000.0 }, { 6.0, 100.0 }, { 50.0, 1000.0 }, { 20.0, 100.0 } };
        for (const Grid& point : grid) {
            const std::string where = atFullPrecision(point.cutoffHz) + " Hz at "
                                      + atFullPrecision(point.sampleRateHz) + " Hz";
            const double warped = minusThreeDbHz(correctedParameters(point.cutoffHz, true),
                                                 point.sampleRateHz);
            failed |= checkClose(warped, point.cutoffHz, 0.01, "pre-warped, the -3 dB point is at " + where);

            const goldens::StateSpaceResponse& plain =
                findResponse("corrected", point.cutoffHz, point.sampleRateHz);
            const double unwarped = minusThreeDbHz(correctedParameters(point.cutoffHz, false),
                                                   point.sampleRateHz);
            failed |= checkCloseRel(unwarped, plain.minusThreeDbHz, 1e-6,
                                    "and without it, where the replica says: " + where);
        }
        return failed ? 1 : 0;
    }

    int runGapLongerThanHalfACutoffPeriodReseeds() {
        bool failed{ false };
        // Past cutoffHz*dt of 0.5 the pre-warp tangent has passed pi/2 and the recursion has no
        // meaning, so the filter starts again from that sample rather than throwing.
        Ssf filter(correctedParameters(6.0, true));
        failed |= check(!filter.wasLastSampleSeeded(), "a fresh filter has not seeded anything yet");
        filter.filter(0.0, 0.0);
        failed |= check(filter.wasLastSampleSeeded(), "and the first sample it is given seeds it");
        for (std::size_t i = 1; i < 100; ++i)
            filter.filter(std::sin(0.2 * static_cast<double>(i)), static_cast<double>(i) / 1000.0);
        failed |= check(std::abs(filter.getFilteredFirstDerivative()) > 0.0,
                        "the filter is running with a derivative to lose");
        failed |= check(!filter.wasLastSampleSeeded(), "and the samples after it are filtered, not seeded");

        // 6 Hz across 0.05 s is 0.3 of a cutoff period: filtered, not reseeded.
        const double afterShortGap = filter.filter(2.0, 0.099 + 0.05);
        failed |= check(afterShortGap != 2.0, "a gap of 0.3 cutoff periods is filtered as a long step");
        failed |= check(!filter.wasLastSampleSeeded(), "and is not reported as a reseed");

        // 6 Hz across 0.1 s is 0.6 of one: reseeded.
        const double afterLongGap = filter.filter(2.0, 0.149 + 0.1);
        failed |= checkClose(afterLongGap, 2.0, 0.0, "a gap of 0.6 cutoff periods returns the input itself");
        failed |= checkClose(filter.getFilteredFirstDerivative(), 0.0, 0.0, "with no first derivative");
        failed |= checkClose(filter.getFilteredSecondDerivative(), 0.0, 0.0, "and no second derivative");
        failed |= check(filter.wasLastSampleSeeded(), "and the reseed is reported");
        failed |= check(filter.isInitialised() && filter.isLastInputFinite(),
                        "where the other two flags say nothing about it");

        const double next = filter.filter(2.5, 0.25);
        failed |= check(next > 2.0 && next < 2.5, "and the next sample is filtered from the new seed");
        failed |= check(!filter.wasLastSampleSeeded(), "which clears the flag again");

        // With pre-warping off there is no such limit.
        Ssf plain(correctedParameters(6.0, false));
        plain.filter(0.0, 0.0);
        const double acrossGap = plain.filter(2.0, 1.0);
        failed |= check(acrossGap != 2.0 && std::isfinite(acrossGap),
                        "without pre-warping a six-second gap is filtered, not reseeded");

        // The other end of the same tangent: a step so small that 2/h overflows.
        Ssf tiny(correctedParameters(6.0, true));
        tiny.filter(1.0, 0.0);
        const double afterSubnormalStep = tiny.filter(2.0, 1e-310);
        failed |= check(std::isfinite(afterSubnormalStep), "a subnormal step keeps the output finite");
        failed |= checkClose(afterSubnormalStep, 1.0, 0.0, "and moves the state no further than h = 0 does");
        failed |= check(std::isfinite(tiny.getFilteredSecondDerivative()),
                        "and leaves the acceleration finite too");
        return failed ? 1 : 0;
    }

    int runResetStateHonoursItsArguments() {
        bool failed{ false };
        // Before 1.0 this overload ignored all four arguments and reset to rest.
        Ssf filter(correctedParameters(6.0, true));
        filter.resetState(1.5, 0.25, -0.75, 2.5);
        failed |= checkClose(filter.getFilteredValue(), 0.25, 0.0, "resetState takes the value");
        failed |= checkClose(filter.getFilteredFirstDerivative(), -0.75, 0.0, "and the first derivative");
        failed |= checkClose(filter.getFilteredSecondDerivative(), 2.5, 0.0, "and the second derivative");

        // A filter that seeded over the restored state would return 0.25 exactly.
        const double next = filter.filter(0.25, 1.501);
        failed |= check(next != 0.25, "and the next sample is filtered from it, not seeded over it");

        Ssf reference(correctedParameters(6.0, true));
        for (std::size_t i = 0; i < 200; ++i)
            reference.filter(std::sin(0.05 * static_cast<double>(i)), static_cast<double>(i) / 1000.0);

        Ssf restored(correctedParameters(6.0, true));
        restored.resetState(199.0 / 1000.0, reference.getFilteredValue(),
                            reference.getFilteredFirstDerivative(),
                            reference.getFilteredSecondDerivative());
        // The previous RAW sample is not part of the restored state, so the two sequences start
        // 8.4976e-3 apart and are 7.7455e-10 apart 650 samples later.
        double worst{ 0.0 };
        double worstAtTheEnd{ 0.0 };
        for (std::size_t i = 200; i < 900; ++i) {
            const double sample = std::sin(0.05 * static_cast<double>(i));
            const double time = static_cast<double>(i) / 1000.0;
            const double difference = std::abs(restored.filter(sample, time) - reference.filter(sample, time));
            worst = std::max(worst, difference);
            if (i >= 850)
                worstAtTheEnd = std::max(worstAtTheEnd, difference);
        }
        failed |= checkClose(worst, 0.0, 0.01, "a restored state rejoins the sequence it came from");
        failed |= checkClose(worstAtTheEnd, 0.0, 1e-8, "and is back on it 650 samples later");

        // Refused rather than held: a held NaN would be in the state, and never leave it.
        const double notANumber = std::numeric_limits<double>::quiet_NaN();
        const double infinite = std::numeric_limits<double>::infinity();
        const double bad[][4]{ { notANumber, 1.0, 0.0, 0.0 }, { 0.0, notANumber, 0.0, 0.0 },
                               { 0.0, 1.0, infinite, 0.0 }, { 0.0, 1.0, 0.0, notANumber } };
        for (const auto& arguments : bad) {
            Ssf refused(correctedParameters(6.0, true));
            refused.resetState(arguments[0], arguments[1], arguments[2], arguments[3]);
            failed |= checkClose(refused.getFilteredValue(), 0.0, 0.0,
                                 "a state that is not finite goes back to rest, with nothing left in it");
            failed |= checkClose(refused.filter(1.0, 0.001), 1.0, 0.0, "so the next sample seeds it");
            failed |= check(std::isfinite(refused.filter(1.5, 0.002)), "and the one after it filters");
        }
        return failed ? 1 : 0;
    }

    int runFilterTimeStepIsAPeerOfFilter() {
        bool failed{ false };
        // 1/1024 s so that every timestamp is exact in a double and the two can be compared at a
        // tolerance of zero; with 1 ms they agree only to 1e-16.
        const double step = 1.0 / 1024.0;
        const Ssf::Parameters parameters = correctedParameters(6.0, true);

        Ssf byTime(parameters);
        Ssf interleaved(parameters);
        failed |= check(!interleaved.isInitialised(), "a fresh filter is not initialised");

        double worst{ 0.0 };
        for (std::size_t i = 0; i < 400; ++i) {
            const double sample = std::sin(0.07 * static_cast<double>(i));
            // The interleaved filter's clock runs one step ahead, on the same steps.
            const double fromTime = byTime.filter(sample, static_cast<double>(i) * step);
            const double fromStep = (i % 2 == 0) ? interleaved.filterTimeStep(sample, step)
                                                 : interleaved.filter(sample, static_cast<double>(i + 1) * step);
            worst = std::max(worst, std::abs(fromTime - fromStep));
        }
        failed |= checkClose(worst, 0.0, 0.0, "interleaving the two entry points gives the same sequence");
        failed |= check(interleaved.isInitialised(), "and the interleaved filter is initialised");
        failed |= checkClose(interleaved.getLastTime(), 400.0 * step, 0.0,
                             "and its clock has been moved once per sample");

        Ssf fresh(parameters);
        const double seeded = fresh.filterTimeStep(0.75, step);
        failed |= checkClose(seeded, 0.75, 0.0, "the first sample through filterTimeStep is its own output");
        failed |= checkClose(fresh.getFilteredFirstDerivative(), 0.0, 0.0, "with no derivative");
        failed |= checkClose(fresh.getLastRawValue(), 0.75, 0.0, "and it is the raw value the next step uses");
        return failed ? 1 : 0;
    }

    int runOutOfOrderResetPolicy() {
        bool failed{ false };
        Ssf filter(correctedParameters(6.0, true));
        failed |= check(filter.getParameters().outOfOrderTimestamps == Ssf::TimestampPolicy::Reset,
                        "Reset is the default policy");
        for (std::size_t i = 0; i < 100; ++i)
            filter.filter(1.0, static_cast<double>(i) / 1000.0);
        const double backwards = filter.filter(0.25, 0.05);
        failed |= checkClose(backwards, 0.25, 0.0, "a timestamp that goes backwards reseeds from its sample");
        failed |= checkClose(filter.getFilteredFirstDerivative(), 0.0, 0.0, "with no derivative left");
        failed |= checkClose(filter.getLastTime(), 0.05, 0.0, "and the clock follows the new timestamp");
        failed |= check(filter.wasLastSampleSeeded(), "and the restart is reported");

        // A non-finite timestamp reseeds too, but cannot become the clock.
        Ssf withNan(correctedParameters(6.0, true));
        for (std::size_t i = 0; i < 100; ++i)
            withNan.filter(1.0, static_cast<double>(i) / 1000.0);
        withNan.filter(0.5, std::numeric_limits<double>::quiet_NaN());
        failed |= checkClose(withNan.getFilteredValue(), 0.5, 0.0, "a NaN timestamp reseeds from its sample");
        failed |= checkClose(withNan.getLastTime(), 99.0 / 1000.0, 0.0, "and leaves the clock alone");
        failed |= check(std::isfinite(withNan.filter(0.5, 0.1)), "so the next good timestamp still filters");
        return failed ? 1 : 0;
    }

    int runOutOfOrderIgnorePolicy() {
        bool failed{ false };
        Ssf::Parameters parameters = correctedParameters(6.0, true);
        parameters.outOfOrderTimestamps = Ssf::TimestampPolicy::Ignore;
        Ssf filter(parameters);
        for (std::size_t i = 0; i < 100; ++i)
            filter.filter(1.0, static_cast<double>(i) / 1000.0);
        const double before = filter.getFilteredValue();
        const double first = filter.getFilteredFirstDerivative();
        const double second = filter.getFilteredSecondDerivative();

        const double ignored = filter.filter(0.25, 0.05);
        failed |= checkClose(ignored, before, 0.0, "an out-of-order sample returns the current value");
        failed |= check(!filter.wasLastSampleSeeded(), "and is not a reseed, because nothing was taken");
        failed |= checkClose(filter.getFilteredFirstDerivative(), first, 0.0, "and leaves the first derivative");
        failed |= checkClose(filter.getFilteredSecondDerivative(), second, 0.0, "and the second");
        failed |= checkClose(filter.getLastTime(), 99.0 / 1000.0, 0.0, "and the clock");
        failed |= checkClose(filter.filterTimeStep(0.25, -0.001), before, 0.0,
                             "and a negative step through filterTimeStep is ignored the same way");
        return failed ? 1 : 0;
    }

    int runOutOfOrderThrowPolicy() {
        bool failed{ false };
        // The only way this sample loop throws, and it is opt-in.
        Ssf::Parameters parameters = correctedParameters(6.0, true);
        parameters.outOfOrderTimestamps = Ssf::TimestampPolicy::Throw;
        Ssf filter(parameters);
        for (std::size_t i = 0; i < 100; ++i)
            filter.filter(1.0, static_cast<double>(i) / 1000.0);
        const double before = filter.getFilteredValue();

        failed |= checkThrows([&filter] { filter.filter(0.25, 0.05); }, "timeSeconds=0.05",
                             "an out-of-order timestamp is thrown on, naming it");
        failed |= checkThrows([&filter] { filter.filter(0.25, 0.05); }, "previous timeSeconds=0.099",
                             "and naming the timestamp before it");
        failed |= checkThrows([&filter] { filter.filter(0.25, std::numeric_limits<double>::infinity()); },
                             "timeSeconds=inf", "an infinite timestamp too");
        failed |= checkThrows([&filter] { filter.filterTimeStep(0.25, -0.001); }, "dtSeconds=-0.001",
                             "and a negative step, naming the step");
        failed |= checkClose(filter.getFilteredValue(), before, 0.0,
                             "and nothing that threw changed the state");
        return failed ? 1 : 0;
    }

    int runNonFiniteInputIsHeld() {
        bool failed{ false };
        Ssf filter(correctedParameters(6.0, true));
        // A first sample that is not finite does not seed, so the filter is still waiting for one
        // that is rather than holding a NaN for the rest of the recording.
        failed |= check(!std::isnan(filter.filter(std::numeric_limits<double>::quiet_NaN(), 0.0)),
                        "a NaN first sample does not become the output");
        failed |= check(!filter.isInitialised(), "and does not seed the filter");
        failed |= check(!filter.isLastInputFinite(), "and is reported");

        for (std::size_t i = 1; i < 100; ++i)
            filter.filter(std::sin(0.1 * static_cast<double>(i)), static_cast<double>(i) / 1000.0);
        failed |= check(filter.isLastInputFinite(), "a finite sample clears the flag again");
        const double before = filter.getFilteredValue();
        const double first = filter.getFilteredFirstDerivative();
        const double time = filter.getLastTime();

        const double dropouts[]{ std::numeric_limits<double>::quiet_NaN(),
                                 std::numeric_limits<double>::infinity(),
                                 -std::numeric_limits<double>::infinity() };
        for (const double dropout : dropouts) {
            const double held = filter.filter(dropout, 0.1);
            failed |= checkClose(held, before, 0.0, "a non-finite sample returns the last valid output");
            failed |= checkClose(filter.getFilteredFirstDerivative(), first, 0.0,
                                 "and leaves the derivative alone");
            failed |= checkClose(filter.getLastTime(), time, 0.0, "and the clock alone");
            failed |= check(!filter.isLastInputFinite(), "and is reported");
        }
        // The oracle is the same run with the bad samples never offered at all.
        Ssf clean(correctedParameters(6.0, true));
        Ssf interrupted(correctedParameters(6.0, true));
        double worst{ 0.0 };
        for (std::size_t i = 0; i < 200; ++i) {
            const double sample = std::sin(0.1 * static_cast<double>(i));
            const double t = static_cast<double>(i) / 1000.0;
            if (i == 100)
                interrupted.filterTimeStep(std::numeric_limits<double>::quiet_NaN(), 0.001);
            worst = std::max(worst, std::abs(clean.filter(sample, t) - interrupted.filter(sample, t)));
        }
        failed |= checkClose(worst, 0.0, 0.0, "and the samples after it are the ones it would have had");

        // A fixed-step stream with dropouts against the same stream with timestamps. The value of a
        // dropped sample is unknown, but its step still passed: the next finite sample is integrated
        // over the whole gap, as the timestamp makes it, and not over one step, which would make
        // its derivatives too large by the number of samples dropped.
        Ssf byTime(correctedParameters(6.0, true));
        Ssf byStep(correctedParameters(6.0, true));
        double worstValue{ 0.0 }, worstFirst{ 0.0 }, worstSecond{ 0.0 };
        for (std::size_t i = 0; i < 300; ++i) {
            const bool dropped = (i >= 100 && i < 103) || i == 200;
            const double sample = dropped ? std::numeric_limits<double>::quiet_NaN()
                                          : std::sin(0.1 * static_cast<double>(i));
            byTime.filter(sample, static_cast<double>(i) / 1000.0);
            byStep.filterTimeStep(sample, 0.001);
            worstValue = std::max(worstValue, std::abs(byTime.getFilteredValue() - byStep.getFilteredValue()));
            worstFirst = std::max(worstFirst, std::abs(byTime.getFilteredFirstDerivative()
                                                       - byStep.getFilteredFirstDerivative()));
            worstSecond = std::max(worstSecond, std::abs(byTime.getFilteredSecondDerivative()
                                                         - byStep.getFilteredSecondDerivative()));
        }
        failed |= checkClose(worstValue, 0.0, 1e-12, "filterTimeStep counts the time of the samples it held");
        failed |= checkClose(worstFirst, 0.0, 1e-9, "so its first derivative is the timestamped one");
        failed |= checkClose(worstSecond, 0.0, 1e-6, "and its second");
        // 300 steps of 1 ms: the fixed-step clock starts one step in, at its first sample.
        failed |= checkClose(byStep.getLastTime(), 0.3, 1e-12, "and its clock has not fallen behind");
        return failed ? 1 : 0;
    }

    int runProcessMatchesTheSampleLoop() {
        bool failed{ false };
        std::vector<double> input(500);
        std::vector<double> times(500);
        for (std::size_t i = 0; i < input.size(); ++i) {
            input[i] = std::sin(0.05 * static_cast<double>(i)) + 0.1 * std::sin(1.7 * static_cast<double>(i));
            times[i] = static_cast<double>(i) / 1000.0;
        }

        Ssf loop(correctedParameters(6.0, true));
        std::vector<double> expected(input.size());
        for (std::size_t i = 0; i < input.size(); ++i)
            expected[i] = loop.filter(input[i], times[i]);

        Ssf blocks(correctedParameters(6.0, true));
        std::vector<double> got(input.size());
        // Two blocks, so that a process() that reset between them would show up at the seam.
        blocks.process(std::span<const double>(input).first(200), std::span<const double>(times).first(200),
                       std::span<double>(got).first(200));
        blocks.process(std::span<const double>(input).subspan(200), std::span<const double>(times).subspan(200),
                      std::span<double>(got).subspan(200));
        double worst{ 0.0 };
        for (std::size_t i = 0; i < input.size(); ++i)
            worst = std::max(worst, std::abs(got[i] - expected[i]));
        failed |= checkClose(worst, 0.0, 0.0, "process over timestamps matches the sample loop");

        Ssf stepLoop(correctedParameters(6.0, true));
        for (std::size_t i = 0; i < input.size(); ++i)
            expected[i] = stepLoop.filterTimeStep(input[i], 0.001);
        Ssf stepBlock(correctedParameters(6.0, true));
        std::vector<double> inPlace(input);
        stepBlock.process(std::span<const double>(inPlace), std::span<double>(inPlace), 0.001);
        worst = 0.0;
        for (std::size_t i = 0; i < input.size(); ++i)
            worst = std::max(worst, std::abs(inPlace[i] - expected[i]));
        failed |= checkClose(worst, 0.0, 0.0, "and process over a step matches it in place");
        return failed ? 1 : 0;
    }

    int runNonUniformTimestampsAgreeWithUniform() {
        bool failed{ false };
        // Alternating 0.7 ms and 1.3 ms steps land on the same 2 ms grid as a uniform 1 ms stream.
        // Two discretisations of one continuous filter differ to second order in the step.
        const auto worstDifferenceAtScale = [](double scale) {
            const double cutoffHz = 6.0;
            Ssf uniform(correctedParameters(cutoffHz, true));
            Ssf jittered(correctedParameters(cutoffHz, true));
            const double step = 0.001 * scale;
            const double shortStep = 0.0007 * scale;
            const double longStep = 0.0013 * scale;
            const std::size_t pairs = static_cast<std::size_t>(1000.0 / scale);
            double worst{ 0.0 };
            for (std::size_t k = 0; k < pairs; ++k) {
                const double firstTime = 2.0 * static_cast<double>(k) * step;
                const double middleTime = firstTime + shortStep;
                const double secondTime = firstTime + shortStep + longStep;
                const auto signal = [](double t) { return std::sin(2.0 * std::numbers::pi * 1.3 * t); };
                uniform.filter(signal(firstTime), firstTime);
                uniform.filter(signal(firstTime + step), firstTime + step);
                jittered.filter(signal(firstTime), firstTime);
                jittered.filter(signal(middleTime), middleTime);
                const double onGrid = std::abs(uniform.filter(signal(secondTime), secondTime)
                                               - jittered.filter(signal(secondTime), secondTime));
                if (k > 10)
                    worst = std::max(worst, onGrid);
            }
            return worst;
        };
        const double atStep = worstDifferenceAtScale(1.0);
        const double atHalfStep = worstDifferenceAtScale(0.5);
        // Measured 1.007e-5 on a 1.3 Hz sine of amplitude 1 through a 6 Hz filter at 1 kHz.
        failed |= checkClose(atStep, 0.0, 2e-5, "a jittered stream tracks a uniform one at the same mean rate");
        failed |= check(atStep / atHalfStep > 3.0,
                        "and halving the step divides the difference by " + atFullPrecision(atStep / atHalfStep)
                            + ", which is the second order the discretisation promises");
        return failed ? 1 : 0;
    }

    int runCutoffChangeMidStreamIsContinuous() {
        bool failed{ false };
        // The state is a position and a velocity in the signal's units, so it carries across.
        const double sampleRateHz = 1000.0;
        Ssf filter(correctedParameters(20.0, true));
        double previous{ 0.0 };
        double worstStep{ 0.0 };
        double atTheChange{ 0.0 };
        for (std::size_t i = 0; i < 1000; ++i) {
            const double time = static_cast<double>(i) / sampleRateHz;
            const double sample = std::sin(2.0 * std::numbers::pi * 2.0 * time);
            if (i == 500) {
                Ssf::Parameters slower = filter.getParameters();
                slower.cutoffHz = 4.0;
                filter.setParameters(slower);
            }
            const double y = filter.filter(sample, time);
            if (i > 0) {
                const double moved = std::abs(y - previous);
                if (i == 500)
                    atTheChange = moved;
                else if (i > 100)
                    worstStep = std::max(worstStep, moved);
            }
            previous = y;
        }
        failed |= checkClose(filter.getParameters().cutoffHz, 4.0, 0.0, "the new cutoff is stored");
        failed |= check(atTheChange <= worstStep,
                        "and the sample at the change moves no further than the samples around it, "
                            + atFullPrecision(atTheChange) + " against " + atFullPrecision(worstStep));
        failed |= check(std::abs(filter.getFilteredValue()) > 0.1,
                        "and the state was carried across rather than reset");
        return failed ? 1 : 0;
    }

    int runEpochSizedTimestampsWork() {
        bool failed{ false };
        // rclcpp::Time::seconds() is about 1.8e9, where a double holds 2.4e-7 s: a 1 ms step is
        // quantised by 0.02 % in the caller's argument, before the filter sees it.
        const double epoch = 1800000000.0;
        const double step = 0.001;
        const std::size_t sampleCount = 2000;

        double worstStepError{ 0.0 };
        double previous = epoch;
        for (std::size_t i = 1; i < sampleCount; ++i) {
            const double time = epoch + static_cast<double>(i) * step;
            worstStepError = std::max(worstStepError, std::abs((time - previous) - step));
            previous = time;
        }
        failed |= check(worstStepError > 0.0,
                        "an epoch-sized timestamp does lose the step: worst error "
                            + atFullPrecision(worstStepError) + " s");
        failed |= check(worstStepError < 2.5e-7,
                        "and loses no more than the resolution of a double at 1.8e9 s");

        Ssf relative(correctedParameters(6.0, true));
        Ssf absolute(correctedParameters(6.0, true));
        Ssf byStep(correctedParameters(6.0, true));
        double worstAbsolute{ 0.0 };
        double worstByStep{ 0.0 };
        for (std::size_t i = 0; i < sampleCount; ++i) {
            const double sample = std::sin(2.0 * std::numbers::pi * 2.0 * static_cast<double>(i) * step);
            const double reference = relative.filter(sample, static_cast<double>(i) * step);
            worstAbsolute = std::max(worstAbsolute,
                                     std::abs(absolute.filter(sample, epoch + static_cast<double>(i) * step)
                                              - reference));
            worstByStep = std::max(worstByStep, std::abs(byStep.filterTimeStep(sample, step) - reference));
        }
        failed |= check(worstAbsolute > 0.0,
                        "the quantised step moves the output, by " + atFullPrecision(worstAbsolute));
        // Measured 1.45e-6 on a signal of amplitude 1, so 5e-6 leaves margin.
        failed |= checkClose(worstAbsolute, 0.0, 5e-6, "but by less than two parts in a million");
        // Not zero: the difference of two timestamps is not the double they were built from.
        failed |= checkClose(worstByStep, 0.0, 1e-13,
                             "while filterTimeStep, the documented answer, is exact to the last digits");
        return failed ? 1 : 0;
    }

// The deprecated entry points are the subject of the case below, so the diagnostic is off for it.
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
        // every sample.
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

        // pass() is the 1 ms convenience: it resets, and filters in the object's own mode.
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
        { "correctedModeMatchesTheReplica", &runCorrectedModeMatchesTheReplica },
        { "cutoffIsMinusThreeDbAtF0", &runCutoffIsMinusThreeDbAtF0 },
        { "polesAreButterworth", &runPolesAreButterworth },
        { "dcGroupDelayMatchesPublishedValue", &runDcGroupDelayMatchesPublishedValue },
        { "derivativesMatchAnalyticResponse", &runDerivativesMatchAnalyticResponse },
        { "duplicateTimestampIsANoOp", &runDuplicateTimestampIsANoOp },
        { "prewarpMakesCutoffExact", &runPrewarpMakesCutoffExact },
        { "gapLongerThanHalfACutoffPeriodReseeds", &runGapLongerThanHalfACutoffPeriodReseeds },
        { "resetStateHonoursItsArguments", &runResetStateHonoursItsArguments },
        { "filterTimeStepIsAPeerOfFilter", &runFilterTimeStepIsAPeerOfFilter },
        { "outOfOrderResetPolicy", &runOutOfOrderResetPolicy },
        { "outOfOrderIgnorePolicy", &runOutOfOrderIgnorePolicy },
        { "outOfOrderThrowPolicy", &runOutOfOrderThrowPolicy },
        { "nonFiniteInputIsHeld", &runNonFiniteInputIsHeld },
        { "processMatchesTheSampleLoop", &runProcessMatchesTheSampleLoop },
        { "nonUniformTimestampsAgreeWithUniform", &runNonUniformTimestampsAgreeWithUniform },
        { "cutoffChangeMidStreamIsContinuous", &runCutoffChangeMidStreamIsContinuous },
        { "epochSizedTimestampsWork", &runEpochSizedTimestampsWork },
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
