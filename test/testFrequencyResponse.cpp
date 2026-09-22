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

// The frequency-response API.
//
// The oracles are scipy and nothing else. test/support/goldens/Designer.h carries
// scipy.signal.sosfreqz for two hundred committed designs on one 32-point log grid, and
// test/support/goldens/FrequencyResponse.h carries scipy.signal.freqz for a real and a
// complex-coefficient transfer function on the same grid. Where a case cannot be settled by a
// golden it is settled by an identity that holds for any correct response and that no plausible
// defect satisfies: H is periodic in w and conjugate-symmetric for real coefficients; an unwrapped
// phase re-wraps to the principal value it came from; a filter driven by a sinusoid settles on the
// gain and the phase its response claims; -d(arg H)/dw has a closed form that no differencing rule
// satisfies by construction.
//
// Two things here are deliberately NOT compared against this library's other answers.
// getBode's point count is printed rather than asserted, because it belongs to TransferFunction and
// this suite is not the place that pins it. And the expanded-polynomial response in
// cascadeResponseIsTheProductOfSections is compared against scipy, not against the product form, so
// that the case says which of the two is right rather than only that they differ.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "rtb/Filter/Designer.h"
#include "rtb/Filter/FrequencyResponse.h"
#include "rtb/Filter/SosFilter.h"
#include "rtb/Filter/TransferFunction.h"
#include "rtb/Filter/Types.h"
#include "support/Check.h"
#include "support/goldens/Designer.h"
#include "support/goldens/FrequencyResponse.h"
#include "support/goldens/ResponseGrid.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    constexpr double pi = std::numbers::pi;

    // The band the committed grid spans, in hertz, for a design at this rate. freqz is asked for
    // exactly this band with exactly this many points, so its log grid lands on the golden
    // frequencies to within the rounding of building them two different ways.
    [[nodiscard]] double goldenBandLowHz(double sampleRateHz) {
        return goldens::responseGridNormalised[0] * sampleRateHz;
    }

    [[nodiscard]] double goldenBandHighHz(double sampleRateHz) {
        return goldens::responseGridNormalised[goldens::responseGridPointCount - 1] * sampleRateHz;
    }

    // scipy lays an sos row out as b0, b1, b2, a0, a1, a2. This suite reads the layout itself
    // rather than sharing a reader with testDesigner, testBiquad and testSosFilter, for the reason
    // those three give: a shared reader would be one more place for the column order to be wrong
    // in, and the column order is the one thing a golden reader has to get right. That a0 really is
    // the constant 1 the BiquadCoefficients layout assumes is asserted in freqzMatchesScipySos.
    [[nodiscard]] SosParameters<double> sosFromGolden(const goldens::SosDesign& golden) {
        SosParameters<double> design;
        design.sampleRateHz = golden.sampleRateHz;
        design.sections.reserve(golden.sectionCount);
        for (std::size_t k = 0; k < golden.sectionCount; ++k) {
            BiquadCoefficients<double> section;
            section.b0 = golden.sections[6 * k + 0];
            section.b1 = golden.sections[6 * k + 1];
            section.b2 = golden.sections[6 * k + 2];
            section.a1 = golden.sections[6 * k + 4];
            section.a2 = golden.sections[6 * k + 5];
            design.sections.push_back(section);
        }
        return design;
    }

    [[nodiscard]] std::string describe(const goldens::SosDesign& golden) {
        return std::string(" for ") + golden.name;
    }

    // The gain floor written out on the oracle's side of the comparison, so that a golden magnitude
    // below 1e-20 is compared against the same -400 dB the library reports instead of against the
    // -1280 dB that log10 would give.
    [[nodiscard]] double goldenGainDb(double magnitude) {
        return 20.0 * std::log10(std::max(magnitude, 1e-20));
    }

    // Two phases a round-off apart that straddle pi differ by 2*pi as plain numbers, and an
    // unwrapped phase differs from the principal value by a multiple of 2*pi by construction. This
    // reduces the difference to the branch it belongs on, so that both comparisons are the same
    // one.
    [[nodiscard]] double wrappedPhaseDifference(double a, double b) {
        return std::remainder(a - b, 2.0 * pi);
    }

    // -d(arg H)/dw of a cascade in closed form, in seconds. For a polynomial
    // P(w) = sum_k c_k exp(-j k w) the derivative d(arg P)/dw is Im(P'/P), so one section
    // contributes -Im(N'/N) + Im(D'/D) samples and the cascade is their sum. It is an identity and
    // not a second implementation of anything this file tests: nothing here differences a phase, so
    // no differencing rule can be right against it by construction.
    [[nodiscard]] double analyticGroupDelaySeconds(const SosParameters<double>& sos, double frequencyHz) {
        const double w = 2.0 * pi * frequencyHz / sos.sampleRateHz;
        const std::complex<double> zInverse(std::cos(w), -std::sin(w));
        double samples{ 0.0 };
        for (const BiquadCoefficients<double>& section : sos.sections) {
            const double numerator[3]{ section.b0, section.b1, section.b2 };
            const double denominator[3]{ 1.0, section.a1, section.a2 };
            std::complex<double> n(0.0, 0.0), nPrime(0.0, 0.0), d(0.0, 0.0), dPrime(0.0, 0.0);
            std::complex<double> power(1.0, 0.0);
            for (std::size_t k = 0; k < 3; ++k) {
                const std::complex<double> perDelay(0.0, -static_cast<double>(k));
                n += numerator[k] * power;
                d += denominator[k] * power;
                nPrime += numerator[k] * perDelay * power;
                dPrime += denominator[k] * perDelay * power;
                power *= zInverse;
            }
            samples += -(nPrime / n).imag() + (dPrime / d).imag();
        }
        return samples / sos.sampleRateHz;
    }

    [[nodiscard]] const goldens::SosDesign& findGolden(const char* name) {
        for (const goldens::SosDesign& golden : goldens::sosDesigns) {
            if (std::strcmp(golden.name, name) == 0)
                return golden;
        }
        // Not a check(): every case that calls this needs the row to exist before it can assert
        // anything at all, and a missing row is a mistake in this file rather than a failure of the
        // library.
        throw std::runtime_error(std::string("no golden design named ") + name);
    }

    [[nodiscard]] TransferFunction<double> goldenRealTransferFunction() {
        const std::vector<double> numerator(goldens::realNumerator,
                                            goldens::realNumerator + goldens::realNumeratorSize);
        const std::vector<double> denominator(goldens::realDenominator,
                                              goldens::realDenominator + goldens::realDenominatorSize);
        return TransferFunction<double>(numerator, denominator, 1000.0);
    }

    // The complex goldens are written as interleaved real, imaginary pairs.
    [[nodiscard]] std::vector<std::complex<double>> complexGolden(const double* values, std::size_t count) {
        std::vector<std::complex<double>> coefficients;
        coefficients.reserve(count);
        for (std::size_t i = 0; i < count; ++i)
            coefficients.emplace_back(values[2 * i], values[2 * i + 1]);
        return coefficients;
    }

    [[nodiscard]] TransferFunction<double> goldenComplexTransferFunction() {
        return TransferFunction<double>(complexGolden(goldens::complexNumerator,
                                                      goldens::complexNumeratorSize),
                                        complexGolden(goldens::complexDenominator,
                                                      goldens::complexDenominatorSize),
                                        1000.0);
    }

    // ---------------------------------------------------------------------------------------- //

    int runFreqzMatchesScipySos() {
        bool failed{ false };
        // TOLERANCES. 1e-6 dB on the gain and 1e-8 rad on the phase, against 4.2e-9 dB and 1.5e-11
        // rad measured over the two hundred designs and their 6400 grid points -- the run prints
        // the worst of each at the end of the case, so a platform that did worse would say so.
        // Both are far wider than the measurement and far narrower than any defect this can have:
        // a mis-paired pole, a dropped section or a sign error in the exponent moves a gain by
        // whole decibels and a phase by whole radians. The phase is compared only where the golden
        // magnitude is above 1e-6, because the argument of a number of magnitude 1e-40 is the
        // argument of round-off.
        //
        // The gain is compared in DECIBELS and not as a magnitude, because that is what freqz
        // returns, and because the golden magnitudes span sixty-four orders of magnitude: an
        // absolute comparison of magnitudes asserts nothing at all about the stopband, and a
        // relative one asserts the last digits of numbers no arithmetic reproduces. In dB the
        // whole band is compared at the same strength.
        constexpr double gainToleranceDb = 1e-6;
        constexpr double phaseTolerance = 1e-8;
        // The grid freqz rebuilds from the two band edges against the committed frequencies, which
        // the generator built as logspace(-4, log10(0.4999), 32) * sampleRateHz. Two different
        // roundings of the same points: measured 1.4e-15 relative.
        constexpr double gridTolerance = 1e-12;

        double worstGrid{ 0.0 };
        double worstGainDb{ 0.0 };
        double worstPhase{ 0.0 };
        bool everyA0IsOne{ true };
        std::size_t compared{ 0 };
        // The phase exemption, counted rather than trusted. It is right in itself -- the argument
        // of a magnitude of 1e-40 is the argument of round-off -- but it takes 1354 of the 6400
        // points with it, and the design it takes most of is "highPass order 9, 449 Hz at 1000 Hz",
        // which is left comparing TWO. A design whose 32 points were all exempted would leave
        // `phase` at 0.0 and print "worst 0 (PASS)", which in a log is indistinguishable from a
        // comparison that happened.
        std::size_t phasePoints{ 0 };
        std::size_t fewestPhasePoints{ goldens::responseGridPointCount };
        const char* fewestPhasePointsIn{ "" };
        for (const goldens::SosDesign& golden : goldens::sosDesigns) {
            ++compared;
            const std::string label = describe(golden);
            for (std::size_t k = 0; k < golden.sectionCount; ++k) {
                if (golden.sections[6 * k + 3] != 1.0)
                    everyA0IsOne = false;
            }
            const SosParameters<double> design(sosFromGolden(golden));
            const FrequencyResponse response(freqz(design, goldens::responseGridPointCount,
                                                   Spacing::Logarithmic,
                                                   goldenBandLowHz(golden.sampleRateHz),
                                                   goldenBandHighHz(golden.sampleRateHz)));

            double gain{ 0.0 };
            double phase{ 0.0 };
            std::size_t phasePointsHere{ 0 };
            for (std::size_t i = 0; i < goldens::responseGridPointCount; ++i) {
                const double wantHz = goldens::responseGridNormalised[i] * golden.sampleRateHz;
                worstGrid = std::max(worstGrid, std::abs(response.frequencyHz[i] - wantHz) / wantHz);
                gain = std::max(gain, std::abs(response.gainDb[i] - goldenGainDb(golden.magnitude[i])));
                if (golden.magnitude[i] > 1e-6) {
                    ++phasePointsHere;
                    phase = std::max(phase, std::abs(wrappedPhaseDifference(response.phaseRad[i],
                                                                           golden.phaseRad[i])));
                }
            }
            phasePoints += phasePointsHere;
            if (phasePointsHere < fewestPhasePoints) {
                fewestPhasePoints = phasePointsHere;
                fewestPhasePointsIn = golden.name;
            }
            worstGainDb = std::max(worstGainDb, gain);
            worstPhase = std::max(worstPhase, phase);
            failed |= check(gain <= gainToleranceDb,
                            "the gain matches sosfreqz to " + atFullPrecision(gainToleranceDb)
                                + " dB, worst " + atFullPrecision(gain) + label);
            failed |= check(phase <= phaseTolerance,
                            "and the unwrapped phase re-wraps onto it, worst " + atFullPrecision(phase)
                                + label);
        }
        failed |= check(compared == goldens::sosDesignCount,
                        "all " + std::to_string(goldens::sosDesignCount) + " golden designs were compared");
        failed |= check(everyA0IsOne, "every golden section has a0 == 1, which is what this file's "
                                      "reader assumes when it drops that column");
        failed |= check(worstGrid <= gridTolerance,
                        "freqz's log grid lands on the golden frequencies to "
                            + atFullPrecision(gridTolerance) + " relative, worst "
                            + atFullPrecision(worstGrid));
        failed |= check(fewestPhasePoints >= 2,
                        "every design compared at least two phase points, fewest "
                            + std::to_string(fewestPhasePoints) + " for " + fewestPhasePointsIn);
        failed |= check(phasePoints >= 5000,
                        "and 5000 of the 6400 points across the sweep carry a phase that was "
                        "compared, got " + std::to_string(phasePoints));
        std::cout << "\tworst over " << compared << " designs: " << atFullPrecision(worstGainDb)
                  << " dB, " << atFullPrecision(worstPhase) << " rad, grid "
                  << atFullPrecision(worstGrid) << " relative" << std::endl;
        return failed ? 1 : 0;
    }

    int runFreqzMatchesScipyTransferFunction() {
        bool failed{ false };
        // TOLERANCES, and why the two rows do not share them.
        //
        // The complex-coefficient function is a first-order one, and this library's Horner
        // evaluation reproduces scipy's to 3.1e-15 dB and 1.1e-16 rad. It is also the row that
        // separates the two sign conventions -- H(e^{-jw}) is not the conjugate of H(e^{+jw}) when
        // the coefficients are complex -- so a response evaluated at the wrong exponent fails it by
        // 0.38 rad at the counter-example point.
        //
        // The real row is the SAME 4th-order 6 Hz design at 1000 Hz as the cascades above, but as
        // ONE EXPANDED POLYNOMIAL, and it is two orders of magnitude worse: 3.1e-9 dB, 2.9e-10 rad
        // and 3.6e-10 in magnitude. Nobody's arithmetic is wrong. The expanded denominator is
        // 1 - 3.9015 z^-1 + 5.7093 z^-2 - 3.7140 z^-3 + 0.90618 z^-4, whose five terms sum to
        // 1.92e-6 at DC: a last-bit difference between this Horner loop and numpy's is amplified by
        // 5.7/1.92e-6, about 3e6, which puts a 2.2e-16 rounding at 6e-10. That is the conditioning
        // cascadeResponseIsTheProductOfSections measures as 14.8 dB at order 6, seen here at order
        // 4 where it is still only a rounding. The tolerances are set from the measurement rather
        // than shared with the cascade's, because pretending an expanded polynomial is as well
        // conditioned as a cascade is the mistake this whole file exists to avoid.
        //
        // The PHASE is compared only where the golden magnitude is above 1e-6, as it is for the
        // cascades. The top grid point is 499.9 Hz, where this design's fourth-order zero at
        // Nyquist leaves |H| = 1.2e-21 -- an exact cancellation down to round-off -- and the
        // argument of that is the argument of round-off: measured 1.4e-6 rad away from scipy's,
        // which is two round-off values disagreeing and not a response disagreeing. The GAIN there
        // is compared, and agrees, because both sides floor at -400 dB.
        constexpr double sampleRateHz = 1000.0;
        constexpr double phaseIsMeaningfulAbove = 1e-6;

        struct Row {
            const char* name;
            TransferFunction<double> tf;
            const double* magnitude;
            const double* phaseRad;
            double gainToleranceDb;
            double phaseTolerance;
            double magnitudeTolerance;
        };
        const Row rows[]{
            { "the real 4th-order Butterworth, expanded", goldenRealTransferFunction(),
              goldens::realMagnitude, goldens::realPhaseRad, 1e-6, 1e-8, 1e-8 },
            { "b = {1, 0.5j}, a = {1, -0.3 + 0.2j}", goldenComplexTransferFunction(),
              goldens::complexMagnitude, goldens::complexPhaseRad, 1e-12, 1e-14, 1e-14 },
        };

        for (const Row& row : rows) {
            const std::string label = std::string(" for ") + row.name;
            const double gainToleranceDb = row.gainToleranceDb;
            const double phaseTolerance = row.phaseTolerance;
            const FrequencyResponse response(freqz(row.tf, goldens::responseGridPointCount,
                                                   Spacing::Logarithmic, goldenBandLowHz(sampleRateHz),
                                                   goldenBandHighHz(sampleRateHz)));
            double gain{ 0.0 };
            double phase{ 0.0 };
            double pointwise{ 0.0 };
            std::size_t phasePoints{ 0 };
            for (std::size_t i = 0; i < goldens::responseGridPointCount; ++i) {
                gain = std::max(gain, std::abs(response.gainDb[i] - goldenGainDb(row.magnitude[i])));
                if (row.magnitude[i] > phaseIsMeaningfulAbove) {
                    ++phasePoints;
                    phase = std::max(phase, std::abs(wrappedPhaseDifference(response.phaseRad[i],
                                                                           row.phaseRad[i])));
                }
                // responseAtHz on its own, at the committed frequency rather than at freqz's
                // rebuilt one, so that the point evaluation is pinned as well as the grid walk.
                const double frequencyHz = goldens::responseGridNormalised[i] * sampleRateHz;
                const std::complex<double> got(responseAtHz(row.tf, frequencyHz));
                pointwise = std::max(pointwise, std::abs(std::abs(got) - row.magnitude[i]));
            }
            failed |= check(phasePoints >= goldens::responseGridPointCount - 4,
                            "at least 28 of the 32 points carry a meaningful phase, got "
                                + std::to_string(phasePoints) + label);
            failed |= check(gain <= gainToleranceDb,
                            "the gain matches scipy.signal.freqz to " + atFullPrecision(gainToleranceDb)
                                + " dB, worst " + atFullPrecision(gain) + label);
            failed |= check(phase <= phaseTolerance,
                            "and the unwrapped phase re-wraps onto it, worst " + atFullPrecision(phase)
                                + label);
            failed |= check(pointwise <= row.magnitudeTolerance,
                            "and responseAtHz agrees in magnitude at the committed frequencies, worst "
                                + atFullPrecision(pointwise) + label);
        }

        // The single counter-example point, where the pre-1.0 convention gave 1.5234260 and
        // -0.2536187 instead. 20 Hz at 1000 Hz is exactly counterExampleRadiansPerSample.
        const std::complex<double> complexAt20(responseAtHz(goldenComplexTransferFunction(), 20.0));
        failed |= checkClose(std::abs(complexAt20), goldens::complexMagnitudeAtCounterExample, 1e-14,
                             "the complex response at 20 Hz matches scipy in magnitude");
        failed |= checkClose(std::arg(complexAt20), goldens::complexPhaseRadAtCounterExample, 1e-14,
                             "and in phase, which is the sign convention the whole counter-example is for");
        // The real one at the same point, an order of magnitude looser for the conditioning reason
        // above: measured 9.2e-13 relative in magnitude and 1.6e-12 rad in phase.
        const std::complex<double> realAt20(responseAtHz(goldenRealTransferFunction(), 20.0));
        failed |= checkCloseRel(std::abs(realAt20), goldens::realMagnitudeAtCounterExample, 1e-11,
                                "the real response at 20 Hz matches scipy in magnitude");
        failed |= checkClose(std::arg(realAt20), goldens::realPhaseRadAtCounterExample, 1e-10,
                             "and in phase");
        return failed ? 1 : 0;
    }

    int runLogSpacedGridCoversThePassband() {
        bool failed{ false };
        // The flagship: 6 Hz at 1000 Hz, the design every downstream consumer of this library runs.
        constexpr double cutoffHz = 6.0;
        constexpr double sampleRateHz = 1000.0;
        const SosParameters<double> design(butter<double>(4, cutoffHz, sampleRateHz));
        const FrequencyResponse response(freqz(design));

        failed |= check(response.frequencyHz.size() == 512, "the default grid is 512 points");
        failed |= check(response.gainDb.size() == response.frequencyHz.size()
                            && response.phaseRad.size() == response.frequencyHz.size(),
                        "and the three columns are the same length");
        failed |= checkClose(response.frequencyHz.front(), sampleRateHz / 1e4, 0.0,
                             "the default band starts exactly at sampleRateHz/1e4");
        failed |= checkClose(response.frequencyHz.back(), 0.5 * sampleRateHz, 0.0,
                             "and ends exactly at Nyquist");

        bool increasing{ true };
        for (std::size_t i = 1; i < response.frequencyHz.size(); ++i) {
            if (!(response.frequencyHz[i] > response.frequencyHz[i - 1]))
                increasing = false;
        }
        failed |= check(increasing, "the grid is strictly increasing");

        std::size_t belowCutoff{ 0 };
        for (double frequencyHz : response.frequencyHz) {
            if (frequencyHz < cutoffHz)
                ++belowCutoff;
        }
        // Fifty is the number the design asked for and is not the measurement: the log grid puts
        // 246 points under 6 Hz, because log10(6/0.1)/log10(500/0.1) is 0.48 of the band. The
        // assertion is at fifty so that it states the requirement rather than the implementation,
        // and it still fails for any linear grid of this size.
        failed |= check(belowCutoff >= 50,
                        "at least 50 of the 512 points are below the 6 Hz cutoff, got "
                            + std::to_string(belowCutoff));

        // The alternative the library already had, measured and printed rather than asserted:
        // getBode belongs to TransferFunction and this suite is not where its grid is pinned.
        std::vector<double> bodeHz, bodeGain, bodePhase;
        SosFilter<double>(design).toTransferFunction().getBode(bodeHz, bodeGain, bodePhase);
        const std::size_t bodeBelowCutoff =
            static_cast<std::size_t>(std::count_if(bodeHz.begin(), bodeHz.end(),
                                                   [](double hz) { return hz < cutoffHz; }));
        std::cout << "\tgetBode's one-point-per-hertz grid is " << bodeHz.size() << " points, "
                  << bodeBelowCutoff << " of them below the cutoff" << std::endl;
        return failed ? 1 : 0;
    }

    int runLinearSpacingIsUniform() {
        bool failed{ false };
        const SosParameters<double> design(butter<double>(4, 6.0, 1000.0));
        constexpr std::size_t points = 129;
        constexpr double minHz = 1.0;
        constexpr double maxHz = 500.0;
        const FrequencyResponse linear(freqz(design, points, Spacing::Linear, minHz, maxHz));

        failed |= checkClose(linear.frequencyHz.front(), minHz, 0.0, "a linear grid starts exactly at minHz");
        failed |= checkClose(linear.frequencyHz.back(), maxHz, 0.0, "and ends exactly at maxHz");

        const double step = (maxHz - minHz) / static_cast<double>(points - 1);
        double worstStep{ 0.0 };
        for (std::size_t i = 1; i < points; ++i) {
            worstStep = std::max(worstStep,
                                 std::abs((linear.frequencyHz[i] - linear.frequencyHz[i - 1]) - step));
        }
        // The step is 3.8984375 Hz and is exactly representable, but the points are built as
        // minHz + (maxHz - minHz)*i/(n-1) and the ends are then placed exactly, so consecutive
        // differences move by the round-off of that expression. 1e-12 Hz is 2.6e-13 of the step.
        failed |= check(worstStep <= 1e-12,
                        "every difference is the same step to 1e-12 Hz, worst deviation "
                            + atFullPrecision(worstStep) + " from a step of " + atFullPrecision(step));

        // And the log grid is uniform in RATIO instead, which is the thing that makes it a
        // different grid rather than the same one with different numbers.
        const FrequencyResponse logarithmic(freqz(design, points, Spacing::Logarithmic, minHz, maxHz));
        const double ratio = std::pow(maxHz / minHz, 1.0 / static_cast<double>(points - 1));
        double worstRatio{ 0.0 };
        double worstLogStep{ 0.0 };
        for (std::size_t i = 1; i < points; ++i) {
            const double thisRatio = logarithmic.frequencyHz[i] / logarithmic.frequencyHz[i - 1];
            worstRatio = std::max(worstRatio, std::abs(thisRatio - ratio));
            worstLogStep = std::max(worstLogStep, std::abs((logarithmic.frequencyHz[i]
                                                            - logarithmic.frequencyHz[i - 1]) - step));
        }
        failed |= check(worstRatio <= 1e-14,
                        "the log grid has a constant ratio instead, worst deviation "
                            + atFullPrecision(worstRatio) + " from " + atFullPrecision(ratio));
        failed |= check(worstLogStep > 1.0,
                        "and its steps are emphatically not uniform, worst deviation "
                            + atFullPrecision(worstLogStep) + " Hz from the linear step");
        return failed ? 1 : 0;
    }

    int runGainFloor() {
        bool failed{ false };
        // A real design whose stopband goes under the floor, not a contrived one: the golden
        // 10th-order 0.5 Hz low-pass at 1000 Hz reaches 8.6e-64 at the top of the committed grid,
        // and nine of its 32 points are below 1e-20.
        const goldens::SosDesign& golden = findGolden("lowPass order 10, 0.5 Hz at 1000 Hz");
        const SosParameters<double> design(sosFromGolden(golden));
        const FrequencyResponse response(freqz(design, goldens::responseGridPointCount,
                                               Spacing::Logarithmic, goldenBandLowHz(golden.sampleRateHz),
                                               goldenBandHighHz(golden.sampleRateHz)));
        std::size_t floored{ 0 };
        std::size_t unfloored{ 0 };
        bool everyGainIsFinite{ true };
        bool flooredExactly{ true };
        bool unflooredIsAboveTheFloor{ true };
        for (std::size_t i = 0; i < goldens::responseGridPointCount; ++i) {
            if (!std::isfinite(response.gainDb[i]))
                everyGainIsFinite = false;
            if (golden.magnitude[i] < 1e-20) {
                ++floored;
                if (response.gainDb[i] != gainDbFloor)
                    flooredExactly = false;
            } else {
                ++unfloored;
                if (!(response.gainDb[i] > gainDbFloor))
                    unflooredIsAboveTheFloor = false;
            }
        }
        failed |= check(floored == 9, "nine of the 32 golden magnitudes are under 1e-20, got "
                                          + std::to_string(floored));
        failed |= check(unfloored > 0, "and the rest are not, so the case can tell the two apart");
        failed |= check(flooredExactly, "every gain under the floor is exactly -400 dB");
        failed |= check(unflooredIsAboveTheFloor, "and no gain above it was clamped");
        failed |= check(everyGainIsFinite, "no gain is an infinity");

        // The exact zero the floor exists for: a section with an all-zero numerator is H == 0
        // everywhere, so |H| is exactly 0 and log10 of it is -inf.
        SosParameters<double> silence;
        silence.sampleRateHz = 1000.0;
        silence.sections.push_back(BiquadCoefficients<double>{ 0.0, 0.0, 0.0, 0.0, 0.0 });
        const FrequencyResponse silent(freqz(silence, 16, Spacing::Logarithmic, 1.0, 500.0));
        failed |= check(std::abs(responseAtHz(silence, 100.0)) == 0.0,
                        "an all-zero numerator really is exactly zero, not merely small");
        bool silentIsFloored{ true };
        for (double gainDb : silent.gainDb) {
            if (gainDb != gainDbFloor || !std::isfinite(gainDb))
                silentIsFloored = false;
        }
        failed |= check(silentIsFloored, "and its gain is -400 dB at every point rather than -inf");
        bool silentHasNoPhase{ true };
        for (double phaseRad : silent.phaseRad) {
            if (!std::isnan(phaseRad))
                silentHasNoPhase = false;
        }
        failed |= check(silentHasNoPhase,
                        "and no phase at any of them, because std::arg answers 0 for an exact zero "
                        "and 0 is not the phase of a response that has none");
        failed |= checkClose(gainDbFloor, 20.0 * std::log10(1e-20), 0.0,
                             "gainDbFloor is 20*log10(1e-20) exactly, so the constant and the "
                             "arithmetic cannot disagree");
        return failed ? 1 : 0;
    }

    int runCascadeResponseIsTheProductOfSections() {
        bool failed{ false };
        // The golden 6th-order 0.5 Hz low-pass at 1000 Hz, which is the worst-conditioned
        // configuration in the table: fc/fs = 0.0005, so the expanded numerator's coefficients span
        // twenty orders of magnitude and the denominator's differences cancel almost every digit a
        // double has.
        const goldens::SosDesign& golden = findGolden("lowPass order 6, 0.5 Hz at 1000 Hz");
        const SosParameters<double> design(sosFromGolden(golden));
        const double lowHz = goldenBandLowHz(golden.sampleRateHz);
        const double highHz = goldenBandHighHz(golden.sampleRateHz);

        const FrequencyResponse product(freqz(design, goldens::responseGridPointCount,
                                              Spacing::Logarithmic, lowHz, highHz));
        // toTransferFunction is the expansion, and SosFilter.h already warns that the result must
        // never be filtered with. This is what it costs to EVALUATE as well.
        const TransferFunction<double> expanded(SosFilter<double>(design).toTransferFunction());
        const FrequencyResponse polynomial(freqz(expanded, goldens::responseGridPointCount,
                                                 Spacing::Logarithmic, lowHz, highHz));

        double worstProduct{ 0.0 };
        double worstPolynomial{ 0.0 };
        double worstPolynomialAtHz{ 0.0 };
        for (std::size_t i = 0; i < goldens::responseGridPointCount; ++i) {
            const double want = goldenGainDb(golden.magnitude[i]);
            worstProduct = std::max(worstProduct, std::abs(product.gainDb[i] - want));
            const double gap = std::abs(polynomial.gainDb[i] - want);
            if (gap > worstPolynomial) {
                worstPolynomial = gap;
                worstPolynomialAtHz = product.frequencyHz[i];
            }
        }
        failed |= check(worstProduct <= 1e-6,
                        "the product of the sections matches sosfreqz to 1e-6 dB, worst "
                            + atFullPrecision(worstProduct));
        // Not a pin: the exact size of the loss depends on the order the expansion multiplies in
        // and on the compiler's contraction of those products. What is asserted is that it is
        // whole decibels and not round-off, which is the claim the header makes. Measured on MSVC
        // 14.44 and GCC 11.4, printed below.
        failed |= check(worstPolynomial > 1.0,
                        "and the same design expanded into one polynomial is out by more than 1 dB, "
                        "worst " + atFullPrecision(worstPolynomial) + " dB at "
                            + atFullPrecision(worstPolynomialAtHz) + " Hz");
        failed |= check(expanded.getNumeratorSize() == 7 && expanded.getDenominatorSize() == 7,
                        "the expansion really is one 6th-order polynomial over another, not a cascade");
        std::cout << "\tproduct worst " << atFullPrecision(worstProduct) << " dB, expanded worst "
                  << atFullPrecision(worstPolynomial) << " dB" << std::endl;
        return failed ? 1 : 0;
    }

    int runGroupDelayAtDcMatchesFormula() {
        bool failed{ false };
        // Designer.h's closed form for the analog prototype, which is exact for the prototype and
        // therefore approximate for the bilinear design: it documents 1.2e-4 relative at
        // fc/fs = 0.006, which is this configuration, and the run below measures 1.185e-4. 1e-3 is
        // that band with room, and still four hundred times narrower than the gap between
        // consecutive orders -- 0.026526 s at order 1 against 0.037513 s at order 2 -- so a design
        // whose delay belonged to the wrong order could not pass it.
        constexpr double cutoffHz = 6.0;
        constexpr double sampleRateHz = 1000.0;
        constexpr double tolerance = 1e-3;
        // A linear grid because a group delay is a derivative with respect to frequency and a
        // central difference wants an even spacing. The band stops at 0.101 Hz, a sixtieth of the
        // cutoff, because the closed form is a statement about DC and the delay of a real design
        // has already begun to droop above it: at 0.2 Hz the order-1 delay is 0.11 per cent below
        // its DC value, which is larger than the 0.012 per cent the bilinear warping costs and
        // would be asserting the droop rather than the formula.
        constexpr std::size_t points = 201;
        double worst{ 0.0 };
        for (std::size_t order = 1; order <= 10; ++order) {
            const std::string label = " at order " + std::to_string(order);
            const SosParameters<double> design(butter<double>(order, cutoffHz, sampleRateHz));
            const FrequencyResponse response(freqz(design, points, Spacing::Linear, 0.001, 0.101));
            const double want = butterworthDcGroupDelay(order, cutoffHz);
            const double got = groupDelaySeconds(response, 1);
            worst = std::max(worst, std::abs(got - want) / want);
            failed |= checkCloseRel(got, want, tolerance,
                                    "the central difference at 0.0015 Hz is the DC group delay" + label);
            // Index 0 has no left neighbour and falls back to a forward difference. On this grid
            // the two agree to 1e-8 relative, so the fallback is covered without a second oracle.
            failed |= checkCloseRel(groupDelaySeconds(response, 0), got, 1e-6,
                                    "the forward difference at the first point agrees with it" + label);
            failed |= checkCloseRel(groupDelaySeconds(response, points - 1), want, tolerance,
                                    "and the backward difference at the last point is still the DC value"
                                        + label);
        }
        std::cout << "\tworst relative disagreement with the closed form: " << atFullPrecision(worst)
                  << std::endl;
        return failed ? 1 : 0;
    }

    int runGroupDelayIsACentralDifference() {
        bool failed{ false };
        // What separates the central difference the header promises from a one-sided one is the
        // order of its truncation error, and that is invisible on a grid fine enough: on the
        // 201-point 0.0005 Hz grid groupDelayAtDcMatchesFormula uses, the two agree to 9e-9
        // relative and no tolerance worth asserting could tell them apart. On the grid a caller
        // actually gets -- the default 512-point log grid, whose step is 1.7 per cent of the
        // frequency -- they are a factor of 45 apart against the analytic delay: measured, the
        // central rule is out by 4.78e-4 relative at worst and a forward rule by 2.17e-2 at
        // 8.42 Hz. 1e-3 lies between them and is twice the measurement.
        const SosParameters<double> design(butter<double>(4, 6.0, 1000.0));
        const FrequencyResponse response(freqz(design));
        const std::size_t points = response.frequencyHz.size();
        constexpr double tolerance = 1e-3;

        double worst{ 0.0 };
        double worstAtHz{ 0.0 };
        std::size_t compared{ 0 };
        for (std::size_t i = 1; i + 1 < points; ++i) {
            const double got = groupDelaySeconds(response, i);
            // The top of the default band has no phase to difference, which is
            // phaseIsUnavailableBelowTheGainFloor's subject and not this one's.
            if (std::isnan(got))
                continue;
            ++compared;
            const double want = analyticGroupDelaySeconds(design, response.frequencyHz[i]);
            const double error = std::abs(got - want) / want;
            if (error > worst) {
                worst = error;
                worstAtHz = response.frequencyHz[i];
            }
        }
        failed |= check(compared >= 500,
                        "the delay was compared at " + std::to_string(compared)
                            + " of the 510 interior points, so the tolerance below is about the grid "
                              "and not about a handful of points");
        failed |= check(worst <= tolerance,
                        "every one of them is within " + atFullPrecision(tolerance)
                            + " relative of the analytic -d(arg H)/dw, worst " + atFullPrecision(worst)
                            + " at " + atFullPrecision(worstAtHz) + " Hz");

        // And the stencil itself, with no oracle and no tolerance: the value at an interior index,
        // multiplied back by the span it claims to have differenced, is the difference of the two
        // NEIGHBOURING phases. A forward or a backward rule differences a different pair, and on a
        // log grid, whose steps are all different, it cannot land on the same number by accident.
        bool everyOneIsTheTwoNeighbours{ true };
        for (std::size_t i = 1; i + 1 < points; ++i) {
            const double spanHz = response.frequencyHz[i + 1] - response.frequencyHz[i - 1];
            const double want = -(response.phaseRad[i + 1] - response.phaseRad[i - 1])
                                / (2.0 * pi * spanHz);
            if (std::isnan(want))
                continue;
            if (groupDelaySeconds(response, i) != want)
                everyOneIsTheTwoNeighbours = false;
        }
        failed |= check(everyOneIsTheTwoNeighbours,
                        "and every interior delay is exactly -(phase[i+1] - phase[i-1]) over "
                        "2*pi*(f[i+1] - f[i-1]), which no one-sided rule is");
        return failed ? 1 : 0;
    }

    int runPhaseIsUnwrapped() {
        bool failed{ false };
        // A 4th-order low-pass runs from 0 rad at DC to -2*pi at Nyquist, so its phase crosses -pi
        // once and folds back through +pi in the principal value. The grid stops at 499 Hz rather
        // than at Nyquist: at exactly Nyquist this design has a fourth-order zero, |H| is the
        // round-off of an exact cancellation and its argument is the argument of round-off.
        const SosParameters<double> design(butter<double>(4, 6.0, 1000.0));
        constexpr std::size_t points = 2000;
        const FrequencyResponse response(freqz(design, points, Spacing::Linear, 0.1, 499.0));

        double worstStep{ 0.0 };
        double worstRewrap{ 0.0 };
        std::size_t principalJumps{ 0 };
        double lowest{ 0.0 };
        for (std::size_t i = 0; i < points; ++i) {
            const double principal = std::arg(responseAtHz(design, response.frequencyHz[i]));
            worstRewrap = std::max(worstRewrap,
                                   std::abs(wrappedPhaseDifference(response.phaseRad[i], principal)));
            lowest = std::min(lowest, response.phaseRad[i]);
            if (i == 0)
                continue;
            worstStep = std::max(worstStep, std::abs(response.phaseRad[i] - response.phaseRad[i - 1]));
            const double previousPrincipal =
                std::arg(responseAtHz(design, response.frequencyHz[i - 1]));
            if (std::abs(principal - previousPrincipal) > pi)
                ++principalJumps;
        }
        failed |= check(principalJumps >= 1,
                        "the principal value really does fold on this grid, "
                            + std::to_string(principalJumps) + " jumps larger than pi");
        failed |= check(worstStep < pi,
                        "the unwrapped phase never steps by pi or more, worst step "
                            + atFullPrecision(worstStep));
        failed |= check(worstRewrap <= 1e-12,
                        "and re-wrapping it reproduces std::arg exactly, so only multiples of 2*pi "
                        "were added, worst " + atFullPrecision(worstRewrap));
        failed |= check(lowest < -pi,
                        "the phase goes past -pi, which is what there was to unwrap, lowest "
                            + atFullPrecision(lowest));
        // A minimum-phase low-pass never advances in phase, and an unwrap that picked a wrong
        // branch anywhere would show up here as a jump back up.
        bool monotone{ true };
        for (std::size_t i = 1; i < points; ++i) {
            if (response.phaseRad[i] > response.phaseRad[i - 1] + 1e-12)
                monotone = false;
        }
        failed |= check(monotone, "and it decreases all the way across the band");
        return failed ? 1 : 0;
    }

    int runPhaseIsUnavailableBelowTheGainFloor() {
        bool failed{ false };
        // The top of the DEFAULT band is exactly Nyquist, which is exactly where a low-pass puts
        // its transmission zero: |H| is exactly zero there and std::arg answers 0 for it. Placed
        // on the branch nearest its neighbour, that 0 became the two top group delays -- measured
        // on this grid before the floor rule, -0.030218 s at order 5 where the analytic delay is
        // +3.0523e-5 s, and negative for 48 of the 200 committed designs.
        constexpr double sampleRateHz = 1000.0;
        for (std::size_t order : { std::size_t(3), std::size_t(4), std::size_t(5) }) {
            const std::string label = " at order " + std::to_string(order);
            const SosParameters<double> design(butter<double>(order, 6.0, sampleRateHz));
            const FrequencyResponse response(freqz(design));
            const std::size_t points = response.frequencyHz.size();
            const double atNyquist = std::abs(responseAtHz(design, response.frequencyHz.back()));
            failed |= checkClose(response.frequencyHz.back(), 0.5 * sampleRateHz, 0.0,
                                 "the default band ends exactly at Nyquist" + label);
            failed |= check(atNyquist <= magnitudeFloor,
                            "where this low-pass has no magnitude left, |H|=" + atFullPrecision(atNyquist)
                                + label);
            failed |= checkClose(response.gainDb.back(), gainDbFloor, 0.0, "so the gain floors" + label);
            failed |= check(std::isnan(response.phaseRad.back()),
                            "and there is no phase to report there" + label);
            failed |= check(std::isnan(groupDelaySeconds(response, points - 1)),
                            "the delay at the last point is NaN" + label);
            failed |= check(std::isnan(groupDelaySeconds(response, points - 2)),
                            "and so is the one before it, whose central difference reaches the last"
                                + label);
            // The boundary: the first index whose difference clears the floor is a delay again,
            // and a causal minimum-phase filter's delay is positive.
            const double atBoundary = groupDelaySeconds(response, points - 3);
            failed |= check(std::isfinite(atBoundary) && atBoundary > 0.0,
                            "while the point before THAT reports a delay again, "
                                + atFullPrecision(atBoundary) + " s" + label);
        }

        // A design with a long floored tail rather than a single floored point, so that the rule is
        // pinned as a rule and not as an end-of-grid special case: the 10th-order 0.5 Hz low-pass
        // is under the floor from 50 Hz up.
        const SosParameters<double> deep(butter<double>(10, 0.5, sampleRateHz));
        const FrequencyResponse response(freqz(deep));
        const std::size_t points = response.frequencyHz.size();
        std::size_t floored{ 0 };
        std::size_t reported{ 0 };
        bool phaseFollowsTheFloor{ true };
        bool flooredGainToo{ true };
        for (std::size_t i = 0; i < points; ++i) {
            const bool below = std::abs(responseAtHz(deep, response.frequencyHz[i])) <= magnitudeFloor;
            if (below)
                ++floored;
            else
                ++reported;
            if (below != std::isnan(response.phaseRad[i]))
                phaseFollowsTheFloor = false;
            if (below && response.gainDb[i] != gainDbFloor)
                flooredGainToo = false;
        }
        failed |= check(phaseFollowsTheFloor,
                        "a point has a phase exactly when its magnitude is above magnitudeFloor");
        failed |= check(floored > 100 && reported > 100,
                        "and this design has plenty of both, " + std::to_string(floored)
                            + " floored and " + std::to_string(reported) + " reported");
        failed |= check(flooredGainToo, "every point with no phase has a gain at the floor as well");

        std::size_t delays{ 0 };
        bool everyDelayIsPositive{ true };
        for (std::size_t i = 0; i < points; ++i) {
            const double tau = groupDelaySeconds(response, i);
            if (std::isnan(tau))
                continue;
            ++delays;
            if (!(tau > 0.0))
                everyDelayIsPositive = false;
        }
        failed |= check(everyDelayIsPositive,
                        "every delay this response still reports is positive, which is what a causal "
                        "minimum-phase design's delay is");
        failed |= check(delays > 100, "and there are " + std::to_string(delays) + " of them, so the "
                                      "rule refuses the noise and not the response");

        // The other shape the floor takes: a run at the BOTTOM of the band, where a high-pass has
        // nothing. The curve has to start at the first point that has a phase, at its principal
        // value, rather than carry a NaN forward through every point after it.
        const goldens::SosDesign& golden = findGolden("highPass order 8, 6 Hz at 100 Hz");
        const SosParameters<double> highPass(sosFromGolden(golden));
        const FrequencyResponse rising(freqz(highPass));
        std::size_t firstWithPhase{ rising.phaseRad.size() };
        for (std::size_t i = 0; i < rising.phaseRad.size(); ++i) {
            if (!std::isnan(rising.phaseRad[i])) {
                firstWithPhase = i;
                break;
            }
        }
        failed |= check(firstWithPhase > 0 && firstWithPhase < rising.phaseRad.size(),
                        "the high-pass has no phase at the bottom of the band, for "
                            + std::to_string(firstWithPhase) + " points");
        bool finiteAfterwards{ true };
        for (std::size_t i = firstWithPhase; i < rising.phaseRad.size(); ++i) {
            if (!std::isfinite(rising.phaseRad[i]))
                finiteAfterwards = false;
        }
        failed |= check(finiteAfterwards,
                        "and a phase at every point after it, so the run is stepped over rather than "
                        "carried forward");
        failed |= checkClose(rising.phaseRad[firstWithPhase],
                             std::arg(responseAtHz(highPass, rising.frequencyHz[firstWithPhase])), 0.0,
                             "the curve starts at the principal value of the first point that has one");

        // The third shape, and the one that says which rule is being used: a gap with points that
        // have a phase on BOTH sides of it. A notch's null is an exact zero on the unit circle and
        // this grid steps exactly on it; by 200 Hz the 10th-order low-pass under the notch has
        // taken the phase two whole turns below its principal value, so carrying the branch across
        // the gap and restarting it at the principal value are 4*pi apart and the case can say
        // which happened.
        SosParameters<double> notched(butter<double>(10, 50.0, sampleRateHz));
        notched.sections.push_back(notchBiquad<double>(200.0, 30.0, sampleRateHz));
        const FrequencyResponse across(freqz(notched, 151, Spacing::Linear, 2.0, 302.0));
        constexpr std::size_t nullIndex = 99;// 2 Hz + 2 Hz * 99
        failed |= checkClose(across.frequencyHz[nullIndex], 200.0, 0.0,
                             "the grid steps exactly on the notch centre");
        failed |= check(std::abs(responseAtHz(notched, 200.0)) <= magnitudeFloor,
                        "where the notch is an exact zero, |H|="
                            + atFullPrecision(std::abs(responseAtHz(notched, 200.0))));
        std::size_t gaps{ 0 };
        for (double phaseRad : across.phaseRad) {
            if (std::isnan(phaseRad))
                ++gaps;
        }
        failed |= check(gaps == 1, "exactly one point of the 151 has no phase, got " + std::to_string(gaps));
        const double principal = std::arg(responseAtHz(notched, across.frequencyHz[nullIndex + 1]));
        failed |= check(std::abs(across.phaseRad[nullIndex + 1] - principal) > pi,
                        "the phase on the far side is carried across the gap, not restarted: "
                            + atFullPrecision(across.phaseRad[nullIndex + 1]) + " against a principal "
                            + atFullPrecision(principal));
        failed |= checkClose(wrappedPhaseDifference(across.phaseRad[nullIndex + 1], principal), 0.0, 1e-12,
                             "and it is whole turns away from it, so nothing but 2*pi was added");
        failed |= check(std::isnan(groupDelaySeconds(across, nullIndex - 1))
                            && std::isnan(groupDelaySeconds(across, nullIndex + 1)),
                        "the delays either side of the null are NaN");
        failed |= check(std::isfinite(groupDelaySeconds(across, nullIndex)),
                        "while the null's own is a number, because a central difference never reads "
                        "the point it is asked about");
        return failed ? 1 : 0;
    }

    int runMeasuredResponseMatchesFreqz() {
        bool failed{ false };
        // The response has to describe the filter that actually runs, not a formula beside it. Each
        // frequency is fed through a real SosFilter until the transient is gone and then the
        // complex gain is recovered by correlating the output with exp(-jwn) over a whole number of
        // cycles: for y[n] = |H| sin(wn + phi) that sum is |H| exp(j phi)/j, so its magnitude is
        // |H| and its argument is phi - pi/2.
        //
        // settleSamples is 20000, which is 20 s at this rate: the slowest pole of a 6 Hz 4th-order
        // design has radius sqrt(a2) = 0.98568, and 0.98568^20000 is 5e-126, so nothing of the
        // start-up transient survives into the window. windowSamples is 1000, a whole number of
        // cycles of every probe frequency, so no component leaks into another's estimate -- and
        // twice that many of the doubled frequency the correlation has to cancel, which is the
        // condition that actually matters.
        constexpr double sampleRateHz = 1000.0;
        constexpr std::size_t settleSamples = 20000;
        constexpr std::size_t windowSamples = 1000;
        const SosParameters<double> design(butter<double>(4, 6.0, sampleRateHz));

        for (double frequencyHz : { 1.0, 2.0, 5.0, 10.0, 25.0 }) {
            const std::string label = " at " + atFullPrecision(frequencyHz) + " Hz";
            const double w = 2.0 * pi * frequencyHz / sampleRateHz;
            SosFilter<double> filter(design);
            for (std::size_t n = 0; n < settleSamples; ++n)
                filter.filter(std::sin(w * static_cast<double>(n)));
            std::complex<double> sum(0.0, 0.0);
            for (std::size_t n = 0; n < windowSamples; ++n) {
                const double t = static_cast<double>(settleSamples + n);
                const double y = filter.filter(std::sin(w * t));
                sum += y * std::complex<double>(std::cos(w * t), -std::sin(w * t));
            }
            const std::complex<double> measured =
                2.0 * sum / static_cast<double>(windowSamples) * std::complex<double>(0.0, 1.0);
            const std::complex<double> claimed(responseAtHz(design, frequencyHz));
            failed |= checkCloseRel(std::abs(measured), std::abs(claimed), 1e-9,
                                    "the filter's measured gain is the one responseAtHz claims" + label);
            failed |= checkClose(wrappedPhaseDifference(std::arg(measured), std::arg(claimed)), 0.0,
                                 1e-9, "and so is its phase" + label);
        }
        return failed ? 1 : 0;
    }

    int runFloatAgreesWithDouble() {
        bool failed{ false };
        // The float instantiation of every entry point in this header, and a bound on what the
        // narrower type costs. Both overloads EVALUATE in double -- Biquad::getResponseAt widens
        // each coefficient, and the transfer-function overload runs its own Horner loop over
        // widened coefficients -- so every difference below is the float DESIGN's and none of it is
        // the evaluation's. Each is asserted the same way, by bit-identity with the same
        // coefficients widened, because that is what "evaluated in double" has to mean to be worth
        // writing down.
        const SosParameters<float> designFloat(butter<float>(4, 6.0, 1000.0));
        const SosParameters<double> designDouble(butter<double>(4, 6.0, 1000.0));
        const FrequencyResponse fromFloat(freqz(designFloat, 129, Spacing::Logarithmic, 0.1, 500.0));
        const FrequencyResponse fromDouble(freqz(designDouble, 129, Spacing::Logarithmic, 0.1, 500.0));

        failed |= check(fromFloat.frequencyHz == fromDouble.frequencyHz,
                        "the grid does not depend on the coefficient type: it is in hertz and always "
                        "double");

        // "Evaluated in double whatever the coefficients are stored as", asserted rather than
        // asserted-about: the SAME float sections widened into a SosParameters<double> must give
        // BIT-IDENTICAL answers, because that is the arithmetic the float path is supposed to be
        // doing. An implementation that accumulated the product in T would agree to about 1e-7
        // relative and fail this by a wide margin while passing every tolerance in the file.
        SosParameters<double> widened;
        widened.sampleRateHz = designFloat.sampleRateHz;
        for (const BiquadCoefficients<float>& section : designFloat.sections) {
            widened.sections.push_back(BiquadCoefficients<double>{ section.b0, section.b1, section.b2,
                                                                   section.a1, section.a2 });
        }
        bool identical{ true };
        for (double frequencyHz : fromFloat.frequencyHz) {
            if (responseAtHz(designFloat, frequencyHz) != responseAtHz(widened, frequencyHz))
                identical = false;
        }
        failed |= check(identical,
                        "and a float cascade gives bit-identical answers to the same coefficients "
                        "widened to double, so the evaluation really is in double");
        double worstGainDb{ 0.0 };
        double worstPhase{ 0.0 };
        for (std::size_t i = 0; i < fromFloat.gainDb.size(); ++i) {
            // Above -200 dB only: below that a float design's stopband is describing the difference
            // between two float coefficients and nothing else.
            if (fromDouble.gainDb[i] < -200.0)
                continue;
            worstGainDb = std::max(worstGainDb, std::abs(fromFloat.gainDb[i] - fromDouble.gainDb[i]));
            worstPhase = std::max(worstPhase,
                                  std::abs(wrappedPhaseDifference(fromFloat.phaseRad[i],
                                                                  fromDouble.phaseRad[i])));
        }
        failed |= check(worstGainDb < 1e-2,
                        "a float design's gain is within 0.01 dB of the double one above -200 dB, worst "
                            + atFullPrecision(worstGainDb));
        failed |= check(worstPhase < 1e-3,
                        "and its phase within 1e-3 rad, worst " + atFullPrecision(worstPhase));

        // The other half of the instantiation: a float TransferFunction, evaluated in double as the
        // float cascade above is. The first-order complex golden is used for it because it is well
        // conditioned, so what is measured is the type and nothing else.
        std::vector<std::complex<float>> numerator, denominator;
        std::vector<std::complex<double>> widenedNumerator, widenedDenominator;
        for (std::size_t i = 0; i < goldens::complexNumeratorSize; ++i) {
            numerator.emplace_back(static_cast<float>(goldens::complexNumerator[2 * i]),
                                   static_cast<float>(goldens::complexNumerator[2 * i + 1]));
            widenedNumerator.emplace_back(numerator.back().real(), numerator.back().imag());
        }
        for (std::size_t i = 0; i < goldens::complexDenominatorSize; ++i) {
            denominator.emplace_back(static_cast<float>(goldens::complexDenominator[2 * i]),
                                     static_cast<float>(goldens::complexDenominator[2 * i + 1]));
            widenedDenominator.emplace_back(denominator.back().real(), denominator.back().imag());
        }
        const TransferFunction<float> tfFloat(numerator, denominator, 1000.0);
        const TransferFunction<double> tfWidened(widenedNumerator, widenedDenominator, 1000.0);
        double worstTf{ 0.0 };
        bool identicalTf{ true };
        for (std::size_t i = 0; i < goldens::responseGridPointCount; ++i) {
            const double frequencyHz = goldens::responseGridNormalised[i] * 1000.0;
            if (responseAtHz(tfFloat, frequencyHz) != responseAtHz(tfWidened, frequencyHz))
                identicalTf = false;
            const double got = std::abs(responseAtHz(tfFloat, frequencyHz));
            worstTf = std::max(worstTf, std::abs(got - goldens::complexMagnitude[i])
                                            / goldens::complexMagnitude[i]);
        }
        // The same assertion as the cascade's, for the same reason and against the same words in
        // the header. Evaluated in std::complex<float> and widened afterwards, as
        // TransferFunction::getResponseAt does it, these two are 1.34e-7 relative apart and this
        // row sits 1.31e-7 from scipy instead of the 1.46e-8 the float STORAGE of the coefficients
        // costs on its own.
        failed |= check(identicalTf,
                        "a float TransferFunction gives bit-identical answers to the same "
                        "coefficients widened to double, so that evaluation is in double as well");
        failed |= check(worstTf < 1e-7,
                        "and it is within 1e-7 relative of scipy, which is the float coefficients "
                        "and not the arithmetic, worst " + atFullPrecision(worstTf));
        const FrequencyResponse tfResponse(freqz(tfFloat, 16, Spacing::Linear, 1.0, 500.0));
        failed |= check(tfResponse.gainDb.size() == 16, "and freqz instantiates for it as well");

        // The case float does NOT survive, asserted rather than left as a warning: the same
        // 4th-order 6 Hz design as one expanded polynomial, narrowed to float. Its denominator's
        // five terms sum to 1.92e-6 at DC from terms of size 5.7, and float carries seven digits,
        // so the passband is gone -- measured +0.314 dB at 1 Hz, where the design is down by
        // 2.6e-6 dB and the same coefficients in double say so. Evaluating those coefficients in
        // double is what makes it 0.314 dB rather than the 0.099 dB float arithmetic reported:
        // float's own round-off was partly cancelling the damage its storage had already done.
        // This is the expansion and not the response, and it is why a design travels as sections.
        std::vector<float> expandedNumerator, expandedDenominator;
        for (std::size_t i = 0; i < goldens::realNumeratorSize; ++i)
            expandedNumerator.push_back(static_cast<float>(goldens::realNumerator[i]));
        for (std::size_t i = 0; i < goldens::realDenominatorSize; ++i)
            expandedDenominator.push_back(static_cast<float>(goldens::realDenominator[i]));
        const TransferFunction<float> expandedFloat(expandedNumerator, expandedDenominator, 1000.0);
        const double expandedGainAtOneHz = 20.0 * std::log10(std::abs(responseAtHz(expandedFloat, 1.0)));
        failed |= check(std::abs(expandedGainAtOneHz) > 0.01,
                        "the same design as one float polynomial loses its passband, "
                            + atFullPrecision(expandedGainAtOneHz) + " dB at 1 Hz where it is flat");
        return failed ? 1 : 0;
    }

    int runStreamsTheResponse() {
        bool failed{ false };
        const SosParameters<double> design(butter<double>(2, 6.0, 1000.0));
        std::ostringstream text;
        text << freqz(design);
        const std::string printed = text.str();
        failed |= check(printed.find("FrequencyResponse points=512") != std::string::npos,
                        "the summary names the point count, got \"" + printed + "\"");
        failed |= check(printed.find("0.1 Hz to 500 Hz") != std::string::npos,
                        "and the band it covers");
        failed |= check(printed.find("gainDb") != std::string::npos, "and the extreme gains");

        // A default-constructed response has no points, and a summary that read front() would be
        // undefined rather than empty.
        std::ostringstream empty;
        empty << FrequencyResponse{};
        failed |= check(empty.str() == "FrequencyResponse points=0",
                        "an empty response streams its emptiness, got \"" + empty.str() + "\"");
        return failed ? 1 : 0;
    }

    int runResponseAtHzIsPeriodicAndConjugateSymmetric() {
        bool failed{ false };
        // Why responseAtHz does not refuse a frequency outside [0, Nyquist] when freqz refuses it
        // for a grid: H(e^{jw}) is periodic with period 2*pi and, for real coefficients, conjugate
        // symmetric. Both are exact statements about any correct response, and asking what a
        // component above Nyquist folds onto is a real question.
        const SosParameters<double> design(butter<double>(3, 20.0, 1000.0));
        double worstPeriod{ 0.0 };
        double worstSymmetry{ 0.0 };
        for (double frequencyHz : { 1.0, 20.0, 137.0, 499.0 }) {
            const std::complex<double> base(responseAtHz(design, frequencyHz));
            worstPeriod = std::max(worstPeriod, std::abs(responseAtHz(design, frequencyHz + 1000.0) - base));
            worstSymmetry = std::max(worstSymmetry,
                                     std::abs(responseAtHz(design, -frequencyHz) - std::conj(base)));
        }
        failed |= check(worstPeriod <= 1e-12,
                        "H is periodic in the sample rate, worst distance " + atFullPrecision(worstPeriod));
        failed |= check(worstSymmetry <= 1e-15,
                        "and conjugate symmetric for real coefficients, worst distance "
                            + atFullPrecision(worstSymmetry));
        failed |= checkClose(std::abs(responseAtHz(design, 0.0)), 1.0, 1e-12,
                             "and DC is allowed, where this low-pass has unit gain");

        // The third identity the header states and nothing else here checks: the product over no
        // sections is one. SosFilter refuses to be BUILT from a design with no sections, because a
        // filter that filters nothing is a mistake; describing one is a different question and the
        // answer to it is the identity.
        SosParameters<double> empty;
        empty.sampleRateHz = 1000.0;
        failed |= check(responseAtHz(empty, 137.0) == std::complex<double>(1.0, 0.0),
                        "a cascade with no sections answers exactly 1, not approximately");
        const FrequencyResponse flat(freqz(empty, 16, Spacing::Logarithmic, 0.1, 500.0));
        bool everyPointIsUnity{ true };
        for (std::size_t i = 0; i < flat.gainDb.size(); ++i) {
            if (flat.gainDb[i] != 0.0 || flat.phaseRad[i] != 0.0)
                everyPointIsUnity = false;
        }
        failed |= check(everyPointIsUnity && flat.gainDb.size() == 16,
                        "and 0 dB at 0 rad at every point of a grid, which is what an identity does");
        return failed ? 1 : 0;
    }

    int runRejectsBadGrid() {
        bool failed{ false };
        const SosParameters<double> design(butter<double>(2, 6.0, 1000.0));
        const double quietNaN = std::numeric_limits<double>::quiet_NaN();
        const double infinity = std::numeric_limits<double>::infinity();

        failed |= checkThrows([&] { return freqz(design, 0); }, "points must be at least 2",
                              "zero points is refused");
        failed |= checkThrows([&] { return freqz(design, 1); }, "got points=1",
                              "and one point is refused, naming it");
        failed |= checkThrows([&] { return freqz(design, 512, Spacing::Linear, 0.0, 100.0); },
                              "minHz must be positive", "a zero minHz beside a stated maxHz is refused");
        failed |= checkThrows([&] { return freqz(design, 512, Spacing::Linear, -1.0, 100.0); },
                              "got minHz=-1", "a negative minHz is refused, naming it");
        failed |= checkThrows([&] { return freqz(design, 512, Spacing::Linear, 1.0, 500.0000001); },
                              "maxHz must not exceed sampleRateHz/2",
                              "a maxHz above Nyquist is refused");
        failed |= checkThrows([&] { return freqz(design, 512, Spacing::Linear, 200.0, 100.0); },
                              "minHz must be below maxHz", "an inverted band is refused");
        failed |= checkThrows([&] { return freqz(design, 512, Spacing::Linear, 100.0, 100.0); },
                              "got minHz=100, maxHz=100", "and so is an empty one, naming both ends");
        failed |= checkThrows([&] { return freqz(design, 512, Spacing::Linear, quietNaN, 100.0); },
                              "minHz and maxHz must be finite", "a NaN edge is refused as non-finite");
        failed |= checkThrows([&] { return freqz(design, 512, Spacing::Linear, 1.0, infinity); },
                              "minHz and maxHz must be finite",
                              "and so is an infinite one, before the Nyquist test sees it");
        failed |= checkThrows([&] { return responseAtHz(design, quietNaN); },
                              "frequencyHz must be finite",
                              "and a point evaluation at a NaN frequency is refused too");
        // Both values finite and their ratio not. cos of the infinity that comes out is a NaN, so
        // without this the answer was a pair of NaNs and no reason given for them.
        SosParameters<double> denormalRate(butter<double>(2, 6.0, 1000.0));
        denormalRate.sampleRateHz = 1e-300;
        failed |= checkThrows([&] { return responseAtHz(denormalRate, 1e300); },
                              "2*pi*frequencyHz/sampleRateHz must be finite",
                              "a frequency and a rate whose ratio overflows are refused");
        failed |= checkThrows([&] { return responseAtHz(denormalRate, 1e300); },
                              "e+300, sampleRateHz=1e-300",
                              "naming both, because neither of them is wrong on its own");
        failed |= check(std::isfinite(std::abs(responseAtHz(denormalRate, 1e-301))),
                        "while the same rate at a frequency it can be divided by still answers");
        // The default band is what a zero PAIR means, and it is not refused.
        failed |= check(freqz(design, 4, Spacing::Linear, 0.0, 0.0).frequencyHz.size() == 4,
                        "but minHz = maxHz = 0 together is the default band, not an error");
        return failed ? 1 : 0;
    }

    int runRejectsMissingSamplingFrequency() {
        bool failed{ false };
        SosParameters<double> noRate(butter<double>(2, 6.0, 1000.0));
        noRate.sampleRateHz = 0.0;
        failed |= checkThrows([&] { return freqz(noRate); }, "sampleRateHz must be finite and positive",
                              "a cascade with no sample rate has no band to walk");
        failed |= checkThrows([&] { return responseAtHz(noRate, 6.0); }, "got sampleRateHz=0",
                              "and no frequency to evaluate at either, naming the value");
        noRate.sampleRateHz = -1000.0;
        failed |= checkThrows([&] { return freqz(noRate); }, "got sampleRateHz=-1000",
                              "a negative rate is refused, naming it");
        noRate.sampleRateHz = std::numeric_limits<double>::quiet_NaN();
        failed |= checkThrows([&] { return freqz(noRate); }, "sampleRateHz must be finite and positive",
                              "and so is a NaN one");

        // A TransferFunction built from pasted coefficients carries 0 until somebody sets it, which
        // is the case this check is really about; the message names samplingFrequency because that
        // is what the argument is called there.
        const TransferFunction<double> pasted(std::vector<double>{ 1.0, 2.0, 1.0 },
                                              std::vector<double>{ 1.0, -0.5, 0.25 });
        failed |= checkThrows([&] { return freqz(pasted); },
                              "samplingFrequency must be finite and positive",
                              "a transfer function with no stated rate is refused");
        failed |= checkThrows([&] { return responseAtHz(pasted, 10.0); }, "got samplingFrequency=0",
                              "and so is a point evaluation on one, naming the value");
        TransferFunction<double> stated(pasted);
        stated.setSamplingFrequency(1000.0);
        failed |= check(freqz(stated, 8).frequencyHz.size() == 8,
                        "but the same function with a rate is accepted");
        return failed ? 1 : 0;
    }

    int runRejectsNonFiniteCoefficients() {
        bool failed{ false };
        // Set-up in this library refuses a coefficient that is not a number and names it, and
        // describing a design is set-up: SosFilter<double>(design) refuses the same sections before
        // the first sample. Without the check freqz answered a NaN gain and a NaN phase at every
        // point and said nothing, because the -400 dB floor cannot catch this one --
        // std::max(NaN, 1e-20) is NaN, and so is everything a caller computes from it afterwards.
        const double quietNaN = std::numeric_limits<double>::quiet_NaN();
        const double infinity = std::numeric_limits<double>::infinity();

        struct Coefficient {
            double BiquadCoefficients<double>::* member;
            const char* name;
        };
        const Coefficient coefficients[]{
            { &BiquadCoefficients<double>::b0, "b0" }, { &BiquadCoefficients<double>::b1, "b1" },
            { &BiquadCoefficients<double>::b2, "b2" }, { &BiquadCoefficients<double>::a1, "a1" },
            { &BiquadCoefficients<double>::a2, "a2" },
        };
        for (const Coefficient& coefficient : coefficients) {
            SosParameters<double> design(butter<double>(4, 6.0, 1000.0));
            // The second section rather than the first, so that the index in the message is a
            // number this case would notice being wrong.
            design.sections[1].*(coefficient.member) = quietNaN;
            failed |= checkThrows([&] { return freqz(design); },
                                  std::string("section 1 coefficient ") + coefficient.name
                                      + " is not finite",
                                  std::string("a NaN ") + coefficient.name
                                      + " is refused, naming the section and which of the five it is");
            failed |= checkThrows([&] { return responseAtHz(design, 6.0); },
                                  std::string("got ") + coefficient.name + "=nan",
                                  "and so is a point evaluation on it, naming the value");
        }

        SosParameters<double> infinite(butter<double>(2, 6.0, 1000.0));
        infinite.sections[0].a1 = -infinity;
        failed |= checkThrows([&] { return freqz(infinite, 4, Spacing::Linear, 1.0, 100.0); },
                              "got a1=-inf", "an infinite coefficient is refused as well, naming it");
        failed |= checkThrows([&] { return freqz(infinite, 1); }, "section 0 coefficient a1",
                              "and a design with no response is reported before the band it would "
                              "have been walked over");

        // The neighbouring case that is NOT refused, so that the refusal above is a statement about
        // numbers and not about designs this file dislikes: an unstable cascade -- a double pole at
        // z = 1 -- has a response, and a large finite gain is the answer to what it does. SosFilter
        // refuses to RUN it, which is a different question.
        SosParameters<double> unstable;
        unstable.sampleRateHz = 1000.0;
        unstable.sections.push_back(BiquadCoefficients<double>{ 1.0, 0.0, 0.0, -2.0, 1.0 });
        const FrequencyResponse described(freqz(unstable, 16, Spacing::Logarithmic, 0.1, 500.0));
        bool everyGainIsFinite{ true };
        double largest{ 0.0 };
        for (double gainDb : described.gainDb) {
            if (!std::isfinite(gainDb))
                everyGainIsFinite = false;
            largest = std::max(largest, gainDb);
        }
        failed |= check(everyGainIsFinite && largest > 40.0,
                        "an unstable cascade is described and not refused, and its largest gain is "
                            + atFullPrecision(largest) + " dB");
        return failed ? 1 : 0;
    }

    int runRejectsBadGroupDelayRequest() {
        bool failed{ false };
        const SosParameters<double> design(butter<double>(2, 6.0, 1000.0));
        const FrequencyResponse response(freqz(design, 8, Spacing::Linear, 1.0, 100.0));

        failed |= checkThrows([&] { return groupDelaySeconds(response, 8); },
                              "index must be below the number of points",
                              "an index one past the end is refused");
        failed |= checkThrows([&] { return groupDelaySeconds(response, 8); }, "got index=8, points=8",
                              "and the message names both numbers");
        failed |= checkThrows([&] { return groupDelaySeconds(FrequencyResponse{}, 0); },
                              "at least two points", "an empty response has no delay to report");

        FrequencyResponse single;
        single.frequencyHz = { 1.0 };
        single.phaseRad = { 0.0 };
        failed |= checkThrows([&] { return groupDelaySeconds(single, 0); }, "got points=1",
                              "and neither has a one-point one, naming the count");

        FrequencyResponse ragged(response);
        ragged.phaseRad.pop_back();
        failed |= checkThrows([&] { return groupDelaySeconds(ragged, 1); },
                              "frequencyHz and phaseRad must be the same length",
                              "a hand-built response with a short phase column is refused");

        FrequencyResponse repeated;
        repeated.frequencyHz = { 1.0, 1.0, 2.0 };
        repeated.phaseRad = { 0.0, -0.1, -0.2 };
        failed |= checkThrows([&] { return groupDelaySeconds(repeated, 0); },
                              "the two frequencies differenced must increase",
                              "and so is one whose grid stands still, which would divide by zero");
        // The interior of that same response is fine: only the pair being differenced matters.
        failed |= check(std::isfinite(groupDelaySeconds(repeated, 1)),
                        "while the point whose neighbours do differ still answers");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "freqzMatchesScipySos", &runFreqzMatchesScipySos },
        { "freqzMatchesScipyTransferFunction", &runFreqzMatchesScipyTransferFunction },
        { "logSpacedGridCoversThePassband", &runLogSpacedGridCoversThePassband },
        { "linearSpacingIsUniform", &runLinearSpacingIsUniform },
        { "gainFloor", &runGainFloor },
        { "cascadeResponseIsTheProductOfSections", &runCascadeResponseIsTheProductOfSections },
        { "groupDelayAtDcMatchesFormula", &runGroupDelayAtDcMatchesFormula },
        { "groupDelayIsACentralDifference", &runGroupDelayIsACentralDifference },
        { "phaseIsUnwrapped", &runPhaseIsUnwrapped },
        { "phaseIsUnavailableBelowTheGainFloor", &runPhaseIsUnavailableBelowTheGainFloor },
        { "measuredResponseMatchesFreqz", &runMeasuredResponseMatchesFreqz },
        { "floatAgreesWithDouble", &runFloatAgreesWithDouble },
        { "streamsTheResponse", &runStreamsTheResponse },
        { "responseAtHzIsPeriodicAndConjugateSymmetric", &runResponseAtHzIsPeriodicAndConjugateSymmetric },
        { "rejectsBadGrid", &runRejectsBadGrid },
        { "rejectsMissingSamplingFrequency", &runRejectsMissingSamplingFrequency },
        { "rejectsNonFiniteCoefficients", &runRejectsNonFiniteCoefficients },
        { "rejectsBadGroupDelayRequest", &runRejectsBadGroupDelayRequest },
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
