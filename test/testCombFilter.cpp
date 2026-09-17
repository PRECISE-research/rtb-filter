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

// The comb filter.
//
// Two kinds of oracle, and neither of them is this library's own output. The first is
// test/support/goldens/Adaptive.h, whose combCases hold |H| on a 201-point grid from DC to Nyquist
// for all four form/response combinations at fs = 2000 Hz and f0 = 50 Hz, computed in numpy
// straight from the four closed forms. The second is a set of identities that hold for any correct
// comb and that no plausible defect satisfies: the impulse response of the feedback notching form
// is g, then g(r-1)r^(k-1) at every k*D and exactly zero everywhere else; the feedforward notching
// form has phase pi/2 - w*D/2 below its first null, which is a group delay of exactly D/2 samples;
// and a notching comb driven by a constant settles to exactly zero, which is the DC null the header
// warns about.
//
// Several cases measure the response of the REAL filter rather than reading getResponseAt: they
// drive it with a sine until the transient is below 1e-17 and then correlate the output with
// exp(-jwn) over an integer number of cycles, which recovers |H| and arg H from the samples the
// filter actually produced. A closed form that were right while the recursion implementing it were
// wrong would pass every getResponseAt case and fail these.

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
#include <utility>
#include <vector>

#include "rtb/Filter/CombFilter.h"
#include "support/Check.h"
#include "support/goldens/Adaptive.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    using Comb = CombFilter<double>;

    // The goldens are generated for one design, and every case here uses it: 50 Hz at 2000 Hz, so
    // the delay line is exactly 40 samples.
    constexpr double fundamentalHz = goldens::combFundamentalHz;
    constexpr double sampleRateHz = goldens::combSampleRateHz;
    constexpr std::size_t delayLength = goldens::combDelaySamples;

    [[nodiscard]] double radiansPerSampleAt(double frequencyHz) {
        return 2.0 * std::numbers::pi * frequencyHz / sampleRateHz;
    }

    // The golden rows carry their form and response as the strings the generator wrote, so this is
    // the one place they are turned back into the enumerators.
    [[nodiscard]] Comb::Parameters parametersFromGolden(const goldens::CombCase& golden) {
        Comb::Parameters p;
        p.fundamentalHz = fundamentalHz;
        p.sampleRateHz = sampleRateHz;
        p.form = (std::strcmp(golden.form, "feedback") == 0) ? Comb::Form::Feedback
                                                             : Comb::Form::Feedforward;
        p.response = (std::strcmp(golden.response, "notching") == 0) ? Comb::Response::Notching
                                                                     : Comb::Response::Peaking;
        // A feedforward golden carries 0, which setParameters accepts and then ignores.
        p.feedback = golden.feedback;
        return p;
    }

    [[nodiscard]] std::string nameOfGolden(const goldens::CombCase& golden) {
        return std::string(golden.form) + " " + golden.response + " r="
               + atFullPrecision(golden.feedback);
    }

    // The four transfer functions written out again here, independently of the class under test, so
    // that the cases which need a PHASE as well as a magnitude have an oracle the goldens do not
    // carry. It is the table in CombFilter.h read straight into code.
    [[nodiscard]] std::complex<double> closedForm(const Comb::Parameters& p, double frequencyHz) {
        const double angle = radiansPerSampleAt(frequencyHz) * static_cast<double>(delayLength);
        const std::complex<double> delayed(std::cos(angle), -std::sin(angle));
        const bool isFeedback = (p.form == Comb::Form::Feedback);
        const double r = isFeedback ? p.feedback : 0.0;
        const double sign = (p.response == Comb::Response::Notching) ? -1.0 : 1.0;
        const double gain = isFeedback ? ((p.response == Comb::Response::Notching) ? (1.0 + r) / 2.0
                                                                                  : (1.0 - r) / 2.0)
                                       : 0.5;
        return gain * (1.0 + sign * delayed) / (1.0 - r * delayed);
    }

    // Drive the filter with sin(w n) until the transient is gone, then recover the complex gain by
    // correlating the output with exp(-jwn) over an integer number of cycles. For y[n] =
    // |H|sin(wn + phi) that sum is |H| exp(j phi)/j, so its magnitude is |H| and its argument is
    // phi - pi/2.
    //
    // settleSamples is 4000 delay-line periods: the slowest pole this suite uses has radius r =
    // 0.99 per period, so what is left of the start-up transient is 0.99^4000 = 5e-18, below the
    // round-off of the measurement itself. windowSamples is 1600, which is a whole number of cycles
    // of every frequency the probe list uses (all multiples of 5 Hz, and 1600*5/2000 = 4); a window
    // that were not would leak one component into the estimate of another and the nulls would come
    // out at 1e-4 instead of 1e-16.
    constexpr std::size_t settleSamples = 160000;
    constexpr std::size_t windowSamples = 1600;

    [[nodiscard]] std::complex<double> measureGainAt(const Comb::Parameters& p, double frequencyHz) {
        Comb filter(p);
        const double w = radiansPerSampleAt(frequencyHz);
        for (std::size_t n = 0; n < settleSamples; ++n)
            filter.filter(std::sin(w * static_cast<double>(n)));
        std::complex<double> sum(0.0, 0.0);
        for (std::size_t n = settleSamples; n < settleSamples + windowSamples; ++n) {
            const double sample = filter.filter(std::sin(w * static_cast<double>(n)));
            const double phase = w * static_cast<double>(n);
            sum += sample * std::complex<double>(std::cos(phase), -std::sin(phase));
        }
        return sum * (2.0 / static_cast<double>(windowSamples));
    }

    // Every probe frequency is a multiple of 5 Hz, so it is a point of the golden grid (index
    // f/5) and a whole number of cycles fits in the measurement window. The list covers a harmonic
    // (50, 100, 150, 200, 250), a midpoint (25, 75, 125, 225) and four points on the skirt.
    constexpr double probeFrequenciesHz[]{ 5.0,  15.0,  25.0,  35.0,  45.0,  50.0,  75.0,
                                           100.0, 125.0, 150.0, 200.0, 225.0, 250.0 };
    constexpr std::size_t probeCount = sizeof(probeFrequenciesHz) / sizeof(probeFrequenciesHz[0]);

    int runResponseMatchesClosedForm() {
        bool failed{ false };
        double worst{ 0.0 };
        std::string worstName;
        for (std::size_t index = 0; index < goldens::combCaseCount; ++index) {
            const goldens::CombCase& golden = goldens::combCases[index];
            const Comb filter(parametersFromGolden(golden));
            double caseWorst{ 0.0 };
            for (std::size_t i = 0; i < goldens::combGridPointCount; ++i) {
                const double got = std::abs(filter.getResponseAt(radiansPerSampleAt(goldens::combGridHz[i])));
                caseWorst = std::max(caseWorst, std::abs(got - golden.magnitude[i]));
            }
            if (caseWorst > worst) {
                worst = caseWorst;
                worstName = nameOfGolden(golden);
            }
            failed |= checkClose(caseWorst, 0.0, 1e-14,
                                 "|H| over the 201-point grid matches numpy for " + nameOfGolden(golden));
        }
        std::cout << "\tworst absolute |H| error across all " << goldens::combCaseCount
                  << " golden combs: " << atFullPrecision(worst) << " (" << worstName << ")" << std::endl;
        return failed ? 1 : 0;
    }

    int runMeasuredResponseMatchesClosedForm() {
        bool failed{ false };
        double worst{ 0.0 };
        std::string worstName;
        for (std::size_t index = 0; index < goldens::combCaseCount; ++index) {
            const goldens::CombCase& golden = goldens::combCases[index];
            const Comb::Parameters p = parametersFromGolden(golden);
            double caseWorst{ 0.0 };
            for (std::size_t i = 0; i < probeCount; ++i) {
                const double frequencyHz = probeFrequenciesHz[i];
                const std::size_t gridIndex = static_cast<std::size_t>(frequencyHz / 5.0);
                const double measured = std::abs(measureGainAt(p, frequencyHz));
                caseWorst = std::max(caseWorst, std::abs(measured - golden.magnitude[gridIndex]));
            }
            if (caseWorst > worst) {
                worst = caseWorst;
                worstName = nameOfGolden(golden);
            }
            failed |= checkClose(caseWorst, 0.0, 1e-9,
                                 "the running filter's measured gain matches numpy for "
                                 + nameOfGolden(golden));
        }
        std::cout << "\tworst measured-gain error over " << probeCount << " probe frequencies: "
                  << atFullPrecision(worst) << " (" << worstName << ")" << std::endl;
        return failed ? 1 : 0;
    }

    int runNotchingFeedbackKillsHarmonics() {
        bool failed{ false };
        for (std::size_t index = 0; index < goldens::combCaseCount; ++index) {
            const goldens::CombCase& golden = goldens::combCases[index];
            if (std::strcmp(golden.form, "feedback") != 0 || std::strcmp(golden.response, "notching") != 0)
                continue;
            const Comb filter(parametersFromGolden(golden));
            double worstHarmonic{ 0.0 };
            double worstMidpoint{ 0.0 };
            // DC, then every harmonic up to Nyquist; the midpoints sit half a fundamental above
            // each harmonic and stop before Nyquist.
            for (double harmonicHz = 0.0; harmonicHz <= 0.5 * sampleRateHz; harmonicHz += fundamentalHz) {
                worstHarmonic = std::max(worstHarmonic,
                                         std::abs(filter.getResponseAt(radiansPerSampleAt(harmonicHz))));
                const double midpointHz = harmonicHz + 0.5 * fundamentalHz;
                if (midpointHz < 0.5 * sampleRateHz)
                    worstMidpoint =
                        std::max(worstMidpoint,
                                 std::abs(std::abs(filter.getResponseAt(radiansPerSampleAt(midpointHz)))
                                          - 1.0));
            }
            failed |= checkClose(worstHarmonic, 0.0, 1e-10,
                                 "DC and every harmonic are nulls for " + nameOfGolden(golden));
            failed |= checkClose(worstMidpoint, 0.0, 1e-9,
                                 "and |H| is 1 midway between them for " + nameOfGolden(golden));
        }
        return failed ? 1 : 0;
    }

    int runPeakingPassesHarmonics() {
        bool failed{ false };
        for (std::size_t index = 0; index < goldens::combCaseCount; ++index) {
            const goldens::CombCase& golden = goldens::combCases[index];
            if (std::strcmp(golden.response, "peaking") != 0)
                continue;
            const Comb filter(parametersFromGolden(golden));
            double worstHarmonic{ 0.0 };
            double worstMidpoint{ 0.0 };
            for (double harmonicHz = 0.0; harmonicHz <= 0.5 * sampleRateHz; harmonicHz += fundamentalHz) {
                worstHarmonic =
                    std::max(worstHarmonic,
                             std::abs(std::abs(filter.getResponseAt(radiansPerSampleAt(harmonicHz))) - 1.0));
                const double midpointHz = harmonicHz + 0.5 * fundamentalHz;
                if (midpointHz < 0.5 * sampleRateHz)
                    worstMidpoint =
                        std::max(worstMidpoint,
                                 std::abs(filter.getResponseAt(radiansPerSampleAt(midpointHz))));
            }
            failed |= checkClose(worstHarmonic, 0.0, 1e-9,
                                 "every harmonic passes at |H| = 1 for " + nameOfGolden(golden));
            failed |= checkClose(worstMidpoint, 0.0, 1e-10,
                                 "and the midpoints are nulls for " + nameOfGolden(golden));
        }
        // The peaking comb keeps DC, which is the difference the header points at: a peaking comb
        // is the interference on its own, and the signal is what is left after subtracting it.
        Comb::Parameters p;
        p.fundamentalHz = fundamentalHz;
        p.sampleRateHz = sampleRateHz;
        p.response = Comb::Response::Peaking;
        p.feedback = 0.98;
        const Comb peaking(p);
        failed |= checkClose(std::abs(peaking.getResponseAt(0.0)), 1.0, 1e-15,
                             "and |H(DC)| is 1 rather than 0");
        return failed ? 1 : 0;
    }

    // The frequency at which |H| crosses 1/sqrt(2), by bisection between a point where it is above
    // and a point where it is below. 200 halvings takes the bracket below the representable
    // spacing, so the loop ends on the exact crossing the double grid has.
    [[nodiscard]] double halfPowerCrossing(const Comb& filter, double lowHz, double highHz) {
        const double target = 1.0 / std::numbers::sqrt2;
        const bool risesWithFrequency =
            std::abs(filter.getResponseAt(radiansPerSampleAt(lowHz)))
            < std::abs(filter.getResponseAt(radiansPerSampleAt(highHz)));
        for (int step = 0; step < 200; ++step) {
            const double middleHz = 0.5 * (lowHz + highHz);
            const double magnitude = std::abs(filter.getResponseAt(radiansPerSampleAt(middleHz)));
            if ((magnitude < target) == risesWithFrequency)
                lowHz = middleHz;
            else
                highHz = middleHz;
        }
        return 0.5 * (lowHz + highHz);
    }

    // (1-r)*f0/pi is a narrow-comb approximation, and how good it is was measured against the
    // exact transfer function: it is 5.17 % low at r = 0.9, 2.54 % at 0.95, 1.01 % at 0.98 and
    // 0.50 % at 0.99. The tolerances are those numbers with a fifth of themselves as headroom, so
    // a formula that drifted -- an f0/(2pi) instead of an f0/pi, say -- fails by a factor of two
    // rather than sneaking in.
    //
    // Keyed off r and not off the position of the row in the golden table: reordering combFeedbacks
    // in the generator would otherwise pair each design with another design's tolerance, with
    // nothing to say so. An r this table does not carry gets 0, which fails.
    struct WidthTolerance {
        double feedback;
        double relative;
    };
    constexpr WidthTolerance widthTolerances[]{
        { 0.9, 0.062 }, { 0.95, 0.031 }, { 0.98, 0.013 }, { 0.99, 0.0061 }
    };

    [[nodiscard]] double widthToleranceFor(double feedback) {
        for (const WidthTolerance& entry : widthTolerances) {
            if (std::abs(entry.feedback - feedback) < 1e-12)
                return entry.relative;
        }
        return 0.0;
    }

    int runNotchBandwidthMatchesFormula() {
        bool failed{ false };
        for (std::size_t index = 0; index < goldens::combCaseCount; ++index) {
            const goldens::CombCase& golden = goldens::combCases[index];
            const Comb::Parameters p = parametersFromGolden(golden);
            const Comb filter(p);
            const double measuredWidth = halfPowerCrossing(filter, fundamentalHz, 1.5 * fundamentalHz)
                                         - halfPowerCrossing(filter, 0.5 * fundamentalHz, fundamentalHz);
            if (p.form == Comb::Form::Feedback) {
                failed |= checkClose(filter.getNotchBandwidthHz(), golden.bandwidthHz, 1e-15,
                                     "getNotchBandwidthHz is (1-r)*f0/pi for " + nameOfGolden(golden));
                failed |= checkCloseRel(measuredWidth, golden.bandwidthHz,
                                        widthToleranceFor(golden.feedback),
                                        "and the exact -3 dB width is within that of it for "
                                        + nameOfGolden(golden));
            } else {
                // |H| is |sin(wD/2)| or |cos(wD/2)|, whose half-power points sit a quarter of the
                // way to the next feature, so the width is exactly f0/2 with nothing approximate
                // about it.
                failed |= checkClose(filter.getNotchBandwidthHz(), 0.5 * fundamentalHz, 1e-15,
                                     "getNotchBandwidthHz is f0/2 for " + nameOfGolden(golden));
                failed |= checkClose(measuredWidth, 0.5 * fundamentalHz, 1e-9,
                                     "and that is the exact -3 dB width for " + nameOfGolden(golden));
            }
        }
        // The two free helpers are the same formula read in both directions.
        failed |= checkClose(combBandwidthFromFeedback(fundamentalHz, 0.98),
                             goldens::combCases[2].bandwidthHz, 1e-15,
                             "combBandwidthFromFeedback agrees with the golden width");
        failed |= checkClose(combFeedbackFromBandwidth(fundamentalHz, goldens::combCases[2].bandwidthHz),
                             0.98, 1e-15, "and combFeedbackFromBandwidth inverts it");
        return failed ? 1 : 0;
    }

    int runFeedforwardIsLinearPhase() {
        bool failed{ false };
        Comb::Parameters p;
        p.fundamentalHz = fundamentalHz;
        p.sampleRateHz = sampleRateHz;
        p.form = Comb::Form::Feedforward;
        p.response = Comb::Response::Notching;
        Comb filter(p);

        // (1 - e^-jwD)/2 = e^-jwD/2 * j sin(wD/2), so below the first null the phase is exactly
        // pi/2 - wD/2: a constant term and a straight line in w, which is a group delay of D/2
        // samples at every frequency.
        double worstPhase{ 0.0 };
        for (double frequencyHz = 1.0; frequencyHz < 0.5 * fundamentalHz; frequencyHz += 1.0) {
            const double w = radiansPerSampleAt(frequencyHz);
            const double wanted = 0.5 * std::numbers::pi - 0.5 * w * static_cast<double>(delayLength);
            worstPhase = std::max(worstPhase,
                                  std::abs(std::arg(filter.getResponseAt(w)) - wanted));
        }
        failed |= checkClose(worstPhase, 0.0, 1e-14, "the feedforward notching phase is pi/2 - wD/2");

        // The same statement in the time domain, and the one that reads the recursion rather than
        // the closed form: the impulse response is +1/2 at sample 0, -1/2 at sample D and zero at
        // every other sample, which is a two-tap FIR centred on D/2.
        double worstTap{ 0.0 };
        for (std::size_t n = 0; n < 4 * delayLength; ++n) {
            const double wanted = (n == 0) ? 0.5 : ((n == delayLength) ? -0.5 : 0.0);
            worstTap = std::max(worstTap, std::abs(filter.filter(n == 0 ? 1.0 : 0.0) - wanted));
        }
        failed |= checkClose(worstTap, 0.0, 0.0,
                             "and its impulse response is exactly +1/2 at 0 and -1/2 at D");

        // Measured on the running filter, at a frequency the golden grid covers, so the phase the
        // samples carry is checked and not only the phase the formula predicts.
        const std::complex<double> measured = measureGainAt(p, 15.0);
        // measureGainAt returns |H| exp(j(arg H - pi/2)).
        const double measuredPhase = std::arg(measured) + 0.5 * std::numbers::pi;
        failed |= checkClose(measuredPhase, std::arg(closedForm(p, 15.0)), 1e-12,
                             "and the running filter's own phase at 15 Hz agrees");
        return failed ? 1 : 0;
    }

    int runNotchingRemovesDc() {
        bool failed{ false };
        Comb::Parameters p;
        p.fundamentalHz = fundamentalHz;
        p.sampleRateHz = sampleRateHz;
        p.feedback = 0.98;
        Comb filter(p);

        failed |= checkClose(std::abs(filter.getResponseAt(0.0)), 0.0, 0.0,
                             "the notching comb has an exact zero at DC");

        // A force plate baseline. From rest the first D samples come out at the input level and
        // then decay, because nothing has reached the delay line yet; the point of the case is
        // where it ends up, which is zero and not 700. 3000 delay periods at r = 0.98 leaves
        // 0.98^3000 = 5e-27 of that start-up transient, so what is measured is the steady state.
        constexpr double baselineNewtons = 700.0;
        double last{ 0.0 };
        for (std::size_t n = 0; n < 3000 * delayLength; ++n)
            last = filter.filter(baselineNewtons);
        failed |= checkClose(last, 0.0, 1e-12,
                             "so a constant 700 N baseline is removed entirely");
        // What does survive is the change: one sample 1 N above the settled baseline comes through
        // at the numerator gain (1+r)/2, because the delayed input is still the baseline and the
        // delayed output is the settled zero.
        failed |= checkClose(filter.filter(baselineNewtons + 1.0), 0.5 * (1.0 + p.feedback), 1e-12,
                             "while a 1 N step above it arrives at the gain (1+r)/2");

        // Seeding says "this level is not interference", and then there is no start-up transient at
        // all: the very first sample is already 0.
        filter.resetState(baselineNewtons);
        double worstSeeded{ 0.0 };
        for (std::size_t n = 0; n < 4 * delayLength; ++n)
            worstSeeded = std::max(worstSeeded, std::abs(filter.filter(baselineNewtons)));
        failed |= checkClose(worstSeeded, 0.0, 1e-12,
                             "and a filter seeded with it puts out 0 from the first sample");

        // The peaking form keeps the level, which is the alternative the header names.
        p.response = Comb::Response::Peaking;
        Comb peaking(p);
        peaking.resetState(baselineNewtons);
        failed |= checkClose(peaking.filter(baselineNewtons), baselineNewtons, 1e-12,
                             "while a seeded peaking comb holds it");
        return failed ? 1 : 0;
    }

    int runPoleRadiusIsStable() {
        bool failed{ false };
        const double feedbacks[]{ 0.0, 0.9, 0.95, 0.98, 0.99 };
        for (double r : feedbacks) {
            Comb::Parameters p;
            p.fundamentalHz = fundamentalHz;
            p.sampleRateHz = sampleRateHz;
            p.feedback = r;
            Comb filter(p);

            // The D poles are the Dth roots of r, so they all have magnitude r^(1/D); 0 <= r < 1
            // puts every one of them strictly inside the unit circle with no root-finding.
            const double wantedRadius = std::pow(r, 1.0 / static_cast<double>(delayLength));
            failed |= checkClose(filter.getPoleRadius(), wantedRadius, 1e-15,
                                 "the pole radius is r^(1/D) at r=" + atFullPrecision(r));
            failed |= check(filter.getPoleRadius() < 1.0,
                            "and it is inside the unit circle at r=" + atFullPrecision(r));

            // The impulse response of ((1+r)/2)(1 - z^-D)/(1 - r z^-D) is g at 0, g(r-1)r^(k-1) at
            // every k*D and nothing anywhere else. It decays by exactly r per delay period, which
            // is the same statement as the pole radius and is read out of the recursion itself.
            const double gain = (1.0 + r) / 2.0;
            double worstTap{ 0.0 };
            for (std::size_t n = 0; n < 8 * delayLength; ++n) {
                const std::size_t period = n / delayLength;
                double wanted{ 0.0 };
                if (n == 0)
                    wanted = gain;
                else if (n % delayLength == 0)
                    wanted = gain * (r - 1.0) * std::pow(r, static_cast<double>(period) - 1.0);
                worstTap = std::max(worstTap, std::abs(filter.filter(n == 0 ? 1.0 : 0.0) - wanted));
            }
            failed |= checkClose(worstTap, 0.0, 1e-15,
                                 "and the impulse response is g(r-1)r^(k-1) at every k*D, r="
                                 + atFullPrecision(r));
        }
        // The last double below 1, which setParameters accepts and which every ordinary design
        // stays far away from. r^(1/D) rounds UP to exactly 1 there: the pole is still strictly
        // inside the unit circle -- log(r)/D is -2.8e-18 -- but the double cannot say so, which is
        // why the invariant the header states and this case asserts is "never above 1" and not
        // "always below it". It is still a filter at that r, which the assertions after it check on
        // the recursion rather than on the formula.
        Comb::Parameters boundary;
        boundary.fundamentalHz = fundamentalHz;
        boundary.sampleRateHz = sampleRateHz;
        boundary.feedback = std::nextafter(1.0, 0.0);
        Comb boundaryFilter(boundary);
        failed |= check(boundaryFilter.getPoleRadius() <= 1.0,
                        "the reported pole radius is never above 1, at r="
                            + atFullPrecision(boundary.feedback));
        failed |= checkClose(boundaryFilter.getPoleRadius(),
                             std::pow(boundary.feedback, 1.0 / static_cast<double>(delayLength)), 0.0,
                             "and is still exactly r^(1/D) there");
        failed |= checkClose(std::abs(boundaryFilter.getResponseAt(0.0)), 0.0, 0.0,
                             "and the null at DC is still exact");
        const double boundaryGain = 0.5 * (1.0 + boundary.feedback);
        double boundaryTapAtD{ 0.0 };
        for (std::size_t n = 0; n <= delayLength; ++n) {
            const double tap = boundaryFilter.filter(n == 0 ? 1.0 : 0.0);
            if (n == delayLength)
                boundaryTapAtD = tap;
        }
        failed |= checkCloseRel(boundaryTapAtD, boundaryGain * (boundary.feedback - 1.0), 1e-12,
                                "and the impulse response still steps down by g(r-1) at D");

        // A feedforward comb has no poles at all, so there is no radius to report.
        Comb::Parameters feedforward;
        feedforward.fundamentalHz = fundamentalHz;
        feedforward.sampleRateHz = sampleRateHz;
        feedforward.form = Comb::Form::Feedforward;
        failed |= checkClose(Comb(feedforward).getPoleRadius(), 0.0, 0.0,
                             "and the feedforward form reports no pole radius");
        return failed ? 1 : 0;
    }

    int runCancelsSyntheticMains() {
        bool failed{ false };
        // 50 Hz and three harmonics on top of a 5 Hz sine, which is the shape of mains pickup on a
        // slow biomechanical signal. 5 Hz is a golden grid point (index 1) so the signal's own
        // attenuation has an oracle, and 1600 samples is a whole number of cycles of all five
        // frequencies, so the estimates do not leak into each other.
        constexpr double interferenceHz[]{ 50.0, 100.0, 150.0, 200.0 };
        constexpr double interferenceAmplitude[]{ 0.8, 0.4, 0.2, 0.1 };
        constexpr double interferencePhase[]{ 0.3, -1.1, 2.4, 0.9 };
        constexpr double signalHz = 5.0;
        constexpr double signalAmplitude = 1.0;

        Comb::Parameters p;
        p.fundamentalHz = fundamentalHz;
        p.sampleRateHz = sampleRateHz;
        p.feedback = 0.98;
        Comb filter(p);

        const auto trace = [&](std::size_t n) {
            double value = signalAmplitude * std::sin(radiansPerSampleAt(signalHz) * static_cast<double>(n));
            for (std::size_t k = 0; k < 4; ++k)
                value += interferenceAmplitude[k]
                         * std::sin(radiansPerSampleAt(interferenceHz[k]) * static_cast<double>(n)
                                    + interferencePhase[k]);
            return value;
        };

        // 2000 delay periods at r = 0.98 leaves 0.98^2000 = 2.9e-18 of the start-up transient, so
        // what is measured afterwards is the steady state and nothing else. The design's "5*D
        // samples" is not enough: 0.98^5 is 0.90, which is 90 % of the transient still present.
        constexpr std::size_t mainsSettleSamples = 2000 * delayLength;
        for (std::size_t n = 0; n < mainsSettleSamples; ++n)
            filter.filter(trace(n));

        std::vector<double> output(windowSamples);
        for (std::size_t i = 0; i < windowSamples; ++i)
            output[i] = filter.filter(trace(mainsSettleSamples + i));

        const auto amplitudeAt = [&](double frequencyHz) {
            const double w = radiansPerSampleAt(frequencyHz);
            std::complex<double> sum(0.0, 0.0);
            for (std::size_t i = 0; i < windowSamples; ++i) {
                const double phase = w * static_cast<double>(mainsSettleSamples + i);
                sum += output[i] * std::complex<double>(std::cos(phase), -std::sin(phase));
            }
            return sum * (2.0 / static_cast<double>(windowSamples));
        };

        for (std::size_t k = 0; k < 4; ++k) {
            failed |= checkClose(std::abs(amplitudeAt(interferenceHz[k])), 0.0,
                                 1e-9 * interferenceAmplitude[k],
                                 "the " + atFullPrecision(interferenceHz[k]) + " Hz component is gone");
        }
        // The signal survives with exactly the attenuation the golden grid gives for this design at
        // 5 Hz, which is 0.99952 rather than 1: a comb this narrow still has a skirt at DC.
        failed |= checkClose(std::abs(amplitudeAt(signalHz)),
                             signalAmplitude * goldens::comb2Magnitude[1], 1e-9,
                             "and the 5 Hz signal survives at the golden gain");

        // The whole residual against the analytic steady-state output, which is the design's own
        // statement of the case.
        double sumOfSquares{ 0.0 };
        const std::complex<double> signalResponse = closedForm(p, signalHz);
        for (std::size_t i = 0; i < windowSamples; ++i) {
            const double phase = radiansPerSampleAt(signalHz)
                                 * static_cast<double>(mainsSettleSamples + i);
            const double wanted = signalAmplitude * std::abs(signalResponse)
                                  * std::sin(phase + std::arg(signalResponse));
            sumOfSquares += (output[i] - wanted) * (output[i] - wanted);
        }
        const double residualRms = std::sqrt(sumOfSquares / static_cast<double>(windowSamples));
        failed |= checkClose(residualRms, 0.0, 1e-6 * interferenceAmplitude[0],
                             "and the residual RMS is below 1e-6 of the interference");
        return failed ? 1 : 0;
    }

    int runRejectsNonIntegerDelay() {
        bool failed{ false };
        // The case the header exists for: 60 Hz mains on a 1000 Hz recording is 16.667 samples, and
        // silently rounding it to 17 would put the nulls at 58.82 Hz and its harmonics instead.
        Comb::Parameters p;
        p.sampleRateHz = 1000.0;
        p.fundamentalHz = 60.0;
        failed |= checkThrows([&] { Comb bad(p); }, "16.6667",
                              "60 Hz at 1000 Hz is rejected, naming the ratio");
        failed |= checkThrows([&] { Comb bad(p); }, "58.8235",
                              "and naming the nearest exact fundamental");
        failed |= checkThrows([&] { Comb bad(p); }, "harmonicNotchBank()",
                              "and pointing at harmonicNotchBank");
        failed |= checkThrows([&] { Comb bad(p); }, "AdaptiveLineCanceller()",
                              "and at AdaptiveLineCanceller");

        // The tolerance admits a ratio written as a rounded decimal and nothing wider.
        Comb::Parameters nearlyExact;
        nearlyExact.sampleRateHz = 2000.0;
        nearlyExact.fundamentalHz = 50.000000000001;
        Comb accepted(nearlyExact);
        failed |= check(accepted.getDelaySamples() == delayLength,
                        "a fundamental within integerDelayTolerance is accepted");

        // Six significant digits of 39.9999999999992 are "40", so the ratio on its own leaves the
        // message reading "must be an integer ... gives 40". The deviation is the number the
        // tolerance is compared against and it never degenerates, so it is what this asserts.
        Comb::Parameters justOutside = nearlyExact;
        justOutside.integerDelayTolerance = 0.0;
        failed |= checkThrows([&] { Comb bad(justOutside); }, "off a whole number by 8.0291",
                              "a zero tolerance rejects the same value, naming the deviation");
        failed |= checkThrows([&] { Comb bad(justOutside); }, "integerDelayTolerance=0",
                              "and the tolerance it was measured against");
        return failed ? 1 : 0;
    }

    int runRejectsFeedbackOutOfRange() {
        bool failed{ false };
        Comb::Parameters p;
        p.fundamentalHz = fundamentalHz;
        p.sampleRateHz = sampleRateHz;

        p.feedback = 1.0;
        failed |= checkThrows([&] { Comb bad(p); }, "feedback=1",
                              "r = 1 is rejected: the pole would sit on the unit circle");
        p.feedback = -0.1;
        failed |= checkThrows([&] { Comb bad(p); }, "feedback=-0.1", "r = -0.1 is rejected");
        p.feedback = std::numeric_limits<double>::quiet_NaN();
        failed |= checkThrows([&] { Comb bad(p); }, "0 <= feedback < 1", "and a NaN r is rejected");

        // Validated for the feedforward form too, where r is not used.
        p.feedback = 1.5;
        p.form = Comb::Form::Feedforward;
        failed |= checkThrows([&] { Comb bad(p); }, "feedback=1.5",
                              "and the feedforward form rejects it as well");

        p.feedback = 0.0;
        p.form = Comb::Form::Feedback;
        Comb noFeedback(p);
        failed |= checkClose(noFeedback.getPoleRadius(), 0.0, 0.0, "while r = 0 is accepted");
        return failed ? 1 : 0;
    }

    int runRejectsBadDesign() {
        bool failed{ false };
        Comb::Parameters p;
        p.fundamentalHz = fundamentalHz;
        p.sampleRateHz = sampleRateHz;

        Comb::Parameters atNyquist = p;
        atNyquist.fundamentalHz = 1000.0;
        failed |= checkThrows([&] { Comb bad(atNyquist); }, "below Nyquist",
                              "a fundamental at Nyquist is rejected");
        failed |= checkThrows([&] { Comb bad(atNyquist); }, "fundamentalHz=1000",
                              "and the message names it");

        Comb::Parameters aboveNyquist = p;
        aboveNyquist.fundamentalHz = 1500.0;
        failed |= checkThrows([&] { Comb bad(aboveNyquist); }, "below Nyquist",
                              "and so is one above it");

        Comb::Parameters zeroFundamental = p;
        zeroFundamental.fundamentalHz = 0.0;
        failed |= checkThrows([&] { Comb bad(zeroFundamental); }, "fundamentalHz=0",
                              "a zero fundamental is rejected");

        Comb::Parameters badRate = p;
        badRate.sampleRateHz = -2000.0;
        failed |= checkThrows([&] { Comb bad(badRate); }, "sampleRateHz=-2000",
                              "a negative sample rate is rejected");

        Comb::Parameters infiniteRate = p;
        infiniteRate.sampleRateHz = std::numeric_limits<double>::infinity();
        failed |= checkThrows([&] { Comb bad(infiniteRate); }, "sampleRateHz must be finite",
                              "and an infinite one is rejected");

        // fundamentalHz only has to be positive and below Nyquist, so fs/f0 can be 1e303. The
        // cast to std::size_t is undefined for a double that large and std::vector would answer
        // with a std::length_error, which is not the exception the contract promises, so the delay
        // length is bounded and the caller still gets an invalid_argument naming the value.
        Comb::Parameters tinyFundamental = p;
        tinyFundamental.fundamentalHz = 1e-300;
        failed |= checkThrows([&] { Comb bad(tinyFundamental); }, "more than the supported 10000000",
                              "a fundamental that asks for an unrepresentable delay line is rejected");
        failed |= checkThrows([&] { Comb bad(tinyFundamental); }, "fundamentalHz=1e-300",
                              "and the message names it");

        // Twenty million samples: representable, and still refused rather than quietly allocating
        // 320 MB of delay line.
        Comb::Parameters hugeDelay = p;
        hugeDelay.fundamentalHz = 1e-4;
        failed |= checkThrows([&] { Comb bad(hugeDelay); }, "asks for a delay line of 2e+07 samples",
                              "and so is one twice the supported maximum");

        // The largest delay the class does accept is built and not refused, so the bound is a bound
        // and not a ban: 2000 Hz over 0.0002 Hz is exactly ten million samples.
        Comb::Parameters atTheLimit = p;
        atTheLimit.fundamentalHz = 0.0002;
        Comb largest(atTheLimit);
        failed |= check(largest.getDelaySamples() == 10000000,
                        "while the supported maximum itself is accepted");

        Comb::Parameters badTolerance = p;
        badTolerance.integerDelayTolerance = -1e-9;
        failed |= checkThrows([&] { Comb bad(badTolerance); }, "integerDelayTolerance=-1",
                              "a negative tolerance is rejected");

        // A failed setParameters leaves the filter describing the design it already had.
        Comb filter(p);
        try {
            filter.setParameters(atNyquist);
        } catch (const std::invalid_argument&) {
        }
        failed |= check(filter.getDelaySamples() == delayLength,
                        "and a rejected setParameters leaves the previous design in place");

        // The free helpers reject the same way.
        failed |= checkThrows([] { (void)combBandwidthFromFeedback(-50.0, 0.9); }, "fundamentalHz=-50",
                              "combBandwidthFromFeedback names a bad fundamental");
        failed |= checkThrows([] { (void)combBandwidthFromFeedback(50.0, 1.0); }, "feedback=1",
                              "and a bad feedback");
        failed |= checkThrows([] { (void)combFeedbackFromBandwidth(50.0, 0.0); }, "bandwidthHz=0",
                              "combFeedbackFromBandwidth names a zero bandwidth");
        failed |= checkThrows([] { (void)combFeedbackFromBandwidth(50.0, 20.0); },
                              "below fundamentalHz/pi",
                              "and refuses a width the narrow-comb formula cannot describe");
        return failed ? 1 : 0;
    }

    int runHoldsLastOutputOnNonFiniteInput() {
        bool failed{ false };
        Comb::Parameters p;
        p.fundamentalHz = fundamentalHz;
        p.sampleRateHz = sampleRateHz;
        p.feedback = 0.98;

        // The reference run, with no dropout at all.
        constexpr std::size_t length = 500;
        std::vector<double> clean(length);
        {
            Comb reference(p);
            for (std::size_t n = 0; n < length; ++n)
                clean[n] = reference.filter(std::sin(radiansPerSampleAt(7.0) * static_cast<double>(n)));
        }

        Comb filter(p);
        double heldOutput{ 0.0 };
        double worst{ 0.0 };
        for (std::size_t n = 0; n < length; ++n) {
            const double sample = std::sin(radiansPerSampleAt(7.0) * static_cast<double>(n));
            // Three dropouts, offered between the good samples rather than instead of them, so that
            // the good stream is unchanged and can be compared sample for sample.
            if (n == 100 || n == 101 || n == 300) {
                const double bad = (n == 300) ? std::numeric_limits<double>::infinity()
                                              : std::numeric_limits<double>::quiet_NaN();
                heldOutput = filter.filter(bad);
                failed |= check(!filter.isLastInputFinite(),
                                "isLastInputFinite is false after the dropout at " + std::to_string(n));
                // Good samples 0..n-1 have been through the filter and the dropouts have changed
                // nothing, so the held value is the reference run's sample n-1.
                failed |= checkClose(heldOutput, clean[n - 1], 0.0,
                                     "and the held output is the last valid one");
            }
            const double got = filter.filter(sample);
            worst = std::max(worst, std::abs(got - clean[n]));
        }
        failed |= checkClose(worst, 0.0, 0.0,
                             "and the stream is bit for bit what it would have been without them");
        failed |= check(filter.isLastInputFinite(), "and the flag is true again after a good sample");
        return failed ? 1 : 0;
    }

    int runProcessDoesNotResetState() {
        bool failed{ false };
        Comb::Parameters p;
        p.fundamentalHz = fundamentalHz;
        p.sampleRateHz = sampleRateHz;
        p.feedback = 0.98;

        constexpr std::size_t length = 512;
        std::vector<double> input(length);
        for (std::size_t n = 0; n < length; ++n)
            input[n] = std::sin(radiansPerSampleAt(23.0) * static_cast<double>(n))
                       + 0.5 * std::sin(radiansPerSampleAt(50.0) * static_cast<double>(n));

        std::vector<double> oneCall(length);
        Comb whole(p);
        whole.process(std::span<const double>(input), std::span<double>(oneCall));

        // The same signal in blocks that do not divide the delay length, so a state reset or an
        // index that did not survive the call boundary shows up.
        std::vector<double> inBlocks(length);
        Comb blocked(p);
        for (std::size_t start = 0; start < length; start += 37) {
            const std::size_t count = std::min<std::size_t>(37, length - start);
            blocked.process(std::span<const double>(input.data() + start, count),
                            std::span<double>(inBlocks.data() + start, count));
        }
        double worst{ 0.0 };
        for (std::size_t n = 0; n < length; ++n)
            worst = std::max(worst, std::abs(oneCall[n] - inBlocks[n]));
        failed |= checkClose(worst, 0.0, 0.0, "blocks of 37 give bit-identical samples to one call");

        // And sample by sample, which is what a real-time caller does.
        std::vector<double> oneAtATime(length);
        Comb streamed(p);
        for (std::size_t n = 0; n < length; ++n)
            oneAtATime[n] = streamed.filter(input[n]);
        worst = 0.0;
        for (std::size_t n = 0; n < length; ++n)
            worst = std::max(worst, std::abs(oneCall[n] - oneAtATime[n]));
        failed |= checkClose(worst, 0.0, 0.0, "and so does filter() one sample at a time");
        return failed ? 1 : 0;
    }

    int runProcessIsInPlaceSafe() {
        bool failed{ false };
        Comb::Parameters p;
        p.fundamentalHz = fundamentalHz;
        p.sampleRateHz = sampleRateHz;
        p.feedback = 0.95;

        constexpr std::size_t length = 256;
        std::vector<double> input(length);
        for (std::size_t n = 0; n < length; ++n)
            input[n] = std::sin(radiansPerSampleAt(11.0) * static_cast<double>(n));

        std::vector<double> separate(length);
        Comb reference(p);
        reference.process(std::span<const double>(input), std::span<double>(separate));

        std::vector<double> inPlace = input;
        Comb filter(p);
        filter.process(std::span<double>(inPlace));
        double worst{ 0.0 };
        for (std::size_t n = 0; n < length; ++n)
            worst = std::max(worst, std::abs(separate[n] - inPlace[n]));
        failed |= checkClose(worst, 0.0, 0.0, "filtering in place gives the same samples");
        return failed ? 1 : 0;
    }

    int runFloatAgreesWithDouble() {
        bool failed{ false };
        CombFilter<double>::Parameters wide;
        wide.fundamentalHz = fundamentalHz;
        wide.sampleRateHz = sampleRateHz;
        wide.feedback = 0.98;

        CombFilter<float>::Parameters narrow;
        narrow.fundamentalHz = fundamentalHz;
        narrow.sampleRateHz = sampleRateHz;
        narrow.feedback = 0.98;

        CombFilter<double> wideFilter(wide);
        CombFilter<float> narrowFilter(narrow);
        failed |= check(narrowFilter.getDelaySamples() == delayLength,
                        "the float comb has the same delay line");

        // Amplitude 1 signals, so an absolute tolerance is also a relative one. The measured worst
        // divergence over 20000 samples is printed below; float carries about seven digits, and a
        // pole at 0.9995 per sample neither amplifies nor suppresses that.
        double worst{ 0.0 };
        for (std::size_t n = 0; n < 20000; ++n) {
            const double sample = std::sin(radiansPerSampleAt(7.0) * static_cast<double>(n))
                                  + 0.7 * std::sin(radiansPerSampleAt(50.0) * static_cast<double>(n));
            const double wideValue = wideFilter.filter(sample);
            const double narrowValue = static_cast<double>(narrowFilter.filter(static_cast<float>(sample)));
            worst = std::max(worst, std::abs(wideValue - narrowValue));
        }
        failed |= checkClose(worst, 0.0, 1e-5, "and tracks the double comb over 20000 samples");

        // The float design's own response, against the same numpy golden the double one is checked
        // against: getResponseAt is evaluated in double whatever the sample type, so the only error
        // left is the narrowing of the two coefficients.
        double worstResponse{ 0.0 };
        for (std::size_t i = 0; i < goldens::combGridPointCount; ++i) {
            const double got =
                std::abs(narrowFilter.getResponseAt(radiansPerSampleAt(goldens::combGridHz[i])));
            worstResponse = std::max(worstResponse, std::abs(got - goldens::comb2Magnitude[i]));
        }
        failed |= checkClose(worstResponse, 0.0, 1e-6, "and its response matches the golden");

        // Set-up throws for float exactly as it does for double.
        CombFilter<float>::Parameters bad = narrow;
        bad.sampleRateHz = 1000.0;
        bad.fundamentalHz = 60.0;
        failed |= checkThrows([&] { CombFilter<float> rejected(bad); }, "58.8235",
                              "and the float set-up rejects a non-integer delay the same way");
        return failed ? 1 : 0;
    }

    int runStreamsBothTypes() {
        bool failed{ false };
        Comb::Parameters p;
        p.fundamentalHz = fundamentalHz;
        p.sampleRateHz = sampleRateHz;
        p.feedback = 0.98;
        Comb filter(p);

        std::ostringstream stream;
        stream << filter;
        const std::string text = stream.str();
        failed |= check(text.find("CombFilter feedback notching") != std::string::npos,
                        "operator<< names the form and the response");
        failed |= check(text.find("delaySamples=40") != std::string::npos, "and the delay length");
        failed |= check(text.find("poleRadius=") != std::string::npos, "and the pole radius");
        failed |= check(text.find("lastInputFinite=true") != std::string::npos,
                        "and the non-finite flag");
        filter.filter(std::numeric_limits<double>::quiet_NaN());
        std::ostringstream afterBadSample;
        afterBadSample << filter;
        failed |= check(afterBadSample.str().find("lastInputFinite=false") != std::string::npos,
                        "which turns false after a NaN");

        // float has its own specialisation of operator<<, and nothing else here instantiates it.
        CombFilter<float>::Parameters narrow;
        narrow.fundamentalHz = fundamentalHz;
        narrow.sampleRateHz = sampleRateHz;
        narrow.form = CombFilter<float>::Form::Feedforward;
        narrow.response = CombFilter<float>::Response::Peaking;
        std::ostringstream floatStream;
        floatStream << CombFilter<float>(narrow);
        failed |= check(floatStream.str().find("CombFilter feedforward peaking") != std::string::npos,
                        "and the float comb streams its own form");
        return failed ? 1 : 0;
    }

    // The sample loop and every observer are noexcept, and set-up is not: a filter whose filter()
    // could throw cannot be called from a control thread, and one whose setParameters could not
    // would have nowhere to report a bad design. Compile-time, so this case is the check that they
    // were compiled at all, plus the run-time statement that a default-constructed comb is usable.
    static_assert(noexcept(std::declval<Comb&>().filter(0.0)));
    static_assert(noexcept(std::declval<Comb&>().process(std::span<const double>(),
                                                         std::span<double>())));
    static_assert(noexcept(std::declval<Comb&>().process(std::span<double>())));
    static_assert(noexcept(std::declval<Comb&>().resetState()));
    static_assert(noexcept(std::declval<Comb&>().resetState(1.0)));
    static_assert(noexcept(std::declval<const Comb&>().getParameters()));
    static_assert(noexcept(std::declval<const Comb&>().getDelaySamples()));
    static_assert(noexcept(std::declval<const Comb&>().getSampleRateHz()));
    static_assert(noexcept(std::declval<const Comb&>().getNotchBandwidthHz()));
    static_assert(noexcept(std::declval<const Comb&>().getPoleRadius()));
    static_assert(noexcept(std::declval<const Comb&>().isLastInputFinite()));
    static_assert(noexcept(std::declval<const Comb&>().getResponseAt(0.0)));
    static_assert(!noexcept(std::declval<Comb&>().setParameters(Comb::Parameters{})));
    static_assert(noexcept(std::declval<CombFilter<float>&>().filter(0.0f)));
    static_assert(noexcept(std::declval<const CombFilter<float>&>().getResponseAt(0.0)));
    static_assert(!noexcept(std::declval<CombFilter<float>&>().setParameters(
        CombFilter<float>::Parameters{})));

    int runDefaultFilterIsUsable() {
        bool failed{ false };
        // Unlike SosFilter there is no "no design yet" state: a default-constructed comb is the
        // filter the default Parameters describe, so filter() is usable before setParameters is
        // ever called.
        Comb filter;
        failed |= check(filter.getDelaySamples() == delayLength,
                        "a default-constructed comb already has its delay line");
        failed |= checkClose(filter.getParameters().fundamentalHz, 50.0, 0.0,
                             "and the default fundamental is 50 Hz");
        failed |= checkClose(std::abs(filter.getResponseAt(0.0)), 0.0, 0.0,
                             "and it is the notching design, with a null at DC");

        // 100000 samples through the loop the static_asserts above cover, ending where the closed
        // form says it should: the delay line is sized once and the filter keeps working.
        const std::size_t before = filter.getDelaySamples();
        const double w = radiansPerSampleAt(25.0);
        double last{ 0.0 };
        for (std::size_t n = 0; n < 100000; ++n)
            last = filter.filter(std::sin(w * static_cast<double>(n)));
        failed |= check(filter.getDelaySamples() == before,
                        "and it is still 40 samples after 100000 calls");
        const std::complex<double> response = filter.getResponseAt(w);
        failed |= checkClose(last,
                             std::abs(response) * std::sin(w * 99999.0 + std::arg(response)), 1e-12,
                             "with the last sample on the closed-form steady state");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "responseMatchesClosedForm", &runResponseMatchesClosedForm },
        { "measuredResponseMatchesClosedForm", &runMeasuredResponseMatchesClosedForm },
        { "notchingFeedbackKillsHarmonics", &runNotchingFeedbackKillsHarmonics },
        { "peakingPassesHarmonics", &runPeakingPassesHarmonics },
        { "notchBandwidthMatchesFormula", &runNotchBandwidthMatchesFormula },
        { "feedforwardIsLinearPhase", &runFeedforwardIsLinearPhase },
        { "notchingRemovesDc", &runNotchingRemovesDc },
        { "poleRadiusIsStable", &runPoleRadiusIsStable },
        { "cancelsSyntheticMains", &runCancelsSyntheticMains },
        { "rejectsNonIntegerDelay", &runRejectsNonIntegerDelay },
        { "rejectsFeedbackOutOfRange", &runRejectsFeedbackOutOfRange },
        { "rejectsBadDesign", &runRejectsBadDesign },
        { "holdsLastOutputOnNonFiniteInput", &runHoldsLastOutputOnNonFiniteInput },
        { "processDoesNotResetState", &runProcessDoesNotResetState },
        { "processIsInPlaceSafe", &runProcessIsInPlaceSafe },
        { "floatAgreesWithDouble", &runFloatAgreesWithDouble },
        { "streamsBothTypes", &runStreamsBothTypes },
        { "defaultFilterIsUsable", &runDefaultFilterIsUsable },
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
