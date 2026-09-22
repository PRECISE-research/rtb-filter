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

// Widrow's adaptive line canceller.
//
// The oracle for the passband is the closed form the class documents,
//
//     H(z) = (z^2 - 2 z cos w0 + 1) / (z^2 - 2(1-mu) z cos w0 + (1 - 2 mu)),
//
// evaluated in the golden generator and committed to support/goldens/Adaptive.h. Nothing here
// compares the canceller against a stored run of the canceller, which would assert only that it is
// deterministic. What is measured instead is the gain of the real object: it is driven with a sine
// at a known frequency, left to converge, and the amplitude and phase of its output are recovered
// by least squares. That number is then the thing compared with the closed form.
//
// Everything else is an identity that holds for any correct implementation: interference at the
// tuned frequency leaves the output, the two bandwidth helpers invert each other, the weights carry
// the amplitude and phase that were injected, and a block call produces the same samples as the
// sample loop.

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

#include "rtb/Filter/AdaptiveLineCanceller.h"
#include "support/Check.h"
#include "support/Signals.h"
#include "support/goldens/Adaptive.h"

using namespace rtb::filter;
using namespace rtb::test;

// Explicit instantiation compiles every member for both sample types, including the ones no case
// below happens to call. A class template only compiles what somebody instantiates, which is how a
// member can be wrong for years and still build.
template class rtb::filter::AdaptiveLineCanceller<double>;
template class rtb::filter::AdaptiveLineCanceller<float>;

namespace {

    // The sample loop is noexcept and so is every observer: that is the half of the contract the
    // compiler can check, and it is checked for both sample types because a body that only compiles
    // for double would otherwise go unnoticed until a consumer instantiated float.
    template <typename T>
    constexpr bool sampleLoopIsNoexcept() {
        using Canceller = AdaptiveLineCanceller<T>;
        return noexcept(std::declval<Canceller&>().filter(T{}))
               && noexcept(std::declval<Canceller&>().process(std::span<const T>{}, std::span<T>{}))
               && noexcept(std::declval<Canceller&>().process(std::span<T>{}))
               && noexcept(std::declval<Canceller&>().resetState())
               && noexcept(std::declval<const Canceller&>().getParameters())
               && noexcept(std::declval<const Canceller&>().getWeights())
               && noexcept(std::declval<const Canceller&>().getInterferenceEstimate())
               && noexcept(std::declval<const Canceller&>().getHarmonicAmplitude(std::size_t{ 1 }))
               && noexcept(std::declval<const Canceller&>().getHarmonicPhase(std::size_t{ 1 }))
               && noexcept(std::declval<const Canceller&>().getPhase())
               && noexcept(std::declval<const Canceller&>().isLastInputFinite());
    }

    static_assert(sampleLoopIsNoexcept<double>(), "the double sample loop is not noexcept");
    static_assert(sampleLoopIsNoexcept<float>(), "the float sample loop is not noexcept");

    // Set-up, by contrast, is allowed to throw and to allocate, so it must NOT be noexcept. Asserted
    // rather than assumed: a setParameters that quietly became noexcept would turn every rejection
    // below into a call to std::terminate.
    static_assert(!noexcept(std::declval<AdaptiveLineCanceller<double>&>().setParameters(
                      AdaptiveLineCanceller<double>::Parameters{})),
                  "setParameters validates and throws, so it cannot be noexcept");

    constexpr double sqrtHalf = 0.70710678118654752440;

    [[nodiscard]] AdaptiveLineCanceller<double>::Parameters oneHarmonic(double stepSize,
                                                                       double fundamentalHz,
                                                                       double sampleRateHz) {
        AdaptiveLineCanceller<double>::Parameters p;
        p.fundamentalHz = fundamentalHz;
        p.sampleRateHz = sampleRateHz;
        p.harmonics = 1;
        p.stepSize = stepSize;
        p.leakage = 0.0;
        return p;
    }

    // The transient of the equivalent notch decays like its pole radius, sqrt(|1 - 2 mu|), so the
    // number of samples to wait is proportional to 1/mu. Twenty-five time constants leaves 1.4e-11
    // of it, which is below the round-off the measurement is being compared at. The floor is there
    // for large mu, where a handful of time constants is a handful of samples and the least-squares
    // window would then be shorter than one period of the slowest drive.
    [[nodiscard]] std::size_t settleSamples(double stepSize) {
        return std::max<std::size_t>(20000, static_cast<std::size_t>(25.0 / stepSize));
    }

    // Drives a real canceller with sin(2 pi driveHz n / fs) from rest and returns the complex gain
    // of its output at driveHz, recovered by least squares over the last fitCount samples. The
    // normal equations are solved in closed form rather than by any matrix machinery: the design
    // matrix has two columns.
    //
    // The absolute sample index is used in the basis, not an index into the window, so the recovered
    // phase is referred to the same time origin as the drive and can be compared with arg H.
    [[nodiscard]] std::complex<double> measureGain(const AdaptiveLineCanceller<double>::Parameters& p,
                                                   double driveHz, std::size_t settleCount,
                                                   std::size_t fitCount) {
        AdaptiveLineCanceller<double> canceller(p);
        const double driveRadiansPerSample = 2.0 * std::numbers::pi * driveHz / p.sampleRateHz;

        double cosineCosine{ 0.0 }, cosineSine{ 0.0 }, sineSine{ 0.0 };
        double cosineOutput{ 0.0 }, sineOutput{ 0.0 };
        for (std::size_t n = 0; n < settleCount + fitCount; ++n) {
            const double angle = driveRadiansPerSample * static_cast<double>(n);
            const double output = canceller.filter(std::sin(angle));
            if (n < settleCount)
                continue;
            const double cosine = std::cos(angle);
            const double sine = std::sin(angle);
            cosineCosine += cosine * cosine;
            cosineSine += cosine * sine;
            sineSine += sine * sine;
            cosineOutput += cosine * output;
            sineOutput += sine * output;
        }
        const double determinant = cosineCosine * sineSine - cosineSine * cosineSine;
        const double cosineWeight = (cosineOutput * sineSine - sineOutput * cosineSine) / determinant;
        const double sineWeight = (sineOutput * cosineCosine - cosineOutput * cosineSine) / determinant;
        // The drive is a sine, so the in-phase part is the sine coefficient and the quadrature part
        // is the cosine one.
        return std::complex<double>(sineWeight, cosineWeight);
    }

    // The frequency in [low, high] at which the measured gain crosses 1/sqrt(2), by bisection.
    // Thirty halvings of a bracket narrower than the sample rate leave well under a micro-hertz,
    // which is four orders below the tolerance any caller of this is asserting at.
    [[nodiscard]] double findMinusThreeDbEdge(const AdaptiveLineCanceller<double>::Parameters& p,
                                              double low, double high, std::size_t settleCount,
                                              std::size_t fitCount) {
        for (std::size_t iteration = 0; iteration < 30; ++iteration) {
            const double middle = 0.5 * (low + high);
            if (std::abs(measureGain(p, middle, settleCount, fitCount)) > sqrtHalf)
                low = middle;
            else
                high = middle;
        }
        return 0.5 * (low + high);
    }

    // The amplitude of the component of `samples` at frequencyHz, by the same least-squares fit.
    [[nodiscard]] double amplitudeAt(std::span<const double> samples, std::size_t firstIndex,
                                     double frequencyHz, double sampleRateHz) {
        const double radiansPerSample = 2.0 * std::numbers::pi * frequencyHz / sampleRateHz;
        double cosineCosine{ 0.0 }, cosineSine{ 0.0 }, sineSine{ 0.0 };
        double cosineValue{ 0.0 }, sineValue{ 0.0 };
        for (std::size_t n = firstIndex; n < samples.size(); ++n) {
            const double angle = radiansPerSample * static_cast<double>(n);
            const double cosine = std::cos(angle);
            const double sine = std::sin(angle);
            cosineCosine += cosine * cosine;
            cosineSine += cosine * sine;
            sineSine += sine * sine;
            cosineValue += cosine * samples[n];
            sineValue += sine * samples[n];
        }
        const double determinant = cosineCosine * sineSine - cosineSine * cosineSine;
        const double cosineWeight = (cosineValue * sineSine - sineValue * cosineSine) / determinant;
        const double sineWeight = (sineValue * cosineCosine - cosineValue * cosineSine) / determinant;
        return std::hypot(cosineWeight, sineWeight);
    }

    [[nodiscard]] double rootMeanSquare(std::span<const double> samples, std::size_t firstIndex) {
        double sum{ 0.0 };
        for (std::size_t n = firstIndex; n < samples.size(); ++n)
            sum += samples[n] * samples[n];
        return std::sqrt(sum / static_cast<double>(samples.size() - firstIndex));
    }

    // -------------------------------------------------------------------------------------------

    int runMatchesEquivalentNotch() {
        bool failed{ false };
        // Measured worst departure of the recovered gain from the closed form, over all three
        // golden step sizes and all eight frequencies: 1.4e-13 in magnitude and 4.6e-14 in phase,
        // reproduced in numpy with the same settle and fit lengths. The tolerances are three orders
        // above that, which still leaves them nine orders below the 1e-4 the design asked for -- the
        // one-harmonic canceller is not an approximation of this notch, it is this notch.
        constexpr double magnitudeTolerance = 1e-10;
        constexpr double phaseTolerance = 1e-9;
        // At the fundamental the gain is zero and its argument is whatever the round-off says, so
        // the phase is asserted only where there is a phasor to have one.
        constexpr double phaseIsMeaningfulAbove = 0.01;

        double worstMagnitude{ 0.0 }, worstPhase{ 0.0 };
        for (std::size_t index = 0; index < goldens::lineCancellerCaseCount; ++index) {
            const goldens::LineCancellerCase& golden = goldens::lineCancellerCases[index];
            const AdaptiveLineCanceller<double>::Parameters p =
                oneHarmonic(golden.stepSize, golden.fundamentalHz, golden.sampleRateHz);
            const std::size_t settleCount = settleSamples(golden.stepSize);
            for (std::size_t point = 0; point < golden.pointCount; ++point) {
                const double driveHz = golden.frequencyHz[point];
                const std::complex<double> gain = measureGain(p, driveHz, settleCount, 20000);
                const std::string where = "stepSize=" + atFullPrecision(golden.stepSize) + " at "
                                          + atFullPrecision(driveHz) + " Hz";
                failed |= checkClose(std::abs(gain), golden.magnitude[point], magnitudeTolerance,
                                     "gain magnitude, " + where);
                worstMagnitude = std::max(worstMagnitude, std::abs(std::abs(gain) - golden.magnitude[point]));
                if (golden.magnitude[point] > phaseIsMeaningfulAbove) {
                    failed |= checkClose(std::arg(gain), golden.phaseRad[point], phaseTolerance,
                                         "gain phase, " + where);
                    worstPhase = std::max(worstPhase, std::abs(std::arg(gain) - golden.phaseRad[point]));
                }
            }
        }
        std::cout << "\tworst departure from the closed form: magnitude " << atFullPrecision(worstMagnitude)
                  << ", phase " << atFullPrecision(worstPhase) << " rad" << std::endl;
        return failed ? 1 : 0;
    }

    int runBandwidthMatchesFormula() {
        bool failed{ false };
        constexpr double sampleRateHz = 2000.0;
        constexpr double fundamentalHz = 50.0;

        // The two helpers are each other's inverse exactly, not approximately: one multiplies by
        // pi/fs and the other divides by it.
        for (double stepSize : { 1e-4, 1e-3, 1e-2, 0.5, 0.9 }) {
            const double bandwidthHz = lineCancellerBandwidth(stepSize, sampleRateHz);
            failed |= checkCloseRel(lineCancellerStepFromBandwidth(bandwidthHz, sampleRateHz), stepSize,
                                    1e-15, "the two bandwidth helpers invert each other at stepSize="
                                               + atFullPrecision(stepSize));
        }

        // The formula the helpers implement is also the one the golden generator wrote down, which
        // pins it against something outside this file.
        for (std::size_t index = 0; index < goldens::lineCancellerCaseCount; ++index) {
            const goldens::LineCancellerCase& golden = goldens::lineCancellerCases[index];
            failed |= checkCloseRel(lineCancellerBandwidth(golden.stepSize, golden.sampleRateHz),
                                    golden.bandwidthHz, 1e-15,
                                    "lineCancellerBandwidth agrees with the golden at stepSize="
                                        + atFullPrecision(golden.stepSize));
        }

        // The real filter's own -3 dB width, found by bisecting its measured gain. mu*fs/pi is the
        // small-mu limit of that width and is always a little wide: measured 0.05 % at mu = 5e-4,
        // 0.10 % at 1e-3, 0.20 % at 2e-3 and 0.50 % at 5e-3.
        double previousDeparture{ 0.0 };
        for (double stepSize : { 5e-4, 1e-3, 2e-3, 5e-3 }) {
            const AdaptiveLineCanceller<double>::Parameters p =
                oneHarmonic(stepSize, fundamentalHz, sampleRateHz);
            const std::size_t settleCount = settleSamples(stepSize);
            const double formulaHz = lineCancellerBandwidth(stepSize, sampleRateHz);
            const double lowerHz = findMinusThreeDbEdge(p, 0.5, fundamentalHz - 1e-9, settleCount, 8000);
            const double upperHz =
                findMinusThreeDbEdge(p, 0.5 * sampleRateHz - 0.5, fundamentalHz + 1e-9, settleCount, 8000);
            const double measuredHz = upperHz - lowerHz;
            failed |= checkCloseRel(measuredHz, formulaHz, 0.01,
                                    "the measured -3 dB width is mu*fs/pi within 1 % at stepSize="
                                        + atFullPrecision(stepSize));
            const double departure = (formulaHz - measuredHz) / formulaHz;
            std::cout << "\t  stepSize=" << atFullPrecision(stepSize) << " edges "
                      << atFullPrecision(lowerHz) << " .. " << atFullPrecision(upperHz)
                      << " width " << atFullPrecision(measuredHz) << " formula "
                      << atFullPrecision(formulaHz) << " departure "
                      << atFullPrecision(100.0 * departure) << " %" << std::endl;
            failed |= check(departure > previousDeparture,
                            "and the formula grows steadily wider than the truth as mu grows");
            previousDeparture = departure;
        }

        // Stated rather than hidden: at the top of the useful range the first-order formula is
        // several per cent out, so a caller who needs the width to better than that measures it.
        // Measured 4.62 % at mu = 0.05, from the closed form and from the filter alike.
        {
            const double stepSize = 0.05;
            const AdaptiveLineCanceller<double>::Parameters p =
                oneHarmonic(stepSize, fundamentalHz, sampleRateHz);
            const std::size_t settleCount = settleSamples(stepSize);
            const double formulaHz = lineCancellerBandwidth(stepSize, sampleRateHz);
            const double lowerHz = findMinusThreeDbEdge(p, 0.5, fundamentalHz - 1e-9, settleCount, 8000);
            const double upperHz =
                findMinusThreeDbEdge(p, 0.5 * sampleRateHz - 0.5, fundamentalHz + 1e-9, settleCount, 8000);
            const double departure = (formulaHz - (upperHz - lowerHz)) / formulaHz;
            failed |= checkClose(departure, 0.0462, 0.004,
                                 "at stepSize=0.05 the formula overstates the width by 4.6 %");
        }
        return failed ? 1 : 0;
    }

    // The three-harmonic case the class exists for: 50, 100 and 150 Hz on top of a 2 Hz signal.
    struct HarmonicInjection {
        double amplitude;
        double phaseRad;
    };

    constexpr HarmonicInjection injected[]{ { 1.0, 0.3 }, { 0.5, -1.1 }, { 0.25, 2.0 } };
    constexpr double mainsSampleRateHz = 2000.0;
    constexpr double mainsFundamentalHz = 50.0;
    constexpr double signalHz = 2.0;

    [[nodiscard]] AdaptiveLineCanceller<double>::Parameters threeHarmonics(double stepSize) {
        AdaptiveLineCanceller<double>::Parameters p;
        p.fundamentalHz = mainsFundamentalHz;
        p.sampleRateHz = mainsSampleRateHz;
        p.harmonics = 3;
        p.stepSize = stepSize;
        p.leakage = 0.0;
        return p;
    }

    // signal, interference and their sum, sampleCount long.
    void makeMainsCase(std::size_t sampleCount, std::vector<double>& signal,
                       std::vector<double>& interference, std::vector<double>& mixed) {
        signal.assign(sampleCount, 0.0);
        interference.assign(sampleCount, 0.0);
        mixed.assign(sampleCount, 0.0);
        for (std::size_t n = 0; n < sampleCount; ++n) {
            const double time = static_cast<double>(n) / mainsSampleRateHz;
            signal[n] = std::sin(2.0 * std::numbers::pi * signalHz * time);
            for (std::size_t harmonic = 1; harmonic <= 3; ++harmonic) {
                const HarmonicInjection& source = injected[harmonic - 1];
                interference[n] += source.amplitude
                                   * std::cos(2.0 * std::numbers::pi * mainsFundamentalHz
                                                  * static_cast<double>(harmonic) * time
                                              + source.phaseRad);
            }
            mixed[n] = signal[n] + interference[n];
        }
    }

    int runCancelsMultipleHarmonics() {
        bool failed{ false };
        const std::size_t sampleCount = static_cast<std::size_t>(30.0 * mainsSampleRateHz);
        const std::size_t firstMeasured = static_cast<std::size_t>(20.0 * mainsSampleRateHz);
        std::vector<double> signal, interference, mixed;
        makeMainsCase(sampleCount, signal, interference, mixed);

        const AdaptiveLineCanceller<double>::Parameters p = threeHarmonics(0.002);
        AdaptiveLineCanceller<double> canceller(p);
        std::vector<double> output(sampleCount, 0.0);
        canceller.process(std::span<const double>(mixed), std::span<double>(output));

        for (std::size_t harmonic = 1; harmonic <= 3; ++harmonic) {
            const double harmonicHz = mainsFundamentalHz * static_cast<double>(harmonic);
            const double before =
                amplitudeAt(std::span<const double>(mixed), firstMeasured, harmonicHz, mainsSampleRateHz);
            const double after =
                amplitudeAt(std::span<const double>(output), firstMeasured, harmonicHz, mainsSampleRateHz);
            // The control that the measurement is capable of seeing the interference at all: the
            // same fit on the unfiltered input returns the amplitude that was injected.
            failed |= checkCloseRel(before, injected[harmonic - 1].amplitude, 1e-3,
                                    "the fit finds the injected amplitude at "
                                        + atFullPrecision(harmonicHz) + " Hz before filtering");
            // Measured leftover after 20 s: 2.5e-14, 2.4e-14 and 2.8e-15 of amplitudes 1, 0.5 and
            // 0.25. The tolerance is five orders above that and still eight orders below what a
            // caller would notice.
            failed |= checkClose(after, 0.0, 1e-9,
                                 "and nothing of it survives at " + atFullPrecision(harmonicHz) + " Hz");
        }
        // The signal itself is not what was removed -- and it does not come through untouched
        // either. Everything outside the notch is multiplied by 1/(1 - stepSize*harmonics), the
        // same rank-one term that sets the stability bound, so this is asserted as a value and not
        // hidden inside a one-per-cent band. Measured ratio 1.0060352 against 1.0060362 from the
        // expression, a relative gap of 9.8e-7; at stepSize 0.005 it is 1.0152221 against
        // 1.0152284, a gap of 6.3e-6. That gap is the passband tilt: 2 Hz is not DC.
        const double signalBefore =
            amplitudeAt(std::span<const double>(signal), firstMeasured, signalHz, mainsSampleRateHz);
        const double signalAfter =
            amplitudeAt(std::span<const double>(output), firstMeasured, signalHz, mainsSampleRateHz);
        const double passbandGain = 1.0 / (1.0 - p.stepSize * static_cast<double>(p.harmonics));
        failed |= checkCloseRel(signalAfter / signalBefore, passbandGain, 1e-4,
                                "while the 2 Hz signal comes through lifted by 1/(1 - mu*harmonics)");
        return failed ? 1 : 0;
    }

    int runRecoversAmplitudeAndPhase() {
        bool failed{ false };
        const std::size_t sampleCount = static_cast<std::size_t>(30.0 * mainsSampleRateHz);
        std::vector<double> signal, interference, mixed;
        makeMainsCase(sampleCount, signal, interference, mixed);

        AdaptiveLineCanceller<double> canceller(threeHarmonics(0.002));
        for (double sample : mixed)
            canceller.filter(sample);

        // The weights are a measurement of the interference, which is the second thing this class
        // is good for: a recording's mains amplitude is a quality indicator in its own right.
        // Measured after 30 s at mu = 0.002: amplitudes 1.000975, 0.500134 and 0.249940 against
        // 1, 0.5 and 0.25, phases within 4.1e-4 rad. The weights keep dithering under the 2 Hz
        // signal, so this is 1 % and not 1e-6.
        for (std::size_t harmonic = 1; harmonic <= 3; ++harmonic) {
            const HarmonicInjection& source = injected[harmonic - 1];
            failed |= checkCloseRel(canceller.getHarmonicAmplitude(harmonic), source.amplitude, 0.01,
                                    "harmonic " + std::to_string(harmonic) + " amplitude");
            failed |= checkClose(canceller.getHarmonicPhase(harmonic), source.phaseRad, 0.01,
                                 "harmonic " + std::to_string(harmonic) + " phase");
        }
        // Out of range answers zero rather than reading past the weights or throwing out of a
        // noexcept observer.
        failed |= check(canceller.getHarmonicAmplitude(0) == 0.0, "harmonic 0 is out of range");
        failed |= check(canceller.getHarmonicAmplitude(4) == 0.0, "and so is harmonic 4 of three");
        failed |= check(canceller.getHarmonicPhase(4) == 0.0, "for the phase as well");

        // The weight view is the same numbers in the documented order, [cos_1, sin_1, cos_2, ...].
        const std::span<const double> weights = canceller.getWeights();
        failed |= check(weights.size() == 6, "getWeights is two weights per harmonic");
        for (std::size_t harmonic = 1; harmonic <= 3; ++harmonic) {
            const double cosineWeight = weights[2 * (harmonic - 1)];
            const double sineWeight = weights[2 * (harmonic - 1) + 1];
            failed |= checkCloseRel(std::hypot(cosineWeight, sineWeight),
                                    canceller.getHarmonicAmplitude(harmonic), 1e-15,
                                    "and the pair for harmonic " + std::to_string(harmonic)
                                        + " is the one the amplitude came from");
        }
        return failed ? 1 : 0;
    }

    int runCancelsAnyFundamental() {
        bool failed{ false };
        // The whole reason to choose this over a comb: 49.87 Hz is not a divisor of 2000 Hz, so a
        // comb cannot be built for it at all, and here it costs nothing.
        const std::size_t sampleCount = static_cast<std::size_t>(60.0 * mainsSampleRateHz);
        const std::size_t firstMeasured = static_cast<std::size_t>(30.0 * mainsSampleRateHz);
        for (double fundamentalHz : { 50.0, 49.87, 60.0 }) {
            std::vector<double> mixed(sampleCount, 0.0);
            for (std::size_t n = 0; n < sampleCount; ++n) {
                const double time = static_cast<double>(n) / mainsSampleRateHz;
                mixed[n] = std::sin(2.0 * std::numbers::pi * signalHz * time)
                           + std::cos(2.0 * std::numbers::pi * fundamentalHz * time + 0.7);
            }
            AdaptiveLineCanceller<double> canceller(oneHarmonic(0.002, fundamentalHz, mainsSampleRateHz));
            std::vector<double> output(sampleCount, 0.0);
            canceller.process(std::span<const double>(mixed), std::span<double>(output));

            // Measured leftover at the fundamental, printed above: 4.8e-16 at 50 Hz, 4.7e-14 at
            // 60 Hz and 5.3e-6 at 49.87 Hz. The difference is not the canceller but the fit: over a
            // window that is not a whole number of periods the 2 Hz signal is not orthogonal to the
            // basis and leaks into it.
            const double leftover = amplitudeAt(std::span<const double>(output), firstMeasured,
                                                fundamentalHz, mainsSampleRateHz);
            std::cout << "\t  " << atFullPrecision(fundamentalHz) << " Hz leaves "
                      << atFullPrecision(leftover) << std::endl;
            failed |= checkClose(leftover,
                                 0.0, 1e-3,
                                 "interference at " + atFullPrecision(fundamentalHz) + " Hz is gone");
            failed |= checkCloseRel(canceller.getHarmonicAmplitude(1), 1.0, 0.01,
                                    "and its amplitude was recovered");
        }
        return failed ? 1 : 0;
    }

    int runDriftingFundamentalIsStillCancelled() {
        bool failed{ false };
        // Real mains wanders. The grid holds to roughly +-0.5 Hz, over tens of seconds, and the
        // canceller is tuned to the nominal 50 Hz -- so what has to hold is that a notch chosen
        // wide enough to span the wander still removes the interference, and that one chosen too
        // narrow does not. Both halves are asserted, because only the pair says that the width is
        // what is doing the work.
        const std::size_t sampleCount = static_cast<std::size_t>(60.0 * mainsSampleRateHz);
        const std::size_t firstMeasured = static_cast<std::size_t>(30.0 * mainsSampleRateHz);
        std::vector<double> signal(sampleCount, 0.0), interference(sampleCount, 0.0),
            mixed(sampleCount, 0.0);
        double driftingPhase{ 0.0 };
        for (std::size_t n = 0; n < sampleCount; ++n) {
            const double time = static_cast<double>(n) / mainsSampleRateHz;
            // +-0.5 Hz with a 20 s period: slow next to the canceller's own 1/mu settling, fast
            // next to the length of a recording.
            const double instantaneousHz =
                mainsFundamentalHz + 0.5 * std::sin(2.0 * std::numbers::pi * 0.05 * time);
            signal[n] = std::sin(2.0 * std::numbers::pi * signalHz * time);
            interference[n] = std::cos(driftingPhase);
            mixed[n] = signal[n] + interference[n];
            driftingPhase += 2.0 * std::numbers::pi * instantaneousHz / mainsSampleRateHz;
        }
        const double interferenceRms = rootMeanSquare(std::span<const double>(interference), firstMeasured);
        failed |= checkCloseRel(interferenceRms, sqrtHalf, 1e-3,
                                "the drifting interference is unit amplitude");

        for (double bandwidthHz : { 2.0, 20.0 }) {
            const double stepSize = lineCancellerStepFromBandwidth(bandwidthHz, mainsSampleRateHz);
            AdaptiveLineCanceller<double> canceller(
                oneHarmonic(stepSize, mainsFundamentalHz, mainsSampleRateHz));
            std::vector<double> output(sampleCount, 0.0);
            canceller.process(std::span<const double>(mixed), std::span<double>(output));
            std::vector<double> residual(sampleCount, 0.0);
            for (std::size_t n = 0; n < sampleCount; ++n)
                residual[n] = output[n] - signal[n];
            const double ratio =
                rootMeanSquare(std::span<const double>(residual), firstMeasured) / interferenceRms;
            std::cout << "\t  bandwidth " << atFullPrecision(bandwidthHz) << " Hz (stepSize "
                      << atFullPrecision(stepSize) << "): residual is "
                      << atFullPrecision(100.0 * ratio) << " % of the interference" << std::endl;
            if (bandwidthHz < 10.0) {
                // Measured 32.5 %: a 2 Hz notch cannot follow a 1 Hz excursion.
                failed |= check(ratio > 0.2, "a 2 Hz notch does NOT follow a +-0.5 Hz drift");
            } else {
                // Measured 5.1 %, against 3.6 % for interference that does not drift at all with
                // the same notch -- so the drift costs 1.5 points and the notch width buys the
                // rest. 8 % is the measurement with margin.
                failed |= check(ratio < 0.08, "a 20 Hz notch does, to better than 8 % residual");
            }
        }
        return failed ? 1 : 0;
    }

    int runLeakageBiasesTheWeightsLow() {
        bool failed{ false };
        // Leakage exists so that the weights decay when the interference goes away rather than
        // sitting at their last value for ever. What it costs is a converged amplitude low by
        // 1/(1 + leakage/stepSize), which is the thing to know before choosing a value.
        const std::size_t sampleCount = static_cast<std::size_t>(40.0 * mainsSampleRateHz);
        const double stepSize = 0.005;
        std::vector<double> mixed(sampleCount, 0.0);
        for (std::size_t n = 0; n < sampleCount; ++n)
            mixed[n] = std::cos(2.0 * std::numbers::pi * mainsFundamentalHz
                                    * static_cast<double>(n) / mainsSampleRateHz
                                + 0.3);

        double previousAmplitude{ 2.0 };
        for (double leakage : { 0.0, 1e-5, 1e-4, 1e-3 }) {
            AdaptiveLineCanceller<double>::Parameters p =
                oneHarmonic(stepSize, mainsFundamentalHz, mainsSampleRateHz);
            p.leakage = leakage;
            AdaptiveLineCanceller<double> canceller(p);
            // The learnt weight ripples at twice the line frequency, so a reading at one sample
            // depends on where in the cycle the run stops: the ripple reaches 0.52 % at some
            // sample counts, past the tolerance below. The expression describes the mean, so the
            // amplitude is averaged over the last full period of the fundamental.
            const std::size_t period = static_cast<std::size_t>(mainsSampleRateHz / mainsFundamentalHz);
            double amplitude{ 0.0 };
            for (std::size_t n = 0; n < sampleCount; ++n) {
                canceller.filter(mixed[n]);
                if (n + period >= sampleCount)
                    amplitude += canceller.getHarmonicAmplitude(1) / static_cast<double>(period);
            }
            // Measured 1.0000000, 0.9980090, 0.9804401, 0.8336732 against 1, 0.99800, 0.98039 and
            // 0.83333 from the expression: the worst gap is 4.1e-4 relative, so 1e-3 is not a shrug.
            failed |= checkCloseRel(amplitude, 1.0 / (1.0 + leakage / stepSize), 1e-3,
                                    "leakage=" + atFullPrecision(leakage)
                                        + " converges to 1/(1 + leakage/stepSize)");
            failed |= check(amplitude < previousAmplitude, "and more leakage means a lower amplitude");
            previousAmplitude = amplitude;
        }
        // And it does what it is for: with the interference gone the weights fall away.
        AdaptiveLineCanceller<double>::Parameters p =
            oneHarmonic(stepSize, mainsFundamentalHz, mainsSampleRateHz);
        p.leakage = 1e-3;
        AdaptiveLineCanceller<double> canceller(p);
        for (double sample : mixed)
            canceller.filter(sample);
        const double converged = canceller.getHarmonicAmplitude(1);
        for (std::size_t n = 0; n < 20000; ++n)
            canceller.filter(0.0);
        // 20000 samples is 20 time constants of 1/leakage, so exp(-20) = 2e-9 of what was there.
        failed |= check(canceller.getHarmonicAmplitude(1) < 1e-6 * converged,
                        "and the weights decay away once the interference stops");
        return failed ? 1 : 0;
    }

    int runBlockProcessMatchesSampleLoop() {
        bool failed{ false };
        const std::size_t sampleCount = 4000;
        std::vector<double> mixed(sampleCount, 0.0);
        for (std::size_t n = 0; n < sampleCount; ++n)
            mixed[n] = std::sin(0.031 * static_cast<double>(n))
                       + std::cos(2.0 * std::numbers::pi * mainsFundamentalHz
                                  * static_cast<double>(n) / mainsSampleRateHz);

        AdaptiveLineCanceller<double> perSample(threeHarmonics(0.01));
        std::vector<double> wanted(sampleCount, 0.0);
        double worstIdentity{ 0.0 }, largestEstimate{ 0.0 };
        for (std::size_t n = 0; n < sampleCount; ++n) {
            wanted[n] = perSample.filter(mixed[n]);
            // getInterferenceEstimate() is exactly the other half of what filter() computed. It is
            // asserted at zero tolerance because it is the same subtraction, not a second one, and
            // it is asserted at all because nothing else here would see an estimate that stopped
            // being written and sat at zero for ever.
            const double estimate = perSample.getInterferenceEstimate();
            worstIdentity = std::max(worstIdentity, std::abs((mixed[n] - estimate) - wanted[n]));
            largestEstimate = std::max(largestEstimate, std::abs(estimate));
        }
        failed |= checkClose(worstIdentity, 0.0, 0.0,
                             "filter(x) is exactly x minus what getInterferenceEstimate() reports");
        // The control for that identity: a canceller whose estimate never left zero would satisfy
        // it too. Measured largest estimate 1.0068 against interference of unit amplitude.
        failed |= check(largestEstimate > 0.5, "and the estimate is the interference, not zero");

        // Three unequal blocks, so that a process() that reset anything of its own would show up.
        AdaptiveLineCanceller<double> blockwise(threeHarmonics(0.01));
        std::vector<double> got(sampleCount, 0.0);
        const std::size_t breaks[]{ 0, 137, 1900, sampleCount };
        for (std::size_t block = 0; block + 1 < 4; ++block) {
            const std::size_t first = breaks[block];
            const std::size_t length = breaks[block + 1] - first;
            blockwise.process(std::span<const double>(mixed).subspan(first, length),
                              std::span<double>(got).subspan(first, length));
        }
        double worst{ 0.0 };
        for (std::size_t n = 0; n < sampleCount; ++n)
            worst = std::max(worst, std::abs(got[n] - wanted[n]));
        failed |= checkClose(worst, 0.0, 0.0, "blocks give exactly the samples the loop gives");

        // In place: the single-span overload over the caller's own buffer, in two unequal blocks
        // for the same reason the run above uses three. On a fresh object one call cannot tell a
        // reset from no reset, so a single call over the whole buffer asserts nothing about the
        // "does not reset anything" half of the contract for this overload.
        AdaptiveLineCanceller<double> inPlace(threeHarmonics(0.01));
        std::vector<double> buffer(mixed);
        inPlace.process(std::span<double>(buffer).subspan(0, 731));
        inPlace.process(std::span<double>(buffer).subspan(731));
        worst = 0.0;
        for (std::size_t n = 0; n < sampleCount; ++n)
            worst = std::max(worst, std::abs(buffer[n] - wanted[n]));
        failed |= checkClose(worst, 0.0, 0.0, "and so does filtering the buffer in place");

        // A control that the comparison above is not comparing two copies of nothing.
        failed |= check(rootMeanSquare(std::span<const double>(wanted), 2000) > 0.1,
                        "and the output being compared is not all zero");
        return failed ? 1 : 0;
    }

    int runHoldsLastOutputOnNonFiniteInput() {
        bool failed{ false };
        const double notANumber = std::numeric_limits<double>::quiet_NaN();
        const double infinity = std::numeric_limits<double>::infinity();

        AdaptiveLineCanceller<double> canceller(threeHarmonics(0.01));
        for (std::size_t n = 0; n < 4000; ++n)
            canceller.filter(std::cos(2.0 * std::numbers::pi * mainsFundamentalHz
                                      * static_cast<double>(n) / mainsSampleRateHz));
        failed |= check(canceller.isLastInputFinite(), "a clean stream reports finite input");

        const double lastGood = canceller.filter(0.5);
        const std::vector<double> weightsBefore(canceller.getWeights().begin(),
                                                canceller.getWeights().end());
        const double phaseBefore = canceller.getPhase();
        const double estimateBefore = canceller.getInterferenceEstimate();

        for (double bad : { notANumber, infinity, -infinity }) {
            const double held = canceller.filter(bad);
            failed |= checkClose(held, lastGood, 0.0, "a non-finite sample returns the last valid output");
            failed |= check(!canceller.isLastInputFinite(), "and says so");
            failed |= checkClose(canceller.getPhase(), phaseBefore, 0.0, "and does not advance the phase");
            failed |= checkClose(canceller.getInterferenceEstimate(), estimateBefore, 0.0,
                                 "and does not move the estimate");
        }
        const std::span<const double> weightsAfter = canceller.getWeights();
        double worstWeightMove{ 0.0 };
        for (std::size_t i = 0; i < weightsBefore.size(); ++i)
            worstWeightMove = std::max(worstWeightMove, std::abs(weightsAfter[i] - weightsBefore[i]));
        failed |= checkClose(worstWeightMove, 0.0, 0.0, "and leaves every weight exactly where it was");

        // The stream carries on as though the bad samples had never been offered.
        AdaptiveLineCanceller<double> reference(threeHarmonics(0.01));
        AdaptiveLineCanceller<double> interrupted(threeHarmonics(0.01));
        double worst{ 0.0 };
        for (std::size_t n = 0; n < 4000; ++n) {
            const double sample = std::cos(0.01 * static_cast<double>(n));
            if (n == 1500)
                interrupted.filter(notANumber);
            worst = std::max(worst, std::abs(interrupted.filter(sample) - reference.filter(sample)));
        }
        failed |= checkClose(worst, 0.0, 0.0,
                             "and the samples after it are the samples they would have been");
        failed |= check(interrupted.isLastInputFinite(), "with the flag true again after a good sample");
        return failed ? 1 : 0;
    }

    // The largest |output| over a run of a 50 Hz cosine on a 2 Hz sine, or infinity if the output
    // ever went non-finite. A step size past the stability bound reaches infinity within a few
    // thousand samples at every setting used below.
    [[nodiscard]] double worstOutput(const AdaptiveLineCanceller<double>::Parameters& p,
                                     std::size_t sampleCount) {
        AdaptiveLineCanceller<double> canceller(p);
        double worst{ 0.0 };
        for (std::size_t n = 0; n < sampleCount; ++n) {
            const double time = static_cast<double>(n) / p.sampleRateHz;
            const double sample = std::sin(2.0 * std::numbers::pi * signalHz * time)
                                  + std::cos(2.0 * std::numbers::pi * p.fundamentalHz * time);
            const double output = canceller.filter(sample);
            if (!std::isfinite(output))
                return std::numeric_limits<double>::infinity();
            worst = std::max(worst, std::abs(output));
        }
        return worst;
    }

    // resetState() and a successful setParameters() are the two ways back to a known state, and
    // both are contract. Neither was exercised anywhere else in this suite: every other case builds
    // a canceller and runs it, so a resetState that forgot the phase, or a setParameters that kept
    // the weights of the design it replaced, would pass everything above.
    int runResetAndReconfigureRestartTheState() {
        bool failed{ false };
        // Not a whole number of mains periods: 50 Hz at 2 kHz repeats every 40 samples, so a round
        // 4000 would leave the reference phase at zero and the control below would assert nothing.
        const std::size_t sampleCount = 4001;
        std::vector<double> mixed(sampleCount, 0.0);
        for (std::size_t n = 0; n < sampleCount; ++n)
            mixed[n] = std::sin(0.031 * static_cast<double>(n))
                       + std::cos(2.0 * std::numbers::pi * mainsFundamentalHz
                                  * static_cast<double>(n) / mainsSampleRateHz);

        AdaptiveLineCanceller<double> canceller(threeHarmonics(0.01));
        for (double sample : mixed)
            canceller.filter(sample);
        canceller.filter(std::numeric_limits<double>::quiet_NaN());
        // The control that there is something to reset: without these, every assertion below would
        // be satisfied by a canceller that had never run.
        failed |= check(canceller.getHarmonicAmplitude(1) > 0.5, "the run left the weights converged");
        failed |= check(canceller.getPhase() > 0.1, "and the reference somewhere inside its period");
        failed |= check(!canceller.isLastInputFinite(), "and the flag false");

        canceller.resetState();
        failed |= checkClose(canceller.getPhase(), 0.0, 0.0, "resetState puts the reference back to zero");
        failed |= checkClose(canceller.getInterferenceEstimate(), 0.0, 0.0, "and the estimate with it");
        failed |= check(canceller.isLastInputFinite(), "and the non-finite flag back to true");
        double worstWeight{ 0.0 };
        for (double weight : canceller.getWeights())
            worstWeight = std::max(worstWeight, std::abs(weight));
        failed |= checkClose(worstWeight, 0.0, 0.0, "and every weight back to zero");

        // Which is the whole claim: a reset canceller is a fresh one, sample for sample.
        {
            AdaptiveLineCanceller<double> fresh(threeHarmonics(0.01));
            double worst{ 0.0 };
            for (std::size_t n = 0; n < sampleCount; ++n)
                worst = std::max(worst, std::abs(canceller.filter(mixed[n]) - fresh.filter(mixed[n])));
            failed |= checkClose(worst, 0.0, 0.0, "and it then filters as a freshly built one does");
        }

        // setParameters is a redesign AND a reset, because the weights and the phase belong to the
        // design being replaced. It is also the only path on which the cached step size, retention
        // and phase increment can go stale, so what is asserted is the whole object: a live
        // canceller reconfigured to another fundamental, harmonic count and step size produces the
        // samples of one built that way from the start.
        {
            const AdaptiveLineCanceller<double>::Parameters other =
                oneHarmonic(0.005, 60.0, mainsSampleRateHz);
            canceller.setParameters(other);
            failed |= check(canceller.getWeights().size() == 2, "setParameters resizes the weights");
            failed |= checkClose(canceller.getPhase(), 0.0, 0.0, "and restarts the reference");
            failed |= checkClose(canceller.getHarmonicAmplitude(1), 0.0, 0.0, "from zero weights");
            AdaptiveLineCanceller<double> built(other);
            double worst{ 0.0 };
            for (std::size_t n = 0; n < sampleCount; ++n)
                worst = std::max(worst, std::abs(canceller.filter(mixed[n]) - built.filter(mixed[n])));
            failed |= checkClose(worst, 0.0, 0.0,
                                 "and the reconfigured canceller is the one built that way");
        }
        return failed ? 1 : 0;
    }

    // The reference is a phase accumulator wrapped by a single subtraction and never renormalised,
    // so its long-run precision is something to measure rather than to argue: the header rejects a
    // coupled-form resonator on exactly this comparison. 49.87 Hz at 2 kHz is the awkward case --
    // the period is not a whole number of samples -- and it is also the one whose exact angle needs
    // no floating-point accumulation at all, because 49.87/2000 is 4987/200000 and the residue can
    // be carried in integers.
    int runPhaseWrapsWithoutDrift() {
        bool failed{ false };
        constexpr double twoPi = 2.0 * std::numbers::pi;
        constexpr std::size_t numerator = 4987, denominator = 200000;
        // One hour at 2 kHz, which is the run the header quotes and longer than any recording this
        // library is aimed at.
        const std::size_t sampleCount = 7200000;

        AdaptiveLineCanceller<double> canceller(oneHarmonic(0.002, 49.87, mainsSampleRateHz));
        std::size_t residue{ 0 };
        double worstAngle{ 0.0 }, largestPhase{ 0.0 };
        bool inRange{ true };
        for (std::size_t n = 0; n < sampleCount; ++n) {
            const double phase = canceller.getPhase();
            inRange = inRange && phase >= 0.0 && phase < twoPi;
            largestPhase = std::max(largestPhase, phase);
            const double exact =
                twoPi * static_cast<double>(residue) / static_cast<double>(denominator);
            double delta = phase - exact;
            if (delta > std::numbers::pi)
                delta -= twoPi;
            if (delta < -std::numbers::pi)
                delta += twoPi;
            worstAngle = std::max(worstAngle, std::abs(delta));
            canceller.filter(0.0);
            residue = (residue + numerator) % denominator;
        }
        std::cout << "\tworst angle error over " << sampleCount << " samples: "
                  << atFullPrecision(worstAngle) << " rad" << std::endl;

        // Without the wrap the accumulator would be at 1.1e+06 rad here, so this is the assertion
        // that the wrap happens at all; largestPhase is the control that it is a wrap and not a
        // clamp -- the phase does reach the top of its range.
        failed |= check(inRange, "the reference phase stays inside [0, 2pi) for an hour at 2 kHz");
        failed |= check(largestPhase > 6.2, "and does reach the top of that range");
        // Measured 5.3e-10 at 49.87 Hz and 4.4e-16 at 50 Hz, where the period is exactly 40
        // samples. |cos a - cos b| and |sin a - sin b| are both at most |a - b|, so this bounds the
        // error in the generated reference as well. The tolerance is twenty times the measurement.
        failed |= checkClose(worstAngle, 0.0, 1e-8,
                             "and is where the exact angle says, to better than 1e-8 rad");
        return failed ? 1 : 0;
    }

    int runRejectsStepSizeOutOfRange() {
        bool failed{ false };
        // The bound is (2 - leakage)/(2*harmonics), which is 1/3 at the three harmonics this case
        // starts from: 0.34 sits inside the one-harmonic bound of 1 and still diverges to NaN
        // within a few thousand samples.
        AdaptiveLineCanceller<double>::Parameters p = threeHarmonics(0.01);
        for (double stepSize : { 0.0, -0.001, 0.34, 0.5, 1.0, 1.5,
                                 std::numeric_limits<double>::quiet_NaN() }) {
            p.stepSize = stepSize;
            // The phrase carries the VALUE and not just the parameter name: the step-size message
            // also contains "harmonics=" and "leakage=", so a bare name would be satisfied by a
            // rejection that had nothing to do with the step size.
            failed |= checkThrows([p]() { AdaptiveLineCanceller<double> rejected(p); },
                                  "stepSize=" + atFullPrecision(stepSize),
                                  "stepSize=" + atFullPrecision(stepSize) + " is rejected");
        }
        // All three numbers the bound is made of are named, because the answer is as often to ask
        // for fewer harmonics as it is to lower the step size.
        p.stepSize = 0.5;
        failed |= checkThrows([p]() { AdaptiveLineCanceller<double> rejected(p); }, "harmonics=3",
                              "and the message names the harmonic count that sets the bound");
        failed |= checkThrows([p]() { AdaptiveLineCanceller<double> rejected(p); }, "leakage=0",
                              "and the leakage");
        failed |= checkThrows([p]() { AdaptiveLineCanceller<double> rejected(p); },
                              "(2 - leakage)/(2*harmonics)", "and the expression they go into");
        // Leakage moves the bound too: at one harmonic it is (2 - leakage)/2, so at leakage 0.5
        // the step size 0.76 is out and 0.74 is in.
        AdaptiveLineCanceller<double>::Parameters leaky =
            oneHarmonic(0.76, mainsFundamentalHz, mainsSampleRateHz);
        leaky.leakage = 0.5;
        failed |= checkThrows([leaky]() { AdaptiveLineCanceller<double> rejected(leaky); },
                              "stepSize=" + atFullPrecision(0.76),
                              "stepSize=0.76 at leakage=0.5 is rejected");

        // Just inside is accepted AND runs. A bound that only rejected would be satisfied by
        // rejecting everything, and the bound this replaces accepted settings that emit NaN for
        // ever while isLastInputFinite() still reported true. Measured worst |output| over 20 000
        // samples of the drive below: 8.28 at three harmonics and stepSize 0.33, 4.28 at one
        // harmonic and 0.999, 1.00
        // at one harmonic with leakage 0.5 and stepSize 0.74 -- against non-finite at 0.34, at 1.0
        // and at 0.76 respectively.
        AdaptiveLineCanceller<double>::Parameters justInside[3];
        justInside[0] = threeHarmonics(0.33);
        justInside[1] = oneHarmonic(0.999, mainsFundamentalHz, mainsSampleRateHz);
        justInside[2] = oneHarmonic(0.74, mainsFundamentalHz, mainsSampleRateHz);
        justInside[2].leakage = 0.5;
        for (const AdaptiveLineCanceller<double>::Parameters& inside : justInside) {
            AdaptiveLineCanceller<double> accepted(inside);
            failed |= checkClose(accepted.getParameters().stepSize, inside.stepSize, 0.0,
                                 "stepSize=" + atFullPrecision(inside.stepSize) + " at "
                                     + std::to_string(inside.harmonics) + " harmonics and leakage="
                                     + atFullPrecision(inside.leakage) + " is accepted");
            failed |= check(worstOutput(inside, 20000) < 20.0,
                            "and stays bounded rather than running away to NaN");
        }
        return failed ? 1 : 0;
    }

    int runRejectsHarmonicAboveNyquist() {
        bool failed{ false };
        AdaptiveLineCanceller<double>::Parameters p;
        p.fundamentalHz = 50.0;
        p.sampleRateHz = 500.0;
        p.stepSize = 0.01;
        p.harmonics = 5;
        // 5 * 50 = 250 = Nyquist exactly, so the fifth is the one that does not fit and the message
        // has to name it rather than the product.
        failed |= checkThrows([p]() { AdaptiveLineCanceller<double> rejected(p); }, "harmonic 5",
                              "the harmonic that reaches Nyquist is named");
        failed |= checkThrows([p]() { AdaptiveLineCanceller<double> rejected(p); }, "250",
                              "together with the frequency it lies at");
        p.harmonics = 4;
        AdaptiveLineCanceller<double> accepted(p);
        failed |= check(accepted.getWeights().size() == 8, "four harmonics of 50 Hz at 500 Hz are fine");

        p.harmonics = 9;
        p.fundamentalHz = 49.87;
        p.sampleRateHz = 2000.0;
        // 9 * 49.87 = 448.83, comfortably below 1000, so nothing here rejects a fundamental for
        // being awkward.
        AdaptiveLineCanceller<double> odd(p);
        failed |= check(odd.getWeights().size() == 18, "and so are nine harmonics of 49.87 Hz at 2 kHz");
        return failed ? 1 : 0;
    }

    int runRejectsInvalidParameters() {
        bool failed{ false };
        const double notANumber = std::numeric_limits<double>::quiet_NaN();
        const double infinity = std::numeric_limits<double>::infinity();

        {
            AdaptiveLineCanceller<double>::Parameters p = threeHarmonics(0.01);
            for (double sampleRateHz : { 0.0, -2000.0, notANumber, infinity }) {
                p.sampleRateHz = sampleRateHz;
                failed |= checkThrows([p]() { AdaptiveLineCanceller<double> rejected(p); },
                                      "sampleRateHz=" + atFullPrecision(sampleRateHz),
                                      "sampleRateHz=" + atFullPrecision(sampleRateHz) + " is rejected");
            }
        }
        {
            AdaptiveLineCanceller<double>::Parameters p = threeHarmonics(0.01);
            for (double fundamentalHz : { 0.0, -50.0, notANumber, infinity }) {
                p.fundamentalHz = fundamentalHz;
                failed |= checkThrows([p]() { AdaptiveLineCanceller<double> rejected(p); },
                                      "fundamentalHz=" + atFullPrecision(fundamentalHz),
                                      "fundamentalHz=" + atFullPrecision(fundamentalHz) + " is rejected");
            }
        }
        {
            AdaptiveLineCanceller<double>::Parameters p = threeHarmonics(0.01);
            p.harmonics = 0;
            failed |= checkThrows([p]() { AdaptiveLineCanceller<double> rejected(p); }, "harmonics=0",
                                  "a canceller with no harmonics is rejected");
        }
        {
            AdaptiveLineCanceller<double>::Parameters p = threeHarmonics(0.01);
            for (double leakage : { -1e-9, 1.0, 2.0, notANumber }) {
                p.leakage = leakage;
                failed |= checkThrows([p]() { AdaptiveLineCanceller<double> rejected(p); },
                                      "leakage=" + atFullPrecision(leakage),
                                      "leakage=" + atFullPrecision(leakage) + " is rejected");
            }
            // Zero is not out of range; it is the default and means no leakage at all.
            p.leakage = 0.0;
            AdaptiveLineCanceller<double> accepted(p);
            failed |= checkClose(accepted.getParameters().leakage, 0.0, 0.0, "leakage=0 is accepted");
        }
        // A rejected setParameters leaves the object as it was, rather than half configured.
        {
            AdaptiveLineCanceller<double> canceller(threeHarmonics(0.01));
            AdaptiveLineCanceller<double>::Parameters bad = threeHarmonics(0.01);
            bad.harmonics = 40;
            // Which harmonic, not just "a harmonic": 50 Hz at 2 kHz puts the twentieth at Nyquist
            // itself, and "harmonic" alone is a prefix of "harmonics" and matched the wrong message.
            failed |= checkThrows([&canceller, bad]() { canceller.setParameters(bad); },
                                  "harmonic 20 of fundamentalHz=50",
                                  "forty harmonics of 50 Hz at 2 kHz are rejected");
            failed |= check(canceller.getParameters().harmonics == 3 && canceller.getWeights().size() == 6,
                            "and the canceller still describes the design it had");
        }
        return failed ? 1 : 0;
    }

    int runRejectsInvalidHelperArguments() {
        bool failed{ false };
        const double notANumber = std::numeric_limits<double>::quiet_NaN();

        for (double sampleRateHz : { 0.0, -2000.0, notANumber }) {
            failed |= checkThrows([sampleRateHz]() { return lineCancellerBandwidth(0.01, sampleRateHz); },
                                  "sampleRateHz", "lineCancellerBandwidth rejects sampleRateHz="
                                                      + atFullPrecision(sampleRateHz));
            failed |= checkThrows(
                [sampleRateHz]() { return lineCancellerStepFromBandwidth(2.0, sampleRateHz); },
                "sampleRateHz",
                "lineCancellerStepFromBandwidth rejects sampleRateHz=" + atFullPrecision(sampleRateHz));
        }
        for (double stepSize : { 0.0, -0.1, 1.0, notANumber }) {
            failed |= checkThrows([stepSize]() { return lineCancellerBandwidth(stepSize, 2000.0); },
                                  "stepSize", "lineCancellerBandwidth rejects stepSize="
                                                  + atFullPrecision(stepSize));
        }
        for (double bandwidthHz : { 0.0, -2.0, notANumber }) {
            failed |= checkThrows(
                [bandwidthHz]() { return lineCancellerStepFromBandwidth(bandwidthHz, 2000.0); },
                "bandwidthHz",
                "lineCancellerStepFromBandwidth rejects bandwidthHz=" + atFullPrecision(bandwidthHz));
        }
        // fs/pi is the widest notch the step-size bound allows, so anything wider has to be refused
        // here rather than turned into a step size setParameters would then reject.
        failed |= checkThrows([]() { return lineCancellerStepFromBandwidth(700.0, 2000.0); }, "widest notch",
                              "and a bandwidth beyond fs/pi is refused with the limit named");
        const double widest = 2000.0 / std::numbers::pi;
        failed |= checkCloseRel(lineCancellerStepFromBandwidth(0.999 * widest, 2000.0), 0.999, 1e-12,
                                "while a bandwidth just inside it is accepted");
        return failed ? 1 : 0;
    }

    int runFloatAgreesWithDouble() {
        bool failed{ false };
        const std::size_t sampleCount = static_cast<std::size_t>(30.0 * mainsSampleRateHz);
        std::vector<double> signal, interference, mixed;
        makeMainsCase(sampleCount, signal, interference, mixed);
        const std::vector<float> narrowInput = fromGolden<float>(mixed.data(), mixed.size());

        AdaptiveLineCanceller<double> wide(threeHarmonics(0.002));
        AdaptiveLineCanceller<float>::Parameters narrowParameters;
        narrowParameters.fundamentalHz = mainsFundamentalHz;
        narrowParameters.sampleRateHz = mainsSampleRateHz;
        narrowParameters.harmonics = 3;
        narrowParameters.stepSize = 0.002;
        AdaptiveLineCanceller<float> narrow(narrowParameters);

        double worst{ 0.0 };
        for (std::size_t n = 0; n < sampleCount; ++n)
            worst = std::max(worst, std::abs(static_cast<double>(narrow.filter(narrowInput[n]))
                                             - wide.filter(mixed[n])));
        // Measured 7.7e-7 on a signal whose peak is about 1.8. float carries 1.2e-7 relative, and
        // the adaptive loop integrates that over 60 000 samples, so this is the accumulation and
        // not a different filter.
        std::cout << "\tworst float-double difference: " << atFullPrecision(worst) << std::endl;
        failed |= checkClose(worst, 0.0, 1e-5, "float and double produce the same samples to 1e-5");
        for (std::size_t harmonic = 1; harmonic <= 3; ++harmonic) {
            failed |= checkCloseRel(static_cast<double>(narrow.getHarmonicAmplitude(harmonic)),
                                    wide.getHarmonicAmplitude(harmonic), 1e-4,
                                    "and the same amplitude at harmonic " + std::to_string(harmonic));
        }
        // The float object really is narrower, which is why any of this matters.
        failed |= check(sizeof(float) < sizeof(double), "float is the narrower type");
        failed |= check(narrow.getWeights().size() == 6, "and carries the same six weights");
        return failed ? 1 : 0;
    }

    int runStreamsBothTypes() {
        bool failed{ false };
        AdaptiveLineCanceller<double> canceller(threeHarmonics(0.01));
        for (std::size_t n = 0; n < 4000; ++n)
            canceller.filter(std::cos(2.0 * std::numbers::pi * mainsFundamentalHz
                                      * static_cast<double>(n) / mainsSampleRateHz));
        std::ostringstream stream;
        stream << canceller;
        const std::string text(stream.str());
        std::cout << "\tAdaptiveLineCanceller<double>: " << text << std::endl;
        failed |= check(text.find("AdaptiveLineCanceller fundamentalHz=50") != std::string::npos,
                        "the stream names the class and its fundamental");
        failed |= check(text.find("harmonics=3") != std::string::npos, "and the design it carries");
        failed |= check(text.find("harmonic 3 cos=") != std::string::npos, "and every weight pair");
        failed |= check(text.find("phaseRad=") != std::string::npos, "and the reference phase");
        failed |= check(text.find("lastInputFinite=true") != std::string::npos, "and the non-finite flag");
        canceller.filter(std::numeric_limits<double>::quiet_NaN());
        std::ostringstream afterBadSample;
        afterBadSample << canceller;
        failed |= check(afterBadSample.str().find("lastInputFinite=false") != std::string::npos,
                        "which turns false after a NaN");

        // float has its own specialisation of operator<<, and an explicit class instantiation does
        // not instantiate a free function template, so nothing else here compiles it.
        AdaptiveLineCanceller<float> narrow;
        std::ostringstream floatStream;
        floatStream << narrow;
        failed |= check(floatStream.str().find("harmonic 1 cos=") != std::string::npos,
                        "and the float canceller streams too");
        // The default constructor built the design its own defaults describe, rather than leaving
        // an object whose parameters and weights disagree.
        failed |= check(narrow.getWeights().size() == 2 * narrow.getParameters().harmonics,
                        "a default-constructed canceller has the weights its parameters call for");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "matchesEquivalentNotch", &runMatchesEquivalentNotch },
        { "bandwidthMatchesFormula", &runBandwidthMatchesFormula },
        { "cancelsMultipleHarmonics", &runCancelsMultipleHarmonics },
        { "recoversAmplitudeAndPhase", &runRecoversAmplitudeAndPhase },
        { "cancelsAnyFundamental", &runCancelsAnyFundamental },
        { "driftingFundamentalIsStillCancelled", &runDriftingFundamentalIsStillCancelled },
        { "leakageBiasesTheWeightsLow", &runLeakageBiasesTheWeightsLow },
        { "blockProcessMatchesSampleLoop", &runBlockProcessMatchesSampleLoop },
        { "resetAndReconfigureRestartTheState", &runResetAndReconfigureRestartTheState },
        { "phaseWrapsWithoutDrift", &runPhaseWrapsWithoutDrift },
        { "holdsLastOutputOnNonFiniteInput", &runHoldsLastOutputOnNonFiniteInput },
        { "rejectsStepSizeOutOfRange", &runRejectsStepSizeOutOfRange },
        { "rejectsHarmonicAboveNyquist", &runRejectsHarmonicAboveNyquist },
        { "rejectsInvalidParameters", &runRejectsInvalidParameters },
        { "rejectsInvalidHelperArguments", &runRejectsInvalidHelperArguments },
        { "floatAgreesWithDouble", &runFloatAgreesWithDouble },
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
