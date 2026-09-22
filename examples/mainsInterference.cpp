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

// The three ways this library takes a mains line and its harmonics out of a recording, on one
// synthetic EMG-like trace at 2000 Hz. Which one to reach for is decided by the fundamental:
//
//   CombFilter             when sampleRateHz/fundamentalHz is a whole number, as 2000/50 is. One
//                          delay line notches every harmonic at once, for three multiplies a
//                          sample, where a notch bank reaching Nyquist here needs nineteen sections
//                          (the 20th harmonic of 50 Hz is 1000 Hz, which IS Nyquist, and a harmonic
//                          at or above it is dropped).
//                          It has an exact zero at DC as well, so it is the wrong tool for a force
//                          plate or a joint angle, whose level is the measurement.
//   harmonicNotchBank      for any fundamental: 49.87 Hz at 2000 Hz is as exact as 50 Hz, where a
//                          comb refuses the pair outright. DC gain 1, one section per harmonic.
//   AdaptiveLineCanceller  when the fundamental drifts, which a grid does by a fraction of a hertz.
//                          It learns each harmonic's amplitude and phase instead of being told.
//
// The residual printed for each is the amplitude left AT the harmonics, by correlation, rather
// than the difference from the clean signal: all three pass the 80 Hz content, but a comb and a
// notch bank shift its phase, and a time-domain difference would report that as interference.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <numbers>
#include <vector>

#include "rtb/Filter/All.h"

namespace {

    // An 80 Hz burst modulated at 1 Hz: not EMG, but the same part of the spectrum. Both rates
    // divide the analysis window below exactly, so none of it leaks into the mains bins.
    double emgLike(std::size_t sample, double rateHz) {
        const double t = static_cast<double>(sample) / rateHz;
        return (0.5 + 0.5 * std::sin(2.0 * std::numbers::pi * 1.0 * t))
             * std::sin(2.0 * std::numbers::pi * 80.0 * t);
    }

    double interference(std::size_t sample, double rateHz, double lineHz) {
        const double t = static_cast<double>(sample) / rateHz;
        return 0.8 * std::sin(2.0 * std::numbers::pi * lineHz * t + 0.4)
             + 0.4 * std::sin(2.0 * std::numbers::pi * 2.0 * lineHz * t + 1.1)
             + 0.2 * std::sin(2.0 * std::numbers::pi * 3.0 * lineHz * t);
    }

    // The amplitude left at oneHz over samples [from, end), by correlation against it.
    double amplitudeAt(const std::vector<double>& samples, std::size_t from, double oneHz, double rateHz) {
        double cosine = 0.0;
        double sine = 0.0;
        for (std::size_t i = from; i < samples.size(); ++i) {
            const double angle = 2.0 * std::numbers::pi * oneHz * static_cast<double>(i) / rateHz;
            cosine += samples[i] * std::cos(angle);
            sine += samples[i] * std::sin(angle);
        }
        return 2.0 * std::hypot(cosine, sine) / static_cast<double>(samples.size() - from);
    }

    double worstHarmonic(const std::vector<double>& samples, std::size_t from, double lineHz, double rateHz) {
        return std::max({ amplitudeAt(samples, from, lineHz, rateHz),
                          amplitudeAt(samples, from, 2.0 * lineHz, rateHz),
                          amplitudeAt(samples, from, 3.0 * lineHz, rateHz) });
    }
}// namespace

int main(int argc, char* argv[]) {
    using namespace rtb::filter;

    constexpr double rateHz = 2000.0;
    constexpr double lineHz = 50.0;
    constexpr std::size_t count = 12000;
    constexpr std::size_t settledFrom = count / 2;

    std::vector<double> raw(count);
    for (std::size_t i = 0; i < count; ++i)
        raw[i] = emgLike(i, rateHz) + interference(i, rateHz, lineHz);

    // Designated initialisers, so that what is set is visible beside what it is set to and the
    // defaults the class documents are left alone rather than restated.
    CombFilter<double> comb({ .fundamentalHz = lineHz, .sampleRateHz = rateHz, .feedback = 0.95 });
    std::vector<double> combed(count);
    comb.process(raw, combed);

    SosFilter<double> bank(harmonicNotchBank<double>(lineHz, 40.0, rateHz, 3));
    std::vector<double> notched(count);
    bank.process(raw, notched);

    AdaptiveLineCanceller<double> canceller({ .fundamentalHz = lineHz, .sampleRateHz = rateHz,
                                              .harmonics = 3, .stepSize = 0.005 });
    std::vector<double> cancelled(count);
    canceller.process(raw, cancelled);

    const double leftUntouched = worstHarmonic(raw, settledFrom, lineHz, rateHz);
    const double leftByComb = worstHarmonic(combed, settledFrom, lineHz, rateHz);
    const double leftByBank = worstHarmonic(notched, settledFrom, lineHz, rateHz);
    const double leftByCanceller = worstHarmonic(cancelled, settledFrom, lineHz, rateHz);
    // getHarmonicAmplitude reads the weights AS THEY STAND, which is not a converged estimate of
    // the 0.8 that went in: measured over the settled half it wanders between 0.735 and 0.866,
    // which is the gradient noise the 80 Hz content drives into an algorithm that is still
    // adapting. Compare it with 0.8 to see that the canceller found the line, not to read an
    // amplitude off it.
    std::cout << "worst harmonic left over the last " << count - settledFrom
              << " samples, injected 0.8 / 0.4 / 0.2:\n"
              << "  untouched       " << leftUntouched << "\n"
              << "  comb            " << leftByComb << ", " << comb.getDelaySamples()
              << " samples of delay line, " << comb.getNotchBandwidthHz() << " Hz wide\n"
              << "  notch bank      " << leftByBank << ", " << bank.getSectionCount() << " sections\n"
              << "  line canceller  " << leftByCanceller << ", "
              << lineCancellerBandwidth(canceller.getParameters().stepSize, rateHz)
              << " Hz wide, weights worth " << canceller.getHarmonicAmplitude(1)
              << " at the fundamental on the last sample\n";

    if (argc > 1) {
        std::ofstream csv(argv[1]);
        csv.precision(17);
        csv << "sample,raw,comb,notchBank,lineCanceller\n";
        for (std::size_t i = 0; i < count; ++i)
            csv << i << ',' << raw[i] << ',' << combed[i] << ',' << notched[i] << ',' << cancelled[i] << '\n';
        std::cout << "wrote " << argv[1] << "\n";
    }

    // The first clause is what stops the other three passing on a trace that never carried any
    // interference to remove.
    if (leftUntouched < 0.5 || leftByComb > 0.02 || leftByBank > 0.02 || leftByCanceller > 0.02) {
        std::cerr << "expected 0.8 untouched and under 0.02 after each method, got " << leftUntouched
                  << ", " << leftByComb << ", " << leftByBank << ", " << leftByCanceller << "\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
