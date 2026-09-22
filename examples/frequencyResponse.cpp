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

// What a design does to every frequency, written out as a CSV to plot: the Bode dump, in hertz and
// on a log grid.
//
// The grid is logarithmic by default because of what these filters are. A 6 Hz low-pass at 1000 Hz
// does everything interesting in the bottom one per cent of the band, and one point per hertz
// spends five of its five hundred points below the cutoff the design is named after. The default
// band starts four decades below the SAMPLE RATE and stops AT Nyquist, which is where a low-pass
// puts its transmission zero -- so the last row carries the gain floor, -400 dB, and a phase of
// nan, because a magnitude of exactly zero has no phase to report.

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <initializer_list>
#include <iostream>
#include <numbers>
#include <vector>

#include "rtb/Filter/All.h"

int main(int argc, char* argv[]) {
    using namespace rtb::filter;

    constexpr double rateHz = 1000.0;
    constexpr double cornerHz = 6.0;
    constexpr std::size_t designOrder = 4;
    constexpr std::size_t gridPoints = 512;

    const SosParameters<double> design = butterworthLowPass<double>(designOrder, cornerHz, rateHz);
    const FrequencyResponse response = freqz(design, gridPoints);
    std::cout << response << "\n";

    // Four rows out of the 512, to show what the CSV holds.
    std::cout << "frequencyHz,gainDb,phaseRad\n";
    for (std::size_t i : { std::size_t{ 0 }, gridPoints / 4, gridPoints / 2, gridPoints - 1 })
        std::cout << response.frequencyHz[i] << ',' << response.gainDb[i] << ',' << response.phaseRad[i] << '\n';

    // The grid point nearest the cutoff. groupDelaySeconds is a central difference of the unwrapped
    // phase, so it wants its frequency in the interior of the grid, which 6 Hz is.
    std::size_t nearestToCorner = 0;
    for (std::size_t i = 1; i < gridPoints; ++i)
        if (std::abs(response.frequencyHz[i] - cornerHz)
            < std::abs(response.frequencyHz[nearestToCorner] - cornerHz))
            nearestToCorner = i;

    // Two delays, and they are not the same number. butterworthDcGroupDelay answers for DC, and a
    // Butterworth's delay rises towards its corner -- it peaks just below it. What a real-time
    // caller feels is the delay over the band it is KEEPING, so the corner figure is the one to
    // budget against and the DC one is the best case.
    const double gainAtCornerDb = 20.0 * std::log10(std::abs(responseAtHz(design, cornerHz)));
    std::cout << "gain at the " << cornerHz << " Hz cutoff " << gainAtCornerDb << " dB\n"
              << "group delay " << 1000.0 * butterworthDcGroupDelay(designOrder, cornerHz) << " ms at DC, "
              << 1000.0 * groupDelaySeconds(response, nearestToCorner) << " ms at "
              << response.frequencyHz[nearestToCorner] << " Hz, the grid point nearest the cutoff\n";

    if (argc > 1) {
        std::ofstream csv(argv[1]);
        csv.precision(17);
        csv << "frequencyHz,gainDb,phaseRad\n";
        for (std::size_t i = 0; i < response.frequencyHz.size(); ++i)
            csv << response.frequencyHz[i] << ',' << response.gainDb[i] << ',' << response.phaseRad[i] << '\n';
        std::cout << "wrote " << argv[1] << "\n";
    }

    if (response.frequencyHz.size() != gridPoints || response.gainDb.size() != gridPoints
        || response.phaseRad.size() != gridPoints) {
        std::cerr << "expected " << gridPoints << " points in all three columns\n";
        return EXIT_FAILURE;
    }
    // A Butterworth low-pass has no ripple: the gain falls all the way to Nyquist.
    for (std::size_t i = 1; i < gridPoints; ++i) {
        if (response.gainDb[i] > response.gainDb[i - 1] + 1e-9) {
            std::cerr << "expected the gain to fall monotonically, it rises at " << response.frequencyHz[i]
                      << " Hz\n";
            return EXIT_FAILURE;
        }
    }
    if (std::abs(gainAtCornerDb + 3.0103) > 1e-3) {
        std::cerr << "expected -3.0103 dB at the cutoff, got " << gainAtCornerDb << " dB\n";
        return EXIT_FAILURE;
    }
    // The grid itself, which is the half of freqz nothing above reads: both ends exactly on the
    // default band, and a constant ratio between neighbours because the grid is logarithmic. A
    // linear grid lands on the same two ends and fails the ratio.
    if (std::abs(response.frequencyHz.front() - rateHz / 1.0e4) > 1e-12
        || std::abs(response.frequencyHz.back() - rateHz / 2.0) > 1e-12) {
        std::cerr << "expected the default band " << rateHz / 1.0e4 << " to " << rateHz / 2.0 << " Hz, got "
                  << response.frequencyHz.front() << " to " << response.frequencyHz.back() << " Hz\n";
        return EXIT_FAILURE;
    }
    const double ratio = response.frequencyHz[1] / response.frequencyHz[0];
    for (std::size_t i = 2; i < gridPoints; ++i) {
        if (std::abs(response.frequencyHz[i] / response.frequencyHz[i - 1] - ratio) > 1e-12) {
            std::cerr << "expected neighbours a constant " << ratio << " apart, got "
                      << response.frequencyHz[i] / response.frequencyHz[i - 1] << " at point " << i << "\n";
            return EXIT_FAILURE;
        }
    }
    // And every gain in the column against the closed form of a bilinear-transformed Butterworth,
    // |H| = 1/sqrt(1 + (tan(pi f/fs)/tan(pi fc/fs))^(2N)), which owes this library nothing. The
    // last point is left out: the gain there is the -400 dB floor and the closed form is -inf.
    // Measured, the two agree over the other 511 points to 3.1e-12 dB.
    for (std::size_t i = 0; i + 1 < gridPoints; ++i) {
        const double warped = std::tan(std::numbers::pi * response.frequencyHz[i] / rateHz)
                            / std::tan(std::numbers::pi * cornerHz / rateHz);
        const double closedFormDb =
                -10.0 * std::log10(1.0 + std::pow(warped, 2.0 * static_cast<double>(designOrder)));
        if (std::abs(response.gainDb[i] - closedFormDb) > 1e-6) {
            std::cerr << "expected " << closedFormDb << " dB at " << response.frequencyHz[i] << " Hz, got "
                      << response.gainDb[i] << " dB\n";
            return EXIT_FAILURE;
        }
    }
    return EXIT_SUCCESS;
}
