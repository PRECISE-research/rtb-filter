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

// Interference removed with a REFERENCE CHANNEL rather than with a frequency: an accelerometer on
// the frame for motion artefact, a spare electrode for mains, the drive current for a stimulator.
// The canceller adapts an FIR from the reference towards whatever of it is in the measurement, and
// returns what is left -- so the interference does not have to sit at a known frequency, or stay
// at one. That is the thing a notch cannot do.
//
// Here the interference reaches the measurement through a three-tap path the canceller is never
// told about. What it learns is that path.

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numbers>
#include <random>
#include <vector>

#include "rtb/Filter/All.h"

namespace {

    // The root mean square of a - b over samples [from, end).
    double rootMeanSquare(const std::vector<double>& a, const std::vector<double>& b, std::size_t from) {
        double sum = 0.0;
        for (std::size_t i = from; i < a.size(); ++i)
            sum += (a[i] - b[i]) * (a[i] - b[i]);
        return std::sqrt(sum / static_cast<double>(a.size() - from));
    }
}// namespace

int main(int argc, char* argv[]) {
    using namespace rtb::filter;

    constexpr double rateHz = 1000.0;
    constexpr std::size_t count = 40000;
    constexpr std::size_t settledFrom = count / 2;
    // The path from the reference sensor to the measurement. The canceller is never told it.
    constexpr std::array<double, 3> leakPath{ 0.6, -0.3, 0.15 };

    // mt19937_64's raw output, scaled by hand: uniform_real_distribution is not specified to give
    // the same numbers on two implementations, and this example is also a test.
    std::mt19937_64 source(12345);
    std::vector<double> reference(count);
    for (std::size_t i = 0; i < count; ++i)
        reference[i] = 2.0 * (static_cast<double>(source() >> 11) * 0x1.0p-53) - 1.0;

    std::vector<double> wanted(count);
    std::vector<double> desired(count);
    for (std::size_t i = 0; i < count; ++i) {
        wanted[i] = std::sin(2.0 * std::numbers::pi * 5.0 * static_cast<double>(i) / rateHz);
        double leaked = 0.0;
        for (std::size_t k = 0; k < leakPath.size() && k <= i; ++k)
            leaked += leakPath[k] * reference[i - k];
        desired[i] = wanted[i] + leaked;
    }

    // Eight taps for a three-tap path, which is deliberately more than LmsFilter's note advises:
    // in the field the path length is what you do not know, and the five extra weights are the
    // price of not having to guess it. They are not free -- each one is driven by the signal alone
    // and adds gradient noise to the output -- so a path whose length IS known gets exactly that
    // many taps.
    LmsFilter<double>::Parameters parameters;
    parameters.taps = 8;
    parameters.stepSize = 0.002;
    parameters.normalisation = LmsFilter<double>::Normalisation::Power;
    LmsFilter<double> canceller(parameters);
    std::vector<double> cleaned(count);
    canceller.process(desired, reference, cleaned);

    const double before = rootMeanSquare(desired, wanted, settledFrom);
    const double after = rootMeanSquare(cleaned, wanted, settledFrom);
    std::cout << "interference RMS " << before << " before, " << after << " after, "
              << 20.0 * std::log10(before / after) << " dB of cancellation\n"
              << "learnt taps";
    for (std::size_t k = 0; k < leakPath.size(); ++k)
        std::cout << " " << canceller.getWeights()[k] << " (" << leakPath[k] << ")";
    std::cout << "\n";

    if (argc > 1) {
        std::ofstream csv(argv[1]);
        csv.precision(17);
        csv << "sample,reference,desired,cleaned,wanted\n";
        for (std::size_t i = 0; i < count; ++i)
            csv << i << ',' << reference[i] << ',' << desired[i] << ',' << cleaned[i] << ',' << wanted[i] << '\n';
        std::cout << "wrote " << argv[1] << "\n";
    }

    if (!(after < 0.15 * before)) {
        std::cerr << "expected at least 16 dB of cancellation, got " << before << " to " << after << "\n";
        return EXIT_FAILURE;
    }
    for (std::size_t k = 0; k < leakPath.size(); ++k) {
        if (std::abs(canceller.getWeights()[k] - leakPath[k]) > 0.05) {
            std::cerr << "expected tap " << k << " to converge on " << leakPath[k] << ", got "
                      << canceller.getWeights()[k] << "\n";
            return EXIT_FAILURE;
        }
    }
    return EXIT_SUCCESS;
}
