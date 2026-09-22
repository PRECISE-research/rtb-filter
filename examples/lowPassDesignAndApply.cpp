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

// Design a Butterworth low-pass, see what it is made of, run a signal through it one sample at a
// time, and check what came out against the gain the design promises at its cutoff.

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <numbers>

#include "rtb/Filter/All.h"

int main() {
    using namespace rtb::filter;

    constexpr std::size_t count = 2000;
    constexpr std::size_t settledFrom = count / 2;

    // Second order, 6 Hz, for a stream sampled at 1000 Hz: one second-order section.
    const SosParameters<double> design = butterworthLowPass<double>(2, 6.0, 1000.0);
    std::cout << design << "\n";

    // A movement AT the cutoff, with mains on top of it. The second half of the run is a whole
    // number of periods of both and the start-up transient is long dead by then, so correlating it
    // against 6 Hz measures the gain the FILTER applied, not the one the design promises.
    SosFilter<double> lowPass(design);
    double filtered = 0.0;
    double cosine = 0.0;
    double sine = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
        const double seconds = static_cast<double>(i) / design.sampleRateHz;
        const double atCutoff = 2.0 * std::numbers::pi * 6.0 * seconds;
        filtered = lowPass.filter(std::sin(atCutoff)                                         // the movement
                                  + 0.2 * std::sin(2.0 * std::numbers::pi * 50.0 * seconds));// the mains
        if (i >= settledFrom) {
            cosine += filtered * std::cos(atCutoff);
            sine += filtered * std::sin(atCutoff);
        }
    }
    const double measuredDb =
            20.0 * std::log10(2.0 * std::hypot(cosine, sine) / static_cast<double>(count - settledFrom));
    const double designDb = 20.0 * std::log10(std::abs(responseAtHz(design, 6.0)));
    std::cout << "last filtered sample " << filtered << ", gain at 6 Hz " << designDb
              << " dB from the design, " << measuredDb << " dB measured through it\n";

    // A Butterworth is 3.0103 dB down at its cutoff, whatever its order.
    if (std::abs(designDb + 3.0103) > 1e-3 || std::abs(measuredDb + 3.0103) > 0.01) {
        std::cerr << "expected -3.0103 dB at the cutoff, got " << designDb << " dB from the design and "
                  << measuredDb << " dB through the filter\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
