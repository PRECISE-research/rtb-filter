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

// Design a Butterworth low-pass and run a signal through it one sample at a time.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <numbers>

#include "rtb/Filter/All.h"

int main() {
    using namespace rtb::filter;

    // Second order, 6 Hz cutoff, for a stream sampled at 1000 Hz.
    const SosParameters<double> design = butterworthLowPass<double>(2, 6.0, 1000.0);
    SosFilter<double> lowPass(design);

    // 50 Hz mains at unit amplitude, one sample at a time; keep the peak of the last 100 outputs.
    double peak = 0.0;
    for (std::size_t i = 0; i < 1000; ++i) {
        const double seconds = static_cast<double>(i) / design.sampleRateHz;
        const double filtered = lowPass.filter(std::sin(2.0 * std::numbers::pi * 50.0 * seconds));
        if (i >= 900)
            peak = std::max(peak, std::abs(filtered));
    }

    const double promised = std::abs(responseAtHz(design, 50.0));
    std::cout << "gain at the cutoff: " << 20.0 * std::log10(std::abs(responseAtHz(design, 6.0)))
              << " dB\n50 Hz through the filter: peak " << peak << ", the design promised "
              << promised << "\n";
    return peak <= 1.01 * promised ? EXIT_SUCCESS : EXIT_FAILURE;
}
