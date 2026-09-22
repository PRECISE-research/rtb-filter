/* -------------------------------------------------------------------------- *
 * Copyright (c) 2010-2016                                                    *
 * T. van den Bogert, E. Ceseracciu, C. Pizzolato, M. Reggiani                *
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

// A stream whose samples do not arrive on a clock -- a motion capture system dropping the odd
// frame, a device timestamping in its own time base -- filtered without being resampled first, and
// giving back the velocity and the acceleration OF THE FILTERED SIGNAL rather than a difference
// taken afterwards of something that has already been smoothed.
//
// filter(value, time) works the step out from the timestamps; filterTimeStep(value, dt) is handed
// it. They are peers, and the second is the one to prefer when the timestamps are epoch-sized: a
// double holds about 2.4e-7 s of resolution near 1.8e9 s, where a Unix or ROS 2 clock sits, so a
// 1 ms step arrives quantised and no longer uniform.
//
// The signal below is a ramp. IF IT WERE A JOINT ANGLE IT WOULD HAVE TO BE UNWRAPPED FIRST: this is
// a linear filter on a scalar, so an angle that jumps from +pi to -pi has that jump filtered, and
// the output swings across the whole range on its way over.

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <vector>

#include "rtb/Filter/All.h"

namespace {

    // Deterministic jitter of +-30 % on the nominal step. The timestamps stay strictly increasing,
    // which is what the filter asks of them.
    double jitteredStep(std::size_t sample, double nominal) {
        return nominal * (1.0 + 0.3 * std::sin(0.7 * static_cast<double>(sample)));
    }
}// namespace

int main(int argc, char* argv[]) {
    using namespace rtb::filter;

    constexpr double cornerHz = 6.0;
    constexpr double slopePerSecond = 2.0;
    constexpr double nominalStep = 0.001;
    constexpr std::size_t count = 3000;

    StateSpaceFilter<double>::Parameters parameters;
    parameters.cutoffHz = cornerHz;
    StateSpaceFilter<double> jittered(parameters);
    StateSpaceFilter<double> fixedRate(parameters);

    // A ramp, so that the settled answers are known from the signal and not from the filter: the
    // velocity is the slope, the acceleration is zero, and the value trails the input by the
    // filter's group delay, 0.2251/cutoffHz seconds.
    std::vector<double> times(count);
    std::vector<double> values(count);
    std::vector<double> filtered(count);
    double time = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
        time += jitteredStep(i, nominalStep);
        times[i] = time;
        values[i] = slopePerSecond * time;
        filtered[i] = jittered.filter(values[i], time);
        fixedRate.filterTimeStep(slopePerSecond * nominalStep * static_cast<double>(i + 1), nominalStep);
    }

    // On a ramp the lag reads straight off the value: the output is the input of lagSeconds ago.
    const double publishedLag = 0.2251 / cornerHz;
    const double jitteredLag = (values.back() - jittered.getFilteredValue()) / slopePerSecond;
    const double fixedRateLag = (slopePerSecond * nominalStep * static_cast<double>(count)
                                 - fixedRate.getFilteredValue())
                              / slopePerSecond;
    std::cout << "jittered timestamps: value " << jittered.getFilteredValue()
              << " velocity " << jittered.getFilteredFirstDerivative()
              << " acceleration " << jittered.getFilteredSecondDerivative() << "\n"
              << "fixed 1 ms step:     value " << fixedRate.getFilteredValue()
              << " velocity " << fixedRate.getFilteredFirstDerivative()
              << " acceleration " << fixedRate.getFilteredSecondDerivative() << "\n"
              << "input " << values.back() << " at t = " << times.back() << ", so the output lags by "
              << jitteredLag << " s on the jittered stream and " << fixedRateLag
              << " s on the fixed one, against the published " << publishedLag << " s\n";

    if (argc > 1) {
        std::ofstream csv(argv[1]);
        csv.precision(17);
        csv << "seconds,raw,filtered\n";
        for (std::size_t i = 0; i < count; ++i)
            csv << times[i] << ',' << values[i] << ',' << filtered[i] << '\n';
        std::cout << "wrote " << argv[1] << "\n";
    }

    if (std::abs(jittered.getFilteredFirstDerivative() - slopePerSecond) > 1e-3
        || std::abs(fixedRate.getFilteredFirstDerivative() - slopePerSecond) > 1e-3) {
        std::cerr << "expected both velocities to settle on " << slopePerSecond << "\n";
        return EXIT_FAILURE;
    }
    if (std::abs(jittered.getFilteredSecondDerivative()) > 1e-2) {
        std::cerr << "expected the acceleration of a ramp to settle on zero, got "
                  << jittered.getFilteredSecondDerivative() << "\n";
        return EXIT_FAILURE;
    }
    // The lag is the number this filter is chosen for, and the only one of the three that a
    // low-pass with the wrong recursion in it would get wrong: a ramp through any unit-DC-gain
    // smoother still comes out with the slope as its velocity and zero as its acceleration. The
    // measured error against 0.2251/cutoffHz is 8.6e-6 s, so 1e-3 s is a margin of about 100.
    if (std::abs(jitteredLag - publishedLag) > 1e-3 || std::abs(fixedRateLag - publishedLag) > 1e-3) {
        std::cerr << "expected both streams to lag by 0.2251/" << cornerHz << " = " << publishedLag
                  << " s, got " << jitteredLag << " s and " << fixedRateLag << " s\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
