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

// Sixteen channels of one acquisition through one design. A bank holds the coefficients once and
// the state per channel, and processFrame takes one sample from every channel and hands one sample
// back to every channel -- which is the shape a frame of data arrives in.
//
// It is not an approximation of running sixteen filters. Each channel's three lines are the same
// expressions in the same order as SosFilter's, so the two agree to the last bit; this example
// runs both and prints the difference, which is exactly zero and is asserted to be.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numbers>
#include <vector>

#include "rtb/Filter/All.h"

namespace {

    // A different movement on every channel, so that a bank mixing two of them up would show.
    double readChannel(std::size_t sample, std::size_t channel, double rateHz) {
        const double t = static_cast<double>(sample) / rateHz;
        const double movementHz = 2.0 + 0.5 * static_cast<double>(channel);
        return std::sin(2.0 * std::numbers::pi * movementHz * t + 0.1 * static_cast<double>(channel))
             + 0.3 * std::sin(2.0 * std::numbers::pi * 300.0 * t);
    }
}// namespace

int main(int argc, char* argv[]) {
    using namespace rtb::filter;

    constexpr double rateHz = 2000.0;
    constexpr std::size_t channels = 16;
    constexpr std::size_t count = 4000;

    const SosParameters<double> design = butterworthLowPass<double>(4, 20.0, rateHz);
    SosFilterBank<double> bank(design, channels);
    std::vector<SosFilter<double>> oneEach(channels, SosFilter<double>(design));

    std::vector<double> frame(channels);
    std::vector<double> filtered(channels);
    double worstDifference = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
        for (std::size_t channel = 0; channel < channels; ++channel)
            frame[channel] = readChannel(i, channel, rateHz);
        bank.processFrame(frame, filtered);
        for (std::size_t channel = 0; channel < channels; ++channel)
            worstDifference = std::max(worstDifference,
                                       std::abs(filtered[channel] - oneEach[channel].filter(frame[channel])));
    }
    // The loop above allocates nothing and copies nothing: the two buffers are made once and
    // written in place, which is the whole point of a frame API. What is left in filtered when it
    // ends is the last frame.
    const std::vector<double>& lastFrame = filtered;

    std::cout << bank.getChannelCount() << " channels, " << bank.getSectionCount()
              << " sections each, " << count << " frames\n"
              << "worst difference against " << channels << " independent SosFilters " << worstDifference << "\n"
              << "last frame, channel 0 " << lastFrame.front() << ", channel " << channels - 1 << " "
              << lastFrame.back() << "\n";

    if (argc > 1) {
        std::ofstream csv(argv[1]);
        csv.precision(17);
        csv << "channel,lastFiltered\n";
        for (std::size_t channel = 0; channel < channels; ++channel)
            csv << channel << ',' << lastFrame[channel] << '\n';
        std::cout << "wrote " << argv[1] << "\n";
    }

    if (worstDifference != 0.0) {
        std::cerr << "expected the bank to agree with the independent filters exactly, off by "
                  << worstDifference << "\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
