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

// A fixed-rate loop: one sample in, one sample out, nothing allocated and nothing thrown between
// the first sample and the last. The design is made once, before the loop starts; filter() is
// noexcept and allocation-free, which is what makes it safe to call from a control thread.
//
// Every constant below is a local rather than a file-scope one, so that no name here can hide a
// parameter of the same name inside a template this file instantiates (MSVC /W4 C4459).

#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <numbers>
#include <vector>

#include "rtb/Filter/All.h"

namespace {

    // Stands in for the sensor: a 1 Hz movement with mains interference on top of it.
    double readSensor(std::size_t sample, double rateHz, double lineHz) {
        const double seconds = static_cast<double>(sample) / rateHz;
        return std::sin(2.0 * std::numbers::pi * 1.0 * seconds)
             + 0.2 * std::sin(2.0 * std::numbers::pi * lineHz * seconds);
    }
}// namespace

int main(int argc, char* argv[]) {
    using namespace rtb::filter;

    constexpr double rateHz = 1000.0;
    constexpr double cornerHz = 6.0;
    constexpr double lineHz = 50.0;
    constexpr std::size_t count = 200000;
    constexpr std::size_t settledFrom = count / 2;

    SosFilter<double> lowPass(butterworthLowPass<double>(4, cornerHz, rateHz));

    // The samples are generated up front so that the timed loop below holds the filter and nothing
    // else. Measured on this machine, the two std::sin calls a sample costs about twice what
    // filtering it does, so a loop that did both would be reporting the sine generator.
    std::vector<double> raw(count);
    for (std::size_t i = 0; i < count; ++i)
        raw[i] = readSensor(i, rateHz, lineHz);

    std::vector<double> filtered(count);
    const auto started = std::chrono::steady_clock::now();
    for (std::size_t i = 0; i < count; ++i)
        filtered[i] = lowPass.filter(raw[i]);
    const auto elapsed = std::chrono::steady_clock::now() - started;

    // What is left of the 50 Hz line in the settled part of the output, by correlation against it.
    // The window is a whole number of periods of both 1 Hz and 50 Hz, so nothing else leaks in.
    double cosine = 0.0;
    double sine = 0.0;
    for (std::size_t i = settledFrom; i < count; ++i) {
        const double angle = 2.0 * std::numbers::pi * lineHz * static_cast<double>(i) / rateHz;
        cosine += filtered[i] * std::cos(angle);
        sine += filtered[i] * std::sin(angle);
    }
    const double residual = 2.0 * std::hypot(cosine, sine) / static_cast<double>(count - settledFrom);

    // Only an optimised build's timing is worth reading: measured on this machine the same loop
    // reports single-digit nanoseconds a sample built /O2 and about five times that built for
    // debugging, and the run-to-run spread on a loaded machine is wide enough that only the order
    // of magnitude means anything either way. NDEBUG rather than a compiler-specific macro,
    // because that is the one every toolchain here defines for an optimised build.
#ifdef NDEBUG
    const char* const buildNote = "";
#else
    const char* const buildNote = " -- from a DEBUG build, which is several times an optimised one";
#endif

    // What the roll-off costs: a causal filter cannot hand a passband back without delaying it.
    // Nothing in this library takes that lag off, and an offline recording does not have to pay it
    // at all -- see zeroLagOffline.
    std::cout << "per-sample cost "
              << std::chrono::duration<double, std::nano>(elapsed).count() / static_cast<double>(count)
              << " ns over " << count << " samples" << buildNote << "\n"
              << "DC group delay " << 1000.0 * butterworthDcGroupDelay(4, cornerHz) << " ms\n"
              << "50 Hz left in the output " << residual << ", injected 0.2\n";

    if (argc > 1) {
        std::ofstream csv(argv[1]);
        csv.precision(17);
        csv << "sample,raw,filtered\n";
        for (std::size_t i = 0; i < count; ++i)
            csv << i << ',' << raw[i] << ',' << filtered[i] << '\n';
        std::cout << "wrote " << argv[1] << "\n";
    }

    // WHAT A SENSOR DROPOUT DOES, which is the other half of being safe to call from a control
    // thread. A NaN in a recursive filter is permanent: it enters the state and every later output
    // is NaN. filter() tests each sample instead, and for a non-finite one it returns the last
    // valid output and leaves the state alone, so the samples after the bad one are the samples
    // they would have been had it never been offered. isLastInputFinite() is how the loop finds
    // out, and it describes THE LAST SAMPLE OFFERED and nothing before it.
    const double held = lowPass.filter(std::numeric_limits<double>::quiet_NaN());
    std::cout << "one NaN sample later: output " << held << ", held from " << filtered.back()
              << ", isLastInputFinite " << std::boolalpha << lowPass.isLastInputFinite() << "\n";

    if (!(residual < 1e-3)) {
        std::cerr << "expected the 50 Hz line to be gone, " << residual << " is left\n";
        return EXIT_FAILURE;
    }
    if (held != filtered.back() || lowPass.isLastInputFinite()) {
        std::cerr << "expected a NaN to be held at " << filtered.back() << " and reported, got " << held
                  << " and isLastInputFinite " << std::boolalpha << lowPass.isLastInputFinite() << "\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
