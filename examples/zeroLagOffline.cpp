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

// The standard offline biomechanics filter: a recorded trial filtered forwards and then backwards,
// so that the two phase responses cancel and nothing comes out delayed.
//
// IT CANNOT BE USED ONLINE, for two separate reasons. The backward pass starts at the end, so
// every output sample depends on samples that have not been recorded yet; and a design meant for
// two passes is deliberately WIDER than its cutoff -- run once, it is a filter with the wrong
// corner. realTimeLoop is what the same job looks like when the samples are still arriving.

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

    // A recorded-style trial: one smooth movement with a small tremor on it.
    std::vector<double> recordTrial(std::size_t count, std::size_t peakSample, double rateHz) {
        std::vector<double> samples(count);
        for (std::size_t i = 0; i < count; ++i) {
            const double fromPeak = (static_cast<double>(i) - static_cast<double>(peakSample)) / 120.0;
            samples[i] = std::exp(-0.5 * fromPeak * fromPeak)
                       + 0.02 * std::sin(2.0 * std::numbers::pi * 20.0 * static_cast<double>(i) / rateHz);
        }
        return samples;
    }

    std::size_t peakIndex(const std::vector<double>& samples) {
        return static_cast<std::size_t>(std::max_element(samples.begin(), samples.end()) - samples.begin());
    }
}// namespace

int main(int argc, char* argv[]) {
    using namespace rtb::filter;

    constexpr double rateHz = 1000.0;
    constexpr double cornerHz = 6.0;
    constexpr std::size_t designOrder = 4;
    constexpr std::size_t count = 2000;
    constexpr std::size_t peakSample = count / 2;

    const std::vector<double> raw = recordTrial(count, peakSample, rateHz);

    // The two-pass design is made at cornerHz divided by the correction, so that the COMBINED
    // response -- not the single pass -- is 3.0103 dB down at cornerHz.
    const double correction = multiPassCutoffCorrection(designOrder, 2);
    const SosParameters<double> zeroLagDesign = butterworthZeroLagLowPass<double>(designOrder, cornerHz, rateHz);
    const SosParameters<double> causalDesign = butterworthLowPass<double>(designOrder, cornerHz, rateHz);

    const double onePassDb = 20.0 * std::log10(std::abs(responseAtHz(zeroLagDesign, cornerHz)));
    std::cout << "cutoff correction " << correction << ", so the two-pass design is made at "
              << cornerHz / correction << " Hz\n"
              << "one pass of it is " << onePassDb << " dB at " << cornerHz << " Hz, two passes are "
              << 2.0 * onePassDb << " dB\n";

    SosFilter<double> offline(zeroLagDesign);
    const std::vector<double> zeroLag = offline.filtfilt(raw);
    SosFilter<double> online(causalDesign);
    const std::vector<double> causal = online.pass(raw);

    // The movement peaks at peakSample by construction. The raw trace does not, quite: the tremor
    // on it has a crest of its own nearby, and that is what a maximum taken off an unfiltered
    // signal finds. It is the reason the comparison below is against the constructed sample rather
    // than against the raw one.
    const std::size_t rawPeak = peakIndex(raw);
    const std::size_t zeroLagPeak = peakIndex(zeroLag);
    const std::size_t causalPeak = peakIndex(causal);
    std::cout << "movement peaks at sample " << peakSample << ": raw " << rawPeak << ", zero-lag "
              << zeroLagPeak << ", causal " << causalPeak << ", against "
              << butterworthDcGroupDelay(designOrder, cornerHz) * rateHz << " samples of group delay\n"
              << "filtfilt pads " << offline.getDefaultPadLength() << " samples onto each end\n";

    if (argc > 1) {
        std::ofstream csv(argv[1]);
        csv.precision(17);
        csv << "sample,raw,zeroLag,causal\n";
        for (std::size_t i = 0; i < count; ++i)
            csv << i << ',' << raw[i] << ',' << zeroLag[i] << ',' << causal[i] << '\n';
        std::cout << "wrote " << argv[1] << "\n";
    }

    if (std::abs(2.0 * onePassDb + 3.0103) > 0.02) {
        std::cerr << "expected the two-pass gain at the cutoff to be -3.0103 dB, got "
                  << 2.0 * onePassDb << " dB\n";
        return EXIT_FAILURE;
    }
    if (zeroLagPeak + 2 < peakSample || peakSample + 2 < zeroLagPeak) {
        std::cerr << "expected the zero-lag peak at sample " << peakSample << ", got " << zeroLagPeak << "\n";
        return EXIT_FAILURE;
    }
    if (causalPeak < peakSample + 30) {
        std::cerr << "expected the causal peak to lag, movement " << peakSample << " causal "
                  << causalPeak << "\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
