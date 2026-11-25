/* -------------------------------------------------------------------------- *
 * Copyright (c) 2010-2026 C. Pizzolato, M. Reggiani                          *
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

// Coefficients designed somewhere else and pasted in, which is how most filters in a laboratory
// arrive: [b, a] = butter(4, 6/(1000/2)) in MATLAB, or scipy.signal.butter(4, 6, fs=1000).
//
// UP TO ABOUT ORDER 6, AND NO FURTHER: the coefficients of a narrow-band design span twenty orders
// of magnitude and a double cannot hold their differences. The last line printed is the
// demonstration -- an order-8 design as sections and as the polynomial they multiply out to, on the
// same step. The expanded form wanders between 0.598 and 1.069 instead of settling on a DC gain of
// 1.00 at every run length from 500 to 200000 samples, and at order 10 it diverges to NaN. Paste
// the sos matrix rather than [b, a].

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numbers>
#include <vector>

#include "rtb/Filter/All.h"

int main(int argc, char* argv[]) {
    using namespace rtb::filter;

    constexpr double rateHz = 1000.0;
    constexpr std::size_t count = 4000;

    const std::vector<double> b{ 1.2023116209030059e-07, 4.809246483612023e-07, 7.213869725418035e-07,
                                 4.809246483612023e-07, 1.2023116209030059e-07 };
    const std::vector<double> a{ 1.0, -3.90149030263364, 5.709294001762513, -3.713979922239714,
                                 0.9061781468094345 };

    // The three-argument form records the rate, so that freqz knows what a hertz is.
    const TransferFunction<double> pasted(b, a, rateHz);
    DirectFormFilter<double> lowPass(pasted);
    std::cout << "order " << lowPass.getOrder() << ", " << pasted.getNumeratorSize()
              << " numerator and " << pasted.getDenominatorSize() << " denominator coefficients\n";

    // A constant in, so that the settled output is the DC gain sum(b)/sum(a), which is 1 for a
    // low-pass and is the one number that says whether the paste survived the copy.
    std::vector<double> filtered(count);
    for (std::size_t i = 0; i < count; ++i)
        filtered[i] = lowPass.filter(1.0);
    const double dcGain = filtered.back();

    lowPass.resetState();
    double line = 0.0;
    for (std::size_t i = 0; i < count; ++i)
        line = lowPass.filter(std::sin(2.0 * std::numbers::pi * 50.0 * static_cast<double>(i) / rateHz));

    // 8000 samples and not count: 6 Hz at 2000 Hz is a slower transient MEASURED IN SAMPLES, and
    // the sections are still 2.3e-7 short of their DC gain at 4000.
    constexpr double steepRateHz = 2000.0;
    constexpr std::size_t steepCount = 8000;
    const SosParameters<double> steep = butterworthLowPass<double>(8, 6.0, steepRateHz);
    TransferFunction<double> expanded(std::vector<double>{ 1.0 }, std::vector<double>{ 1.0 }, steepRateHz);
    for (const BiquadCoefficients<double>& section : steep.sections)
        expanded = expanded
                 * TransferFunction<double>(std::vector<double>{ section.b0, section.b1, section.b2 },
                                            std::vector<double>{ 1.0, section.a1, section.a2 }, steepRateHz);
    DirectFormFilter<double> asOnePolynomial(expanded);
    SosFilter<double> asSections(steep);
    double onePolynomial = 0.0;
    double inSections = 0.0;
    for (std::size_t i = 0; i < steepCount; ++i) {
        onePolynomial = asOnePolynomial.filter(1.0);
        inSections = asSections.filter(1.0);
    }

    std::cout << "DC gain " << dcGain << ", off 1 by " << dcGain - 1.0 << "\n"
              << "gain at 6 Hz " << 20.0 * std::log10(std::abs(responseAtHz(pasted, 6.0))) << " dB\n"
              << "last sample of a unit 50 Hz sine " << line << "\n"
              << "order 8 at " << steepRateHz << " Hz on a step, after " << steepCount
              << " samples: expanded " << onePolynomial << ", in sections " << inSections << "\n";

    if (argc > 1) {
        std::ofstream csv(argv[1]);
        csv.precision(17);
        csv << "sample,step,filtered\n";
        for (std::size_t i = 0; i < count; ++i)
            csv << i << ",1," << filtered[i] << '\n';
        std::cout << "wrote " << argv[1] << "\n";
    }

    if (std::abs(dcGain - 1.0) > 1e-6) {
        std::cerr << "expected a DC gain of 1, got " << dcGain << "\n";
        return EXIT_FAILURE;
    }
    // Only the half that is supposed to work is asserted: a test that pinned the expanded form's
    // number would be pinning the damage the header comment is warning about.
    if (std::abs(inSections - 1.0) > 1e-9) {
        std::cerr << "expected the order-8 sections to settle on a DC gain of 1, got " << inSections << "\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
