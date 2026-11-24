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

// The designers. Every oracle is scipy, committed by tools/goldens/designer.py, or a closed-form
// identity that holds for a Butterworth whatever the implementation. The golden sections are
// compared SORTED, because scipy and this library order a cascade differently.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
#include <numbers>
#include <string>
#include <vector>

#include "rtb/Filter/Designer.h"
#include "rtb/Filter/Types.h"
#include "support/Check.h"
#include "support/goldens/Designer.h"
#include "support/goldens/ResponseGrid.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    constexpr double pi = 3.14159265358979323846;

    [[nodiscard]] double radiansPerSample(double frequencyHz, double sampleRateHz) {
        return 2.0 * pi * frequencyHz / sampleRateHz;
    }

    // H(z) of a cascade as the product of the section responses, never as an expanded polynomial.
    template <std::floating_point T>
    [[nodiscard]] std::complex<double> responseAt(const SosParameters<T>& design, double radians) {
        const std::complex<double> zInverse(std::cos(radians), -std::sin(radians));
        std::complex<double> response(1.0, 0.0);
        for (const BiquadCoefficients<T>& section : design.sections) {
            const std::complex<double> numerator =
                static_cast<double>(section.b0)
                + zInverse * (static_cast<double>(section.b1) + zInverse * static_cast<double>(section.b2));
            const std::complex<double> denominator =
                1.0 + zInverse * (static_cast<double>(section.a1) + zInverse * static_cast<double>(section.a2));
            response *= numerator / denominator;
        }
        return response;
    }

    template <std::floating_point T>
    [[nodiscard]] double gainDbAt(const SosParameters<T>& design, double frequencyHz) {
        return 20.0 * std::log10(std::abs(responseAt(design, radiansPerSample(frequencyHz, design.sampleRateHz))));
    }

    // scipy lays an sos row out as b0, b1, b2, a0, a1, a2.
    [[nodiscard]] std::pair<double, double> goldenDenominator(const goldens::SosDesign& golden, std::size_t k) {
        return { golden.sections[6 * k + 4], golden.sections[6 * k + 5] };
    }

    // Sorted, so that two orderings of the same design compare equal.
    template <std::floating_point T>
    [[nodiscard]] std::vector<std::pair<double, double>> sortedDenominators(const SosParameters<T>& design) {
        std::vector<std::pair<double, double>> denominators;
        denominators.reserve(design.sections.size());
        for (const BiquadCoefficients<T>& section : design.sections)
            denominators.emplace_back(static_cast<double>(section.a1), static_cast<double>(section.a2));
        std::sort(denominators.begin(), denominators.end());
        return denominators;
    }

    [[nodiscard]] std::vector<std::pair<double, double>> sortedGoldenDenominators(const goldens::SosDesign& golden) {
        std::vector<std::pair<double, double>> denominators;
        denominators.reserve(golden.sectionCount);
        for (std::size_t k = 0; k < golden.sectionCount; ++k)
            denominators.push_back(goldenDenominator(golden, k));
        std::sort(denominators.begin(), denominators.end());
        return denominators;
    }

    [[nodiscard]] SosParameters<double> butterworthBand(const goldens::SosDesign& golden) {
        if (std::strcmp(golden.response, "bandPass") == 0)
            return butterworthBandPass<double>(golden.order, golden.firstHz, golden.secondHz,
                                               golden.sampleRateHz);
        return butterworthBandStop<double>(golden.order, golden.firstHz, golden.secondHz,
                                           golden.sampleRateHz);
    }

    [[nodiscard]] std::string describe(const goldens::SosDesign& golden) {
        return std::string(" for ") + golden.name;
    }

    // Two phases a round-off apart that straddle pi differ by 2*pi as plain numbers.
    [[nodiscard]] double wrappedPhaseDifference(double a, double b) {
        double difference = std::fmod(a - b, 2.0 * pi);
        if (difference > pi)
            difference -= 2.0 * pi;
        if (difference < -pi)
            difference += 2.0 * pi;
        return difference;
    }

    // The magnitude is compared ABSOLUTELY, because at the top of the grid an order-10 low-pass is
    // at 1e-40; the phase only where the magnitude means anything.
    template <std::floating_point T>
    [[nodiscard]] bool matchesGolden(const SosParameters<T>& design, const goldens::SosDesign& golden,
                                     double denominatorTolerance, double responseTolerance) {
        bool failed{ false };
        const std::string label = describe(golden);
        failed |= check(design.sections.size() == golden.sectionCount,
                        "the design has " + std::to_string(golden.sectionCount) + " sections" + label);
        if (design.sections.size() != golden.sectionCount)
            return failed;

        const std::vector<std::pair<double, double>> got(sortedDenominators(design));
        const std::vector<std::pair<double, double>> want(sortedGoldenDenominators(golden));
        double worstDenominator{ 0.0 };
        for (std::size_t k = 0; k < got.size(); ++k) {
            const double scaleA1 = std::max(std::abs(want[k].first), 1.0);
            const double scaleA2 = std::max(std::abs(want[k].second), 1.0);
            worstDenominator = std::max(worstDenominator, std::abs(got[k].first - want[k].first) / scaleA1);
            worstDenominator = std::max(worstDenominator, std::abs(got[k].second - want[k].second) / scaleA2);
        }
        failed |= check(worstDenominator <= denominatorTolerance,
                        "the section denominators match scipy to " + atFullPrecision(denominatorTolerance)
                            + ", worst " + atFullPrecision(worstDenominator) + label);

        double worstMagnitude{ 0.0 };
        double worstPhase{ 0.0 };
        for (std::size_t i = 0; i < goldens::responseGridPointCount; ++i) {
            const double frequencyHz = goldens::responseGridNormalised[i] * golden.sampleRateHz;
            const std::complex<double> response(
                responseAt(design, radiansPerSample(frequencyHz, golden.sampleRateHz)));
            worstMagnitude = std::max(worstMagnitude, std::abs(std::abs(response) - golden.magnitude[i]));
            if (golden.magnitude[i] > 1e-6) {
                worstPhase = std::max(
                    worstPhase, std::abs(wrappedPhaseDifference(std::arg(response), golden.phaseRad[i])));
            }
        }
        failed |= check(worstMagnitude <= responseTolerance,
                        "the magnitude matches sosfreqz to " + atFullPrecision(responseTolerance)
                            + ", worst " + atFullPrecision(worstMagnitude) + label);
        failed |= check(worstPhase <= responseTolerance,
                        "and the phase does too, worst " + atFullPrecision(worstPhase) + label);
        return failed;
    }

    int runLowPassMatchesScipy() {
        bool failed{ false };
        // Measured 2.9e-15 on the denominators and 5.4e-11 on the response over these eighty
        // designs, the response band being the cancellation in 1 + a1 + a2 at 0.5 Hz on 1000 Hz.
        std::size_t compared{ 0 };
        for (const goldens::SosDesign& golden : goldens::sosDesigns) {
            if (std::strcmp(golden.response, "lowPass") != 0)
                continue;
            ++compared;
            failed |= matchesGolden(butterworthLowPass<double>(golden.order, golden.firstHz, golden.sampleRateHz),
                                    golden, 1e-12, 1e-9);
        }
        failed |= check(compared == 80, "eighty low-pass designs were compared, not none");
        return failed ? 1 : 0;
    }

    int runGainAtCutoffIsMinusThreeDb() {
        bool failed{ false };
        // Odd orders included, because that is where the formula earns its (N mod 2) term.
        std::size_t compared{ 0 };
        double worst{ 0.0 };
        for (const goldens::SosDesign& golden : goldens::sosDesigns) {
            if (std::strcmp(golden.response, "lowPass") != 0)
                continue;
            ++compared;
            const SosParameters<double> design(
                butterworthLowPass<double>(golden.order, golden.firstHz, golden.sampleRateHz));
            const double gotDb = gainDbAt(design, golden.firstHz);
            worst = std::max(worst, std::abs(gotDb - goldens::minusThreeDecibels));
            failed |= checkClose(gotDb, goldens::minusThreeDecibels, 0.001,
                                 "the gain at the cutoff is -3.0103 dB" + describe(golden));
        }
        failed |= check(compared == 80, "eighty low-pass designs were measured");
        std::cout << "\tworst deviation from -3.0103 dB over the eighty designs: "
                  << atFullPrecision(worst) << " dB" << std::endl;
        return failed ? 1 : 0;
    }

    int runOddOrdersAreSupported() {
        bool failed{ false };
        // Rounding the order up gives floor(N/2) + 1 second-order sections and passes the count.
        for (std::size_t order : { std::size_t{ 1 }, std::size_t{ 3 }, std::size_t{ 5 },
                                   std::size_t{ 7 }, std::size_t{ 9 } }) {
            const SosParameters<double> design(butterworthLowPass<double>(order, 6.0, 1000.0));
            const std::string label = " at order " + std::to_string(order);
            failed |= check(design.sections.size() == order / 2 + 1,
                            "an odd order has ceil(order/2) sections" + label);
            if (design.sections.empty())
                continue;
            failed |= checkClose(design.sections.front().b2, 0.0, 0.0,
                                 "the leading section has b2 == 0" + label);
            failed |= checkClose(design.sections.front().a2, 0.0, 0.0,
                                 "and a2 == 0, so it is genuinely first order" + label);
            for (std::size_t k = 1; k < design.sections.size(); ++k) {
                failed |= check(design.sections[k].a2 != 0.0,
                                "section " + std::to_string(k) + " is second order" + label);
            }
            failed |= check(butterworthDampingRatios(order).size() == order / 2,
                            "and the prototype reports order/2 damping ratios" + label);
        }
        for (std::size_t order : { std::size_t{ 2 }, std::size_t{ 4 }, std::size_t{ 6 },
                                   std::size_t{ 8 }, std::size_t{ 10 } }) {
            const SosParameters<double> design(butterworthLowPass<double>(order, 6.0, 1000.0));
            const std::string label = " at order " + std::to_string(order);
            failed |= check(design.sections.size() == order / 2, "an even order is order/2 sections" + label);
            bool anyFirstOrder{ false };
            for (const BiquadCoefficients<double>& section : design.sections)
                anyFirstOrder = anyFirstOrder || (section.a2 == 0.0);
            failed |= check(!anyFirstOrder, "and none of them is first order" + label);
        }
        return failed ? 1 : 0;
    }

    int runAllSectionsAreStable() {
        bool failed{ false };
        // Including 0.0005 and 0.449 of the sample rate, where a bilinear design is worst off.
        std::size_t compared{ 0 };
        for (const goldens::SosDesign& golden : goldens::sosDesigns) {
            if (std::strcmp(golden.response, "lowPass") != 0)
                continue;
            ++compared;
            const SosParameters<double> design(
                butterworthLowPass<double>(golden.order, golden.firstHz, golden.sampleRateHz));
            failed |= check(isStable(design), "every section passes the Jury condition" + describe(golden));
            // Measured worst 4.9e-11 at order 9 of 0.5 Hz at 1 kHz, 2e-16 at 6 Hz and above.
            failed |= checkCloseRel(std::abs(responseAt(design, 0.0)), 1.0, 1e-9,
                                    "and the DC gain is 1" + describe(golden));
        }
        failed |= check(compared == 80, "eighty low-pass designs were checked");
        return failed ? 1 : 0;
    }

    int runPassbandIsMaximallyFlat() {
        bool failed{ false };
        // The maximally flat magnitude 1/sqrt(1 + (W/Wc)^(2N)) in the PRE-WARPED W = tan(pi*f/fs).
        for (double cutoffHz : { 6.0, 100.0 }) {
            const double sampleRateHz = 1000.0;
            const double warpedCutoff = std::tan(pi * cutoffHz / sampleRateHz);
            for (std::size_t order = 1; order <= 10; ++order) {
                const SosParameters<double> design(butterworthLowPass<double>(order, cutoffHz, sampleRateHz));
                double worst{ 0.0 };
                for (std::size_t i = 0; i < 100; ++i) {
                    const double fraction = static_cast<double>(i) / 99.0;
                    const double frequencyHz =
                        std::min(0.01 * cutoffHz * std::pow(1000.0, fraction), 0.499 * sampleRateHz);
                    const double warped = std::tan(pi * frequencyHz / sampleRateHz);
                    const double want =
                        1.0 / std::sqrt(1.0 + std::pow(warped / warpedCutoff, 2.0 * static_cast<double>(order)));
                    const double got = std::abs(responseAt(design, radiansPerSample(frequencyHz, sampleRateHz)));
                    worst = std::max(worst, std::abs(20.0 * std::log10(got) - 20.0 * std::log10(want)));
                }
                failed |= check(worst < 0.01,
                                "order " + std::to_string(order) + " at " + std::to_string(static_cast<int>(cutoffHz))
                                    + " Hz is the maximally flat magnitude to 0.01 dB, worst "
                                    + atFullPrecision(worst));
            }
        }
        return failed ? 1 : 0;
    }

    int runFloatDesignsAreUsable() {
        bool failed{ false };
        // A float design has to be the double one rounded once, not a chain of float intermediates.
        for (std::size_t order = 1; order <= 10; ++order) {
            const SosParameters<float> single(butterworthLowPass<float>(order, 6.0, 2000.0));
            const SosParameters<double> twice(butterworthLowPass<double>(order, 6.0, 2000.0));
            const std::string label = " at order " + std::to_string(order);
            failed |= check(single.sections.size() == twice.sections.size(),
                            "the float design has the same sections as the double one" + label);
            failed |= check(isStable(single), "and every float section is stable" + label);
            double worst{ 0.0 };
            for (std::size_t k = 0; k < single.sections.size() && k < twice.sections.size(); ++k) {
                const BiquadCoefficients<float>& f = single.sections[k];
                const BiquadCoefficients<double>& d = twice.sections[k];
                const float wanted[]{ static_cast<float>(d.b0), static_cast<float>(d.b1),
                                      static_cast<float>(d.b2), static_cast<float>(d.a1),
                                      static_cast<float>(d.a2) };
                const float got[]{ f.b0, f.b1, f.b2, f.a1, f.a2 };
                for (std::size_t i = 0; i < 5; ++i)
                    worst = std::max(worst, static_cast<double>(std::abs(got[i] - wanted[i])));
            }
            failed |= checkClose(worst, 0.0, 0.0,
                                 "and each coefficient is the double coefficient rounded once" + label);
            // Measured DC-gain spread 4.4e-4 on float sections at this ratio for orders 2 to 10.
            failed |= checkClose(std::abs(responseAt(single, 0.0)), 1.0, 1e-3,
                                 "the float design still passes DC at unit gain" + label);
        }
        // Lower, and rounding to float corrupts the DC gain while every section stays stable:
        // measured 3.3 dB low at order 4 and fc/fs = 5e-5. That is refused, and only in float.
        failed |= checkThrows([] { return butterworthLowPass<float>(4, 0.1, 2000.0); }, "cutoffHz=0.1",
                              "a float low-pass whose rounded coefficients lose unit DC gain is refused");
        failed |= checkThrows([] { return lowPassBiquad<float>(0.1, 2000.0, 0.7071); }, "cutoffHz=0.1",
                              "and so is the single section");
        failed |= checkClose(std::abs(responseAt(butterworthLowPass<double>(4, 0.1, 2000.0), 0.0)), 1.0, 1e-6,
                             "while the same design in double passes DC at unit gain");
        return failed ? 1 : 0;
    }

    // The phrases asserted below are the offending value AS PRINTED, not the prose around it.

    int runRejectsZeroOrder() {
        bool failed{ false };
        failed |= checkThrows([] { return butterworthLowPass<double>(0, 6.0, 1000.0); }, "order=0",
                              "butterworthLowPass rejects order 0 and says so");
        failed |= checkThrows([] { return butterworthLowPass<float>(0, 6.0, 1000.0); }, "order=0",
                              "and the float design rejects it too");
        // A check written as order <= 1 would pass the throws above and lose order 1 silently.
        const SosParameters<double> smallest(butterworthLowPass<double>(1, 6.0, 1000.0));
        failed |= check(smallest.sections.size() == 1, "and order 1 designs one section rather than throwing");
        return failed ? 1 : 0;
    }

    int runRejectsNonPositiveCutoff() {
        bool failed{ false };
        failed |= checkThrows([] { return butterworthLowPass<double>(4, 0.0, 1000.0); }, "cutoffHz=0",
                              "a zero cutoff is rejected");
        failed |= checkThrows([] { return butterworthLowPass<double>(4, -6.0, 1000.0); }, "cutoffHz=-6",
                              "and a negative one, named");
        failed |= checkThrows([] { return lowPassBiquad<double>(-6.0, 1000.0, 0.7071); }, "cutoffHz=-6",
                              "the single section rejects it as well");
        failed |= checkThrows([] { return firstOrderLowPassBiquad<double>(0.0, 1000.0); }, "cutoffHz=0",
                              "and so does the first-order section");
        failed |= checkThrows([] { return firstOrderHighPassBiquad<double>(0.0, 1000.0); },
                              "firstOrderHighPassBiquad", "the first-order high-pass names itself");
        failed |= checkThrows([] { return firstOrderHighPassBiquad<double>(0.0, 1000.0); }, "cutoffHz=0",
                              "and the cutoff it refused");
        // A NaN cutoff produces a design made entirely of NaNs, which never recovers downstream.
        failed |= checkThrows([] {
            return butterworthLowPass<double>(4, std::numeric_limits<double>::quiet_NaN(), 1000.0);
        }, "cutoffHz=nan", "a NaN cutoff is rejected, which a negated comparison would let through");
        return failed ? 1 : 0;
    }

    int runRejectsCutoffAtOrAboveNyquist() {
        bool failed{ false };
        // AT Nyquist as well as above: the pre-warp tan(pi*fc/fs) is infinite at fs/2.
        failed |= checkThrows([] { return butterworthLowPass<double>(4, 500.0, 1000.0); }, "cutoffHz=500",
                              "a cutoff exactly at Nyquist is rejected");
        failed |= checkThrows([] { return butterworthLowPass<double>(4, 600.0, 1000.0); }, "cutoffHz=600",
                              "and one above it, named with its sample rate");
        failed |= checkThrows([] { return butterworthLowPass<double>(4, 600.0, 1000.0); }, "sampleRateHz=1000",
                              "the message names the sample rate the limit came from");
        failed |= checkThrows([] { return lowPassBiquad<double>(500.0, 1000.0, 0.7071); }, "cutoffHz=500",
                              "the single section rejects Nyquist too");
        failed |= checkThrows([] { return firstOrderHighPassBiquad<double>(500.0, 1000.0); },
                              "cutoffHz=500", "and so does the first-order high-pass");
        const SosParameters<double> nearNyquist(butterworthLowPass<double>(4, 499.0, 1000.0));
        failed |= check(isStable(nearNyquist), "and a cutoff just below Nyquist still designs a stable filter");
        return failed ? 1 : 0;
    }

    int runRejectsNonPositiveSampleRate() {
        bool failed{ false };
        failed |= checkThrows([] { return butterworthLowPass<double>(4, 6.0, 0.0); }, "sampleRateHz=0",
                              "a zero sample rate is rejected");
        failed |= checkThrows([] { return butterworthLowPass<double>(4, 6.0, -1000.0); }, "sampleRateHz=-1000",
                              "and a negative one, named");
        failed |= checkThrows([] {
            return butterworthLowPass<double>(4, 6.0, std::numeric_limits<double>::infinity());
        }, "sampleRateHz=inf", "an infinite sample rate is rejected");
        failed |= checkThrows([] {
            return butterworthLowPass<double>(4, 6.0, std::numeric_limits<double>::quiet_NaN());
        }, "sampleRateHz=nan", "and a NaN one");
        failed |= checkThrows([] { return firstOrderLowPassBiquad<double>(6.0, -1000.0); }, "sampleRateHz=-1000",
                              "the first-order section rejects it as well");
        failed |= checkThrows([] { return firstOrderHighPassBiquad<double>(6.0, -1000.0); },
                              "sampleRateHz=-1000", "and the first-order high-pass");
        failed |= checkThrows([] { return lowPassBiquad<double>(6.0, 1000.0, 0.0); }, "qualityFactor=0",
                              "a zero quality factor is rejected rather than dividing by zero");
        failed |= checkThrows([] { return lowPassBiquad<double>(6.0, 1000.0, -1.0); }, "qualityFactor=-1",
                              "and a negative one, which designs an unstable section");
        // At 1e15 the damping term K/Q falls below half an ulp of 1 + K^2 and a2 comes out 1.
        failed |= checkThrows([] { return lowPassBiquad<double>(6.0, 1000.0, 1e15); }, "is unstable",
                              "a section whose poles reach the unit circle is rejected");
        failed |= checkThrows([] { return lowPassBiquad<double>(6.0, 1000.0, 1e15); }, "a2=1",
                              "and the message names the coefficient that put them there");
        // 1e14 still designs, so the check is not rejecting everything above a round number.
        const BiquadCoefficients<double> sharp(lowPassBiquad<double>(6.0, 1000.0, 1e14));
        failed |= check(isStable(sharp), "a quality factor of 1e14 still designs a stable section");
        return failed ? 1 : 0;
    }

    // Returns how many rows it compared, so a filter string that matches nothing fails its case.
    [[nodiscard]] std::size_t compareGoldens(const char* response, bool& failed, double denominatorTolerance,
                                             double responseTolerance) {
        std::size_t compared{ 0 };
        for (const goldens::SosDesign& golden : goldens::sosDesigns) {
            if (std::strcmp(golden.response, response) != 0)
                continue;
            ++compared;
            SosParameters<double> design;
            if (std::strcmp(response, "highPass") == 0)
                design = butterworthHighPass<double>(golden.order, golden.firstHz, golden.sampleRateHz);
            else if (std::strcmp(response, "bandPass") == 0)
                design = butterworthBandPass<double>(golden.order, golden.firstHz, golden.secondHz,
                                                     golden.sampleRateHz);
            else
                design = butterworthBandStop<double>(golden.order, golden.firstHz, golden.secondHz,
                                                     golden.sampleRateHz);
            failed = matchesGolden(design, golden, denominatorTolerance, responseTolerance) || failed;
        }
        return compared;
    }

    int runHighPassMatchesScipy() {
        bool failed{ false };
        const std::size_t compared = compareGoldens("highPass", failed, 1e-12, 1e-9);
        failed |= check(compared == 80, "eighty high-pass designs were compared, not none");
        // A high-pass is exactly zero at DC, its zeros sitting on z = 1.
        for (std::size_t order = 1; order <= 10; ++order) {
            const SosParameters<double> design(butterworthHighPass<double>(order, 100.0, 1000.0));
            failed |= checkClose(std::abs(responseAt(design, 0.0)), 0.0, 1e-15,
                                 "the gain at DC is zero at order " + std::to_string(order));
            failed |= checkCloseRel(std::abs(responseAt(design, pi)), 1.0, 1e-12,
                                    "and the gain at Nyquist is 1 at order " + std::to_string(order));
        }
        return failed ? 1 : 0;
    }

    int runBandPassMatchesScipy() {
        bool failed{ false };
        const std::size_t compared = compareGoldens("bandPass", failed, 1e-12, 1e-9);
        failed |= check(compared == 20, "twenty band-pass designs were compared, not none");
        for (const goldens::SosDesign& golden : goldens::sosDesigns) {
            if (std::strcmp(golden.response, "bandPass") != 0)
                continue;
            const SosParameters<double> design(butterworthBandPass<double>(
                golden.order, golden.firstHz, golden.secondHz, golden.sampleRateHz));
            // A band-pass has 2N poles in N sections and is exactly zero at DC and Nyquist.
            failed |= check(design.sections.size() == golden.order,
                            "a band-pass of prototype order N is N sections" + describe(golden));
            failed |= checkClose(std::abs(responseAt(design, 0.0)), 0.0, 1e-14, "zero at DC" + describe(golden));
            failed |= checkClose(std::abs(responseAt(design, pi)), 0.0, 1e-14,
                                 "and zero at Nyquist" + describe(golden));
        }
        return failed ? 1 : 0;
    }

    int runBandStopMatchesScipy() {
        bool failed{ false };
        const std::size_t compared = compareGoldens("bandStop", failed, 1e-12, 1e-9);
        failed |= check(compared == 20, "twenty band-stop designs were compared, not none");
        for (const goldens::SosDesign& golden : goldens::sosDesigns) {
            if (std::strcmp(golden.response, "bandStop") != 0)
                continue;
            const SosParameters<double> design(butterworthBandStop<double>(
                golden.order, golden.firstHz, golden.secondHz, golden.sampleRateHz));
            failed |= check(design.sections.size() == golden.order,
                            "a band-stop of prototype order N is N sections" + describe(golden));
            // A band-stop passes DC and Nyquist at unit gain, which is what makes it a stop band.
            failed |= checkCloseRel(std::abs(responseAt(design, 0.0)), 1.0, 1e-12,
                                    "unit gain at DC" + describe(golden));
            failed |= checkCloseRel(std::abs(responseAt(design, pi)), 1.0, 1e-9,
                                    "and at Nyquist" + describe(golden));
        }
        return failed ? 1 : 0;
    }

    int runBandEdgesAreMinusThreeDb() {
        bool failed{ false };
        // The committed edge magnitudes are scipy's own sosfreqz AT the edges, off the grid.
        std::size_t compared{ 0 };
        for (const goldens::SosDesign& golden : goldens::sosDesigns) {
            const bool isBand = std::strcmp(golden.response, "bandPass") == 0
                             || std::strcmp(golden.response, "bandStop") == 0;
            if (!isBand && std::strcmp(golden.response, "highPass") != 0)
                continue;
            ++compared;
            const SosParameters<double> design(
                isBand ? butterworthBand(golden)
                       : butterworthHighPass<double>(golden.order, golden.firstHz, golden.sampleRateHz));
            failed |= checkClose(gainDbAt(design, golden.firstHz), goldens::minusThreeDecibels, 0.001,
                                 "the lower edge is -3.0103 dB down" + describe(golden));
            failed |= checkCloseRel(std::abs(responseAt(design, radiansPerSample(golden.firstHz,
                                                                                golden.sampleRateHz))),
                                    golden.magnitudeAtFirstHz, 1e-9,
                                    "and it is scipy's own magnitude there" + describe(golden));
            if (!isBand)
                continue;
            failed |= checkClose(gainDbAt(design, golden.secondHz), goldens::minusThreeDecibels, 0.001,
                                 "the upper edge is -3.0103 dB down too" + describe(golden));
            failed |= checkCloseRel(std::abs(responseAt(design, radiansPerSample(golden.secondHz,
                                                                                golden.sampleRateHz))),
                                    golden.magnitudeAtSecondHz, 1e-9,
                                    "and scipy's magnitude there" + describe(golden));
        }
        failed |= check(compared == 120, "a hundred and twenty edges were measured, not none");
        return failed ? 1 : 0;
    }

    int runOddPrototypeOrderKeepsBothRealPoleRoots() {
        bool failed{ false };
        // The band transform sends an odd order's single REAL prototype pole to TWO roots of the
        // SAME section. Measured on the dropped-root implementation in Python: +3.8997 dB and
        // -9.9203 dB at the edges of 0.5 to 6 Hz at 100 Hz, against -3.0103 dB at both here.
        for (std::size_t prototypeOrder : { std::size_t{ 1 }, std::size_t{ 3 }, std::size_t{ 5 } }) {
            const std::string label = " at prototype order " + std::to_string(prototypeOrder);
            const SosParameters<double> wide(butterworthBandPass<double>(prototypeOrder, 0.5, 6.0, 100.0));
            failed |= check(wide.sections.size() == prototypeOrder,
                            "the wide band-pass has one section per prototype pole" + label);
            failed |= checkClose(gainDbAt(wide, 0.5), goldens::minusThreeDecibels, 0.001,
                                 "the lower edge of the wide band is -3.0103 dB, not +3.90" + label);
            failed |= checkClose(gainDbAt(wide, 6.0), goldens::minusThreeDecibels, 0.001,
                                 "and the upper edge is -3.0103 dB, not -9.92" + label);
            failed |= check(isStable(wide), "and every section of it is stable" + label);

            const SosParameters<double> stop(butterworthBandStop<double>(prototypeOrder, 0.5, 6.0, 100.0));
            failed |= checkClose(gainDbAt(stop, 0.5), goldens::minusThreeDecibels, 0.001,
                                 "the band-stop lower edge too" + label);
            failed |= checkClose(gainDbAt(stop, 6.0), goldens::minusThreeDecibels, 0.001,
                                 "and its upper edge" + label);

            // The narrow band is where the shortcut hides, so the case says which discriminates.
            const SosParameters<double> narrow(
                butterworthBandPass<double>(prototypeOrder, 48.0, 52.0, 10240.0));
            failed |= checkClose(gainDbAt(narrow, 48.0), goldens::minusThreeDecibels, 0.001,
                                 "the narrow 48-52 Hz band-pass is -3.0103 dB at its lower edge" + label);
        }
        return failed ? 1 : 0;
    }

    int runResponseSelectorDesignsAllFour() {
        bool failed{ false };
        // The selector has to be the four designers and nothing else, so this is zero tolerance.
        const double sampleRateHz = 1000.0;
        const SosParameters<double> lowPass(butterworth<double>(Response::LowPass, 4, 6.0, 0.0, sampleRateHz));
        const SosParameters<double> highPass(butterworth<double>(Response::HighPass, 3, 20.0, 0.0, sampleRateHz));
        const SosParameters<double> bandPass(butterworth<double>(Response::BandPass, 3, 4.0, 20.0, sampleRateHz));
        const SosParameters<double> bandStop(butterworth<double>(Response::BandStop, 2, 4.0, 20.0, sampleRateHz));
        const SosParameters<double> wantLowPass(butterworthLowPass<double>(4, 6.0, sampleRateHz));
        const SosParameters<double> wantHighPass(butterworthHighPass<double>(3, 20.0, sampleRateHz));
        const SosParameters<double> wantBandPass(butterworthBandPass<double>(3, 4.0, 20.0, sampleRateHz));
        const SosParameters<double> wantBandStop(butterworthBandStop<double>(2, 4.0, 20.0, sampleRateHz));

        const SosParameters<double>* got[]{ &lowPass, &highPass, &bandPass, &bandStop };
        const SosParameters<double>* want[]{ &wantLowPass, &wantHighPass, &wantBandPass, &wantBandStop };
        const char* names[]{ "LowPass", "HighPass", "BandPass", "BandStop" };
        for (std::size_t i = 0; i < 4; ++i) {
            const std::string label = std::string(" for Response::") + names[i];
            failed |= check(got[i]->sections.size() == want[i]->sections.size(),
                            "the selector designs the same number of sections" + label);
            for (std::size_t k = 0; k < got[i]->sections.size() && k < want[i]->sections.size(); ++k) {
                failed |= checkClose(got[i]->sections[k].a1, want[i]->sections[k].a1, 0.0,
                                     "and section " + std::to_string(k) + " denominator" + label);
                failed |= checkClose(got[i]->sections[k].b1, want[i]->sections[k].b1, 0.0,
                                     "and its numerator" + label);
            }
        }
        // secondHz is documented as ignored for the two single-edge responses.
        const SosParameters<double> withSecond(
            butterworth<double>(Response::LowPass, 4, 6.0, 20.0, sampleRateHz));
        failed |= checkClose(withSecond.sections.front().a1, lowPass.sections.front().a1, 0.0,
                             "secondHz is ignored for a low-pass, as documented");
        // A response read from a configuration file arrives as an integer and is cast.
        failed |= checkThrows([] {
            return butterworth<double>(static_cast<Response>(99), 2, 4.0, 20.0, 1000.0);
        }, "response=99", "a response that is not an enumerator is rejected naming its value");
        return failed ? 1 : 0;
    }

    int runRejectsInvertedBand() {
        bool failed{ false };
        failed |= checkThrows([] { return butterworthBandPass<double>(2, 20.0, 4.0, 1000.0); },
                              "lowHz=20", "an inverted band is rejected naming the lower edge");
        failed |= checkThrows([] { return butterworthBandPass<double>(2, 20.0, 4.0, 1000.0); },
                              "highHz=4", "and the upper edge it is above");
        failed |= checkThrows([] { return butterworthBandStop<double>(2, 20.0, 20.0, 1000.0); },
                              "highHz=20", "so is a band of zero width");
        failed |= checkThrows([] { return butterworthBandStop<double>(2, 0.0, 20.0, 1000.0); },
                              "lowHz=0", "and a band that starts at DC");
        failed |= checkThrows([] { return butterworthBandPass<double>(2, 100.0, 500.0, 1000.0); },
                              "highHz=500", "an upper edge at Nyquist is rejected");
        // "prototypeOrder=0" and not "order=0", which would pass as a substring of it.
        failed |= checkThrows([] { return butterworthBandPass<double>(0, 4.0, 20.0, 1000.0); },
                              "prototypeOrder=0", "and a zero prototype order, named as the caller spells it");
        failed |= checkThrows([] { return butterworthBandStop<double>(0, 4.0, 20.0, 1000.0); },
                              "prototypeOrder=0", "the band-stop names it the same way");
        failed |= checkThrows([] { return butterworthHighPass<double>(4, 500.0, 1000.0); },
                              "cutoffHz=500", "the high-pass rejects a cutoff at Nyquist too");
        failed |= checkThrows([] { return highPassBiquad<double>(6.0, 1000.0, 0.0); },
                              "qualityFactor=0", "and the high-pass section a zero quality factor");
        // The high-pass shares the low-pass denominator, so it degenerates the same way.
        failed |= checkThrows([] { return highPassBiquad<double>(6.0, 1000.0, 1e16); }, "is unstable",
                              "a high-pass section whose poles reach the unit circle is rejected");
        failed |= checkThrows([] { return highPassBiquad<double>(6.0, 1000.0, 1e16); }, "a2=1",
                              "naming the coefficient that put them there");
        failed |= checkThrows([] { return butterworthBandPass<double>(2, 100.0, 500.0, 1000.0); },
                              "sampleRateHz=1000", "the band message names the sample rate");
        return failed ? 1 : 0;
    }

    // The -3 dB width of a notch: the magnitude is monotone between the null and the shoulder.
    [[nodiscard]] double notchWidthHz(const BiquadCoefficients<double>& section, double centreHz,
                                      double sampleRateHz) {
        SosParameters<double> design;
        design.sampleRateHz = sampleRateHz;
        design.sections.push_back(section);
        const double halfPower = 1.0 / std::sqrt(2.0);
        const double edges[]{ 0.0, 0.4999 * sampleRateHz };
        double crossings[2]{ 0.0, 0.0 };
        for (std::size_t side = 0; side < 2; ++side) {
            double inside = centreHz;
            double outside = edges[side];
            for (int iteration = 0; iteration < 200; ++iteration) {
                const double middle = 0.5 * (inside + outside);
                if (std::abs(responseAt(design, radiansPerSample(middle, sampleRateHz))) < halfPower)
                    inside = middle;
                else
                    outside = middle;
            }
            crossings[side] = 0.5 * (inside + outside);
        }
        return crossings[1] - crossings[0];
    }

    int runNotchMatchesAnalytic() {
        bool failed{ false };
        // Analytic oracles, true for any Q and any centre.
        struct Configuration {
            double centreHz;
            double qualityFactor;
            double sampleRateHz;
            double widthTolerance;
        };
        // Measured disagreement with f0/Q: 1.7 per cent at f0/fs = 0.05 and 0.016 per cent at
        // 0.0049, the price of RBJ's alpha = sin(w0)/(2Q) where the analog form has a tangent.
        const Configuration configurations[]{
            { 50.0, 30.0, 1000.0, 0.035 }, { 50.0, 30.0, 10240.0, 0.001 },
            { 60.0, 10.0, 2000.0, 0.015 }, { 50.0, 5.0, 1000.0, 0.035 },
            { 49.87, 25.0, 2048.0, 0.005 },
        };
        for (const Configuration& configuration : configurations) {
            const BiquadCoefficients<double> notch(
                notchBiquad<double>(configuration.centreHz, configuration.qualityFactor,
                                    configuration.sampleRateHz));
            const BiquadCoefficients<double> peak(
                peakBiquad<double>(configuration.centreHz, configuration.qualityFactor,
                                   configuration.sampleRateHz));
            SosParameters<double> notchDesign;
            notchDesign.sampleRateHz = configuration.sampleRateHz;
            notchDesign.sections.push_back(notch);
            SosParameters<double> peakDesign;
            peakDesign.sampleRateHz = configuration.sampleRateHz;
            peakDesign.sections.push_back(peak);

            const std::string label = " at " + atFullPrecision(configuration.centreHz) + " Hz, Q="
                                    + atFullPrecision(configuration.qualityFactor) + ", "
                                    + std::to_string(static_cast<int>(configuration.sampleRateHz)) + " Hz";
            const double centreRadians =
                radiansPerSample(configuration.centreHz, configuration.sampleRateHz);
            failed |= checkCloseRel(std::abs(responseAt(notchDesign, 0.0)), 1.0, 1e-12,
                                    "the notch passes DC at unit gain" + label);
            failed |= checkCloseRel(std::abs(responseAt(notchDesign, pi)), 1.0, 1e-12,
                                    "and Nyquist at unit gain" + label);
            failed |= checkClose(std::abs(responseAt(notchDesign, centreRadians)), 0.0, 1e-10,
                                 "and is a null at its centre" + label);
            failed |= check(isStable(notch), "the notch section is stable" + label);

            failed |= checkClose(std::abs(responseAt(peakDesign, 0.0)), 0.0, 1e-15,
                                 "the peak is zero at DC" + label);
            failed |= checkClose(std::abs(responseAt(peakDesign, pi)), 0.0, 1e-15,
                                 "and at Nyquist" + label);
            failed |= checkCloseRel(std::abs(responseAt(peakDesign, centreRadians)), 1.0, 1e-12,
                                    "and unit gain at the centre" + label);

            // Their numerators sum to their shared denominator, so H_notch + H_peak is exactly 1.
            double worstSum{ 0.0 };
            for (std::size_t i = 0; i < goldens::responseGridPointCount; ++i) {
                const double radians = 2.0 * pi * goldens::responseGridNormalised[i];
                const std::complex<double> sum(responseAt(notchDesign, radians)
                                               + responseAt(peakDesign, radians));
                worstSum = std::max(worstSum, std::abs(sum - std::complex<double>(1.0, 0.0)));
            }
            // The band is what EVALUATING it costs: measured worst 1.7e-12 over the five.
            failed |= checkClose(worstSum, 0.0, 1e-11, "notch plus peak is exactly 1 everywhere" + label);

            const double width = notchWidthHz(notch, configuration.centreHz, configuration.sampleRateHz);
            const double wanted = configuration.centreHz / configuration.qualityFactor;
            failed |= checkCloseRel(width, wanted, configuration.widthTolerance,
                                    "and the -3 dB width is centreHz/Q" + label);
        }
        return failed ? 1 : 0;
    }

    int runHarmonicNotchBankPreservesDc() {
        bool failed{ false };
        for (double sampleRateHz : { 1000.0, 2000.0, 10240.0 }) {
            const std::size_t asked = 6;
            const SosParameters<double> bank(harmonicNotchBank<double>(50.0, 30.0, sampleRateHz, asked));
            const std::string label = " at " + std::to_string(static_cast<int>(sampleRateHz)) + " Hz";
            std::size_t expected{ 0 };
            while (expected < asked && 50.0 * static_cast<double>(expected + 1) < 0.5 * sampleRateHz)
                ++expected;
            failed |= check(bank.sections.size() == expected,
                            "the bank holds the " + std::to_string(expected)
                                + " harmonics that fit below Nyquist" + label);
            failed |= checkCloseRel(std::abs(responseAt(bank, 0.0)), 1.0, 1e-12,
                                    "DC comes through at unit gain" + label);
            failed |= checkCloseRel(std::abs(responseAt(bank, pi)), 1.0, 1e-12,
                                    "and so does Nyquist" + label);
            failed |= check(isStable(bank), "every section is stable" + label);
            for (std::size_t harmonic = 1; harmonic <= bank.sections.size(); ++harmonic) {
                const double centreHz = 50.0 * static_cast<double>(harmonic);
                failed |= checkClose(std::abs(responseAt(bank, radiansPerSample(centreHz, sampleRateHz))),
                                     0.0, 1e-10,
                                     "harmonic " + std::to_string(harmonic) + " is nulled" + label);
            }
            // 75 Hz is the worst place between two notches: measured 0.26 to 0.29 per cent down
            // at Q = 30 with six notches, which is a statement about Q and not about arithmetic.
            failed |= checkCloseRel(std::abs(responseAt(bank, radiansPerSample(75.0, sampleRateHz))), 1.0,
                                    5e-3, "and 75 Hz, between two notches, is left alone" + label);
        }
        // More harmonics than fit: it stops rather than folding them down.
        const SosParameters<double> clipped(harmonicNotchBank<double>(50.0, 30.0, 1000.0, 40));
        failed |= check(clipped.sections.size() == 9,
                        "forty harmonics of 50 Hz at 1 kHz is the nine below Nyquist");
        // "All of them": the count is a ceiling, and nothing is reserved for harmonics that do not fit.
        const SosParameters<double> all(
            harmonicNotchBank<double>(50.0, 30.0, 1000.0, std::numeric_limits<std::size_t>::max()));
        failed |= check(all.sections.size() == 9, "and so is the largest count there is");
        failed |= checkThrows([] { return harmonicNotchBank<double>(50.0, 30.0, 1000.0, 0); },
                              "harmonics=0", "and zero harmonics is rejected naming the argument");
        // "centreHz", not "cutoffHz": a notch has no cutoff argument.
        failed |= checkThrows([] { return notchBiquad<double>(500.0, 30.0, 1000.0); }, "centreHz=500",
                              "a notch at Nyquist is rejected, naming the argument the caller passed");
        failed |= checkThrows([] { return peakBiquad<double>(500.0, 30.0, 1000.0); }, "centreHz=500",
                              "and so is a peak there");
        failed |= checkThrows([] { return harmonicNotchBank<double>(600.0, 30.0, 1000.0, 5); },
                              "fundamentalHz=600", "a fundamental above Nyquist is rejected by its own name");
        failed |= checkThrows([] { return peakBiquad<double>(50.0, 0.0, 1000.0); }, "qualityFactor=0",
                              "and a peak with a zero quality factor");
        // At 1e16 alpha vanishes below half an ulp of 1 and the "notch" becomes an all-pass.
        failed |= checkThrows([] { return notchBiquad<double>(50.0, 1e16, 1000.0); }, "is unstable",
                              "a notch whose poles reach the unit circle is rejected");
        failed |= checkThrows([] { return peakBiquad<double>(50.0, 1e16, 1000.0); }, "is unstable",
                              "and so is the peak that shares its denominator");
        // 1e12 still designs, so the check is not rejecting every sharp notch.
        const BiquadCoefficients<double> sharpNotch(notchBiquad<double>(50.0, 1e12, 1000.0));
        failed |= check(isStable(sharpNotch), "a quality factor of 1e12 still designs a stable notch");
        return failed ? 1 : 0;
    }

    int runHarmonicNotchBankAcceptsNonIntegerFundamental() {
        bool failed{ false };
        // 49.87 Hz at 1000 Hz is 20.052... samples per period, which no comb filter can notch.
        struct Configuration {
            double fundamentalHz;
            double sampleRateHz;
            std::size_t harmonics;
        };
        const Configuration configurations[]{ { 49.87, 1000.0, 5 }, { 49.87, 2048.0, 8 },
                                              { 60.13, 2000.0, 6 }, { 50.0 / 3.0, 1000.0, 4 } };
        for (const Configuration& configuration : configurations) {
            const SosParameters<double> bank(harmonicNotchBank<double>(
                configuration.fundamentalHz, 30.0, configuration.sampleRateHz, configuration.harmonics));
            const std::string label = " for " + atFullPrecision(configuration.fundamentalHz) + " Hz at "
                                    + std::to_string(static_cast<int>(configuration.sampleRateHz)) + " Hz";
            failed |= check(bank.sections.size() == configuration.harmonics,
                            "every harmonic asked for fits below Nyquist" + label);
            failed |= checkCloseRel(std::abs(responseAt(bank, 0.0)), 1.0, 1e-12,
                                    "the DC gain is still exactly 1" + label);
            double worstNull{ 0.0 };
            for (std::size_t harmonic = 1; harmonic <= bank.sections.size(); ++harmonic) {
                const double centreHz = static_cast<double>(harmonic) * configuration.fundamentalHz;
                worstNull = std::max(worstNull,
                                     std::abs(responseAt(bank, radiansPerSample(
                                                                   centreHz, configuration.sampleRateHz))));
            }
            failed |= checkClose(worstNull, 0.0, 1e-10, "and every harmonic is nulled" + label);
        }
        // The SECTIONS too: the bank against the notches it is made of, at zero tolerance.
        const SosParameters<double> bank(harmonicNotchBank<double>(49.87, 25.0, 1000.0, 4));
        for (std::size_t harmonic = 1; harmonic <= bank.sections.size(); ++harmonic) {
            const BiquadCoefficients<double> alone(
                notchBiquad<double>(static_cast<double>(harmonic) * 49.87, 25.0, 1000.0));
            failed |= checkClose(bank.sections[harmonic - 1].a1, alone.a1, 0.0,
                                 "section " + std::to_string(harmonic - 1) + " is notchBiquad's own a1");
            failed |= checkClose(bank.sections[harmonic - 1].b1, alone.b1, 0.0, "and its own b1");
        }
        return failed ? 1 : 0;
    }

    int runMultiPassCorrection() {
        bool failed{ false };
        // A design made at cutoffHz/C and applied `passes` times is 3.0103 dB down at cutoffHz.
        // Measured 0.0028 dB at fc/fs = 0.006; what is left is the bilinear warping of an ANALOG
        // identity, already 0.031 dB at 0.02.
        const double sampleRateHz = 1000.0;
        const double cutoffHz = 6.0;
        for (std::size_t passes : { std::size_t{ 2 }, std::size_t{ 4 } }) {
            for (std::size_t order = 1; order <= 6; ++order) {
                const double correction = multiPassCutoffCorrection(order, passes);
                const SosParameters<double> design(
                    butterworthLowPass<double>(order, cutoffHz / correction, sampleRateHz));
                const std::string label = " at order " + std::to_string(order) + " over "
                                        + std::to_string(passes) + " passes";
                failed |= check(correction > 0.0 && correction < 1.0,
                                "the correction is between 0 and 1, so the design is widened" + label);
                failed |= checkClose(static_cast<double>(passes) * gainDbAt(design, cutoffHz),
                                     goldens::minusThreeDecibels, 0.01,
                                     "and the combined gain at the cutoff is -3.0103 dB" + label);
            }
        }
        // One pass must leave the cutoff alone, or a caller moves a filter that was already right.
        for (std::size_t order = 1; order <= 6; ++order) {
            failed |= checkClose(multiPassCutoffCorrection(order, 1), 1.0, 0.0,
                                 "one pass corrects by exactly 1 at order " + std::to_string(order));
        }
        // Printed, not asserted: how far the identity drifts as the cutoff climbs.
        for (double ratio : { 0.006, 0.02, 0.05 }) {
            const double fastCutoffHz = ratio * sampleRateHz;
            const double correction = multiPassCutoffCorrection(1, 4);
            const SosParameters<double> design(
                butterworthLowPass<double>(1, fastCutoffHz / correction, sampleRateHz));
            std::cout << "\tmeasured four-pass first-order gain at fc/fs=" << atFullPrecision(ratio) << ": "
                      << atFullPrecision(4.0 * gainDbAt(design, fastCutoffHz)) << " dB" << std::endl;
        }
        failed |= checkThrows([] { return multiPassCutoffCorrection(0, 2); }, "order=0",
                              "a zero order is rejected");
        // A pass count where 2^(1/passes) rounds to 1 gives a correction of 0 and infinite cutoff.
        failed |= checkThrows([] { return multiPassCutoffCorrection(4, std::size_t{ 1 } << 60); },
                              "passes=1152921504606846976",
                              "a pass count too large for a representable correction is rejected");
        // A million passes is nowhere near that.
        failed |= check(multiPassCutoffCorrection(4, 1000000) > 0.0,
                        "a million passes still returns a usable correction");
        failed |= checkThrows([] { return multiPassCutoffCorrection(4, 0); }, "passes=0",
                              "and a zero pass count, named");
        return failed ? 1 : 0;
    }

    int runZeroLagDesignHitsMinusThreeDb() {
        bool failed{ false };
        // The two-pass case packaged: |H|^2 is -3.0103 dB at the cutoff that was ASKED for.
        for (double sampleRateHz : { 1000.0, 2000.0 }) {
            for (std::size_t order = 1; order <= 6; ++order) {
                const SosParameters<double> design(
                    butterworthZeroLagLowPass<double>(order, 6.0, sampleRateHz));
                const std::string label = " at order " + std::to_string(order) + ", "
                                        + std::to_string(static_cast<int>(sampleRateHz)) + " Hz";
                failed |= checkClose(2.0 * gainDbAt(design, 6.0), goldens::minusThreeDecibels, 0.01,
                                     "two passes are -3.0103 dB down at the cutoff" + label);
                failed |= check(gainDbAt(design, 6.0) > goldens::minusThreeDecibels + 1.0,
                                "and one pass is much wider than the cutoff, which is the point" + label);
                failed |= check(isStable(design), "every section is stable" + label);
                // The correction divides the pre-warped frequency, not the hertz.
                const double warped = std::tan(std::numbers::pi * 6.0 / sampleRateHz)
                                    / multiPassCutoffCorrection(order, 2);
                const SosParameters<double> byHand(butterworthLowPass<double>(
                    order, sampleRateHz * std::atan(warped) / std::numbers::pi, sampleRateHz));
                for (std::size_t k = 0; k < design.sections.size() && k < byHand.sections.size(); ++k) {
                    failed |= checkClose(design.sections[k].a1, byHand.sections[k].a1, 0.0,
                                         "section " + std::to_string(k) + " is the corrected design" + label);
                }
            }
        }
        // Exact at any ratio, which dividing the hertz is not: that gave -2.94 dB at 0.06 and -2.17 dB
        // at 0.2. And the corrected cutoff stays below Nyquist however close the one asked for is.
        for (double ratio : { 0.006, 0.06, 0.1, 0.2, 0.4, 0.49 }) {
            for (std::size_t order : { std::size_t{ 1 }, std::size_t{ 2 }, std::size_t{ 4 }, std::size_t{ 6 } }) {
                const SosParameters<double> design(butterworthZeroLagLowPass<double>(order, ratio * 1000.0, 1000.0));
                failed |= checkClose(2.0 * gainDbAt(design, ratio * 1000.0), goldens::minusThreeDecibels, 1e-9,
                                     "two passes are -3.0103 dB down at fc/fs = " + std::to_string(ratio)
                                         + ", order " + std::to_string(order));
            }
        }
        failed |= checkThrows([] { return butterworthZeroLagLowPass<double>(0, 6.0, 1000.0); }, "order=0",
                              "a zero order is rejected");
        return failed ? 1 : 0;
    }

    int runDcGroupDelayFormula() {
        bool failed{ false };
        // The oracle is tau = -d(arg H)/d(omega), taken between fc/1000 and 2*fc/1000: flat enough
        // to be the DC value, wide enough not to be noise.
        for (double sampleRateHz : { 1000.0, 10000.0 }) {
            const double cutoffHz = 6.0;
            double worst{ 0.0 };
            double previous{ 0.0 };
            for (std::size_t order = 1; order <= 8; ++order) {
                const SosParameters<double> design(
                    butterworthLowPass<double>(order, cutoffHz, sampleRateHz));
                const double step = cutoffHz * 1e-3;
                const double firstPhase =
                    std::arg(responseAt(design, radiansPerSample(step, sampleRateHz)));
                const double secondPhase =
                    std::arg(responseAt(design, radiansPerSample(2.0 * step, sampleRateHz)));
                const double measured = -(secondPhase - firstPhase) / (2.0 * pi * step);
                const double formula = butterworthDcGroupDelay(order, cutoffHz);
                const std::string label = " at order " + std::to_string(order) + ", "
                                        + std::to_string(static_cast<int>(sampleRateHz)) + " Hz";
                // Measured worst 1.2e-4 at fc/fs = 0.006 and 3.5e-6 at 0.0006, the warping.
                failed |= checkCloseRel(formula, measured, 1e-3,
                                        "the DC group delay formula matches the phase derivative" + label);
                worst = std::max(worst, std::abs(formula - measured) / formula);
                // A formula that had dropped the sum over the damping ratios would be constant.
                failed |= check(formula > previous, "and it grows with the order" + label);
                previous = formula;
            }
            std::cout << "\tworst relative disagreement at " << atFullPrecision(sampleRateHz)
                      << " Hz: " << atFullPrecision(worst) << std::endl;
        }
        // fc appears in exactly one place, so the delay is inversely proportional to it.
        failed |= checkCloseRel(butterworthDcGroupDelay(4, 12.0), 0.5 * butterworthDcGroupDelay(4, 6.0),
                                1e-15, "doubling the cutoff halves the delay");
        // The first-order case can be checked by hand: tau = 1/(2*pi*fc).
        failed |= checkCloseRel(butterworthDcGroupDelay(1, 6.0), 1.0 / (2.0 * pi * 6.0), 1e-15,
                                "and a first-order design is 1/(2*pi*fc)");
        failed |= checkThrows([] { return butterworthDcGroupDelay(0, 6.0); }, "order=0",
                              "a zero order is rejected");
        failed |= checkThrows([] { return butterworthDcGroupDelay(4, 0.0); }, "cutoffHz=0",
                              "and a zero cutoff, named");
        return failed ? 1 : 0;
    }

    int runButterIsATrueNthOrderButterworth() {
        bool failed{ false };
        // Before 1.0 butter returned a cascade of identical sections: -6.02 dB at order 4 where a
        // Butterworth is -3.01 dB. It is butterworthLowPass now, so this is ZERO tolerance.
        for (std::size_t order = 1; order <= 10; ++order) {
            const SosParameters<double> viaButter(butter<double>(order, 6.0, 1000.0));
            const SosParameters<double> viaLongName(butterworthLowPass<double>(order, 6.0, 1000.0));
            const std::string label = " at order " + std::to_string(order);
            failed |= check(viaButter.sections.size() == viaLongName.sections.size()
                                && viaButter.sections.size() == order / 2 + order % 2,
                            "butter designs ceil(order/2) sections" + label);
            for (std::size_t k = 0; k < viaButter.sections.size() && k < viaLongName.sections.size(); ++k) {
                failed |= checkClose(viaButter.sections[k].a1, viaLongName.sections[k].a1, 0.0,
                                     "and section " + std::to_string(k) + " is butterworthLowPass' own" + label);
                failed |= checkClose(viaButter.sections[k].b0, viaLongName.sections[k].b0, 0.0,
                                     "numerator included" + label);
            }
            failed |= checkClose(gainDbAt(viaButter, 6.0), goldens::minusThreeDecibels, 0.001,
                                 "and it is 3.0103 dB down at the cutoff, not a multiple of it" + label);
            failed |= checkClose(viaButter.sampleRateHz, 1000.0, 0.0, "the design carries its sample rate" + label);
        }
        // Before 1.0 consecutive odd and even orders were the same filter, the odd one rounded up.
        for (std::size_t order : { std::size_t{ 3 }, std::size_t{ 5 }, std::size_t{ 7 } }) {
            const SosParameters<double> odd(butter<double>(order, 6.0, 1000.0));
            const SosParameters<double> even(butter<double>(order + 1, 6.0, 1000.0));
            failed |= check(odd.sections.back().a1 != even.sections.back().a1,
                            "order " + std::to_string(order) + " and order " + std::to_string(order + 1)
                                + " are no longer the same design");
            failed |= check(odd.sections.front().a2 == 0.0 && even.sections.front().a2 != 0.0,
                            "the odd one carries a first-order section and the even one does not, at order "
                                + std::to_string(order));
        }
        return failed ? 1 : 0;
    }

    int runCascadedMatchesLegacyGain() {
        bool failed{ false };
        // The pre-1.0 behaviour, named for what it is: n identical sections, so n times -3.0103 dB.
        for (double cutoffHz : { 6.0, 100.0 }) {
            const double sampleRateHz = 1000.0;
            for (std::size_t sections = 1; sections <= 5; ++sections) {
                const SosParameters<double> design(
                    cascadedButterworthLowPass<double>(sections, cutoffHz, sampleRateHz));
                const std::string label = " for " + std::to_string(sections) + " sections at "
                                        + std::to_string(static_cast<int>(cutoffHz)) + " Hz";
                failed |= check(design.sections.size() == sections, "the cascade has that many sections" + label);
                // "Identical sections" is the definition, not an approximation.
                for (std::size_t k = 1; k < design.sections.size(); ++k) {
                    failed |= checkClose(design.sections[k].a1, design.sections.front().a1, 0.0,
                                         "section " + std::to_string(k) + " has the same a1 as the first" + label);
                    failed |= checkClose(design.sections[k].b0, design.sections.front().b0, 0.0,
                                         "and the same b0" + label);
                }
                failed |= checkClose(gainDbAt(design, cutoffHz),
                                     static_cast<double>(sections) * goldens::minusThreeDecibels, 1e-9,
                                     "and it is that many times -3.0103 dB down at the cutoff" + label);
                failed |= check(isStable(design), "every section is stable" + label);
            }
            const SosParameters<double> single(cascadedButterworthLowPass<double>(1, cutoffHz, sampleRateHz));
            const SosParameters<double> secondOrder(butterworthLowPass<double>(2, cutoffHz, sampleRateHz));
            failed |= checkClose(single.sections.front().a1, secondOrder.sections.front().a1, 0.0,
                                 "one section is exactly the second-order Butterworth");
        }
        failed |= checkThrows([] { return cascadedButterworthLowPass<double>(0, 6.0, 1000.0); }, "sections=0",
                              "and zero sections is rejected naming the argument the caller passed");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "lowPassMatchesScipy", &runLowPassMatchesScipy },
        { "gainAtCutoffIsMinusThreeDb", &runGainAtCutoffIsMinusThreeDb },
        { "oddOrdersAreSupported", &runOddOrdersAreSupported },
        { "allSectionsAreStable", &runAllSectionsAreStable },
        { "passbandIsMaximallyFlat", &runPassbandIsMaximallyFlat },
        { "floatDesignsAreUsable", &runFloatDesignsAreUsable },
        { "rejectsZeroOrder", &runRejectsZeroOrder },
        { "rejectsNonPositiveCutoff", &runRejectsNonPositiveCutoff },
        { "rejectsCutoffAtOrAboveNyquist", &runRejectsCutoffAtOrAboveNyquist },
        { "rejectsNonPositiveSampleRate", &runRejectsNonPositiveSampleRate },
        { "butterIsATrueNthOrderButterworth", &runButterIsATrueNthOrderButterworth },
        { "highPassMatchesScipy", &runHighPassMatchesScipy },
        { "bandPassMatchesScipy", &runBandPassMatchesScipy },
        { "bandStopMatchesScipy", &runBandStopMatchesScipy },
        { "bandEdgesAreMinusThreeDb", &runBandEdgesAreMinusThreeDb },
        { "oddPrototypeOrderKeepsBothRealPoleRoots", &runOddPrototypeOrderKeepsBothRealPoleRoots },
        { "responseSelectorDesignsAllFour", &runResponseSelectorDesignsAllFour },
        { "rejectsInvertedBand", &runRejectsInvertedBand },
        { "notchMatchesAnalytic", &runNotchMatchesAnalytic },
        { "harmonicNotchBankPreservesDc", &runHarmonicNotchBankPreservesDc },
        { "harmonicNotchBankAcceptsNonIntegerFundamental", &runHarmonicNotchBankAcceptsNonIntegerFundamental },
        { "multiPassCorrection", &runMultiPassCorrection },
        { "zeroLagDesignHitsMinusThreeDb", &runZeroLagDesignHitsMinusThreeDb },
        { "dcGroupDelayFormula", &runDcGroupDelayFormula },
        { "cascadedMatchesLegacyGain", &runCascadedMatchesLegacyGain },
    };

    int usage(const char* program) {
        std::cerr << "usage: " << program << " <case>\ncases:\n";
        for (const Case& c : cases)
            std::cerr << "    " << c.name << "\n";
        return 2;
    }
}// namespace

int main(int argc, char* argv[]) {
    if (argc != 2)
        return usage(argv[0]);
    for (const Case& c : cases) {
        if (std::strcmp(argv[1], c.name) == 0)
            return c.run();
    }
    std::cerr << "unknown case: " << argv[1] << "\n";
    return usage(argv[0]);
}
