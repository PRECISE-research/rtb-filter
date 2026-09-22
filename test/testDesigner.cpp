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

// The designers. Every oracle here is either scipy -- committed as goldens by
// tools/goldens/designer.py and never recomputed from this library -- or a closed-form identity
// that holds for a Butterworth whatever the implementation: -3.0103 dB at the cutoff, the
// maximally flat magnitude 1/sqrt(1 + (w/wc)^(2N)), the Jury stability condition.
//
// The golden sections are compared SORTED. scipy orders the sections of a cascade by its own
// pole-pairing rule and this library orders them lowest Q first, so a pairwise comparison in
// storage order would be asserting an ordering convention rather than a design. What is being
// asserted is the multiset of second-order sections, which is what the cascade is.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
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

    // H(z) of a whole cascade at z = exp(j*w), as the product of the section responses. Never as an
    // expanded polynomial: Designer.h says what that costs.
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

    // scipy lays an sos row out as b0, b1, b2, a0, a1, a2. testBiquad.cpp and testSosFilter.cpp
    // each carry their own reader of the same layout, on purpose: a shared one would be a fifth
    // place for the column order to be wrong in, and it is the one thing a golden reader has to get
    // right.
    [[nodiscard]] std::pair<double, double> goldenDenominator(const goldens::SosDesign& golden, std::size_t k) {
        return { golden.sections[6 * k + 4], golden.sections[6 * k + 5] };
    }

    // The sections of a cascade as (a1, a2) pairs, sorted, so that two orderings of the same design
    // compare equal.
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

    // The band design a golden row describes, band-pass or band-stop.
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

    // Both arguments of a phase difference come back from std::arg in (-pi, pi], so two phases a
    // round-off apart that straddle pi differ by 2*pi as plain numbers. No golden grid point does
    // that today, which is exactly why the wrap has to be written rather than discovered.
    [[nodiscard]] double wrappedPhaseDifference(double a, double b) {
        double difference = std::fmod(a - b, 2.0 * pi);
        if (difference > pi)
            difference -= 2.0 * pi;
        if (difference < -pi)
            difference += 2.0 * pi;
        return difference;
    }

    // Compares one design against one golden row: the section denominators, then the magnitude and
    // the phase over the whole committed frequency grid.
    //
    // The magnitude is compared as an ABSOLUTE difference, not a relative one. The grid runs to
    // 0.4999 of the sample rate, where an order-10 low-pass is at 1e-40 and a relative comparison
    // would be asserting the last digits of a number no arithmetic reproduces. The phase is
    // compared only where the magnitude is large enough for it to mean anything: the argument of a
    // number of magnitude 1e-40 is round-off.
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
        // 1e-12 relative on the denominators is 350 times the 2.9e-15 measured over these eighty
        // designs against scipy in Python. The response band is far wider, 1e-9 absolute against a
        // worst measured 5.4e-11, and the width is the EVALUATION and not the design: at 0.5 Hz on
        // a 1000 Hz rate a section has a1 = -1.99686 and a2 = 0.99686, so 1 + a1 + a2 at DC cancels
        // eleven digits away. Every one of the worst cases is that configuration; at 6 Hz and above
        // the same designs agree to 4e-14. Neither band is wide enough to let a mis-paired pole
        // through, which moves a denominator coefficient in the third digit.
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
        // The one exact statement there is about a Butterworth, and the one the pre-1.0 cascade got
        // wrong for every order above 2. Asserted for ODD orders as well, because that is where the
        // damping-ratio formula earns the (N mod 2) term.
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
        // An odd order is ceil(N/2) sections and the first one is first order: b2 and a2 are
        // exactly zero. An implementation that rounded the order up -- which is what the pre-1.0
        // butter did -- would have floor(N/2) + 1 sections all of them second order, and would pass
        // the section count while failing this.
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
            // The remaining sections must NOT be first order, or the design has lost a pole pair.
            for (std::size_t k = 1; k < design.sections.size(); ++k) {
                failed |= check(design.sections[k].a2 != 0.0,
                                "section " + std::to_string(k) + " is second order" + label);
            }
            failed |= check(butterworthDampingRatios(order).size() == order / 2,
                            "and the prototype reports order/2 damping ratios" + label);
        }
        // An even order has no first-order section at all.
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
        // Every committed low-pass configuration, including 0.0005 and 0.449 of the sample rate,
        // which are the two ends where a bilinear design is worst conditioned.
        std::size_t compared{ 0 };
        for (const goldens::SosDesign& golden : goldens::sosDesigns) {
            if (std::strcmp(golden.response, "lowPass") != 0)
                continue;
            ++compared;
            const SosParameters<double> design(
                butterworthLowPass<double>(golden.order, golden.firstHz, golden.sampleRateHz));
            failed |= check(isStable(design), "every section passes the Jury condition" + describe(golden));
            // A design whose DC gain is not 1 is not a low-pass, whatever its poles do. 1e-9 for
            // the same reason the response band is 1e-9 in lowPassMatchesScipy: evaluating
            // 1 + a1 + a2 at 0.5 Hz on a 1000 Hz rate cancels eleven digits, worst measured 4.9e-11
            // at order 9. At 6 Hz and above the same designs give 1 to 2e-16.
            failed |= checkCloseRel(std::abs(responseAt(design, 0.0)), 1.0, 1e-9,
                                    "and the DC gain is 1" + describe(golden));
        }
        failed |= check(compared == 80, "eighty low-pass designs were checked");
        return failed ? 1 : 0;
    }

    int runPassbandIsMaximallyFlat() {
        bool failed{ false };
        // |H(w)| = 1/sqrt(1 + (W/Wc)^(2N)) with W = tan(pi*f/fs) and Wc = tan(pi*fc/fs): the
        // Butterworth magnitude, written in the PRE-WARPED frequency, which is what the bilinear
        // transform makes exact. This is a closed form, not a golden, so it catches a design that
        // matches scipy's sections and then mis-multiplies them just as well as one that does not.
        for (double cutoffHz : { 6.0, 100.0 }) {
            const double sampleRateHz = 1000.0;
            const double warpedCutoff = std::tan(pi * cutoffHz / sampleRateHz);
            for (std::size_t order = 1; order <= 10; ++order) {
                const SosParameters<double> design(butterworthLowPass<double>(order, cutoffHz, sampleRateHz));
                double worst{ 0.0 };
                for (std::size_t i = 0; i < 100; ++i) {
                    // Log spaced from a hundredth of the cutoff to ten times it, stopping short of
                    // Nyquist so that the tangent stays finite.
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
        // A float design has to be the double design rounded once, not a chain of single-precision
        // intermediates, and it has to stay stable. 6 Hz at 2 kHz is the narrowest committed ratio
        // above 0.0005, which is where a float cascade is worst off.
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
            // 4.4e-4 is the DC-gain spread measured on float sections at this ratio for orders 2 to
            // 10; the band is 1e-3 so that it describes the type rather than one compiler.
            failed |= checkClose(std::abs(responseAt(single, 0.0)), 1.0, 1e-3,
                                 "the float design still passes DC at unit gain" + label);
        }
        return failed ? 1 : 0;
    }

    // The set-up contract: every designer throws std::invalid_argument and the message NAMES the
    // offending value. checkThrows insists on both -- it catches std::invalid_argument and nothing
    // else, and it fails unless the message contains the phrase -- so a design that throws
    // std::runtime_error, or one that throws the right type from the wrong line, fails here.
    //
    // The phrases asserted are the offending value AS PRINTED, "cutoffHz=500", not the prose around
    // it. That is the half of the message a reader needs and the half a rewording must not lose.

    int runRejectsZeroOrder() {
        bool failed{ false };
        failed |= checkThrows([] { return butterworthLowPass<double>(0, 6.0, 1000.0); }, "order=0",
                              "butterworthLowPass rejects order 0 and says so");
        failed |= checkThrows([] { return butterworthLowPass<float>(0, 6.0, 1000.0); }, "order=0",
                              "and the float design rejects it too");
        // Order 1 is the smallest order there is, and it must NOT throw: a check written as
        // order <= 1 would pass every assertion above and quietly lose the first-order design.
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
        // The high-pass twin carries its own validateCutoff call with its own name in the message,
        // and nothing else in the suite reads that message: its numbers are exercised only through
        // odd-order butterworthHighPass, which never names it.
        failed |= checkThrows([] { return firstOrderHighPassBiquad<double>(0.0, 1000.0); },
                              "firstOrderHighPassBiquad", "the first-order high-pass names itself");
        failed |= checkThrows([] { return firstOrderHighPassBiquad<double>(0.0, 1000.0); }, "cutoffHz=0",
                              "and the cutoff it refused");
        // A NaN cutoff produces a design made entirely of NaNs, which a filter turns into an output
        // that never recovers, so it has to be rejected here and not discovered downstream.
        failed |= checkThrows([] {
            return butterworthLowPass<double>(4, std::numeric_limits<double>::quiet_NaN(), 1000.0);
        }, "cutoffHz=nan", "a NaN cutoff is rejected, which a negated comparison would let through");
        return failed ? 1 : 0;
    }

    int runRejectsCutoffAtOrAboveNyquist() {
        bool failed{ false };
        // AT Nyquist as well as above it: the bilinear pre-warp tan(pi*fc/fs) is infinite at fs/2,
        // and a design at 499.9999999 Hz on a 1000 Hz rate is representable but useless.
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
        // Just below Nyquist is legal, and the committed goldens cover 449 Hz at 1000 Hz.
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
        // The quality factor is the third argument a caller can get wrong, and a zero one divides.
        failed |= checkThrows([] { return lowPassBiquad<double>(6.0, 1000.0, 0.0); }, "qualityFactor=0",
                              "a zero quality factor is rejected rather than dividing by zero");
        failed |= checkThrows([] { return lowPassBiquad<double>(6.0, 1000.0, -1.0); }, "qualityFactor=-1",
                              "and a negative one, which designs an unstable section");
        // A quality factor that passes every argument check and still produces a section that
        // cannot be run: at 1e15 the damping term K/Q falls below half an ulp of 1 + K^2, a2 comes
        // out exactly 1, and both poles land on the unit circle. Biquad would run it for ever.
        failed |= checkThrows([] { return lowPassBiquad<double>(6.0, 1000.0, 1e15); }, "is unstable",
                              "a section whose poles reach the unit circle is rejected");
        failed |= checkThrows([] { return lowPassBiquad<double>(6.0, 1000.0, 1e15); }, "a2=1",
                              "and the message names the coefficient that put them there");
        // 1e14 is the largest quality factor that still designs here, so the check is not simply
        // rejecting everything above some round number.
        const BiquadCoefficients<double> sharp(lowPassBiquad<double>(6.0, 1000.0, 1e14));
        failed |= check(isStable(sharp), "a quality factor of 1e14 still designs a stable section");
        return failed ? 1 : 0;
    }

    // Every golden row whose response column matches, compared against the design this library
    // produces for the same arguments. Returns how many rows it compared, so that a filter string
    // that matches nothing fails the case instead of passing it vacuously.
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
        // A high-pass is exactly zero at DC -- its zeros sit on z = 1 -- and that is the one thing
        // about it no tolerance can soften.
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
            // A band-pass has 2N poles in N sections, and is exactly zero at DC and at Nyquist.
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
            // A band-stop passes DC and Nyquist at unit gain: that is what makes it a stop band and
            // not a notch that eats the signal around it.
            failed |= checkCloseRel(std::abs(responseAt(design, 0.0)), 1.0, 1e-12,
                                    "unit gain at DC" + describe(golden));
            failed |= checkCloseRel(std::abs(responseAt(design, pi)), 1.0, 1e-9,
                                    "and at Nyquist" + describe(golden));
        }
        return failed ? 1 : 0;
    }

    int runBandEdgesAreMinusThreeDb() {
        bool failed{ false };
        // The definition of a band edge, asserted for every band design in the goldens and for the
        // high-pass cutoff as well. magnitudeAtFirstHz and magnitudeAtSecondHz are scipy's own
        // sosfreqz evaluated AT the edges, which the log-spaced grid never lands on, so this
        // compares against scipy as well as against the -3.0103 dB identity.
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
        // The band transform sends the single REAL prototype pole of an odd order to TWO roots that
        // belong to the SAME section. Dropping one of them is what falls out of writing the loop
        // the obvious way, and on a narrow band it makes no difference at all, because the two
        // roots are already a conjugate pair there.
        //
        // 0.5 to 6 Hz at 100 Hz is the committed configuration where they are NOT: the half-width
        // sqrt(a^2 - w0^2) comes out real, the two roots are two distinct real numbers, and keeping
        // only one costs a pole. Measured on the dropped-root implementation in Python: +3.8997 dB
        // at the lower edge and -9.9203 dB at the upper one, for every odd prototype order, against
        // -3.0103 dB at both here. So the assertions below are the edges, at an order where the
        // real pole exists, on the band where the shortcut shows.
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

            // The same shape for the band-stop, whose real pole takes the reciprocal transform.
            const SosParameters<double> stop(butterworthBandStop<double>(prototypeOrder, 0.5, 6.0, 100.0));
            failed |= checkClose(gainDbAt(stop, 0.5), goldens::minusThreeDecibels, 0.001,
                                 "the band-stop lower edge too" + label);
            failed |= checkClose(gainDbAt(stop, 6.0), goldens::minusThreeDecibels, 0.001,
                                 "and its upper edge" + label);

            // The narrow band is where the shortcut hides: assert it as well, so that the case says
            // which configurations discriminate and which do not.
            const SosParameters<double> narrow(
                butterworthBandPass<double>(prototypeOrder, 48.0, 52.0, 10240.0));
            failed |= checkClose(gainDbAt(narrow, 48.0), goldens::minusThreeDecibels, 0.001,
                                 "the narrow 48-52 Hz band-pass is -3.0103 dB at its lower edge" + label);
        }
        return failed ? 1 : 0;
    }

    int runResponseSelectorDesignsAllFour() {
        bool failed{ false };
        // butterworth(Response, ...) has to be the four designers and nothing else, so each pair is
        // compared at zero tolerance rather than by its response.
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
        // secondHz is documented as ignored for the two single-edge responses, so a caller looping
        // over all four with one pair of frequencies gets the same low-pass either way.
        const SosParameters<double> withSecond(
            butterworth<double>(Response::LowPass, 4, 6.0, 20.0, sampleRateHz));
        failed |= checkClose(withSecond.sections.front().a1, lowPass.sections.front().a1, 0.0,
                             "secondHz is ignored for a low-pass, as documented");
        // A response read from a configuration file arrives as an integer and is cast. A value
        // that is not one of the four has to be rejected, not designed as whichever branch the
        // switch happens to fall out of.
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
        // "prototypeOrder=0" and not "order=0": the band designers take the order of the LOW-PASS
        // PROTOTYPE and the message has to name the argument the caller wrote. "order=0" would
        // pass this assertion as a substring, which is why the whole name is asserted.
        failed |= checkThrows([] { return butterworthBandPass<double>(0, 4.0, 20.0, 1000.0); },
                              "prototypeOrder=0", "and a zero prototype order, named as the caller spells it");
        failed |= checkThrows([] { return butterworthBandStop<double>(0, 4.0, 20.0, 1000.0); },
                              "prototypeOrder=0", "the band-stop names it the same way");
        failed |= checkThrows([] { return butterworthHighPass<double>(4, 500.0, 1000.0); },
                              "cutoffHz=500", "the high-pass rejects a cutoff at Nyquist too");
        failed |= checkThrows([] { return highPassBiquad<double>(6.0, 1000.0, 0.0); },
                              "qualityFactor=0", "and the high-pass section a zero quality factor");
        // The high-pass shares the low-pass denominator, so it degenerates the same way: at a
        // quality factor of 1e16 a2 rounds to exactly 1 and both poles sit on the unit circle.
        failed |= checkThrows([] { return highPassBiquad<double>(6.0, 1000.0, 1e16); }, "is unstable",
                              "a high-pass section whose poles reach the unit circle is rejected");
        failed |= checkThrows([] { return highPassBiquad<double>(6.0, 1000.0, 1e16); }, "a2=1",
                              "naming the coefficient that put them there");
        // The message names the sample rate the Nyquist limit came from, as the low-pass one does.
        failed |= checkThrows([] { return butterworthBandPass<double>(2, 100.0, 500.0, 1000.0); },
                              "sampleRateHz=1000", "the band message names the sample rate");
        return failed ? 1 : 0;
    }

    // The -3 dB width of a notch, by bisection outwards from the centre in each direction. The
    // magnitude is monotone between the null and the shoulder, so bisection converges on the one
    // crossing; 200 halvings takes the bracket below the resolution of a double.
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
        // Analytic oracles, not goldens: a notch passes DC and Nyquist at unit gain and is zero at
        // its centre, exactly, for any Q and any centre. Those three are properties of the form, so
        // an implementation that matched a committed table and got the algebra wrong fails here.
        struct Configuration {
            double centreHz;
            double qualityFactor;
            double sampleRateHz;
            double widthTolerance;
        };
        // The width band is set from the measured disagreement with f0/Q, which is the price of
        // RBJ's alpha = sin(w0)/(2Q) where the analog form has a tangent: 1.7 per cent at
        // f0/fs = 0.05 and 0.016 per cent at f0/fs = 0.0049. The tolerance is per configuration and
        // is roughly twice what was measured, so it describes the approximation rather than hiding
        // a different one.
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

            // The identity that says the two are complements and not two designs that look like
            // it: their numerators sum to their shared denominator, so H_notch + H_peak is exactly
            // 1 at every frequency. Asserted on a spread of the committed grid.
            double worstSum{ 0.0 };
            for (std::size_t i = 0; i < goldens::responseGridPointCount; ++i) {
                const double radians = 2.0 * pi * goldens::responseGridNormalised[i];
                const std::complex<double> sum(responseAt(notchDesign, radians)
                                               + responseAt(peakDesign, radians));
                worstSum = std::max(worstSum, std::abs(sum - std::complex<double>(1.0, 0.0)));
            }
            // The identity is exact in algebra; the band is what EVALUATING it costs. The two
            // responses are computed by separate divisions through a denominator whose a1 is near
            // -2 and whose a2 is near 1, and at 50 Hz on a 10240 Hz rate that cancellation is worth
            // 1.7e-12. Measured worst over these five configurations: 1.7e-12.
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
        // Mains at 50 Hz and its harmonics. What has to hold is that the bank is transparent
        // everywhere except at the lines: unit gain at DC and at Nyquist, a null at every harmonic.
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
            // Between the lines the bank has to be out of the way. 75 Hz is half way from the
            // fundamental to its second harmonic, which is the worst place in the band for it: the
            // skirts of both notches reach it. Measured 0.29 per cent down at Q = 30 with six
            // notches, from 0.26 per cent at 1 kHz to 0.29 at 10240; the band is 0.5 per cent, and
            // it is a statement about Q, not about the arithmetic.
            failed |= checkCloseRel(std::abs(responseAt(bank, radiansPerSample(75.0, sampleRateHz))), 1.0,
                                    5e-3, "and 75 Hz, between two notches, is left alone" + label);
        }
        // The bank asked for more harmonics than fit: it stops rather than folding them down.
        const SosParameters<double> clipped(harmonicNotchBank<double>(50.0, 30.0, 1000.0, 40));
        failed |= check(clipped.sections.size() == 9,
                        "forty harmonics of 50 Hz at 1 kHz is the nine below Nyquist");
        failed |= checkThrows([] { return harmonicNotchBank<double>(50.0, 30.0, 1000.0, 0); },
                              "harmonics=0", "and zero harmonics is rejected naming the argument");
        // "centreHz", not "cutoffHz": a notch has no cutoff argument, and neither does the bank.
        failed |= checkThrows([] { return notchBiquad<double>(500.0, 30.0, 1000.0); }, "centreHz=500",
                              "a notch at Nyquist is rejected, naming the argument the caller passed");
        failed |= checkThrows([] { return peakBiquad<double>(500.0, 30.0, 1000.0); }, "centreHz=500",
                              "and so is a peak there");
        failed |= checkThrows([] { return harmonicNotchBank<double>(600.0, 30.0, 1000.0, 5); },
                              "fundamentalHz=600", "a fundamental above Nyquist is rejected by its own name");
        failed |= checkThrows([] { return peakBiquad<double>(50.0, 0.0, 1000.0); }, "qualityFactor=0",
                              "and a peak with a zero quality factor");
        // A quality factor of 1e16 passes every argument check and still degenerates: alpha
        // vanishes below half an ulp of 1, a2 rounds to exactly 1, and the "notch" becomes an
        // all-pass whose poles sit on the unit circle with no null at all.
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
        // 49.87 Hz at 1000 Hz is 20.052... samples per period, so no comb filter can notch it: a
        // comb needs an integer delay. Each section here is placed at its own frequency with its
        // own pre-warp, so the ratio never has to divide evenly. This is the case that says the
        // bank is not a comb in disguise.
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
        // The sample rate need not be a multiple of the fundamental for the SECTIONS to be right
        // either: compare the bank against the notches it is made of, at zero tolerance.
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
        // The identity the correction exists for: a design made at cutoffHz/C and applied `passes`
        // times is 3.0103 dB down at cutoffHz. Asserted on the combined response |H|^passes, which
        // is what forward-backward filtering produces for two passes, and the oracle is the
        // -3.0103 dB level itself and not a golden.
        //
        // 6 Hz at 1000 Hz is fc/fs = 0.006. The band is 0.01 dB against a worst measured 0.0028 dB
        // there. It cannot be tightened by improving the code: the correction is an ANALOG
        // identity, and what is left is the bilinear warping, which at fc/fs = 0.02 is already
        // 0.031 dB and at 0.05 is 0.196 dB. Those two ratios are measured below rather than
        // asserted, so the case says where the formula stops being usable.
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
        // One pass must leave the cutoff alone, or a caller that applies the correction
        // unconditionally moves a filter that was already right.
        for (std::size_t order = 1; order <= 6; ++order) {
            failed |= checkClose(multiPassCutoffCorrection(order, 1), 1.0, 0.0,
                                 "one pass corrects by exactly 1 at order " + std::to_string(order));
        }
        // Printed, not asserted: how far the analog identity is from the digital filter as the
        // cutoff climbs towards Nyquist.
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
        // A pass count large enough that 2^(1/passes) rounds to 1 would hand the caller a
        // correction of 0 and an infinite cutoff one line later. The function promises a value
        // below 1, so it says no instead.
        failed |= checkThrows([] { return multiPassCutoffCorrection(4, std::size_t{ 1 } << 60); },
                              "passes=1152921504606846976",
                              "a pass count too large for a representable correction is rejected");
        // A million passes is nowhere near that, so the guard is not rejecting anything a caller
        // would write.
        failed |= check(multiPassCutoffCorrection(4, 1000000) > 0.0,
                        "a million passes still returns a usable correction");
        failed |= checkThrows([] { return multiPassCutoffCorrection(4, 0); }, "passes=0",
                              "and a zero pass count, named");
        return failed ? 1 : 0;
    }

    int runZeroLagDesignHitsMinusThreeDb() {
        bool failed{ false };
        // butterworthZeroLagLowPass is the two-pass case packaged, so what it has to satisfy is
        // that |H|^2 -- forward then backward -- is -3.0103 dB at the cutoff that was ASKED for,
        // while a single pass through it is deliberately wider.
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
                // It IS the corrected low-pass and not some other design: compared at zero
                // tolerance against butterworthLowPass at the corrected cutoff.
                const SosParameters<double> byHand(butterworthLowPass<double>(
                    order, 6.0 / multiPassCutoffCorrection(order, 2), sampleRateHz));
                for (std::size_t k = 0; k < design.sections.size() && k < byHand.sections.size(); ++k) {
                    failed |= checkClose(design.sections[k].a1, byHand.sections[k].a1, 0.0,
                                         "section " + std::to_string(k) + " is the corrected design" + label);
                }
            }
        }
        // The correction widens the design, so a cutoff that is legal for one pass can be illegal
        // here, and the message has to name both frequencies.
        failed |= checkThrows([] { return butterworthZeroLagLowPass<double>(2, 490.0, 1000.0); },
                              "correctedCutoffHz=", "a cutoff the correction pushes past Nyquist is rejected");
        failed |= checkThrows([] { return butterworthZeroLagLowPass<double>(2, 490.0, 1000.0); },
                              "cutoffHz=490", "and the message names the cutoff that was asked for");
        failed |= checkThrows([] { return butterworthZeroLagLowPass<double>(0, 6.0, 1000.0); }, "order=0",
                              "a zero order is rejected");
        return failed ? 1 : 0;
    }

    int runDcGroupDelayFormula() {
        bool failed{ false };
        // The oracle is a numerical derivative of the design's own PHASE, which is a different
        // quantity from the formula and shares no code with it: tau = -d(arg H)/d(omega). Taken
        // between fc/1000 and 2*fc/1000, which is deep enough into the flat part of the phase for
        // the difference to be the DC value and wide enough for the subtraction not to be noise.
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
                // 1e-3 relative against a worst measured 1.2e-4 at fc/fs = 0.006 and 3.5e-6 at
                // 0.0006. What is left is the bilinear warping, not the formula.
                failed |= checkCloseRel(formula, measured, 1e-3,
                                        "the DC group delay formula matches the phase derivative" + label);
                worst = std::max(worst, std::abs(formula - measured) / formula);
                // The delay grows with the order, which is the trade the number exists to state.
                // A formula that had dropped the sum over the damping ratios would be constant.
                failed |= check(formula > previous, "and it grows with the order" + label);
                previous = formula;
            }
            std::cout << "\tworst relative disagreement at " << atFullPrecision(sampleRateHz)
                      << " Hz: " << atFullPrecision(worst) << std::endl;
        }
        // Inversely proportional to the cutoff, exactly: it is the only place fc appears.
        failed |= checkCloseRel(butterworthDcGroupDelay(4, 12.0), 0.5 * butterworthDcGroupDelay(4, 6.0),
                                1e-15, "doubling the cutoff halves the delay");
        // The first-order case is the one that can be checked by hand: tau = 1/(2*pi*fc).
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
        // The commit that made this case pass is the one that changed what butter means. Before it,
        // butter returned an expanded TransferFunction of ceil(order/2) identical sections and this
        // case did not compile at all; the numbers it would have asserted were -6.02 dB at order 4
        // and -9.03 dB at order 6 where a Butterworth is -3.01 dB, and an odd order silently gave
        // the design of the next even one.
        //
        // butter is butterworthLowPass under scipy's name, so the sections are compared at ZERO
        // tolerance: two spellings of one design, not two designs that agree.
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
        // Consecutive odd and even orders are now DIFFERENT filters. Before 1.0 they were the same
        // one, because the odd order was rounded up.
        for (std::size_t order : { std::size_t{ 3 }, std::size_t{ 5 }, std::size_t{ 7 } }) {
            const SosParameters<double> odd(butter<double>(order, 6.0, 1000.0));
            const SosParameters<double> even(butter<double>(order + 1, 6.0, 1000.0));
            // Same SECTION COUNT -- ceil(3/2) and 4/2 are both 2 -- so what says they are different
            // filters is the coefficients, and the -3 dB point they share with nothing.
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
        // The pre-1.0 behaviour, now named for what it is. Each section is 3.0103 dB down at the
        // cutoff, and the sections are identical, so n of them are n times that -- which is the
        // defect butter no longer has and this function exists to keep available.
        //
        // The oracle is the closed form of one Q = 1/sqrt(2) section raised to the nth power, not
        // the pre-1.0 library and not its goldens: what is asserted is that this design IS n
        // identical Butterworth sections. testCompatibilityShim pins the pre-1.0 NUMBERS, in their
        // expanded form, against the Python replica.
        for (double cutoffHz : { 6.0, 100.0 }) {
            const double sampleRateHz = 1000.0;
            for (std::size_t sections = 1; sections <= 5; ++sections) {
                const SosParameters<double> design(
                    cascadedButterworthLowPass<double>(sections, cutoffHz, sampleRateHz));
                const std::string label = " for " + std::to_string(sections) + " sections at "
                                        + std::to_string(static_cast<int>(cutoffHz)) + " Hz";
                failed |= check(design.sections.size() == sections, "the cascade has that many sections" + label);
                // Identical, at zero tolerance: "identical sections" is the definition, not an
                // approximation, and a per-section redesign that drifted would fail here.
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
            // The one section count where the old behaviour and a true Butterworth agree.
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
