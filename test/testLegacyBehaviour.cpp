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

// CHARACTERISATION. Every case pins what this library does TODAY, right or wrong, so that the
// commit which changes it has to say so with a number. Quantities that depend on the order a sum
// is accumulated in are asserted as a band.

#include <cmath>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

#include "rtb/Filter/Designer.h"
#include "rtb/Filter/DirectFormFilter.h"
#include "rtb/Filter/StateSpaceFilter.h"
#include "rtb/Filter/TransferFunction.h"
#include "support/Check.h"
#include "support/goldens/Designer.h"
#include "support/goldens/FrequencyResponse.h"
#include "support/goldens/LegacyCascade.h"
#include "support/goldens/ResponseGrid.h"
#include "support/goldens/StateSpace.h"

using namespace rtb::filter;
using namespace rtb::test;

// This translation unit exists to call the pre-1.0 designers, which are deprecated now.
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4996)
#elif defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif

namespace {

    constexpr double pi = 3.14159265358979323846;

    // Shims, not using-declarations, which would make butter<double>(2, 6.0, 1000.0) ambiguous.
    template <typename T>
    [[nodiscard]] TransferFunction<T> butter(unsigned order, double fc, double fs) {
        return rtb::Filter::butter<T>(order, fc, fs);
    }

    template <typename T>
    [[nodiscard]] TransferFunction<T> butter2ndOrder(double fc, double fs) {
        return rtb::Filter::butter2ndOrder<T>(fc, fs);
    }

    [[nodiscard]] double radiansPerSample(double frequencyHz, double sampleRateHz) {
        return 2.0 * pi * frequencyHz / sampleRateHz;
    }

    [[nodiscard]] const goldens::LegacyCascade& findCascade(std::size_t order, double cutoffHz,
                                                            double sampleRateHz) {
        for (const goldens::LegacyCascade& cascade : goldens::legacyCascades) {
            if (cascade.order == order && cascade.cutoffHz == cutoffHz && cascade.sampleRateHz == sampleRateHz)
                return cascade;
        }
        std::cerr << "no golden cascade for order " << order << "\n";
        std::abort();
    }

    [[nodiscard]] const goldens::StateSpaceResponse& findStateSpaceResponse(const char* mode, double cutoffHz,
                                                                            double sampleRateHz) {
        for (const goldens::StateSpaceResponse& row : goldens::stateSpaceResponses) {
            if (std::strcmp(row.mode, mode) == 0 && row.cutoffHz == cutoffHz && row.sampleRateHz == sampleRateHz)
                return row;
        }
        std::cerr << "no golden state-space response for " << mode << "\n";
        std::abort();
    }

    // Bisection on the gain, which is monotone through the cutoff for every design here.
    [[nodiscard]] double cascadeMinusThreeDbHz(unsigned order, double cutoffHz, double sampleRateHz) {
        TransferFunction<double> tf(butter<double>(order, cutoffHz, sampleRateHz));
        double low = 1e-6;
        double high = sampleRateHz * 0.4999;
        for (int iteration = 0; iteration < 200; ++iteration) {
            const double middle = 0.5 * (low + high);
            if (tf.getGainAt(radiansPerSample(middle, sampleRateHz)) > goldens::minusThreeDecibels)
                low = middle;
            else
                high = middle;
        }
        return 0.5 * (low + high);
    }

    [[nodiscard]] StateSpaceFilter<double>::Parameters legacyStateSpaceParameters(double cutoffHz) {
        return StateSpaceFilter<double>::Parameters{ .cutoffHz = cutoffHz,
                                                     .mode = StateSpaceFilter<double>::Mode::Legacy,
                                                     .prewarp = false };
    }

    // The full two-by-two normal equations: the tail is not a whole number of periods, and
    // ignoring the cross term costs three digits.
    [[nodiscard]] double stateSpaceMagnitude(double cutoffHz, double sampleRateHz, double probeHz) {
        StateSpaceFilter<double> filter(legacyStateSpaceParameters(cutoffHz));
        const int settleSamples = 20000;
        const int samplesPerCycle = static_cast<int>(std::floor(sampleRateHz / probeHz));
        const int sampleCount = settleSamples + 400 * samplesPerCycle;
        double sinSin{ 0.0 }, cosCos{ 0.0 }, sinCos{ 0.0 }, outSin{ 0.0 }, outCos{ 0.0 };
        for (int i = 0; i < sampleCount; ++i) {
            const double time = i / sampleRateHz;
            const double phase = 2.0 * pi * probeHz * time;
            const double y = filter.filter(std::sin(phase), time);
            if (i >= settleSamples) {
                const double s = std::sin(phase);
                const double c = std::cos(phase);
                sinSin += s * s;
                cosCos += c * c;
                sinCos += s * c;
                outSin += y * s;
                outCos += y * c;
            }
        }
        const double determinant = sinSin * cosCos - sinCos * sinCos;
        return std::hypot((outSin * cosCos - outCos * sinCos) / determinant,
                          (outCos * sinSin - outSin * sinCos) / determinant);
    }

    [[nodiscard]] double stateSpaceMinusThreeDbHz(double cutoffHz, double sampleRateHz) {
        double low = sampleRateHz * 1e-4;
        double high = sampleRateHz * 0.45;
        for (int iteration = 0; iteration < 60; ++iteration) {
            const double middle = 0.5 * (low + high);
            if (stateSpaceMagnitude(cutoffHz, sampleRateHz, middle) > 1.0 / std::sqrt(2.0))
                low = middle;
            else
                high = middle;
        }
        return 0.5 * (low + high);
    }

    [[nodiscard]] double directFormStepFinalValue(unsigned order, double cutoffHz, double sampleRateHz,
                                                  int sampleCount) {
        DirectFormFilter<double> filter(butter<double>(order, cutoffHz, sampleRateHz));
        double y{ 0.0 };
        for (int i = 0; i < sampleCount; ++i)
            y = filter.filter(1.0);
        return y;
    }

    int runCascadeSizes() {
        bool failed{ false };
        // butter(order) cascades identical sections, so odd orders are silently rounded up.
        const std::size_t expected[]{ 3, 3, 5, 5, 7, 7, 9, 9 };
        for (unsigned order = 1; order <= 8; ++order) {
            TransferFunction<double> tf(butter<double>(order, 6.0, 1000.0));
            const std::string label = " for butter(" + std::to_string(order) + ", 6, 1000)";
            failed |= check(tf.getNumeratorSize() == expected[order - 1],
                            "numerator size is " + std::to_string(expected[order - 1]) + label);
            failed |= check(tf.getDenominatorSize() == expected[order - 1],
                            "denominator size is " + std::to_string(expected[order - 1]) + label);
            failed |= check(tf.getNumeratorSize() == findCascade(order, 6.0, 1000.0).coefficientCount,
                            "and it is what the golden replica of this design says" + label);
        }
        return failed ? 1 : 0;
    }

    int runCascadeGainAtCutoff() {
        bool failed{ false };
        // -3.0103 dB PER SECTION rather than at the cutoff. Measured |gain - n*(-3.0103)| at one
        // to four sections: 1.8e-14, 7.3e-10, 1.7e-8, 6.2e-4, within a last digit across MSVC
        // 14.44, GCC 11.4 and clang-cl 19.1.5; the tolerances below add 55x, 14x, 5.8x and 1.6x.
        const double tolerance[]{ 1e-12, 1e-8, 1e-7, 1e-3 };
        for (unsigned order = 1; order <= 8; ++order) {
            const goldens::LegacyCascade& golden = findCascade(order, 6.0, 1000.0);
            TransferFunction<double> tf(butter<double>(order, 6.0, 1000.0));
            const double got = tf.getGainAt(radiansPerSample(6.0, 1000.0));
            const double want = static_cast<double>(golden.sectionCount) * goldens::minusThreeDecibels;
            failed |= checkClose(got, want, tolerance[golden.sectionCount - 1],
                                 "butter(" + std::to_string(order) + ", 6, 1000) is "
                                     + std::to_string(golden.sectionCount) + " times -3.0103 dB down at 6 Hz");
        }
        return failed ? 1 : 0;
    }

    int runCascadeMinusThreeDbPoints() {
        bool failed{ false };
        // Asking for 6 Hz gets 4.81 Hz at order 4 and 4.28 Hz at order 6.
        for (unsigned order : { 4u, 6u }) {
            const goldens::LegacyCascade& golden = findCascade(order, 6.0, 1000.0);
            failed |= checkClose(cascadeMinusThreeDbHz(order, 6.0, 1000.0), golden.minusThreeDbHz, 1e-4,
                                 "butter(" + std::to_string(order) + ", 6, 1000) falls to -3 dB early");
        }
        failed |= checkClose(cascadeMinusThreeDbHz(2, 6.0, 1000.0), 6.0, 1e-9,
                             "butter(2, 6, 1000) falls to -3 dB at the cutoff that was asked for");
        return failed ? 1 : 0;
    }

    int runSecondOrderMatchesScipy() {
        bool failed{ false };
        // Measured disagreement with scipy is at worst 3.7e-16 relative on the numerator and
        // 4.6e-16 on the denominator, the same on MSVC and GCC.
        for (const goldens::SecondOrderDesign& golden : goldens::secondOrderDesigns) {
            TransferFunction<double> tf(butter2ndOrder<double>(golden.cutoffHz, golden.sampleRateHz));
            const std::string label = " at " + std::to_string(static_cast<int>(golden.cutoffHz)) + " Hz, "
                                    + std::to_string(static_cast<int>(golden.sampleRateHz)) + " Hz";
            for (unsigned i = 0; i < 3; ++i) {
                failed |= checkCloseRel(tf.getNumeratorCoefficient(i).real(), golden.numerator[i], 1e-15,
                                        "b[" + std::to_string(i) + "] matches scipy" + label);
                failed |= checkCloseRel(tf.getDenominatorCoefficient(i).real(), golden.denominator[i], 1e-15,
                                        "a[" + std::to_string(i) + "] matches scipy" + label);
                failed |= checkClose(tf.getNumeratorCoefficient(i).imag(), 0.0, 0.0, "b[" + std::to_string(i) + "] is real" + label);
                failed |= checkClose(tf.getDenominatorCoefficient(i).imag(), 0.0, 0.0, "a[" + std::to_string(i) + "] is real" + label);
            }
        }
        return failed ? 1 : 0;
    }

    int runStateSpaceLegacyResponse() {
        bool failed{ false };
        // Tolerance zero: IEEE-754 specifies every operation in the recursion exactly, and the
        // sequence measured identical on MSVC 14.44 and GCC 11.4.
        for (const goldens::StateSpaceSequence& sequence : goldens::stateSpaceSequences) {
            if (std::strcmp(sequence.mode, "legacy") != 0)
                continue;
            const goldens::StateSpaceSignal* signal{ nullptr };
            for (const goldens::StateSpaceSignal& candidate : goldens::stateSpaceSignals) {
                if (std::strcmp(candidate.name, sequence.signalName) == 0)
                    signal = &candidate;
            }
            if (signal == nullptr) {
                failed |= check(false, std::string("a signal exists for ") + sequence.signalName);
                continue;
            }
            StateSpaceFilter<double> filter(legacyStateSpaceParameters(sequence.cutoffHz));
            double worstValue{ 0.0 };
            double worstFirst{ 0.0 };
            double worstSecond{ 0.0 };
            for (std::size_t i = 0; i < signal->sampleCount; ++i) {
                const double y = filter.filter(signal->values[i], signal->times[i]);
                worstValue = std::max(worstValue, std::abs(y - sequence.value[i]));
                worstFirst = std::max(worstFirst,
                                      std::abs(filter.getFilteredFirstDerivative() - sequence.firstDerivative[i]));
                worstSecond = std::max(worstSecond,
                                       std::abs(filter.getFilteredSecondDerivative() - sequence.secondDerivative[i]));
            }
            const std::string label = std::string(" on ") + sequence.signalName;
            failed |= checkClose(worstValue, 0.0, 0.0, "the filtered value reproduces the replica exactly" + label);
            failed |= checkClose(worstFirst, 0.0, 0.0, "the first derivative does too" + label);
            failed |= checkClose(worstSecond, 0.0, 0.0, "and the second derivative does too" + label);
        }

        // Critically damped at f0/sqrt(2), not Butterworth at f0, because the trapezoid averages
        // the input with the previous filtered OUTPUT.
        const goldens::StateSpaceResponse& atSixHz = findStateSpaceResponse("legacy", 6.0, 1000.0);
        const goldens::StateSpaceResponse& atThreeHundredHz = findStateSpaceResponse("legacy", 300.0, 1000.0);
        failed |= checkClose(20.0 * std::log10(stateSpaceMagnitude(6.0, 1000.0, 6.0)), atSixHz.gainAtCutoffDb,
                             1e-9, "6 Hz at 1 kHz is 9.59 dB down at the cutoff it was asked for");
        failed |= checkClose(stateSpaceMinusThreeDbHz(6.0, 1000.0), atSixHz.minusThreeDbHz, 1e-9,
                             "and turns over at 2.705 Hz instead");
        failed |= checkClose(stateSpaceMinusThreeDbHz(300.0, 1000.0), atThreeHundredHz.minusThreeDbHz, 1e-9,
                             "300 Hz at 1 kHz turns over at 97.44 Hz");

        StateSpaceFilter<double> constantFilter(legacyStateSpaceParameters(6.0));
        double dcOutput{ 0.0 };
        for (int i = 0; i < 20000; ++i)
            dcOutput = constantFilter.filter(1.0, i / 1000.0);
        failed |= checkClose(dcOutput, 1.0, 1e-9, "a constant passes through at unit gain");
        return failed ? 1 : 0;
    }

    int runExpandedDirectFormLosesDcGain() {
        bool failed{ false };
        // Bounds, not values: what the step settles on depends on the accumulation order as much
        // as on the design. Measured |dc - 1| after 4000 samples: 6.07e-7 at order 6 and 1 kHz
        // against a bound of 1e-5, and 9.48e-2 at order 8 and 2 kHz against 5e-2.
        const int sampleCount = 4000;
        const double atOrderFourFastRate = std::abs(directFormStepFinalValue(4, 6.0, 2000.0, sampleCount) - 1.0);
        const double atOrderSixFastRate = std::abs(directFormStepFinalValue(6, 6.0, 2000.0, sampleCount) - 1.0);
        const double atOrderEightFastRate = std::abs(directFormStepFinalValue(8, 6.0, 2000.0, sampleCount) - 1.0);
        const double atOrderSix = std::abs(directFormStepFinalValue(6, 6.0, 1000.0, sampleCount) - 1.0);

        failed |= check(atOrderSix < 1e-5, "order 6 at 1 kHz still holds its DC gain to 1e-5");
        failed |= check(atOrderEightFastRate > 0.05, "order 8 at 2 kHz has lost more than 5 per cent of it");
        failed |= check(atOrderFourFastRate < atOrderSixFastRate && atOrderSixFastRate < atOrderEightFastRate,
                        "and the loss grows with the order, 4 then 6 then 8");
        for (double sampleRateHz : { 1000.0, 2000.0 }) {
            const double atOrderTen = directFormStepFinalValue(10, 6.0, sampleRateHz, sampleCount);
            failed |= check(std::abs(atOrderTen) > 1e6,
                            "order 10 at " + std::to_string(static_cast<int>(sampleRateHz))
                                + " Hz does not converge at all, it diverges");
        }
        std::cout << "\tmeasured |dc - 1| after " << sampleCount << " samples:"
                  << " order 4 at 2 kHz " << atFullPrecision(atOrderFourFastRate)
                  << ", order 6 at 2 kHz " << atFullPrecision(atOrderSixFastRate)
                  << ", order 8 at 2 kHz " << atFullPrecision(atOrderEightFastRate)
                  << ", order 6 at 1 kHz " << atFullPrecision(atOrderSix) << std::endl;
        return failed ? 1 : 0;
    }

    int runFrequencyResponseSignConvention() {
        bool failed{ false };
        // getGainAt and getPhaseAt evaluate at e^{+jw} and then negate the phase: two errors that
        // cancel for real coefficients, which is the answer pinned here.
        TransferFunction<double> tf(butter2ndOrder<double>(6.0, 1000.0));
        const double got = tf.getPhaseAt(goldens::counterExampleRadiansPerSample);
        failed |= checkClose(got, goldens::secondOrderPhaseRadAtCounterExample, 1e-12,
                             "the phase of butter2ndOrder(6, 1000) at 20 Hz agrees with scipy");
        failed |= check(got < 0.0, "and it is negative, which is what the convention has to keep");
        failed |= checkClose(tf.getGainAt(goldens::counterExampleRadiansPerSample),
                             20.0 * std::log10(goldens::secondOrderMagnitudeAtCounterExample), 1e-12,
                             "so does the gain at the same point");
        return failed ? 1 : 0;
    }

    int runPassStartsFromZeroState() {
        bool failed{ false };
        // pass() resets to a zero state, so a signal already at 700 N spends the settling time
        // climbing to it. Measured across direct form I and II transposed: the first sample is
        // bit-for-bit 0.24222893634737269 and the mean moves by 3.4e-12 of 281 N.
        DirectFormFilter<double> filter(butter<double>(2, 6.0, 1000.0));
        const std::vector<double> input(1000, 700.0);
        const std::vector<double> output(filter.pass(input));
        failed |= check(output.size() == input.size(), "pass returns one sample per input sample");
        failed |= checkClose(output[0], 0.24222893634737269, 1e-3, "the first output is 0.2422 N, not 700 N");
        double sumOfErrors{ 0.0 };
        for (std::size_t i = 0; i < 100; ++i)
            sumOfErrors += std::abs(output[i] - 700.0);
        failed |= checkClose(sumOfErrors / 100.0, 281.53365844765744, 0.1,
                             "and the mean error over the first 100 samples is 281.53 N");
        // Sample 87 is still 0.32 per cent out, and the response overshoots on the way.
        std::size_t firstWithinOnePerMille{ output.size() };
        for (std::size_t i = 0; i < output.size(); ++i) {
            if (std::abs(output[i] - 700.0) < 0.7) {
                firstWithinOnePerMille = i;
                break;
            }
        }
        failed |= check(firstWithinOnePerMille == 88,
                        "sample 88 is the first one inside 0.1 per cent of 700 N");
        failed |= checkClose(output[999], 700.0, 1e-6, "by the end of the second it has settled on 700 N");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "cascadeSizes", &runCascadeSizes },
        { "cascadeGainAtCutoff", &runCascadeGainAtCutoff },
        { "cascadeMinusThreeDbPoints", &runCascadeMinusThreeDbPoints },
        { "secondOrderMatchesScipy", &runSecondOrderMatchesScipy },
        { "stateSpaceLegacyResponse", &runStateSpaceLegacyResponse },
        { "expandedDirectFormLosesDcGain", &runExpandedDirectFormLosesDcGain },
        { "frequencyResponseSignConvention", &runFrequencyResponseSignConvention },
        { "passStartsFromZeroState", &runPassStartsFromZeroState },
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

#if defined(_MSC_VER)
#pragma warning(pop)
#elif defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif
