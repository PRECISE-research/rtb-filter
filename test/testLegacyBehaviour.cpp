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

// CHARACTERISATION. Every case here pins what this library does TODAY, right or wrong, and several
// of them pin things that are wrong: butter(order) cascades identical biquads so a 4th-order design
// is 6 dB down at its cutoff instead of 3; the expanded high-order polynomial run in direct form
// loses its DC gain; StateSpaceFilter asks for 6 Hz and delivers 2.7 Hz. None of that is asserted
// because it is correct. It is asserted so that the commit that changes it has to say so, with a
// number, instead of moving somebody's published results in silence.
//
// As each behaviour is corrected, the case that pins it moves onto the legacy entry point that
// keeps reproducing the old numbers -- rtb::Filter::butter, cascadedButterworthLowPass,
// StateSpaceFilter Mode::Legacy -- rather than being deleted. A characterisation test that is
// deleted when the code changes was never characterising anything.
//
// Quantities that depend on the order a sum is accumulated in are asserted as a BAND, never as an
// exact value. Where that applies the case says what was measured, on which compiler, and why the
// band is the width it is.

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

// The pre-1.0 designers this file characterises now live only in the deprecated namespace, and this
// translation unit exists to call them, so the diagnostic is turned off for the whole of it and
// turned back on at the foot of the file -- the same push/pop testCompatibilityShim.cpp uses, and
// for the same reason.
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4996)
#elif defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif

namespace {

    constexpr double pi = 3.14159265358979323846;

    // butter and butter2ndOrder moved into the deprecated namespace when butter became a true
    // Nth-order Butterworth, so these two shims give the cases below the spelling they were written
    // with. They are in this anonymous namespace on purpose: an unqualified butter inside it finds
    // this one and stops, where a using-declaration at file scope would put it in the same overload
    // set as rtb::filter::butter and make butter<double>(2, 6.0, 1000.0) ambiguous on the literal.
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

    // The pre-1.0 recursion is Mode::Legacy now, and every state-space measurement in this file is
    // a measurement of that recursion.
    [[nodiscard]] StateSpaceFilter<double>::Parameters legacyStateSpaceParameters(double cutoffHz) {
        return StateSpaceFilter<double>::Parameters{ .cutoffHz = cutoffHz,
                                                     .mode = StateSpaceFilter<double>::Mode::Legacy,
                                                     .prewarp = false };
    }

    // Drives the filter with a sine and fits the steady-state tail against sin and cos. The full
    // two-by-two normal equations, not two separate projections: the tail is not an exact number of
    // periods, sin and cos are not orthogonal over it, and ignoring the cross term costs three
    // digits -- enough to make the -3 dB point come out 2.7030 instead of 2.7051.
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
        // butter(order) multiplies in one more identical second-order section for every even index
        // below order, so orders 2k-1 and 2k give the same filter and the expanded polynomial is
        // 2*ceil(order/2)+1 long. Odd orders are silently rounded up; that is the defect.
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
        // A Butterworth is 3.0103 dB down at its cutoff. This one is 3.0103 dB down PER SECTION, so
        // asking for order 4 gives -6.02 dB and order 6 gives -9.03 dB.
        //
        // The tolerance has to widen with the section count, and that is the second defect rather
        // than a weak test: the sections are multiplied out into one polynomial of order 2n, and
        // evaluating that polynomial at e^{jw} cancels away digits, the more of them the higher the
        // order. Measured here, |gain - n*(-3.0103)| for butter(order, 6, 1000):
        //
        //   sections  MSVC 14.44      GCC 11.4        clang-cl 19.1.5
        //   1         1.776357e-14    1.820766e-14    1.776357e-14
        //   2         7.283729e-10    7.283738e-10    7.283729e-10
        //   3         1.720036e-08    1.720036e-08    1.720036e-08
        //   4         6.176072e-04    6.176072e-04    6.176072e-04
        //
        // The three toolchains give the same double at three and four sections and differ only in
        // its last digit at one and two, so the band is wide because the quantity is ill
        // conditioned, not because the compilers disagree about it. Each tolerance below is the
        // worst of the three measurements with a margin: 55x at one section, 14x at two, 5.8x at
        // three, 1.6x at four. The last is deliberately close -- those three toolchains produce that
        // number bit for bit, and a looser band would stop describing this design at all.
        //
        // The same cascade at 6 Hz/2 kHz is worse again, -11.411790132337901 dB where four sections
        // would be -12.0412, an error of 0.63 dB. That configuration is characterised by the golden
        // replica rather than pinned here, which is why this case stops at four sections.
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
        // Where the cascade really turns over. Asking for 6 Hz gets 4.81 Hz at order 4 and 4.28 Hz
        // at order 6, because each extra section takes another 3 dB out at the nominal cutoff.
        for (unsigned order : { 4u, 6u }) {
            const goldens::LegacyCascade& golden = findCascade(order, 6.0, 1000.0);
            failed |= checkClose(cascadeMinusThreeDbHz(order, 6.0, 1000.0), golden.minusThreeDbHz, 1e-4,
                                 "butter(" + std::to_string(order) + ", 6, 1000) falls to -3 dB early");
        }
        // Order 1 and 2 are the one case the library gets right, and they must land on the cutoff.
        failed |= checkClose(cascadeMinusThreeDbHz(2, 6.0, 1000.0), 6.0, 1e-9,
                             "butter(2, 6, 1000) falls to -3 dB at the cutoff that was asked for");
        return failed ? 1 : 0;
    }

    int runSecondOrderMatchesScipy() {
        bool failed{ false };
        // The one design in the library that is already right. This case must never change: scipy is
        // the oracle, and the measured disagreement over these designs is at worst 3.7e-16 relative on
        // the numerator and 4.6e-16 on the denominator, the same on MSVC and GCC, so exact equality
        // would be the wrong assertion and 1e-15 relative is the right one.
        for (const goldens::SecondOrderDesign& golden : goldens::secondOrderDesigns) {
            TransferFunction<double> tf(butter2ndOrder<double>(golden.cutoffHz, golden.sampleRateHz));
            const std::string label = " at " + std::to_string(static_cast<int>(golden.cutoffHz)) + " Hz, "
                                    + std::to_string(static_cast<int>(golden.sampleRateHz)) + " Hz";
            for (unsigned i = 0; i < 3; ++i) {
                failed |= checkCloseRel(tf.getNumeratorCoefficient(i).real(), golden.numerator[i], 1e-15,
                                        "b[" + std::to_string(i) + "] matches scipy" + label);
                failed |= checkCloseRel(tf.getDenominatorCoefficient(i).real(), golden.denominator[i], 1e-15,
                                        "a[" + std::to_string(i) + "] matches scipy" + label);
                // Real coefficients that happen to be carried in a complex vector. If an imaginary
                // part ever appears here the design has stopped being a real filter.
                failed |= checkClose(tf.getNumeratorCoefficient(i).imag(), 0.0, 0.0, "b[" + std::to_string(i) + "] is real" + label);
                failed |= checkClose(tf.getDenominatorCoefficient(i).imag(), 0.0, 0.0, "a[" + std::to_string(i) + "] is real" + label);
            }
        }
        return failed ? 1 : 0;
    }

    int runStateSpaceLegacyResponse() {
        bool failed{ false };
        // The strongest pin in this file: the library's own output against a replica of its
        // recursion, sample by sample, at a tolerance of zero. The recursion is only +, -, * and /
        // on doubles plus one sqrt, all of which IEEE-754 specifies exactly, so the sequence is
        // reproducible bit for bit -- measured identical on MSVC 14.44 and GCC 11.4, worst
        // difference 0 across all three signals and all three outputs. Any movement at all is a real
        // change to the filter, which is exactly what this case exists to catch.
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

        // What that recursion is as a filter, measured rather than derived. Asking for 6 Hz at 1 kHz
        // gives a filter that is 9.59 dB down at 6 Hz and turns over at 2.705 Hz, because the
        // trapezoid averages the input with the previous filtered OUTPUT instead of the previous raw
        // input. It is critically damped at f0/sqrt(2), not Butterworth at f0.
        const goldens::StateSpaceResponse& atSixHz = findStateSpaceResponse("legacy", 6.0, 1000.0);
        const goldens::StateSpaceResponse& atThreeHundredHz = findStateSpaceResponse("legacy", 300.0, 1000.0);
        failed |= checkClose(20.0 * std::log10(stateSpaceMagnitude(6.0, 1000.0, 6.0)), atSixHz.gainAtCutoffDb,
                             1e-9, "6 Hz at 1 kHz is 9.59 dB down at the cutoff it was asked for");
        failed |= checkClose(stateSpaceMinusThreeDbHz(6.0, 1000.0), atSixHz.minusThreeDbHz, 1e-9,
                             "and turns over at 2.705 Hz instead");
        failed |= checkClose(stateSpaceMinusThreeDbHz(300.0, 1000.0), atThreeHundredHz.minusThreeDbHz, 1e-9,
                             "300 Hz at 1 kHz turns over at 97.44 Hz");

        // DC is the one thing it does get right, and the corrected filter must keep it.
        StateSpaceFilter<double> constantFilter(legacyStateSpaceParameters(6.0));
        double dcOutput{ 0.0 };
        for (int i = 0; i < 20000; ++i)
            dcOutput = constantFilter.filter(1.0, i / 1000.0);
        failed |= checkClose(dcOutput, 1.0, 1e-9, "a constant passes through at unit gain");
        return failed ? 1 : 0;
    }

    int runExpandedDirectFormLosesDcGain() {
        bool failed{ false };
        // A BAND, not a pin. The cascade is multiplied out into one polynomial of order 2n, and
        // above about order 6 the recursion stops holding its DC gain whatever structure runs it.
        // The value it settles on is a property of the order the additions happen in as much as of
        // the design, so the assertions are bounds and an ordering rather than numbers.
        //
        // Re-measured after DirectFormFilter became a real direct form II transposed. At order 8 and
        // 2 kHz the step now settles on 1.09480 after 4000 samples, where the pre-1.0 direct form I
        // with its circular buffers gave 1.2851; scipy.signal.lfilter on the same coefficients gives
        // 1.09480 too, because DF2T here runs lfilter's recursion in lfilter's accumulation order.
        // Every bound below still holds, and the margins are printed at the foot of the case: order 6
        // at 1 kHz is 6.07e-7 against a bound of 1e-5, and order 8 at 2 kHz is 9.48e-2 against a
        // bound of 5e-2 -- less than a factor of two, and deliberately not widened, because the
        // quantity the bound is about is exactly this ill conditioned.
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
        // Printed so that the numbers behind the bounds are in the log and a change in them is
        // visible even while the bounds still hold.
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
        // cancel for real coefficients. This pins the real-coefficient answer so that the commit
        // which fixes the convention has to show it does not move -- it is the complex case that
        // moves, and that oracle is in the goldens rather than here.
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
        // pass() resets to a zero state, so a signal that is already at 700 N spends the filter's
        // whole settling time climbing to it: the first output is 0.24 N and the mean error over the
        // first 100 samples is 281 N. This is the behaviour a steady-state initialisation changes,
        // and pass()'s default must NOT change with it, because every downstream's first hundred
        // samples would move.
        //
        // Re-measured after DirectFormFilter became a real direct form II transposed: the same
        // numbers. At order 2 the two structures agree to the last digits -- the first sample is
        // bit-for-bit 0.24222893634737269 and the mean moves by 3.4e-12 of 281 N -- so this
        // start-up transient is a property of starting from rest and not of how the recursion is
        // arranged, which is what makes it worth pinning.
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
        // How long the transient lasts. Sample 88 is the first one inside 0.1 per cent of 700 N --
        // sample 87 is still 2.24 N out, 0.32 per cent -- and by the end of the second the filter
        // has arrived, which is what says the 281 N above is a start-up transient and not a gain
        // error. The response overshoots on the way, so "first inside" is not "stays inside".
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
