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

#include <cmath>
#include <cstddef>
#include <iostream>
#include <numbers>
#include <random>
#include <span>
#include <string>
#include <vector>

// The pre-1.0 implementation, vendored under benchmark/legacy/ and timed in the same binary with
// the same compiler, flags and buffers as the code that replaced it. Two binaries would compare
// two builds as much as two implementations.
//
// It is included FIRST and its include guards are undefined immediately afterwards, because the
// vendored headers carry the pre-1.0 guards, which are still the guards of the current headers of
// the same name; whichever set came second would otherwise be skipped in silence. Renaming them in
// the vendored copies would be an edit, and a baseline that has been edited is not a baseline.
//
// The warnings suppressed for these three includes are real -- four -Wreorder sites and the four
// parameters the pre-1.0 StateSpaceFilter::resetState(...) overload ignores, which is the defect
// doc/migration.md describes -- and the fix would be an edit to the baseline. The guard names
// __clang__ because clang-cl defines neither __GNUC__ nor a GCC version but does understand
// #pragma GCC diagnostic, and -Wunused-parameter is in its /W4 and in no other warning set here.
#if defined(__GNUC__) || defined(__clang__)
#    pragma GCC diagnostic push
#    pragma GCC diagnostic ignored "-Wreorder"
#    pragma GCC diagnostic ignored "-Wunused-parameter"
#endif
#include "legacy/Designer.h"
#include "legacy/Filter.h"
#include "legacy/StateSpaceFilter.h"
#if defined(__GNUC__) || defined(__clang__)
#    pragma GCC diagnostic pop
#endif

#undef rtb_Filter_Designer_h
#undef rtb_Filter_Filter_h
#undef rtb_Filter_Polynomial_h
#undef rtb_Filter_StateSpaceFilter_h
#undef rtb_Filter_TransferFunction_h

#include "rtb/Filter/AdaptiveLineCanceller.h"
#include "rtb/Filter/Biquad.h"
#include "rtb/Filter/CombFilter.h"
#include "rtb/Filter/Designer.h"
#include "rtb/Filter/DirectFormFilter.h"
#include "rtb/Filter/LmsFilter.h"
#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/SosFilter.h"
#include "rtb/Filter/SosFilterBank.h"
#include "rtb/Filter/StateSpaceFilter.h"
#include "rtb/Filter/TransferFunction.h"
#include "rtb/Filter/Types.h"

#include "Benchmark.h"

namespace {

    using rtb::benchmark::printSectionHeading;
    using rtb::benchmark::printSizeHeading;
    using rtb::benchmark::printSizeRow;
    using rtb::benchmark::printTableHeading;
    using rtb::benchmark::ResultUse;
    using rtb::benchmark::run;

    // 16384 doubles is 128 kB, which sits in L2 and in no L1: a smaller buffer would report a
    // filter's arithmetic as free, and one large enough to stream from memory would report every
    // filter as equally slow.
    constexpr std::size_t bufferSize{ 16384 };
    constexpr std::size_t blockSize{ 4096 };
    constexpr double sampleRateHz{ 1000.0 };
    constexpr double cutoffHz{ 6.0 };
    constexpr double timeStepSeconds{ 1.0 / sampleRateHz };

    // Generated once and handed to every case, so that two variants of the same filter read exactly
    // the same bytes and the difference between their times is arithmetic and not memory traffic.
    struct Signals {
        // Uniform on [-1, 1]: every sample in the normal range, so no case measures the cost of
        // subnormals, and no structure a filter can settle into and stop working for.
        std::vector<double> whiteNoise;
        // Zero, then one from sample 1024 on. The edge is inside the first 4096 samples so that the
        // block cases, which read that prefix, filter a transient and not a buffer of zeros.
        std::vector<double> step;
        std::vector<double> sine;
        // Drawn in advance, so that no case has a random number generator inside its timed loop.
        std::vector<double> timeStepJitter;
        std::vector<double> responseAngles;
    };

    [[nodiscard]] Signals makeSignals() {
        Signals signals;
        signals.whiteNoise.reserve(bufferSize);
        signals.step.reserve(bufferSize);
        signals.sine.reserve(bufferSize);
        signals.timeStepJitter.reserve(bufferSize);
        signals.responseAngles.reserve(bufferSize);

        // A fixed seed, so that a difference between two runs is the machine and not the data.
        std::mt19937 generator{ 20240101u };
        std::uniform_real_distribution<double> uniform{ -1.0, 1.0 };
        for (std::size_t i = 0; i < bufferSize; ++i) {
            signals.whiteNoise.push_back(uniform(generator));
            signals.step.push_back(i < bufferSize / 16 ? 0.0 : 1.0);
            signals.sine.push_back(
                std::sin(2.0 * std::numbers::pi * 10.0 * static_cast<double>(i) / sampleRateHz));
            signals.timeStepJitter.push_back(uniform(generator));
            signals.responseAngles.push_back(std::numbers::pi * (static_cast<double>(i) + 0.5)
                                             / static_cast<double>(bufferSize));
        }
        return signals;
    }

    // An FIR is here because it is the shape a downstream user arrives with when they paste
    // coefficients out of MATLAB, and because it isolates the numerator loop from the feedback one.
    [[nodiscard]] std::vector<double> movingAverageNumerator() {
        return std::vector<double>(20, 1.0 / 20.0);
    }

    [[nodiscard]] std::vector<double> unitDenominator() { return std::vector<double>{ 1.0 }; }

    // Every number below rests on the claim that the optimiser cannot delete a timed body, so the
    // claim is measured first. Both rows time the SAME body, with no state and no stores, and
    // differ only in whether the result reaches consume(): if the sink were doing nothing the two
    // would be equal, and instead the second falls to the cost of an empty do-while.
    void benchmarkHarnessControl(const Signals& signals) {
        printSectionHeading("Harness control: what the sink is worth, per sample");
        printTableHeading();

        const auto sumOfSquares = [&signals] {
            double accumulator{ 0.0 };
            for (std::size_t i = 0; i < bufferSize; ++i)
                accumulator += signals.whiteNoise[i] * signals.whiteNoise[i];
            return accumulator;
        };
        run("control: a pure sum over the buffer, result consumed", bufferSize, [] {},
            sumOfSquares);
        run<ResultUse::Unused>("control: the same sum, result unused", bufferSize, [] {},
                               sumOfSquares);
    }

    void benchmarkSampleLoop(const Signals& signals) {
        printSectionHeading("Second-order sections, per sample");
        printTableHeading();

        rtb::filter::Biquad<double> biquad{ rtb::filter::lowPassBiquad<double>(
            cutoffHz, sampleRateHz, std::numbers::sqrt2 / 2.0) };
        run("Biquad::filter", bufferSize, [&] { biquad.resetState(); },
            [&] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i)
                    accumulator += biquad.filter(signals.whiteNoise[i]);
                return accumulator;
            });

        for (const std::size_t order : { std::size_t{ 2 }, std::size_t{ 4 }, std::size_t{ 6 } }) {
            rtb::filter::SosFilter<double> sos{ rtb::filter::butter<double>(order, cutoffHz,
                                                                           sampleRateHz) };
            run("SosFilter::filter, order " + std::to_string(order), bufferSize,
                [&] { sos.resetState(); },
                [&] {
                    double accumulator{ 0.0 };
                    for (std::size_t i = 0; i < bufferSize; ++i)
                        accumulator += sos.filter(signals.whiteNoise[i]);
                    return accumulator;
                });
        }

        printSectionHeading("A block of 4096 samples, per sample");
        printTableHeading();

        rtb::filter::SosFilter<double> blockFilter{ rtb::filter::butter<double>(4, cutoffHz,
                                                                               sampleRateHz) };
        std::vector<double> blockOutput(blockSize, 0.0);
        // Both rows read THIS buffer: the pair is here to price one allocation, not two sets of
        // cache lines.
        const std::vector<double> blockInput(signals.step.begin(),
                                             signals.step.begin() + blockSize);
        run("SosFilter::process, caller's buffer", blockSize, [&] { blockFilter.resetState(); },
            [&] {
                blockFilter.process(std::span<const double>(blockInput),
                                    std::span<double>(blockOutput));
                return blockOutput.back();
            });

        // pass() is the same arithmetic plus one std::vector per call, so the gap between these two
        // rows is what the block API is worth.
        run("SosFilter::pass, returns a vector", blockSize, [&] { blockFilter.resetState(); },
            [&] { return blockFilter.pass(blockInput).back(); });
    }

    void benchmarkGeneralForm(const Signals& signals) {
        printSectionHeading("General (b, a) filtering, per sample: new DF2T against pre-1.0");
        printTableHeading();

        // The SAME coefficients on both sides: detail::legacyExpandedCascade is what
        // rtb::Filter::butter returned, so the only difference left is the recursion.
        const rtb::filter::TransferFunction<double> secondOrder{
            rtb::filter::detail::legacyExpandedCascade<double>(2, cutoffHz, sampleRateHz)
        };
        const rtb::filter::TransferFunction<double> sixthOrder{
            rtb::filter::detail::legacyExpandedCascade<double>(6, cutoffHz, sampleRateHz)
        };
        const rtb::filter::TransferFunction<double> movingAverage{ movingAverageNumerator(),
                                                                   unitDenominator(), sampleRateHz };

        rtb::filter::DirectFormFilter<double> newSecondOrder{ secondOrder };
        rtb::filter::DirectFormFilter<double> newSixthOrder{ sixthOrder };
        rtb::filter::DirectFormFilter<double> newMovingAverage{ movingAverage };

        rtb::filter::legacy::Filter<double> oldSecondOrder{
            rtb::filter::legacy::butter2ndOrder<double>(cutoffHz, sampleRateHz)
        };
        rtb::filter::legacy::Filter<double> oldSixthOrder{
            rtb::filter::legacy::butter<double>(6, cutoffHz, sampleRateHz)
        };
        rtb::filter::legacy::Filter<double> oldMovingAverage{
            rtb::filter::legacy::TransferFunction<double>(
                rtb::filter::legacy::Polynomial<double>(movingAverageNumerator()),
                rtb::filter::legacy::Polynomial<double>(unitDenominator()))
        };

        const auto sweep = [&signals](auto& subject) {
            return [&signals, &subject] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i)
                    accumulator += subject.filter(signals.whiteNoise[i]);
                return accumulator;
            };
        };

        run("DirectFormFilter::filter, 2nd-order Butterworth", bufferSize,
            [&] { newSecondOrder.resetState(); }, sweep(newSecondOrder));
        run("  pre-1.0 Filter::filter, 2nd-order Butterworth", bufferSize,
            [&] { oldSecondOrder.resetState(); }, sweep(oldSecondOrder));
        run("DirectFormFilter::filter, 6th-order expanded", bufferSize,
            [&] { newSixthOrder.resetState(); }, sweep(newSixthOrder));
        run("  pre-1.0 Filter::filter, 6th-order expanded", bufferSize,
            [&] { oldSixthOrder.resetState(); }, sweep(oldSixthOrder));
        run("DirectFormFilter::filter, 20-tap FIR", bufferSize,
            [&] { newMovingAverage.resetState(); }, sweep(newMovingAverage));
        run("  pre-1.0 Filter::filter, 20-tap FIR", bufferSize,
            [&] { oldMovingAverage.resetState(); }, sweep(oldMovingAverage));
    }

    void benchmarkBank(const Signals& signals) {
        printSectionHeading("Multi-channel, per channel-sample (order 4, 16384 channel-samples)");
        printTableHeading();

        const rtb::filter::SosParameters<double> design{ rtb::filter::butter<double>(4, cutoffHz,
                                                                                     sampleRateHz) };
        for (const std::size_t channels : { std::size_t{ 1 }, std::size_t{ 16 }, std::size_t{ 64 },
                                            std::size_t{ 256 } }) {
            // The frame count falls as the channel count rises, so every row filters the same
            // 16384 samples out of the same buffer and the rows are directly comparable.
            const std::size_t frames{ bufferSize / channels };
            const std::string countedChannels{ std::to_string(channels)
                                               + (channels == 1 ? " channel" : " channels") };
            std::vector<double> frameOutput(channels, 0.0);

            rtb::filter::SosFilterBank<double> bank{ design, channels };
            // The frame is summed rather than only its last element read, because the row below
            // sums every channel it filters and the two have to do the same arithmetic. Reading
            // only back() left the bank 0.3 to 0.8 ns per channel-sample short.
            run("SosFilterBank::processFrame, " + countedChannels, frames * channels,
                [&] { bank.resetState(); },
                [&] {
                    double accumulator{ 0.0 };
                    for (std::size_t frame = 0; frame < frames; ++frame) {
                        bank.processFrame(
                            std::span<const double>(signals.whiteNoise.data() + frame * channels,
                                                    channels),
                            std::span<double>(frameOutput));
                        for (const double value : frameOutput)
                            accumulator += value;
                    }
                    return accumulator;
                });

            std::vector<rtb::filter::SosFilter<double>> filters(channels,
                                                               rtb::filter::SosFilter<double>{ design });
            run("  std::vector<SosFilter>, " + countedChannels, frames * channels,
                [&] {
                    for (rtb::filter::SosFilter<double>& one : filters)
                        one.resetState();
                },
                [&] {
                    double accumulator{ 0.0 };
                    for (std::size_t frame = 0; frame < frames; ++frame) {
                        for (std::size_t channel = 0; channel < channels; ++channel)
                            accumulator += filters[channel].filter(
                                signals.whiteNoise[frame * channels + channel]);
                    }
                    return accumulator;
                });
        }
    }

    void benchmarkStateSpace(const Signals& signals) {
        printSectionHeading("StateSpaceFilter, per sample: new against pre-1.0");
        printTableHeading();

        // The clock runs on across calls rather than restarting: a restart would hand the filter
        // one backwards timestamp per call and time the out-of-order policy.
        double newConstantTime{ 0.0 };
        double newJitteredTime{ 0.0 };
        double noPrewarpTime{ 0.0 };
        double oldConstantTime{ 0.0 };
        double oldJitteredTime{ 0.0 };

        rtb::filter::StateSpaceFilter<double> newFilter{
            rtb::filter::StateSpaceFilter<double>::Parameters{ cutoffHz }
        };
        rtb::filter::legacy::StateSpaceFilter<double> oldFilter;

        // Pre-warping off, so that the cost of a step that keeps changing splits between the
        // std::tan and the coefficient recompute a cache miss forces. Both halves are rows of this
        // table, because subtracting two rows of one run is the only subtraction worth doing here.
        rtb::filter::StateSpaceFilter<double>::Parameters noPrewarp;
        noPrewarp.cutoffHz = cutoffHz;
        noPrewarp.prewarp = false;
        rtb::filter::StateSpaceFilter<double> noPrewarpFilter{ noPrewarp };

        run("StateSpaceFilter::filter, constant dt", bufferSize, [&] { newFilter.resetState(); },
            [&] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i) {
                    newConstantTime += timeStepSeconds;
                    accumulator += newFilter.filter(signals.whiteNoise[i], newConstantTime);
                }
                return accumulator;
            });
        run("  pre-1.0 StateSpaceFilter::filter, constant dt", bufferSize,
            [&] { oldFilter.resetState(); },
            [&] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i) {
                    oldConstantTime += timeStepSeconds;
                    accumulator += oldFilter.filter(signals.whiteNoise[i], oldConstantTime, cutoffHz);
                }
                return accumulator;
            });
        run("StateSpaceFilter::filter, 1 % jittered dt", bufferSize, [&] { newFilter.resetState(); },
            [&] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i) {
                    newJitteredTime += timeStepSeconds * (1.0 + 0.01 * signals.timeStepJitter[i]);
                    accumulator += newFilter.filter(signals.whiteNoise[i], newJitteredTime);
                }
                return accumulator;
            });
        run("  pre-1.0 StateSpaceFilter::filter, 1 % jittered dt", bufferSize,
            [&] { oldFilter.resetState(); },
            [&] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i) {
                    oldJitteredTime += timeStepSeconds * (1.0 + 0.01 * signals.timeStepJitter[i]);
                    accumulator += oldFilter.filter(signals.whiteNoise[i], oldJitteredTime, cutoffHz);
                }
                return accumulator;
            });
        run("StateSpaceFilter::filter, 1 % jittered dt, prewarp off", bufferSize,
            [&] { noPrewarpFilter.resetState(); },
            [&] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i) {
                    noPrewarpTime += timeStepSeconds * (1.0 + 0.01 * signals.timeStepJitter[i]);
                    accumulator += noPrewarpFilter.filter(signals.whiteNoise[i], noPrewarpTime);
                }
                return accumulator;
            });
        // Same filter, same coefficients, same cache hit as the constant-dt row, so the gap between
        // the two is what one subtraction costs -- which is what the advice to prefer this entry
        // point on a regular clock is worth.
        run("StateSpaceFilter::filterTimeStep, constant dt", bufferSize,
            [&] { newFilter.resetState(); },
            [&] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i)
                    accumulator += newFilter.filterTimeStep(signals.whiteNoise[i], timeStepSeconds);
                return accumulator;
            });
    }

    void benchmarkInterferenceRejection(const Signals& signals) {
        printSectionHeading("Comb and adaptive filters, per sample (no pre-1.0 counterpart)");
        printTableHeading();

        rtb::filter::CombFilter<double> comb;   // 50 Hz notching feedback comb at 2 kHz, D = 40
        run("CombFilter::filter, 50 Hz notch at 2 kHz", bufferSize, [&] { comb.resetState(); },
            [&] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i)
                    accumulator += comb.filter(signals.whiteNoise[i]);
                return accumulator;
            });

        rtb::filter::LmsFilter<double> lms;   // 32 taps, NLMS
        run("LmsFilter::filter, 32 taps, NLMS", bufferSize, [&] { lms.resetState(); },
            [&] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i)
                    accumulator += lms.filter(signals.sine[i], signals.whiteNoise[i]);
                return accumulator;
            });

        rtb::filter::AdaptiveLineCanceller<double> canceller;   // 50 Hz, 3 harmonics, 2 kHz
        run("AdaptiveLineCanceller::filter, 3 harmonics", bufferSize,
            [&] { canceller.resetState(); },
            [&] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i)
                    accumulator += canceller.filter(signals.whiteNoise[i]);
                return accumulator;
            });
    }

    void benchmarkResponse(const Signals& signals) {
        printSectionHeading("Frequency response of a degree-6 transfer function, per evaluation");
        printTableHeading();

        const rtb::filter::TransferFunction<double> sixthOrder{
            rtb::filter::detail::legacyExpandedCascade<double>(6, cutoffHz, sampleRateHz)
        };
        const rtb::filter::legacy::TransferFunction<double> oldSixthOrder{
            rtb::filter::legacy::butter<double>(6, cutoffHz, sampleRateHz)
        };

        run("TransferFunction::getResponseAt", bufferSize, [] {},
            [&] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i)
                    accumulator += sixthOrder.getResponseAt(signals.responseAngles[i]).real();
                return accumulator;
            });
        // getGainAt is the one an old caller reaches for, and the pre-1.0 version has no public
        // getResponseAt to compare against.
        run("TransferFunction::getGainAt", bufferSize, [] {},
            [&] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i)
                    accumulator += sixthOrder.getGainAt(signals.responseAngles[i]);
                return accumulator;
            });
        run("  pre-1.0 TransferFunction::getGainAt", bufferSize, [] {},
            [&] {
                double accumulator{ 0.0 };
                for (std::size_t i = 0; i < bufferSize; ++i)
                    accumulator += oldSixthOrder.getGainAt(signals.responseAngles[i]);
                return accumulator;
            });
    }

    void printSizes() {
        printSectionHeading("sizeof, this compiler and these flags");
        printSizeHeading();

        printSizeRow("BiquadCoefficients<double>", sizeof(rtb::filter::BiquadCoefficients<double>));
        printSizeRow("Biquad<double>", sizeof(rtb::filter::Biquad<double>));
        printSizeRow("Biquad<float>", sizeof(rtb::filter::Biquad<float>));
        printSizeRow("SosParameters<double>", sizeof(rtb::filter::SosParameters<double>));
        printSizeRow("SosFilter<double>", sizeof(rtb::filter::SosFilter<double>));
        printSizeRow("SosFilterBank<double>", sizeof(rtb::filter::SosFilterBank<double>));
        printSizeRow("DirectFormFilter<double>", sizeof(rtb::filter::DirectFormFilter<double>));
        printSizeRow("StateSpaceFilter<double>", sizeof(rtb::filter::StateSpaceFilter<double>));
        printSizeRow("CombFilter<double>", sizeof(rtb::filter::CombFilter<double>));
        printSizeRow("LmsFilter<double>", sizeof(rtb::filter::LmsFilter<double>));
        printSizeRow("AdaptiveLineCanceller<double>",
                     sizeof(rtb::filter::AdaptiveLineCanceller<double>));
        printSizeRow("Polynomial<double>", sizeof(rtb::filter::Polynomial<double>));
        printSizeRow("TransferFunction<double>", sizeof(rtb::filter::TransferFunction<double>));
        printSizeRow("pre-1.0 Filter<double>", sizeof(rtb::filter::legacy::Filter<double>));
        printSizeRow("pre-1.0 StateSpaceFilter<double>",
                     sizeof(rtb::filter::legacy::StateSpaceFilter<double>));
        printSizeRow("pre-1.0 Polynomial<double>", sizeof(rtb::filter::legacy::Polynomial<double>));
        printSizeRow("pre-1.0 TransferFunction<double>",
                     sizeof(rtb::filter::legacy::TransferFunction<double>));
    }

    void printProvenance() {
        std::cout << "rtb::Filter benchmark\n";
        // __clang__ first, because clang-cl defines _MSC_VER as well and a table headed "MSVC"
        // that clang-cl produced is a table for a compiler nobody built.
#if defined(__clang__)
        std::cout << "compiler                 clang " << __clang_version__ << "\n";
#elif defined(_MSC_VER)
        std::cout << "compiler                 MSVC _MSC_FULL_VER=" << _MSC_FULL_VER << "\n";
#elif defined(__GNUC__)
        std::cout << "compiler                 gcc " << __VERSION__ << "\n";
#else
        std::cout << "compiler                 unknown\n";
#endif
#if defined(NDEBUG)
        std::cout << "NDEBUG                   defined\n";
#else
        // Without NDEBUG the asserts in the sample loops are live and every number below is a
        // number for a build nobody ships.
        std::cout << "NDEBUG                   NOT defined -- asserts are live, timings are not "
                     "release timings\n";
#endif
        std::cout << "buffer                   " << bufferSize << " samples, "
                  << bufferSize * sizeof(double) / 1024 << " kB\n";
        std::cout << "repetitions              " << rtb::benchmark::repetitions
                  << ", minimum reported, each at least "
                  << rtb::benchmark::minimumRepetitionTime.count() / 1000000 << " ms\n";
    }
}// namespace

int main() {
    printProvenance();

    const Signals signals{ makeSignals() };

    benchmarkHarnessControl(signals);
    benchmarkSampleLoop(signals);
    benchmarkGeneralForm(signals);
    benchmarkBank(signals);
    benchmarkStateSpace(signals);
    benchmarkInterferenceRejection(signals);
    benchmarkResponse(signals);
    printSizes();

    std::cout << std::endl;
    return 0;
}
