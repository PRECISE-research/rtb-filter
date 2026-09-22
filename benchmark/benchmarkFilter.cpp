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

#include <cmath>
#include <cstddef>
#include <iostream>
#include <numbers>
#include <random>
#include <span>
#include <string>
#include <vector>

// The pre-1.0 implementation, vendored under benchmark/legacy/ and timed in the same binary, with
// the same compiler and the same flags, on the same buffers as the code that replaced it. Two
// binaries would compare two builds as much as two implementations.
//
// It is included FIRST and its include guards are undefined immediately afterwards, because the
// vendored headers are the pre-1.0 headers and carry the pre-1.0 guards -- rtb_Filter_Polynomial_h
// and four more -- which are still the guards of the current headers of the same name. Whichever
// set is included second would otherwise be skipped in silence. Renaming the guards in the
// vendored copies would mean editing them, and a baseline that has been edited is not a baseline.
//
// GCC -Wall is right about the four -Wreorder sites it finds in there -- the member initialiser
// lists of the pre-1.0 Filter, Polynomial and TransferFunction do not follow their declaration
// order -- and clang-cl /W4 is right about the four parameters the pre-1.0
// StateSpaceFilter::resetState(...) overload ignores, which is the defect doc/migration.md
// describes. There is nothing to do about either here, because the fix would be an edit to the
// baseline. Both are turned off for these three includes only, so that everything this file writes
// itself stays under the full warning set.
//
// The guard names __clang__ as well as __GNUC__ because clang-cl runs in MSVC-compatibility mode
// and defines neither __GNUC__ nor a GCC version, but does understand #pragma GCC diagnostic; and
// -Wunused-parameter is in clang-cl's /W4 while it is in neither MSVC's nor GCC's -Wall, so
// leaving it out cost seven warnings on that compiler alone. MSVC itself says nothing about any of
// this: its -Wreorder equivalent, C5038, is off by default, and C4100 does not fire on a template
// that is never instantiated with those arguments.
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

    // 16384 doubles is 128 kB, which sits in L2 on every machine this library is likely to run on
    // and in L1 on none of them. That is the point: a buffer small enough to be a cache benchmark
    // would report a filter's arithmetic as free, and one large enough to stream from memory would
    // report every filter as equally slow.
    constexpr std::size_t bufferSize{ 16384 };
    constexpr std::size_t blockSize{ 4096 };
    constexpr double sampleRateHz{ 1000.0 };
    constexpr double cutoffHz{ 6.0 };
    constexpr double timeStepSeconds{ 1.0 / sampleRateHz };

    // One set of buffers, generated once and handed to every case, so that two variants of the same
    // filter read exactly the same bytes and the difference between their times is arithmetic and
    // not memory traffic.
    struct Signals {
        // Uniform on [-1, 1]. The default input everywhere: it keeps every sample in the normal
        // range, so no case is measuring the cost of subnormals, and it has no structure a filter
        // can settle into and stop working for.
        std::vector<double> whiteNoise;
        // Zero, then one from sample 1024 on. The edge is inside the first 4096 samples so that the
        // block cases, which read that prefix, filter a transient and not a buffer of zeros.
        std::vector<double> step;
        // 10 Hz at 1 kHz, the signal the low-pass designs here are aimed at.
        std::vector<double> sine;
        // Relative timestep jitter on [-1, 1], scaled to 1 % where it is used, drawn in advance so
        // that no case has a random number generator inside its timed loop.
        std::vector<double> timeStepJitter;
        // Angles in radians per sample, for the frequency-response cases.
        std::vector<double> responseAngles;
    };

    [[nodiscard]] Signals makeSignals() {
        Signals signals;
        signals.whiteNoise.reserve(bufferSize);
        signals.step.reserve(bufferSize);
        signals.sine.reserve(bufferSize);
        signals.timeStepJitter.reserve(bufferSize);
        signals.responseAngles.reserve(bufferSize);

        // A fixed seed, so that two runs of this binary filter the same numbers and a difference
        // between them is the machine and not the data.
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

    // The 20-tap moving average used by both the new and the old general filter case. An FIR is
    // here because it is the shape a downstream user arrives with when they paste coefficients out
    // of MATLAB, and because it isolates the numerator loop from the feedback loop.
    [[nodiscard]] std::vector<double> movingAverageNumerator() {
        return std::vector<double>(20, 1.0 / 20.0);
    }

    [[nodiscard]] std::vector<double> unitDenominator() { return std::vector<double>{ 1.0 }; }

    // Every number below rests on the claim that the optimiser cannot delete a timed body, so the
    // claim is measured before anything else and printed first. Both rows time the SAME body, and
    // it is a body with nothing to keep -- no state, no stores, a sum the caller either wants or
    // does not. The only difference is whether the result reaches consume(). If the sink were
    // doing nothing the two rows would be equal; the second instead falls to the cost of an empty
    // do-while, because with nobody wanting the sum the whole pass over the buffer is dead code.
    //
    // A stateful filter would be a weaker control: its member writes have to happen whatever the
    // sink does, so it could not fall to zero and could not show the difference.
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
        // pass() takes a vector, so both rows read THIS one rather than process() reading the
        // shared buffer and pass() reading a copy of it: the pair is here to price one allocation,
        // not two sets of cache lines.
        const std::vector<double> blockInput(signals.step.begin(),
                                             signals.step.begin() + blockSize);
        run("SosFilter::process, caller's buffer", blockSize, [&] { blockFilter.resetState(); },
            [&] {
                blockFilter.process(std::span<const double>(blockInput),
                                    std::span<double>(blockOutput));
                return blockOutput.back();
            });

        // pass() is the same arithmetic plus one std::vector, allocated, grown and returned per
        // call. The gap between these two rows is what the block API is worth.
        run("SosFilter::pass, returns a vector", blockSize, [&] { blockFilter.resetState(); },
            [&] { return blockFilter.pass(blockInput).back(); });
    }

    void benchmarkGeneralForm(const Signals& signals) {
        printSectionHeading("General (b, a) filtering, per sample: new DF2T against pre-1.0");
        printTableHeading();

        // The SAME coefficients on both sides. detail::legacyExpandedCascade is the pre-1.0
        // cascade-of-identical-biquads design expanded into one polynomial, which is what
        // rtb::Filter::butter returned, so old and new run the same numbers and the same order and
        // the only difference left is the recursion.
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
            // sums every channel it filters, and two rows printed side by side have to do the same
            // arithmetic: one add per channel-sample on each side. Reading only back() left the
            // bank one add per channel-sample short. Timing both bodies in one binary put that at
            // 0.3 to 0.8 ns per channel-sample at 1, 64 and 256 channels in the two quiet runs of
            // three, and inside the noise in the loud one -- 5 to 15 % of rows that are otherwise
            // a tie, and all of it in the bank's favour.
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

        // The clock runs on across calls rather than restarting at zero for each one, because a
        // restart would hand the filter one backwards timestamp per call and time the out-of-order
        // policy instead of the recursion.
        double newConstantTime{ 0.0 };
        double newJitteredTime{ 0.0 };
        double noPrewarpTime{ 0.0 };
        double oldConstantTime{ 0.0 };
        double oldJitteredTime{ 0.0 };

        rtb::filter::StateSpaceFilter<double> newFilter{
            rtb::filter::StateSpaceFilter<double>::Parameters{ cutoffHz }
        };
        rtb::filter::legacy::StateSpaceFilter<double> oldFilter;

        // The same filter with pre-warping turned off, so that the cost of a step that keeps
        // changing can be split between the std::tan pre-warping needs and the coefficient
        // recompute a cache miss forces. Both halves are rows of this table rather than a
        // measurement made elsewhere: subtracting two rows of one run is the only subtraction
        // worth doing on a machine whose absolute scale moves between sessions.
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
        // The entry point that is handed the step instead of working it out from two timestamps.
        // Same filter, same coefficients, same cache hit as the constant-dt row: the gap between
        // the two is what one subtraction costs, and it is the row that says whether the advice to
        // prefer this entry point on a regular clock is worth anything.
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
        // getResponseAt to compare against: it evaluates each polynomial with std::pow per term.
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
        // __clang__ is tested first because clang-cl defines _MSC_VER as well, and a table headed
        // "MSVC 19.33" that was produced by clang-cl is a table for a compiler nobody built.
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
        // Worth saying out loud: without NDEBUG the asserts in the sample loops are live and every
        // number below is a number for a build nobody ships.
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
