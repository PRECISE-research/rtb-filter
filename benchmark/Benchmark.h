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

#ifndef Benchmark_h
#define Benchmark_h

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstddef>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>

namespace rtb {
    namespace benchmark {

        // A timing harness with no dependency, because this library has none and a benchmark that
        // needs one is a benchmark nobody runs. It is not a CTest test either: a timing number
        // depends on what else the machine is doing, so gating a build on one buys a red CI on a
        // busy runner. The load-independent gates -- zero allocations, sizeof, noexcept -- live in
        // test/testRealTimeSafety.cpp, and this file is for reading.
        //
        // The three things that make a microbenchmark of a filter lie, and what is done about each:
        //
        //  1. The compiler deletes the work. Every filter here is a header-only template whose
        //     result the loop throws away, which is exactly what dead-code elimination is for. Each
        //     call's result is handed to consume() below, and the harness MEASURES that this is
        //     enough rather than asserting it: the first two rows the binary prints time the same
        //     pure body with its result consumed and with its result unused. See the numbers beside
        //     consume().
        //  2. The clock is coarse and the work is small. A single Biquad::filter is a couple of
        //     nanoseconds, which is below the resolution of steady_clock on Windows. So a "call"
        //     here is a whole pass over a buffer of thousands of samples, and a repetition repeats
        //     that call until at least 200 ms have gone by. The clock is read once per call, so a
        //     50 us call pays about 0.03 % for it.
        //  3. The machine is shared. Eleven repetitions, and the SMALLEST is reported. Each
        //     repetition is itself a mean over the roughly 1400 passes that fill its 200 ms window,
        //     so what comes out is the mean of the least disturbed window, not a floor on the cost:
        //     on a machine that is busy for the whole session every window carries some
        //     interference and so does this figure. It is the most stable statistic this structure
        //     offers, and the only honest way to read it is the one doc/benchmarks.md uses --
        //     record the spread between two runs of the same row and believe nothing smaller.
        //
        // What it still does not tell you: a benchmark loop keeps its coefficients and its state in
        // L1 and its branch predictor perfectly trained, which a real application interleaving a
        // hundred channels with everything else does not. Read these numbers as an upper bound on
        // throughput, not as the cost inside a full pipeline.

        // Written by every timed call, read by nobody here -- but it has external linkage, so a
        // translation unit that is not in this program could read it, and neither the store inside
        // consume() nor anything the stored value depends on can be dropped.
        extern std::atomic<double> sink;

        // Where every timed result goes. Defined in Benchmark.cpp ON PURPOSE: the translation unit
        // that compiles a case sees only this declaration, so it cannot prove the call does
        // nothing and has to materialise the argument, and the translation unit that does see the
        // body cannot drop a relaxed store to an object with external linkage. That holds without
        // asking anything of the compiler -- a volatile local sink relies on the optimiser treating
        // a volatile store as it should, and an empty-asm barrier does not exist on MSVC x64.
        //
        // Measured on the machine doc/benchmarks.md describes, pinned, best of two runs, ns per
        // sample for a pure sum of squares over the 16384-sample buffer: 0.634 with the result
        // consumed against 0.001 with it unused under MSVC 19.44, 0.881 against 0.002 under
        // clang-cl 19.1.5, and 0.670 against 0.001 under GCC 11.4. Four to seven hundred times,
        // which is the pass being deleted outright rather than being run faster. So the sink is
        // load-bearing on every compiler this library is built with, and the two control rows say
        // so again every time the benchmark is run.
        void consume(double value) noexcept;

        // Whether the timed body's result reaches consume(). Every real case is Consumed; Unused
        // exists for the two control rows the benchmark prints first, and must not be used for
        // anything reported as a cost, because what it measures is the compiler.
        enum class ResultUse { Consumed, Unused };

        inline constexpr std::size_t repetitions{ 11 };
        inline constexpr std::chrono::nanoseconds minimumRepetitionTime{ 200'000'000 };
        inline constexpr std::chrono::nanoseconds warmUpTime{ 50'000'000 };

        struct Result {
            std::string name;
            double nanosecondsPerOperation{ 0.0 };
        };

        inline void printSectionHeading(const std::string& heading) {
            std::cout << "\n" << heading << "\n" << std::string(heading.size(), '-') << "\n";
        }

        inline void printTableHeading() {
            std::cout << std::left << std::setw(54) << "case" << std::right << std::setw(12) << "ns/op"
                      << "\n";
        }

        inline void printRow(const Result& result) {
            std::cout << std::left << std::setw(54) << result.name << std::right << std::setw(12)
                      << std::fixed << std::setprecision(3) << result.nanosecondsPerOperation << "\n";
        }

        // setup() is run once before each repetition and is NOT timed: it is where a filter's state
        // is put back where the repetition expects to find it. body() does one call's worth of work
        // and returns a value that depends on all of it; operationsPerCall says how many operations
        // that was, and is what the reported nanoseconds are divided by. An "operation" is whatever
        // the case name says it is -- usually one sample, sometimes one frame of channels or one
        // response evaluation.
        //
        // The row is printed as soon as it is measured rather than at the end, so that a run that is
        // interrupted still leaves the cases it finished.
        template <ResultUse resultUse = ResultUse::Consumed, class Setup, class Body>
        Result run(const std::string& name, std::size_t operationsPerCall, Setup setup, Body body) {
            using Clock = std::chrono::steady_clock;

            // One spelling of the timed call, so that the control row differs from a real row in
            // exactly one thing: whether anything needs the value.
            const auto call = [&body] {
                if constexpr (resultUse == ResultUse::Consumed)
                    consume(body());
                else
                    static_cast<void>(body());
            };

            // Warm-up. It pays for the first-touch page faults on the buffers, gets the code into
            // the instruction cache, and gives a laptop's clock the chance to come off its idle
            // frequency before the first repetition is the one that counts.
            setup();
            const auto warmUpStart = Clock::now();
            while (Clock::now() - warmUpStart < warmUpTime)
                call();

            double best = std::numeric_limits<double>::infinity();
            for (std::size_t repetition = 0; repetition < repetitions; ++repetition) {
                setup();
                std::size_t calls{ 0 };
                Clock::duration elapsed{};
                const auto start = Clock::now();
                do {
                    call();
                    ++calls;
                    elapsed = Clock::now() - start;
                } while (elapsed < minimumRepetitionTime);

                const double nanoseconds = std::chrono::duration<double, std::nano>(elapsed).count();
                const double operations = static_cast<double>(calls)
                                          * static_cast<double>(operationsPerCall);
                best = std::min(best, nanoseconds / operations);
            }

            const Result result{ name, best };
            printRow(result);
            return result;
        }

        // sizeof is part of the baseline and not an afterthought: it is what says whether a filter
        // fits beside the data it filters, and it is the number that moves when somebody adds a
        // state word or a vtable. Printed here so that the table and the sizes come out of the same
        // binary, compiled the same way -- on Windows a size can differ between compilers and
        // between /MD and /MT, so a size quoted from a different build is a size for a different
        // program.
        inline void printSizeRow(const std::string& name, std::size_t bytes) {
            std::cout << std::left << std::setw(54) << name << std::right << std::setw(12) << bytes
                      << "\n";
        }

        inline void printSizeHeading() {
            std::cout << std::left << std::setw(54) << "type" << std::right << std::setw(12) << "bytes"
                      << "\n";
        }
    }// namespace benchmark
}// namespace rtb

#endif
