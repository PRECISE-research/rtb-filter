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

        // A timing harness with no dependency. It is not a CTest test: a timing number depends on
        // what else the machine is doing. The load-independent gates are in
        // test/testRealTimeSafety.cpp.
        //
        // A "call" here is a whole pass over a buffer of thousands of samples, because a single
        // Biquad::filter is below the resolution of steady_clock on Windows; a repetition repeats
        // that call for at least 200 ms; and of the eleven repetitions the SMALLEST is reported.
        // That is the mean of the least disturbed window and not a floor on the cost, so read it as
        // doc/benchmarks.md does: record the spread between two runs of a row and believe nothing
        // smaller. A benchmark loop also keeps its state in L1 and its branch predictor trained, so
        // these are upper bounds on throughput.

        // Read by nobody here, but it has external linkage, so neither the store inside consume()
        // nor anything the stored value depends on can be dropped.
        extern std::atomic<double> sink;

        // Where every timed result goes. Defined in Benchmark.cpp ON PURPOSE: the translation unit
        // compiling a case sees only this declaration, so it has to materialise the argument, and
        // the one that sees the body cannot drop a relaxed store to an object with external
        // linkage. A volatile local sink relies on the optimiser treating a volatile store as it
        // should, and an empty-asm barrier does not exist on MSVC x64.
        //
        // Measured, ns per sample for a pure sum of squares over the 16384-sample buffer: 0.634
        // consumed against 0.001 unused under MSVC 19.44, 0.881 against 0.002 under clang-cl
        // 19.1.5, 0.670 against 0.001 under GCC 11.4 -- the pass deleted outright rather than run
        // faster.
        void consume(double value) noexcept;

        // Unused exists for the two control rows only, and must not be used for anything reported
        // as a cost, because what it measures is the compiler.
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

        // setup() is NOT timed: it is where a filter's state is put back where the repetition
        // expects to find it. body() does one call's worth of work and returns a value that depends
        // on all of it; operationsPerCall is what the reported nanoseconds are divided by, and an
        // "operation" is whatever the case name says it is. The row is printed as soon as it is
        // measured, so that an interrupted run still leaves the cases it finished.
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

            // Warm-up: the first-touch page faults, the instruction cache, and a laptop's clock
            // coming off its idle frequency, all paid for before the first repetition counts.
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

        // Printed from this binary so that the table and the sizes are compiled the same way: a
        // size can differ between compilers and between /MD and /MT.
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
