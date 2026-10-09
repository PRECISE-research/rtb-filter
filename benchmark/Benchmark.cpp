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

#include <atomic>

#include "Benchmark.h"

// The whole file exists to be a translation unit the benchmark cannot see into. Two lines of code
// in their own object file is the price of a barrier that needs nothing from the optimiser and is
// spelled the same way on MSVC, clang-cl and GCC. It works because this project does not turn on
// interprocedural optimisation; if it ever does, the control rows the benchmark prints first are
// what will say so, by coming out equal.
namespace rtb {
    namespace benchmark {

        std::atomic<double> sink{ 0.0 };

        // Relaxed: the store has to happen, but nothing here needs it ordered against anything,
        // and a sequentially consistent store would put a locked instruction in the timed loop --
        // once per buffer pass, so not much, but it would be paid for nothing.
        void consume(double value) noexcept { sink.store(value, std::memory_order_relaxed); }
    }// namespace benchmark
}// namespace rtb
