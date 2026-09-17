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

// The real-time contract, measured rather than asserted in prose: the sample loop allocates
// nothing. A filter that takes a heap lock inside filter() cannot be called from an audio or
// control thread, and the failure is a missed deadline under load rather than a wrong number, so
// no functional test will ever find it.
//
// This whole executable replaces the global operator new and operator delete and counts the calls.
// That is a program-wide decision, which is why it is its own executable and not a case in another
// suite: a counting allocator linked into the rest of the suite would change what every other test
// measures.
//
// The counter is read, and only then asserted on -- check() builds a std::string and prints, both
// of which allocate, so an assertion inside the counted region would count itself.
//
// The metric is load-independent: it is the same number on a busy machine and on an idle one, and
// the same on both compilers. That is what makes it a gate rather than a benchmark.

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <new>
#include <string>
#include <vector>

#ifdef _MSC_VER
#include <malloc.h>
#endif

#include "rtb/Filter/Designer.h"
#include "rtb/Filter/DirectFormFilter.h"
#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/StateSpaceFilter.h"
#include "rtb/Filter/TransferFunction.h"
#include "support/Check.h"

namespace {

    // Plain integers with static storage duration and constant initialisation, so they are already
    // live before any dynamic initialisation in this program runs. Anything with a constructor
    // would risk being used by an allocation that happens before it is built.
    std::size_t allocationCount = 0;
    std::size_t deallocationCount = 0;

    // malloc and free only. Nothing here may allocate through operator new, or reach iostream, or
    // take a lock that iostream also takes: this runs underneath everything, including the very
    // first allocation the C++ runtime makes.
    void* countedAllocate(std::size_t size) {
        ++allocationCount;
        // A zero-sized request still has to come back with a distinct, freeable pointer.
        return std::malloc(size != 0 ? size : 1);
    }

    void* countedAllocateAligned(std::size_t size, std::size_t alignment) {
        ++allocationCount;
        const std::size_t bytes = (size != 0) ? size : 1;
#ifdef _MSC_VER
        return _aligned_malloc(bytes, alignment);
#else
        // posix_memalign rather than std::aligned_alloc, which glibc still requires the size to be
        // a whole multiple of the alignment for, and rather than plain malloc, whose guarantee is
        // only alignof(max_align_t).
        void* memory = nullptr;
        const std::size_t atLeastAPointer = (alignment < sizeof(void*)) ? sizeof(void*) : alignment;
        if (posix_memalign(&memory, atLeastAPointer, bytes) != 0)
            return nullptr;
        return memory;
#endif
    }

    void countedFree(void* memory) {
        if (memory != nullptr)
            ++deallocationCount;
        std::free(memory);
    }

    // Aligned allocations have to go back through the matching free on Windows: _aligned_malloc
    // stores its bookkeeping in front of the pointer it hands out, and std::free on that pointer is
    // undefined. Getting this wrong shows up as a heap corruption at exit, not at the mistake.
    void countedFreeAligned(void* memory) {
        if (memory != nullptr)
            ++deallocationCount;
#ifdef _MSC_VER
        _aligned_free(memory);
#else
        std::free(memory);
#endif
    }

}// namespace

void* operator new(std::size_t size) {
    void* memory = countedAllocate(size);
    if (memory == nullptr)
        throw std::bad_alloc();
    return memory;
}

void* operator new[](std::size_t size) {
    void* memory = countedAllocate(size);
    if (memory == nullptr)
        throw std::bad_alloc();
    return memory;
}

void* operator new(std::size_t size, const std::nothrow_t&) noexcept {
    return countedAllocate(size);
}

void* operator new[](std::size_t size, const std::nothrow_t&) noexcept {
    return countedAllocate(size);
}

void* operator new(std::size_t size, std::align_val_t alignment) {
    void* memory = countedAllocateAligned(size, static_cast<std::size_t>(alignment));
    if (memory == nullptr)
        throw std::bad_alloc();
    return memory;
}

void* operator new[](std::size_t size, std::align_val_t alignment) {
    void* memory = countedAllocateAligned(size, static_cast<std::size_t>(alignment));
    if (memory == nullptr)
        throw std::bad_alloc();
    return memory;
}

void* operator new(std::size_t size, std::align_val_t alignment, const std::nothrow_t&) noexcept {
    return countedAllocateAligned(size, static_cast<std::size_t>(alignment));
}

void* operator new[](std::size_t size, std::align_val_t alignment, const std::nothrow_t&) noexcept {
    return countedAllocateAligned(size, static_cast<std::size_t>(alignment));
}

void operator delete(void* memory) noexcept { countedFree(memory); }
void operator delete[](void* memory) noexcept { countedFree(memory); }
void operator delete(void* memory, std::size_t) noexcept { countedFree(memory); }
void operator delete[](void* memory, std::size_t) noexcept { countedFree(memory); }
void operator delete(void* memory, const std::nothrow_t&) noexcept { countedFree(memory); }
void operator delete[](void* memory, const std::nothrow_t&) noexcept { countedFree(memory); }
void operator delete(void* memory, std::align_val_t) noexcept { countedFreeAligned(memory); }
void operator delete[](void* memory, std::align_val_t) noexcept { countedFreeAligned(memory); }
void operator delete(void* memory, std::size_t, std::align_val_t) noexcept { countedFreeAligned(memory); }
void operator delete[](void* memory, std::size_t, std::align_val_t) noexcept { countedFreeAligned(memory); }
void operator delete(void* memory, std::align_val_t, const std::nothrow_t&) noexcept { countedFreeAligned(memory); }
void operator delete[](void* memory, std::align_val_t, const std::nothrow_t&) noexcept { countedFreeAligned(memory); }

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    constexpr std::size_t callCount = 100000;
    constexpr std::size_t inputPeriod = 1000;

    // A 20-tap moving average, which is the FIR case: no feedback at all, so its denominator is a
    // single coefficient and its state buffer is the longer of the two.
    [[nodiscard]] TransferFunction<double> movingAverage(std::size_t taps) {
        std::vector<double> numerator(taps, 1.0 / static_cast<double>(taps));
        return TransferFunction<double>(Polynomial<double>(numerator), Polynomial<double>({ 1.0 }));
    }

    // A bounded, non-constant input, precomputed so that the counted loop calls nothing but
    // filter(). One period of a slow sine, read round and round.
    [[nodiscard]] std::vector<double> makeInput() {
        std::vector<double> samples(inputPeriod);
        for (std::size_t i = 0; i < inputPeriod; ++i)
            samples[i] = std::sin(2.0 * 3.14159265358979323846 * static_cast<double>(i)
                                  / static_cast<double>(inputPeriod));
        return samples;
    }

    // Prints one line. Everything iostream allocates lazily -- its buffer, its locale -- is
    // allocated the first time it is written to, so the counted region must never be the first
    // thing in the program to print.
    void warmUp(const std::string& what) {
        std::cout << "\twarm-up done for " << what << ", allocations so far " << allocationCount
                  << ", deallocations " << deallocationCount << std::endl;
    }

    int runFilterDoesNotAllocate() {
        bool failed{ false };

        DirectFormFilter<double> secondOrder(butter<double>(2, 6.0, 1000.0));
        DirectFormFilter<double> sixthOrder(butter<double>(6, 6.0, 1000.0));
        DirectFormFilter<double> fir(movingAverage(20));
        const std::vector<double> input(makeInput());

        // A few calls before the counter is read, so that anything allocated on the first call
        // rather than in the constructor is allocated outside the measurement and the measurement
        // is still honest about it: it would show up here, not be hidden by it.
        for (std::size_t i = 0; i < 16; ++i) {
            secondOrder.filter(input[i]);
            sixthOrder.filter(input[i]);
            fir.filter(input[i]);
        }
        warmUp("three DirectFormFilter<double> designs");

        const std::size_t allocationsBefore = allocationCount;
        const std::size_t deallocationsBefore = deallocationCount;
        double sum{ 0.0 };
        for (std::size_t i = 0; i < callCount; ++i) {
            const double x = input[i % inputPeriod];
            sum += secondOrder.filter(x);
            sum += sixthOrder.filter(x);
            sum += fir.filter(x);
        }
        const std::size_t allocations = allocationCount - allocationsBefore;
        const std::size_t deallocations = deallocationCount - deallocationsBefore;

        // sum is printed so that the calls cannot be optimised away as dead: without a use of the
        // result, a compiler that can see through filter() is free to delete the loop, and the
        // test would then measure nothing and pass.
        std::cout << "\t" << 3 * callCount << " DirectFormFilter<double>::filter calls, checksum "
                  << atFullPrecision(sum) << std::endl;
        failed |= check(allocations == 0,
                        "DirectFormFilter<double>::filter allocates nothing across " + std::to_string(3 * callCount)
                            + " calls, measured " + std::to_string(allocations));
        failed |= check(deallocations == 0,
                        "and frees nothing either, measured " + std::to_string(deallocations));
        return failed ? 1 : 0;
    }

    int runStateSpaceFilterDoesNotAllocate() {
        bool failed{ false };

        StateSpaceFilter<double> filter;
        StateSpaceFilter<double> byTimeStep;
        const std::vector<double> input(makeInput());
        const double sampleRateHz = 1000.0;
        const double cutoffHz = 6.0;

        for (std::size_t i = 0; i < 16; ++i) {
            filter.filter(input[i], static_cast<double>(i) / sampleRateHz, cutoffHz);
            byTimeStep.filterTimeStep(input[i], 1.0 / sampleRateHz, cutoffHz);
        }
        warmUp("two StateSpaceFilter<double> instances");

        const std::size_t allocationsBefore = allocationCount;
        const std::size_t deallocationsBefore = deallocationCount;
        double sum{ 0.0 };
        for (std::size_t i = 0; i < callCount; ++i) {
            const double x = input[i % inputPeriod];
            sum += filter.filter(x, static_cast<double>(16 + i) / sampleRateHz, cutoffHz);
            sum += byTimeStep.filterTimeStep(x, 1.0 / sampleRateHz, cutoffHz);
            sum += filter.getFilteredFirstDerivative() + filter.getFilteredSecondDerivative();
        }
        const std::size_t allocations = allocationCount - allocationsBefore;
        const std::size_t deallocations = deallocationCount - deallocationsBefore;

        std::cout << "\t" << 2 * callCount << " StateSpaceFilter<double> calls, checksum "
                  << atFullPrecision(sum) << std::endl;
        failed |= check(allocations == 0,
                        "StateSpaceFilter<double>::filter and filterTimeStep allocate nothing across "
                            + std::to_string(2 * callCount) + " calls, measured "
                            + std::to_string(allocations));
        failed |= check(deallocations == 0,
                        "and free nothing either, measured " + std::to_string(deallocations));
        return failed ? 1 : 0;
    }

    int runSetupDoesAllocate() {
        bool failed{ false };
        // The built-in negative control. A counter that never increments -- an operator new that
        // was not actually replaced, a build where the library's own new won, a link order that put
        // the CRT's definition first -- makes the two cases above pass for the wrong reason and
        // keeps passing while somebody adds a std::vector to the sample loop. So this case asserts
        // the opposite: set-up DOES allocate, and it is a failure if it appears not to.
        TransferFunction<double> design(butter<double>(2, 6.0, 1000.0));
        warmUp("the counter itself");

        const std::size_t beforeConstruction = allocationCount;
        {
            DirectFormFilter<double> filter(design);
            // Used, so the object cannot be optimised out of existence along with its allocations.
            if (!std::isfinite(filter.filter(1.0)))
                failed |= check(false, "the freshly constructed filter produced a finite sample");
        }
        const std::size_t constructionAllocations = allocationCount - beforeConstruction;

        DirectFormFilter<double> reused;
        const std::size_t beforeSet = allocationCount;
        reused.setTransferFunction(design);
        const std::size_t setAllocations = allocationCount - beforeSet;

        const std::size_t beforeDesign = allocationCount;
        TransferFunction<double> another(butter<double>(6, 6.0, 1000.0));
        const std::size_t designAllocations = allocationCount - beforeDesign;

        std::cout << "\tmeasured: constructing a DirectFormFilter " << constructionAllocations
                  << " allocations, setTransferFunction " << setAllocations << ", butter(6) "
                  << designAllocations << ", denominator size " << another.getDenominatorSize()
                  << std::endl;
        failed |= check(constructionAllocations > 0,
                        "constructing a DirectFormFilter allocates, so the counter is alive");
        failed |= check(setAllocations > 0, "so does setTransferFunction");
        failed |= check(designAllocations > 0, "and so does designing a filter");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "filterDoesNotAllocate", &runFilterDoesNotAllocate },
        { "stateSpaceFilterDoesNotAllocate", &runStateSpaceFilterDoesNotAllocate },
        { "setupDoesAllocate", &runSetupDoesAllocate },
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
