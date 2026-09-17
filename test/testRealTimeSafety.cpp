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
#include <span>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef _MSC_VER
#include <malloc.h>
#endif

#include "rtb/Filter/Biquad.h"
#include "rtb/Filter/Designer.h"
#include "rtb/Filter/DirectFormFilter.h"
#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/SosFilter.h"
#include "rtb/Filter/StateSpaceFilter.h"
#include "rtb/Filter/TransferFunction.h"
#include "rtb/Filter/Types.h"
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

// Never inlined, under GCC. Inlined into the replaced operator delete and then into a caller,
// GCC 11.4 sees std::free applied to a pointer it believes came from operator new and reports
// -Wmismatched-new-delete. It did come from operator new, and free is the matching call: this file
// IS the replacement and the memory came from std::malloc in countedAllocate above. The diagnostic
// models the standard allocation functions rather than the ones linked in, so it cannot know that,
// and being emitted after inlining it does not honour a "#pragma GCC diagnostic ignored" around
// this function -- measured, the warning stays. Keeping the call out of line is what silences it.
// The cost is one call per allocation in a test that counts allocations rather than timing them.
#if defined(__GNUC__) && !defined(__clang__)
    __attribute__((noinline))
#endif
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

    // The rest of the real-time contract, checked at compile time rather than counted. A hot method
    // that stopped being noexcept would still allocate nothing and still pass the counting cases
    // below, and a Biquad that grew a third state word or a vtable would still filter correctly.
    // The last assertion is the other direction: set-up is NOT noexcept, so these are statements
    // about particular functions and not about a compiler that marks everything noexcept.
    static_assert(noexcept(std::declval<Biquad<double>&>().filter(1.0)));
    static_assert(noexcept(std::declval<Biquad<double>&>().process(std::span<const double>(),
                                                                  std::span<double>())));
    static_assert(noexcept(std::declval<Biquad<double>&>().resetState()));
    static_assert(noexcept(std::declval<Biquad<double>&>().resetState(1.0)));
    static_assert(noexcept(std::declval<const Biquad<double>&>().getResponseAt(0.0)));
    static_assert(noexcept(std::declval<SosFilter<double>&>().filter(1.0)));
    static_assert(noexcept(std::declval<SosFilter<double>&>().process(std::span<const double>(),
                                                                     std::span<double>())));
    static_assert(noexcept(std::declval<SosFilter<double>&>().process(std::span<double>())));
    static_assert(noexcept(std::declval<SosFilter<double>&>().resetState()));
    static_assert(noexcept(std::declval<SosFilter<double>&>().resetState(1.0)));
    static_assert(noexcept(std::declval<const SosFilter<double>&>().getResponseAt(0.0)));
    static_assert(noexcept(std::declval<const SosFilter<double>&>().isLastInputFinite()));
    static_assert(noexcept(std::declval<const SosFilter<double>&>().getDefaultPadLength()));
    // The other direction again: filtfilt allocates several times the length of the signal and
    // throws when the signal is too short, so it is NOT part of the real-time contract and must not
    // be noexcept. An offline entry point that acquired one would be a std::terminate waiting for a
    // recording shorter than its pad.
    static_assert(!noexcept(std::declval<const SosFilter<double>&>().filtfilt(
        std::declval<const std::vector<double>&>())));
    static_assert(!noexcept(std::declval<SosFilter<double>&>().setParameters(
        std::declval<const SosParameters<double>&>())));
    // DirectFormFilter has its own set, because it is a separate class with its own sample loop and
    // nothing in the cascade's assertions above says anything about it. The block forms are here
    // for the same reason as the counting case below: they are what a caller reaches for in a
    // callback, and a process() that stopped being noexcept would still pass every numeric case.
    static_assert(noexcept(std::declval<DirectFormFilter<double>&>().filter(1.0)));
    static_assert(noexcept(std::declval<DirectFormFilter<double>&>().process(std::span<const double>(),
                                                                            std::span<double>())));
    static_assert(noexcept(std::declval<DirectFormFilter<double>&>().process(std::span<double>())));
    static_assert(noexcept(std::declval<DirectFormFilter<double>&>().resetState()));
    static_assert(noexcept(std::declval<DirectFormFilter<double>&>().resetState(1.0)));
    static_assert(noexcept(std::declval<const DirectFormFilter<double>&>().getOrder()));
    static_assert(noexcept(std::declval<const DirectFormFilter<double>&>().getState()));
    static_assert(noexcept(std::declval<const DirectFormFilter<double>&>().getNumeratorCoefficients()));
    static_assert(noexcept(std::declval<const DirectFormFilter<double>&>().getDenominatorCoefficients()));
    static_assert(noexcept(std::declval<const DirectFormFilter<double>&>().getTransferFunction()));
    static_assert(noexcept(std::declval<const DirectFormFilter<double>&>().isLastInputFinite()));
    static_assert(!noexcept(std::declval<DirectFormFilter<double>&>().setTransferFunction(
        std::declval<const TransferFunction<double>&>())));
    static_assert(noexcept(std::declval<StateSpaceFilter<double>&>().resetState()));
    static_assert(noexcept(std::declval<StateSpaceFilter<double>&>().resetState(1.0, 1.0, 1.0, 1.0)));
    static_assert(noexcept(std::declval<const StateSpaceFilter<double>&>().getFilteredSecondDerivative()));
    static_assert(!noexcept(std::declval<StateSpaceFilter<double>&>().setParameters(
        std::declval<const StateSpaceFilter<double>::Parameters&>())));
    static_assert(std::is_trivially_copyable_v<StateSpaceFilter<double>>
                  && std::is_trivially_copyable_v<StateSpaceFilter<float>>);
    static_assert(std::is_trivially_copyable_v<Biquad<double>> && std::is_trivially_copyable_v<Biquad<float>>);
    static_assert(sizeof(Biquad<double>) == 56 && sizeof(Biquad<float>) == 28);

    // A second-order Butterworth low-pass at 6 Hz and 1000 Hz, repeated. Built here from the
    // bilinear transform rather than taken from a designer, because what this file measures is
    // allocation and not coefficients.
    [[nodiscard]] SosParameters<double> lowPassDesign(std::size_t sectionCount) {
        const double angle = std::tan(3.14159265358979323846 * 6.0 / 1000.0);
        const double norm = 1.0 / (1.0 + std::sqrt(2.0) * angle + angle * angle);
        BiquadCoefficients<double> section;
        section.b0 = angle * angle * norm;
        section.b1 = 2.0 * angle * angle * norm;
        section.b2 = section.b0;
        section.a1 = 2.0 * (angle * angle - 1.0) * norm;
        section.a2 = (1.0 - std::sqrt(2.0) * angle + angle * angle) * norm;

        SosParameters<double> design;
        design.sampleRateHz = 1000.0;
        design.sections.assign(sectionCount, section);
        return design;
    }

    int runSosFilterDoesNotAllocate() {
        bool failed{ false };

        Biquad<double> biquad(lowPassDesign(1).sections.front());
        SosFilter<double> cascade(lowPassDesign(4));
        SosFilter<double> blockwise(lowPassDesign(4));
        const std::vector<double> input(makeInput());

        // The caller owns the output buffer, which is the whole point of the block API: it is the
        // form that can be used from a thread that must not touch the heap. Allocated here, before
        // the counter is read.
        constexpr std::size_t blockSize = 64;
        std::vector<double> block(blockSize);
        std::vector<double> output(blockSize);

        for (std::size_t i = 0; i < 16; ++i) {
            biquad.filter(input[i]);
            cascade.filter(input[i]);
        }
        blockwise.process(std::span<const double>(block), std::span<double>(output));
        blockwise.process(std::span<double>(block));
        cascade.resetState();
        cascade.resetState(1.0);
        static_cast<void>(cascade.getResponseAt(0.1));
        warmUp("a Biquad and two four-section SosFilters");

        const std::size_t allocationsBefore = allocationCount;
        const std::size_t deallocationsBefore = deallocationCount;
        double sum{ 0.0 };
        for (std::size_t i = 0; i < callCount; ++i) {
            const double x = input[i % inputPeriod];
            sum += biquad.filter(x);
            sum += cascade.filter(x);
        }
        for (std::size_t i = 0; i < callCount; ++i) {
            block[i % blockSize] = input[i % inputPeriod];
            blockwise.process(std::span<const double>(block), std::span<double>(output));
            sum += output[0];
        }
        // The rest of the noexcept surface, counted in the same window: an allocation in the
        // in-place block form, in either reset or in getResponseAt is exactly as fatal on a control
        // thread as one in filter(), and none of them is reached by the two loops above.
        for (std::size_t i = 0; i < callCount; ++i) {
            block[i % blockSize] = input[i % inputPeriod];
            blockwise.process(std::span<double>(block));
            sum += block[0];
            cascade.resetState();
            cascade.resetState(input[i % inputPeriod]);
            sum += cascade.getResponseAt(0.01 * static_cast<double>(i % 100)).real();
        }
        const std::size_t allocations = allocationCount - allocationsBefore;
        const std::size_t deallocations = deallocationCount - deallocationsBefore;

        std::cout << "\t" << callCount << " calls each of Biquad::filter, SosFilter::filter, both "
                  << "SosFilter::process overloads over " << blockSize
                  << "-sample blocks, both resetState overloads and getResponseAt, checksum "
                  << atFullPrecision(sum) << std::endl;
        failed |= check(allocations == 0,
                        "Biquad::filter, SosFilter::filter, both process overloads, both resetState "
                        "overloads and getResponseAt allocate nothing across "
                            + std::to_string(7 * callCount) + " calls, measured "
                            + std::to_string(allocations));
        failed |= check(deallocations == 0,
                        "and free nothing either, measured " + std::to_string(deallocations));
        failed |= check(cascade.isLastInputFinite(), "and the cascade saw only finite samples");
        return failed ? 1 : 0;
    }

    int runFilterDoesNotAllocate() {
        bool failed{ false };

        DirectFormFilter<double> secondOrder(SosFilter<double>(lowPassDesign(1)).toTransferFunction());
        DirectFormFilter<double> sixthOrder(SosFilter<double>(lowPassDesign(3)).toTransferFunction());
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

        // The block forms go through the same counter as the sample loop: they are what a caller
        // reaches for in an audio or control callback, and a std::vector added inside one of them
        // would be invisible to a case that only called filter().
        constexpr std::size_t directFormBlockSize = 64;
        std::vector<double> block(directFormBlockSize, 0.0);
        std::vector<double> blockOut(directFormBlockSize, 0.0);

        const std::size_t allocationsBefore = allocationCount;
        const std::size_t deallocationsBefore = deallocationCount;
        double sum{ 0.0 };
        for (std::size_t i = 0; i < callCount; ++i) {
            const double x = input[i % inputPeriod];
            sum += secondOrder.filter(x);
            sum += sixthOrder.filter(x);
            sum += fir.filter(x);
            block[i % directFormBlockSize] = x;
            secondOrder.process(std::span<const double>(block), std::span<double>(blockOut));
            sixthOrder.process(std::span<double>(block));
            sum += blockOut[0] + block[0];
        }
        const std::size_t allocations = allocationCount - allocationsBefore;
        const std::size_t deallocations = deallocationCount - deallocationsBefore;

        // sum is printed so that the calls cannot be optimised away as dead: without a use of the
        // result, a compiler that can see through filter() is free to delete the loop, and the
        // test would then measure nothing and pass.
        std::cout << "\t" << 3 * callCount << " DirectFormFilter<double>::filter calls and "
                  << 2 * callCount << " process calls over " << directFormBlockSize
                  << "-sample blocks, checksum " << atFullPrecision(sum) << std::endl;
        failed |= check(allocations == 0,
                        "DirectFormFilter<double>::filter and both process overloads allocate nothing across "
                            + std::to_string(5 * callCount) + " calls, measured " + std::to_string(allocations));
        failed |= check(deallocations == 0,
                        "and frees nothing either, measured " + std::to_string(deallocations));
        return failed ? 1 : 0;
    }

// The deprecated per-sample-cutoff overload is counted here too, so the diagnostic is off for this
// case and turned back on straight afterwards.
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4996)
#elif defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif

    int runStateSpaceFilterDoesNotAllocate() {
        bool failed{ false };

        const double sampleRateHz = 1000.0;
        const double cutoffHz = 6.0;
        const StateSpaceFilter<double>::Parameters parameters{ .cutoffHz = cutoffHz };
        StateSpaceFilter<double> filter(parameters);
        StateSpaceFilter<double> byTimeStep(parameters);
        // filter(value, time, cutoff) is what the surveyed consumers call, once per sample, and a
        // cutoff that differs from the stored one sends it through setParameters. That path is
        // counted rather than assumed: it is the one hot path in this class that reaches code which
        // builds a std::string when it rejects its argument.
        StateSpaceFilter<double> perSampleCutoff(parameters);
        const std::vector<double> input(makeInput());

        for (std::size_t i = 0; i < 16; ++i) {
            filter.filter(input[i], static_cast<double>(i) / sampleRateHz);
            byTimeStep.filterTimeStep(input[i], 1.0 / sampleRateHz);
            perSampleCutoff.filter(input[i], static_cast<double>(i) / sampleRateHz, cutoffHz);
        }
        warmUp("three StateSpaceFilter<double> instances");

        const std::size_t allocationsBefore = allocationCount;
        const std::size_t deallocationsBefore = deallocationCount;
        double sum{ 0.0 };
        for (std::size_t i = 0; i < callCount; ++i) {
            const double x = input[i % inputPeriod];
            sum += filter.filter(x, static_cast<double>(16 + i) / sampleRateHz);
            sum += byTimeStep.filterTimeStep(x, 1.0 / sampleRateHz);
            // A cutoff that moves every fourth sample, so that the setParameters branch is taken
            // over and over rather than once.
            sum += perSampleCutoff.filter(x, static_cast<double>(16 + i) / sampleRateHz,
                                          cutoffHz + static_cast<double>(i % 4));
            sum += filter.getFilteredFirstDerivative() + filter.getFilteredSecondDerivative();
        }
        const std::size_t allocations = allocationCount - allocationsBefore;
        const std::size_t deallocations = deallocationCount - deallocationsBefore;

        std::cout << "\t" << 3 * callCount << " StateSpaceFilter<double> calls, checksum "
                  << atFullPrecision(sum) << std::endl;
        failed |= check(allocations == 0,
                        "StateSpaceFilter<double>::filter, filterTimeStep and the per-sample-cutoff "
                        "overload allocate nothing across "
                            + std::to_string(3 * callCount) + " calls, measured "
                            + std::to_string(allocations));
        failed |= check(deallocations == 0,
                        "and free nothing either, measured " + std::to_string(deallocations));
        return failed ? 1 : 0;
    }

#if defined(_MSC_VER)
#pragma warning(pop)
#elif defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif

    int runSetupDoesAllocate() {
        bool failed{ false };
        // The built-in negative control. A counter that never increments -- an operator new that
        // was not actually replaced, a build where the library's own new won, a link order that put
        // the CRT's definition first -- makes the two cases above pass for the wrong reason and
        // keeps passing while somebody adds a std::vector to the sample loop. So this case asserts
        // the opposite: set-up DOES allocate, and it is a failure if it appears not to.
        TransferFunction<double> design(SosFilter<double>(lowPassDesign(1)).toTransferFunction());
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
        TransferFunction<double> another(SosFilter<double>(lowPassDesign(3)).toTransferFunction());
        const std::size_t designAllocations = allocationCount - beforeDesign;

        const std::size_t beforeCascade = allocationCount;
        SosFilter<double> cascade(lowPassDesign(4));
        const std::size_t cascadeAllocations = allocationCount - beforeCascade;

        SosFilter<double> reusedCascade;
        const std::size_t beforeCascadeSet = allocationCount;
        reusedCascade.setParameters(lowPassDesign(4));
        const std::size_t cascadeSetAllocations = allocationCount - beforeCascadeSet;

        std::cout << "\tmeasured: constructing a SosFilter " << cascadeAllocations
                  << " allocations, SosFilter::setParameters " << cascadeSetAllocations
                  << ", sections " << cascade.getSectionCount() << std::endl;
        failed |= check(cascadeAllocations > 0, "constructing a SosFilter allocates");
        failed |= check(cascadeSetAllocations > 0,
                        "and so does SosFilter::setParameters, which is why it is not in the sample loop");

        std::cout << "\tmeasured: constructing a DirectFormFilter " << constructionAllocations
                  << " allocations, setTransferFunction " << setAllocations << ", a 6th-order design "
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
        { "sosFilterDoesNotAllocate", &runSosFilterDoesNotAllocate },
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
