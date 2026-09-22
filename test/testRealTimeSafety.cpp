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
//
// Every class in lib/rtb/Filter with a sample loop is counted here, and a class added to the
// library is added here in the same commit: a hot method that is not in one of the counted windows
// below has no allocation coverage at all, and nothing else in the suite would notice.

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <iostream>
#include <limits>
#include <new>
#include <span>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#ifdef _MSC_VER
#include <malloc.h>
#endif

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

    // The totals each case prints are calls into the library made inside its counted window,
    // observers included, so a reader can count the calls in the loops and get the same number. A
    // case whose loops change and whose total does not is one of the two that is wrong.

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

    // The same period with a NaN and both infinities dropped into it. Holding a non-finite sample
    // is a documented branch of every sample loop in the library, it is reached by the caller's
    // DATA rather than by its set-up, and it is exactly where a std::string diagnostic or a scratch
    // buffer gets added by somebody who has forgotten that the loop is allocation-free. So it is
    // inside the counted windows below and not only in the behaviour suites.
    [[nodiscard]] std::vector<double> makeNonFiniteInput() {
        std::vector<double> samples(makeInput());
        samples[3] = std::numeric_limits<double>::quiet_NaN();
        samples[17] = std::numeric_limits<double>::infinity();
        samples[29] = -std::numeric_limits<double>::infinity();
        return samples;
    }

    // A thousand calls and not a hundred thousand: the hold is a test and a return, so it either
    // allocates on the first call or never, and what this window is for is reaching the branch at
    // all through every entry point.
    constexpr std::size_t nonFiniteCallCount = 1000;

    // Biquad is the one class whose sample loop does NOT check its input -- the raw atom carries no
    // flag and holds nothing, which is its contract -- so a NaN through it comes back as a NaN and
    // stays in its state. The call still has to be made and its result still has to be used, or the
    // loop is dead code; what must not happen is one NaN turning the checksum into a NaN and hiding
    // every other class's contribution to it.
    [[nodiscard]] double finiteOrOne(double value) noexcept { return std::isfinite(value) ? value : 1.0; }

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
    // The bank is the cascade across many channels and has its own sample loop, its own state
    // layout and its own per-channel reset, so none of SosFilter's assertions above says anything
    // about it.
    static_assert(noexcept(std::declval<SosFilterBank<double>&>().processFrame(std::span<const double>(),
                                                                              std::span<double>())));
    static_assert(noexcept(std::declval<SosFilterBank<double>&>().filter(0, 1.0)));
    static_assert(noexcept(std::declval<SosFilterBank<double>&>().resetState()));
    static_assert(noexcept(std::declval<SosFilterBank<double>&>().resetState(std::span<const double>())));
    static_assert(noexcept(std::declval<const SosFilterBank<double>&>().isLastInputFinite(0)));
    static_assert(noexcept(std::declval<const SosFilterBank<double>&>().getState1(0, 0)));
    static_assert(noexcept(std::declval<const SosFilterBank<double>&>().getState2(0, 0)));
    static_assert(noexcept(std::declval<const SosFilterBank<double>&>().getChannelCount()));
    static_assert(!noexcept(std::declval<SosFilterBank<double>&>().setParameters(
        std::declval<const SosParameters<double>&>())));
    static_assert(!noexcept(std::declval<SosFilterBank<double>&>().setChannelCount(1)));
    static_assert(noexcept(std::declval<CombFilter<double>&>().filter(1.0)));
    static_assert(noexcept(std::declval<CombFilter<double>&>().process(std::span<const double>(),
                                                                      std::span<double>())));
    static_assert(noexcept(std::declval<CombFilter<double>&>().process(std::span<double>())));
    static_assert(noexcept(std::declval<CombFilter<double>&>().resetState()));
    static_assert(noexcept(std::declval<CombFilter<double>&>().resetState(1.0)));
    static_assert(noexcept(std::declval<const CombFilter<double>&>().getResponseAt(0.0)));
    static_assert(noexcept(std::declval<const CombFilter<double>&>().getPoleRadius()));
    static_assert(noexcept(std::declval<const CombFilter<double>&>().getNotchBandwidthHz()));
    static_assert(noexcept(std::declval<const CombFilter<double>&>().isLastInputFinite()));
    static_assert(!noexcept(std::declval<CombFilter<double>&>().setParameters(
        std::declval<const CombFilter<double>::Parameters&>())));
    static_assert(noexcept(std::declval<LmsFilter<double>&>().filter(1.0, 1.0)));
    static_assert(noexcept(std::declval<LmsFilter<double>&>().process(std::span<const double>(),
                                                                     std::span<const double>(),
                                                                     std::span<double>())));
    static_assert(noexcept(std::declval<LmsFilter<double>&>().resetState()));
    static_assert(noexcept(std::declval<const LmsFilter<double>&>().getEstimate()));
    static_assert(noexcept(std::declval<const LmsFilter<double>&>().getWeights()));
    static_assert(noexcept(std::declval<const LmsFilter<double>&>().getReferencePower()));
    static_assert(noexcept(std::declval<const LmsFilter<double>&>().isLastInputFinite()));
    static_assert(!noexcept(std::declval<LmsFilter<double>&>().setParameters(
        std::declval<const LmsFilter<double>::Parameters&>())));
    // setWeights is a warm start and not an observer: it rejects a wrong size and a non-finite
    // weight, so it belongs with set-up and must NOT be noexcept.
    static_assert(!noexcept(std::declval<LmsFilter<double>&>().setWeights(std::span<const double>())));
    static_assert(noexcept(std::declval<AdaptiveLineCanceller<double>&>().filter(1.0)));
    static_assert(noexcept(std::declval<AdaptiveLineCanceller<double>&>().process(std::span<const double>(),
                                                                                 std::span<double>())));
    static_assert(noexcept(std::declval<AdaptiveLineCanceller<double>&>().process(std::span<double>())));
    static_assert(noexcept(std::declval<AdaptiveLineCanceller<double>&>().resetState()));
    static_assert(noexcept(std::declval<const AdaptiveLineCanceller<double>&>().getInterferenceEstimate()));
    static_assert(noexcept(std::declval<const AdaptiveLineCanceller<double>&>().getWeights()));
    static_assert(noexcept(std::declval<const AdaptiveLineCanceller<double>&>().getHarmonicAmplitude(1)));
    static_assert(noexcept(std::declval<const AdaptiveLineCanceller<double>&>().getHarmonicPhase(1)));
    static_assert(noexcept(std::declval<const AdaptiveLineCanceller<double>&>().getPhase()));
    static_assert(noexcept(std::declval<const AdaptiveLineCanceller<double>&>().isLastInputFinite()));
    static_assert(!noexcept(std::declval<AdaptiveLineCanceller<double>&>().setParameters(
        std::declval<const AdaptiveLineCanceller<double>::Parameters&>())));
    static_assert(noexcept(std::declval<StateSpaceFilter<double>&>().resetState()));
    static_assert(noexcept(std::declval<StateSpaceFilter<double>&>().resetState(1.0, 1.0, 1.0, 1.0)));
    static_assert(noexcept(std::declval<const StateSpaceFilter<double>&>().getFilteredSecondDerivative()));
    static_assert(noexcept(std::declval<const StateSpaceFilter<double>&>().getLastTime()));
    static_assert(noexcept(std::declval<const StateSpaceFilter<double>&>().isInitialised()));
    // StateSpaceFilter is the one documented exception to "the sample loop is noexcept", and the
    // exception is asserted rather than left to a reader: TimestampPolicy::Throw makes a backwards
    // timestamp a std::invalid_argument, and a pre-warped step at or past the half-period limit is
    // one too. Both are conditions a caller's DATA can produce, so they are throws by the contract,
    // and marking these noexcept would turn either into std::terminate. They allocate nothing all
    // the same, which is what the counting case below measures.
    static_assert(!noexcept(std::declval<StateSpaceFilter<double>&>().filter(1.0, 1.0)));
    static_assert(!noexcept(std::declval<StateSpaceFilter<double>&>().filterTimeStep(1.0, 0.001)));
    static_assert(!noexcept(std::declval<StateSpaceFilter<double>&>().process(std::span<const double>(),
                                                                             std::span<double>(), 0.001)));
    static_assert(!noexcept(std::declval<StateSpaceFilter<double>&>().process(std::span<const double>(),
                                                                             std::span<const double>(),
                                                                             std::span<double>())));
    static_assert(!noexcept(std::declval<StateSpaceFilter<double>&>().setParameters(
        std::declval<const StateSpaceFilter<double>::Parameters&>())));
    static_assert(std::is_trivially_copyable_v<StateSpaceFilter<double>>
                  && std::is_trivially_copyable_v<StateSpaceFilter<float>>);
    // The reason StateSpaceFilter's set-up allocates nothing, stated as a number rather than as a
    // belief: everything it holds is in the object. Parameters, a seven-double coefficient cache,
    // three more doubles, four values of the sample type and three flags -- 144 bytes for double
    // and 128 for float. A member that started living on the heap would move these.
    static_assert(sizeof(StateSpaceFilter<double>) == 144 && sizeof(StateSpaceFilter<float>) == 128);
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
        const std::vector<double> ragged(makeNonFiniteInput());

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
        biquad.process(std::span<const double>(block), std::span<double>(output));
        cascade.resetState();
        cascade.resetState(1.0);
        biquad.resetState();
        biquad.resetState(1.0);
        static_cast<void>(cascade.getResponseAt(0.1));
        static_cast<void>(biquad.getResponseAt(0.1));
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
        // thread as one in filter(), and none of them is reached by the two loops above. The atom's
        // own block form and its two resets are here too -- Biquad is a separate class with a
        // separate body, and nothing the cascade does says anything about it.
        for (std::size_t i = 0; i < callCount; ++i) {
            block[i % blockSize] = input[i % inputPeriod];
            blockwise.process(std::span<double>(block));
            sum += block[0];
            biquad.process(std::span<const double>(block), std::span<double>(output));
            sum += output[0];
            cascade.resetState();
            cascade.resetState(input[i % inputPeriod]);
            biquad.resetState();
            biquad.resetState(input[i % inputPeriod]);
            sum += cascade.getResponseAt(0.01 * static_cast<double>(i % 100)).real();
            sum += biquad.getResponseAt(0.01 * static_cast<double>(i % 100)).real();
        }
        // The hold branch, in the same window and last, because a NaN through the unchecking atom
        // stays in the atom's state. The cascade returns its last valid output and leaves its own
        // state alone, so its contribution to the checksum stays finite.
        for (std::size_t i = 0; i < nonFiniteCallCount; ++i) {
            const double x = ragged[i % inputPeriod];
            sum += finiteOrOne(biquad.filter(x));
            sum += cascade.filter(x);
            block[i % blockSize] = x;
            blockwise.process(std::span<const double>(block), std::span<double>(output));
            sum += output[0];
            blockwise.process(std::span<double>(block));
            sum += block[0];
        }
        // The last sample of the window is a NaN on purpose, so that the flag below says the hold
        // was reached rather than that the window happened to end on a clean sample.
        sum += cascade.filter(std::numeric_limits<double>::quiet_NaN());
        const std::size_t allocations = allocationCount - allocationsBefore;
        const std::size_t deallocations = deallocationCount - deallocationsBefore;

        std::cout << "\t" << callCount << " calls each of Biquad::filter and ::process, "
                  << "SosFilter::filter, both SosFilter::process overloads over " << blockSize
                  << "-sample blocks, both classes' resetState overloads and both getResponseAt, "
                  << "then " << nonFiniteCallCount << " more through the sample and block forms on "
                  << "an input carrying a NaN and both infinities, checksum " << atFullPrecision(sum)
                  << std::endl;
        failed |= check(allocations == 0,
                        "Biquad and SosFilter, their filter, process, resetState and getResponseAt "
                        "entry points, allocate nothing across "
                            + std::to_string(11 * callCount + 4 * nonFiniteCallCount + 1)
                            + " calls, finite and not, measured " + std::to_string(allocations));
        failed |= check(deallocations == 0,
                        "and free nothing either, measured " + std::to_string(deallocations));
        failed |= check(!cascade.isLastInputFinite(),
                        "and the cascade held the non-finite sample it was last handed");
        failed |= check(std::isfinite(cascade.filter(input[0])) && cascade.isLastInputFinite(),
                        "and is filtering again on the next good one");
        return failed ? 1 : 0;
    }

    int runFilterDoesNotAllocate() {
        bool failed{ false };

        DirectFormFilter<double> secondOrder(SosFilter<double>(lowPassDesign(1)).toTransferFunction());
        DirectFormFilter<double> sixthOrder(SosFilter<double>(lowPassDesign(3)).toTransferFunction());
        DirectFormFilter<double> fir(movingAverage(20));
        const std::vector<double> input(makeInput());
        const std::vector<double> ragged(makeNonFiniteInput());

        // A few calls before the counter is read, so that anything allocated on the first call
        // rather than in the constructor is allocated outside the measurement and the measurement
        // is still honest about it: it would show up here, not be hidden by it.
        for (std::size_t i = 0; i < 16; ++i) {
            secondOrder.filter(input[i]);
            sixthOrder.filter(input[i]);
            fir.filter(input[i]);
        }
        fir.resetState();
        fir.resetState(1.0);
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
            // Both resets, on the longest state vector of the three, because the steady-state one
            // walks the coefficient arrays backwards and is the overload with somewhere to put a
            // temporary.
            fir.resetState();
            fir.resetState(x);
            sum += fir.getState().front();
        }
        // The hold branch through all three designs and both block forms. Every one of them
        // returns its last valid output and leaves its state alone, so the checksum stays finite
        // and a filter that started building a message here would show up in the count.
        for (std::size_t i = 0; i < nonFiniteCallCount; ++i) {
            const double x = ragged[i % inputPeriod];
            sum += secondOrder.filter(x);
            sum += sixthOrder.filter(x);
            sum += fir.filter(x);
            block[i % directFormBlockSize] = x;
            secondOrder.process(std::span<const double>(block), std::span<double>(blockOut));
            sixthOrder.process(std::span<double>(block));
            sum += blockOut[0] + block[0];
        }
        sum += fir.filter(std::numeric_limits<double>::quiet_NaN());
        const std::size_t allocations = allocationCount - allocationsBefore;
        const std::size_t deallocations = deallocationCount - deallocationsBefore;

        // sum is printed so that the calls cannot be optimised away as dead: without a use of the
        // result, a compiler that can see through filter() is free to delete the loop, and the
        // test would then measure nothing and pass.
        std::cout << "\t" << 3 * callCount << " DirectFormFilter<double>::filter calls, "
                  << 2 * callCount << " process calls over " << directFormBlockSize
                  << "-sample blocks and " << 2 * callCount << " resets, then "
                  << nonFiniteCallCount << " more through the sample and block forms on an input "
                  << "carrying a NaN and both infinities, checksum " << atFullPrecision(sum)
                  << std::endl;
        failed |= check(allocations == 0,
                        "DirectFormFilter<double>::filter, both process overloads and both resetState "
                        "overloads allocate nothing across "
                            + std::to_string(8 * callCount + 5 * nonFiniteCallCount + 1)
                            + " calls, finite and not, measured " + std::to_string(allocations));
        failed |= check(deallocations == 0,
                        "and frees nothing either, measured " + std::to_string(deallocations));
        failed |= check(!fir.isLastInputFinite(),
                        "and the FIR held the non-finite sample it was last handed");
        failed |= check(std::isfinite(fir.filter(input[0])) && fir.isLastInputFinite(),
                        "and is filtering again on the next good one");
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
        StateSpaceFilter<double> blockwise(parameters);
        const std::vector<double> input(makeInput());
        const std::vector<double> ragged(makeNonFiniteInput());

        // The caller's buffers for the two block forms, allocated before the counter is read. The
        // timestamps are relative and start at zero: an epoch-sized double loses the step to
        // round-off, which is the reason filterTimeStep exists, and this case is about the heap.
        constexpr std::size_t blockSize = 64;
        std::vector<double> block(blockSize, 0.0);
        std::vector<double> blockOut(blockSize, 0.0);
        std::vector<double> blockTimes(blockSize, 0.0);

        for (std::size_t i = 0; i < 16; ++i) {
            filter.filter(input[i], static_cast<double>(i) / sampleRateHz);
            byTimeStep.filterTimeStep(input[i], 1.0 / sampleRateHz);
            perSampleCutoff.filter(input[i], static_cast<double>(i) / sampleRateHz, cutoffHz);
        }
        blockwise.process(std::span<const double>(block), std::span<double>(blockOut), 1.0 / sampleRateHz);
        warmUp("four StateSpaceFilter<double> instances");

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
        // The block forms and both resets, in the same window. A block API that allocated a scratch
        // buffer per call would still pass every numeric case and still be unusable from a control
        // thread, and the four-argument reset is what a caller restoring a saved state calls
        // between blocks.
        for (std::size_t i = 0; i < callCount; ++i) {
            block[i % blockSize] = input[i % inputPeriod];
            blockwise.process(std::span<const double>(block), std::span<double>(blockOut),
                              1.0 / sampleRateHz);
            sum += blockOut[0];
            const double blockStartSeconds = blockwise.getLastTime();
            for (std::size_t k = 0; k < blockSize; ++k)
                blockTimes[k] = blockStartSeconds + static_cast<double>(k + 1) / sampleRateHz;
            blockwise.process(std::span<const double>(block), std::span<const double>(blockTimes),
                              std::span<double>(blockOut));
            sum += blockOut[blockSize - 1];
            blockwise.resetState();
            blockwise.resetState(blockStartSeconds, input[i % inputPeriod], 0.0, 0.0);
            sum += blockwise.getFilteredValue();
        }
        // The awkward cases this class documents, all of them produced by a caller's DATA and none
        // of them by its set-up: a NaN and an infinity, which are held; a timestamp that goes
        // backwards, which under the default Reset policy starts the filter again from that
        // sample; and the gap that the next forward timestamp then makes, which is past the
        // pre-warp limit and reseeds as well. TimestampPolicy::Throw is the branch deliberately
        // left out: it builds the message it throws, so it allocates by construction, and a caller
        // who chooses it has chosen to leave the real-time contract.
        const double windowStartSeconds = static_cast<double>(16 + callCount) / sampleRateHz;
        for (std::size_t i = 0; i < nonFiniteCallCount; ++i) {
            const double x = ragged[i % inputPeriod];
            const double t = windowStartSeconds + static_cast<double>(i) / sampleRateHz;
            sum += filter.filter(x, t);
            // Every fifth sample arrives a whole second behind the one in front of it.
            sum += filter.filter(x, (i % 5 == 0) ? t - 1.0 : t);
            // And every seventh step is negative, which is the same policy through the other entry
            // point.
            sum += byTimeStep.filterTimeStep(x, (i % 7 == 0) ? -1.0 / sampleRateHz : 1.0 / sampleRateHz);
        }
        // Two deliberate last calls, so that the flags below say the branches were reached rather
        // than that the window happened to end on a clean sample in order: a timestamp a whole
        // second behind, which reseeds the filter there, and then a NaN, which is held and leaves
        // the reseeded state exactly as it was.
        const double backwardsSeconds = windowStartSeconds - 1.0;
        sum += filter.filter(input[0], backwardsSeconds);
        sum += filter.filter(std::numeric_limits<double>::quiet_NaN(), backwardsSeconds);
        const std::size_t allocations = allocationCount - allocationsBefore;
        const std::size_t deallocations = deallocationCount - deallocationsBefore;

        std::cout << "\t" << 3 * callCount << " StateSpaceFilter<double> sample calls and "
                  << 2 * callCount << " block calls over " << blockSize << "-sample blocks, then "
                  << 3 * nonFiniteCallCount + 2 << " calls on non-finite samples, backwards "
                  << "timestamps and negative steps under the default Reset policy, checksum "
                  << atFullPrecision(sum) << std::endl;
        failed |= check(allocations == 0,
                        "StateSpaceFilter<double>::filter, filterTimeStep, the per-sample-cutoff "
                        "overload, both process overloads and both resetState overloads allocate "
                        "nothing across "
                            + std::to_string(11 * callCount + 3 * nonFiniteCallCount + 2)
                            + " calls, clean and awkward, measured " + std::to_string(allocations));
        failed |= check(deallocations == 0,
                        "and free nothing either, measured " + std::to_string(deallocations));
        failed |= check(!filter.isLastInputFinite(),
                        "and it held the non-finite sample it was last handed");
        failed |= check(filter.wasLastSampleSeeded() && filter.getLastTime() == backwardsSeconds,
                        "and the timestamp that went backwards reseeded it there, which is what "
                        "the default Reset policy says");
        return failed ? 1 : 0;
    }

#if defined(_MSC_VER)
#pragma warning(pop)
#elif defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif

    // 256 electrodes is the array size the bank was shaped for, and it is the count at which a
    // per-call scratch buffer would be least visible in a timing but most fatal in a callback.
    constexpr std::size_t bankChannelCount = 256;

    int runFilterBankDoesNotAllocate() {
        bool failed{ false };

        SosFilterBank<double> bank(lowPassDesign(2), bankChannelCount);
        const std::vector<double> input(makeInput());
        const std::vector<double> ragged(makeNonFiniteInput());

        // The acquisition thread owns the frames; the bank is handed them. Both are allocated here,
        // before the counter is read, which is what a caller would do too.
        std::vector<double> frame(bankChannelCount, 0.0);
        std::vector<double> frameOut(bankChannelCount, 0.0);
        std::vector<double> steadyPerChannel(bankChannelCount, 0.0);
        for (std::size_t channel = 0; channel < bankChannelCount; ++channel)
            steadyPerChannel[channel] = input[channel % inputPeriod];

        bank.processFrame(std::span<const double>(frame), std::span<double>(frameOut));
        static_cast<void>(bank.filter(0, input[0]));
        bank.resetState();
        bank.resetState(std::span<const double>(steadyPerChannel));
        warmUp("a 256-channel SosFilterBank<double> over two sections");

        const std::size_t allocationsBefore = allocationCount;
        const std::size_t deallocationsBefore = deallocationCount;
        double sum{ 0.0 };
        for (std::size_t i = 0; i < callCount; ++i) {
            frame[i % bankChannelCount] = input[i % inputPeriod];
            bank.processFrame(std::span<const double>(frame), std::span<double>(frameOut));
            sum += frameOut[0] + frameOut[bankChannelCount - 1];
        }
        for (std::size_t i = 0; i < callCount; ++i) {
            sum += bank.filter(i % bankChannelCount, input[i % inputPeriod]);
            sum += bank.getState1(1, i % bankChannelCount) + bank.getState2(1, i % bankChannelCount);
        }
        // Both resets, counted. resetState(span) is the one entry point here whose work grows with
        // the channel count, so it is the obvious place for a scratch vector to appear, and a bank
        // is reset between trials by the same thread that filters.
        for (std::size_t i = 0; i < callCount; ++i) {
            bank.resetState();
            bank.resetState(std::span<const double>(steadyPerChannel));
            sum += bank.getState1(0, i % bankChannelCount);
        }
        // The hold branch, which the bank tracks per channel: a whole frame of ragged samples, so
        // every channel's flag is exercised, and then the single-channel entry point on channel 0.
        for (std::size_t i = 0; i < nonFiniteCallCount; ++i) {
            for (std::size_t channel = 0; channel < bankChannelCount; ++channel)
                frame[channel] = ragged[(i + channel) % inputPeriod];
            bank.processFrame(std::span<const double>(frame), std::span<double>(frameOut));
            sum += frameOut[0] + frameOut[bankChannelCount - 1];
            sum += bank.filter(0, ragged[i % inputPeriod]);
        }
        sum += bank.filter(0, std::numeric_limits<double>::quiet_NaN());
        const std::size_t allocations = allocationCount - allocationsBefore;
        const std::size_t deallocations = deallocationCount - deallocationsBefore;

        std::cout << "\t" << callCount << " calls each of SosFilterBank<double>::processFrame over "
                  << bankChannelCount << " channels, ::filter(channel, x) and both resetState "
                  << "overloads, then " << nonFiniteCallCount << " frames and single-channel calls "
                  << "carrying a NaN and both infinities, checksum " << atFullPrecision(sum)
                  << std::endl;
        failed |= check(allocations == 0,
                        "SosFilterBank<double>::processFrame, filter, both resetState overloads and "
                        "the state observers allocate nothing across "
                            + std::to_string(7 * callCount + 2 * nonFiniteCallCount + 1)
                            + " calls, finite and not, measured " + std::to_string(allocations));
        failed |= check(deallocations == 0,
                        "and free nothing either, measured " + std::to_string(deallocations));
        failed |= check(!bank.isLastInputFinite(0),
                        "and channel 0 held the non-finite sample it was last handed");
        failed |= check(std::isfinite(bank.filter(0, input[0])) && bank.isLastInputFinite(0),
                        "and is filtering again on the next good one");
        return failed ? 1 : 0;
    }

    int runCombFilterDoesNotAllocate() {
        bool failed{ false };

        // The defaults are a 50 Hz notching feedback comb at 2 kHz, which is a 40-sample delay
        // line. The feedforward peaking form is here as well because it takes the other branch of
        // every choice the design makes, even though the sample loop is one expression for all four.
        const CombFilter<double>::Parameters notching;
        CombFilter<double>::Parameters peaking;
        peaking.form = CombFilter<double>::Form::Feedforward;
        peaking.response = CombFilter<double>::Response::Peaking;
        CombFilter<double> comb(notching);
        CombFilter<double> lobe(peaking);
        const std::vector<double> input(makeInput());
        const std::vector<double> ragged(makeNonFiniteInput());

        constexpr std::size_t blockSize = 64;
        std::vector<double> block(blockSize, 0.0);
        std::vector<double> blockOut(blockSize, 0.0);

        for (std::size_t i = 0; i < 16; ++i) {
            static_cast<void>(comb.filter(input[i]));
            static_cast<void>(lobe.filter(input[i]));
        }
        comb.process(std::span<const double>(block), std::span<double>(blockOut));
        comb.process(std::span<double>(block));
        comb.resetState();
        comb.resetState(1.0);
        static_cast<void>(comb.getResponseAt(0.1));
        warmUp("a notching and a peaking CombFilter<double>");

        const std::size_t allocationsBefore = allocationCount;
        const std::size_t deallocationsBefore = deallocationCount;
        double sum{ 0.0 };
        for (std::size_t i = 0; i < callCount; ++i) {
            const double x = input[i % inputPeriod];
            sum += comb.filter(x);
            sum += lobe.filter(x);
        }
        for (std::size_t i = 0; i < callCount; ++i) {
            block[i % blockSize] = input[i % inputPeriod];
            comb.process(std::span<const double>(block), std::span<double>(blockOut));
            sum += blockOut[0];
            lobe.process(std::span<double>(block));
            sum += block[0];
            comb.resetState();
            comb.resetState(input[i % inputPeriod]);
            sum += comb.getResponseAt(0.01 * static_cast<double>(i % 100)).real();
        }
        // The hold branch through both forms and both block overloads. A comb feeds its own delay
        // line, so a NaN that reached the state would be back every D samples forever, which is
        // the reason the class holds instead.
        for (std::size_t i = 0; i < nonFiniteCallCount; ++i) {
            const double x = ragged[i % inputPeriod];
            sum += comb.filter(x);
            sum += lobe.filter(x);
            block[i % blockSize] = x;
            comb.process(std::span<const double>(block), std::span<double>(blockOut));
            sum += blockOut[0];
            lobe.process(std::span<double>(block));
            sum += block[0];
        }
        sum += comb.filter(std::numeric_limits<double>::quiet_NaN());
        const std::size_t allocations = allocationCount - allocationsBefore;
        const std::size_t deallocations = deallocationCount - deallocationsBefore;

        std::cout << "\t" << 2 * callCount << " CombFilter<double>::filter calls and " << callCount
                  << " calls each of both process overloads over " << blockSize
                  << "-sample blocks, both resetState overloads and getResponseAt, then "
                  << nonFiniteCallCount << " more through the sample and block forms on an input "
                  << "carrying a NaN and both infinities, checksum " << atFullPrecision(sum)
                  << std::endl;
        failed |= check(allocations == 0,
                        "CombFilter<double>::filter, both process overloads, both resetState "
                        "overloads and getResponseAt allocate nothing across "
                            + std::to_string(7 * callCount + 4 * nonFiniteCallCount + 1)
                            + " calls, finite and not, measured " + std::to_string(allocations));
        failed |= check(deallocations == 0,
                        "and free nothing either, measured " + std::to_string(deallocations));
        failed |= check(comb.getDelaySamples() == 40,
                        "and the delay line stayed the 40 samples the design asked for");
        failed |= check(!comb.isLastInputFinite(),
                        "and the comb held the non-finite sample it was last handed");
        failed |= check(std::isfinite(comb.filter(input[0])) && comb.isLastInputFinite(),
                        "and is filtering again on the next good one");
        return failed ? 1 : 0;
    }

    int runAdaptiveFiltersDoNotAllocate() {
        bool failed{ false };

        // The default 4096-sample power refresh, which the window below is long enough to cross:
        // 100000 samples recompute ||u||^2 from the whole window 24 times rather than never, and
        // that branch is the only one in this class that does more than a fixed amount of work per
        // sample. The 32 taps are the default too; what makes the refresh land inside the counted
        // region is the length of the window, not the tap count.
        LmsFilter<double> lms(LmsFilter<double>::Parameters{ .taps = 32 });
        LmsFilter<double> blockwiseLms(LmsFilter<double>::Parameters{ .taps = 32 });
        // The defaults again: 50 Hz and three harmonics at 2 kHz, six weights and six trig calls
        // per sample.
        AdaptiveLineCanceller<double> canceller;
        AdaptiveLineCanceller<double> blockwiseCanceller;
        const std::vector<double> input(makeInput());
        const std::vector<double> ragged(makeNonFiniteInput());

        constexpr std::size_t blockSize = 64;
        std::vector<double> block(blockSize, 0.0);
        std::vector<double> reference(blockSize, 0.0);
        std::vector<double> blockOut(blockSize, 0.0);

        for (std::size_t i = 0; i < 16; ++i) {
            static_cast<void>(lms.filter(input[i], input[(i + 7) % inputPeriod]));
            static_cast<void>(canceller.filter(input[i]));
        }
        blockwiseLms.process(std::span<const double>(block), std::span<const double>(reference),
                             std::span<double>(blockOut));
        blockwiseCanceller.process(std::span<const double>(block), std::span<double>(blockOut));
        blockwiseCanceller.process(std::span<double>(block));
        warmUp("an LmsFilter<double> and an AdaptiveLineCanceller<double>");

        const std::size_t allocationsBefore = allocationCount;
        const std::size_t deallocationsBefore = deallocationCount;
        double sum{ 0.0 };
        for (std::size_t i = 0; i < callCount; ++i) {
            const double x = input[i % inputPeriod];
            sum += lms.filter(x, input[(i + 7) % inputPeriod]);
            sum += canceller.filter(x);
            sum += lms.getEstimate() + lms.getReferencePower();
            sum += canceller.getInterferenceEstimate() + canceller.getHarmonicAmplitude(1);
        }
        for (std::size_t i = 0; i < callCount; ++i) {
            block[i % blockSize] = input[i % inputPeriod];
            reference[i % blockSize] = input[(i + 7) % inputPeriod];
            blockwiseLms.process(std::span<const double>(block), std::span<const double>(reference),
                                 std::span<double>(blockOut));
            sum += blockOut[0];
            blockwiseCanceller.process(std::span<const double>(block), std::span<double>(blockOut));
            sum += blockOut[blockSize - 1];
            blockwiseCanceller.process(std::span<double>(block));
            sum += block[0];
            lms.resetState();
            canceller.resetState();
        }
        // The hold branch. LmsFilter checks BOTH of its arguments, because either one poisons the
        // weights, so the desired signal and the reference are each made non-finite in turn; the
        // line canceller has the one input.
        for (std::size_t i = 0; i < nonFiniteCallCount; ++i) {
            const double x = ragged[i % inputPeriod];
            sum += lms.filter(x, input[(i + 7) % inputPeriod]);
            sum += lms.filter(input[i % inputPeriod], x);
            sum += canceller.filter(x);
            block[i % blockSize] = x;
            reference[i % blockSize] = ragged[(i + 7) % inputPeriod];
            blockwiseLms.process(std::span<const double>(block), std::span<const double>(reference),
                                 std::span<double>(blockOut));
            sum += blockOut[0];
            blockwiseCanceller.process(std::span<const double>(block), std::span<double>(blockOut));
            sum += blockOut[blockSize - 1];
            blockwiseCanceller.process(std::span<double>(block));
            sum += block[0];
        }
        sum += lms.filter(input[0], std::numeric_limits<double>::quiet_NaN());
        sum += canceller.filter(std::numeric_limits<double>::infinity());
        const std::size_t allocations = allocationCount - allocationsBefore;
        const std::size_t deallocations = deallocationCount - deallocationsBefore;

        std::cout << "\t" << callCount << " calls each of LmsFilter<double>::filter and ::process, "
                  << "AdaptiveLineCanceller<double>::filter and both ::process overloads over "
                  << blockSize << "-sample blocks, and both resetState, then " << nonFiniteCallCount
                  << " more through the sample and block forms on an input carrying a NaN and both "
                  << "infinities, checksum " << atFullPrecision(sum) << std::endl;
        failed |= check(allocations == 0,
                        "LmsFilter and AdaptiveLineCanceller, their filter, process, resetState and "
                        "observer entry points, allocate nothing across "
                            + std::to_string(11 * callCount + 6 * nonFiniteCallCount + 2)
                            + " calls, finite and not, measured " + std::to_string(allocations));
        failed |= check(deallocations == 0,
                        "and free nothing either, measured " + std::to_string(deallocations));
        failed |= check(lms.getWeights().size() == 32 && canceller.getWeights().size() == 6,
                        "and neither weight vector was reallocated under the sample loop");
        failed |= check(!lms.isLastInputFinite() && !canceller.isLastInputFinite(),
                        "and both held the non-finite sample they were last handed");
        failed |= check(std::isfinite(lms.filter(input[0], input[1])) && lms.isLastInputFinite()
                            && std::isfinite(canceller.filter(input[0]))
                            && canceller.isLastInputFinite(),
                        "and both are filtering again on the next good one");
        return failed ? 1 : 0;
    }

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

        // The same control for every class whose sample loop is counted in the cases above. Each
        // one holds its state on the heap, so each one's set-up has to show up here; a class that
        // stopped allocating at set-up would be holding its state somewhere else and its counting
        // case would mean something different.
        SosFilterBank<double> bank;
        const std::size_t beforeChannels = allocationCount;
        bank.setChannelCount(bankChannelCount);
        const std::size_t channelAllocations = allocationCount - beforeChannels;
        const std::size_t beforeBankSet = allocationCount;
        bank.setParameters(lowPassDesign(4));
        const std::size_t bankSetAllocations = allocationCount - beforeBankSet;

        CombFilter<double> comb;
        CombFilter<double>::Parameters combParameters;
        combParameters.fundamentalHz = 40.0;
        const std::size_t beforeComb = allocationCount;
        comb.setParameters(combParameters);
        const std::size_t combAllocations = allocationCount - beforeComb;

        LmsFilter<double> lms;
        const std::size_t beforeLms = allocationCount;
        lms.setParameters(LmsFilter<double>::Parameters{ .taps = 64 });
        const std::size_t lmsAllocations = allocationCount - beforeLms;

        AdaptiveLineCanceller<double> canceller;
        AdaptiveLineCanceller<double>::Parameters cancellerParameters;
        cancellerParameters.harmonics = 5;
        const std::size_t beforeCanceller = allocationCount;
        canceller.setParameters(cancellerParameters);
        const std::size_t cancellerAllocations = allocationCount - beforeCanceller;

        std::cout << "\tmeasured: SosFilterBank::setChannelCount " << channelAllocations
                  << " allocations, SosFilterBank::setParameters " << bankSetAllocations
                  << ", CombFilter::setParameters " << combAllocations
                  << " for a delay line of " << comb.getDelaySamples()
                  << ", LmsFilter::setParameters " << lmsAllocations << " for "
                  << lms.getWeights().size() << " taps, AdaptiveLineCanceller::setParameters "
                  << cancellerAllocations << " for " << canceller.getWeights().size() << " weights"
                  << std::endl;
        failed |= check(channelAllocations > 0, "SosFilterBank::setChannelCount allocates");
        failed |= check(bankSetAllocations > 0, "and so does SosFilterBank::setParameters");
        failed |= check(combAllocations > 0, "so does CombFilter::setParameters, for its delay line");
        failed |= check(lmsAllocations > 0, "so does LmsFilter::setParameters, for its weights and window");
        failed |= check(cancellerAllocations > 0,
                        "and so does AdaptiveLineCanceller::setParameters, for its weights");

        // StateSpaceFilter is the exception, and it is measured rather than left out. None of its
        // state is on the heap -- 144 bytes in the object and trivially copyable, both asserted
        // above -- so set-up allocates nothing, and there is no counted case for it that a dead
        // counter could turn green. The two other classes in this case cover that.
        StateSpaceFilter<double> stateSpace;
        const std::size_t beforeStateSpace = allocationCount;
        stateSpace.setParameters(StateSpaceFilter<double>::Parameters{ .cutoffHz = 12.0 });
        const std::size_t stateSpaceAllocations = allocationCount - beforeStateSpace;
        std::cout << "\tmeasured: StateSpaceFilter::setParameters " << stateSpaceAllocations
                  << " allocations, cutoff " << atFullPrecision(stateSpace.getParameters().cutoffHz)
                  << std::endl;
        failed |= check(stateSpaceAllocations == 0,
                        "StateSpaceFilter::setParameters allocates nothing, because none of the "
                        "filter's state is on the heap");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "filterDoesNotAllocate", &runFilterDoesNotAllocate },
        { "sosFilterDoesNotAllocate", &runSosFilterDoesNotAllocate },
        { "filterBankDoesNotAllocate", &runFilterBankDoesNotAllocate },
        { "stateSpaceFilterDoesNotAllocate", &runStateSpaceFilterDoesNotAllocate },
        { "combFilterDoesNotAllocate", &runCombFilterDoesNotAllocate },
        { "adaptiveFiltersDoNotAllocate", &runAdaptiveFiltersDoNotAllocate },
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
