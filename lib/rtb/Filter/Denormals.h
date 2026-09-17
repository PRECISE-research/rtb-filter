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

#ifndef rtb_Filter_Denormals_h
#define rtb_Filter_Denormals_h

#include <cstdint>

// Which register this file knows how to write. Both macros are #undef'd again at the foot of this
// header, and what they decided is readable afterwards from isSupported() and getFlushBits().
//
// x86 is restricted to the 64-bit target on purpose: the DAZ bit of MXCSR is architecturally
// optional, its presence is reported by MXCSR_MASK in an FXSAVE area, and writing an unsupported
// bit raises a general protection fault.
// Every x86-64 CPU has it; a 32-bit x86 CPU older than SSE3 does not, and probing MXCSR_MASK for a
// 32-bit build of this library is more machinery than the case is worth. A 32-bit x86 build
// therefore lands on the no-op path, and isSupported() says so rather than pretending.
#if defined(__x86_64__) || defined(_M_X64)
    #define RTB_FILTER_DENORMALS_X86 1
    #include <pmmintrin.h>
    #include <xmmintrin.h>
#elif defined(__aarch64__) || defined(_M_ARM64)
    #define RTB_FILTER_DENORMALS_AARCH64 1
    #if defined(_MSC_VER)
        #include <intrin.h>
    #endif
#endif

namespace rtb {
    namespace filter {

        // Flush-to-zero and denormals-are-zero for the current thread, for as long as the object
        // lives, and the previous mode back when it dies.
        //
        // THE LIBRARY NEVER USES THIS ITSELF, and that is the point of it being a class the caller
        // has to write down. The flush-to-zero bits are part of the thread's floating-point control
        // register, not part of any filter: a library that set them inside filter() would change
        // the arithmetic of every other computation on that thread -- a solver's convergence test,
        // someone else's underflow-sensitive accumulation -- and would do it invisibly, at a call
        // the caller made for an unrelated reason. Flushing subnormals to zero is also a change to
        // the RESULTS, not only to the speed: it is not IEEE 754 arithmetic. Whether that trade is
        // acceptable is the caller's to make, on the caller's thread, for a scope the caller can
        // see. So it is opt-in, RAII, and documented with the measurement below rather than
        // switched on by default.
        //
        // WHAT IT IS FOR, AND WHAT IT COSTS. A recursive filter whose input goes quiet does not
        // reach zero: its state decays geometrically and spends hundreds of samples in the
        // subnormal range on the way, where the arithmetic leaves the fast path. Measured, not
        // assumed, on a 12th Gen Intel Core i7-1265U with MSVC 14.44 /O2 /fp:precise, x64, the
        // thread pinned to one core, best of seven repeats. One impulse followed by 30000 zero
        // samples through a Biquad<double> holding the 6 Hz at 1000 Hz order-2 Butterworth
        // low-pass, which is 3544 samples (11.8 %) filtered with at least one state word subnormal:
        //
        //     whole burst, no guard        0.805 ms      26.8 ns/sample
        //     whole burst, inside a guard  0.214 ms       7.1 ns/sample      3.8x faster
        //
        // and isolating the band, by timing the same burst cut off at 26000 zeros (no subnormal
        // sample at all) and subtracting:
        //
        //     state in the normal range     8.6 ns/sample
        //     state subnormal             219   ns/sample      25x
        //
        // Run-to-run spread on this shared machine is about 12 % on the unguarded burst and under
        // 2 % on the guarded one, so the ratio carries the unguarded burst's spread instead of
        // cancelling it: re-measured in nine trials of best-of-seven, unpinned and at normal
        // priority, the whole-burst figure ranges from 3.63x to 4.09x around the 3.8x above, and
        // the unguarded burst from 0.92 to 1.03 ms -- the pinning and the raised priority are what
        // the 0.805 ms buys, not the ratio. Three separately written timing loops put the
        // per-subnormal-sample cost between 110 and 220 ns. So on this CPU the penalty is real and
        // large, and a filter left running on a silent input pays it for a few hundred samples
        // after every burst.
        //
        // It is still not switched on by default. The cost is bounded and transient -- the state
        // reaches zero and the filter is fast again -- while the mode change is global to the
        // thread and permanent for the scope. A caller that wants it takes it around its whole
        // processing block, where it is one register write for thousands of samples.
        //
        // NESTING is safe: each object saves the mode it found and restores that, so an inner
        // scope leaves an outer one's mode in place. Restoration also happens when an exception
        // unwinds through the scope, which is the reason for the destructor rather than a pair of
        // free functions.
        //
        // THREADS. The control register is per thread, so this object affects the thread that
        // constructed it and no other, and it must be destroyed on that thread. An object that
        // outlives a task and is destroyed on a different thread restores nothing on either.
        class ScopedDenormalsAreZero {

        public:
            ScopedDenormalsAreZero() noexcept {
#if defined(RTB_FILTER_DENORMALS_X86)
                // MXCSR bit 15 is FTZ, which makes a subnormal RESULT a zero of the same sign, and
                // bit 6 is DAZ, which makes a subnormal OPERAND read as zero. Both, because
                // flushing only the results still leaves the arithmetic slow on a subnormal that
                // arrived from outside the scope -- a state word seeded before the guard was taken,
                // or a sample read from a file.
                const unsigned int current = _mm_getcsr();
                saved_ = current;
                _mm_setcsr(current | flushToZeroBit | denormalsAreZeroBit);
#elif defined(RTB_FILTER_DENORMALS_AARCH64)
                // FPCR bit 24 is FZ, which flushes both subnormal operands and subnormal results:
                // one bit does what the two x86 bits do between them.
                const std::uint64_t current = readFpcr();
                saved_ = current;
                writeFpcr(current | flushToZeroBit);
#endif
            }

            ~ScopedDenormalsAreZero() noexcept {
#if defined(RTB_FILTER_DENORMALS_X86)
                _mm_setcsr(static_cast<unsigned int>(saved_));
#elif defined(RTB_FILTER_DENORMALS_AARCH64)
                writeFpcr(saved_);
#endif
            }

            // Not copied and not moved. Two objects holding the same saved mode would restore it
            // twice, and the second restore would undo whatever was set in between; a moved-from
            // object would restore a mode it no longer owns. There is nothing this class is for
            // that wants either, so both are deleted rather than made to work.
            ScopedDenormalsAreZero(const ScopedDenormalsAreZero&) = delete;
            ScopedDenormalsAreZero& operator=(const ScopedDenormalsAreZero&) = delete;
            ScopedDenormalsAreZero(ScopedDenormalsAreZero&&) = delete;
            ScopedDenormalsAreZero& operator=(ScopedDenormalsAreZero&&) = delete;

            // False where this build has no register to write, in which case constructing the
            // object is a no-op and subnormal arithmetic goes on happening. A caller that must know
            // -- one that changes its algorithm rather than its speed -- asks; a caller that only
            // wants the speed does not have to.
            [[nodiscard]] static constexpr bool isSupported() noexcept {
#if defined(RTB_FILTER_DENORMALS_X86) || defined(RTB_FILTER_DENORMALS_AARCH64)
                return true;
#else
                return false;
#endif
            }

            // The bits this guard sets in the word getControlWord() returns, so that a caller --
            // or a test -- can check the mode where it lives without knowing which register it is
            // and without reading a macro out of this header. Zero where there is no register,
            // which is the same thing isSupported() says.
            [[nodiscard]] static constexpr std::uint64_t getFlushBits() noexcept {
#if defined(RTB_FILTER_DENORMALS_X86)
                return flushToZeroBit | denormalsAreZeroBit;
#elif defined(RTB_FILTER_DENORMALS_AARCH64)
                return flushToZeroBit;
#else
                return 0;
#endif
            }

            // The raw control register, so that a caller -- or a test -- can see that the mode came
            // back. Zero on a platform without one, where it says nothing at all.
            [[nodiscard]] static std::uint64_t getControlWord() noexcept {
#if defined(RTB_FILTER_DENORMALS_X86)
                return _mm_getcsr();
#elif defined(RTB_FILTER_DENORMALS_AARCH64)
                return readFpcr();
#else
                return 0;
#endif
            }

        private:
#if defined(RTB_FILTER_DENORMALS_X86)
            static constexpr unsigned int flushToZeroBit = 0x8000u;
            static constexpr unsigned int denormalsAreZeroBit = 0x0040u;
#elif defined(RTB_FILTER_DENORMALS_AARCH64)
            static constexpr std::uint64_t flushToZeroBit = std::uint64_t{ 1 } << 24;

            // The aarch64 paths are written from the architecture reference manual and are not
            // compiled by this project's own builds, which are x86-64. They are here so that the
            // guard is not silently a no-op on the platform where a filter bank is most likely to
            // be running on batteries.
            [[nodiscard]] static std::uint64_t readFpcr() noexcept {
    #if defined(_MSC_VER)
                return _ReadStatusReg(ARM64_FPCR);
    #else
                std::uint64_t value{ 0 };
                __asm__ __volatile__("mrs %0, fpcr" : "=r"(value));
                return value;
    #endif
            }

            static void writeFpcr(std::uint64_t value) noexcept {
    #if defined(_MSC_VER)
                _WriteStatusReg(ARM64_FPCR, static_cast<__int64>(value));
    #else
                __asm__ __volatile__("msr fpcr, %0" : : "r"(value));
    #endif
            }
#endif

            std::uint64_t saved_{ 0 };
        };
    }// namespace filter
}// namespace rtb

// Which register this file writes is nobody else's business: which one it was is readable from
// isSupported() and getFlushBits(), which are part of the class, so the macros are dropped again
// rather than left in every translation unit that includes this header. A macro a header leaves
// behind is one a consumer can collide with and one a test can come to depend on, and a test
// written against an implementation detail disappears silently when the detail is renamed.
#undef RTB_FILTER_DENORMALS_X86
#undef RTB_FILTER_DENORMALS_AARCH64

#endif
