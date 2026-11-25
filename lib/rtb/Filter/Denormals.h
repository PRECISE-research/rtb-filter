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

#ifndef rtb_Filter_Denormals_h
#define rtb_Filter_Denormals_h

#include <cstdint>

// Which register this file knows how to write. x86 is restricted to the 64-bit target on purpose:
// the DAZ bit of MXCSR is architecturally optional and writing an unsupported bit raises a general
// protection fault. Every x86-64 CPU has it; a 32-bit x86 build lands on the no-op path instead.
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
        // THE LIBRARY NEVER USES THIS ITSELF. The bits belong to the thread's floating-point
        // control register and not to any filter, so setting them inside filter() would change the
        // arithmetic of every other computation on that thread, invisibly; and flushing subnormals
        // changes the RESULTS and not only the speed, because it is not IEEE 754.
        //
        // WHAT IT IS FOR: a recursive filter whose input goes quiet decays geometrically and spends
        // hundreds of samples in the subnormal range, where the arithmetic leaves the fast path.
        // Measured on a 12th Gen Intel Core i7-1265U with MSVC 14.44 /O2 /fp:precise, x64, pinned,
        // best of seven -- an impulse and 30000 zeros through a Biquad<double> holding the 6 Hz at
        // 1000 Hz order-2 Butterworth, of which 3544 samples have a subnormal state word -- the
        // burst takes 26.8 ns/sample unguarded against 7.1 ns/sample inside a guard, and three
        // separately written timing loops put the per-subnormal-sample cost between 110 and 220 ns
        // against 8.6 ns for a normal-range state. It is still not on by default: the cost is
        // bounded and transient, while the mode change is global to the thread.
        //
        // NESTING is safe: each object saves the mode it found and restores that, including when an
        // exception unwinds through the scope. The control register is per thread, so this object
        // affects the thread that constructed it and must be destroyed on that thread.
        //
        // Clang assumes the floating-point environment never changes and may schedule arithmetic
        // from the same function across the constructor; keep the guarded loop in its own function,
        // or compile that translation unit with -ffp-model=strict.
        class ScopedDenormalsAreZero {

        public:
            ScopedDenormalsAreZero() noexcept {
#if defined(RTB_FILTER_DENORMALS_X86)
                // MXCSR bit 15 is FTZ, for a subnormal RESULT, and bit 6 is DAZ, for a subnormal
                // OPERAND. Both, because flushing only results leaves the arithmetic slow on a
                // subnormal that arrived from outside the scope.
                const unsigned int current = _mm_getcsr();
                saved_ = current;
                _mm_setcsr(current | flushToZeroBit | denormalsAreZeroBit);
#elif defined(RTB_FILTER_DENORMALS_AARCH64)
                // FPCR bit 24 is FZ: one bit does what the two x86 bits do between them.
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

            // Two objects holding the same saved mode would restore it twice, and the second
            // restore would undo whatever was set in between.
            ScopedDenormalsAreZero(const ScopedDenormalsAreZero&) = delete;
            ScopedDenormalsAreZero& operator=(const ScopedDenormalsAreZero&) = delete;
            ScopedDenormalsAreZero(ScopedDenormalsAreZero&&) = delete;
            ScopedDenormalsAreZero& operator=(ScopedDenormalsAreZero&&) = delete;

            // False where this build has no register to write, in which case constructing the
            // object is a no-op and subnormal arithmetic goes on happening.
            [[nodiscard]] static constexpr bool isSupported() noexcept {
#if defined(RTB_FILTER_DENORMALS_X86) || defined(RTB_FILTER_DENORMALS_AARCH64)
                return true;
#else
                return false;
#endif
            }

            // The bits this guard sets in the word getControlWord() returns. Zero where there is
            // no register.
            [[nodiscard]] static constexpr std::uint64_t getFlushBits() noexcept {
#if defined(RTB_FILTER_DENORMALS_X86)
                return flushToZeroBit | denormalsAreZeroBit;
#elif defined(RTB_FILTER_DENORMALS_AARCH64)
                return flushToZeroBit;
#else
                return 0;
#endif
            }

            // The raw control register, so that a caller can see that the mode came back.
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
            // compiled by this project's own builds, which are x86-64.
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

// Dropped rather than left in every translation unit that includes this header: a macro a header
// leaves behind is one a consumer can collide with. isSupported() and getFlushBits() say which
// register this file settled on.
#undef RTB_FILTER_DENORMALS_X86
#undef RTB_FILTER_DENORMALS_AARCH64

#endif
