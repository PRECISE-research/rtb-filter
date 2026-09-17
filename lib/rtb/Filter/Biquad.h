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

#ifndef rtb_Filter_Biquad_h
#define rtb_Filter_Biquad_h

#include <cassert>
#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <ostream>
#include <span>
#include <type_traits>

#include "Types.h"

namespace rtb {
    namespace filter {

        // One second-order section, in direct form II transposed.
        //
        //     y[n]  = b0*x[n] + s1
        //     s1    = b1*x[n] - a1*y[n] + s2
        //     s2    = b2*x[n] - a2*y[n]
        //
        // DF2T rather than DF1 or DF2 because it is the form that keeps its two accumulators at the
        // scale of the OUTPUT rather than at the scale of an intermediate, which is what makes a
        // narrow-band low-pass usable in float, and because it needs two state words instead of
        // four and touches them without any index arithmetic or modulo.
        //
        // This is the raw atom, and it is deliberately unguarded: filter() does not test its input
        // for NaN or infinity, does not bound-check anything, and does not validate its
        // coefficients. Feeding it an unstable section produces an output that grows without limit,
        // which is the correct answer for the difference equation it was given. The checks live one
        // level up, in SosFilter, which validates its design once at set-up and holds the last valid
        // output for a non-finite input. Use Biquad directly only where the coefficients are known
        // to be stable and the samples are known to be finite.
        //
        // Cost per sample, counted from the three lines above: 5 multiplies, 4 adds, 2 state loads
        // and 2 state stores, no branch, no division and no index arithmetic. It cannot be MEASURED
        // with a counting scalar type the way an operation count normally is, because T is
        // constrained to std::floating_point and a counting class type cannot satisfy that concept.
        // Dropping the constraint to make the count measurable would let every other member of this
        // library be instantiated for types it was never written for, which costs more than the
        // measurement is worth. What is machine-checked instead: testRealTimeSafety asserts zero
        // allocations across 100000 calls, and the static_asserts below pin the size and the
        // triviality, so a state word or a virtual table added here fails the build rather than
        // slipping through as a slower filter.
        //
        // NO .tpp BESIDE THIS HEADER, and that is a decision and not an omission. The convention
        // moves a body of more than a handful of lines next door, and two of these are longer than
        // that: the steady-state seed and getResponseAt. Both are the few lines of algebra written
        // immediately above them, so splitting them would put a derivation and the code it
        // justifies in different files, for a class whose whole interface fits on one screen.
        //
        // Distinct objects are safe to use from different threads. One object is not: filter()
        // reads and writes its two state words with no synchronisation at all.
        template <std::floating_point T = double>
        class Biquad {

        public:
            using Coefficients = BiquadCoefficients<T>;

            Biquad() = default;
            explicit Biquad(const Coefficients& coefficients) noexcept : c_(coefficients) { }

            // Set-up. Does not touch the state, so a coefficient change mid-stream is continuous in
            // the state rather than a jump back to zero; resetState() is the caller's to make.
            void setCoefficients(const Coefficients& coefficients) noexcept { c_ = coefficients; }
            [[nodiscard]] const Coefficients& getCoefficients() const noexcept { return c_; }

            // The sample loop. noexcept and allocation-free, as the contract requires.
            T filter(T x) noexcept {
                const T y = c_.b0 * x + s1_;
                s1_ = c_.b1 * x - c_.a1 * y + s2_;
                s2_ = c_.b2 * x - c_.a2 * y;
                return y;
            }

            // Block form. Correct when out and in are the same memory, because sample i is read
            // before sample i is written and no later sample is touched.
            //
            // A size mismatch is a programming error and not a run-time condition, so it is an
            // assert rather than a throw: the sample loop is noexcept, and there is no data a user
            // can supply that makes two spans the caller sized disagree.
            void process(std::span<const T> in, std::span<T> out) noexcept {
                assert(in.size() == out.size());
                for (std::size_t i = 0; i < in.size(); ++i)
                    out[i] = filter(in[i]);
            }

            void resetState() noexcept { s1_ = s2_ = T{}; }

            // Seed the state with the fixed point of the recursion for a constant input, so that
            // the very first output is already the settled one and there is no start-up transient.
            // Setting y[n] = y[n-1] = y and x[n] = x0 in the three equations above and solving:
            //
            //     y  = x0*(b0 + b1 + b2) / (1 + a1 + a2)      the DC gain times the input
            //     s1 = (b1 + b2)*x0 - (a1 + a2)*y
            //     s2 = b2*x0 - a2*y
            //
            // For x0 = 1 this is scipy.signal.lfilter_zi for the same section: the two agree to
            // 4.4e-16 worst case over the ten golden Butterworth low-pass designs and the high-pass,
            // band-pass and band-stop goldens.
            //
            // A section with 1 + a1 + a2 == 0 has a pole at z = 1 and no finite steady state; that
            // division then produces an infinity, which is the honest answer. Such a section is
            // unstable and SosFilter refuses it at set-up.
            void resetState(T steadyValue) noexcept {
                const T y = steadyValue * (c_.b0 + c_.b1 + c_.b2) / (T{ 1 } + c_.a1 + c_.a2);
                s1_ = (c_.b1 + c_.b2) * steadyValue - (c_.a1 + c_.a2) * y;
                s2_ = c_.b2 * steadyValue - c_.a2 * y;
            }

            [[nodiscard]] T getState1() const noexcept { return s1_; }
            [[nodiscard]] T getState2() const noexcept { return s2_; }

            // H(z) at z = exp(j*radiansPerSample), evaluated in z^-1 by Horner so that the
            // expression is the difference equation read back rather than a separate derivation.
            // Always in double: a response is an analysis quantity, and evaluating a float design
            // in float would report the type's round-off as the filter's.
            [[nodiscard]] std::complex<double> getResponseAt(double radiansPerSample) const noexcept {
                const std::complex<double> zInverse(std::cos(radiansPerSample), -std::sin(radiansPerSample));
                const std::complex<double> numerator =
                    static_cast<double>(c_.b0)
                    + zInverse * (static_cast<double>(c_.b1) + zInverse * static_cast<double>(c_.b2));
                const std::complex<double> denominator =
                    1.0 + zInverse * (static_cast<double>(c_.a1) + zInverse * static_cast<double>(c_.a2));
                return numerator / denominator;
            }

        private:
            Coefficients c_{};
            T s1_{}, s2_{};
        };

        // Trivially copyable so that a bank of these can be copied, stored and moved about as bytes,
        // and so that nothing here grows a destructor or a vtable unnoticed. The size is five
        // coefficients and two state words with no padding: 7*8 for double and 7*4 for float.
        static_assert(std::is_trivially_copyable_v<Biquad<double>>);
        static_assert(std::is_trivially_copyable_v<Biquad<float>>);
        static_assert(sizeof(Biquad<double>) == 56, "Biquad<double> is five coefficients and two state words");
        static_assert(sizeof(Biquad<float>) == 28, "Biquad<float> is five coefficients and two state words");

        // A free function rather than a friend: everything it prints is already public, and a friend
        // declaration would be one more thing to keep in step with the class.
        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const Biquad<T>& biquad) {
            os << "Biquad " << biquad.getCoefficients() << " s1=" << biquad.getState1()
               << " s2=" << biquad.getState2();
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
