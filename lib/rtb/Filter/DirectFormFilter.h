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

#ifndef rtb_Filter_DirectFormFilter_h
#define rtb_Filter_DirectFormFilter_h

#include <concepts>
#include <cstddef>
#include <ostream>
#include <span>
#include <vector>

#include "DeprecatedNamespace.h"
#include "TransferFunction.h"
#include "Types.h"

namespace rtb {
    namespace filter {

        // One numerator and one denominator, run in direct form II transposed:
        //
        //     y[n]   = b[0]*x[n] + s[0]
        //     s[k]   = b[k+1]*x[n] + s[k+1] - a[k+1]*y[n]      for k = 0 .. N-2
        //     s[N-1] = b[N]*x[n] - a[N]*y[n]                   with N the order
        //
        // FOR an FIR of any length, and a hand-pasted MATLAB or scipy (b, a) pair up to about
        // order 6: above that an expanded polynomial stops describing the filter it was expanded
        // from, because its coefficients span twenty orders of magnitude. Measured on
        // butterworthLowPass(8, 6, 2000) through SosFilter::toTransferFunction(), the output
        // wanders over [0.598, 1.069] from the 500th sample on instead of settling, and at order 10
        // it diverges to NaN, exactly as scipy.signal.lfilter does. Design at that order AS
        // second-order sections and run them through SosFilter.
        //
        // User coefficients are never converted into sections here, because that needs the roots of
        // both polynomials, and root-finding an expanded high-order polynomial is the same
        // ill-conditioning by another door: numpy.roots on that order-8 denominator reports a
        // maximum pole radius of 1.0029 where the exact value is 0.9957. So STABILITY IS THE
        // CALLER'S: a (b, a) with a pole outside the unit circle is accepted and runs away.
        //
        // REAL COEFFICIENTS ONLY: a coefficient stored as a std::complex with a zero imaginary part
        // IS real, and one with a genuinely non-zero imaginary part is rejected at set-up.
        //
        // The accumulation order of the middle line above is scipy.signal.lfilter's, deliberately,
        // and not b[k+1]*x - a[k+1]*y + s[k+1]: the two differ by 5.4e-6 on the 6th-order 50 Hz
        // notch at 10240 Hz, and against 60-digit arithmetic this one is the more accurate.
        //
        // The constructor and setTransferFunction validate and throw std::invalid_argument naming
        // the value that is wrong. After that filter, resetState and every observer are noexcept
        // and allocate nothing; pass() allocates its result.
        //
        // NON-FINITE INPUT POLICY, as in SosFilter: filter() returns the last valid output for a
        // NaN or an infinity and leaves the state completely untouched.
        //
        // Distinct objects are safe to use from different threads. One object is not.
        template <std::floating_point T = double>
        class DirectFormFilter {

        public:
            // A default-constructed filter is the identity: b = {1}, a = {1} and no state at all.
            // A moved-from one has no coefficients either, and filter() returns its input unchanged.
            DirectFormFilter() = default;
            explicit DirectFormFilter(const TransferFunction<T>& tf);

            // Allocates, validates and throws; never call it from a sample loop. Resets the state,
            // because the old state belongs to the old design.
            void setTransferFunction(const TransferFunction<T>& tf);

            [[nodiscard]] const TransferFunction<T>& getTransferFunction() const noexcept { return tf_; }
            // The coefficients the recursion actually runs: real, divided through by a[0], and both
            // zero-padded to the same length so that one loop indexes both.
            [[nodiscard]] const std::vector<T>& getNumeratorCoefficients() const noexcept { return b_; }
            [[nodiscard]] const std::vector<T>& getDenominatorCoefficients() const noexcept { return a_; }
            // max(numerator size, denominator size) - 1, which is also the number of state words.
            // The sizes are Polynomial's, trailing zeros trimmed, so b = {0.5, 0, 0} reports 0.
            [[nodiscard]] std::size_t getOrder() const noexcept { return s_.size(); }
            // Const, so a caller cannot write a state word behind the filter's back.
            [[nodiscard]] const std::vector<T>& getState() const noexcept { return s_; }

            T filter(T x) noexcept;

            // They do NOT reset the state, so filtering a long signal in blocks is the same as
            // filtering it in one call, and they are correct when out and in are the same memory.
            // A size mismatch is a programming error: assert in debug, undefined otherwise.
            void process(std::span<const T> in, std::span<T> out) noexcept;
            void process(std::span<T> samples) noexcept;

            void resetState() noexcept;

            // Seed the state with the fixed point of the recursion for a constant input, so that
            // the very first output is already the settled one. For x0 = 1 this is the state
            // scipy.signal.lfilter_zi computes; the tests check the settled output, not its bits. A seed
            // that cannot be used resets to rest, because it would go straight into the recursion:
            // that covers a NON-FINITE steadyValue and a filter whose sum(a) is zero.
            void resetState(T steadyValue) noexcept;

            // Offline convenience: reset, filter the whole signal, return it. Allocates. The ZERO
            // state stays the default, because changing it would move the first hundred samples of
            // every result already produced. SteadyState seeds from values.front(), or rests.
            [[nodiscard]] std::vector<T> pass(const std::vector<T>& values,
                                              InitialState initialState = InitialState::Zero);

            // False when the last sample offered to filter() was a NaN or an infinity, true again
            // after the next finite sample. Reset by resetState() and by setTransferFunction.
            [[nodiscard]] bool isLastInputFinite() const noexcept { return lastInputFinite_; }

        private:
            // No {}: TransferFunction default-constructs to the identity b = {1} over a = {1}.
            TransferFunction<T> tf_;
            std::vector<T> b_{ T{ 1 } }, a_{ T{ 1 } };
            std::vector<T> s_;
            T lastOutput_{};
            bool lastInputFinite_{ true };
        };

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const DirectFormFilter<T>& filter);
    }// namespace filter

    // The pre-1.0 spelling of the name above. DeprecatedNamespace.h says why the attribute is
    // repeated on every reopening.
    //
    // An alias template rather than a using-declaration, because the class itself was renamed. It
    // carries the same default argument, so rtb::Filter::Filter<> still means
    // rtb::Filter::Filter<double>, and it cannot be specialised or elaborated -- no call site does.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {
        template <std::floating_point T = double>
        using Filter = filter::DirectFormFilter<T>;
    }// namespace Filter
}// namespace rtb

#include "DirectFormFilter.tpp"

#endif
