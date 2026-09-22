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
        // WHAT THIS IS FOR. An FIR of any length, and a hand-pasted MATLAB or scipy (b, a) pair up
        // to about order 6. That is the whole of it. Above order 6 an expanded polynomial stops
        // describing the filter it was expanded from, whatever structure runs it. To reproduce it,
        // put butterworthLowPass(8, 6, 2000) through SosFilter::toTransferFunction() and step the
        // result through this class: the output never settles at all. It wanders over [0.598,
        // 1.069] from the 500th sample on and stands at 0.897 after 200000, where sum(b)/sum(a) of
        // those same coefficients is 0.888. At order 10 it diverges -- past 1e39 by the 4000th
        // sample and NaN by the 40000th -- and scipy.signal.lfilter, which runs the same recursion,
        // does the same thing. Every figure here is identical on MSVC /O2 and GCC -O2.
        //
        // The cause is that the expanded coefficients span twenty orders of magnitude and a double
        // cannot hold their differences, so HOW FAR a given expansion wanders is a property of the
        // rounding of its own coefficients and not of the design alone: the pre-1.0 identical-
        // section cascade of the same order and cutoff, rtb::Filter::butter(8, 6, 2000), expands to
        // a different polynomial and wanders over [1.010, 1.220] instead, standing at 1.109 after
        // 200000 against its own sum(b)/sum(a) of 1.089. A design of that order must be DESIGNED as
        // second-order sections and run through SosFilter, where every coefficient is of order one
        // and that same order-8 design settles to within 1.6e-13 of 1.00.
        //
        // AND WHY USER COEFFICIENTS ARE NEVER CONVERTED INTO SECTIONS HERE. Turning (b, a) into
        // sections needs the roots of both polynomials, and root-finding an expanded high-order
        // polynomial is the same ill-conditioning arriving through a different door: numpy.roots on
        // the order-8 denominator above reports a maximum pole radius of 1.0029, where the exact
        // value of that same double-precision polynomial in 60-digit arithmetic is 0.9957 and the
        // sections' own poles are at 0.99633. It calls a stable filter unstable. What the caller
        // hands in is run as it was handed in, and this header says plainly where that stops
        // working, rather than converting it and losing accuracy the caller cannot see.
        //
        // AND STABILITY IS THE CALLER'S. A (b, a) with a pole outside the unit circle is accepted
        // and runs away: b = {1}, a = {1, -2} is a pole at z = 2 and its step response reaches 1023
        // by the tenth sample. SosFilter refuses an unstable section by the Jury condition because a
        // second-order section's poles are two coefficients away; here the poles are exactly the
        // roots this class will not compute, for the reason above, so what arrives is what runs.
        //
        // REAL COEFFICIENTS ONLY. Run-time filtering in this library is real-valued: b and a are
        // extracted from the TransferFunction as real numbers and the recursion never touches a
        // complex one. A coefficient stored as a std::complex with a zero imaginary part IS real,
        // which is the case that matters -- a consumer that builds its polynomials from
        // std::vector<std::complex<double>> holding real-valued literals keeps working. A
        // coefficient with a genuinely non-zero imaginary part is rejected at set-up, naming the
        // index and the value, rather than being silently truncated to its real part.
        //
        // WHY DF2T AND NOT THE DIRECT FORM I THIS REPLACES. Two state words for the whole filter
        // order instead of two circular buffers, no modulo, no sample counter and no bounds-checked
        // element access in the sample loop, and accumulators that sit at the scale of the output
        // rather than of an intermediate. Measured against scipy.signal.lfilter, which runs the
        // same recursion, the agreement over the golden cases is bit-for-bit. The accumulation
        // order of the middle line above is scipy's, deliberately, and not the algebraically
        // equivalent b[k+1]*x - a[k+1]*y + s[k+1]: the two differ by 5.4e-6 on the 6th-order 50 Hz
        // notch at 10240 Hz, and against 60-digit arithmetic the order written here is the more
        // accurate of the two on that case as well as the one that reproduces lfilter exactly.
        //
        // SET-UP THROWS, THE SAMPLE LOOP DOES NOT. The constructor and setTransferFunction validate
        // and throw std::invalid_argument naming the value that is wrong. After that filter,
        // resetState and every observer are noexcept and allocate nothing. pass() is the exception
        // and says so: it allocates its result.
        //
        // NON-FINITE INPUT POLICY, as in SosFilter. A NaN or an infinity in a recursive filter is
        // permanent -- it enters the state and every later output is NaN -- so filter() tests each
        // input sample, and for a non-finite one returns the last valid output and leaves the state
        // completely untouched. isLastInputFinite() describes THE LAST SAMPLE OFFERED and nothing
        // else, so after a block it is a statement about that block's final sample only.
        //
        // Distinct objects are safe to use from different threads. One object is not.
        template <std::floating_point T = double>
        class DirectFormFilter {

        public:
            // A default-constructed filter is the identity: b = {1}, a = {1} and no state at all. It
            // is there so that a filter can be a member of something built before its design is
            // known, which is how most surveyed consumers use it; setTransferFunction is what makes
            // it a filter.
            DirectFormFilter() = default;
            explicit DirectFormFilter(const TransferFunction<T>& tf);

            // Set-up. Allocates, validates and throws; never call it from a sample loop. Resets the
            // state, because the old state belongs to the old design.
            void setTransferFunction(const TransferFunction<T>& tf);

            // The design as it was handed in: what operator<< prints, and what a caller reads back
            // to see what it asked for.
            [[nodiscard]] const TransferFunction<T>& getTransferFunction() const noexcept { return tf_; }
            // The coefficients the recursion actually runs: real, divided through by a[0], and both
            // zero-padded to the same length so that one loop indexes both.
            [[nodiscard]] const std::vector<T>& getNumeratorCoefficients() const noexcept { return b_; }
            [[nodiscard]] const std::vector<T>& getDenominatorCoefficients() const noexcept { return a_; }
            // max(numerator size, denominator size) - 1, which is also the number of state words.
            // Zero for a pure gain -- and the sizes are the ones Polynomial holds, which are the
            // caller's with the trailing zeros trimmed off, so b = {0.5, 0, 0} over a = {1} is a
            // pure gain and reports 0 rather than 2.
            [[nodiscard]] std::size_t getOrder() const noexcept { return s_.size(); }
            // The state words, for diagnostics and for the assertions about a seeding. Const, so a
            // caller cannot reach in and write one behind the filter's back.
            [[nodiscard]] const std::vector<T>& getState() const noexcept { return s_; }

            // The sample loop. noexcept and allocation-free.
            T filter(T x) noexcept;

            // Block forms. They do NOT reset the state, so filtering a long signal in blocks is the
            // same as filtering it in one call, and they are correct when out and in are the same
            // memory. A size mismatch is a programming error and not a run-time condition: assert in
            // debug, undefined otherwise, because the sample loop is noexcept and no data a user can
            // supply makes two spans the caller sized disagree. Each sample goes through filter(),
            // so the non-finite hold applies per sample.
            void process(std::span<const T> in, std::span<T> out) noexcept;
            void process(std::span<T> samples) noexcept;

            void resetState() noexcept;

            // Seed the state with the fixed point of the recursion for a constant input, so that the
            // very first output is already the settled one and there is no start-up transient at
            // all. Setting y[n] = y[n-1] = ... = y and x[n] = x0 in the three equations at the top
            // and solving downwards:
            //
            //     y    = x0 * sum(b) / sum(a)          the DC gain times the input
            //     s[k] = sum over j > k of (b[j]*x0 - a[j]*y)
            //
            // For x0 = 1 this is scipy.signal.lfilter_zi for the same coefficients, BIT FOR BIT:
            // measured 0 on every golden design that has a state -- the order-2 and order-4
            // Butterworths, the 20-tap moving average and the ill-conditioned 6th-order notch --
            // against a closed form where scipy solves a linear system instead. The single-tap FIR
            // has no state at all, and neither has lfilter_zi for it.
            //
            // A seed that cannot be used resets to rest instead, because it would go straight into
            // the recursion and there is no guard downstream that would catch it. That covers a
            // NON-FINITE steadyValue -- which is what makes pass(values, SteadyState) safe when the
            // first sample of a recording is a sensor dropout -- and a filter whose sum(a) is zero,
            // which has a pole at z = 1 and no finite steady state to seed with.
            void resetState(T steadyValue) noexcept;

            // Offline convenience: reset, filter the whole signal, return it. Allocates, so it is
            // not part of the real-time contract.
            //
            // The default is a ZERO state, and it stays the default. Seeding from the first sample
            // is almost always the better answer for a recording -- it removes a transient that is
            // 281 N wide on a 700 N force plate -- but changing the default silently would move the
            // first hundred samples of every result every surveyed consumer has ever produced. The
            // choice is the caller's, and it has to be written down.
            //
            // SteadyState seeds from values.front(). When that sample is not finite the seeding is
            // skipped and the pass starts from rest.
            [[nodiscard]] std::vector<T> pass(const std::vector<T>& values,
                                              InitialState initialState = InitialState::Zero);

            // False when the last sample offered to filter() was a NaN or an infinity, true again
            // after the next finite sample. Reset by resetState() and by setTransferFunction.
            [[nodiscard]] bool isLastInputFinite() const noexcept { return lastInputFinite_; }

        private:
            // No {} on this one: TransferFunction has a default constructor of its own, which builds
            // the identity b = {1} over a = {1}, so the braces would ask for the same thing twice.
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
    // repeated here; declaring names inside the namespace is not a use of it, so our own headers do
    // not warn.
    //
    // An alias template rather than a using-declaration, because the class itself was renamed. It
    // carries the same default argument as the class, so rtb::Filter::Filter<> keeps meaning
    // rtb::Filter::Filter<double>; the attribute is not repeated on it, because the namespace
    // already carries one and two attributes on one name is two diagnostics for one mistake.
    //
    // What an alias template cannot do, and what none of the surveyed call sites does: be explicitly
    // or partially specialised, appear in an elaborated-type-specifier ("class Filter<double> f;"),
    // or be the injected-class-name inside its own definition. Everything the survey shows -- a
    // declaration, construction from a TransferFunction, a vector element type, a deduced function
    // parameter -- an alias template does.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {
        template <std::floating_point T = double>
        using Filter = filter::DirectFormFilter<T>;
    }// namespace Filter
}// namespace rtb

// The definitions. They sit in a .tpp so that this header stays the interface; it is included
// here, inside the guard, because a class template has no separate translation unit.
#include "DirectFormFilter.tpp"

#endif
