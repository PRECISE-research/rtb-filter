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

#ifndef rtb_Filter_SosFilter_h
#define rtb_Filter_SosFilter_h

#include <complex>
#include <concepts>
#include <cstddef>
#include <ostream>
#include <span>
#include <vector>

#include "Biquad.h"
#include "TransferFunction.h"
#include "Types.h"

namespace rtb {
    namespace filter {

        // A cascade of second-order sections: the run-time filter for every design in this library.
        //
        // WHY A CASCADE AND NOT ONE POLYNOMIAL. Expanding an Nth-order design into a single
        // numerator and denominator and running it in one direct form loses the design. Measured on
        // a 6 Hz Butterworth low-pass at 2000 Hz put through toTransferFunction() and stepped
        // through DirectFormFilter, identical on MSVC /O2 and GCC -O2: at order 6 the DC gain is
        // 1.000030, wrong by 3.0e-5; at order 8 the step response stops settling at all, wandering
        // over [0.598, 1.069] from the 500th sample on and standing at 0.897 after 200000, where
        // sum(b)/sum(a) of the same coefficients is 0.888; and at order 10 the recursion diverges,
        // past 1e39 by the 4000th sample and NaN by the 40000th. The coefficients of the expanded
        // polynomial span twenty orders of magnitude, a double cannot hold their differences, and
        // how far one expansion wanders is a property of the rounding of its own coefficients
        // rather than of the design alone. In sections, each denominator is 1 + a1 z^-1 + a2 z^-2
        // with both coefficients of order one, and the same order-10 design settles on 1.0 to
        // 8.0e-13, the order-8 one to 1.6e-13.
        //
        // SET-UP THROWS, THE SAMPLE LOOP DOES NOT. The constructor and setParameters validate the
        // whole design and throw std::invalid_argument naming the value that is wrong. After that,
        // filter, process, resetState and every observer are noexcept and allocate nothing, so the
        // filter can be called from a control or audio thread. pass() is the exception and says so:
        // it allocates its result.
        //
        // NON-FINITE INPUT POLICY. A NaN or an infinity in a recursive filter is permanent: it
        // enters the state and every subsequent output is NaN, so one dropout from a sensor
        // destroys the rest of the recording. filter() and process() therefore test each input
        // sample, and for a non-finite one they return the last valid output and leave the state
        // completely untouched. The stream continues from where it was: the samples after the bad
        // one are exactly the samples they would have been if the bad one had never been offered.
        // This is a hold, not an interpolation, and it is not a substitute for cleaning the data --
        // what it buys is that the damage is confined to the samples that were actually bad.
        //
        // isLastInputFinite() describes THE LAST SAMPLE OFFERED and nothing else. It is not a
        // per-call verdict: after a process() over a block that contained a dropout but ended on a
        // good sample it is true again, because the last sample was good. A caller that has to know
        // whether a whole block was clean tests the block, or drives the filter one sample at a
        // time. The flag is deliberately not a counter: a counter is state the sample loop would
        // have to maintain for a question almost no caller asks.
        //
        // Biquad, the raw atom this is built from, does NOT check. The test is one comparison per
        // sample against a cascade of five multiplies and four adds per section, and putting it in
        // the atom would pay for it once per section instead of once per sample.
        //
        // Distinct objects are safe to use from different threads. One object is not.
        template <std::floating_point T = double>
        class SosFilter {

        public:
            using Parameters = SosParameters<T>;

            // A default-constructed filter holds no sections and passes its input through
            // unchanged. It is there so that a filter can be a member of something that is built
            // before its design is known; setParameters is what makes it a filter.
            SosFilter() = default;
            explicit SosFilter(const Parameters& parameters);

            // Set-up. Allocates, validates and throws; never call it from a sample loop. Resets
            // the state, because the old state belongs to the old design.
            void setParameters(const Parameters& parameters);
            [[nodiscard]] const Parameters& getParameters() const noexcept { return p_; }
            [[nodiscard]] std::size_t getSectionCount() const noexcept { return sections_.size(); }
            [[nodiscard]] double getSampleRateHz() const noexcept { return p_.sampleRateHz; }
            // The sections with their live state, for diagnostics: what operator<< prints and what
            // a test asserting on the seeding reads. Const, so a caller cannot reach in and change
            // a coefficient behind setParameters' validation.
            [[nodiscard]] const std::vector<Biquad<T>>& getSections() const noexcept { return sections_; }

            // The sample loop. noexcept and allocation-free.
            T filter(T x) noexcept;

            // Block forms. They do NOT reset the state, so filtering a long signal in blocks is the
            // same as filtering it in one call, and they are correct when out and in are the same
            // memory. A size mismatch is a programming error, not a run-time condition: assert in
            // debug, undefined otherwise. Each sample goes through filter(), so the non-finite hold
            // applies per sample -- but isLastInputFinite() afterwards describes only the block's
            // last sample, as it says above.
            void process(std::span<const T> in, std::span<T> out) noexcept;
            void process(std::span<T> samples) noexcept;

            void resetState() noexcept;

            // Seed every section with the state it would have settled into for a constant input of
            // steadyValue, so that the first output is already settled. The seeding is CHAINED:
            // section k is seeded with the steady OUTPUT of section k-1, not with steadyValue,
            // because that is what section k actually sees. Seeding every section with the same
            // value would be right only for a cascade whose sections each have unit DC gain, which
            // no Butterworth above order 2 has. Verified against scipy.signal.sosfilt_zi, which
            // chains the same way: the two agree to 4.4e-16 across the golden designs.
            //
            // A NON-FINITE steadyValue resets to rest instead of seeding, because the seed goes
            // straight into the recursion and there is no guard downstream that would catch it.
            // The seed is otherwise the cascade's DC gain times steadyValue, and so is as large as
            // the design makes it: a1 = -1.9999999998 with a2 = 0.9999999999 passes the stability
            // check, and resetState(1) then seeds a state of 1e10. That is the arithmetic being
            // right about a design that is not.
            void resetState(T steadyValue) noexcept;

            // Offline convenience: reset, filter the whole signal, return it. Allocates, so it is
            // not part of the real-time contract. The default is a zero state because that is what
            // a streaming filter does, so pass() and a live loop agree sample for sample.
            //
            // SteadyState seeds from values.front(). When that sample is not finite the seeding is
            // skipped and the pass starts from rest -- a recording whose first sample is a dropout
            // is exactly the recording this option is reached for.
            [[nodiscard]] std::vector<T> pass(const std::vector<T>& values,
                                              InitialState initialState = InitialState::Zero);

            // Zero-lag offline filtering: filter the signal forwards, then backwards, so the two
            // phase responses cancel exactly and the result has no phase distortion at all. The
            // price is that it is not causal and so cannot be streamed, and that the magnitude is
            // applied twice -- a design asked for -3 dB at fc is -6 dB there after a filtfilt, which
            // is what multiPassCutoffCorrection is for.
            //
            // This is scipy.signal.sosfiltfilt, formula for formula: the signal is extended by
            // padLength samples at each end, each pass is seeded with the steady state for the first
            // sample it sees, and the padding is stripped at the end. padLength 0 asks for scipy's
            // own default, 3*(2*sections + 1 - min(#{b2 == 0}, #{a2 == 0})): three times the number
            // of taps the cascade has, which is scipy's rule of thumb and not a bound on anything --
            // see what it does and does not buy, below. Measured against sosfiltfilt over the six
            // golden designs and four signals: worst 3.7e-10 absolute, on a 700 N constant, which is
            // 5.2e-13 of the signal.
            //
            // WHAT THE PADDING DOES AND DOES NOT BUY, because the default oversells itself. The
            // padding is what stops the filter seeing a step at each end of the signal, and Odd
            // padding -- reflecting the signal through its own end point -- is the only mode that
            // continues a TREND across the boundary rather than folding it back. Even so, on a 6 Hz
            // order-4 low-pass at 1000 Hz a ramp comes back with a worst error of 0.54 in a signal
            // that spans 0 to 19.99, which is 2.7 per cent, and the way to improve that is a longer
            // pad and nothing else: 100 gives 4.5e-2, 500 gives 1.7e-4 and 1000 gives 1.1e-7. Those
            // are scipy's numbers as much as ours. A CONSTANT input is exact at any pad length,
            // because the steady-state seeding is exact for a constant.
            //
            // ONE PLACE WHERE THIS IS NOT scipy: a non-finite sample inside the signal. Every pass
            // goes through filter(), which holds its last valid output for one, so a NaN at index 50
            // of a 100-sample constant leaves every sample of the result finite here, where
            // scipy.sosfiltfilt returns all NaN. That is the non-finite policy above applied in both
            // passes, and it is worth saying because "formula for formula" invites a literal reading.
            //
            // PadMode::None is scipy's padtype=None and forces padLength to 0 whatever is asked for,
            // which is scipy's behaviour and not a simplification: with no padding there is nothing
            // for a pad length to describe.
            //
            // const, and it works on a scratch copy of the sections, so calling it on a filter that
            // is in the middle of a live stream does not disturb that stream by a single bit. It
            // allocates -- several times the length of the signal -- and is not part of the
            // real-time contract.
            //
            // Throws std::invalid_argument when the signal is not longer than the pad length,
            // naming padLength, which is scipy's rule as well: a pad taken from a signal shorter
            // than the pad is not an extrapolation of anything.
            [[nodiscard]] std::vector<T> filtfilt(const std::vector<T>& values,
                                                  PadMode padMode = PadMode::Odd,
                                                  std::size_t padLength = 0) const;

            // The pad length filtfilt() uses when it is given 0: scipy's
            // 3*(2*sections + 1 - min(#{b2 == 0}, #{a2 == 0})). Public because a caller that has to
            // decide whether its recording is long enough needs the number before it calls. A filter
            // with no sections answers 0, because it has no design to pad for and filtfilt refuses
            // it whatever the length of the signal.
            [[nodiscard]] std::size_t getDefaultPadLength() const noexcept;

            // False when the last sample offered to filter() or process() was a NaN or an
            // infinity, true again after the next finite sample. Reset by both resetState overloads
            // and by setParameters. It says nothing about the samples before the last one, so after
            // a block it is a statement about that block's final sample only.
            [[nodiscard]] bool isLastInputFinite() const noexcept { return lastInputFinite_; }

            // H(z) at z = exp(j*radiansPerSample): the product of the section responses, which is
            // what a cascade is. Always evaluated in double, whatever the sample type.
            [[nodiscard]] std::complex<double> getResponseAt(double radiansPerSample) const noexcept;

            // The cascade expanded into one numerator and one denominator, FOR ANALYSIS ONLY --
            // printing coefficients, handing them to MATLAB, comparing against a published design.
            //
            // NEVER FILTER WITH THE RESULT. Expanding the cascade is exactly the operation
            // described at the top of this file: the coefficients it produces are correct to the
            // digits a double has, and those digits are not enough to run the recursion. At order 8
            // a 6 Hz design at 2000 Hz run from these coefficients never settles at all -- a unit
            // step reads 1.069 after 500 samples and 0.897 after 200000 -- and at order 10 it
            // diverges. Filter with this object instead.
            [[nodiscard]] TransferFunction<T> toTransferFunction() const;

        private:
            Parameters p_{};
            std::vector<Biquad<T>> sections_;
            T lastOutput_{};
            bool lastInputFinite_{ true };
        };

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const SosFilter<T>& filter);
    }// namespace filter
}// namespace rtb

// The definitions. They sit in a .tpp so that this header stays the interface; it is included
// here, inside the guard, because a class template has no separate translation unit.
#include "SosFilter.tpp"

#endif
