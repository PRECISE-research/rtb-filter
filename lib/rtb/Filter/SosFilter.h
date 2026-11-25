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

#ifndef rtb_Filter_SosFilter_h
#define rtb_Filter_SosFilter_h

#include <complex>
#include <concepts>
#include <cstddef>
#include <ostream>
#include <span>
#include <vector>

#include "Biquad.h"
#include "Sample.h"
#include "TransferFunction.h"
#include "Types.h"

namespace rtb {
    namespace filter {

        // A cascade of second-order sections: the run-time filter for every design in this library.
        //
        // WHY A CASCADE AND NOT ONE POLYNOMIAL: the expanded coefficients span twenty orders of
        // magnitude and a double cannot hold their differences. Measured on a 6 Hz Butterworth at
        // 2000 Hz, the expanded order-8 form wanders over [0.598, 1.069] from the 500th sample on
        // and the order-10 one diverges to NaN, where both settle to 1e-13 in sections.
        //
        // The constructor and setParameters validate the design and throw std::invalid_argument
        // naming the value that is wrong. After that, filter, process, resetState and every
        // observer are noexcept and allocate nothing; pass() and filtfilt() allocate.
        //
        // NON-FINITE INPUT POLICY: for a NaN or an infinity, filter() and process() return the last
        // valid output and leave the state completely untouched. Biquad, the raw atom, does NOT
        // check: the test is one comparison per sample rather than one per section.
        //
        // AT torch::Tensor (TensorSample.h) the policy applies per element, the sample loop throws and
        // allocates, and nothing writes a tensor in place: the state advances by replacing handles,
        // which autograd needs, and which makes a copy of a filter a snapshot of it. The tensor
        // filter() returns is the held output itself: clone it before writing to it in place.
        //
        // Distinct objects are safe to use from different threads. One object is not.
        template <Sample T = double>
        class SosFilter {

        public:
            using Parameters = SosParameters<T>;

            // A default-constructed filter holds no sections and passes its input through.
            SosFilter() = default;
            explicit SosFilter(const Parameters& parameters);

            // Allocates, validates and throws; never call it from a sample loop. Resets the state,
            // because the old state belongs to the old design.
            void setParameters(const Parameters& parameters);
            [[nodiscard]] const Parameters& getParameters() const noexcept { return p_; }
            [[nodiscard]] std::size_t getSectionCount() const noexcept { return sections_.size(); }
            [[nodiscard]] double getSampleRateHz() const noexcept { return p_.sampleRateHz; }
            // Const, so a caller cannot change a coefficient behind setParameters' validation.
            [[nodiscard]] const std::vector<Biquad<T>>& getSections() const noexcept { return sections_; }

            T filter(T x) noexcept(std::floating_point<T>);

            // They do NOT reset the state, so filtering a long signal in blocks is the same as
            // filtering it in one call, and they are correct when out and in are the same memory.
            // A size mismatch is a programming error: assert in debug, undefined otherwise.
            void process(std::span<const T> in, std::span<T> out) noexcept(std::floating_point<T>);
            void process(std::span<T> samples) noexcept(std::floating_point<T>);

            void resetState() noexcept;

            // Seed every section with the state it would have settled into for a constant input of
            // steadyValue. The seeding is CHAINED -- section k from the steady OUTPUT of k-1, which
            // is what it sees -- as scipy.signal.sosfilt_zi chains, to 4.4e-16 across the goldens.
            // A NON-FINITE steadyValue resets to rest, because a seed goes straight into the state.
            void resetState(T steadyValue) noexcept(std::floating_point<T>);

            // Offline convenience: reset, filter the whole signal, return it. The default zero
            // state is what a streaming filter does, so pass() and a live loop agree sample for
            // sample; SteadyState seeds from values.front(), or rests when it is not finite.
            [[nodiscard]] std::vector<T> pass(const std::vector<T>& values,
                                              InitialState initialState = InitialState::Zero);

            // Zero-lag offline filtering: forwards, then backwards, so the two phase responses
            // cancel exactly. It is not causal, and the magnitude is applied twice -- a design
            // asked for -3 dB at fc is -6 dB there, which multiPassCutoffCorrection is for.
            //
            // scipy.signal.sosfiltfilt, formula for formula, to a worst 3.7e-10 absolute over the
            // six golden designs. padLength 0 asks for scipy's own default,
            // 3*(2*sections + 1 - min(#{b2 == 0}, #{a2 == 0})); PadMode::None is padtype=None and
            // forces padLength to 0. Only a longer pad improves the ends: through a 6 Hz order-4
            // low-pass at 1000 Hz a ramp spanning 0 to 19.99 comes back with a worst error of 0.54
            // at the default, 1.7e-4 at 500 and 1.1e-7 at 1000, while a constant is exact at any.
            //
            // ONE PLACE WHERE THIS IS NOT scipy: every pass goes through filter(), which holds its
            // last valid output for a non-finite sample, where scipy.sosfiltfilt returns all NaN.
            //
            // const, and it works on a scratch copy, so it does not disturb a live stream. Throws
            // std::invalid_argument naming padLength when the signal is not longer than the pad.
            [[nodiscard]] std::vector<T> filtfilt(const std::vector<T>& values,
                                                  PadMode padMode = PadMode::Odd,
                                                  std::size_t padLength = 0) const;

            // The pad length filtfilt() uses when it is given 0, for a caller deciding whether its
            // recording is long enough before it calls. A filter with no sections answers 0.
            [[nodiscard]] std::size_t getDefaultPadLength() const noexcept(std::floating_point<T>);

            // False when the last sample offered was a NaN or an infinity, true again after the
            // next finite one. It says nothing about the samples before the last one.
            [[nodiscard]] bool isLastInputFinite() const noexcept { return lastInputFinite_; }

            // H(z) at z = exp(j*radiansPerSample): the product of the section responses. Always
            // evaluated in double, whatever the sample type.
            [[nodiscard]] std::complex<double> getResponseAt(double radiansPerSample) const noexcept
                requires std::floating_point<T>;

            // The cascade expanded into one numerator and one denominator, FOR ANALYSIS ONLY.
            // NEVER FILTER WITH THE RESULT: it is the expansion described at the top of this file,
            // and at order 8 it reads 0.897 after 200000 samples of a unit step.
            //
            // auto, which is TransferFunction<T>: a trailing requires-clause does not keep a declared
            // return type from being formed when the class is, and TransferFunction<torch::Tensor>,
            // with the tensor of TensorSample.h, fails its own constraint.
            [[nodiscard]] auto toTransferFunction() const requires std::floating_point<T>;

            // Default false: every input-to-output path at a lag of one sample or more runs through
            // the state. True detaches each committed state and the held output; what filter()
            // returns stays live.
            void setTruncateStateGradient(bool truncate) noexcept requires (!std::floating_point<T>) {
                truncateStateGradient_ = truncate;
            }
            [[nodiscard]] bool getTruncateStateGradient() const noexcept requires (!std::floating_point<T>) {
                return truncateStateGradient_;
            }
            // Cuts the gradient at the state and the held output now; the values do not change.
            void detachState() requires (!std::floating_point<T>);

        private:
            Parameters p_{};
            std::vector<Biquad<T>> sections_;
            T lastOutput_{};
            bool lastInputFinite_{ true };
            bool truncateStateGradient_{ false };
        };

        template <Sample T>
        std::ostream& operator<<(std::ostream& os, const SosFilter<T>& filter);
    }// namespace filter
}// namespace rtb

#include "SosFilter.tpp"

#endif
