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

#ifndef rtb_Filter_CombFilter_h
#define rtb_Filter_CombFilter_h

#include <complex>
#include <concepts>
#include <cstddef>
#include <ostream>
#include <span>
#include <vector>

namespace rtb {
    namespace filter {

        // A comb filter: one delay line of D samples, and therefore one feature -- a null or a
        // peak -- at DC and at every multiple of fs/D up to Nyquist, all for the cost of a single
        // biquad. doc/theory.md has the four transfer functions, the stability bound 0 <= r < 1 and
        // the notch-width formula with its accuracy.
        //
        // INTEGER DELAY ONLY: D = fs/f0 must be a whole number and setParameters throws when it is
        // not; harmonicNotchBank() takes any fixed fundamental and AdaptiveLineCanceller() a
        // drifting one.
        //
        // BOTH NOTCHING FORMS HAVE AN EXACT ZERO AT DC, so they remove the mean and are the wrong
        // tool for a force plate trace or a joint angle, whose absolute level is the measurement.
        //
        // The constructors and setParameters validate, allocate the delay line and throw
        // std::invalid_argument. After that filter, process, resetState and every observer are
        // noexcept and allocate nothing.
        //
        // A non-finite sample is held -- the last valid output is returned and the state left
        // untouched -- because a NaN in a feedback comb's delay line is fed back and never leaves.
        // isLastInputFinite() describes THE LAST SAMPLE OFFERED and nothing else.
        //
        // Distinct objects are safe to use from different threads. One object is not.
        template <std::floating_point T = double>
        class CombFilter {

        public:
            // Nested because rtb::filter::Response already names a Butterworth design's shapes.
            enum class Response { Notching, Peaking };
            enum class Form { Feedforward, Feedback };

            struct Parameters {
                double fundamentalHz{ 50.0 };
                double sampleRateHz{ 2000.0 };
                Response response{ Response::Notching };
                Form form{ Form::Feedback };
                // r. Ignored by Form::Feedforward but validated for both forms, so that switching
                // the form on a Parameters carried around does not suddenly reject it.
                double feedback{ 0.98 };
                // An ABSOLUTE tolerance on sampleRateHz/fundamentalHz; the default admits the
                // rounding of an exact ratio written as a decimal and nothing else.
                double integerDelayTolerance{ 1e-9 };
            };

            // NOT "= default": there is no delay length that means "not a comb yet", so this builds
            // the default Parameters and the class has no state in which filter() is unusable,
            // other than moved-from: an object that has been moved from must be assigned to or
            // given setParameters() before it filters again.
            CombFilter();
            explicit CombFilter(const Parameters& parameters);

            // Set-up. Validates, allocates the delay line and throws; never call it from a sample
            // loop. Resets the state, because the old delay line belongs to the old design.
            void setParameters(const Parameters& parameters);
            [[nodiscard]] const Parameters& getParameters() const noexcept { return p_; }
            [[nodiscard]] std::size_t getDelaySamples() const noexcept { return delayX_.size(); }
            [[nodiscard]] double getSampleRateHz() const noexcept { return p_.sampleRateHz; }

            // The -3 dB width of ONE comb feature: (1-r)*f0/pi for Form::Feedback and exactly f0/2
            // for Form::Feedforward. This and getPoleRadius() describe the DESIGN, so they are
            // computed in double from Parameters and not from the coefficients the recursion runs
            // on, which for CombFilter<float> are that design narrowed to float.
            [[nodiscard]] double getNotchBandwidthHz() const noexcept { return bandwidthHz_; }

            // r^(1/D); 0 for Form::Feedforward, which has no poles. Never above 1, and for 1 - r
            // below about D*eps it rounds up to exactly 1: the pole is still inside, and 1 - r is
            // the quantity that carries the precision there.
            [[nodiscard]] double getPoleRadius() const noexcept;

            T filter(T x) noexcept;

            // They do NOT reset the state, so filtering a long signal in blocks is the same as
            // filtering it in one call, and they are correct when out and in are the same memory.
            // A size mismatch is a programming error: assert in debug, undefined otherwise.
            void process(std::span<const T> in, std::span<T> out) noexcept;
            void process(std::span<T> samples) noexcept;

            void resetState() noexcept;

            // Seed the delay line with the state a constant input of steadyValue would have settled
            // into, so that there is no start-up transient: without it the first D samples of a
            // 700 N force trace come out of a notching comb as 700 N and then decay. A NON-FINITE
            // steadyValue resets to rest instead, since the seed goes straight into the recursion
            // and isLastInputFinite() would go on reporting true.
            void resetState(T steadyValue) noexcept;

            // Describes THE LAST SAMPLE OFFERED and nothing else. Reset by both resetState
            // overloads and by setParameters.
            [[nodiscard]] bool isLastInputFinite() const noexcept { return lastInputFinite_; }

            // H(z) at z = exp(j*radiansPerSample). Always evaluated in double: a float design
            // evaluated in float would report the type's round-off as the filter's.
            [[nodiscard]] std::complex<double> getResponseAt(double radiansPerSample) const noexcept;

        private:
            Parameters p_{};
            // Sized D at set-up and never resized, which is what makes the sample loop
            // allocation-free. delayY_ is kept for the feedforward form too, where its coefficient
            // is zero: one wasted store per sample buys a loop with no branch on the form. Two
            // lines of D and not the one a direct form II would need, because that single state
            // settles at 1/(1-r) times the input at a harmonic -- fifty times at r = 0.98 -- so it
            // loses five bits of headroom exactly where a notching comb works hardest.
            std::vector<T> delayX_;
            std::vector<T> delayY_;
            // Read before written, so what is read is x[n-D] and y[n-D]. One index, not two.
            std::size_t readWriteIndex_{ 0 };
            T gain_{ 1 };
            T numeratorSign_{ -1 };
            T feedback_{ 0 };
            double bandwidthHz_{ 0.0 };
            T lastOutput_{};
            bool lastInputFinite_{ true };
        };

        // r = 1 - pi*bandwidthHz/fundamentalHz. Throws std::invalid_argument on arguments that are
        // not positive and finite, and on a width of fundamentalHz/pi or wider, which needs r <= 0.
        [[nodiscard]] inline double combFeedbackFromBandwidth(double fundamentalHz, double bandwidthHz);

        // bandwidthHz = (1-r)*fundamentalHz/pi. Throws unless fundamentalHz is positive and finite
        // and 0 <= feedback < 1.
        [[nodiscard]] inline double combBandwidthFromFeedback(double fundamentalHz, double feedback);

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const CombFilter<T>& filter);
    }// namespace filter
}// namespace rtb

#include "CombFilter.tpp"

#endif
