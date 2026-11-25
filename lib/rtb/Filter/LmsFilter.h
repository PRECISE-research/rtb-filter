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

#ifndef rtb_Filter_LmsFilter_h
#define rtb_Filter_LmsFilter_h

#include <concepts>
#include <cstddef>
#include <ostream>
#include <span>
#include <string>
#include <vector>

namespace rtb {
    namespace filter {

        // A transversal LMS / NLMS adaptive noise canceller. It takes TWO inputs per sample: the
        // contaminated measurement (desired) and a REFERENCE correlated with the interference in it
        // and uncorrelated with the signal being measured. It adapts a taps-long FIR from the
        // reference towards the interference, subtracts it, and returns what is left, so the
        // interference need not sit at a known frequency. WITHOUT a reference channel use a notch,
        // a comb or AdaptiveLineCanceller instead.
        //
        // TWO UPDATE RULES WITH TWO DIFFERENT STEP-SIZE CONVENTIONS, and setParameters enforces the
        // one belonging to the rule asked for. LMS (Normalisation::None),
        // w[k] <- leak*w[k] + 2*mu*e[n]*u[n-k], is stable for 0 < mu < 1/(taps * E[u^2]), where
        // E[u^2] is the LONG-RUN mean square of the reference and not the instantaneous ||u||^2
        // that getReferencePower() reports. NLMS (Normalisation::Power),
        // w[k] <- leak*w[k] + mu/(eps + ||u||^2)*e[n]*u[n-k], is stable for 0 < mu < 2 at any
        // reference level, and is the default.
        //
        // ||u||^2 over the window is kept incrementally and recomputed exactly every
        // powerRefreshInterval samples, because a difference of squares drifts -- measured over
        // 1e6 samples with 4 taps, 4.4e-12 relative in double and 2.4e-3 in float -- and on the
        // spot once it has gone non-finite or negative, which it never returns from by itself.
        //
        // The constructor, setParameters and setWeights throw std::invalid_argument, and
        // setParameters is the only member that allocates. After that, filter, process, resetState
        // and every observer are noexcept and allocate nothing.
        //
        // If EITHER argument to filter() is a NaN or an infinity the sample is refused outright and
        // the last error is returned again. isLastInputFinite() describes the last PAIR offered.
        //
        // DIVERGENCE IS NOT AN ERROR: the weights grow to infinity and then NaN, and the class
        // keeps running. Test isfinite on getWeights() when the step size is not known to be safe.
        //
        // Distinct objects are safe to use from different threads. One object is not.
        template <std::floating_point T = double>
        class LmsFilter {

        public:
            enum class Normalisation { None, Power };

            struct Parameters {
                // At least 1. It has to span the impulse response from the reference sensor to the
                // interference and nothing longer, because every extra tap adds gradient noise to
                // the output for no cancellation.
                std::size_t taps{ 32 };
                // NLMS: 0 < stepSize < 2. LMS: 0 < stepSize < 1/(taps * E[u^2]).
                double stepSize{ 0.5 };
                Normalisation normalisation{ Normalisation::Power };
                // The weights are multiplied by 1 - stepSize*leakage before every update, which is
                // what keeps them bounded when the reference goes quiet. 0 disables it.
                double leakage{ 0.0 };
                // eps in stepSize/(eps + ||u||^2), a floor on the denominator that stops a silent
                // reference turning the NLMS step into a division by zero. Ignored by LMS.
                double regularisation{ 1e-6 };
                // 0 turns the scheduled refresh off; a running sum that has gone non-finite or
                // negative is repaired when it happens either way.
                std::size_t powerRefreshInterval{ 4096 };
            };

            // A default-constructed canceller is a CONFIGURED one. On a moved-from object the
            // buffers are gone and the parameters are not, and filter() returns desired unchanged.
            LmsFilter();
            explicit LmsFilter(const Parameters& parameters);

            // Set-up. Allocates, validates and throws; never call it from a sample loop. It clears
            // the weights, because they belong to the tap count and the rule they were learned
            // under; setWeights() puts a known set back afterwards.
            void setParameters(const Parameters& parameters);
            [[nodiscard]] const Parameters& getParameters() const noexcept { return p_; }

            // Returns the error, which IS the cleaned signal. Not [[nodiscard]]: advancing an
            // adaptive filter over samples whose output is not wanted is a real use.
            T filter(T desired, T reference) noexcept;

            // Does NOT reset anything, so filtering a long recording in blocks is the same as
            // filtering it in one call, and out may be the same memory as desired or as reference.
            // Mismatched sizes are a programming error: assert in debug, undefined otherwise.
            void process(std::span<const T> desired, std::span<const T> reference,
                         std::span<T> out) noexcept;

            // THE WEIGHTS GO TOO: they are learned state and not design, and a reset that kept them
            // would be no way back from a diverged run.
            void resetState() noexcept;

            // The interference estimate that was subtracted from the last accepted sample.
            [[nodiscard]] T getEstimate() const noexcept { return estimate_; }

            // ||u||^2 over the tap window, maintained for both rules because it is how a caller
            // estimates an LMS step size. INSTANTANEOUS, so that bound is 1 over its time average
            // and not over any one reading.
            [[nodiscard]] T getReferencePower() const noexcept { return power_; }

            // w[0] multiplies the newest reference sample and w[taps-1] the oldest, so when the
            // interference path is itself an FIR the converged weights ARE its taps in order. The
            // span is valid until the next setParameters.
            [[nodiscard]] std::span<const T> getWeights() const noexcept { return weights_; }

            // Warm start. Throws on a size that is not the tap count, and on a non-finite weight,
            // which would go straight into the recursion. Everything else is left alone, so this
            // can be called mid-stream.
            void setWeights(std::span<const T> weights);

            // Describes the last PAIR offered. Reset by resetState and by setParameters.
            [[nodiscard]] bool isLastInputFinite() const noexcept { return lastInputFinite_; }

        private:
            // max_digits10, so that the value named in a message is the value the caller passed: a
            // step size of 2.0000000001 is rejected, and "got 2" would send the reader looking in
            // the wrong place. Not shared with SosFilter.tpp's copy, because one name defined twice
            // in a translation unit is a redefinition error.
            [[nodiscard]] static std::string asText(double value);

            Parameters p_{};
            // Both are exactly taps long from setParameters onwards, which is what makes the sample
            // loop allocation-free. The window's NEWEST sample sits at writeIndex_.
            std::vector<T> weights_;
            std::vector<T> history_;
            std::size_t writeIndex_{ 0 };
            std::size_t sinceRefresh_{ 0 };
            T estimate_{};
            T error_{};
            T power_{};
            // Held in T, so that a float filter does no double arithmetic per sample:
            // 1 - stepSize*leakage, and the step with the LMS factor 2 already folded in.
            T leakFactor_{ 1 };
            T step_{};
            T regularisation_{};
            bool lastInputFinite_{ true };
        };

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const LmsFilter<T>& filter);
    }// namespace filter
}// namespace rtb

#include "LmsFilter.tpp"

#endif
