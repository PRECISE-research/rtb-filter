/* -------------------------------------------------------------------------- *
 * Copyright (c) 2010-2026                                                    *
 * T. van den Bogert, E. Ceseracciu, C. Pizzolato, M. Reggiani                *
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

#ifndef rtb_Filter_StateSpaceFilter_h
#define rtb_Filter_StateSpaceFilter_h

#include <concepts>
#include <ostream>
#include <span>
#include <vector>

#include "DeprecatedNamespace.h"

namespace rtb {
    namespace filter {

        // A second-order Butterworth low-pass that carries its own derivatives and accepts a
        // timestep that changes from sample to sample, after van den Bogert et al., Med Biol Eng
        // Comput 51:1069-1077 (2013). State equations and discretisation: doc/theory.md.
        //
        // Group delay 0.2251/cutoffHz seconds; nothing here removes it.
        //
        // ANGLES MUST BE UNWRAPPED FIRST: a linear filter on a scalar filters a jump from +pi to
        // -pi like any other.
        //
        // EPOCH-SIZED TIMESTAMPS LOSE THE STEP -- a double holds about 2.4e-7 s of resolution near
        // 1.8e9 s, where a Unix or ROS 2 clock sits -- so prefer filterTimeStep(value, dt) or a
        // time measured from the start of the stream.
        //
        // A first sample, and with prewarp on one arriving after a gap of half a cutoff period or
        // more, are taken as the state rather than filtered; wasLastSampleSeeded() reports both.
        // With prewarp off a gap of any length is filtered. A non-finite
        // sample is held, and isLastInputFinite() reports it.
        //
        // The constructor and setParameters throw std::invalid_argument. The sample loop allocates
        // nothing and throws only under TimestampPolicy::Throw, except the deprecated
        // filter(value, time, cutoffHz), which validates its cutoff on every call.
        //
        // Distinct objects are safe to use from different threads. One object is not.
        template <std::floating_point T = double>
        class StateSpaceFilter {

        public:
            // Legacy reproduces the pre-1.0 recursion exactly, numbers included: it averaged the
            // new sample with the previous filtered OUTPUT, which is critically damped at
            // cutoffHz/sqrt(2) rather than Butterworth at cutoffHz, and it differences the
            // acceleration, so a repeated timestamp reports NaN there.
            enum class Mode { Corrected, Legacy };

            // For a timestamp that goes strictly backwards or is not finite. Reset (the default)
            // starts the filter again from that sample, Ignore returns the current value and leaves
            // the state alone, Throw reports it. A repeated timestamp follows none of them: it
            // leaves the value and the first derivative where they were.
            enum class TimestampPolicy { Reset, Ignore, Throw };

            struct Parameters {
                double cutoffHz{ 6.0 };
                Mode mode{ Mode::Corrected };
                bool prewarp{ true };
                TimestampPolicy outOfOrderTimestamps{ TimestampPolicy::Reset };
            };

            StateSpaceFilter() = default;
            explicit StateSpaceFilter(const Parameters& parameters);

            // Set-up. Validates and throws; never call it from a sample loop, except to change the
            // cutoff mid-stream, which is supported and does NOT reset the state.
            void setParameters(const Parameters& parameters);
            [[nodiscard]] const Parameters& getParameters() const noexcept { return p_; }

            // Peers: filter() is handed an absolute timestamp and works the step out,
            // filterTimeStep() is handed the step. Neither is [[nodiscard]]: reading the value back
            // through the observers is a supported use.
            //
            // A non-finite value is held by both. Its time still counts: filter() sees it in the
            // next timestamp, and filterTimeStep() adds the steps it held to the next finite
            // sample's step, so the two agree on a stream with dropouts.
            T filter(T value, double timeSeconds);
            T filterTimeStep(T value, double dtSeconds);

            // They do not reset, so filtering a long signal in blocks equals filtering it in one
            // call, and out may be the same memory as in. A size mismatch is a programming error:
            // assert in debug, undefined otherwise.
            void process(std::span<const T> in, std::span<T> out, double dtSeconds);
            void process(std::span<const T> in, std::span<const double> timesSeconds, std::span<T> out);

            void resetState() noexcept;

            // Start from a state known from somewhere else; the filter is initialised afterwards.
            // A non-finite argument goes back to rest rather than being stored, since this overload
            // has no way to report it. Before 1.0 it ignored all four arguments and reset to rest.
            void resetState(double timeSeconds, T value, T firstDerivative, T secondDerivative) noexcept;

            [[nodiscard]] T getFilteredValue() const noexcept { return lastValue_; }
            [[nodiscard]] T getFilteredFirstDerivative() const noexcept { return lastFirstDerivative_; }
            [[nodiscard]] T getFilteredSecondDerivative() const noexcept { return lastSecondDerivative_; }
            // The other half of the input trapezoid.
            [[nodiscard]] T getLastRawValue() const noexcept { return lastRawValue_; }
            [[nodiscard]] double getLastTime() const noexcept { return lastTime_; }
            [[nodiscard]] bool isInitialised() const noexcept { return initialised_; }
            // Both describe THE LAST SAMPLE offered and nothing before it; a held non-finite sample
            // leaves the second where it was, because nothing was acted on.
            [[nodiscard]] bool isLastInputFinite() const noexcept { return lastInputFinite_; }
            [[nodiscard]] bool wasLastSampleSeeded() const noexcept { return lastSampleSeeded_; }

            // --- deprecated, removed in 2.0 ---

            // The pre-1.0 entry point, and the one place a cutoff is validated inside a sample
            // loop. The argument is not called cutoffHz because MSVC /W4 reports a parameter that
            // hides a caller's own global of that name (C4459).
            [[deprecated("set the cutoff with setParameters and call filter(value, timeSeconds)")]]
            T filter(T value, double timeSeconds, double newCutoffHz);

            // Offline convenience with a HARD-CODED 1 ms step.
            [[deprecated("pass() assumes a 1 ms time step; set the cutoff with setParameters and "
                         "call filter or filterTimeStep once per sample")]]
            std::vector<T> pass(const std::vector<T>& values, double newCutoffHz);

            template <std::floating_point U>
            friend std::ostream& operator<< (std::ostream& os, const StateSpaceFilter<U>& tf);

        private:
            // The step matrix for one h, plus the two coefficients the acceleration is read off.
            struct Coefficients {
                double squaredFrequency{ 0.0 };
                double damping{ 0.0 };
                double valueFromValue{ 0.0 };
                double valueFromDerivative{ 0.0 };
                double derivativeFromValue{ 0.0 };
                double derivativeFromDerivative{ 0.0 };
                double valueFromInput{ 0.0 };
            };

            void seedFrom(T value, double timeSeconds) noexcept;
            // Sets the finite flag and says whether this sample is to be held.
            [[nodiscard]] bool holdsNonFinite(T value) noexcept;
            // The Reset and Ignore halves of the timestamp policy; Throw is at each call site,
            // because the two entry points name different values in the message.
            T reseedOrIgnore(T value, double newTime) noexcept;
            [[nodiscard]] double angularCutoff(double h) const noexcept;
            [[nodiscard]] bool isBeyondPrewarp(double h) const noexcept;
            void updateCoefficients(double h) noexcept;
            void advance(T value, double h) noexcept;
            void advanceCorrected(T value, double h) noexcept;
            void advanceLegacy(T value, double h) noexcept;

            Parameters p_{};
            Coefficients c_{};
            // Negative until there are cached coefficients, which a step never is.
            double cachedDt_{ -1.0 };
            double cachedCutoffHz_{ 0.0 };
            double lastTime_{ 0.0 };
            // The steps of the non-finite samples filterTimeStep has held since the last finite
            // one. The value of a dropped sample is unknown, but the time it took still passed.
            double skippedTime_{ 0.0 };
            T lastValue_{};
            T lastFirstDerivative_{};
            T lastSecondDerivative_{};
            // Seeded from the first sample, so that a fresh filter does not average against a zero
            // that was never an input.
            T lastRawValue_{};
            bool initialised_{ false };
            bool lastInputFinite_{ true };
            bool lastSampleSeeded_{ false };
        };
    }// namespace filter

    // The pre-1.0 spelling; DeprecatedNamespace.h says why the attribute is repeated here.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {
        using filter::StateSpaceFilter;
    }// namespace Filter
}// namespace rtb

#include "StateSpaceFilter.tpp"

#endif
