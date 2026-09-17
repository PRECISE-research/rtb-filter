/* -------------------------------------------------------------------------- *
 * Copyright (c) 2010-2016                                                    *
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
#include <vector>

#include "DeprecatedNamespace.h"

namespace rtb {
    namespace filter {

        // A second-order Butterworth low-pass that carries its own derivatives and accepts a
        // timestep that changes from sample to sample, after van den Bogert et al., Med Biol Eng
        // Comput 51:1069-1077 (2013).
        //
        // THE STATE EQUATIONS. The filter is a mass-spring-damper driven by the input u:
        //
        //     y'  = yd
        //     yd' = a*(u - y) - b*yd,      a = w0^2,  b = sqrt(2)*w0
        //
        // The damping ratio is b/(2*sqrt(a)) = 1/sqrt(2), which is what makes the continuous filter
        // a second-order Butterworth rather than a critically damped one. y is the filtered value,
        // yd the filtered first derivative, and the second derivative is the right-hand side of the
        // second equation itself, evaluated at the new state and the current input. The derivatives are the reason to reach for this class at
        // all: they are derivatives of the FILTERED signal, produced inside the filter, not a
        // difference taken afterwards of an output that has already been smoothed.
        //
        // THE DISCRETISATION. One trapezoidal (Tustin) step of length h. Writing uMid for the input
        // averaged over the step -- the new sample and the previous RAW sample, half each -- and
        // solving the two implicit equations together:
        //
        //     den   = 4 + 2*h*b + h*h*a
        //     y [n] = [ (4 + 2*h*b - h*h*a)*y[n-1] + 4*h*yd[n-1] + 2*h*h*a*uMid ] / den
        //     yd[n] = [ -4*h*a*y[n-1] + (4 - 2*h*b - h*h*a)*yd[n-1] + 4*h*a*uMid ] / den
        //
        // PRE-WARPING. w0 is 2*pi*cutoffHz warped through the discretisation,
        // w0 = (2/h)*tan(pi*cutoffHz*h), so that the DIGITAL cutoff is the one that was asked for.
        // Without it the bilinear transform lands the cutoff low by tan(pi*f0*h)/(pi*f0*h): 300 Hz
        // at 1 kHz turns over at 240.6 Hz, and 6 Hz at 100 Hz at 5.93 Hz. It costs one tangent
        // whenever the step changes, and Parameters::prewarp turns it off.
        //
        // A GAP LONGER THAN HALF A CUTOFF PERIOD RESEEDS. The tangent is meaningless once
        // cutoffHz*h reaches 0.5, and a long gap between samples is a normal event in a real-time
        // stream -- a dropped connection, a device that stopped and started. Rather than throw from
        // the sample loop, the filter starts again from that sample exactly as it does from a first
        // one: the value is the input and the derivatives are zero. Everything before the gap is
        // forgotten, which is the honest answer, because the state was describing a signal that is
        // no longer being sampled. With prewarp off there is no such limit and no reseeding.
        //
        // A REPEATED TIMESTAMP IS A NO-OP. h = 0 leaves y and yd exactly where they were -- the
        // step matrix is the identity and the input term is zero -- and the acceleration is still
        // defined, because it is read off the state equation rather than differenced.
        //
        // h is whatever the caller's timestamps say it is, so a stream whose samples arrive at
        // irregular times is filtered without being resampled first. That is the whole point of the
        // class, and the price is that the coefficients are recomputed whenever h changes.
        //
        // THE INPUT TERM IS THE INPUT. The pre-1.0 recursion averaged the new sample with the
        // previous filtered OUTPUT instead of the previous raw input, which is a different filter
        // altogether: critically damped at cutoffHz/sqrt(2) rather than Butterworth at cutoffHz.
        // Measured on a 6 Hz design at 1 kHz, it was 9.59 dB down at the cutoff it had been asked
        // for, turned over at 2.705 Hz = 0.4508*cutoffHz, and had twice the group delay below.
        // Mode::Legacy is that recursion, kept for callers reproducing results published against it.
        //
        // GROUP DELAY. A second-order Butterworth delays the passband by 0.2251/cutoffHz seconds
        // (37.5 ms at 6 Hz). It is a causal filter; nothing here removes that lag, and a caller who
        // needs a zero-lag result offline wants a forward-backward pass instead.
        //
        // ANGLES MUST BE UNWRAPPED BEFORE FILTERING. This is a linear filter on a scalar. Feeding it
        // a joint angle that jumps from +pi to -pi filters the jump, and the output swings through
        // the whole range on its way across. Unwrap the sequence first.
        //
        // SET-UP THROWS, THE SAMPLE LOOP DOES NOT. The constructor and setParameters validate and
        // throw std::invalid_argument naming the value that is wrong. filter, filterTimeStep,
        // resetState and the observers allocate nothing.
        //
        // Distinct objects are safe to use from different threads. One object is not.
        template <std::floating_point T = double>
        class StateSpaceFilter {

        public:
            // Corrected is the filter described above. Legacy reproduces the pre-1.0 recursion
            // exactly, numbers included, for a caller reproducing results published against it.
            enum class Mode { Corrected, Legacy };

            // What a timestamp that does not move forward does: Reset starts the filter again from
            // that sample, which is what the pre-1.0 code did; Ignore returns the current value and
            // leaves the state alone; Throw reports it. Reset is the default because a restarted
            // stream is the common cause, and because it is the one policy under which the sample
            // loop cannot throw at all.
            enum class TimestampPolicy { Reset, Ignore, Throw };

            struct Parameters {
                double cutoffHz{ 6.0 };
                Mode mode{ Mode::Corrected };
                bool prewarp{ true };
                TimestampPolicy outOfOrderTimestamps{ TimestampPolicy::Reset };
            };

            StateSpaceFilter() = default;
            explicit StateSpaceFilter(const Parameters& parameters);

            // Set-up. Validates and throws; never call it from a sample loop -- with one exception,
            // which is a cutoff that changes while the stream runs. That is supported and does NOT
            // reset the state: the state is a position and a velocity in the units of the signal
            // and stays meaningful under a new cutoff, unlike the internal state of a biquad, which
            // belongs to its coefficients.
            void setParameters(const Parameters& parameters);
            [[nodiscard]] const Parameters& getParameters() const noexcept { return p_; }

            // The sample loop. filter() takes an absolute timestamp, works out the step itself and
            // seeds itself from its first sample; filterTimeStep() is handed the step and neither
            // seeds nor keeps the clock. Neither is [[nodiscard]]: both advance the state, and
            // reading the value back through the observers afterwards is how rtosim uses them.
            T filter(T value, double timeSeconds);
            T filterTimeStep(T value, double dtSeconds);

            // Back to rest: no value, no derivatives, and the next sample seeds the filter again.
            void resetState() noexcept;

            // Start from a state that is known from somewhere else -- a previous run, a model, the
            // end of the last block. The filter is initialised afterwards, so the next sample is
            // filtered against this state instead of replacing it.
            //
            // Before 1.0 this overload ignored all four of its arguments and reset to rest. Code
            // that called it and relied on that gets the state it asked for instead.
            //
            // An argument that is not finite goes back to rest rather than being stored. This
            // overload does not throw -- a caller restoring a state has nowhere to handle it -- and
            // a state that is not finite is permanent: every output after it is NaN, and a NaN
            // timestamp is never behind the next one, so outOfOrderTimestamps never fires either.
            void resetState(double timeSeconds, T value, T firstDerivative, T secondDerivative) noexcept;

            [[nodiscard]] T getFilteredValue() const noexcept { return lastValue_; }
            [[nodiscard]] T getFilteredFirstDerivative() const noexcept { return lastFirstDerivative_; }
            [[nodiscard]] T getFilteredSecondDerivative() const noexcept { return lastSecondDerivative_; }

            // --- deprecated, removed in 2.0 ---

            // The pre-1.0 entry point, which took the cutoff on every call. It sets the cutoff when
            // it differs from the stored one and then filters, so a caller that changes the cutoff
            // per sample keeps working; every other parameter is the object's. The argument is not
            // called cutoffHz because MSVC /W4 reports a parameter that hides a caller's own global
            // of that name (C4459), and this one is instantiated inside the caller's translation
            // unit.
            [[deprecated("set the cutoff with setParameters and call filter(value, timeSeconds)")]]
            T filter(T value, double timeSeconds, double newCutoffHz);

            // Offline convenience with a HARD-CODED 1 ms step: the pre-1.0 signature has nowhere to
            // say what the sample rate is. It filters in the object's own mode.
            [[deprecated("pass() assumes a 1 ms time step; set the cutoff with setParameters and "
                         "call filter or filterTimeStep once per sample")]]
            std::vector<T> pass(const std::vector<T>& values, double newCutoffHz);

            template <std::floating_point U>
            friend std::ostream& operator<< (std::ostream& os, const StateSpaceFilter<U>& tf);

        private:
            // The step matrix for one h, and the two coefficients of the state equation it was
            // built from. The acceleration is read off the equation, so a and b are kept rather
            // than recovered from the matrix.
            struct Coefficients {
                double squaredFrequency{ 0.0 };
                double damping{ 0.0 };
                double valueFromValue{ 0.0 };
                double valueFromDerivative{ 0.0 };
                double derivativeFromValue{ 0.0 };
                double derivativeFromDerivative{ 0.0 };
                double valueFromInput{ 0.0 };
            };

            // A first sample is filtered by being taken as the filter's own state: there is nothing
            // behind it to filter it against.
            void seedFrom(T value, double timeSeconds) noexcept;
            [[nodiscard]] double angularCutoff(double h) const noexcept;
            [[nodiscard]] bool isBeyondPrewarp(double h) const noexcept;
            void updateCoefficients(double h) noexcept;
            // One step of the recursion, h >= 0, in whichever mode is set.
            void advance(T value, double h) noexcept;
            void advanceCorrected(T value, double h) noexcept;
            void advanceLegacy(T value, double h) noexcept;

            Parameters p_{};
            Coefficients c_{};
            // The step the cached coefficients were built for. Negative until there are any; a step
            // is never negative, so the first call cannot hit the cache by accident.
            double cachedDt_{ -1.0 };
            double cachedCutoffHz_{ 0.0 };
            double lastTime_{ 0.0 };
            T lastValue_{};
            T lastFirstDerivative_{};
            T lastSecondDerivative_{};
            // The previous RAW sample, which is the other half of the input trapezoid. Seeded from
            // the first sample and reset with the state, so that a fresh filter does not average
            // against a zero that was never an input.
            T lastRawValue_{};
            // Replaces the pre-1.0 sentinel of +infinity in lastTime_, which could not tell a fresh
            // filter from one whose caller genuinely works in absolute time.
            bool initialised_{ false };
        };
    }// namespace filter

    // The pre-1.0 spelling of the names above. DeprecatedNamespace.h says why the attribute is
    // repeated here; declaring names inside the namespace is not a use of it, so our own headers do
    // not warn.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {
        using filter::StateSpaceFilter;
    }// namespace Filter
}// namespace rtb

// The definitions. They sit in a .tpp so that this header stays the interface; it is included
// here, inside the guard, because a class template has no separate translation unit.
#include "StateSpaceFilter.tpp"

#endif
