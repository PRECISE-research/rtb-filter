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
#include <span>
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
        // second equation itself, evaluated at the new state and the current input. The derivatives
        // are the reason to reach for this class at all: they are derivatives of the FILTERED
        // signal, produced inside the filter, not a difference taken afterwards of an output that
        // has already been smoothed.
        //
        // THE DISCRETISATION. One trapezoidal (Tustin) step of length h. Writing uMid for the input
        // averaged over the step -- the new sample and the previous RAW sample, half each -- and
        // solving the two implicit equations together:
        //
        //     den   = 4 + 2*h*b + h*h*a
        //     y [n] = [ (4 + 2*h*b - h*h*a)*y[n-1] + 4*h*yd[n-1] + 2*h*h*a*uMid ] / den
        //     yd[n] = [ -4*h*a*y[n-1] + (4 - 2*h*b - h*h*a)*yd[n-1] + 4*h*a*uMid ] / den
        //
        // h is whatever the caller's timestamps say it is, so a stream whose samples arrive at
        // irregular times is filtered without being resampled first. That is the whole point of the
        // class, and the price is that the coefficients are rebuilt whenever h changes.
        //
        // THE INPUT TERM IS THE INPUT. The pre-1.0 recursion averaged the new sample with the
        // previous filtered OUTPUT instead of the previous raw input, which is a different filter
        // altogether: critically damped at cutoffHz/sqrt(2) rather than Butterworth at cutoffHz.
        // Measured on a 6 Hz design at 1 kHz, it was 9.59 dB down at the cutoff it had been asked
        // for, turned over at 2.7051 Hz = 0.4509*cutoffHz, and had twice the group delay below.
        // Mode::Legacy is that recursion, kept for callers reproducing results published against it,
        // and it reproduces it exactly on any stream of finite samples with finite, non-decreasing
        // timestamps. What it does not reproduce is the pre-1.0 behaviour on a stream that is not
        // one of those: a non-finite sample is held here rather than propagated, and a timestamp
        // that goes backwards follows the policy below.
        //
        // PRE-WARPING. w0 is 2*pi*cutoffHz warped through the discretisation,
        // w0 = (2/h)*tan(pi*cutoffHz*h), so that the DIGITAL cutoff is the one that was asked for.
        // Without it the bilinear transform lands the cutoff low by tan(pi*f0*h)/(pi*f0*h): 300 Hz
        // at 1 kHz turns over at 240.6 Hz, and 6 Hz at 100 Hz at 5.93 Hz. It costs one tangent
        // whenever the step changes, and Parameters::prewarp turns it off.
        //
        // GROUP DELAY. A second-order Butterworth delays the passband by 0.2251/cutoffHz seconds
        // (37.5 ms at 6 Hz). It is a causal filter; nothing here removes that lag, and a caller who
        // needs a zero-lag result offline wants a forward-backward pass instead. That figure is the
        // analog one, which the discretisation keeps while cutoffHz*h is small; pre-warping trades
        // some of it for a cutoff that is exactly where it was asked for. Taken as -dphase/dw at DC
        // from the coefficients updateCoefficients builds, and confirmed by driving the object with
        // a sine at a hundredth of the cutoff: 0.22505/cutoffHz pre-warped at cutoffHz/fs = 0.006,
        // 0.19465 at 0.2 and 0.15412 at 0.3, against 0.22508 unwarped at all three -- which is
        // sqrt(2)/(2*pi) to every digit printed, because the trapezoid keeps the analog group delay
        // at DC exactly when the frequency is not warped.
        //
        // ANGLES MUST BE UNWRAPPED BEFORE FILTERING. This is a linear filter on a scalar. Feeding it
        // a joint angle that jumps from +pi to -pi filters the jump, and the output swings through
        // the whole range on its way across. Unwrap the sequence first.
        //
        // WHAT THE SAMPLE LOOP DOES WITH THE AWKWARD CASES, all of which a real stream produces:
        //
        //   * A FIRST SAMPLE has nothing behind it, so it becomes the state: the output is the input
        //     and both derivatives are zero.
        //   * A REPEATED TIMESTAMP leaves the filtered value and its first derivative exactly where
        //     they were: h = 0 makes the step matrix the identity and the input term zero. In
        //     Mode::Corrected the acceleration is still defined, because it is read off the state
        //     equation rather than differenced, and it is the one that equation gives for the
        //     repeated sample. Mode::Legacy keeps the pre-1.0 backward difference (yd - lastYd)/h,
        //     which at h = 0 is 0/0, so it reports a NaN acceleration for a repeated timestamp;
        //     the value and the first derivative are still exactly unchanged, and the next stepped
        //     sample replaces the NaN with a finite number. That is the pre-1.0 behaviour and it is
        //     what Mode::Legacy is for. The sample does become the previous raw input, so a repeat
        //     that carries a DIFFERENT value -- a clock with less resolution than the sample rate
        //     is the usual cause -- is what the next trapezoid averages against, and it moves the
        //     sample after it.
        //   * A GAP LONGER THAN HALF A CUTOFF PERIOD reseeds. The tangent above has no meaning once
        //     cutoffHz*h reaches 0.5, and a gap is a normal event in a real-time stream: a dropped
        //     connection, a device that stopped and started. Rather than throw from the sample loop,
        //     the filter starts again from that sample as it does from a first one. Everything
        //     before the gap is forgotten, which is the honest answer, because the state was
        //     describing a signal that is no longer being sampled. With prewarp off there is no such
        //     limit and no reseeding. wasLastSampleSeeded() reports it, because a stream arriving at
        //     twice the cutoff or slower reseeds at every sample and is then not being filtered at
        //     all: the output is the input and the derivatives are zero, which looks like a filter
        //     that is working.
        //   * A TIMESTAMP THAT GOES STRICTLY BACKWARDS, or is not finite, follows
        //     Parameters::outOfOrderTimestamps (a repeat does not go backwards and follows the line
        //     above instead, whatever the policy): Reset (the default) starts the filter again from
        //     that sample, Ignore returns the current value and leaves the state alone, Throw
        //     reports it. Under Reset a non-finite timestamp cannot become the clock, so the clock
        //     stays where it was and only the state starts again.
        //   * A NON-FINITE SAMPLE is held. A NaN or an infinity in a recursive filter is permanent:
        //     it enters the state and every output after it is NaN, so one dropout from a sensor
        //     destroys the rest of the recording. Such a sample returns the last valid output and
        //     leaves the state completely untouched, and isLastInputFinite() reports it. It is a
        //     hold, not an interpolation, and it is not a substitute for cleaning the data: what it
        //     buys is that the damage is confined to the samples that were actually bad. A first
        //     sample that is not finite does not seed, so the filter is still waiting for one that
        //     is.
        //
        // EPOCH-SIZED TIMESTAMPS LOSE THE STEP. A double holds about 2.4e-7 s of resolution near
        // 1.8e9 s, which is where a Unix or ROS 2 clock sits, so a 1 ms step arrives quantised and
        // the steps of a nominally uniform stream differ from each other. The precision is already
        // gone in the caller's argument and nothing here can recover it. Measured at 6 Hz and 1 kHz
        // on a signal of amplitude 1: the steps arrive up to 1.7e-7 s off and the output ends up
        // 1.5e-6 away from the same stream timed from zero, which is six good digits rather than the
        // fifteen a double carries. The entry points that do not lose them are
        // filterTimeStep(value, dt) and a time measured from the start of the stream.
        //
        // SET-UP THROWS, AND THE SAMPLE LOOP THROWS ONLY IF IT IS ASKED TO. The constructor and
        // setParameters validate and throw std::invalid_argument naming the value that is wrong.
        // filter, filterTimeStep, process, resetState and the observers allocate nothing, and none
        // of them throws unless TimestampPolicy::Throw was chosen, which is the one place a caller
        // can ask the loop to report a bad timestamp instead of recovering from it. The deprecated
        // filter(value, time, cutoffHz) is outside that: it validates the cutoff it is handed on
        // every call, so it can throw from a sample loop. That is what its signature costs, and it
        // goes away with the overload.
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

            // The sample loop, and the two entry points are peers: both seed from their first
            // sample, both move the clock, and a stream can use either or both. filter() is handed
            // an absolute timestamp and works the step out; filterTimeStep() is handed the step and
            // adds it to the clock, which is the entry point to prefer when the timestamps are
            // large (see above). Neither is [[nodiscard]]: both advance the state, and reading the
            // value back through the observers afterwards is how rtosim uses them.
            T filter(T value, double timeSeconds);
            T filterTimeStep(T value, double dtSeconds);

            // Block forms, one call per sample through the entry point of the same shape, so a
            // block behaves exactly like the loop a caller would have written. They do not reset,
            // so filtering a long signal in blocks equals filtering it in one call, and they are
            // correct when out and in are the same memory. A size mismatch is a programming error,
            // not a run-time condition: assert in debug, undefined otherwise.
            void process(std::span<const T> in, std::span<T> out, double dtSeconds);
            void process(std::span<const T> in, std::span<const double> timesSeconds, std::span<T> out);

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
            // The last sample offered, before filtering: the other half of the input trapezoid.
            [[nodiscard]] T getLastRawValue() const noexcept { return lastRawValue_; }
            [[nodiscard]] double getLastTime() const noexcept { return lastTime_; }
            // False until a first sample has been taken, and again after resetState().
            [[nodiscard]] bool isInitialised() const noexcept { return initialised_; }
            // False when the last sample offered was a NaN or an infinity, true again after the
            // next finite one. It describes THE LAST SAMPLE and nothing else, so after a process()
            // over a block that contained a dropout but ended well it is true again.
            [[nodiscard]] bool isLastInputFinite() const noexcept { return lastInputFinite_; }
            // True when the last sample the filter acted on was taken as a new state rather than
            // filtered against the one before it: a first sample, a gap the pre-warped recursion
            // has no meaning across, or a timestamp TimestampPolicy::Reset restarted on. Such a
            // sample comes straight back out with both derivatives zero, so a caller that never
            // asks cannot tell a filtered stream from one that is reseeding every sample. A held
            // non-finite sample leaves it where it was, because nothing was acted on.
            [[nodiscard]] bool wasLastSampleSeeded() const noexcept { return lastSampleSeeded_; }

            // --- deprecated, removed in 2.0 ---

            // The pre-1.0 entry point, which took the cutoff on every call. It sets the cutoff when
            // it differs from the stored one and then filters, so a caller that changes the cutoff
            // per sample keeps working; every other parameter is the object's. Setting it validates
            // it, so this is the one entry point that can throw std::invalid_argument from inside a
            // sample loop; pre-1.0 turned a zero cutoff into a NaN instead, which is quieter and
            // worse. The argument is not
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
            // Sets the finite flag and says whether this sample is to be held.
            [[nodiscard]] bool holdsNonFinite(T value) noexcept;
            // The Reset and Ignore halves of the timestamp policy; Throw is at each call site,
            // because the two entry points name different values in the message.
            T reseedOrIgnore(T value, double newTime) noexcept;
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
            bool lastInputFinite_{ true };
            bool lastSampleSeeded_{ false };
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
