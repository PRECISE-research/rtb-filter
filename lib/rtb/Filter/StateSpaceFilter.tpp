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

#ifndef rtb_Filter_StateSpaceFilter_tpp
#define rtb_Filter_StateSpaceFilter_tpp

#include <cassert>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <numbers>
#include <ostream>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "StateSpaceFilter.h"

namespace rtb {
    namespace filter {

        // Named for this header rather than shared: a second asText in rtb::filter::detail, with a
        // different body, would be an ODR violation wherever both headers are included.
        namespace stateSpaceDetail {

            // max_digits10, so that the value named in a diagnostic is the value the caller passed.
            [[nodiscard]] inline std::string asText(double value) {
                std::ostringstream stream;
                stream << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
                return stream.str();
            }
        }// namespace stateSpaceDetail

        template <std::floating_point T>
        StateSpaceFilter<T>::StateSpaceFilter(const Parameters& parameters) {
            setParameters(parameters);
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::setParameters(const Parameters& parameters) {
            if (!std::isfinite(parameters.cutoffHz) || parameters.cutoffHz <= 0.0)
                throw std::invalid_argument("StateSpaceFilter::setParameters: cutoffHz must be finite and "
                                            "positive, got cutoffHz="
                                            + stateSpaceDetail::asText(parameters.cutoffHz));
            // The pre-1.0 numbers were produced without pre-warping, and silently ignoring prewarp
            // would make getParameters() describe a filter that is not running.
            if (parameters.mode == Mode::Legacy && parameters.prewarp)
                throw std::invalid_argument("StateSpaceFilter::setParameters: Mode::Legacy reproduces the "
                                            "pre-1.0 numbers exactly and those had no pre-warping, got "
                                            "prewarp=true");
            p_ = parameters;
            // The cached coefficients belong to the parameters that built them.
            cachedDt_ = -1.0;
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::seedFrom(T value, double timeSeconds) noexcept {
            lastValue_ = value;
            lastRawValue_ = value;
            lastFirstDerivative_ = T{};
            lastSecondDerivative_ = T{};
            lastTime_ = timeSeconds;
            skippedTime_ = 0.0;
            initialised_ = true;
            lastSampleSeeded_ = true;
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::advance(T value, double h) noexcept {
            if (p_.mode == Mode::Legacy)
                advanceLegacy(value, h);
            else
                advanceCorrected(value, h);
            lastRawValue_ = value;
            lastSampleSeeded_ = false;
        }

        template <std::floating_point T>
        double StateSpaceFilter<T>::angularCutoff(double h) const noexcept {
            // (2/h)*tan(pi*f0*h) tends to 2*pi*f0 as h tends to zero, so the limit is taken rather
            // than 0 * infinity -- for every step below the smallest normal double and not only for
            // h = 0, because 2/h is already infinite there: measured, h = 1e-310 put a NaN into the
            // state that the filter never recovered from.
            if (!p_.prewarp || !(h > std::numeric_limits<double>::min()))
                return 2 * std::numbers::pi * p_.cutoffHz;
            return (2 / h) * std::tan(std::numbers::pi * p_.cutoffHz * h);
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::updateCoefficients(double h) noexcept {
            // Cached on the EXACT step and cutoff they were built from: a step that wanders by an
            // ulp misses the cache and recomputes, which is the correct answer rather than a stale
            // one.
            if (h == cachedDt_ && p_.cutoffHz == cachedCutoffHz_)
                return;
            const double w0 = angularCutoff(h);
            const double a = w0 * w0;
            const double b = std::numbers::sqrt2 * w0;
            // The input coefficient of the second row is exactly the negative of
            // derivativeFromValue -- bit-exact on all 358218 random (cutoffHz, h) pairs tried --
            // so it is not stored.
            const double inverse = 1 / (4 + 2 * h * b + h * h * a);
            c_.squaredFrequency = a;
            c_.damping = b;
            c_.valueFromValue = (4 + 2 * h * b - h * h * a) * inverse;
            c_.valueFromDerivative = 4 * h * inverse;
            c_.derivativeFromValue = -4 * h * a * inverse;
            c_.derivativeFromDerivative = (4 - 2 * h * b - h * h * a) * inverse;
            c_.valueFromInput = 2 * h * h * a * inverse;
            cachedDt_ = h;
            cachedCutoffHz_ = p_.cutoffHz;
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::advanceCorrected(T value, double h) noexcept {
            updateCoefficients(h);
            const double a = c_.squaredFrequency;
            const double b = c_.damping;
            // The trapezoid is over the INPUT, not the previous output.
            const double middle = 0.5 * (static_cast<double>(value) + static_cast<double>(lastRawValue_));
            const double y = c_.valueFromValue * lastValue_ + c_.valueFromDerivative * lastFirstDerivative_
                             + c_.valueFromInput * middle;
            const double yd = c_.derivativeFromValue * lastValue_
                              + c_.derivativeFromDerivative * lastFirstDerivative_
                              - c_.derivativeFromValue * middle;
            // Read off the second state equation at the new state and the CURRENT raw input rather
            // than differenced out of yd: 6.6e-6 relative against 3.1e-3 differenced, on a filtered
            // 1 Hz sine at a 20 Hz cutoff and 1 kHz. It also removes the division by h, so a
            // repeated timestamp leaves the acceleration finite. The price is that the input
            // reaches it directly, so noise on it is no longer smoothed.
            lastSecondDerivative_ = static_cast<T>(a * (value - y) - b * yd);
            lastValue_ = static_cast<T>(y);
            lastFirstDerivative_ = static_cast<T>(yd);
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::advanceLegacy(T value, double h) noexcept {
            // Kept operation for operation because Mode::Legacy is only worth anything if it is
            // bit-exact: same order of the products, same division by the denominator, same
            // backward-difference acceleration, input term against the previous filtered OUTPUT.
            const double cutoff = p_.cutoffHz;
            const double a = (2 * std::numbers::pi * cutoff) * (2 * std::numbers::pi * cutoff);
            const double b = std::numbers::sqrt2 * 2 * std::numbers::pi * cutoff;
            const double denom = 4 + 2 * h * b + h * h * a;
            const double A = (4 + 2 * h * b - h * h * a) / denom;
            const double B = 4 * h / denom;
            const double C = -4 * h * a / denom;
            const double D = (4 - 2 * h * b - h * h * a) / denom;
            const double E = 2 * h * h * a / denom;
            const double F = 4 * h * a / denom;
            const double y = A * lastValue_ + B * lastFirstDerivative_ + E * (value + lastValue_) / 2;
            const double yd = C * lastValue_ + D * lastFirstDerivative_ + F * (value + lastValue_) / 2;
            // The recursion runs in double whatever T is, so a float filter keeps double-precision
            // state through the step and rounds once on the way out.
            lastSecondDerivative_ = static_cast<T>((yd - lastFirstDerivative_) / h);
            lastValue_ = static_cast<T>(y);
            lastFirstDerivative_ = static_cast<T>(yd);
        }

        template <std::floating_point T>
        bool StateSpaceFilter<T>::isBeyondPrewarp(double h) const noexcept {
            return p_.prewarp && p_.cutoffHz * h >= 0.5;
        }

        template <std::floating_point T>
        bool StateSpaceFilter<T>::holdsNonFinite(T value) noexcept {
            if (std::isfinite(static_cast<double>(value))) {
                lastInputFinite_ = true;
                return false;
            }
            // Held: a NaN in a recursive filter is otherwise permanent.
            lastInputFinite_ = false;
            return true;
        }

        template <std::floating_point T>
        T StateSpaceFilter<T>::reseedOrIgnore(T value, double newTime) noexcept {
            if (p_.outOfOrderTimestamps == TimestampPolicy::Ignore)
                return lastValue_;
            // Reset. A timestamp that is not finite cannot become the clock.
            seedFrom(value, std::isfinite(newTime) ? newTime : lastTime_);
            return lastValue_;
        }

        template <std::floating_point T>
        T StateSpaceFilter<T>::filter(T value, double timeSeconds) {
            if (holdsNonFinite(value))
                return lastValue_;
            // A timestamp carries the whole gap, so steps held by filterTimeStep are not owed.
            skippedTime_ = 0.0;
            if (!std::isfinite(timeSeconds) || (initialised_ && timeSeconds < lastTime_)) {
                if (p_.outOfOrderTimestamps == TimestampPolicy::Throw)
                    throw std::invalid_argument("StateSpaceFilter::filter: timeSeconds must be finite and "
                                                "must not go backwards, got timeSeconds="
                                                + stateSpaceDetail::asText(timeSeconds)
                                                + ", previous timeSeconds="
                                                + stateSpaceDetail::asText(lastTime_));
                return reseedOrIgnore(value, timeSeconds);
            }
            if (!initialised_ || isBeyondPrewarp(timeSeconds - lastTime_)) {
                seedFrom(value, timeSeconds);
                return lastValue_;
            }
            advance(value, timeSeconds - lastTime_);
            lastTime_ = timeSeconds;
            return lastValue_;
        }

        template <std::floating_point T>
        T StateSpaceFilter<T>::filterTimeStep(T value, double dtSeconds) {
            if (holdsNonFinite(value)) {
                // The value is held, the clock is not: without this the next finite sample would
                // be integrated over one step when several had passed, and the derivatives of that
                // sample would be too large by the number of samples dropped.
                if (std::isfinite(dtSeconds) && dtSeconds > 0.0)
                    skippedTime_ += dtSeconds;
                return lastValue_;
            }
            if (!std::isfinite(dtSeconds) || dtSeconds < 0.0) {
                if (p_.outOfOrderTimestamps == TimestampPolicy::Throw)
                    throw std::invalid_argument("StateSpaceFilter::filterTimeStep: dtSeconds must be finite "
                                                "and must not be negative, got dtSeconds="
                                                + stateSpaceDetail::asText(dtSeconds)
                                                + ", previous timeSeconds="
                                                + stateSpaceDetail::asText(lastTime_));
                return reseedOrIgnore(value, lastTime_ + dtSeconds);
            }
            const double step = dtSeconds + skippedTime_;
            skippedTime_ = 0.0;
            if (!initialised_ || isBeyondPrewarp(step)) {
                seedFrom(value, lastTime_ + step);
                return lastValue_;
            }
            advance(value, step);
            lastTime_ += step;
            return lastValue_;
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::process(std::span<const T> in, std::span<T> out, double dtSeconds) {
            assert(in.size() == out.size());
            for (std::size_t i = 0; i < in.size(); ++i)
                out[i] = filterTimeStep(in[i], dtSeconds);
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::process(std::span<const T> in, std::span<const double> timesSeconds,
                                          std::span<T> out) {
            assert(in.size() == timesSeconds.size() && in.size() == out.size());
            for (std::size_t i = 0; i < in.size(); ++i)
                out[i] = filter(in[i], timesSeconds[i]);
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::resetState() noexcept {
            lastTime_ = 0.0;
            skippedTime_ = 0.0;
            lastValue_ = T{};
            lastRawValue_ = T{};
            lastFirstDerivative_ = T{};
            lastSecondDerivative_ = T{};
            initialised_ = false;
            lastInputFinite_ = true;
            lastSampleSeeded_ = false;
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::resetState(double timeSeconds, T value, T firstDerivative,
                                             T secondDerivative) noexcept {
            // A non-finite state is permanent and this overload cannot report it: measured,
            // resetState(NaN, 1, 0, 0) left every later output NaN, and the out-of-order policy
            // could not fire because a NaN timestamp is never behind the one after it.
            if (!std::isfinite(timeSeconds) || !std::isfinite(static_cast<double>(value))
                || !std::isfinite(static_cast<double>(firstDerivative))
                || !std::isfinite(static_cast<double>(secondDerivative))) {
                resetState();
                return;
            }
            lastTime_ = timeSeconds;
            skippedTime_ = 0.0;
            lastValue_ = value;
            // The raw value too, so that the next sample is filtered against the given state.
            lastRawValue_ = value;
            lastFirstDerivative_ = firstDerivative;
            lastSecondDerivative_ = secondDerivative;
            initialised_ = true;
            lastInputFinite_ = true;
            lastSampleSeeded_ = false;
        }

        template <std::floating_point T>
        T StateSpaceFilter<T>::filter(T value, double timeSeconds, double newCutoffHz) {
            if (newCutoffHz != p_.cutoffHz) {
                Parameters updated(p_);
                updated.cutoffHz = newCutoffHz;
                setParameters(updated);
            }
            return filter(value, timeSeconds);
        }

        template <std::floating_point T>
        std::vector<T> StateSpaceFilter<T>::pass(const std::vector<T>& values, double newCutoffHz) {
            if (newCutoffHz != p_.cutoffHz) {
                Parameters updated(p_);
                updated.cutoffHz = newCutoffHz;
                setParameters(updated);
            }
            resetState();
            std::vector<T> filteredValues;
            filteredValues.reserve(values.size());
            double time(0.), timeDelta(0.001);
            for (auto val : values) {
                filteredValues.push_back(filter(val, time));
                time += timeDelta;
            }
            return filteredValues;
        }

        template <std::floating_point T>
        std::ostream & operator<< (std::ostream& os, const StateSpaceFilter<T>& filter) {
            // A newline and not std::endl: when this reaches the disk is the caller's to decide.
            os << "Current time : " << filter.lastTime_ << "\n";
            os << "Current value : " << filter.lastValue_ << "\n";
            os << "Current first derivative : " << filter.lastFirstDerivative_ << "\n";
            os << "Current second derivative : " << filter.lastSecondDerivative_ << "\n";

            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
