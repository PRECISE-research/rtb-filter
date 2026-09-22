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

        // Named for this header rather than shared: a second definition of a name like asText in
        // rtb::filter::detail, with a different body, would be an ODR violation in any translation
        // unit that included both headers.
        namespace stateSpaceDetail {

            // Diagnostics print at max_digits10 so that the value named in the message is the value
            // the caller passed and not a six-digit rounding of it.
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
            // Mode::Legacy exists to reproduce the pre-1.0 numbers exactly, and those were produced
            // without pre-warping. Silently ignoring prewarp there would make getParameters()
            // describe a filter that is not running.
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
            // Pre-warping puts the DIGITAL cutoff where it was asked for. The bilinear transform
            // compresses the frequency axis, so without it a design lands low by a factor of
            // tan(pi*f0*h)/(pi*f0*h): 300 Hz at 1 kHz turns over at 240.6 Hz and 6 Hz at 100 Hz at
            // 5.93 Hz. Below about f0/fs = 0.01 the two agree to better than the 0.005 dB the gain
            // is asserted to, which is why the pre-1.0 code got away without it at 6 Hz and 1 kHz.
            //
            // (2/h)*tan(pi*f0*h) tends to 2*pi*f0 as h tends to zero, so a repeated timestamp takes
            // the limit rather than 0 * infinity. The tangent's argument never reaches pi/2 here:
            // both entry points reseed instead of stepping across a gap that long.
            //
            // The limit is taken for every step below the smallest normal double, not only for
            // h = 0: 2/h is already infinite there, the tangent's argument is subnormal, and their
            // product overflows, after which h*h*a is 0 * infinity and a NaN goes into the state and
            // stays there. Measured before this guard: h = 1e-310 returned a NaN from which the
            // filter never recovered. No normal step is anywhere near, so this costs nothing.
            if (!p_.prewarp || !(h > std::numeric_limits<double>::min()))
                return 2 * std::numbers::pi * p_.cutoffHz;
            return (2 / h) * std::tan(std::numbers::pi * p_.cutoffHz * h);
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::updateCoefficients(double h) noexcept {
            // Cached on the EXACT step and cutoff they were built from. A stream that keeps one step
            // for hours -- which is what filterTimeStep and a clock measured from the start of the
            // stream give -- would otherwise recompute a tangent and five products per sample for an
            // answer that has not changed; a stream whose step wanders by an ulp misses the cache
            // and recomputes, which is the correct answer rather than a stale one. An epoch-sized
            // clock misses it at nearly every sample, because the difference of two timestamps near
            // 1.8e9 s is quantised differently each time: correct, and no faster than no cache.
            if (h == cachedDt_ && p_.cutoffHz == cachedCutoffHz_)
                return;
            const double w0 = angularCutoff(h);
            const double a = w0 * w0;
            const double b = std::numbers::sqrt2 * w0;
            // One division, not seven: the five coefficients share a denominator, and the input
            // coefficient of the second row is exactly the negative of derivativeFromValue -- the
            // same product with the sign moved, which IEEE-754 multiplication makes bit-exact, and
            // 358218 random (cutoffHz, h) pairs agree in every bit -- so it is not stored.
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
            // The trapezoid over the INPUT: the new sample averaged with the previous raw sample.
            const double middle = 0.5 * (static_cast<double>(value) + static_cast<double>(lastRawValue_));
            const double y = c_.valueFromValue * lastValue_ + c_.valueFromDerivative * lastFirstDerivative_
                             + c_.valueFromInput * middle;
            const double yd = c_.derivativeFromValue * lastValue_
                              + c_.derivativeFromDerivative * lastFirstDerivative_
                              - c_.derivativeFromValue * middle;
            // The acceleration is read straight off the second state equation at the new state and
            // the CURRENT raw input, rather than differenced backwards out of yd. Measured against
            // the analytic acceleration of a filtered 1 Hz sine, 20 Hz cutoff at 1 kHz: 6.6e-6
            // relative here, 3.1e-3 for the backward difference, 1.26 for the same equation
            // evaluated at the midpoint input. It also removes a division by h, and with it the 0/0
            // that a repeated timestamp used to produce: at h = 0 this step leaves the state exactly
            // where it was and the acceleration stays finite.
            //
            // The price is that the sample itself reaches the acceleration directly -- the gain from
            // input to ydd tends to a at high frequency -- so noise on the input is not smoothed out
            // of the reported acceleration the way the backward difference smoothed it. Measured
            // with 1 % white noise on a 1 Hz sine, 6 Hz at 1 kHz: rms 27.9 -> 31.4 and peak
            // 39.5 -> 86.6, against 26.4 -> 27.4 and 37.4 -> 60.9 differenced. A caller who wants
            // the old smoothing wants a lower cutoff, not a worse acceleration.
            lastSecondDerivative_ = static_cast<T>(a * (value - y) - b * yd);
            lastValue_ = static_cast<T>(y);
            lastFirstDerivative_ = static_cast<T>(yd);
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::advanceLegacy(T value, double h) noexcept {
            // The pre-1.0 recursion, kept operation for operation because Mode::Legacy is only
            // worth anything if it is bit-exact: same order of the products, same division by the
            // denominator rather than a multiplication by its inverse, same backward-difference
            // acceleration, and the input term taken against the previous filtered OUTPUT.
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
            // state through the step and rounds once on the way out. The three conversions are
            // written out because an implicit one is a warning the compiler is right to give: at
            // T = float these lines do lose digits, and the loss should be somebody's decision
            // rather than a silent consequence of the state being narrower than the arithmetic.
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
            // Hold: the last valid output is returned again and the state is not touched, so the
            // samples after the bad one are the samples they would have been if it had never been
            // offered. A NaN in a recursive filter is otherwise permanent.
            lastInputFinite_ = false;
            return true;
        }

        template <std::floating_point T>
        T StateSpaceFilter<T>::reseedOrIgnore(T value, double newTime) noexcept {
            if (p_.outOfOrderTimestamps == TimestampPolicy::Ignore)
                return lastValue_;
            // Reset. A timestamp that is not finite cannot become the clock, so the clock stays
            // where it was and only the state starts again.
            seedFrom(value, std::isfinite(newTime) ? newTime : lastTime_);
            return lastValue_;
        }

        template <std::floating_point T>
        T StateSpaceFilter<T>::filter(T value, double timeSeconds) {
            if (holdsNonFinite(value))
                return lastValue_;
            if (!std::isfinite(timeSeconds) || (initialised_ && timeSeconds < lastTime_)) {
                if (p_.outOfOrderTimestamps == TimestampPolicy::Throw)
                    throw std::invalid_argument("StateSpaceFilter::filter: timeSeconds must be finite and "
                                                "must not go backwards, got timeSeconds="
                                                + stateSpaceDetail::asText(timeSeconds)
                                                + ", previous timeSeconds="
                                                + stateSpaceDetail::asText(lastTime_));
                return reseedOrIgnore(value, timeSeconds);
            }
            // A first sample has nothing behind it, and a gap the pre-warped recursion has no
            // meaning across leaves nothing behind it either.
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
            if (holdsNonFinite(value))
                return lastValue_;
            if (!std::isfinite(dtSeconds) || dtSeconds < 0.0) {
                if (p_.outOfOrderTimestamps == TimestampPolicy::Throw)
                    throw std::invalid_argument("StateSpaceFilter::filterTimeStep: dtSeconds must be finite "
                                                "and must not be negative, got dtSeconds="
                                                + stateSpaceDetail::asText(dtSeconds)
                                                + ", previous timeSeconds="
                                                + stateSpaceDetail::asText(lastTime_));
                return reseedOrIgnore(value, lastTime_ + dtSeconds);
            }
            if (!initialised_ || isBeyondPrewarp(dtSeconds)) {
                seedFrom(value, lastTime_ + dtSeconds);
                return lastValue_;
            }
            advance(value, dtSeconds);
            lastTime_ += dtSeconds;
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
            // A state that is not finite would be permanent, and this overload cannot report it, so
            // it falls back to rest and lets the next sample seed the filter. Measured before this
            // check: resetState(NaN, 1, 0, 0) left every later output NaN, with the out-of-order
            // policy unable to fire because a NaN timestamp is never behind the one after it.
            if (!std::isfinite(timeSeconds) || !std::isfinite(static_cast<double>(value))
                || !std::isfinite(static_cast<double>(firstDerivative))
                || !std::isfinite(static_cast<double>(secondDerivative))) {
                resetState();
                return;
            }
            lastTime_ = timeSeconds;
            lastValue_ = value;
            // The raw value too, so that the next sample is filtered against the state it was given
            // rather than seeding over it.
            lastRawValue_ = value;
            lastFirstDerivative_ = firstDerivative;
            lastSecondDerivative_ = secondDerivative;
            initialised_ = true;
            lastInputFinite_ = true;
            // The state came from the caller rather than from a sample, so nothing was seeded.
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
