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

#ifndef rtb_Filter_CombFilter_tpp
#define rtb_Filter_CombFilter_tpp

#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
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
#include <utility>
#include <vector>

#include "CombFilter.h"

namespace rtb {
    namespace filter {

        namespace detail {

            // Named apart from SosFilter.tpp's detail::asText rather than shared with it: one name
            // defined twice in two headers that are routinely included together is a redefinition.
            // max_digits10, so that the number named in a message is the number that was passed.
            template <typename T>
            [[nodiscard]] inline std::string combValueText(T value) {
                std::ostringstream stream;
                stream << std::setprecision(std::numeric_limits<T>::max_digits10) << value;
                return stream.str();
            }

            // Six significant digits, for the two DERIVED numbers in the integer-delay message:
            // 16.6667 and 58.8235 make their point and the full expansions do not make it better.
            [[nodiscard]] inline std::string combShortText(double value) {
                std::ostringstream stream;
                stream << value;
                return stream.str();
            }
        }// namespace detail

        template <std::floating_point T>
        CombFilter<T>::CombFilter() {
            setParameters(Parameters{});
        }

        template <std::floating_point T>
        CombFilter<T>::CombFilter(const Parameters& parameters) {
            setParameters(parameters);
        }

        template <std::floating_point T>
        void CombFilter<T>::setParameters(const Parameters& parameters) {
            const std::string where = "CombFilter::setParameters: ";
            if (!std::isfinite(parameters.sampleRateHz) || parameters.sampleRateHz <= 0.0)
                throw std::invalid_argument(where + "sampleRateHz must be finite and positive, got "
                                            "sampleRateHz=" + detail::combValueText(parameters.sampleRateHz));
            if (!std::isfinite(parameters.fundamentalHz) || parameters.fundamentalHz <= 0.0)
                throw std::invalid_argument(where + "fundamentalHz must be finite and positive, got "
                                            "fundamentalHz="
                                            + detail::combValueText(parameters.fundamentalHz));
            // At or above Nyquist the delay would be two samples or fewer and the harmonic series
            // would be the one feature the design already has at DC.
            if (parameters.fundamentalHz >= 0.5 * parameters.sampleRateHz)
                throw std::invalid_argument(where + "fundamentalHz must be below Nyquist, got fundamentalHz="
                                            + detail::combValueText(parameters.fundamentalHz)
                                            + " with sampleRateHz="
                                            + detail::combValueText(parameters.sampleRateHz)
                                            + ", so Nyquist="
                                            + detail::combValueText(0.5 * parameters.sampleRateHz));
            if (!std::isfinite(parameters.integerDelayTolerance) || parameters.integerDelayTolerance < 0.0)
                throw std::invalid_argument(where + "integerDelayTolerance must be finite and "
                                            "non-negative, got integerDelayTolerance="
                                            + detail::combValueText(parameters.integerDelayTolerance));
            if (!std::isfinite(parameters.feedback) || parameters.feedback < 0.0
                || parameters.feedback >= 1.0)
                throw std::invalid_argument(where + "feedback must satisfy 0 <= feedback < 1, got feedback="
                                            + detail::combValueText(parameters.feedback));

            const double ratio = parameters.sampleRateHz / parameters.fundamentalHz;
            // Nothing above bounds the ratio, so a fundamental in the wrong unit can ask for a
            // delay line of 1e303 samples, which the cast to std::size_t below cannot represent.
            // Ten million samples is a 160 MB pair of delay lines and, at 1 MHz, 0.1 Hz.
            constexpr std::size_t maximumDelaySamples = 10000000;
            if (ratio > static_cast<double>(maximumDelaySamples))
                throw std::invalid_argument(
                    where + "sampleRateHz/fundamentalHz asks for a delay line of "
                    + detail::combShortText(ratio) + " samples, more than the supported "
                    + std::to_string(maximumDelaySamples) + "; got sampleRateHz="
                    + detail::combValueText(parameters.sampleRateHz) + ", fundamentalHz="
                    + detail::combValueText(parameters.fundamentalHz));

            const double rounded = std::round(ratio);
            const double deviation = std::abs(ratio - rounded);
            // The deviation is printed as well as the ratio: six significant digits of
            // 39.9999999999992 are "40", and "must be an integer ... gives 40" says nothing.
            if (deviation > parameters.integerDelayTolerance)
                throw std::invalid_argument(
                    where + "sampleRateHz/fundamentalHz must be an integer; sampleRateHz="
                    + detail::combValueText(parameters.sampleRateHz) + ", fundamentalHz="
                    + detail::combValueText(parameters.fundamentalHz) + " gives "
                    + detail::combShortText(ratio) + ", which is off a whole number by "
                    + detail::combValueText(deviation) + " with integerDelayTolerance="
                    + detail::combValueText(parameters.integerDelayTolerance)
                    + ". The nearest exact fundamental at this rate is "
                    + detail::combShortText(parameters.sampleRateHz / rounded)
                    + " Hz. For an arbitrary fundamental use harmonicNotchBank() or "
                      "AdaptiveLineCanceller().");

            // fundamentalHz < sampleRateHz/2 makes ratio > 2, so the delay is at least two samples
            // and the cast cannot produce 0; the bound above keeps it from overflowing.
            const std::size_t delaySamples = static_cast<std::size_t>(rounded);

            const bool isFeedback = (parameters.form == Form::Feedback);
            const bool isNotching = (parameters.response == Response::Notching);
            // The feedforward forms have no r, which is what makes the sample loop one expression
            // for all four combinations.
            const double r = isFeedback ? parameters.feedback : 0.0;
            // The bound above is on the double the caller wrote; the filter runs on that double
            // rounded to T. A feedback within half a unit in the last place of T below 1 rounds to
            // exactly 1, a pole on the unit circle, and resetState(steadyValue) then divides by 0.
            if (!(static_cast<T>(r) < T{ 1 }))
                throw std::invalid_argument(where + "feedback must stay below 1 once rounded to the "
                                                    "sample type, got feedback="
                                            + detail::combValueText(parameters.feedback)
                                            + ", which rounds to 1");
            // g makes |H| exactly 1 where the comb is meant to pass.
            const double gain = isFeedback ? (isNotching ? (1.0 + r) / 2.0 : (1.0 - r) / 2.0) : 0.5;
            const double bandwidth = isFeedback ? (1.0 - r) * parameters.fundamentalHz / std::numbers::pi
                                                : parameters.fundamentalHz / 2.0;

            // Both allocations happen before anything is stored and the two stores are noexcept
            // moves, so a std::bad_alloc leaves the filter describing the design it already had.
            std::vector<T> newDelayX(delaySamples, T{});
            std::vector<T> newDelayY(delaySamples, T{});

            p_ = parameters;
            delayX_ = std::move(newDelayX);
            delayY_ = std::move(newDelayY);
            gain_ = static_cast<T>(gain);
            numeratorSign_ = isNotching ? T{ -1 } : T{ 1 };
            feedback_ = static_cast<T>(r);
            bandwidthHz_ = bandwidth;
            resetState();
        }

        template <std::floating_point T>
        double CombFilter<T>::getPoleRadius() const noexcept {
            if (p_.form == Form::Feedforward)
                return 0.0;
            return std::pow(p_.feedback, 1.0 / static_cast<double>(delayX_.size()));
        }

        template <std::floating_point T>
        T CombFilter<T>::filter(T x) noexcept {
            if (!std::isfinite(x)) {
                lastInputFinite_ = false;
                return lastOutput_;
            }
            lastInputFinite_ = true;
            // Only reachable on a moved-from object, whose delay line is gone: pass the input through.
            if (delayX_.empty()) {
                lastOutput_ = x;
                return x;
            }
            const std::size_t index = readWriteIndex_;
            // One expression for all four transfer functions: numeratorSign_ places the zeros and
            // feedback_ is 0 for the feedforward forms.
            const T y = gain_ * (x + numeratorSign_ * delayX_[index]) + feedback_ * delayY_[index];
            delayX_[index] = x;
            delayY_[index] = y;
            // A comparison and not a modulo: D is a run-time value, so % would put an integer
            // division in the sample loop.
            const std::size_t next = index + 1;
            readWriteIndex_ = (next < delayX_.size()) ? next : 0;
            lastOutput_ = y;
            return y;
        }

        template <std::floating_point T>
        void CombFilter<T>::process(std::span<const T> in, std::span<T> out) noexcept {
            assert(in.size() == out.size());
            for (std::size_t i = 0; i < in.size(); ++i)
                out[i] = filter(in[i]);
        }

        template <std::floating_point T>
        void CombFilter<T>::process(std::span<T> samples) noexcept {
            process(std::span<const T>(samples), samples);
        }

        template <std::floating_point T>
        void CombFilter<T>::resetState() noexcept {
            std::fill(delayX_.begin(), delayX_.end(), T{});
            std::fill(delayY_.begin(), delayY_.end(), T{});
            readWriteIndex_ = 0;
            lastOutput_ = T{};
            lastInputFinite_ = true;
        }

        template <std::floating_point T>
        void CombFilter<T>::resetState(T steadyValue) noexcept {
            if (!std::isfinite(steadyValue)) {
                resetState();
                return;
            }
            // H(z=1): 0 for either notching form and exactly 1 for either peaking form.
            // 1 - feedback_ is never 0, because setParameters rejects a feedback that is 1 or more
            // as written or once rounded to T.
            const T dcGain = gain_ * (T{ 1 } + numeratorSign_) / (T{ 1 } - feedback_);
            const T settled = steadyValue * dcGain;
            std::fill(delayX_.begin(), delayX_.end(), steadyValue);
            std::fill(delayY_.begin(), delayY_.end(), settled);
            readWriteIndex_ = 0;
            // A filter that was told what it is starting from should not answer a dropout with 0.
            lastOutput_ = settled;
            lastInputFinite_ = true;
        }

        template <std::floating_point T>
        std::complex<double> CombFilter<T>::getResponseAt(double radiansPerSample) const noexcept {
            const double angle = radiansPerSample * static_cast<double>(delayX_.size());
            const std::complex<double> delayed(std::cos(angle), -std::sin(angle));
            const std::complex<double> numerator =
                static_cast<double>(gain_) * (1.0 + static_cast<double>(numeratorSign_) * delayed);
            const std::complex<double> denominator = 1.0 - static_cast<double>(feedback_) * delayed;
            return numerator / denominator;
        }

        inline double combBandwidthFromFeedback(double fundamentalHz, double feedback) {
            const std::string where = "combBandwidthFromFeedback: ";
            if (!std::isfinite(fundamentalHz) || fundamentalHz <= 0.0)
                throw std::invalid_argument(where + "fundamentalHz must be finite and positive, got "
                                            "fundamentalHz=" + detail::combValueText(fundamentalHz));
            if (!std::isfinite(feedback) || feedback < 0.0 || feedback >= 1.0)
                throw std::invalid_argument(where + "feedback must satisfy 0 <= feedback < 1, got feedback="
                                            + detail::combValueText(feedback));
            return (1.0 - feedback) * fundamentalHz / std::numbers::pi;
        }

        inline double combFeedbackFromBandwidth(double fundamentalHz, double bandwidthHz) {
            const std::string where = "combFeedbackFromBandwidth: ";
            if (!std::isfinite(fundamentalHz) || fundamentalHz <= 0.0)
                throw std::invalid_argument(where + "fundamentalHz must be finite and positive, got "
                                            "fundamentalHz=" + detail::combValueText(fundamentalHz));
            if (!std::isfinite(bandwidthHz) || bandwidthHz <= 0.0)
                throw std::invalid_argument(where + "bandwidthHz must be finite and positive, got "
                                            "bandwidthHz=" + detail::combValueText(bandwidthHz));
            const double feedback = 1.0 - std::numbers::pi * bandwidthHz / fundamentalHz;
            // r = 0 is a filter with no feedback, whose true -3 dB width is fundamentalHz/2 and not
            // the fundamentalHz/pi this inverse claims: the narrow-comb approximation has stopped
            // meaning anything well before here.
            if (feedback <= 0.0)
                throw std::invalid_argument(where + "bandwidthHz must be below fundamentalHz/pi, got "
                                            "bandwidthHz=" + detail::combValueText(bandwidthHz)
                                            + " with fundamentalHz=" + detail::combValueText(fundamentalHz)
                                            + ", so fundamentalHz/pi="
                                            + detail::combValueText(fundamentalHz / std::numbers::pi)
                                            + " and feedback would be "
                                            + detail::combValueText(feedback));
            return feedback;
        }

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const CombFilter<T>& filter) {
            const typename CombFilter<T>::Parameters& p = filter.getParameters();
            os << "CombFilter "
               << (p.form == CombFilter<T>::Form::Feedback ? "feedback" : "feedforward") << " "
               << (p.response == CombFilter<T>::Response::Notching ? "notching" : "peaking")
               << " fundamentalHz=" << p.fundamentalHz << " sampleRateHz=" << p.sampleRateHz
               << "\n  delaySamples=" << filter.getDelaySamples() << " feedback=" << p.feedback
               << " poleRadius=" << filter.getPoleRadius()
               << " bandwidthHz=" << filter.getNotchBandwidthHz()
               << "\n  lastInputFinite=" << (filter.isLastInputFinite() ? "true" : "false");
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
