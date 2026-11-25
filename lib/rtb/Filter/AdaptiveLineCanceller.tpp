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

#ifndef rtb_Filter_AdaptiveLineCanceller_tpp
#define rtb_Filter_AdaptiveLineCanceller_tpp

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
#include <utility>
#include <vector>

#include "AdaptiveLineCanceller.h"

namespace rtb {
    namespace filter {

        namespace adaptiveLineCancellerDetail {

            // max_digits10, so that the number named in a message is the number the caller passed:
            // a step size of 0.9999999999 is rejected by the round trip through a bandwidth, and
            // "got 1" would send the reader looking in the wrong place. A copy of the helper
            // SosFilter.tpp has, because there is nowhere shared to put it.
            [[nodiscard]] inline std::string asText(double value) {
                std::ostringstream stream;
                stream << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
                return stream.str();
            }

            inline constexpr double twoPi = 2.0 * std::numbers::pi;
        }// namespace adaptiveLineCancellerDetail

        template <std::floating_point T>
        AdaptiveLineCanceller<T>::AdaptiveLineCanceller() {
            setParameters(Parameters{});
        }

        template <std::floating_point T>
        AdaptiveLineCanceller<T>::AdaptiveLineCanceller(const Parameters& parameters) {
            setParameters(parameters);
        }

        template <std::floating_point T>
        void AdaptiveLineCanceller<T>::setParameters(const Parameters& parameters) {
            namespace text = adaptiveLineCancellerDetail;

            if (!std::isfinite(parameters.sampleRateHz) || parameters.sampleRateHz <= 0.0)
                throw std::invalid_argument("AdaptiveLineCanceller::setParameters: sampleRateHz must be "
                                            "finite and positive, got sampleRateHz="
                                            + text::asText(parameters.sampleRateHz));
            if (!std::isfinite(parameters.fundamentalHz) || parameters.fundamentalHz <= 0.0)
                throw std::invalid_argument("AdaptiveLineCanceller::setParameters: fundamentalHz must be "
                                            "finite and positive, got fundamentalHz="
                                            + text::asText(parameters.fundamentalHz));
            if (parameters.harmonics == 0)
                throw std::invalid_argument("AdaptiveLineCanceller::setParameters: harmonics must be at "
                                            "least 1, got harmonics=0");

            // Named one harmonic at a time rather than as a bound on the product: the answer to
            // six harmonics of 50 Hz at 500 Hz is usually to ask for four, not to resample.
            const double nyquistHz = 0.5 * parameters.sampleRateHz;
            for (std::size_t harmonic = 1; harmonic <= parameters.harmonics; ++harmonic) {
                const double harmonicHz = static_cast<double>(harmonic) * parameters.fundamentalHz;
                if (harmonicHz >= nyquistHz)
                    throw std::invalid_argument("AdaptiveLineCanceller::setParameters: harmonic "
                                                + std::to_string(harmonic) + " of fundamentalHz="
                                                + text::asText(parameters.fundamentalHz) + " lies at "
                                                + text::asText(harmonicHz)
                                                + " Hz, which is not below the Nyquist frequency "
                                                + text::asText(nyquistHz) + " Hz");
            }

            // Checked before the step size, because the step size bound below is a function of it.
            if (!std::isfinite(parameters.leakage) || parameters.leakage < 0.0 || parameters.leakage >= 1.0)
                throw std::invalid_argument("AdaptiveLineCanceller::setParameters: leakage must satisfy "
                                            "0 <= leakage < 1, got leakage="
                                            + text::asText(parameters.leakage));

            // The weight update's gain along the reference is (1 - leakage) - 2*stepSize*harmonics,
            // and the weights converge only while its modulus is below one. Just inside the bound
            // is stable but barely damped, so it is a bound and not a recommendation.
            const double stepSizeBound =
                (2.0 - parameters.leakage) / (2.0 * static_cast<double>(parameters.harmonics));
            if (!std::isfinite(parameters.stepSize) || parameters.stepSize <= 0.0
                || parameters.stepSize >= stepSizeBound)
                throw std::invalid_argument("AdaptiveLineCanceller::setParameters: stepSize must satisfy "
                                            "0 < stepSize < (2 - leakage)/(2*harmonics) = "
                                            + text::asText(stepSizeBound)
                                            + ", beyond which the weights diverge, got stepSize="
                                            + text::asText(parameters.stepSize)
                                            + " with harmonics=" + std::to_string(parameters.harmonics)
                                            + " and leakage=" + text::asText(parameters.leakage));

            // Both allocations happen before anything is stored and the two stores are noexcept
            // moves, so a std::bad_alloc leaves the canceller describing the design it had.
            std::vector<T> newWeights(2 * parameters.harmonics, T{});
            std::vector<T> newReference(2 * parameters.harmonics, T{});

            p_ = parameters;
            weights_ = std::move(newWeights);
            reference_ = std::move(newReference);
            twoStepSize_ = static_cast<T>(2.0 * p_.stepSize);
            retention_ = static_cast<T>(1.0 - p_.leakage);
            phaseIncrement_ = adaptiveLineCancellerDetail::twoPi * p_.fundamentalHz / p_.sampleRateHz;
            resetState();
        }

        template <std::floating_point T>
        T AdaptiveLineCanceller<T>::filter(T value) noexcept {
            if (!std::isfinite(value)) {
                lastInputFinite_ = false;
                return lastOutput_;
            }
            lastInputFinite_ = true;

            T estimate{};
            // reference_.size() and not p_.harmonics: a move empties the buffers and keeps the
            // parameters, and this way a moved-from canceller returns its input unchanged.
            const std::size_t harmonics = reference_.size() / 2;
            for (std::size_t harmonic = 0; harmonic < harmonics; ++harmonic) {
                // A multiple of the accumulated fundamental phase rather than one accumulator per
                // harmonic, which would drift apart.
                const double angle = phase_ * static_cast<double>(harmonic + 1);
                const std::size_t cosineIndex = 2 * harmonic;
                reference_[cosineIndex] = static_cast<T>(std::cos(angle));
                reference_[cosineIndex + 1] = static_cast<T>(std::sin(angle));
                estimate += weights_[cosineIndex] * reference_[cosineIndex]
                            + weights_[cosineIndex + 1] * reference_[cosineIndex + 1];
            }

            const T error = value - estimate;
            const T gain = twoStepSize_ * error;
            for (std::size_t i = 0; i < weights_.size(); ++i)
                weights_[i] = retention_ * weights_[i] + gain * reference_[i];

            // One subtraction is enough. phaseIncrement_ is 2*pi*f0/fs with f0 below Nyquist, so it
            // is below pi, and the accumulator was below 2*pi: the sum cannot reach 3*pi.
            phase_ += phaseIncrement_;
            if (phase_ >= adaptiveLineCancellerDetail::twoPi)
                phase_ -= adaptiveLineCancellerDetail::twoPi;

            estimate_ = estimate;
            lastOutput_ = error;
            return error;
        }

        template <std::floating_point T>
        void AdaptiveLineCanceller<T>::process(std::span<const T> in, std::span<T> out) noexcept {
            assert(in.size() == out.size());
            for (std::size_t i = 0; i < in.size(); ++i)
                out[i] = filter(in[i]);
        }

        template <std::floating_point T>
        void AdaptiveLineCanceller<T>::process(std::span<T> samples) noexcept {
            process(std::span<const T>(samples), samples);
        }

        template <std::floating_point T>
        void AdaptiveLineCanceller<T>::resetState() noexcept {
            for (T& weight : weights_)
                weight = T{};
            for (T& value : reference_)
                value = T{};
            phase_ = 0.0;
            estimate_ = T{};
            lastOutput_ = T{};
            lastInputFinite_ = true;
        }

        template <std::floating_point T>
        T AdaptiveLineCanceller<T>::getHarmonicAmplitude(std::size_t harmonic) const noexcept {
            if (harmonic == 0 || harmonic > weights_.size() / 2)
                return T{};
            const std::size_t cosineIndex = 2 * (harmonic - 1);
            // std::hypot rather than sqrt(wc*wc + ws*ws): the squares of a float weight pair can
            // underflow to zero for an amplitude that is itself perfectly representable.
            return std::hypot(weights_[cosineIndex], weights_[cosineIndex + 1]);
        }

        template <std::floating_point T>
        T AdaptiveLineCanceller<T>::getHarmonicPhase(std::size_t harmonic) const noexcept {
            if (harmonic == 0 || harmonic > weights_.size() / 2)
                return T{};
            const std::size_t cosineIndex = 2 * (harmonic - 1);
            // wc cos + ws sin = hypot(wc, ws) * cos(angle - atan2(ws, wc)), so the phase that makes
            // the estimate read as amplitude*cos(h w0 n + phase) is the NEGATED arc tangent.
            return std::atan2(-weights_[cosineIndex + 1], weights_[cosineIndex]);
        }

        inline double lineCancellerStepFromBandwidth(double bandwidthHz, double sampleRateHz) {
            namespace text = adaptiveLineCancellerDetail;

            if (!std::isfinite(sampleRateHz) || sampleRateHz <= 0.0)
                throw std::invalid_argument("lineCancellerStepFromBandwidth: sampleRateHz must be finite "
                                            "and positive, got sampleRateHz=" + text::asText(sampleRateHz));
            if (!std::isfinite(bandwidthHz) || bandwidthHz <= 0.0)
                throw std::invalid_argument("lineCancellerStepFromBandwidth: bandwidthHz must be finite "
                                            "and positive, got bandwidthHz=" + text::asText(bandwidthHz));

            const double stepSize = std::numbers::pi * bandwidthHz / sampleRateHz;
            // Rejected here so that the message can name the bandwidth the caller asked for. One is
            // the bound at ONE harmonic with no leakage, which is the most this helper can know, so
            // a step size it returns can still be refused by setParameters.
            if (stepSize >= 1.0)
                throw std::invalid_argument("lineCancellerStepFromBandwidth: bandwidthHz="
                                            + text::asText(bandwidthHz) + " at sampleRateHz="
                                            + text::asText(sampleRateHz) + " needs stepSize="
                                            + text::asText(stepSize)
                                            + ", which is not below 1; the widest notch at that rate is "
                                            + text::asText(sampleRateHz / std::numbers::pi)
                                            + " Hz at one harmonic with no leakage, and narrower in "
                                              "proportion to the harmonic count");
            return stepSize;
        }

        inline double lineCancellerBandwidth(double stepSize, double sampleRateHz) {
            namespace text = adaptiveLineCancellerDetail;

            if (!std::isfinite(sampleRateHz) || sampleRateHz <= 0.0)
                throw std::invalid_argument("lineCancellerBandwidth: sampleRateHz must be finite and "
                                            "positive, got sampleRateHz=" + text::asText(sampleRateHz));
            if (!std::isfinite(stepSize) || stepSize <= 0.0 || stepSize >= 1.0)
                throw std::invalid_argument("lineCancellerBandwidth: stepSize must satisfy "
                                            "0 < stepSize < 1, got stepSize=" + text::asText(stepSize));
            return stepSize * sampleRateHz / std::numbers::pi;
        }

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const AdaptiveLineCanceller<T>& canceller) {
            const typename AdaptiveLineCanceller<T>::Parameters& p = canceller.getParameters();
            os << "AdaptiveLineCanceller fundamentalHz=" << p.fundamentalHz
               << " sampleRateHz=" << p.sampleRateHz << " harmonics=" << p.harmonics
               << " stepSize=" << p.stepSize << " leakage=" << p.leakage
               << "\n  phaseRad=" << canceller.getPhase()
               << " interferenceEstimate=" << canceller.getInterferenceEstimate();
            for (std::size_t harmonic = 1; harmonic <= p.harmonics; ++harmonic) {
                const std::span<const T> weights = canceller.getWeights();
                os << "\n  harmonic " << harmonic << " cos=" << weights[2 * (harmonic - 1)]
                   << " sin=" << weights[2 * (harmonic - 1) + 1]
                   << " amplitude=" << canceller.getHarmonicAmplitude(harmonic)
                   << " phase=" << canceller.getHarmonicPhase(harmonic);
            }
            os << "\n  lastInputFinite=" << (canceller.isLastInputFinite() ? "true" : "false");
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
