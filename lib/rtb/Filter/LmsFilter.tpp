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

#ifndef rtb_Filter_LmsFilter_tpp
#define rtb_Filter_LmsFilter_tpp

#include <cassert>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <ostream>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "LmsFilter.h"

namespace rtb {
    namespace filter {

        template <std::floating_point T>
        std::string LmsFilter<T>::asText(double value) {
            std::ostringstream stream;
            stream << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
            return stream.str();
        }

        template <std::floating_point T>
        LmsFilter<T>::LmsFilter() {
            setParameters(Parameters{});
        }

        template <std::floating_point T>
        LmsFilter<T>::LmsFilter(const Parameters& parameters) {
            setParameters(parameters);
        }

        template <std::floating_point T>
        void LmsFilter<T>::setParameters(const Parameters& parameters) {
            const std::string where = "LmsFilter::setParameters: ";
            if (parameters.taps == 0)
                throw std::invalid_argument(where + "taps must be at least 1, got taps=0");
            // Without this, SIZE_MAX leaves std::vector to throw std::length_error, which names
            // nothing. A std::bad_alloc from the allocations below is left alone: that is a
            // resource failure and not a value the class can rule out.
            if (parameters.taps > weights_.max_size())
                throw std::invalid_argument(where + "taps must be at most "
                                            + std::to_string(weights_.max_size()) + ", got taps="
                                            + std::to_string(parameters.taps));
            if (!std::isfinite(parameters.stepSize))
                throw std::invalid_argument(where + "stepSize must be finite, got stepSize="
                                            + asText(parameters.stepSize));
            // The message says which rule it is enforcing: a step size that is fine for one is a
            // divergence or a crawl in the other.
            if (parameters.normalisation == Normalisation::Power) {
                if (parameters.stepSize <= 0.0 || parameters.stepSize >= 2.0)
                    throw std::invalid_argument(where
                                                + "with Normalisation::Power the stepSize must be in "
                                                  "the open interval (0, 2), got stepSize="
                                                + asText(parameters.stepSize));
            } else {
                // The unnormalised bound 1/(taps * E[u^2]) depends on the reference, so only the
                // sign can be checked here.
                if (parameters.stepSize <= 0.0)
                    throw std::invalid_argument(where
                                                + "with Normalisation::None the stepSize must be "
                                                  "positive and below 1/(taps * mean square of the "
                                                  "reference), got stepSize="
                                                + asText(parameters.stepSize));
            }
            if (!std::isfinite(parameters.leakage) || parameters.leakage < 0.0)
                throw std::invalid_argument(where + "leakage must be finite and not negative, got leakage="
                                            + asText(parameters.leakage));
            if (!std::isfinite(parameters.regularisation) || parameters.regularisation < 0.0)
                throw std::invalid_argument(where
                                            + "regularisation must be finite and not negative, got "
                                              "regularisation="
                                            + asText(parameters.regularisation));

            // Above 1 the decay factor is negative, so every weight changes sign on every sample
            // and the filter oscillates instead of forgetting; at exactly 1 the weights are zeroed
            // every sample and the canceller cancels nothing.
            const double leakFactor = 1.0 - parameters.stepSize * parameters.leakage;
            if (leakFactor <= 0.0)
                throw std::invalid_argument(where
                                            + "stepSize*leakage must be below 1 so that the weight "
                                              "decay factor 1 - stepSize*leakage stays positive, got "
                                              "leakage="
                                            + asText(parameters.leakage)
                                            + " with stepSize=" + asText(parameters.stepSize)
                                            + ", which gives " + asText(leakFactor));

            // Both allocations happen before anything is stored and the two stores are noexcept
            // moves, so a std::bad_alloc leaves the filter describing the parameters it had.
            std::vector<T> newWeights(parameters.taps, T{});
            std::vector<T> newHistory(parameters.taps, T{});

            p_ = parameters;
            weights_ = std::move(newWeights);
            history_ = std::move(newHistory);
            leakFactor_ = static_cast<T>(leakFactor);
            // The LMS factor 2 is folded in here, so that the two rules share one multiply and the
            // sample loop has nothing to branch on but the denominator.
            step_ = static_cast<T>(parameters.normalisation == Normalisation::Power
                                       ? parameters.stepSize
                                       : 2.0 * parameters.stepSize);
            regularisation_ = static_cast<T>(parameters.regularisation);
            resetState();
        }

        template <std::floating_point T>
        T LmsFilter<T>::filter(T desired, T reference) noexcept {
            // Both arguments, because either one poisons the weights.
            if (!std::isfinite(desired) || !std::isfinite(reference)) {
                lastInputFinite_ = false;
                return error_;
            }
            lastInputFinite_ = true;

            const std::size_t taps = history_.size();
            // Only reachable on a moved-from object; the alternative is an index of SIZE_MAX below.
            if (taps == 0) {
                estimate_ = T{};
                error_ = desired;
                return desired;
            }

            // The window walks BACKWARDS, so that the taps in order are the samples from
            // writeIndex_ to the end of the buffer and then from the start back to writeIndex_:
            // two contiguous runs, and no modulo per tap.
            writeIndex_ = (writeIndex_ == 0 ? taps : writeIndex_) - 1;
            const T evicted = history_[writeIndex_];
            history_[writeIndex_] = reference;

            T estimate{};
            std::size_t k = 0;
            for (std::size_t i = writeIndex_; i < taps; ++i, ++k)
                estimate += weights_[k] * history_[i];
            for (std::size_t i = 0; i < writeIndex_; ++i, ++k)
                estimate += weights_[k] * history_[i];
            const T error = desired - estimate;

            power_ += reference * reference - evicted * evicted;
            ++sinceRefresh_;
            // Recomputed on the spot and not at the next interval, because either state is a
            // canceller that has stopped learning and nothing in the API says so. Both are
            // reachable from finite inputs alone: a reference sample whose square overflows leaves
            // power_ at +inf, and the eviction taps samples later computes inf - inf. Measured
            // before this line existed, one float sample of 1e30 among ordinary ones froze the
            // weights for the rest of the run while isLastInputFinite() reported true.
            const bool powerIsUnusable = !std::isfinite(power_) || power_ < T{};
            if (powerIsUnusable
                || (p_.powerRefreshInterval != 0 && sinceRefresh_ >= p_.powerRefreshInterval)) {
                // O(taps/interval) amortised, and it allocates nothing.
                T exact{};
                for (const T value : history_)
                    exact += value * value;
                power_ = exact;
                sinceRefresh_ = 0;
            }

            T gain{};
            if (p_.normalisation == Normalisation::Power) {
                const T denominator = regularisation_ + power_;
                // A positive test, so that a NaN denominator skips the update instead of taking it
                // and putting an infinity into every weight.
                if (denominator > T{})
                    gain = step_ / denominator;
            } else {
                gain = step_;
            }

            // It runs even when gain is zero, because the leakage is part of it: a filter that is
            // not adapting should still be forgetting.
            const T scaled = gain * error;
            k = 0;
            for (std::size_t i = writeIndex_; i < taps; ++i, ++k)
                weights_[k] = leakFactor_ * weights_[k] + scaled * history_[i];
            for (std::size_t i = 0; i < writeIndex_; ++i, ++k)
                weights_[k] = leakFactor_ * weights_[k] + scaled * history_[i];

            estimate_ = estimate;
            error_ = error;
            return error;
        }

        template <std::floating_point T>
        void LmsFilter<T>::process(std::span<const T> desired, std::span<const T> reference,
                                   std::span<T> out) noexcept {
            assert(desired.size() == reference.size());
            assert(desired.size() == out.size());
            for (std::size_t i = 0; i < desired.size(); ++i)
                out[i] = filter(desired[i], reference[i]);
        }

        template <std::floating_point T>
        void LmsFilter<T>::resetState() noexcept {
            for (T& weight : weights_)
                weight = T{};
            for (T& sample : history_)
                sample = T{};
            writeIndex_ = 0;
            sinceRefresh_ = 0;
            estimate_ = T{};
            error_ = T{};
            power_ = T{};
            lastInputFinite_ = true;
        }

        template <std::floating_point T>
        void LmsFilter<T>::setWeights(std::span<const T> weights) {
            if (weights.size() != weights_.size())
                throw std::invalid_argument("LmsFilter::setWeights: one weight per tap is required, got "
                                            "weights.size()="
                                            + std::to_string(weights.size())
                                            + " with taps=" + std::to_string(weights_.size()));
            for (std::size_t k = 0; k < weights.size(); ++k) {
                // It would go straight into the estimate and from there into every later weight,
                // while filter() saw nothing but finite samples.
                if (!std::isfinite(weights[k]))
                    throw std::invalid_argument("LmsFilter::setWeights: weight " + std::to_string(k)
                                                + " is not finite, got " + asText(static_cast<double>(weights[k])));
            }
            for (std::size_t k = 0; k < weights.size(); ++k)
                weights_[k] = weights[k];
        }

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const LmsFilter<T>& filter) {
            const typename LmsFilter<T>::Parameters& p = filter.getParameters();
            os << "LmsFilter taps=" << p.taps << " stepSize=" << p.stepSize << " normalisation="
               << (p.normalisation == LmsFilter<T>::Normalisation::Power ? "Power" : "None")
               << " leakage=" << p.leakage << " regularisation=" << p.regularisation
               << " powerRefreshInterval=" << p.powerRefreshInterval;
            const std::span<const T> weights = filter.getWeights();
            for (std::size_t k = 0; k < weights.size(); ++k)
                os << "\n  weight [" << k << "] = " << weights[k];
            os << "\n  estimate=" << filter.getEstimate()
               << " referencePower=" << filter.getReferencePower()
               << " lastInputFinite=" << (filter.isLastInputFinite() ? "true" : "false");
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
