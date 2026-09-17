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
            // A tap count the buffers cannot even index is a bad parameter, and the contract says a
            // bad parameter is a std::invalid_argument naming it: without this line SIZE_MAX leaves
            // std::vector to throw std::length_error, which names nothing. A count that is
            // representable but larger than the machine will allocate still arrives as
            // std::bad_alloc from the two allocations below, and that is deliberate -- it is a
            // resource failure and not a value the class can rule out.
            if (parameters.taps > weights_.max_size())
                throw std::invalid_argument(where + "taps must be at most "
                                            + std::to_string(weights_.max_size()) + ", got taps="
                                            + std::to_string(parameters.taps));
            if (!std::isfinite(parameters.stepSize))
                throw std::invalid_argument(where + "stepSize must be finite, got stepSize="
                                            + asText(parameters.stepSize));
            // The two rules do not share a range, and the message says which rule it is enforcing:
            // a step size that is fine for one is a divergence or a crawl in the other.
            if (parameters.normalisation == Normalisation::Power) {
                if (parameters.stepSize <= 0.0 || parameters.stepSize >= 2.0)
                    throw std::invalid_argument(where
                                                + "with Normalisation::Power the stepSize must be in "
                                                  "the open interval (0, 2), got stepSize="
                                                + asText(parameters.stepSize));
            } else {
                // The upper bound for unnormalised LMS is 1/(taps * E[u^2]), which depends on the
                // reference and so cannot be checked here. Only the sign can be, and the header
                // says where the rest of the bound lives.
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

            // Checked here and not left to the sample loop: with stepSize*leakage above 1 the decay
            // factor is negative, so every weight changes sign on every sample and the filter
            // oscillates instead of forgetting -- which reads as an unstable step size rather than
            // as the leakage it actually is. At exactly 1 the weights are zeroed every sample and
            // the canceller cancels nothing.
            const double leakFactor = 1.0 - parameters.stepSize * parameters.leakage;
            if (leakFactor <= 0.0)
                throw std::invalid_argument(where
                                            + "stepSize*leakage must be below 1 so that the weight "
                                              "decay factor 1 - stepSize*leakage stays positive, got "
                                              "leakage="
                                            + asText(parameters.leakage)
                                            + " with stepSize=" + asText(parameters.stepSize)
                                            + ", which gives " + asText(leakFactor));

            // Both allocations happen before anything is stored, and the two stores are moves,
            // which a vector's move assignment makes noexcept. A std::bad_alloc from either
            // therefore leaves the filter describing the parameters it already had, rather than
            // describing a tap count its buffers do not have.
            std::vector<T> newWeights(parameters.taps, T{});
            std::vector<T> newHistory(parameters.taps, T{});

            p_ = parameters;
            weights_ = std::move(newWeights);
            history_ = std::move(newHistory);
            leakFactor_ = static_cast<T>(leakFactor);
            // The LMS factor 2 is folded in here rather than written in the sample loop, so that
            // the two rules share one multiply and the loop has nothing to branch on but the
            // denominator.
            step_ = static_cast<T>(parameters.normalisation == Normalisation::Power
                                       ? parameters.stepSize
                                       : 2.0 * parameters.stepSize);
            regularisation_ = static_cast<T>(parameters.regularisation);
            resetState();
        }

        template <std::floating_point T>
        T LmsFilter<T>::filter(T desired, T reference) noexcept {
            // Both arguments, because either one poisons the weights: a non-finite reference enters
            // the window and multiplies every future update, and a non-finite desired arrives as a
            // non-finite error and does the same.
            if (!std::isfinite(desired) || !std::isfinite(reference)) {
                lastInputFinite_ = false;
                return error_;
            }
            lastInputFinite_ = true;

            const std::size_t taps = history_.size();
            // Only reachable on a moved-from object, whose buffers a move assignment empties. The
            // alternative is an index of SIZE_MAX two lines below.
            if (taps == 0) {
                estimate_ = T{};
                error_ = desired;
                return desired;
            }

            // The window walks BACKWARDS, so that the newest sample sits at writeIndex_ and the
            // samples from there to the end of the buffer, then from the start back to writeIndex_,
            // are the taps in order. That is what lets both loops below run over two contiguous
            // runs with no modulo per tap.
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
            // A running sum that is not finite, or that has gone below zero, is recomputed on the
            // spot and not at the next interval, because either one is a canceller that has stopped
            // learning: the denominator guard below refuses the update, and nothing in the API says
            // so. The unusable value is reachable from finite inputs alone -- a reference sample
            // whose square overflows leaves power_ at +inf, and the eviction taps samples later
            // computes inf - inf, which is a NaN that the incremental form can never clear.
            // Measured before this line existed: one float reference sample of 1e30 among ordinary
            // ones froze the weights for the whole rest of the run while isLastInputFinite() went
            // on reporting true.
            const bool powerIsUnusable = !std::isfinite(power_) || power_ < T{};
            if (powerIsUnusable
                || (p_.powerRefreshInterval != 0 && sinceRefresh_ >= p_.powerRefreshInterval)) {
                // O(taps) once every powerRefreshInterval samples, so O(taps/interval) amortised.
                // At the default 4096 that is a fraction of a multiply per sample, and it allocates
                // nothing, so the real-time contract holds. The repair arm is O(taps) on every
                // sample for which the exact sum is itself infinite, which is the taps samples an
                // overflowing reference spends inside the window and no longer.
                T exact{};
                for (const T value : history_)
                    exact += value * value;
                power_ = exact;
                sinceRefresh_ = 0;
            }

            T gain{};
            if (p_.normalisation == Normalisation::Power) {
                const T denominator = regularisation_ + power_;
                // Written as a positive test so that a NaN denominator skips the update instead of
                // taking it. A denominator that is not positive means a silent reference with no
                // regularisation, or a running sum that has drifted below zero: either way there is
                // no step to take, and dividing would put an infinity into every weight.
                if (denominator > T{})
                    gain = step_ / denominator;
            } else {
                gain = step_;
            }

            // One loop for both rules, and it runs even when gain is zero, because the leakage is
            // part of it: a filter that is not adapting should still be forgetting.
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
            // Sample i is read from both inputs before sample i is written and no other sample is
            // touched, which is what makes this correct when out aliases either input.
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
                // The same argument as SosFilter's non-finite steady-state seed: this value goes
                // straight into the estimate and from there into every later weight, while
                // filter() sees nothing but finite samples and isLastInputFinite() goes on
                // reporting true.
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
