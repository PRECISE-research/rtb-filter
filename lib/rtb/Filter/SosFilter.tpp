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

#ifndef rtb_Filter_SosFilter_tpp
#define rtb_Filter_SosFilter_tpp

#include <cassert>
#include <cmath>
#include <complex>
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

#include "Polynomial.h"
#include "SosFilter.h"

namespace rtb {
    namespace filter {

        namespace detail {

            // Every number in a diagnostic is printed at max_digits10, so that the value named in
            // the message is the value the caller passed and not a six-digit rounding of it: a
            // cutoff of 500.0000001 at a sample rate of 1000 is rejected, and "got 500" would send
            // the reader looking in the wrong place.
            template <typename T>
            [[nodiscard]] inline std::string asText(T value) {
                std::ostringstream stream;
                stream << std::setprecision(std::numeric_limits<T>::max_digits10) << value;
                return stream.str();
            }
        }// namespace detail

        template <std::floating_point T>
        SosFilter<T>::SosFilter(const Parameters& parameters) {
            setParameters(parameters);
        }

        template <std::floating_point T>
        void SosFilter<T>::setParameters(const Parameters& parameters) {
            if (parameters.sections.empty())
                throw std::invalid_argument("SosFilter::setParameters: sections must not be empty, got "
                                            "sections.size()=0");
            if (!std::isfinite(parameters.sampleRateHz) || parameters.sampleRateHz <= 0.0)
                throw std::invalid_argument("SosFilter::setParameters: sampleRateHz must be finite and "
                                            "positive, got sampleRateHz="
                                            + detail::asText(parameters.sampleRateHz));

            for (std::size_t k = 0; k < parameters.sections.size(); ++k) {
                const BiquadCoefficients<T>& c = parameters.sections[k];
                const std::string where = "SosFilter::setParameters: section " + std::to_string(k) + " ";
                // Named one at a time rather than as "a coefficient": which of the five is wrong is
                // the whole of the diagnosis when a designer has produced one bad number.
                const T values[]{ c.b0, c.b1, c.b2, c.a1, c.a2 };
                const char* const names[]{ "b0", "b1", "b2", "a1", "a2" };
                for (std::size_t i = 0; i < 5; ++i) {
                    if (!std::isfinite(values[i]))
                        throw std::invalid_argument(where + "coefficient " + names[i] + " is not finite, got "
                                                    + names[i] + "=" + detail::asText(values[i]));
                }
                // Checked here and not left to the first NaN in the output: an unstable section
                // produces numbers that grow quietly for hundreds of samples before they overflow,
                // and by then the design that caused it is far away.
                if (!isStable(c))
                    throw std::invalid_argument(where + "is unstable: the Jury condition |a2| < 1 and "
                                                "|a1| < 1 + a2 fails, got a1=" + detail::asText(c.a1)
                                                + ", a2=" + detail::asText(c.a2));
            }

            // Both allocations happen before anything is stored, and the two stores are moves,
            // which a vector's move assignment makes noexcept. A std::bad_alloc from either
            // allocation therefore leaves the filter describing the design it already had, rather
            // than describing a design its sections do not implement.
            Parameters validated = parameters;
            std::vector<Biquad<T>> newSections(validated.sections.size());
            for (std::size_t k = 0; k < validated.sections.size(); ++k)
                newSections[k].setCoefficients(validated.sections[k]);

            p_ = std::move(validated);
            sections_ = std::move(newSections);
            resetState();
        }

        template <std::floating_point T>
        T SosFilter<T>::filter(T x) noexcept {
            if (!std::isfinite(x)) {
                lastInputFinite_ = false;
                return lastOutput_;
            }
            lastInputFinite_ = true;
            for (Biquad<T>& section : sections_)
                x = section.filter(x);
            lastOutput_ = x;
            return x;
        }

        template <std::floating_point T>
        void SosFilter<T>::process(std::span<const T> in, std::span<T> out) noexcept {
            assert(in.size() == out.size());
            // Sample i is read before sample i is written and no other sample is touched, which is
            // what makes this correct when the two spans are the same memory.
            for (std::size_t i = 0; i < in.size(); ++i)
                out[i] = filter(in[i]);
        }

        template <std::floating_point T>
        void SosFilter<T>::process(std::span<T> samples) noexcept {
            process(std::span<const T>(samples), samples);
        }

        template <std::floating_point T>
        void SosFilter<T>::resetState() noexcept {
            for (Biquad<T>& section : sections_)
                section.resetState();
            lastOutput_ = T{};
            lastInputFinite_ = true;
        }

        template <std::floating_point T>
        void SosFilter<T>::resetState(T steadyValue) noexcept {
            // A non-finite seed would be written straight into s1_ and s2_ of every section, and
            // from there into every later output, while filter() saw nothing but finite samples and
            // isLastInputFinite() went on reporting true -- the one failure the non-finite input
            // policy exists to prevent, arriving through the door marked "I trust this sample". A
            // seed that cannot be used is no seed, so this falls back to rest. It is also what
            // makes pass(values, SteadyState) safe when values.front() is a sensor dropout.
            if (!std::isfinite(steadyValue)) {
                resetState();
                return;
            }

            T level = steadyValue;
            for (Biquad<T>& section : sections_) {
                section.resetState(level);
                // What the next section sees is this section's settled OUTPUT, which is the input
                // times this section's DC gain. Reusing Biquad's own expression here would mean
                // calling filter() and advancing the state that was just seeded.
                const BiquadCoefficients<T>& c = section.getCoefficients();
                level = level * (c.b0 + c.b1 + c.b2) / (T{ 1 } + c.a1 + c.a2);
            }
            // The held output for a non-finite first sample is the settled one, not zero: a filter
            // that was told what it is starting from should not answer a dropout with 0.
            lastOutput_ = level;
            lastInputFinite_ = true;
        }

        template <std::floating_point T>
        std::vector<T> SosFilter<T>::pass(const std::vector<T>& values, InitialState initialState) {
            if (initialState == InitialState::SteadyState && !values.empty())
                resetState(values.front());
            else
                resetState();

            std::vector<T> filtered;
            filtered.reserve(values.size());
            for (T value : values)
                filtered.push_back(filter(value));
            return filtered;
        }

        template <std::floating_point T>
        std::complex<double> SosFilter<T>::getResponseAt(double radiansPerSample) const noexcept {
            std::complex<double> response(1.0, 0.0);
            for (const Biquad<T>& section : sections_)
                response *= section.getResponseAt(radiansPerSample);
            return response;
        }

        template <std::floating_point T>
        TransferFunction<T> SosFilter<T>::toTransferFunction() const {
            Polynomial<T> numerator({ T{ 1 } });
            Polynomial<T> denominator({ T{ 1 } });
            for (const BiquadCoefficients<T>& c : p_.sections) {
                numerator = multiply(numerator, Polynomial<T>({ c.b0, c.b1, c.b2 }));
                denominator = multiply(denominator, Polynomial<T>({ T{ 1 }, c.a1, c.a2 }));
            }
            return TransferFunction<T>(numerator, denominator, p_.sampleRateHz);
        }

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const SosFilter<T>& filter) {
            os << "SosFilter over " << filter.getParameters();
            const std::vector<Biquad<T>>& sections = filter.getSections();
            for (std::size_t k = 0; k < sections.size(); ++k)
                os << "\n  state [" << k << "] s1=" << sections[k].getState1()
                   << " s2=" << sections[k].getState2();
            os << "\n  lastInputFinite=" << (filter.isLastInputFinite() ? "true" : "false");
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
