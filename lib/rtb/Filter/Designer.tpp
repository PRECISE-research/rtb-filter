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

#ifndef rtb_Filter_Designer_tpp
#define rtb_Filter_Designer_tpp

#include <cmath>
#include <concepts>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "Designer.h"
#include "Types.h"

namespace rtb {
    namespace filter {

        // Argument checking, shared by every entry point above. It is here rather than in the
        // header because it is not part of the interface: what the interface promises is the throw
        // and the message, which Designer.h states once.
        //
        // Every check is written as the POSITIVE condition the argument has to satisfy, so that a
        // NaN fails it. "0 < cutoffHz < nyquist" rejects a NaN cutoff; the negation
        // "cutoffHz <= 0 || cutoffHz >= nyquist" would let it through, and a NaN cutoff produces a
        // design of NaNs that only shows up as a filter whose output never recovers.
        namespace detail {

            // Diagnostics print at max_digits10 so that the value in the message is the value the
            // caller passed and not a six-digit rounding of it: a cutoff of 500.0000001 at a sample
            // rate of 1000 is rejected, and "got cutoffHz=500" would send the reader looking in the
            // wrong place.
            //
            // Deliberately not shared with SosFilter.tpp's detail::asText, which does the same job
            // for the same reason. Neither header includes the other, and a shared spelling in
            // rtb::filter::detail would be defined twice in any translation unit that includes
            // both. One short function in each is cheaper than a third header to hold it.
            [[nodiscard]] inline std::string designerText(double value) {
                std::ostringstream stream;
                stream << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
                return stream.str();
            }

            inline void validateOrder(const char* designer, std::size_t order) {
                if (order < 1)
                    throw std::invalid_argument(std::string(designer) + ": order must be at least 1, got order="
                                                + std::to_string(order));
            }

            inline void validateSampleRate(const char* designer, double sampleRateHz) {
                if (!(sampleRateHz > 0.0) || !std::isfinite(sampleRateHz))
                    throw std::invalid_argument(std::string(designer)
                                                + ": sampleRateHz must be finite and positive, got sampleRateHz="
                                                + designerText(sampleRateHz));
            }

            inline void validateCutoff(const char* designer, double cutoffHz, double sampleRateHz) {
                const double nyquistHz = 0.5 * sampleRateHz;
                if (!(cutoffHz > 0.0 && cutoffHz < nyquistHz))
                    throw std::invalid_argument(std::string(designer)
                                                + ": cutoffHz must satisfy 0 < cutoffHz < sampleRateHz/2, got cutoffHz="
                                                + designerText(cutoffHz) + ", sampleRateHz="
                                                + designerText(sampleRateHz));
            }

            inline void validateQualityFactor(const char* designer, double qualityFactor) {
                if (!(qualityFactor > 0.0) || !std::isfinite(qualityFactor))
                    throw std::invalid_argument(std::string(designer)
                                                + ": qualityFactor must be finite and positive, got qualityFactor="
                                                + designerText(qualityFactor));
            }

            // The last check, and the one that is not about the arguments: what came out. A design
            // whose coefficients are finite and whose every section passes the Jury condition is
            // one SosFilter will accept, so a caller never has to find out at setParameters that
            // the designer handed it something it cannot run. Both failures are unreachable for
            // arguments that passed the checks above -- which is the point of asserting them here,
            // where an arithmetic mistake in a new design is caught by every existing test rather
            // than by whichever one happens to look at the coefficients.
            template <std::floating_point T>
            void validateDesign(const char* designer, const SosParameters<T>& design) {
                for (std::size_t k = 0; k < design.sections.size(); ++k) {
                    const BiquadCoefficients<T>& section = design.sections[k];
                    const T values[]{ section.b0, section.b1, section.b2, section.a1, section.a2 };
                    const char* const names[]{ "b0", "b1", "b2", "a1", "a2" };
                    for (std::size_t i = 0; i < 5; ++i) {
                        if (!std::isfinite(values[i]))
                            throw std::invalid_argument(std::string(designer) + ": section " + std::to_string(k)
                                                        + " coefficient " + names[i] + " is not finite, got "
                                                        + names[i] + "=" + designerText(static_cast<double>(values[i])));
                    }
                    if (!isStable(section))
                        throw std::invalid_argument(std::string(designer) + ": section " + std::to_string(k)
                                                    + " is unstable, got a1="
                                                    + designerText(static_cast<double>(section.a1)) + ", a2="
                                                    + designerText(static_cast<double>(section.a2)));
                }
            }
        }// namespace detail

        inline std::vector<double> butterworthDampingRatios(std::size_t order) {
            const std::size_t pairCount = order / 2;
            std::vector<double> dampingRatios;
            dampingRatios.reserve(pairCount);
            // Written as 2N rather than N so that the halves of the angle are exact: the ratio in
            // the cosine is a quotient of small integers either way, and this spelling keeps the
            // (N mod 2) offset visible as the whole difference from the even-order formula.
            const double twiceOrder = 2.0 * static_cast<double>(order);
            const double oddOffset = static_cast<double>(order % 2);
            for (std::size_t k = 0; k < pairCount; ++k) {
                const double numerator = 2.0 * static_cast<double>(k) + 1.0 + oddOffset;
                dampingRatios.push_back(std::cos(std::numbers::pi * numerator / twiceOrder));
            }
            return dampingRatios;
        }

        inline std::vector<double> butterworthQualityFactors(std::size_t order) {
            std::vector<double> qualityFactors(butterworthDampingRatios(order));
            for (double& value : qualityFactors)
                value = 1.0 / (2.0 * value);
            return qualityFactors;
        }

        template <std::floating_point T>
        BiquadCoefficients<T> lowPassBiquad(double cutoffHz, double sampleRateHz, double qualityFactor) {
            detail::validateSampleRate("lowPassBiquad", sampleRateHz);
            detail::validateCutoff("lowPassBiquad", cutoffHz, sampleRateHz);
            detail::validateQualityFactor("lowPassBiquad", qualityFactor);
            const double k = std::tan(std::numbers::pi * cutoffHz / sampleRateHz);
            const double kSquared = k * k;
            const double normalisation = 1.0 / (1.0 + k / qualityFactor + kSquared);
            BiquadCoefficients<T> section;
            section.b0 = static_cast<T>(kSquared * normalisation);
            section.b1 = static_cast<T>(2.0 * kSquared * normalisation);
            section.b2 = section.b0;
            section.a1 = static_cast<T>(2.0 * (kSquared - 1.0) * normalisation);
            section.a2 = static_cast<T>((1.0 - k / qualityFactor + kSquared) * normalisation);
            return section;
        }

        template <std::floating_point T>
        BiquadCoefficients<T> firstOrderLowPassBiquad(double cutoffHz, double sampleRateHz) {
            detail::validateSampleRate("firstOrderLowPassBiquad", sampleRateHz);
            detail::validateCutoff("firstOrderLowPassBiquad", cutoffHz, sampleRateHz);
            const double k = std::tan(std::numbers::pi * cutoffHz / sampleRateHz);
            const double normalisation = 1.0 / (k + 1.0);
            BiquadCoefficients<T> section;
            section.b0 = static_cast<T>(k * normalisation);
            section.b1 = section.b0;
            section.b2 = T{ 0 };
            section.a1 = static_cast<T>((k - 1.0) * normalisation);
            section.a2 = T{ 0 };
            return section;
        }

        template <std::floating_point T>
        SosParameters<T> butterworthLowPass(std::size_t order, double cutoffHz, double sampleRateHz) {
            detail::validateOrder("butterworthLowPass", order);
            detail::validateSampleRate("butterworthLowPass", sampleRateHz);
            detail::validateCutoff("butterworthLowPass", cutoffHz, sampleRateHz);
            SosParameters<T> design;
            design.sampleRateHz = sampleRateHz;
            design.sections.reserve(order / 2 + order % 2);
            if (order % 2 == 1)
                design.sections.push_back(firstOrderLowPassBiquad<T>(cutoffHz, sampleRateHz));
            for (double qualityFactor : butterworthQualityFactors(order))
                design.sections.push_back(lowPassBiquad<T>(cutoffHz, sampleRateHz, qualityFactor));
            detail::validateDesign("butterworthLowPass", design);
            return design;
        }
    }// namespace filter
}// namespace rtb

#endif
