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

            // cascadedButterworthLowPass counts sections, not poles, so its diagnostic has to name
            // the argument the caller passed and not one it has never heard of.
            inline void validateSectionCount(const char* designer, std::size_t sections) {
                if (sections < 1)
                    throw std::invalid_argument(std::string(designer)
                                                + ": sections must be at least 1, got sections="
                                                + std::to_string(sections));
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

        template <std::floating_point T>
        SosParameters<T> butter(std::size_t order, double cutoffHz, double sampleRateHz) {
            return butterworthLowPass<T>(order, cutoffHz, sampleRateHz);
        }

        template <std::floating_point T>
        SosParameters<T> cascadedButterworthLowPass(std::size_t sections, double cutoffHz,
                                                    double sampleRateHz) {
            detail::validateSectionCount("cascadedButterworthLowPass", sections);
            detail::validateSampleRate("cascadedButterworthLowPass", sampleRateHz);
            detail::validateCutoff("cascadedButterworthLowPass", cutoffHz, sampleRateHz);
            // Designed once and copied, because that is what "identical sections" means: computing
            // it per section would be the same arithmetic on the same inputs, but nothing would say
            // the sections have to stay identical if somebody edits one of them later.
            const BiquadCoefficients<T> section(
                lowPassBiquad<T>(cutoffHz, sampleRateHz, 1.0 / std::numbers::sqrt2));
            SosParameters<T> design;
            design.sampleRateHz = sampleRateHz;
            design.sections.assign(sections, section);
            detail::validateDesign("cascadedButterworthLowPass", design);
            return design;
        }

        namespace detail {

            // MOVED VERBATIM from the pre-1.0 rtb::filter::butter2ndOrder(double), including the
            // roundabout a1 and a2 -- a1 = -2*b0*(1/k2 - 1) rather than 2*(k2 - 1)*norm, and a2 as
            // the residual b0 + b1 + b2 - a1 - 1 -- because floating-point addition does not
            // associate and the committed goldens were produced with these expressions. It agrees
            // with scipy to 2 ulp, which is why nothing here needed correcting; only the spelling
            // and the return type did.
            template <std::floating_point T>
            TransferFunction<T> legacyPrewarpedSecondOrder(double wc) {
                double const k1{ std::numbers::sqrt2 * wc };
                double const k2{ wc * wc };
                double const b0{ k2 / (1 + k1 + k2) };
                double const b1{ 2 * b0 };
                double const b2{ b0 };
                double const a0{ 1 };
                double const a1{ -2 * b0 * (1. / k2 - 1.) };
                double const a2{ b0 + b1 + b2 - a1 - 1. };
                // Derived in double whatever T is, so that a float design is the double design
                // rounded once at the end rather than a cascade of single-precision intermediates.
                // The conversion has to be written out: a braced initialiser list does not narrow,
                // so { b0, b1, b2 } is ill-formed for Polynomial<float> and this could not be
                // instantiated for float at all.
                Polynomial<T> num({ static_cast<T>(b0), static_cast<T>(b1), static_cast<T>(b2) });
                Polynomial<T> den({ static_cast<T>(a0), static_cast<T>(a1), static_cast<T>(a2) });
                return TransferFunction<T>(num, den);
            }

            template <std::floating_point T>
            TransferFunction<T> legacySecondOrder(double fc, double fs) {
                double const wc{ std::tan((std::numbers::pi * fc) / fs) };
                TransferFunction<T> tf(legacyPrewarpedSecondOrder<T>(wc));
                tf.setSamplingFrequency(fs);
                return tf;
            }

            // The pre-1.0 butter(order, fc, fs). One section for order 1 and 2, then one more for
            // every even index below order -- so orders 2k-1 and 2k give the same filter and an odd
            // order is silently rounded up -- multiplied out into a single expanded polynomial by
            // repeated Polynomial convolution.
            //
            // No validation, and that is deliberate: this reproduces a pre-1.0 entry point that had
            // none, and adding a throw would make code that has been running for nine years start
            // failing at a call it already survives. The new designers validate; this one does what
            // it did.
            template <std::floating_point T>
            TransferFunction<T> legacyExpandedCascade(unsigned order, double fc, double fs) {
                TransferFunction<T> tf(legacySecondOrder<T>(fc, fs));
                for (unsigned i{ 2 }; i < order; i += 2)
                    tf = tf * legacySecondOrder<T>(fc, fs);
                tf.setSamplingFrequency(fs);
                return tf;
            }
        }// namespace detail
    }// namespace filter
}// namespace rtb

#endif
