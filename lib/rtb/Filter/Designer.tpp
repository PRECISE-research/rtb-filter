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

#ifndef rtb_Filter_Designer_tpp
#define rtb_Filter_Designer_tpp

#include <cmath>
#include <complex>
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

        // Every check below is written as the POSITIVE condition the argument has to satisfy, so
        // that a NaN fails it: the negation "cutoffHz <= 0 || cutoffHz >= nyquist" would let a NaN
        // through, and a NaN cutoff designs a filter whose output never recovers.
        namespace detail {

            // max_digits10, so that the message carries the value the caller passed: a cutoff of
            // 500.0000001 at a sample rate of 1000 is rejected, and "got cutoffHz=500" misleads.
            [[nodiscard]] inline std::string designerText(double value) {
                std::ostringstream stream;
                stream << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
                return stream.str();
            }

            // The argument NAME is a parameter because the band designers call theirs
            // prototypeOrder, and "order=0" names an argument the caller never passed.
            inline void validateOrder(const char* designer, std::size_t order,
                                      const char* argumentName = "order") {
                if (order < 1)
                    throw std::invalid_argument(std::string(designer) + ": " + argumentName
                                                + " must be at least 1, got " + argumentName + "="
                                                + std::to_string(order));
            }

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

            inline void validateCutoff(const char* designer, double cutoffHz, double sampleRateHz,
                                       const char* argumentName = "cutoffHz") {
                const double nyquistHz = 0.5 * sampleRateHz;
                if (!(cutoffHz > 0.0 && cutoffHz < nyquistHz))
                    throw std::invalid_argument(std::string(designer) + ": " + argumentName
                                                + " must satisfy 0 < " + argumentName
                                                + " < sampleRateHz/2, got " + argumentName + "="
                                                + designerText(cutoffHz) + ", sampleRateHz="
                                                + designerText(sampleRateHz));
            }

            inline void validateQualityFactor(const char* designer, double qualityFactor) {
                if (!(qualityFactor > 0.0) || !std::isfinite(qualityFactor))
                    throw std::invalid_argument(std::string(designer)
                                                + ": qualityFactor must be finite and positive, got qualityFactor="
                                                + designerText(qualityFactor));
            }

            inline void validatePassCount(const char* designer, std::size_t passes) {
                if (passes < 1)
                    throw std::invalid_argument(std::string(designer)
                                                + ": passes must be at least 1, got passes="
                                                + std::to_string(passes));
            }

            inline void validateHarmonicCount(const char* designer, std::size_t harmonics) {
                if (harmonics < 1)
                    throw std::invalid_argument(std::string(designer)
                                                + ": harmonics must be at least 1, got harmonics="
                                                + std::to_string(harmonics));
            }

            inline void validateBandEdges(const char* designer, double lowHz, double highHz,
                                          double sampleRateHz) {
                const double nyquistHz = 0.5 * sampleRateHz;
                if (!(lowHz > 0.0 && lowHz < highHz && highHz < nyquistHz))
                    throw std::invalid_argument(std::string(designer)
                                                + ": the band must satisfy 0 < lowHz < highHz < sampleRateHz/2,"
                                                  " got lowHz=" + designerText(lowHz) + ", highHz="
                                                + designerText(highHz) + ", sampleRateHz="
                                                + designerText(sampleRateHz));
            }

            // The last check, and the one that is not about the arguments: what came out, with
            // `where` naming the section. NOT unreachable for arguments that passed the checks
            // above -- a quality factor of 1e15 is finite and positive, and still rounds 1 - K/Q
            // and 1 + K/Q to the same double, so both poles land ON the unit circle.
            template <std::floating_point T>
            void validateSection(const char* designer, const std::string& where,
                                 const BiquadCoefficients<T>& section) {
                const T values[]{ section.b0, section.b1, section.b2, section.a1, section.a2 };
                const char* const names[]{ "b0", "b1", "b2", "a1", "a2" };
                for (std::size_t i = 0; i < 5; ++i) {
                    if (!std::isfinite(values[i]))
                        throw std::invalid_argument(std::string(designer) + ": " + where + " coefficient "
                                                    + names[i] + " is not finite, got " + names[i] + "="
                                                    + designerText(static_cast<double>(values[i])));
                }
                if (!isStable(section))
                    throw std::invalid_argument(std::string(designer) + ": " + where + " is unstable, got a1="
                                                + designerText(static_cast<double>(section.a1)) + ", a2="
                                                + designerText(static_cast<double>(section.a2)));
            }

            // A low-pass section's gain at DC is (b0 + b1 + b2) / (1 + a1 + a2), and at a low
            // cutoff both sums are of order (pi fc/fs)^2: differences of coefficients near 1 and 2.
            // Rounding the coefficients to T moves each sum by about one unit in the last place of
            // T, so the gain is off by about epsilon / (pi fc/fs)^2. That is nothing in double; in
            // float it passes one percent somewhere below fc/fs = 1e-3 and reaches several decibels
            // by 5e-5, with every section still stable. One percent a section is the line: a
            // tenth-order cascade then stays within 0.5 dB. The documented floor for float is
            // fc/fs = 1e-3, above which no design of order 1 to 10 is refused (the highest refusal
            // measured is at 4.6e-4); below it, whether a design is refused depends on how its
            // coefficients happen to round.
            template <std::floating_point T>
            void validateUnitDcGain(const char* designer, const BiquadCoefficients<T>& section,
                                    double cutoffHz, double sampleRateHz) {
                const double numerator = static_cast<double>(section.b0) + static_cast<double>(section.b1)
                                       + static_cast<double>(section.b2);
                const double denominator = 1.0 + static_cast<double>(section.a1)
                                         + static_cast<double>(section.a2);
                const double gain = numerator / denominator;
                if (!(std::abs(gain - 1.0) <= 0.01))
                    throw std::invalid_argument(std::string(designer)
                                                + ": the cutoff is too low for this sample type, whose "
                                                  "rounded coefficients no longer pass DC at unit gain, got "
                                                  "cutoffHz=" + designerText(cutoffHz) + ", sampleRateHz="
                                                + designerText(sampleRateHz) + " and a DC gain of "
                                                + designerText(gain) + "; design in double");
            }

            template <std::floating_point T>
            void validateDesign(const char* designer, const SosParameters<T>& design) {
                for (std::size_t k = 0; k < design.sections.size(); ++k)
                    validateSection(designer, "section " + std::to_string(k), design.sections[k]);
            }
        }// namespace detail

        inline std::vector<double> butterworthDampingRatios(std::size_t order) {
            const std::size_t pairCount = order / 2;
            std::vector<double> dampingRatios;
            dampingRatios.reserve(pairCount);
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
            detail::validateSection("lowPassBiquad", "the section", section);
            detail::validateUnitDcGain("lowPassBiquad", section, cutoffHz, sampleRateHz);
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
            detail::validateSection("firstOrderLowPassBiquad", "the section", section);
            detail::validateUnitDcGain("firstOrderLowPassBiquad", section, cutoffHz, sampleRateHz);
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
        BiquadCoefficients<T> highPassBiquad(double cutoffHz, double sampleRateHz, double qualityFactor) {
            detail::validateSampleRate("highPassBiquad", sampleRateHz);
            detail::validateCutoff("highPassBiquad", cutoffHz, sampleRateHz);
            detail::validateQualityFactor("highPassBiquad", qualityFactor);
            const double k = std::tan(std::numbers::pi * cutoffHz / sampleRateHz);
            const double kSquared = k * k;
            const double normalisation = 1.0 / (1.0 + k / qualityFactor + kSquared);
            BiquadCoefficients<T> section;
            section.b0 = static_cast<T>(normalisation);
            section.b1 = static_cast<T>(-2.0 * normalisation);
            section.b2 = section.b0;
            section.a1 = static_cast<T>(2.0 * (kSquared - 1.0) * normalisation);
            section.a2 = static_cast<T>((1.0 - k / qualityFactor + kSquared) * normalisation);
            detail::validateSection("highPassBiquad", "the section", section);
            return section;
        }

        template <std::floating_point T>
        BiquadCoefficients<T> firstOrderHighPassBiquad(double cutoffHz, double sampleRateHz) {
            detail::validateSampleRate("firstOrderHighPassBiquad", sampleRateHz);
            detail::validateCutoff("firstOrderHighPassBiquad", cutoffHz, sampleRateHz);
            const double k = std::tan(std::numbers::pi * cutoffHz / sampleRateHz);
            const double normalisation = 1.0 / (k + 1.0);
            BiquadCoefficients<T> section;
            section.b0 = static_cast<T>(normalisation);
            section.b1 = static_cast<T>(-normalisation);
            section.b2 = T{ 0 };
            section.a1 = static_cast<T>((k - 1.0) * normalisation);
            section.a2 = T{ 0 };
            detail::validateSection("firstOrderHighPassBiquad", "the section", section);
            return section;
        }

        template <std::floating_point T>
        SosParameters<T> butterworthHighPass(std::size_t order, double cutoffHz, double sampleRateHz) {
            detail::validateOrder("butterworthHighPass", order);
            detail::validateSampleRate("butterworthHighPass", sampleRateHz);
            detail::validateCutoff("butterworthHighPass", cutoffHz, sampleRateHz);
            SosParameters<T> design;
            design.sampleRateHz = sampleRateHz;
            design.sections.reserve(order / 2 + order % 2);
            if (order % 2 == 1)
                design.sections.push_back(firstOrderHighPassBiquad<T>(cutoffHz, sampleRateHz));
            for (double qualityFactor : butterworthQualityFactors(order))
                design.sections.push_back(highPassBiquad<T>(cutoffHz, sampleRateHz, qualityFactor));
            detail::validateDesign("butterworthHighPass", design);
            return design;
        }

        namespace detail {

            // The analog Butterworth prototype poles with a strictly positive imaginary part. An
            // odd order also has the single real pole at -1, which the callers handle separately
            // because its two transformed roots pair with EACH OTHER. The upper-half test is
            // against 1e-12: that pole's angle is a double near pi, whose sine is about 1.2e-16.
            [[nodiscard]] inline std::vector<std::complex<double>> butterworthPrototypePoles(std::size_t order) {
                std::vector<std::complex<double>> poles;
                poles.reserve(order / 2);
                for (std::size_t k = 0; k < order; ++k) {
                    const double angle = std::numbers::pi
                                       * (2.0 * static_cast<double>(k) + static_cast<double>(order) + 1.0)
                                       / (2.0 * static_cast<double>(order));
                    const std::complex<double> pole(std::cos(angle), std::sin(angle));
                    if (pole.imag() > 1e-12)
                        poles.push_back(pole);
                }
                return poles;
            }

            // The bilinear map; the pre-warp is already folded into the band edge tangents.
            [[nodiscard]] inline std::complex<double> bilinear(const std::complex<double>& s) {
                return (1.0 + s) / (1.0 - s);
            }

            // One section, normalised on its own so that the cascade has unit gain where the
            // response is meant to be flat: at the band centre for a band-pass, at DC otherwise.
            template <std::floating_point T>
            [[nodiscard]] BiquadCoefficients<T> bandSection(bool bandStop, double a1, double a2,
                                                            double centreRadians) {
                double b0{ 1.0 }, b1{ 0.0 }, b2{ -1.0 };
                double gain{ 0.0 };
                if (bandStop) {
                    b1 = -2.0 * std::cos(centreRadians);
                    b2 = 1.0;
                    gain = (1.0 + a1 + a2) / (b0 + b1 + b2);
                } else {
                    const std::complex<double> zInverse(std::cos(centreRadians), -std::sin(centreRadians));
                    const std::complex<double> numerator = b0 + zInverse * (b1 + zInverse * b2);
                    const std::complex<double> denominator = 1.0 + zInverse * (a1 + zInverse * a2);
                    gain = std::abs(denominator / numerator);
                }
                BiquadCoefficients<T> section;
                section.b0 = static_cast<T>(b0 * gain);
                section.b1 = static_cast<T>(b1 * gain);
                section.b2 = static_cast<T>(b2 * gain);
                section.a1 = static_cast<T>(a1);
                section.a2 = static_cast<T>(a2);
                return section;
            }

            // The shared body of butterworthBandPass and butterworthBandStop: writing them out
            // twice would be two places for the odd-order pairing to be wrong in.
            template <std::floating_point T>
            [[nodiscard]] SosParameters<T> butterworthBand(const char* designer, bool bandStop,
                                                           std::size_t prototypeOrder, double lowHz,
                                                           double highHz, double sampleRateHz) {
                validateOrder(designer, prototypeOrder, "prototypeOrder");
                validateSampleRate(designer, sampleRateHz);
                validateBandEdges(designer, lowHz, highHz, sampleRateHz);

                const double warpedLow = std::tan(std::numbers::pi * lowHz / sampleRateHz);
                const double warpedHigh = std::tan(std::numbers::pi * highHz / sampleRateHz);
                const double centreSquared = warpedLow * warpedHigh;
                const double bandwidth = warpedHigh - warpedLow;
                const double centreRadians = 2.0 * std::atan(std::sqrt(centreSquared));

                SosParameters<T> design;
                design.sampleRateHz = sampleRateHz;
                design.sections.reserve(prototypeOrder);

                // The real prototype pole first, so that an odd-order band design is laid out like
                // an odd-order low-pass. BW*p/2 and BW/(2p) agree at p = -1, so both take it.
                if (prototypeOrder % 2 == 1) {
                    const std::complex<double> shift(-0.5 * bandwidth, 0.0);
                    const std::complex<double> halfWidth(std::sqrt(shift * shift - centreSquared));
                    const std::complex<double> first(bilinear(shift + halfWidth));
                    const std::complex<double> second(bilinear(shift - halfWidth));
                    // BOTH roots, in ONE section. The header says what dropping one of them costs.
                    design.sections.push_back(bandSection<T>(bandStop, -(first + second).real(),
                                                             (first * second).real(), centreRadians));
                }
                for (const std::complex<double>& pole : butterworthPrototypePoles(prototypeOrder)) {
                    const std::complex<double> shift(bandStop ? bandwidth / (2.0 * pole)
                                                              : bandwidth * pole / 2.0);
                    const std::complex<double> halfWidth(std::sqrt(shift * shift - centreSquared));
                    // A complex prototype pole gives two roots that belong to two DIFFERENT
                    // sections: each pairs with the conjugate root of the conjugate pole.
                    const std::complex<double> roots[]{ shift + halfWidth, shift - halfWidth };
                    for (const std::complex<double>& root : roots) {
                        const std::complex<double> z(bilinear(root));
                        design.sections.push_back(
                            bandSection<T>(bandStop, -2.0 * z.real(), std::norm(z), centreRadians));
                    }
                }
                validateDesign(designer, design);
                return design;
            }
        }// namespace detail

        template <std::floating_point T>
        SosParameters<T> butterworthBandPass(std::size_t prototypeOrder, double lowHz, double highHz,
                                             double sampleRateHz) {
            return detail::butterworthBand<T>("butterworthBandPass", false, prototypeOrder, lowHz, highHz,
                                              sampleRateHz);
        }

        template <std::floating_point T>
        SosParameters<T> butterworthBandStop(std::size_t prototypeOrder, double lowHz, double highHz,
                                             double sampleRateHz) {
            return detail::butterworthBand<T>("butterworthBandStop", true, prototypeOrder, lowHz, highHz,
                                              sampleRateHz);
        }

        template <std::floating_point T>
        SosParameters<T> butterworth(Response response, std::size_t order, double firstHz, double secondHz,
                                     double sampleRateHz) {
            switch (response) {
            case Response::LowPass:
                return butterworthLowPass<T>(order, firstHz, sampleRateHz);
            case Response::HighPass:
                return butterworthHighPass<T>(order, firstHz, sampleRateHz);
            case Response::BandPass:
                return butterworthBandPass<T>(order, firstHz, secondHz, sampleRateHz);
            case Response::BandStop:
                return butterworthBandStop<T>(order, firstHz, secondHz, sampleRateHz);
            }
            // Not a default label: with all four enumerators listed and returning, a fifth added to
            // Response is a compiler warning here. The throw is for what the compiler cannot see, a
            // value that is not an enumerator at all.
            throw std::invalid_argument("butterworth: response is not one of the four Response "
                                        "enumerators, got response="
                                        + std::to_string(static_cast<int>(response)));
        }

        namespace detail {

            // The three numbers the two RBJ sections share, computed once so that a notch and a
            // peak on the same arguments have bit-identical denominators and sum to exactly 1.
            struct CookbookTerms {
                double cosine;
                double alpha;
                double normalisation;
            };

            [[nodiscard]] inline CookbookTerms cookbookTerms(double centreHz, double qualityFactor,
                                                             double sampleRateHz) {
                const double radians = 2.0 * std::numbers::pi * centreHz / sampleRateHz;
                const double alpha = std::sin(radians) / (2.0 * qualityFactor);
                return CookbookTerms{ std::cos(radians), alpha, 1.0 / (1.0 + alpha) };
            }
        }// namespace detail

        template <std::floating_point T>
        BiquadCoefficients<T> notchBiquad(double centreHz, double qualityFactor, double sampleRateHz) {
            detail::validateSampleRate("notchBiquad", sampleRateHz);
            detail::validateCutoff("notchBiquad", centreHz, sampleRateHz, "centreHz");
            detail::validateQualityFactor("notchBiquad", qualityFactor);
            const detail::CookbookTerms terms(detail::cookbookTerms(centreHz, qualityFactor, sampleRateHz));
            BiquadCoefficients<T> section;
            section.b0 = static_cast<T>(terms.normalisation);
            section.b1 = static_cast<T>(-2.0 * terms.cosine * terms.normalisation);
            section.b2 = section.b0;
            section.a1 = section.b1;
            section.a2 = static_cast<T>((1.0 - terms.alpha) * terms.normalisation);
            detail::validateSection("notchBiquad", "the section", section);
            return section;
        }

        template <std::floating_point T>
        BiquadCoefficients<T> peakBiquad(double centreHz, double qualityFactor, double sampleRateHz) {
            detail::validateSampleRate("peakBiquad", sampleRateHz);
            detail::validateCutoff("peakBiquad", centreHz, sampleRateHz, "centreHz");
            detail::validateQualityFactor("peakBiquad", qualityFactor);
            const detail::CookbookTerms terms(detail::cookbookTerms(centreHz, qualityFactor, sampleRateHz));
            BiquadCoefficients<T> section;
            section.b0 = static_cast<T>(terms.alpha * terms.normalisation);
            section.b1 = T{ 0 };
            section.b2 = static_cast<T>(-terms.alpha * terms.normalisation);
            section.a1 = static_cast<T>(-2.0 * terms.cosine * terms.normalisation);
            section.a2 = static_cast<T>((1.0 - terms.alpha) * terms.normalisation);
            detail::validateSection("peakBiquad", "the section", section);
            return section;
        }

        template <std::floating_point T>
        SosParameters<T> harmonicNotchBank(double fundamentalHz, double qualityFactor, double sampleRateHz,
                                           std::size_t harmonics) {
            detail::validateSampleRate("harmonicNotchBank", sampleRateHz);
            detail::validateCutoff("harmonicNotchBank", fundamentalHz, sampleRateHz, "fundamentalHz");
            detail::validateQualityFactor("harmonicNotchBank", qualityFactor);
            detail::validateHarmonicCount("harmonicNotchBank", harmonics);

            SosParameters<T> design;
            design.sampleRateHz = sampleRateHz;
            const double nyquistHz = 0.5 * sampleRateHz;
            // Only the harmonics below Nyquist become sections, and "all of them" is a count the
            // caller is invited to overstate: reserve for what fits, not for what was asked.
            const double fitting = std::ceil(nyquistHz / fundamentalHz);
            design.sections.reserve(fitting < static_cast<double>(harmonics) ? static_cast<std::size_t>(fitting)
                                                                             : harmonics);
            for (std::size_t harmonic = 1; harmonic <= harmonics; ++harmonic) {
                // A product and not an accumulated sum: the hundredth harmonic of 49.87 Hz is
                // 4987 Hz and not ninety-nine roundings of an addition.
                const double centreHz = static_cast<double>(harmonic) * fundamentalHz;
                if (!(centreHz < nyquistHz))
                    break;
                design.sections.push_back(notchBiquad<T>(centreHz, qualityFactor, sampleRateHz));
            }
            detail::validateDesign("harmonicNotchBank", design);
            return design;
        }

        inline double multiPassCutoffCorrection(std::size_t order, std::size_t passes) {
            detail::validateOrder("multiPassCutoffCorrection", order);
            detail::validatePassCount("multiPassCutoffCorrection", passes);
            const double halfPower = std::pow(2.0, 1.0 / static_cast<double>(passes)) - 1.0;
            const double correction = std::pow(halfPower, 1.0 / (2.0 * static_cast<double>(order)));
            // 2^(1/passes) rounds to exactly 1 once passes is past about 1e16, so correction
            // becomes 0 and the documented cutoffHz/correction is a cutoff the caller never chose.
            if (!(correction > 0.0 && correction <= 1.0))
                throw std::invalid_argument("multiPassCutoffCorrection: passes is too large for a "
                                            "correction below 1 to be representable, got passes="
                                            + std::to_string(passes) + ", order=" + std::to_string(order));
            return correction;
        }

        inline double butterworthDcGroupDelay(std::size_t order, double cutoffHz) {
            detail::validateOrder("butterworthDcGroupDelay", order);
            if (!(cutoffHz > 0.0) || !std::isfinite(cutoffHz))
                throw std::invalid_argument("butterworthDcGroupDelay: cutoffHz must be finite and positive, "
                                            "got cutoffHz=" + detail::designerText(cutoffHz));
            double sections = static_cast<double>(order % 2);
            for (double dampingRatio : butterworthDampingRatios(order))
                sections += 2.0 * dampingRatio;
            return sections / (2.0 * std::numbers::pi * cutoffHz);
        }

        template <std::floating_point T>
        SosParameters<T> butterworthZeroLagLowPass(std::size_t order, double cutoffHz, double sampleRateHz) {
            detail::validateOrder("butterworthZeroLagLowPass", order);
            detail::validateSampleRate("butterworthZeroLagLowPass", sampleRateHz);
            detail::validateCutoff("butterworthZeroLagLowPass", cutoffHz, sampleRateHz);
            // The correction is an analog identity, so it is applied where the design is analog: on
            // the pre-warped frequency tan(pi fc/fs), not on the cutoff in hertz. Dividing the hertz
            // instead is the same thing only while fc/fs is small; at 0.06 it left the two passes
            // -2.94 dB down at the cutoff and at 0.2, -2.17 dB.
            const double warped = std::tan(std::numbers::pi * cutoffHz / sampleRateHz)
                                / multiPassCutoffCorrection(order, 2);
            const double correctedCutoffHz = sampleRateHz * std::atan(warped) / std::numbers::pi;
            // An arctangent is below pi/2, so the corrected cutoff is below Nyquist in exact
            // arithmetic; this is for a cutoff so close to it that the rounding is not. Checked
            // here rather than left to butterworthLowPass, so that the message names BOTH the
            // cutoff the caller asked for and the wider one the correction produced.
            if (!(correctedCutoffHz < 0.5 * sampleRateHz))
                throw std::invalid_argument(
                    "butterworthZeroLagLowPass: the two-pass correction widens the design to "
                    "sampleRateHz/2, got cutoffHz=" + detail::designerText(cutoffHz)
                    + ", correctedCutoffHz=" + detail::designerText(correctedCutoffHz)
                    + ", sampleRateHz=" + detail::designerText(sampleRateHz));
            return butterworthLowPass<T>(order, correctedCutoffHz, sampleRateHz);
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
            // roundabout a1 and a2, because floating-point addition does not associate and the
            // committed goldens were produced with these expressions.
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
                // The conversion has to be written out: a braced initialiser list does not narrow,
                // so { b0, b1, b2 } is ill-formed for Polynomial<float>.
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

            // The pre-1.0 butter(order, fc, fs): one section for order 1 and 2 and one more for
            // every even index below order, so an odd order is silently rounded up. No validation
            // of its own, deliberately -- a throw would fail calls that already survive. It can
            // still throw: a cutoff or sample rate of 0 gives a non-finite coefficient, which the
            // TransferFunction constructor refuses, naming the coefficient and not the argument.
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
