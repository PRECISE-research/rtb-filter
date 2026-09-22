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

#ifndef rtb_Filter_FrequencyResponse_tpp
#define rtb_Filter_FrequencyResponse_tpp

#include <algorithm>
#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <numbers>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "FrequencyResponse.h"

namespace rtb {
    namespace filter {

        namespace detail {

            // Named apart from Designer.tpp's designerText and CombFilter.tpp's combValueText for
            // the reason spelled out beside the latter: two functions of the same name and
            // signature in the same namespace, defined in two headers that are routinely included
            // together, is a redefinition. Every value a message names is printed at max_digits10,
            // so the number in the message is the number that was passed.
            [[nodiscard]] inline std::string responseValueText(double value) {
                std::ostringstream stream;
                stream << std::setprecision(std::numeric_limits<double>::max_digits10) << value;
                return stream.str();
            }

            // Both freqz overloads need a rate before they can work out the default band, and each
            // of them reaches it through a differently named member, so the message takes the name
            // the caller would recognise: sampleRateHz on a SosParameters, samplingFrequency on a
            // TransferFunction.
            inline double requireSampleRate(const char* who, const char* what, double sampleRateHz) {
                if (!std::isfinite(sampleRateHz) || !(sampleRateHz > 0.0)) {
                    throw std::invalid_argument(std::string(who) + ": " + what
                                                + " must be finite and positive, got " + what + "="
                                                + responseValueText(sampleRateHz));
                }
                return sampleRateHz;
            }

            // A design with a coefficient that is not a number has no response, and answering NaN
            // for one is exactly the unplottable output the -400 dB floor exists to prevent: the
            // floor does not catch this one, because std::max(NaN, 1e-20) is NaN and so is every
            // arithmetic a caller does with it afterwards. SosFilter::setParameters refuses the
            // same design before the first sample, one coefficient by name, and this is that
            // refusal for a design that is only being described. It is written for SosParameters
            // alone because a TransferFunction refuses a non-finite coefficient in its own
            // constructor and cannot be holding one by the time it arrives here.
            //
            // An UNSTABLE cascade is deliberately NOT refused, although SosFilter refuses to run
            // one: it has a response, a large finite one, and describing a design is a different
            // question from running it -- the same distinction that lets a cascade with no sections
            // answer 1 here and be refused there.
            template <std::floating_point T>
            void requireFiniteSections(const char* who, const SosParameters<T>& sos) {
                for (std::size_t k = 0; k < sos.sections.size(); ++k) {
                    const BiquadCoefficients<T>& section = sos.sections[k];
                    // Named one at a time rather than as "a coefficient", for the reason SosFilter
                    // gives: which of the five is wrong is the whole of the diagnosis when a
                    // designer has produced one bad number.
                    const T values[]{ section.b0, section.b1, section.b2, section.a1, section.a2 };
                    const char* const names[]{ "b0", "b1", "b2", "a1", "a2" };
                    for (std::size_t i = 0; i < 5; ++i) {
                        if (!std::isfinite(values[i])) {
                            throw std::invalid_argument(std::string(who) + ": section "
                                                        + std::to_string(k) + " coefficient " + names[i]
                                                        + " is not finite, got " + names[i] + "="
                                                        + responseValueText(static_cast<double>(values[i])));
                        }
                    }
                }
            }

            // The angle a response is evaluated at, from the two values that decide it. The ratio
            // is checked and not only its numerator: 2*pi*frequencyHz/sampleRateHz overflows for a
            // pair like 1e300 Hz at a rate of 1e-300, cos of an infinity is a NaN, and the answer
            // would have been a pair of NaNs with nothing said -- the same unplottable output the
            // gain floor and the coefficient check exist to prevent, arriving by the one door left.
            // Neither value is wrong on its own, so the message names both, under the name the
            // caller knows the rate by.
            [[nodiscard]] inline double radiansPerSample(const char* who, const char* what,
                                                         double frequencyHz, double sampleRateHz) {
                if (!std::isfinite(frequencyHz)) {
                    throw std::invalid_argument(std::string(who)
                                                + ": frequencyHz must be finite, got frequencyHz="
                                                + responseValueText(frequencyHz));
                }
                const double angle = 2.0 * std::numbers::pi * frequencyHz / sampleRateHz;
                if (!std::isfinite(angle)) {
                    throw std::invalid_argument(std::string(who) + ": 2*pi*frequencyHz/" + what
                                                + " must be finite, got frequencyHz="
                                                + responseValueText(frequencyHz) + ", " + what + "="
                                                + responseValueText(sampleRateHz));
                }
                return angle;
            }

            // The grid, validated and built. Shared by both freqz overloads so that the two cannot
            // drift into disagreeing about what a default band or an out-of-range edge is.
            //
            // The checks are ordered so that the message names the thing the caller got wrong and
            // not a consequence of it: finiteness first, because a NaN minHz fails "must be
            // positive" as well and that message would send the reader looking for a sign error.
            [[nodiscard]] inline std::vector<double> frequencyGrid(const char* who, std::size_t points,
                                                                   Spacing spacing, double sampleRateHz,
                                                                   double minHz, double maxHz) {
                const std::string where = std::string(who) + ": ";
                if (points < 2) {
                    throw std::invalid_argument(where + "points must be at least 2, got points="
                                                + std::to_string(points));
                }
                const double nyquistHz = 0.5 * sampleRateHz;
                // Both ends defaulted or neither. Reading one argument's meaning off the other's
                // value is how a caller who defaulted only the top end gets a grid starting at
                // 0.1 Hz without asking for one.
                if (minHz == 0.0 && maxHz == 0.0) {
                    minHz = sampleRateHz / 1e4;
                    maxHz = nyquistHz;
                }
                if (!std::isfinite(minHz) || !std::isfinite(maxHz)) {
                    throw std::invalid_argument(where + "minHz and maxHz must be finite, got minHz="
                                                + responseValueText(minHz) + ", maxHz="
                                                + responseValueText(maxHz));
                }
                if (!(minHz > 0.0)) {
                    throw std::invalid_argument(where + "minHz must be positive, got minHz="
                                                + responseValueText(minHz)
                                                + "; pass minHz = maxHz = 0 for the default band");
                }
                if (maxHz > nyquistHz) {
                    throw std::invalid_argument(where + "maxHz must not exceed sampleRateHz/2, got maxHz="
                                                + responseValueText(maxHz) + ", sampleRateHz="
                                                + responseValueText(sampleRateHz));
                }
                if (!(minHz < maxHz)) {
                    throw std::invalid_argument(where + "minHz must be below maxHz, got minHz="
                                                + responseValueText(minHz) + ", maxHz="
                                                + responseValueText(maxHz));
                }

                std::vector<double> frequencyHz(points, 0.0);
                const double last = static_cast<double>(points - 1);
                if (spacing == Spacing::Logarithmic) {
                    const double logMin = std::log10(minHz);
                    const double logMax = std::log10(maxHz);
                    for (std::size_t i = 1; i + 1 < points; ++i) {
                        frequencyHz[i] =
                            std::pow(10.0, logMin + (logMax - logMin) * (static_cast<double>(i) / last));
                    }
                } else {
                    for (std::size_t i = 1; i + 1 < points; ++i)
                        frequencyHz[i] = minHz + (maxHz - minHz) * (static_cast<double>(i) / last);
                }
                // Placed rather than computed, so that a grid asked to stop at Nyquist stops there
                // and not an ulp past it, where responseAtHz would be describing an alias.
                frequencyHz.front() = minHz;
                frequencyHz.back() = maxHz;
                return frequencyHz;
            }

            // Horner's rule from the highest power down, widened to double one coefficient at a
            // time, over a polynomial read through whatever accessor the caller hands in. It is
            // spelled here rather than reached through Polynomial::evaluateAt because that one
            // evaluates in the type the coefficients are STORED as, which for a float design is
            // the one thing this file must not do. Same order of operations as Polynomial's, so a
            // double design gets the same bits either way; the sign of the exponent is not here at
            // all, it is in the zInverse the caller builds once and hands to both polynomials.
            template <typename Coefficient>
            [[nodiscard]] std::complex<double> hornerInDouble(std::size_t size, Coefficient coefficient,
                                                              const std::complex<double>& zInverse) {
                std::complex<double> result(0.0, 0.0);
                for (std::size_t i = size; i > 0; --i) {
                    const auto stored = coefficient(i - 1);
                    result = result * zInverse
                             + std::complex<double>(static_cast<double>(stored.real()),
                                                    static_cast<double>(stored.imag()));
                }
                return result;
            }

            [[nodiscard]] inline double gainDecibels(double magnitude) {
                return 20.0 * std::log10(std::max(magnitude, magnitudeFloor));
            }

            // One point appended to a response, gain floored and phase placed on the branch nearest
            // the last point that had a phase. The unwrap is written here, once, because it is the
            // only part of freqz that depends on what came before it and so the only part a second
            // implementation could get subtly different.
            inline void appendPoint(FrequencyResponse& response, const std::complex<double>& value) {
                const double magnitude = std::abs(value);
                response.gainDb.push_back(gainDecibels(magnitude));
                if (magnitude <= magnitudeFloor) {
                    // std::arg(0) is 0, and 0 is a phase this response does not have. The header
                    // says what it costs to keep it: the group delay either side of such a point.
                    response.phaseRad.push_back(std::numeric_limits<double>::quiet_NaN());
                    return;
                }
                const double principal = std::arg(value);
                // The last point that HAD a phase, not the last point: a NaN cannot be the branch
                // a curve is continued from, and a run of them is a gap to step over rather than a
                // place to start again. The scan is backwards from the end because the run being
                // stepped over is the one that just happened; it walks the whole column only for a
                // response that has had no phase at all yet, which is a design that is silent so
                // far and so has nothing to scan for.
                double previous = std::numeric_limits<double>::quiet_NaN();
                for (std::size_t i = response.phaseRad.size(); i > 0; --i) {
                    if (!std::isnan(response.phaseRad[i - 1])) {
                        previous = response.phaseRad[i - 1];
                        break;
                    }
                }
                if (std::isnan(previous)) {
                    response.phaseRad.push_back(principal);
                } else {
                    // std::remainder is the IEEE remainder: the answer is in [-pi, pi], exactly the
                    // principal value of the step. Written with it rather than with fmod and two
                    // corrections because fmod keeps the sign of its first argument and would need
                    // both branches to be right, and because remainder is exact for the reduction.
                    response.phaseRad.push_back(
                        previous + std::remainder(principal - previous, 2.0 * std::numbers::pi));
                }
            }
        }// namespace detail

        template <std::floating_point T>
        std::complex<double> responseAtHz(const SosParameters<T>& sos, double frequencyHz) {
            const double sampleRateHz =
                detail::requireSampleRate("responseAtHz", "sampleRateHz", sos.sampleRateHz);
            detail::requireFiniteSections("responseAtHz", sos);
            const double angle =
                detail::radiansPerSample("responseAtHz", "sampleRateHz", frequencyHz, sampleRateHz);
            std::complex<double> response(1.0, 0.0);
            // Through Biquad rather than with the Horner form written out again: the same two lines
            // already appear in Biquad.h, Designer.tpp, TransferFunction.tpp, hornerInDouble above
            // and twice in the tests, and another copy is another place for the sign of the
            // exponent to be wrong. A Biquad is trivially copyable and five coefficients wide, so
            // the temporary is a register-sized struct and nothing is allocated. The
            // transfer-function overload has no Biquad to route through and so does spell one out,
            // which is why hornerInDouble takes its point on the circle ready-made.
            for (const BiquadCoefficients<T>& section : sos.sections)
                response *= Biquad<T>(section).getResponseAt(angle);
            return response;
        }

        template <std::floating_point T>
        std::complex<double> responseAtHz(const TransferFunction<T>& tf, double frequencyHz) {
            const double sampleRateHz =
                detail::requireSampleRate("responseAtHz", "samplingFrequency", tf.getSamplingFrequency());
            // Not tf.getResponseAt, which evaluates in std::complex<T>: a float function would
            // then be reporting the TYPE's round-off where the cascade overload reports the
            // DESIGN's, and one function name would mean two different qualities of answer. The
            // coefficients are read through the public accessors, so nothing in TransferFunction
            // has to change for this file to evaluate them at its own width. Measured on the
            // first-order complex golden, b = {1, 0.5j}, a = {1, -0.3 + 0.2j} narrowed to float:
            // evaluating in float put it 1.34e-7 relative away from the same coefficients widened
            // to double, and what is left once the arithmetic is double is the 1.46e-8 the float
            // STORAGE of those coefficients costs.
            const double angle = detail::radiansPerSample("responseAtHz", "samplingFrequency",
                                                          frequencyHz, sampleRateHz);
            const std::complex<double> zInverse(std::cos(angle), -std::sin(angle));
            const std::complex<double> numerator = detail::hornerInDouble(
                tf.getNumeratorSize(), [&tf](std::size_t i) { return tf.getNumeratorCoefficient(i); },
                zInverse);
            const std::complex<double> denominator = detail::hornerInDouble(
                tf.getDenominatorSize(), [&tf](std::size_t i) { return tf.getDenominatorCoefficient(i); },
                zInverse);
            return numerator / denominator;
        }

        template <std::floating_point T>
        FrequencyResponse freqz(const SosParameters<T>& sos, std::size_t points, Spacing spacing,
                                double minHz, double maxHz) {
            const double sampleRateHz = detail::requireSampleRate("freqz", "sampleRateHz", sos.sampleRateHz);
            // Before the grid, so that the message names the design rather than the band a design
            // with no response was going to be walked over. responseAtHz checks the same thing
            // again at every point, which is five comparisons against a sine and a cosine.
            detail::requireFiniteSections("freqz", sos);
            FrequencyResponse response;
            response.frequencyHz =
                detail::frequencyGrid("freqz", points, spacing, sampleRateHz, minHz, maxHz);
            response.gainDb.reserve(response.frequencyHz.size());
            response.phaseRad.reserve(response.frequencyHz.size());
            for (double frequency : response.frequencyHz)
                detail::appendPoint(response, responseAtHz(sos, frequency));
            return response;
        }

        template <std::floating_point T>
        FrequencyResponse freqz(const TransferFunction<T>& tf, std::size_t points, Spacing spacing,
                                double minHz, double maxHz) {
            const double sampleRateHz =
                detail::requireSampleRate("freqz", "samplingFrequency", tf.getSamplingFrequency());
            FrequencyResponse response;
            response.frequencyHz =
                detail::frequencyGrid("freqz", points, spacing, sampleRateHz, minHz, maxHz);
            response.gainDb.reserve(response.frequencyHz.size());
            response.phaseRad.reserve(response.frequencyHz.size());
            for (double frequency : response.frequencyHz)
                detail::appendPoint(response, responseAtHz(tf, frequency));
            return response;
        }

        inline double groupDelaySeconds(const FrequencyResponse& response, std::size_t index) {
            const std::size_t points = response.frequencyHz.size();
            // The prefix is written into each message rather than built once above them, because
            // built once it is built on every call: nineteen characters is past any implementation's
            // small-string buffer, so a caller walking a 512-point grid paid 512 allocations for a
            // string none of those calls printed. The other helpers in this file already build
            // their message inside the throw.
            if (response.phaseRad.size() != points) {
                // gainDb is not read here, so it is not checked here: a caller differencing a phase
                // it assembled itself should not have to fill a gain column to be allowed to.
                throw std::invalid_argument("groupDelaySeconds: frequencyHz and phaseRad must be the "
                                            "same length, got frequencyHz=" + std::to_string(points)
                                            + ", phaseRad=" + std::to_string(response.phaseRad.size()));
            }
            if (points < 2) {
                throw std::invalid_argument("groupDelaySeconds: a group delay needs at least two "
                                            "points, got points=" + std::to_string(points));
            }
            if (index >= points) {
                throw std::invalid_argument("groupDelaySeconds: index must be below the number of "
                                            "points, got index=" + std::to_string(index)
                                            + ", points=" + std::to_string(points));
            }
            const std::size_t low = (index == 0) ? 0 : index - 1;
            const std::size_t high = (index + 1 < points) ? index + 1 : points - 1;
            const double spanHz = response.frequencyHz[high] - response.frequencyHz[low];
            if (!(spanHz > 0.0)) {
                throw std::invalid_argument("groupDelaySeconds: the two frequencies differenced must "
                                            "increase, got frequencyHz[" + std::to_string(low) + "]="
                                            + detail::responseValueText(response.frequencyHz[low])
                                            + ", frequencyHz[" + std::to_string(high) + "]="
                                            + detail::responseValueText(response.frequencyHz[high]));
            }
            // A NaN in either phase carries through the subtraction by itself, and that is the
            // answer rather than an accident of it: freqz writes one wherever the response has no
            // phase, and there is no delay to difference where there is no phase. It is not a
            // throw because a caller walking a grid to plot it wants the other five hundred points.
            return -(response.phaseRad[high] - response.phaseRad[low])
                   / (2.0 * std::numbers::pi * spanHz);
        }

        inline std::ostream& operator<<(std::ostream& os, const FrequencyResponse& response) {
            os << "FrequencyResponse points=" << response.frequencyHz.size();
            if (response.frequencyHz.empty())
                return os;
            os << " from " << response.frequencyHz.front() << " Hz to " << response.frequencyHz.back()
               << " Hz";
            if (!response.gainDb.empty()) {
                const auto extremes = std::minmax_element(response.gainDb.begin(), response.gainDb.end());
                os << ", gainDb " << *extremes.first << " to " << *extremes.second;
            }
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
