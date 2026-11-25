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

#ifndef rtb_Filter_SosFilter_tpp
#define rtb_Filter_SosFilter_tpp

#include <algorithm>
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
#include <string_view>
#include <utility>
#include <vector>

#include "Polynomial.h"
#include "Sample.h"
#include "SosFilter.h"

namespace rtb {
    namespace filter {

        namespace detail {

            // max_digits10, so that the message names the value the caller passed: a cutoff of
            // 500.0000001 at a sample rate of 1000 is rejected, and "got 500" misleads.
            template <typename T>
            [[nodiscard]] inline std::string asText(T value) {
                std::ostringstream stream;
                stream << std::setprecision(std::numeric_limits<T>::max_digits10) << value;
                return stream.str();
            }

            // A tensor sample primes the state, so it has to be one the coefficients reach without
            // growing it, and of their dtype and device: a 0-d coefficient does not promote a
            // dimensioned sample, so mixed dtypes would compute silently at the sample's precision.
            // setParameters gives every coefficient section 0's b0 layout, so b0 answers for all.
            template <typename T, typename Parameters>
            void requireSampleFitsDesign(std::string_view caller, const T& sample, const Parameters& parameters) {
                using Ops = TensorOps<T>;
                if (!Ops::isFloatingPoint(sample))
                    throw std::invalid_argument(std::string(caller) + ": the sample must be a defined "
                                                "floating-point tensor, got " + Ops::layout(sample));
                if (parameters.sections.empty())
                    return;
                const T& b0 = parameters.sections.front().b0;
                if (!Ops::sameKind(b0, sample))
                    throw std::invalid_argument(std::string(caller) + ": a sample of " + Ops::layout(sample)
                                                + " for coefficients of " + Ops::layout(b0)
                                                + "; the dtype and the device must be theirs");
                if (!Ops::broadcastsOnto(b0, sample))
                    throw std::invalid_argument(std::string(caller) + ": coefficients of " + Ops::layout(b0)
                                                + " would grow a sample of " + Ops::layout(sample)
                                                + "; they must broadcast onto it without growing it");
            }

            template <typename T>
            void requireSameSampleLayout(std::string_view caller, const T& sample, const T& primed) {
                using Ops = TensorOps<T>;
                if (!Ops::isFloatingPoint(sample) || !Ops::sameLayout(sample, primed))
                    throw std::invalid_argument(std::string(caller) + ": a sample of " + Ops::layout(sample)
                                                + " after the filter was primed with " + Ops::layout(primed)
                                                + "; resetState() first to change it");
            }
        }// namespace detail

        template <Sample T>
        SosFilter<T>::SosFilter(const Parameters& parameters) {
            setParameters(parameters);
        }

        template <Sample T>
        void SosFilter<T>::setParameters(const Parameters& parameters) {
            if (parameters.sections.empty())
                throw std::invalid_argument("SosFilter::setParameters: sections must not be empty, got "
                                            "sections.size()=0");
            if (!std::isfinite(parameters.sampleRateHz) || parameters.sampleRateHz <= 0.0)
                throw std::invalid_argument("SosFilter::setParameters: sampleRateHz must be finite and "
                                            "positive, got sampleRateHz="
                                            + detail::asText(parameters.sampleRateHz));

            if constexpr (std::floating_point<T>) {
                for (std::size_t k = 0; k < parameters.sections.size(); ++k) {
                    const BiquadCoefficients<T>& c = parameters.sections[k];
                    const std::string where = "SosFilter::setParameters: section " + std::to_string(k) + " ";
                    // Named one at a time: which of the five is wrong is the whole of the diagnosis.
                    const T values[]{ c.b0, c.b1, c.b2, c.a1, c.a2 };
                    const char* const names[]{ "b0", "b1", "b2", "a1", "a2" };
                    for (std::size_t i = 0; i < 5; ++i) {
                        if (!std::isfinite(values[i]))
                            throw std::invalid_argument(where + "coefficient " + names[i] + " is not finite, got "
                                                        + names[i] + "=" + detail::asText(values[i]));
                    }
                    // Checked here and not left to the first NaN in the output: an unstable section
                    // grows quietly for hundreds of samples, and by then the design is far away.
                    if (!isStable(c))
                        throw std::invalid_argument(where + "is unstable: the Jury condition |a2| < 1 and "
                                                    "|a1| < 1 + a2 fails, got a1=" + detail::asText(c.a1)
                                                    + ", a2=" + detail::asText(c.a2));
                }
            } else {
                using Ops = TensorOps<T>;
                const T& reference = parameters.sections.front().b0;
                for (std::size_t k = 0; k < parameters.sections.size(); ++k) {
                    const BiquadCoefficients<T>& c = parameters.sections[k];
                    const std::string where = "SosFilter::setParameters: section " + std::to_string(k) + " ";
                    const T values[]{ c.b0, c.b1, c.b2, c.a1, c.a2 };
                    const char* const names[]{ "b0", "b1", "b2", "a1", "a2" };
                    for (std::size_t i = 0; i < 5; ++i) {
                        const T& value = values[i];
                        const std::string coefficient = where + "coefficient " + names[i];
                        if (!Ops::isFloatingPoint(value))
                            throw std::invalid_argument(coefficient + " must be a defined floating-point "
                                                        "tensor, got " + Ops::layout(value));
                        // One layout for the whole design, so that a sample is checked against one.
                        if (!Ops::sameLayout(value, reference))
                            throw std::invalid_argument(coefficient + " must have the shape, dtype and device "
                                                        "of section 0's b0, got " + Ops::layout(value)
                                                        + " where b0 is " + Ops::layout(reference));
                        if (const auto bad = Ops::firstFalse(Ops::isFinite(value)))
                            throw std::invalid_argument(coefficient + " is not finite, got " + names[i] + "["
                                                        + std::to_string(*bad) + "]="
                                                        + detail::asText(Ops::valueAt(value, *bad)));
                    }
                    if (const auto bad = Ops::firstFalse(Ops::stableElements(c.a1, c.a2)))
                        throw std::invalid_argument(where + "is unstable: the Jury condition |a2| < 1 and "
                                                    "|a1| < 1 + a2 fails at element " + std::to_string(*bad)
                                                    + ", got a1=" + detail::asText(Ops::valueAt(c.a1, *bad))
                                                    + ", a2=" + detail::asText(Ops::valueAt(c.a2, *bad)));
                }
            }

            // Both allocations happen before anything is stored, and the two stores are noexcept
            // moves, so a std::bad_alloc leaves the filter describing the design it already had.
            Parameters validated = parameters;
            std::vector<Biquad<T>> newSections(validated.sections.size());
            for (std::size_t k = 0; k < validated.sections.size(); ++k)
                newSections[k].setCoefficients(validated.sections[k]);

            p_ = std::move(validated);
            sections_ = std::move(newSections);
            resetState();
        }

        template <Sample T>
        T SosFilter<T>::filter(T x) noexcept(std::floating_point<T>) {
            if constexpr (std::floating_point<T>) {
                if (!std::isfinite(x)) {
                    lastInputFinite_ = false;
                    return lastOutput_;
                }
                lastInputFinite_ = true;
                for (Biquad<T>& section : sections_)
                    x = section.filter(x);
                lastOutput_ = x;
                return x;
            } else {
                using Ops = TensorOps<T>;
                if (!Ops::isDefined(lastOutput_)) {
                    detail::requireSampleFitsDesign("SosFilter::filter", x, p_);
                    const T zero = Ops::zerosLike(x);
                    for (Biquad<T>& section : sections_)
                        section.setState(zero, zero);
                    lastOutput_ = zero;
                } else {
                    detail::requireSameSampleLayout("SosFilter::filter", x, lastOutput_);
                }

                const T finite = Ops::isFinite(x);
                if (Ops::allTrue(finite)) {
                    lastInputFinite_ = true;
                    for (Biquad<T>& section : sections_)
                        x = section.filter(x);
                } else {
                    lastInputFinite_ = false;
                    // The guard sits on the argument: a non-finite element enters the arithmetic as 0
                    // and its result is discarded, because d(b*x)/db = x would otherwise put a NaN in
                    // the coefficient gradients however the result was masked afterwards.
                    T guarded = Ops::where(finite, x, Ops::zerosLike(x));
                    for (Biquad<T>& section : sections_) {
                        const T state1 = section.getState1();
                        const T state2 = section.getState2();
                        guarded = section.filter(guarded);
                        section.setState(Ops::where(finite, section.getState1(), state1),
                                         Ops::where(finite, section.getState2(), state2));
                    }
                    x = Ops::where(finite, guarded, lastOutput_);
                }

                if (truncateStateGradient_) {
                    for (Biquad<T>& section : sections_)
                        section.detachState();
                    lastOutput_ = Ops::detach(x);
                } else {
                    lastOutput_ = x;
                }
                return x;
            }
        }

        template <Sample T>
        void SosFilter<T>::process(std::span<const T> in, std::span<T> out) noexcept(std::floating_point<T>) {
            assert(in.size() == out.size());
            // Sample i is read before it is written, which is what makes this correct when the two
            // spans are the same memory.
            for (std::size_t i = 0; i < in.size(); ++i)
                out[i] = filter(in[i]);
        }

        template <Sample T>
        void SosFilter<T>::process(std::span<T> samples) noexcept(std::floating_point<T>) {
            process(std::span<const T>(samples), samples);
        }

        template <Sample T>
        void SosFilter<T>::resetState() noexcept {
            for (Biquad<T>& section : sections_)
                section.resetState();
            lastOutput_ = T{};
            lastInputFinite_ = true;
        }

        template <Sample T>
        void SosFilter<T>::resetState(T steadyValue) noexcept(std::floating_point<T>) {
            if constexpr (std::floating_point<T>) {
                // A non-finite seed would go straight into every section's state and from there into
                // every later output, while isLastInputFinite() went on reporting true.
                if (!std::isfinite(steadyValue)) {
                    resetState();
                    return;
                }

                T level = steadyValue;
                for (Biquad<T>& section : sections_) {
                    section.resetState(level);
                    // What the next section sees is this one's settled OUTPUT, the input times its DC
                    // gain; going through filter() would advance the state that was just seeded.
                    const BiquadCoefficients<T>& c = section.getCoefficients();
                    level = level * (c.b0 + c.b1 + c.b2) / (T{ 1 } + c.a1 + c.a2);
                }
                // The held output for a non-finite first sample is the settled one, not zero.
                lastOutput_ = level;
                lastInputFinite_ = true;
            } else {
                using Ops = TensorOps<T>;
                // The seed sets the layout, so it may change it.
                detail::requireSampleFitsDesign("SosFilter::resetState", steadyValue, p_);
                const T finite = Ops::isFinite(steadyValue);
                const bool allFinite = Ops::allTrue(finite);
                T level = allFinite ? steadyValue : Ops::where(finite, steadyValue, Ops::zerosLike(steadyValue));

                for (Biquad<T>& section : sections_) {
                    section.resetState(level);
                    const BiquadCoefficients<T>& c = section.getCoefficients();
                    // 1.0 + a1 is bit-equal to the floating branch's T{ 1 } + a1 at a tensor; not at float.
                    level = level * (c.b0 + c.b1 + c.b2) / (1.0 + c.a1 + c.a2);
                }

                // An exact +0 by selection rather than a seeding from 0, which could leave a -0.
                if (!allFinite) {
                    const T zero = Ops::zerosLike(steadyValue);
                    for (Biquad<T>& section : sections_)
                        section.setState(Ops::where(finite, section.getState1(), zero),
                                         Ops::where(finite, section.getState2(), zero));
                    level = Ops::where(finite, level, zero);
                }
                lastOutput_ = level;
                lastInputFinite_ = true;

                // The seed keeps its gradient unless truncating: filtfilt seeds each pass from the
                // padded signal's first sample, and detaching it would make the gradient wrong within
                // a transient of both ends. A caller that wants a detached seed passes one. Truncating
                // detaches the seeded states and the held output whole, as it does every committed
                // state, because they are functions of the coefficients as well as of the seed.
                if (truncateStateGradient_)
                    detachState();
            }
        }

        template <Sample T>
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

        template <Sample T>
        std::size_t SosFilter<T>::getDefaultPadLength() const noexcept(std::floating_point<T>) {
            // A filter with no design has no default to report; the formula below would answer 3,
            // for a filter filtfilt refuses outright.
            if (p_.sections.empty())
                return 0;
            // scipy's ntaps for a cascade: 2*sections + 1, less the first-order sections, which it
            // counts as the MINIMUM of how many have b2 == 0 and how many have a2 == 0 rather than
            // as how many have both. The two differ only for a cascade assembled by hand.
            std::size_t numeratorFirstOrder{ 0 };
            std::size_t denominatorFirstOrder{ 0 };
            for (const BiquadCoefficients<T>& c : p_.sections) {
                if constexpr (std::floating_point<T>) {
                    if (c.b2 == T{})
                        ++numeratorFirstOrder;
                    if (c.a2 == T{})
                        ++denominatorFirstOrder;
                } else {
                    // First order only where every element is: a mixed per-channel design gets the
                    // longer pad of the two.
                    if (TensorOps<T>::allZero(c.b2))
                        ++numeratorFirstOrder;
                    if (TensorOps<T>::allZero(c.a2))
                        ++denominatorFirstOrder;
                }
            }
            const std::size_t firstOrder = (numeratorFirstOrder < denominatorFirstOrder)
                                               ? numeratorFirstOrder
                                               : denominatorFirstOrder;
            return 3 * (2 * p_.sections.size() + 1 - firstOrder);
        }

        namespace detail {

            // The four extensions scipy's _validate_pad builds: Odd reflects through the end POINT,
            // so a straight line continues straight across the boundary, Even through the end
            // SAMPLE, which folds a trend back on itself. Indexing follows scipy's slices exactly --
            // the leading pad is x[edge], ..., x[1] -- so neither pad repeats the end sample.
            template <Sample T>
            [[nodiscard]] inline std::vector<T> extend(const std::vector<T>& values, std::size_t edge,
                                                       PadMode padMode) {
                // PadMode::None is not a fourth reflection: filtfilt forces its pad length to 0.
                // A None that did arrive with an edge would fall through to the constant branch.
                assert(padMode != PadMode::None || edge == 0);
                if (edge == 0)
                    return values;

                std::vector<T> extended;
                extended.reserve(values.size() + 2 * edge);
                const T front = values.front();
                const T back = values.back();
                // Once per end rather than once per padded sample, which moves no bit: doubling is
                // exact. 2.0 * front at a tensor, where T{ 2 } has no spelling.
                T twiceFront{};
                T twiceBack{};
                if constexpr (std::floating_point<T>) {
                    twiceFront = T{ 2 } * front;
                    twiceBack = T{ 2 } * back;
                } else {
                    twiceFront = 2.0 * front;
                    twiceBack = 2.0 * back;
                }
                for (std::size_t k = edge; k >= 1; --k) {
                    const T mirrored = values[k];
                    extended.push_back(padMode == PadMode::Odd      ? twiceFront - mirrored
                                       : padMode == PadMode::Even   ? mirrored
                                                                    : front);
                }
                extended.insert(extended.end(), values.begin(), values.end());
                const std::size_t last = values.size() - 1;
                for (std::size_t k = 1; k <= edge; ++k) {
                    const T mirrored = values[last - k];
                    extended.push_back(padMode == PadMode::Odd      ? twiceBack - mirrored
                                       : padMode == PadMode::Even   ? mirrored
                                                                    : back);
                }
                return extended;
            }
        }// namespace detail

        template <Sample T>
        std::vector<T> SosFilter<T>::filtfilt(const std::vector<T>& values, PadMode padMode,
                                              std::size_t padLength) const {
            if (sections_.empty())
                throw std::invalid_argument("SosFilter::filtfilt: the filter has no sections, got "
                                            "sectionCount=0");
            // scipy forces padlen to 0 for padtype None before it validates anything.
            const std::size_t edge = (padMode == PadMode::None) ? 0
                                     : (padLength == 0)         ? getDefaultPadLength()
                                                                : padLength;
            if (values.size() <= edge)
                throw std::invalid_argument("SosFilter::filtfilt: the signal must be longer than "
                                            "padLength, got padLength=" + std::to_string(edge)
                                            + " and values.size()=" + std::to_string(values.size()));

            // A scratch copy, so that a filter in the middle of a live stream is not disturbed; it
            // is reseeded below, so it starts from the first padded sample and nothing of a stream.
            SosFilter<T> scratch(*this);
            // A zero-lag pass is one offline computation, and its gradient is the gradient of all of
            // it. Truncation is a property of the live stream this was copied from: carried over, it
            // would detach the state at every sample and leave only the lag-0 path of each pass.
            scratch.truncateStateGradient_ = false;

            std::vector<T> working = detail::extend(values, edge, padMode);

            // Each pass is seeded with the steady state for the first sample IT sees; without that
            // each would begin with its own transient and the two would not cancel.
            scratch.resetState(working.front());
            scratch.process(std::span<T>(working));
            std::reverse(working.begin(), working.end());
            scratch.resetState(working.front());
            scratch.process(std::span<T>(working));
            std::reverse(working.begin(), working.end());

            return std::vector<T>(working.begin() + static_cast<std::ptrdiff_t>(edge),
                                  working.end() - static_cast<std::ptrdiff_t>(edge));
        }

        template <Sample T>
        std::complex<double> SosFilter<T>::getResponseAt(double radiansPerSample) const noexcept
            requires std::floating_point<T> {
            std::complex<double> response(1.0, 0.0);
            for (const Biquad<T>& section : sections_)
                response *= section.getResponseAt(radiansPerSample);
            return response;
        }

        template <Sample T>
        auto SosFilter<T>::toTransferFunction() const requires std::floating_point<T> {
            Polynomial<T> numerator({ T{ 1 } });
            Polynomial<T> denominator({ T{ 1 } });
            for (const BiquadCoefficients<T>& c : p_.sections) {
                numerator = multiply(numerator, Polynomial<T>({ c.b0, c.b1, c.b2 }));
                denominator = multiply(denominator, Polynomial<T>({ T{ 1 }, c.a1, c.a2 }));
            }
            return TransferFunction<T>(numerator, denominator, p_.sampleRateHz);
        }

        template <Sample T>
        void SosFilter<T>::detachState() requires (!std::floating_point<T>) {
            for (Biquad<T>& section : sections_)
                section.detachState();
            if (TensorOps<T>::isDefined(lastOutput_))
                lastOutput_ = TensorOps<T>::detach(lastOutput_);
        }

        template <Sample T>
        std::ostream& operator<<(std::ostream& os, const SosFilter<T>& filter) {
            os << "SosFilter over " << filter.getParameters();
            const std::vector<Biquad<T>>& sections = filter.getSections();
            for (std::size_t k = 0; k < sections.size(); ++k) {
                if constexpr (std::floating_point<T>) {
                    os << "\n  state [" << k << "] s1=" << sections[k].getState1()
                       << " s2=" << sections[k].getState2();
                } else {
                    os << "\n  state [" << k << "] s1=" << TensorOps<T>::describe(sections[k].getState1())
                       << " s2=" << TensorOps<T>::describe(sections[k].getState2());
                }
            }
            os << "\n  lastInputFinite=" << (filter.isLastInputFinite() ? "true" : "false");
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
