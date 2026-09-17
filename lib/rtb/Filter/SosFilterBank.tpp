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

#ifndef rtb_Filter_SosFilterBank_tpp
#define rtb_Filter_SosFilterBank_tpp

#include <cassert>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <ostream>
#include <span>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "SosFilter.h"
#include "SosFilterBank.h"
#include "Types.h"

namespace rtb {
    namespace filter {

        template <std::floating_point T>
        SosFilterBank<T>::SosFilterBank(const Parameters& parameters, std::size_t channelCount) {
            // The channel count first, so that a bank asked for zero channels says so before it is
            // told anything about a design that is not the thing that is wrong.
            setChannelCount(channelCount);
            setParameters(parameters);
        }

        template <std::floating_point T>
        void SosFilterBank<T>::setParameters(const Parameters& parameters) {
            // The same checks SosFilter::setParameters makes, in the same order, written out here
            // rather than shared. A shared checker would have to be handed the name of the call the
            // caller actually made -- a caller who called SosFilterBank::setParameters must not be
            // told that SosFilter::setParameters rejected its design -- and that helper would have
            // to live in one of the two headers and be reached from the other. Twenty lines of
            // comparisons is the cheaper of the two. If a third cascade class appears, write it.
            if (parameters.sections.empty())
                throw std::invalid_argument("SosFilterBank::setParameters: sections must not be empty, got "
                                            "sections.size()=0");
            if (!std::isfinite(parameters.sampleRateHz) || parameters.sampleRateHz <= 0.0)
                throw std::invalid_argument("SosFilterBank::setParameters: sampleRateHz must be finite and "
                                            "positive, got sampleRateHz="
                                            + detail::asText(parameters.sampleRateHz));

            for (std::size_t k = 0; k < parameters.sections.size(); ++k) {
                const BiquadCoefficients<T>& c = parameters.sections[k];
                const std::string where = "SosFilterBank::setParameters: section " + std::to_string(k) + " ";
                const T values[]{ c.b0, c.b1, c.b2, c.a1, c.a2 };
                const char* const names[]{ "b0", "b1", "b2", "a1", "a2" };
                for (std::size_t i = 0; i < 5; ++i) {
                    if (!std::isfinite(values[i]))
                        throw std::invalid_argument(where + "coefficient " + names[i] + " is not finite, got "
                                                    + names[i] + "=" + detail::asText(values[i]));
                }
                if (!isStable(c))
                    throw std::invalid_argument(where + "is unstable: the Jury condition |a2| < 1 and "
                                                "|a1| < 1 + a2 fails, got a1=" + detail::asText(c.a1)
                                                + ", a2=" + detail::asText(c.a2));
            }

            // Everything is allocated before anything is stored, and the stores are moves, so a
            // std::bad_alloc leaves the bank describing the design it already had rather than
            // describing a design whose state arrays are the wrong length.
            Parameters validated = parameters;
            std::vector<T> newState1(validated.sections.size() * channelCount_, T{});
            std::vector<T> newState2(validated.sections.size() * channelCount_, T{});

            p_ = std::move(validated);
            s1_ = std::move(newState1);
            s2_ = std::move(newState2);
            resetState();
        }

        template <std::floating_point T>
        void SosFilterBank<T>::setChannelCount(std::size_t channelCount) {
            // Zero is rejected rather than accepted as an empty bank: a channel count reaches this
            // from a configuration file or from a device query, and zero there is the answer of a
            // device that was not found. A bank that is genuinely not configured yet is the
            // default-constructed one, which nothing has asked a question of.
            if (channelCount == 0)
                throw std::invalid_argument("SosFilterBank::setChannelCount: channelCount must be positive, "
                                            "got channelCount=0");

            std::vector<T> newState1(p_.sections.size() * channelCount, T{});
            std::vector<T> newState2(p_.sections.size() * channelCount, T{});
            std::vector<T> newLastOutput(channelCount, T{});
            std::vector<char> newLastInputFinite(channelCount, char{ 1 });

            channelCount_ = channelCount;
            s1_ = std::move(newState1);
            s2_ = std::move(newState2);
            lastOutput_ = std::move(newLastOutput);
            lastInputFinite_ = std::move(newLastInputFinite);
        }

        template <std::floating_point T>
        void SosFilterBank<T>::processFrame(std::span<const T> in, std::span<T> out) noexcept {
            assert(in.size() == channelCount_);
            assert(out.size() == channelCount_);

            // Pass one reads every input sample before pass two writes anything through it, which
            // is what makes the whole frame in-place safe however the sections are walked. A
            // channel that is holding is seeded with the value it will keep, so the section loop
            // can leave it alone and the final copy needs no test.
            for (std::size_t channel = 0; channel < channelCount_; ++channel) {
                const T x = in[channel];
                const bool finite = std::isfinite(x);
                lastInputFinite_[channel] = finite ? char{ 1 } : char{ 0 };
                out[channel] = finite ? x : lastOutput_[channel];
            }

            const std::size_t sectionCount = p_.sections.size();
            for (std::size_t section = 0; section < sectionCount; ++section) {
                const BiquadCoefficients<T>& c = p_.sections[section];
                const std::size_t base = section * channelCount_;
                for (std::size_t channel = 0; channel < channelCount_; ++channel) {
                    // Re-read per section rather than partitioning the frame into good and bad
                    // channels once: a partition needs a list of indices, and a list is either an
                    // allocation or a fixed cap on the channel count. This is one predictable
                    // compare against a byte that is already in cache.
                    if (lastInputFinite_[channel] == char{ 0 })
                        continue;
                    const std::size_t i = base + channel;
                    const T x = out[channel];
                    // Direct form II transposed, written as Biquad::filter writes it. The three
                    // lines are the same expressions in the same order, which is what makes a bank
                    // channel bit for bit a SosFilter fed the same samples; testFilterBank asserts
                    // it over 256 channels and fifteen designs.
                    const T y = c.b0 * x + s1_[i];
                    s1_[i] = c.b1 * x - c.a1 * y + s2_[i];
                    s2_[i] = c.b2 * x - c.a2 * y;
                    out[channel] = y;
                }
            }

            // Unconditional: a holding channel already carries its held value in out, so there is
            // nothing to choose between here.
            for (std::size_t channel = 0; channel < channelCount_; ++channel)
                lastOutput_[channel] = out[channel];
        }

        template <std::floating_point T>
        T SosFilterBank<T>::filter(std::size_t channel, T x) noexcept {
            assert(channel < channelCount_);
            if (!std::isfinite(x)) {
                lastInputFinite_[channel] = char{ 0 };
                return lastOutput_[channel];
            }
            lastInputFinite_[channel] = char{ 1 };

            const std::size_t sectionCount = p_.sections.size();
            for (std::size_t section = 0; section < sectionCount; ++section) {
                const BiquadCoefficients<T>& c = p_.sections[section];
                const std::size_t i = section * channelCount_ + channel;
                const T y = c.b0 * x + s1_[i];
                s1_[i] = c.b1 * x - c.a1 * y + s2_[i];
                s2_[i] = c.b2 * x - c.a2 * y;
                x = y;
            }
            lastOutput_[channel] = x;
            return x;
        }

        template <std::floating_point T>
        void SosFilterBank<T>::resetState() noexcept {
            for (std::size_t i = 0; i < s1_.size(); ++i) {
                s1_[i] = T{};
                s2_[i] = T{};
            }
            for (std::size_t channel = 0; channel < channelCount_; ++channel) {
                lastOutput_[channel] = T{};
                lastInputFinite_[channel] = char{ 1 };
            }
        }

        template <std::floating_point T>
        void SosFilterBank<T>::resetState(std::span<const T> steadyValuePerChannel) noexcept {
            assert(steadyValuePerChannel.size() == channelCount_);

            const std::size_t sectionCount = p_.sections.size();
            for (std::size_t channel = 0; channel < channelCount_; ++channel) {
                const T steadyValue = steadyValuePerChannel[channel];
                if (!std::isfinite(steadyValue)) {
                    for (std::size_t section = 0; section < sectionCount; ++section) {
                        s1_[section * channelCount_ + channel] = T{};
                        s2_[section * channelCount_ + channel] = T{};
                    }
                    lastOutput_[channel] = T{};
                    lastInputFinite_[channel] = char{ 1 };
                    continue;
                }

                T level = steadyValue;
                for (std::size_t section = 0; section < sectionCount; ++section) {
                    // The fixed point of the recursion for a constant input, as derived in
                    // Biquad::resetState(steadyValue): y is the section's DC gain times its input,
                    // and it is also what the next section sees.
                    const BiquadCoefficients<T>& c = p_.sections[section];
                    const std::size_t i = section * channelCount_ + channel;
                    const T y = level * (c.b0 + c.b1 + c.b2) / (T{ 1 } + c.a1 + c.a2);
                    s1_[i] = (c.b1 + c.b2) * level - (c.a1 + c.a2) * y;
                    s2_[i] = c.b2 * level - c.a2 * y;
                    level = y;
                }
                // The value held for a non-finite first sample is the settled one, not zero.
                lastOutput_[channel] = level;
                lastInputFinite_[channel] = char{ 1 };
            }
        }

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const SosFilterBank<T>& bank) {
            os << "SosFilterBank of " << bank.getChannelCount() << " channels over "
               << bank.getParameters();
            // The per-channel state is sections*channels numbers and a bank is built for hundreds of
            // channels, so what is printed is the first channel and the count of the rest. A caller
            // that wants all of it reads getState1/getState2.
            if (bank.getChannelCount() > 0) {
                for (std::size_t section = 0; section < bank.getSectionCount(); ++section)
                    os << "\n  state [" << section << "][channel 0] s1=" << bank.getState1(section, 0)
                       << " s2=" << bank.getState2(section, 0);
                os << "\n  lastInputFinite[channel 0]=" << (bank.isLastInputFinite(0) ? "true" : "false");
            }
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
