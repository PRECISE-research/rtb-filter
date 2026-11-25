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
            // The channel count first, so that a bank asked for zero channels says so.
            setChannelCount(channelCount);
            setParameters(parameters);
        }

        template <std::floating_point T>
        void SosFilterBank<T>::setParameters(const Parameters& parameters) {
            // The same checks SosFilter::setParameters makes, written out here rather than shared:
            // a shared checker would have to carry the name of the call the caller actually made,
            // and live in one of the two headers to be reached from the other.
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
            // std::bad_alloc leaves the bank describing the design it already had.
            Parameters validated = parameters;
            std::vector<T> newState1(validated.sections.size() * getChannelCount(), T{});
            std::vector<T> newState2(validated.sections.size() * getChannelCount(), T{});

            p_ = std::move(validated);
            s1_ = std::move(newState1);
            s2_ = std::move(newState2);
            resetState();
        }

        template <std::floating_point T>
        void SosFilterBank<T>::setChannelCount(std::size_t channelCount) {
            // Zero is rejected rather than accepted as an empty bank: from a device query it is
            // the answer of a device that was not found.
            if (channelCount == 0)
                throw std::invalid_argument("SosFilterBank::setChannelCount: channelCount must be positive, "
                                            "got channelCount=0");

            std::vector<T> newState1(p_.sections.size() * channelCount, T{});
            std::vector<T> newState2(p_.sections.size() * channelCount, T{});
            std::vector<T> newLastOutput(channelCount, T{});
            std::vector<char> newLastInputFinite(channelCount, char{ 1 });

            s1_ = std::move(newState1);
            s2_ = std::move(newState2);
            lastOutput_ = std::move(newLastOutput);
            lastInputFinite_ = std::move(newLastInputFinite);
        }

        template <std::floating_point T>
        void SosFilterBank<T>::processFrame(std::span<const T> in, std::span<T> out) noexcept {
            const std::size_t channelCount = getChannelCount();
            assert(in.size() == channelCount);
            assert(out.size() == channelCount);

            // Pass one reads every input sample before pass two writes anything through it, which
            // is what makes the whole frame in-place safe. A channel that is holding is seeded here
            // with the value it will keep.
            for (std::size_t channel = 0; channel < channelCount; ++channel) {
                const T x = in[channel];
                const bool finite = std::isfinite(x);
                lastInputFinite_[channel] = finite ? char{ 1 } : char{ 0 };
                out[channel] = finite ? x : lastOutput_[channel];
            }

            const std::size_t sectionCount = p_.sections.size();
            for (std::size_t section = 0; section < sectionCount; ++section) {
                const BiquadCoefficients<T>& c = p_.sections[section];
                const std::size_t base = section * channelCount;
                for (std::size_t channel = 0; channel < channelCount; ++channel) {
                    // Re-read per section rather than partitioning the frame once: a partition
                    // needs a list of indices, which is an allocation or a cap on the channel count.
                    if (lastInputFinite_[channel] == char{ 0 })
                        continue;
                    const std::size_t i = base + channel;
                    const T x = out[channel];
                    // The same expressions in the same order as Biquad::filter, which is what
                    // makes a bank channel bit for bit a SosFilter fed the same samples.
                    const T y = c.b0 * x + s1_[i];
                    s1_[i] = c.b1 * x - c.a1 * y + s2_[i];
                    s2_[i] = c.b2 * x - c.a2 * y;
                    out[channel] = y;
                }
            }

            // Unconditional: a holding channel already carries its held value in out.
            for (std::size_t channel = 0; channel < channelCount; ++channel)
                lastOutput_[channel] = out[channel];
        }

        template <std::floating_point T>
        T SosFilterBank<T>::filter(std::size_t channel, T x) noexcept {
            assert(channel < getChannelCount());
            if (!std::isfinite(x)) {
                lastInputFinite_[channel] = char{ 0 };
                return lastOutput_[channel];
            }
            lastInputFinite_[channel] = char{ 1 };

            const std::size_t sectionCount = p_.sections.size();
            for (std::size_t section = 0; section < sectionCount; ++section) {
                const BiquadCoefficients<T>& c = p_.sections[section];
                const std::size_t i = section * getChannelCount() + channel;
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
            for (std::size_t channel = 0; channel < getChannelCount(); ++channel) {
                lastOutput_[channel] = T{};
                lastInputFinite_[channel] = char{ 1 };
            }
        }

        template <std::floating_point T>
        void SosFilterBank<T>::resetState(std::span<const T> steadyValuePerChannel) noexcept {
            assert(steadyValuePerChannel.size() == getChannelCount());

            const std::size_t sectionCount = p_.sections.size();
            for (std::size_t channel = 0; channel < getChannelCount(); ++channel) {
                const T steadyValue = steadyValuePerChannel[channel];
                if (!std::isfinite(steadyValue)) {
                    for (std::size_t section = 0; section < sectionCount; ++section) {
                        s1_[section * getChannelCount() + channel] = T{};
                        s2_[section * getChannelCount() + channel] = T{};
                    }
                    lastOutput_[channel] = T{};
                    lastInputFinite_[channel] = char{ 1 };
                    continue;
                }

                T level = steadyValue;
                for (std::size_t section = 0; section < sectionCount; ++section) {
                    // The fixed point of the recursion for a constant input, as in
                    // Biquad::resetState(steadyValue); y is also what the next section sees.
                    const BiquadCoefficients<T>& c = p_.sections[section];
                    const std::size_t i = section * getChannelCount() + channel;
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
            // The per-channel state is sections*channels numbers, so only channel 0 is printed;
            // getState1 and getState2 have the rest.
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
