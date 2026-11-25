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

#ifndef rtb_Filter_SosFilterBank_h
#define rtb_Filter_SosFilterBank_h

#include <cassert>
#include <concepts>
#include <cstddef>
#include <ostream>
#include <span>
#include <vector>

#include "Types.h"

namespace rtb {
    namespace filter {

        // One design, many channels: the same cascade of second-order sections applied to a whole
        // acquisition, a frame at a time.
        //
        // It gives the same numbers as a std::vector<SosFilter<T>>, bit for bit. What it buys is
        // the memory layout: one copy of the coefficients for the whole array, and state in two
        // flat arrays rather than a std::vector inside each of 256 separate objects.
        //
        // STRUCTURE OF ARRAYS, SECTION-MAJOR: s1_ and s2_ are sections*channels long, and the state
        // of section k for channel c sits at k*channelCount + c, so processFrame's walk of one
        // section across every channel is a contiguous run. Channel-major would stride by the
        // section count.
        //
        // The constructor, setParameters and setChannelCount validate, throw std::invalid_argument
        // naming the value that is wrong, and allocate. The rest is noexcept and allocation-free.
        //
        // NON-FINITE INPUT IS HANDLED PER CHANNEL: a channel whose sample is not finite holds its
        // own last output and leaves its own state untouched, while the rest of the frame is
        // filtered normally.
        //
        // Distinct objects are safe to use from different threads. One object is not, and that
        // includes two threads taking different channels of the same bank.
        template <std::floating_point T = double>
        class SosFilterBank {

        public:
            using Parameters = SosParameters<T>;

            // A default-constructed bank has no design and no channels, and neither has a moved-from one.
            SosFilterBank() = default;
            SosFilterBank(const Parameters& parameters, std::size_t channelCount);

            // Allocate, validate and throw; never call either from a sample loop. setParameters
            // KEEPS the channel count: re-designing mid-session is a change of cutoff, not of
            // amplifier. Both reset the state, which belongs to the old design and, after a change
            // of channel count, does not even describe the same channels.
            void setParameters(const Parameters& parameters);
            void setChannelCount(std::size_t channelCount);

            [[nodiscard]] const Parameters& getParameters() const noexcept { return p_; }
            // Read off the buffers rather than stored beside them: a move empties the buffers, so a
            // moved-from bank has no channels instead of a count its buffers do not back.
            [[nodiscard]] std::size_t getChannelCount() const noexcept { return lastOutput_.size(); }
            [[nodiscard]] std::size_t getSectionCount() const noexcept { return p_.sections.size(); }
            [[nodiscard]] double getSampleRateHz() const noexcept { return p_.sampleRateHz; }

            // One sample of every channel, in channel order. Correct when out and in are the same
            // memory: each channel is read before anything is written. A size mismatch is a
            // programming error: assert in debug, undefined otherwise.
            void processFrame(std::span<const T> in, std::span<T> out) noexcept;

            // One channel, one sample, for callers whose channels do not arrive together, and bit
            // for bit the answer processFrame gives that channel. channel < getChannelCount(), on
            // the same terms as processFrame's span sizes.
            T filter(std::size_t channel, T x) noexcept;

            void resetState() noexcept;

            // Seed each channel with the state its cascade would have settled into for a constant
            // input of that channel's entry, chained through the sections exactly as SosFilter's
            // is. A channel whose seed is not finite is reset to rest, and only that channel.
            void resetState(std::span<const T> steadyValuePerChannel) noexcept;

            // False when the last sample offered to THIS channel was a NaN or an infinity, true
            // again after the next finite one. This and the two observers below take the same index
            // precondition as filter and processFrame.
            [[nodiscard]] bool isLastInputFinite(std::size_t channel) const noexcept {
                assert(channel < getChannelCount());
                return lastInputFinite_[channel] != 0;
            }

            // The live state of one section of one channel, for diagnostics.
            [[nodiscard]] T getState1(std::size_t section, std::size_t channel) const noexcept {
                assert(section < getSectionCount() && channel < getChannelCount());
                return s1_[section * getChannelCount() + channel];
            }
            [[nodiscard]] T getState2(std::size_t section, std::size_t channel) const noexcept {
                assert(section < getSectionCount() && channel < getChannelCount());
                return s2_[section * getChannelCount() + channel];
            }

        private:
            Parameters p_{};
            // sections*channels each, section-major: section k of channel c is at k*channelCount+c.
            std::vector<T> s1_, s2_;
            // lastInputFinite_ is a byte per channel and not std::vector<bool>: that specialisation
            // packs bits, so two channels of the same frame would share one word.
            std::vector<T> lastOutput_;
            std::vector<char> lastInputFinite_;
        };

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const SosFilterBank<T>& bank);
    }// namespace filter
}// namespace rtb

#include "SosFilterBank.tpp"

#endif
