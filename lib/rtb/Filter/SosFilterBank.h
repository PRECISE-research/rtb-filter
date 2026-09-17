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
        // acquisition, a frame at a time. An eight-electrode EMG amplifier, a force plate's six
        // channels and a 256-site array all want the same coefficients on every channel and all
        // deliver their samples one frame at a time, which is what this class is shaped for.
        //
        // WHY ONE OBJECT AND NOT A std::vector<SosFilter<T>>. Both work, and the vector of filters
        // gives the same numbers -- testFilterBank asserts they are bit for bit the same. What the
        // bank buys is the memory layout: one copy of the coefficients for the whole array instead
        // of one per channel, and state held as two flat arrays rather than as one std::vector
        // inside each of 256 separate objects. At 256 channels and an order-10 design that is one
        // set of five sections rather than 256 of them, and 2560 state words in two allocations
        // rather than in 256. The arithmetic per sample is identical; what differs is what the
        // cache holds and how many allocations set-up makes.
        //
        // STRUCTURE OF ARRAYS, SECTION-MAJOR. s1_ and s2_ are sections*channels long, and the state
        // of section k for channel c sits at k*channelCount + c. Section-major and not
        // channel-major because processFrame walks one section across every channel before moving
        // to the next: in this layout that walk is a contiguous run through s1_ and a contiguous
        // run through s2_, with the section's five coefficients loaded once for the whole run. The
        // channel-major layout makes the same walk stride by the section count.
        //
        // SET-UP THROWS, THE SAMPLE LOOP DOES NOT. The constructor, setParameters and
        // setChannelCount validate and throw std::invalid_argument naming the value that is wrong,
        // and they allocate. processFrame, filter, resetState and every observer are noexcept and
        // allocate nothing.
        //
        // NON-FINITE INPUT IS HANDLED PER CHANNEL. A NaN or an infinity on one electrode is that
        // electrode's dropout and says nothing about its neighbours, so a frame is not all-or-
        // nothing: a channel whose sample is not finite holds its own last output and leaves its
        // own state completely untouched, while every other channel in the same frame is filtered
        // normally. isLastInputFinite(channel) reports the last sample OFFERED TO THAT CHANNEL, so
        // it is a per-channel flag and, exactly as in SosFilter, it describes one sample and not a
        // history. The channel that held is back in step the moment a finite sample arrives on it:
        // its later outputs are the samples it would have had if the bad one had never been
        // offered.
        //
        // Distinct objects are safe to use from different threads. One object is not -- and that
        // includes two threads taking different channels of the same bank, because processFrame and
        // filter both write the shared flag array and the shared held-output array. A bank split
        // across threads is two banks.
        template <std::floating_point T = double>
        class SosFilterBank {

        public:
            using Parameters = SosParameters<T>;

            // A default-constructed bank has no design and no channels. It is there so that a bank
            // can be a member of something built before the channel count is known.
            SosFilterBank() = default;
            SosFilterBank(const Parameters& parameters, std::size_t channelCount);

            // Set-up. Allocates, validates and throws; never call either from a sample loop.
            //
            // setParameters KEEPS the channel count, because the design and the channel count are
            // answers to different questions: re-designing a filter mid-session is a change of
            // cutoff, not a change of amplifier. Both reset the state -- the old state belongs to
            // the old design, and after a change of channel count it does not even describe the
            // same channels, since the section-major layout is indexed by the channel count itself.
            void setParameters(const Parameters& parameters);
            void setChannelCount(std::size_t channelCount);

            [[nodiscard]] const Parameters& getParameters() const noexcept { return p_; }
            [[nodiscard]] std::size_t getChannelCount() const noexcept { return channelCount_; }
            [[nodiscard]] std::size_t getSectionCount() const noexcept { return p_.sections.size(); }
            [[nodiscard]] double getSampleRateHz() const noexcept { return p_.sampleRateHz; }

            // One sample of every channel, in channel order. noexcept and allocation-free.
            //
            // Correct when out and in are the same memory: each channel is read from in once,
            // before anything is written to out, and no channel ever reads another channel's slot.
            // A size mismatch is a programming error and not a run-time condition -- there is no
            // data a user can supply that makes spans the caller sized disagree with the channel
            // count it asked for -- so it is an assert in debug and undefined otherwise.
            void processFrame(std::span<const T> in, std::span<T> out) noexcept;

            // One channel, one sample, for callers whose channels do not arrive together. Bit for
            // bit the answer processFrame gives that channel: it is the same recursion in the same
            // order on the same state words.
            //
            // channel < getChannelCount(), on the same terms as processFrame's span sizes: a
            // channel index a caller made up is a programming error and not a run-time condition,
            // so it is an assert in debug and undefined otherwise.
            T filter(std::size_t channel, T x) noexcept;

            void resetState() noexcept;

            // Seed each channel with the state its cascade would have settled into for a constant
            // input of that channel's steadyValuePerChannel entry, so that the first frame is
            // already settled. The seeding is chained through the sections exactly as SosFilter's
            // is -- section k is seeded with the settled OUTPUT of section k-1 -- and it is per
            // channel, so a bank of electrodes each sitting at its own offset starts settled on all
            // of them.
            //
            // A channel whose seed is not finite is reset to rest, and only that channel: the seed
            // goes straight into the recursion, so a seed that cannot be used is no seed. The other
            // channels in the same span are still seeded.
            void resetState(std::span<const T> steadyValuePerChannel) noexcept;

            // False when the last sample offered to THIS channel was a NaN or an infinity, true
            // again after the next finite sample on it. Reset by both resetState overloads, by
            // setParameters and by setChannelCount.
            //
            // This and the two state observers below take the same precondition as filter and
            // processFrame -- the indices are the caller's to keep in range -- and say so the same
            // way, with an assert. Only a debug build catches a bad index; the point of the assert
            // is that every entry point of this class states the same rule.
            [[nodiscard]] bool isLastInputFinite(std::size_t channel) const noexcept {
                assert(channel < channelCount_);
                return lastInputFinite_[channel] != 0;
            }

            // The live state of one section of one channel, for diagnostics and for the tests that
            // assert on the seeding. Reading it is how a caller sees the section-major layout
            // without being handed the flat arrays to write into.
            [[nodiscard]] T getState1(std::size_t section, std::size_t channel) const noexcept {
                assert(section < getSectionCount() && channel < channelCount_);
                return s1_[section * channelCount_ + channel];
            }
            [[nodiscard]] T getState2(std::size_t section, std::size_t channel) const noexcept {
                assert(section < getSectionCount() && channel < channelCount_);
                return s2_[section * channelCount_ + channel];
            }

        private:
            Parameters p_{};
            std::size_t channelCount_{ 0 };
            // sections*channels each, section-major: section k of channel c is at k*channelCount+c.
            std::vector<T> s1_, s2_;
            // channelCount_ each. lastInputFinite_ is a byte per channel and not std::vector<bool>:
            // that specialisation packs bits, so two channels of the same frame would be a
            // read-modify-write of one shared word, and its elements have no address to take.
            std::vector<T> lastOutput_;
            std::vector<char> lastInputFinite_;
        };

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const SosFilterBank<T>& bank);
    }// namespace filter
}// namespace rtb

// The definitions. They sit in a .tpp so that this header stays the interface; it is included
// here, inside the guard, because a class template has no separate translation unit.
#include "SosFilterBank.tpp"

#endif
