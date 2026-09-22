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

// The multi-channel bank.
//
// Two kinds of oracle. The outer one is scipy: channel 0 carries the golden noise input unchanged,
// so its output has to be scipy.signal.sosfilt's, which is what says the bank filters correctly at
// all rather than merely consistently. The inner one is equivalence: every other channel is checked
// against an independent SosFilter object fed the same samples, BIT FOR BIT, because the bank
// exists to be a faster spelling of exactly that and any difference is a defect in the layout or in
// the order the recursion is walked. The two together close the loop -- SosFilter itself is pinned
// against scipy in testSosFilter -- and neither on its own would.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
#include <span>
#include <sstream>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

#include "rtb/Filter/Biquad.h"
#include "rtb/Filter/SosFilter.h"
#include "rtb/Filter/SosFilterBank.h"
#include "rtb/Filter/Types.h"
#include "support/Check.h"
#include "support/Signals.h"
#include "support/goldens/Filtering.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    // The whole sample loop is noexcept, as the contract requires. Asserted at compile time here
    // rather than in the shared testRealTimeSafety, so that this suite carries the statement about
    // its own class; the allocation counting for processFrame lives there.
    static_assert(noexcept(std::declval<SosFilterBank<double>&>().filter(std::size_t{ 0 }, 0.0)));
    static_assert(noexcept(std::declval<SosFilterBank<float>&>().filter(std::size_t{ 0 }, 0.0f)));
    static_assert(noexcept(std::declval<SosFilterBank<double>&>().processFrame(
        std::declval<std::span<const double>>(), std::declval<std::span<double>>())));
    static_assert(noexcept(std::declval<SosFilterBank<float>&>().processFrame(
        std::declval<std::span<const float>>(), std::declval<std::span<float>>())));
    static_assert(noexcept(std::declval<SosFilterBank<double>&>().resetState()));
    static_assert(noexcept(
        std::declval<SosFilterBank<double>&>().resetState(std::declval<std::span<const double>>())));
    static_assert(noexcept(std::declval<const SosFilterBank<double>&>().isLastInputFinite(0)));
    static_assert(noexcept(std::declval<const SosFilterBank<double>&>().getChannelCount()));
    static_assert(noexcept(std::declval<const SosFilterBank<double>&>().getSectionCount()));
    static_assert(noexcept(std::declval<const SosFilterBank<double>&>().getSampleRateHz()));
    static_assert(noexcept(std::declval<const SosFilterBank<double>&>().getParameters()));
    static_assert(noexcept(std::declval<const SosFilterBank<double>&>().getState1(0, 0)));
    static_assert(noexcept(std::declval<const SosFilterBank<double>&>().getState2(0, 0)));

    // A golden design is sectionCount rows of six doubles laid out as scipy lays them out:
    // b0, b1, b2, a0, a1, a2. testSosFilter.cpp, testBiquad.cpp and testTypes.cpp each have their
    // own reader of the same layout, and so does this file: they differ in what they return and in
    // the sample type, and a shared header would be one more file for parallel work to collide on.
    template <std::floating_point T>
    [[nodiscard]] SosParameters<T> parametersFromGolden(const goldens::SosFilterCase& golden) {
        SosParameters<T> sos;
        // The golden filtering cases carry no sample rate of their own -- sosfilt does not need one
        // -- so a nominal positive rate satisfies the set-up contract. Nothing here depends on it.
        sos.sampleRateHz = 1000.0;
        for (std::size_t k = 0; k < golden.sectionCount; ++k) {
            const double* row = golden.sections + 6 * k;
            sos.sections.push_back(BiquadCoefficients<T>{ static_cast<T>(row[0]), static_cast<T>(row[1]),
                                                          static_cast<T>(row[2]), static_cast<T>(row[4]),
                                                          static_cast<T>(row[5]) });
        }
        return sos;
    }

    // The order-4 low-pass at 6 Hz and 1000 Hz: two sections, so a bank that treated a cascade as
    // one section would show, and narrow enough that the state runs far from the output.
    [[nodiscard]] const goldens::SosFilterCase& twoSectionGolden() {
        return goldens::sosFilterCases[3];
    }

    [[nodiscard]] SosParameters<double> twoSectionDesign() {
        return parametersFromGolden<double>(twoSectionGolden());
    }

    constexpr std::size_t bankChannels = 256;

    // Channel c carries the golden noise rotated by c samples and scaled by 1 + c/100, so that no
    // two channels carry the same signal -- a bank that filtered channel 0 and copied it everywhere
    // would pass every equality below otherwise -- and so that channel 0 carries the golden input
    // unchanged and can be compared against scipy.
    [[nodiscard]] double channelInput(std::size_t channel, std::size_t sample) {
        const double rotated = goldens::noiseInput[(sample + channel) % goldens::noiseLength];
        return rotated * (1.0 + static_cast<double>(channel) / 100.0);
    }

    int runBankMatchesIndependentFilters() {
        bool failed{ false };
        std::size_t totalDifferences{ 0 };
        double worstAgainstScipy{ 0.0 };
        std::string worstName;

        for (std::size_t index = 0; index < goldens::sosFilterCaseCount; ++index) {
            const goldens::SosFilterCase& golden = goldens::sosFilterCases[index];
            const SosParameters<double> design(parametersFromGolden<double>(golden));

            SosFilterBank<double> bank(design, bankChannels);
            std::vector<SosFilter<double>> independent;
            independent.reserve(bankChannels);
            for (std::size_t channel = 0; channel < bankChannels; ++channel)
                independent.emplace_back(design);

            std::vector<double> frame(bankChannels), out(bankChannels);
            std::size_t differences{ 0 };
            double scipyWorst{ 0.0 };
            for (std::size_t sample = 0; sample < goldens::noiseLength; ++sample) {
                for (std::size_t channel = 0; channel < bankChannels; ++channel)
                    frame[channel] = channelInput(channel, sample);
                bank.processFrame(std::span<const double>(frame), std::span<double>(out));
                for (std::size_t channel = 0; channel < bankChannels; ++channel) {
                    if (out[channel] != independent[channel].filter(frame[channel]))
                        ++differences;
                }
                scipyWorst = std::max(scipyWorst, std::abs(out[0] - golden.noiseResponse[sample]));
            }

            totalDifferences += differences;
            failed |= check(differences == 0,
                            std::string("256 bank channels are bit for bit 256 SosFilters for ")
                                + golden.name + ", differing samples " + std::to_string(differences));
            // The tolerance testSosFilter uses against the same golden, for the same reason: the
            // measured difference is 0 on both compilers, and 1e-12 is where a contracted
            // multiply-add stops and a dropped section starts.
            failed |= checkClose(scipyWorst, 0.0, 1e-12,
                                 std::string("and channel 0 is scipy.signal.sosfilt's own output for ")
                                     + golden.name);
            if (scipyWorst > worstAgainstScipy) {
                worstAgainstScipy = scipyWorst;
                worstName = golden.name;
            }
        }

        std::cout << "\t" << goldens::sosFilterCaseCount << " designs x " << bankChannels
                  << " channels x " << goldens::noiseLength << " samples, differing samples "
                  << totalDifferences << ", worst error against scipy "
                  << atFullPrecision(worstAgainstScipy) << " (" << worstName << ")" << std::endl;

        // filter(channel, x) has to give the same answer as processFrame, and the channel order it
        // is called in must not matter. Driven backwards so that an implementation which had come
        // to depend on ascending order fails here.
        const SosParameters<double> design(twoSectionDesign());
        SosFilterBank<double> byFrame(design, bankChannels);
        SosFilterBank<double> byChannel(design, bankChannels);
        std::vector<double> frame(bankChannels), out(bankChannels);
        std::size_t perChannelDifferences{ 0 };
        std::size_t channelsThatDiffer{ 0 };
        for (std::size_t sample = 0; sample < goldens::noiseLength; ++sample) {
            for (std::size_t channel = 0; channel < bankChannels; ++channel)
                frame[channel] = channelInput(channel, sample);
            byFrame.processFrame(std::span<const double>(frame), std::span<double>(out));
            for (std::size_t back = bankChannels; back > 0; --back) {
                const std::size_t channel = back - 1;
                if (byChannel.filter(channel, frame[channel]) != out[channel])
                    ++perChannelDifferences;
            }
            if (out[1] != out[0])
                ++channelsThatDiffer;
        }
        failed |= check(perChannelDifferences == 0,
                        "filter(channel, x) called in descending channel order is bit for bit "
                        "processFrame, differing samples " + std::to_string(perChannelDifferences));
        // Without this every equality above would also hold for a bank that wrote one channel's
        // answer into all 256 slots.
        failed |= check(channelsThatDiffer == goldens::noiseLength,
                        "and the channels really do carry different signals, frames where channel 1 "
                        "differs from channel 0 " + std::to_string(channelsThatDiffer));
        return failed ? 1 : 0;
    }

    int runResetPerChannel() {
        bool failed{ false };
        const SosParameters<double> design(twoSectionDesign());
        constexpr std::size_t channels = 4;
        const double notANumber = std::numeric_limits<double>::quiet_NaN();

        // Channel 3 is asked for a seed it cannot use. Its neighbours must still be seeded.
        const std::vector<double> seeds{ 700.0, 0.0, -12.5, notANumber };
        SosFilterBank<double> bank(design, channels);
        // Drive it somewhere else first, so that the seeding is writing over live state rather than
        // over the zeros it was constructed with.
        std::vector<double> junk(channels, 123.0), junkOut(channels);
        for (std::size_t i = 0; i < 50; ++i)
            bank.processFrame(std::span<const double>(junk), std::span<double>(junkOut));
        bank.resetState(std::span<const double>(seeds));

        std::size_t stateDifferences{ 0 };
        for (std::size_t channel = 0; channel < channels; ++channel) {
            // The oracle is SosFilter's own chained seeding, which testSosFilter pins against
            // scipy.signal.sosfilt_zi. A non-finite seed is SosFilter's fall-back to rest.
            SosFilter<double> reference(design);
            reference.resetState(seeds[channel]);
            for (std::size_t section = 0; section < bank.getSectionCount(); ++section) {
                if (bank.getState1(section, channel) != reference.getSections()[section].getState1())
                    ++stateDifferences;
                if (bank.getState2(section, channel) != reference.getSections()[section].getState2())
                    ++stateDifferences;
            }
        }
        failed |= check(stateDifferences == 0,
                        "every channel is seeded exactly as a SosFilter given its own value is, "
                        "differing state words " + std::to_string(stateDifferences));

        std::size_t seededChannelsDisturbed{ 0 };
        for (std::size_t section = 0; section < bank.getSectionCount(); ++section) {
            // Channel 3 is the one whose seed was a NaN: it, and only it, is at rest.
            if (bank.getState1(section, 3) != 0.0 || bank.getState2(section, 3) != 0.0)
                ++seededChannelsDisturbed;
            for (std::size_t channel = 0; channel < 3; ++channel) {
                if (seeds[channel] != 0.0
                    && bank.getState1(section, channel) == 0.0
                    && bank.getState2(section, channel) == 0.0)
                    ++seededChannelsDisturbed;
            }
        }
        failed |= check(seededChannelsDisturbed == 0,
                        "the NaN seed left its own channel at rest and every other channel seeded, "
                        "channels in the wrong state " + std::to_string(seededChannelsDisturbed));

        // The point of the seeding: a seeded channel is settled from its first sample, and the
        // channel whose seed was a NaN is at rest and shows the full transient instead.
        std::vector<double> constantFrame{ 700.0, 0.0, -12.5, 700.0 };
        std::vector<double> out(channels);
        bank.processFrame(std::span<const double>(constantFrame), std::span<double>(out));
        failed |= checkClose(out[0], 700.0, 1e-9, "a channel seeded with 700 is settled on its first sample");
        failed |= checkClose(out[1], 0.0, 1e-9, "a channel seeded with 0 stays at 0 on a 0 input");
        failed |= checkClose(out[2], -12.5, 1e-9, "and a channel seeded with -12.5 is settled too");
        // The negative control for the whole case: from rest the first output of the same 700 is
        // nowhere near settled, so "settled" above is a statement about the seeding and not about
        // the filter being fast.
        failed |= check(std::abs(out[3] - 700.0) > 100.0,
                        "while the channel whose seed was a NaN is at rest and far below it, first "
                        "output " + atFullPrecision(out[3]));
        // resetState() puts every channel back to rest, and what follows is a fresh bank's answer.
        SosFilterBank<double> driven(design, channels);
        std::vector<double> frame(channels), drivenOut(channels);
        for (std::size_t sample = 0; sample < 200; ++sample) {
            for (std::size_t channel = 0; channel < channels; ++channel)
                frame[channel] = channelInput(channel, sample);
            driven.processFrame(std::span<const double>(frame), std::span<double>(drivenOut));
        }
        double largestStateBefore{ 0.0 };
        for (std::size_t section = 0; section < driven.getSectionCount(); ++section) {
            for (std::size_t channel = 0; channel < channels; ++channel)
                largestStateBefore =
                    std::max(largestStateBefore, std::abs(driven.getState1(section, channel)));
        }
        failed |= check(largestStateBefore > 1e-6,
                        "before the reset the bank is holding live state, largest |s1| "
                            + atFullPrecision(largestStateBefore));
        driven.resetState();
        std::size_t stillHolding{ 0 };
        for (std::size_t section = 0; section < driven.getSectionCount(); ++section) {
            for (std::size_t channel = 0; channel < channels; ++channel) {
                if (driven.getState1(section, channel) != 0.0 || driven.getState2(section, channel) != 0.0)
                    ++stillHolding;
            }
        }
        failed |= check(stillHolding == 0,
                        "resetState() puts every section of every channel back to rest, state words "
                        "holding something else " + std::to_string(stillHolding));

        SosFilterBank<double> freshBank(design, channels);
        std::vector<double> afterReset(channels), fromFresh(channels);
        std::size_t differences{ 0 };
        for (std::size_t sample = 0; sample < goldens::noiseLength; ++sample) {
            for (std::size_t channel = 0; channel < channels; ++channel)
                frame[channel] = channelInput(channel, sample);
            driven.processFrame(std::span<const double>(frame), std::span<double>(afterReset));
            freshBank.processFrame(std::span<const double>(frame), std::span<double>(fromFresh));
            for (std::size_t channel = 0; channel < channels; ++channel) {
                if (afterReset[channel] != fromFresh[channel])
                    ++differences;
            }
        }
        failed |= check(differences == 0,
                        "and everything filtered after it is bit for bit a newly built bank, differing "
                        "samples " + std::to_string(differences));
        return failed ? 1 : 0;
    }

    int runProcessFrameIsInPlaceSafe() {
        bool failed{ false };
        const SosParameters<double> design(twoSectionDesign());
        constexpr std::size_t channels = 8;
        SosFilterBank<double> twoBuffers(design, channels);
        SosFilterBank<double> inPlace(design, channels);

        std::vector<double> frame(channels), out(channels), samples(channels);
        std::size_t differences{ 0 };
        std::size_t actuallyFiltered{ 0 };
        for (std::size_t sample = 0; sample < goldens::noiseLength; ++sample) {
            for (std::size_t channel = 0; channel < channels; ++channel) {
                frame[channel] = channelInput(channel, sample);
                samples[channel] = frame[channel];
            }
            // A dropout in the middle of the frame, so that the in-place path is exercised on the
            // branch that writes a held value rather than a filtered one.
            if (sample == 100) {
                frame[3] = std::numeric_limits<double>::quiet_NaN();
                samples[3] = frame[3];
            }
            twoBuffers.processFrame(std::span<const double>(frame), std::span<double>(out));
            inPlace.processFrame(std::span<const double>(samples), std::span<double>(samples));
            for (std::size_t channel = 0; channel < channels; ++channel) {
                if (samples[channel] != out[channel])
                    ++differences;
                if (out[channel] != frame[channel])
                    ++actuallyFiltered;
            }
        }
        failed |= check(differences == 0,
                        "processFrame with in and out the same memory is bit for bit the two-buffer "
                        "answer, differing samples " + std::to_string(differences));
        // Without this the equality above would also hold for a processFrame that wrote nothing at
        // all, or that copied its input through.
        failed |= check(actuallyFiltered > channels * goldens::noiseLength / 2,
                        "and the output is not the input copied through, samples that differ from "
                        "their input " + std::to_string(actuallyFiltered) + " of "
                            + std::to_string(channels * goldens::noiseLength));
        return failed ? 1 : 0;
    }

    int runChannelCountChangeResetsState() {
        bool failed{ false };
        const SosParameters<double> design(twoSectionDesign());
        constexpr std::size_t channels = 4;

        SosFilterBank<double> bank(design, channels);
        std::vector<double> constantFrame(channels, 700.0), out(channels);
        for (std::size_t i = 0; i < 200; ++i)
            bank.processFrame(std::span<const double>(constantFrame), std::span<double>(out));
        double largestState{ 0.0 };
        for (std::size_t section = 0; section < bank.getSectionCount(); ++section) {
            for (std::size_t channel = 0; channel < channels; ++channel)
                largestState = std::max(largestState, std::abs(bank.getState1(section, channel)));
        }
        failed |= check(largestState > 1.0,
                        "the bank is holding live state before the channel count changes, largest |s1| "
                            + atFullPrecision(largestState));

        // The same count is still a change: the arrays are rebuilt, and carrying the old state
        // across would be carrying state whose meaning depends on a layout that was just rewritten.
        bank.setChannelCount(channels);
        std::size_t stillHolding{ 0 };
        for (std::size_t section = 0; section < bank.getSectionCount(); ++section) {
            for (std::size_t channel = 0; channel < channels; ++channel) {
                if (bank.getState1(section, channel) != 0.0 || bank.getState2(section, channel) != 0.0)
                    ++stillHolding;
            }
        }
        failed |= check(stillHolding == 0,
                        "setChannelCount with the SAME count still resets every state word, words "
                        "holding something else " + std::to_string(stillHolding));
        failed |= check(bank.getChannelCount() == channels, "and the channel count is what was asked for");

        SosFilterBank<double> fresh(design, channels);
        std::vector<double> afterChange(channels), fromFresh(channels);
        std::size_t differences{ 0 };
        for (std::size_t sample = 0; sample < 100; ++sample) {
            std::vector<double> frame(channels);
            for (std::size_t channel = 0; channel < channels; ++channel)
                frame[channel] = channelInput(channel, sample);
            bank.processFrame(std::span<const double>(frame), std::span<double>(afterChange));
            fresh.processFrame(std::span<const double>(frame), std::span<double>(fromFresh));
            for (std::size_t channel = 0; channel < channels; ++channel) {
                if (afterChange[channel] != fromFresh[channel])
                    ++differences;
            }
        }
        failed |= check(differences == 0,
                        "and the bank filters as a newly built one does, differing samples "
                            + std::to_string(differences));

        // Growing and shrinking. The state array is sections*channels long, so a count that changed
        // without the arrays being rebuilt would read another channel's state or run off the end.
        bank.setChannelCount(9);
        failed |= check(bank.getChannelCount() == 9, "the bank can grow to 9 channels");
        std::size_t grownHolding{ 0 };
        for (std::size_t section = 0; section < bank.getSectionCount(); ++section) {
            for (std::size_t channel = 0; channel < 9; ++channel) {
                if (bank.getState1(section, channel) != 0.0 || bank.getState2(section, channel) != 0.0)
                    ++grownHolding;
            }
        }
        failed |= check(grownHolding == 0,
                        "and every one of the 9 channels starts at rest, words holding something else "
                            + std::to_string(grownHolding));
        std::vector<double> nineIn(9, 700.0), nineOut(9);
        for (std::size_t i = 0; i < 2000; ++i)
            bank.processFrame(std::span<const double>(nineIn), std::span<double>(nineOut));
        failed |= checkClose(nineOut[8], 700.0, 1e-9,
                             "and the highest new channel is a working low-pass, settling on 700");

        bank.setChannelCount(2);
        failed |= check(bank.getChannelCount() == 2, "and it can shrink to 2");
        failed |= check(bank.getState1(1, 1) == 0.0 && bank.getState2(1, 1) == 0.0,
                        "with its state at rest again");

        // setParameters resets the state too, and the bank is driven to a live state first so that
        // the reset is asserted and not merely assumed: the shrink above left every word at zero,
        // where a setParameters that carried the old state across would be invisible.
        std::vector<double> twoIn(2, 700.0), twoOut(2);
        for (std::size_t i = 0; i < 2000; ++i)
            bank.processFrame(std::span<const double>(twoIn), std::span<double>(twoOut));
        double largestBeforeDesignChange{ 0.0 };
        for (std::size_t section = 0; section < bank.getSectionCount(); ++section) {
            for (std::size_t channel = 0; channel < 2; ++channel) {
                largestBeforeDesignChange =
                    std::max(largestBeforeDesignChange, std::abs(bank.getState1(section, channel)));
            }
        }
        failed |= check(largestBeforeDesignChange > 1.0,
                        "the bank is holding live state before the design changes, largest |s1| "
                            + atFullPrecision(largestBeforeDesignChange));

        // setParameters keeps the channel count, and takes the new section count with it.
        const SosParameters<double> order10(parametersFromGolden<double>(goldens::sosFilterCases[9]));
        bank.setParameters(order10);
        failed |= check(bank.getChannelCount() == 2, "setParameters keeps the channel count");
        failed |= check(bank.getSectionCount() == 5,
                        "and takes the new design's section count, measured "
                            + std::to_string(bank.getSectionCount()));
        std::size_t carriedAcross{ 0 };
        for (std::size_t section = 0; section < bank.getSectionCount(); ++section) {
            for (std::size_t channel = 0; channel < 2; ++channel) {
                if (bank.getState1(section, channel) != 0.0 || bank.getState2(section, channel) != 0.0)
                    ++carriedAcross;
            }
        }
        failed |= check(carriedAcross == 0,
                        "and resets every state word, because the old state belongs to the old "
                        "design, words holding something else " + std::to_string(carriedAcross));

        // The same statement read out of the output rather than out of the arrays: the first frame
        // after the change is the first frame of a bank that has only ever had this design.
        SosFilterBank<double> freshOrder10(order10, 2);
        std::vector<double> fromFreshOrder10(2);
        bank.processFrame(std::span<const double>(twoIn), std::span<double>(twoOut));
        freshOrder10.processFrame(std::span<const double>(twoIn), std::span<double>(fromFreshOrder10));
        failed |= checkClose(twoOut[0], fromFreshOrder10[0], 0.0,
                             "and its first frame is a newly built bank's, bit for bit, on channel 0");
        failed |= checkClose(twoOut[1], fromFreshOrder10[1], 0.0, "and on channel 1");

        for (std::size_t i = 0; i < 5000; ++i)
            bank.processFrame(std::span<const double>(twoIn), std::span<double>(twoOut));
        failed |= checkClose(twoOut[1], 700.0, 1e-6,
                             "and the order-10 design runs on every channel it kept");
        return failed ? 1 : 0;
    }

    int runNonFiniteInputIsHeldPerChannel() {
        bool failed{ false };
        const SosParameters<double> design(twoSectionDesign());
        constexpr std::size_t channels = 4;
        constexpr std::size_t badSample = 100;
        const double notANumber = std::numeric_limits<double>::quiet_NaN();
        const double infinity = std::numeric_limits<double>::infinity();
        const double bad[channels]{ 0.0, notANumber, infinity, -infinity };
        const char* const badNames[channels]{ "nothing", "a NaN", "a positive infinity",
                                              "a negative infinity" };

        // Two oracles, both SosFilter fed one channel's samples: the clean channel gets the whole
        // signal, and a channel that held gets the signal with that one sample REMOVED, because the
        // contract says its state is untouched and so every later sample must be exactly what it
        // would have been had the bad one never been offered.
        std::vector<std::vector<double>> reference(channels);
        for (std::size_t channel = 0; channel < channels; ++channel) {
            SosFilter<double> oracle(design);
            for (std::size_t sample = 0; sample < goldens::noiseLength; ++sample) {
                if (channel != 0 && sample == badSample)
                    continue;
                reference[channel].push_back(oracle.filter(channelInput(channel, sample)));
            }
        }

        SosFilterBank<double> bank(design, channels);
        std::vector<double> frame(channels), out(channels);
        std::size_t differences{ 0 };
        std::size_t flagWrong{ 0 };
        std::size_t nonFiniteOutputs{ 0 };
        std::vector<double> heldValue(channels, 0.0);
        std::vector<double> previousOutput(channels, 0.0);
        for (std::size_t sample = 0; sample < goldens::noiseLength; ++sample) {
            for (std::size_t channel = 0; channel < channels; ++channel)
                frame[channel] = channelInput(channel, sample);
            if (sample == badSample) {
                for (std::size_t channel = 1; channel < channels; ++channel)
                    frame[channel] = bad[channel];
            }
            bank.processFrame(std::span<const double>(frame), std::span<double>(out));
            for (std::size_t channel = 0; channel < channels; ++channel) {
                const bool expectFinite = !(sample == badSample && channel != 0);
                if (bank.isLastInputFinite(channel) != expectFinite)
                    ++flagWrong;
                if (!std::isfinite(out[channel]))
                    ++nonFiniteOutputs;
                if (sample == badSample && channel != 0) {
                    heldValue[channel] = out[channel];
                    continue;
                }
                // Channel 0 never skips a sample; the others are one sample behind after the hold.
                const std::size_t referenceIndex =
                    (channel == 0 || sample < badSample) ? sample : sample - 1;
                if (out[channel] != reference[channel][referenceIndex])
                    ++differences;
            }
            if (sample + 1 == badSample)
                previousOutput = out;
        }

        failed |= check(differences == 0,
                        "every sample of every channel is bit for bit an independent SosFilter that "
                        "never saw the bad sample, differing samples " + std::to_string(differences));
        failed |= check(flagWrong == 0,
                        "isLastInputFinite is false exactly for the channels whose sample was bad, "
                        "wrong verdicts " + std::to_string(flagWrong));
        failed |= check(nonFiniteOutputs == 0,
                        "and no output anywhere in the bank is non-finite, measured "
                            + std::to_string(nonFiniteOutputs));
        for (std::size_t channel = 1; channel < channels; ++channel) {
            failed |= checkClose(heldValue[channel], previousOutput[channel], 0.0,
                                 std::string("the channel fed ") + badNames[channel]
                                     + " holds its own previous output, exactly");
        }

        // The whole frame is not poisoned by one channel: channel 0, whose sample was fine, is the
        // full-signal oracle at that very frame and afterwards, which the loop above already
        // asserted -- what is added here is that the held channels really did differ from it, so
        // "held" is not "happened to agree".
        failed |= check(heldValue[1] != reference[0][badSample],
                        "while the channel that held is not the clean channel's answer");

        // The same per channel through filter(channel, x), including the value the channel HOLDS,
        // which is what the call returns on the bad sample itself. Everything else here is about
        // the samples AFTER the hold, and those come out right even for a filter() that returned a
        // stale or a zero held value, so the returned value is compared against the channel's own
        // previous return on the very sample it holds.
        SosFilterBank<double> bySample(design, channels);
        std::size_t sampleDifferences{ 0 };
        std::size_t heldWrong{ 0 };
        std::vector<double> lastFromFilter(channels, 0.0);
        std::vector<double> heldFromFilter(channels, 0.0);
        for (std::size_t sample = 0; sample < goldens::noiseLength; ++sample) {
            for (std::size_t channel = 0; channel < channels; ++channel) {
                double x = channelInput(channel, sample);
                if (sample == badSample && channel != 0)
                    x = bad[channel];
                const double got = bySample.filter(channel, x);
                if (sample == badSample && channel != 0) {
                    heldFromFilter[channel] = got;
                    if (got != lastFromFilter[channel])
                        ++heldWrong;
                    continue;
                }
                const std::size_t referenceIndex =
                    (channel == 0 || sample < badSample) ? sample : sample - 1;
                if (got != reference[channel][referenceIndex])
                    ++sampleDifferences;
                lastFromFilter[channel] = got;
            }
        }
        failed |= check(sampleDifferences == 0,
                        "filter(channel, x) holds per channel the same way, differing samples "
                            + std::to_string(sampleDifferences));
        failed |= check(heldWrong == 0,
                        "and returns that channel's own previous output on the sample it holds, "
                        "exactly, wrong holds " + std::to_string(heldWrong));
        for (std::size_t channel = 1; channel < channels; ++channel) {
            // Otherwise "it held" would be satisfied by a filter that returned the zero it started
            // from and never wrote a held value at all.
            failed |= check(heldFromFilter[channel] != 0.0,
                            std::string("with a held value that is a real output, the channel fed ")
                                + badNames[channel] + " holding "
                                + atFullPrecision(heldFromFilter[channel]));
        }

        // The negative control that says the hold is doing something: the atom this is built from
        // deliberately does not check, and one NaN poisons it for ever.
        Biquad<double> unguarded(design.sections[0]);
        unguarded.filter(notANumber);
        failed |= check(!std::isfinite(unguarded.filter(1.0)),
                        "while a raw Biquad, which does not check, is poisoned for ever by one NaN");

        // A non-finite sample before there is any output to hold gives the initial held value, and
        // a seeded channel holds its seeded level.
        SosFilterBank<double> fresh(design, channels);
        std::vector<double> allBad(channels, notANumber), freshOut(channels);
        fresh.processFrame(std::span<const double>(allBad), std::span<double>(freshOut));
        failed |= checkClose(freshOut[0], 0.0, 0.0,
                             "a NaN before any valid sample yields 0 from a zero state");
        const std::vector<double> seeds(channels, 700.0);
        SosFilterBank<double> seeded(design, channels);
        seeded.resetState(std::span<const double>(seeds));
        seeded.processFrame(std::span<const double>(allBad), std::span<double>(freshOut));
        failed |= checkClose(freshOut[2], 700.0, 1e-9,
                             "and the seeded level after resetState(700 on every channel)");
        return failed ? 1 : 0;
    }

    int runRejectsBadSetUp() {
        bool failed{ false };
        const SosParameters<double> good(twoSectionDesign());

        SosParameters<double> empty;
        empty.sampleRateHz = 1000.0;
        failed |= checkThrows([&] { SosFilterBank<double> bank(empty, 4); },
                              "SosFilterBank::setParameters: sections must not be empty",
                              "the constructor rejects a design with no sections, naming this class");
        failed |= checkThrows(
            [&] {
                SosFilterBank<double> bank;
                bank.setChannelCount(4);
                bank.setParameters(empty);
            },
            "sections must not be empty", "and so does setParameters");

        SosParameters<double> badRate(good);
        badRate.sampleRateHz = 0.0;
        failed |= checkThrows([&] { SosFilterBank<double> bank(badRate, 4); }, "sampleRateHz=0",
                              "a sample rate of zero is rejected and named");
        badRate.sampleRateHz = -1000.0;
        failed |= checkThrows([&] { SosFilterBank<double> bank(badRate, 4); }, "sampleRateHz=-1000",
                              "a negative sample rate is rejected and named");
        badRate.sampleRateHz = std::numeric_limits<double>::quiet_NaN();
        failed |= checkThrows([&] { SosFilterBank<double> bank(badRate, 4); },
                              "must be finite and positive", "and so is a NaN sample rate");

        const char* const names[]{ "b0", "b1", "b2", "a1", "a2" };
        for (std::size_t i = 0; i < 5; ++i) {
            SosParameters<double> design(good);
            double* const fields[]{ &design.sections[1].b0, &design.sections[1].b1, &design.sections[1].b2,
                                    &design.sections[1].a1, &design.sections[1].a2 };
            *fields[i] = std::numeric_limits<double>::quiet_NaN();
            failed |= checkThrows([&] { SosFilterBank<double> bank(design, 4); },
                                  std::string("section 1 coefficient ") + names[i] + " is not finite",
                                  std::string("a NaN in ") + names[i]
                                      + " of section 1 is rejected and named");
        }

        SosParameters<double> unstable(good);
        unstable.sections[0].a1 = -1.5;
        unstable.sections[0].a2 = 0.25;
        failed |= checkThrows([&] { SosFilterBank<double> bank(unstable, 4); }, "section 0 is unstable",
                              "a section violating |a1| < 1 + a2 is rejected");
        failed |= checkThrows([&] { SosFilterBank<double> bank(unstable, 4); }, "got a1=-1.5, a2=0.25",
                              "and the message names a1 and a2");

        failed |= checkThrows([&] { SosFilterBank<double> bank(good, 0); }, "channelCount=0",
                              "a bank of zero channels is rejected and named");
        failed |= checkThrows(
            [&] {
                SosFilterBank<double> bank(good, 4);
                bank.setChannelCount(0);
            },
            "SosFilterBank::setChannelCount: channelCount must be positive",
            "and so is setChannelCount(0)");

        // And the design every rejection above was a perturbation of is accepted, so the throws are
        // about the perturbation and not about the bank refusing everything.
        SosFilterBank<double> accepted(good, 4);
        failed |= check(accepted.getSectionCount() == 2 && accepted.getChannelCount() == 4,
                        "while the unperturbed design and channel count are accepted");
        return failed ? 1 : 0;
    }

    int runBothTypesAndStreams() {
        bool failed{ false };
        const goldens::SosFilterCase& golden = twoSectionGolden();
        constexpr std::size_t channels = 4;

        // float is a first-class instantiation, and the statement about it is the same one made
        // about double: a bank channel is bit for bit a SosFilter of the same type. Against scipy a
        // float cascade is only good to about 1e-5 of the peak (testSosFilter measures it), so the
        // equality here is against SosFilter<float> and the accuracy claim is left where it is
        // measured.
        const SosParameters<float> narrowDesign(parametersFromGolden<float>(golden));
        SosFilterBank<float> narrowBank(narrowDesign, channels);
        std::vector<SosFilter<float>> narrowReference;
        narrowReference.reserve(channels);
        for (std::size_t channel = 0; channel < channels; ++channel)
            narrowReference.emplace_back(narrowDesign);
        std::vector<float> frame(channels), out(channels);
        std::size_t differences{ 0 };
        for (std::size_t sample = 0; sample < goldens::noiseLength; ++sample) {
            for (std::size_t channel = 0; channel < channels; ++channel)
                frame[channel] = static_cast<float>(channelInput(channel, sample));
            narrowBank.processFrame(std::span<const float>(frame), std::span<float>(out));
            for (std::size_t channel = 0; channel < channels; ++channel) {
                if (out[channel] != narrowReference[channel].filter(frame[channel]))
                    ++differences;
            }
        }
        failed |= check(differences == 0,
                        "a float bank is bit for bit float SosFilters, differing samples "
                            + std::to_string(differences));
        // And it really ran in float: the double bank on the same samples gives a different answer.
        // Both banks are stepped in ONE loop, so every comparison is a sample against the sample
        // that matches it. Run as two loops, with the double bank's output frame read after its own
        // loop had finished, this measured every float sample against one frozen final frame and
        // reported 0.14554973968567528 -- the signal's own excursion, not a precision difference --
        // and a "> 0" assertion on it held whatever either bank computed.
        SosFilterBank<double> wideBank(twoSectionDesign(), channels);
        SosFilterBank<float> narrowAgain(narrowDesign, channels);
        std::vector<double> wideFrame(channels), wideOut(channels);
        double largestGap{ 0.0 };
        for (std::size_t sample = 0; sample < goldens::noiseLength; ++sample) {
            for (std::size_t channel = 0; channel < channels; ++channel) {
                frame[channel] = static_cast<float>(channelInput(channel, sample));
                wideFrame[channel] = static_cast<double>(frame[channel]);
            }
            wideBank.processFrame(std::span<const double>(wideFrame), std::span<double>(wideOut));
            narrowAgain.processFrame(std::span<const float>(frame), std::span<float>(out));
            for (std::size_t channel = 0; channel < channels; ++channel)
                largestGap = std::max(largestGap, std::abs(static_cast<double>(out[channel])
                                                           - wideOut[channel]));
        }
        // A band and not "> 0". The gap is the float cascade's own round-off on this two-section
        // design over the golden noise: 3.0750702191481571e-06, the same digits on MSVC 14.44 and
        // on GCC 11.4. Both ends were measured on a broken bank. A bank that ran the recursion in
        // double and only stored its output as float lands at 3.7226328408745957e-09 -- one
        // rounding rather than a whole cascade of them -- which is what the floor separates it
        // from; a bank compared against the wrong sample lands at 0.14554973968567528, the signal's
        // own excursion, which is what the ceiling separates it from. The measured value sits about
        // thirty times inside each end.
        failed |= check(largestGap > 1e-7 && largestGap < 1e-4,
                        "and the float run is not the double run relabelled, largest difference "
                            + atFullPrecision(largestGap));

        SosFilterBank<double> bank(twoSectionDesign(), channels);
        const std::vector<double> seeds(channels, 700.0);
        bank.resetState(std::span<const double>(seeds));
        std::ostringstream stream;
        stream << bank;
        const std::string text(stream.str());
        std::cout << "\tSosFilterBank<double>: " << text << std::endl;
        failed |= check(text.find("SosFilterBank of 4 channels") != std::string::npos,
                        "the stream names the class and the channel count");
        failed |= check(text.find("sections=2") != std::string::npos, "and the design it carries");
        failed |= check(text.find("state [1][channel 0] s1=") != std::string::npos,
                        "and the live state of each section");
        failed |= check(text.find("lastInputFinite[channel 0]=true") != std::string::npos,
                        "and the non-finite flag");
        std::vector<double> nanFrame(channels, std::numeric_limits<double>::quiet_NaN());
        std::vector<double> nanOut(channels);
        bank.processFrame(std::span<const double>(nanFrame), std::span<double>(nanOut));
        std::ostringstream afterBadSample;
        afterBadSample << bank;
        failed |= check(afterBadSample.str().find("lastInputFinite[channel 0]=false") != std::string::npos,
                        "which turns false after a NaN");

        // float has its own specialisation of operator<<, and nothing else here instantiates it.
        std::ostringstream floatStream;
        floatStream << narrowBank;
        failed |= check(floatStream.str().find("state [0][channel 0] s1=") != std::string::npos,
                        "and the float bank streams its state too");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "bankMatchesIndependentFilters", &runBankMatchesIndependentFilters },
        { "resetPerChannel", &runResetPerChannel },
        { "processFrameIsInPlaceSafe", &runProcessFrameIsInPlaceSafe },
        { "channelCountChangeResetsState", &runChannelCountChangeResetsState },
        { "nonFiniteInputIsHeldPerChannel", &runNonFiniteInputIsHeldPerChannel },
        { "rejectsBadSetUp", &runRejectsBadSetUp },
        { "bothTypesAndStreams", &runBothTypesAndStreams },
    };

    int usage(const char* program) {
        std::cerr << "usage: " << program << " <case>\ncases:\n";
        for (const Case& c : cases)
            std::cerr << "    " << c.name << "\n";
        return 2;
    }
}// namespace

int main(int argc, char* argv[]) {
    if (argc != 2)
        return usage(argv[0]);
    for (const Case& c : cases) {
        if (std::strcmp(argv[1], c.name) == 0)
            return c.run();
    }
    std::cerr << "unknown case: " << argv[1] << "\n";
    return usage(argv[0]);
}
