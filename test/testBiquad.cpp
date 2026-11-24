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

// The single second-order section. Every oracle here is scipy or an identity, never this library.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <numbers>
#include <span>
#include <string>
#include <vector>

#include "rtb/Filter/Biquad.h"
#include "rtb/Filter/Types.h"
#include "support/Check.h"
#include "support/Signals.h"
#include "support/goldens/Designer.h"
#include "support/goldens/Filtering.h"
#include "support/goldens/ResponseGrid.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    // A golden section is six doubles laid out as scipy lays them out: b0, b1, b2, a0, a1, a2.
    template <std::floating_point T>
    [[nodiscard]] BiquadCoefficients<T> sectionFromGolden(const double* sections, std::size_t index) {
        const double* row = sections + 6 * index;
        return BiquadCoefficients<T>{ static_cast<T>(row[0]), static_cast<T>(row[1]), static_cast<T>(row[2]),
                                      static_cast<T>(row[4]), static_cast<T>(row[5]) };
    }

    // scipy's sosfilt output for a one-section cascade IS the output of one biquad.
    [[nodiscard]] std::vector<std::size_t> singleSectionFilterCases() {
        std::vector<std::size_t> indices;
        for (std::size_t i = 0; i < goldens::sosFilterCaseCount; ++i) {
            if (goldens::sosFilterCases[i].sectionCount == 1)
                indices.push_back(i);
        }
        return indices;
    }

    [[nodiscard]] std::vector<std::size_t> singleSectionDesigns() {
        std::vector<std::size_t> indices;
        for (std::size_t i = 0; i < goldens::sosDesignCount; ++i) {
            if (goldens::sosDesigns[i].sectionCount == 1)
                indices.push_back(i);
        }
        return indices;
    }

    int runTimeDomainCase(const char* what, const double* input, std::size_t length,
                          const double* goldens::SosFilterCase::*output, double tolerance) {
        bool failed{ false };
        const std::vector<std::size_t> indices(singleSectionFilterCases());
        if (indices.empty())
            return check(false, "there is at least one single-section golden case to run") ? 1 : 0;

        double worst{ 0.0 };
        for (std::size_t index : indices) {
            const goldens::SosFilterCase& golden = goldens::sosFilterCases[index];
            Biquad<double> biquad(sectionFromGolden<double>(golden.sections, 0));
            const double* want = golden.*output;
            double caseWorst{ 0.0 };
            for (std::size_t i = 0; i < length; ++i) {
                const double got = biquad.filter(input[i]);
                caseWorst = std::max(caseWorst, std::abs(got - want[i]));
            }
            worst = std::max(worst, caseWorst);
            failed |= checkClose(caseWorst, 0.0, tolerance,
                                 std::string(what) + " matches scipy for " + golden.name
                                     + ", worst absolute error over " + std::to_string(length) + " samples");
        }
        std::cout << "\tworst absolute error across every single-section golden: " << atFullPrecision(worst)
                  << std::endl;
        return failed ? 1 : 0;
    }

    // Measured worst absolute error against scipy.signal.sosfilt exactly 0 for all three signals on
    // MSVC 14.44 and GCC 11.4; 1e-14 leaves room for a contracted multiply-add.
    constexpr double timeDomainTolerance = 1e-14;

    int runImpulseResponseMatchesScipy() {
        return runTimeDomainCase("impulse response", goldens::impulseInput, goldens::impulseLength,
                                 &goldens::SosFilterCase::impulseResponse, timeDomainTolerance);
    }

    int runStepResponseMatchesScipy() {
        return runTimeDomainCase("step response", goldens::stepInput, goldens::stepLength,
                                 &goldens::SosFilterCase::stepResponse, timeDomainTolerance);
    }

    int runNoiseResponseMatchesScipy() {
        return runTimeDomainCase("noise response", goldens::noiseInput, goldens::noiseLength,
                                 &goldens::SosFilterCase::noiseResponse, timeDomainTolerance);
    }

    int runSteadyStateInitMatchesScipyZi() {
        bool failed{ false };
        for (std::size_t index : singleSectionFilterCases()) {
            const goldens::SosFilterCase& golden = goldens::sosFilterCases[index];
            const BiquadCoefficients<double> section(sectionFromGolden<double>(golden.sections, 0));
            Biquad<double> biquad(section);

            // sosfilt_zi is the state a section settles into for a UNIT input.
            biquad.resetState(1.0);
            failed |= checkClose(biquad.getState1(), golden.initialState[0], 1e-14,
                                 std::string("s1 after resetState(1) is sosfilt_zi for ") + golden.name);
            failed |= checkClose(biquad.getState2(), golden.initialState[1], 1e-14, "and so is s2");

            const double level = 700.0;
            const double dcGain = (section.b0 + section.b1 + section.b2) / (1.0 + section.a1 + section.a2);
            biquad.resetState(level);
            double worst{ 0.0 };
            for (std::size_t i = 0; i < 400; ++i)
                worst = std::max(worst, std::abs(biquad.filter(level) - level * dcGain));
            failed |= checkClose(worst, 0.0, 1e-12,
                                 std::string("a seeded section holds a constant 700 from the first sample for ")
                                     + golden.name + ", worst deviation over 400 samples");

            // From rest the first output is not settled, so the check above is about the seeding.
            biquad.resetState();
            const double firstFromRest = biquad.filter(level);
            failed |= check(std::abs(firstFromRest - level * dcGain) > 1.0,
                            std::string("while from a zero state the first output is far from settled, got ")
                                + atFullPrecision(firstFromRest));
        }
        return failed ? 1 : 0;
    }

    int runProcessMatchesSampleLoop() {
        bool failed{ false };
        const goldens::SosFilterCase& golden = goldens::sosFilterCases[singleSectionFilterCases().front()];
        const BiquadCoefficients<double> section(sectionFromGolden<double>(golden.sections, 0));
        const std::vector<double> input(fromGolden<double>(goldens::noiseInput, goldens::noiseLength));

        Biquad<double> reference(section);
        std::vector<double> oneAtATime(input.size());
        for (std::size_t i = 0; i < input.size(); ++i)
            oneAtATime[i] = reference.filter(input[i]);

        Biquad<double> blockwise(section);
        std::vector<double> intoBuffer(input.size());
        blockwise.process(std::span<const double>(input), std::span<double>(intoBuffer));
        std::size_t differences{ 0 };
        for (std::size_t i = 0; i < input.size(); ++i) {
            if (intoBuffer[i] != oneAtATime[i])
                ++differences;
        }
        failed |= check(differences == 0,
                        "process into a separate buffer is bit-for-bit the sample loop, differing samples "
                            + std::to_string(differences));

        // A read-before-write bug would filter already-filtered samples from the second onwards.
        Biquad<double> inPlaceFilter(section);
        std::vector<double> inPlace(input);
        inPlaceFilter.process(std::span<const double>(inPlace), std::span<double>(inPlace));
        differences = 0;
        for (std::size_t i = 0; i < input.size(); ++i) {
            if (inPlace[i] != oneAtATime[i])
                ++differences;
        }
        failed |= check(differences == 0,
                        "and in place gives the same answer again, differing samples " + std::to_string(differences));

        Biquad<double> halves(section);
        std::vector<double> firstHalf(input.begin(), input.begin() + 100);
        std::vector<double> secondHalf(input.begin() + 100, input.end());
        halves.process(std::span<const double>(firstHalf), std::span<double>(firstHalf));
        halves.process(std::span<const double>(secondHalf), std::span<double>(secondHalf));
        differences = 0;
        for (std::size_t i = 0; i < firstHalf.size(); ++i) {
            if (firstHalf[i] != oneAtATime[i])
                ++differences;
        }
        for (std::size_t i = 0; i < secondHalf.size(); ++i) {
            if (secondHalf[i] != oneAtATime[100 + i])
                ++differences;
        }
        failed |= check(differences == 0,
                        "and two calls over two halves are one call over the whole signal, differing samples "
                            + std::to_string(differences));

        failed |= checkClose(blockwise.getState1(), reference.getState1(), 0.0,
                             "process leaves the same s1 behind as the sample loop");
        failed |= checkClose(blockwise.getState2(), reference.getState2(), 0.0, "and the same s2");
        return failed ? 1 : 0;
    }

    int runResponseMatchesScipyGrid() {
        bool failed{ false };
        const std::vector<std::size_t> indices(singleSectionDesigns());
        double worstMagnitude{ 0.0 };
        double worstPhase{ 0.0 };
        std::string worstMagnitudeName;

        for (std::size_t index : indices) {
            const goldens::SosDesign& design = goldens::sosDesigns[index];
            const Biquad<double> biquad(sectionFromGolden<double>(design.sections, 0));
            for (std::size_t i = 0; i < goldens::responseGridPointCount; ++i) {
                const double radiansPerSample = 2.0 * std::numbers::pi * goldens::responseGridNormalised[i];
                const std::complex<double> got(biquad.getResponseAt(radiansPerSample));
                const double wantMagnitude = design.magnitude[i];
                const double magnitudeError = (wantMagnitude > 0.0)
                                                  ? std::abs(std::abs(got) - wantMagnitude) / wantMagnitude
                                                  : std::abs(std::abs(got) - wantMagnitude);
                if (magnitudeError > worstMagnitude) {
                    worstMagnitude = magnitudeError;
                    worstMagnitudeName = design.name;
                }
                // Below 1e-12 of the pass band the golden magnitude is round-off, its argument too.
                if (wantMagnitude > 1e-12)
                    worstPhase = std::max(worstPhase, std::abs(std::arg(got) - design.phaseRad[i]));
            }
        }

        std::cout << "\t" << indices.size() << " single-section golden designs, worst relative |H| error "
                  << atFullPrecision(worstMagnitude) << " (" << worstMagnitudeName << "), worst phase error "
                  << atFullPrecision(worstPhase) << " rad" << std::endl;
        // Measured worst 3.2e-10 relative on |H| and 5.5e-12 rad on the phase on MSVC 14.44 and
        // GCC 11.4, from the cancellation in a narrow-band direct-form response near DC; 1e-9 is
        // three times the worst measured.
        failed |= checkClose(worstMagnitude, 0.0, 1e-9, "every |H| on the scipy grid, worst relative error");
        failed |= checkClose(worstPhase, 0.0, 1e-9, "and every phase, worst absolute error in radians");

        // The grid never lands on DC or Nyquist, where z^-1 is exactly +1 and exactly -1.
        for (std::size_t index : indices) {
            const goldens::SosDesign& design = goldens::sosDesigns[index];
            const BiquadCoefficients<double> section(sectionFromGolden<double>(design.sections, 0));
            const Biquad<double> biquad(section);
            const double atDc = (section.b0 + section.b1 + section.b2) / (1.0 + section.a1 + section.a2);
            const double atNyquist = (section.b0 - section.b1 + section.b2) / (1.0 - section.a1 + section.a2);
            failed |= checkCloseRel(biquad.getResponseAt(0.0).real(), atDc, 1e-14,
                                    std::string("H(0) is (b0+b1+b2)/(1+a1+a2) for ") + design.name);
            failed |= checkClose(biquad.getResponseAt(0.0).imag(), 0.0, 1e-15, "and is real at DC");
            failed |= checkCloseRel(biquad.getResponseAt(std::numbers::pi).real(), atNyquist, 1e-13,
                                    "H(pi) is (b0-b1+b2)/(1-a1+a2)");
        }

        // A sign error would break these two shapes while every comparison above still passed.
        std::size_t lowPassChecked{ 0 };
        std::size_t highPassChecked{ 0 };
        for (std::size_t index : indices) {
            const goldens::SosDesign& design = goldens::sosDesigns[index];
            const Biquad<double> biquad(sectionFromGolden<double>(design.sections, 0));
            if (std::strcmp(design.response, "lowPass") == 0) {
                ++lowPassChecked;
                // secondHz is 0 for a low-pass, so magnitudeAtSecondHz is scipy's own gain at DC,
                // which is itself 1 only to about 1.6e-12 on the narrowest design.
                failed |= checkClose(std::abs(biquad.getResponseAt(0.0)), design.magnitudeAtSecondHz, 1e-12,
                                     std::string("a low-pass section reproduces scipy's gain at DC: ")
                                         + design.name);
                failed |= checkClose(design.magnitudeAtSecondHz, 1.0, 1e-9, "and that gain is 1");
                failed |= check(std::abs(biquad.getResponseAt(std::numbers::pi)) < 1e-6,
                                "and it stops Nyquist");
            } else if (std::strcmp(design.response, "highPass") == 0) {
                ++highPassChecked;
                failed |= checkClose(std::abs(biquad.getResponseAt(std::numbers::pi)), 1.0, 1e-12,
                                     std::string("a high-pass section passes Nyquist: ") + design.name);
                failed |= check(std::abs(biquad.getResponseAt(0.0)) < 1e-6, "and stops DC");
            }
        }
        failed |= check(lowPassChecked > 0 && highPassChecked > 0,
                        "both shapes were actually covered, low-pass " + std::to_string(lowPassChecked)
                            + " high-pass " + std::to_string(highPassChecked));
        return failed ? 1 : 0;
    }

    int runFloatAgreesWithDouble() {
        bool failed{ false };
        const std::vector<float> floatInput(fromGolden<float>(goldens::noiseInput, goldens::noiseLength));
        double worstRelative{ 0.0 };

        // The double side is scipy's own sosfilt output; a Biquad<double> here would compare two
        // of this library's own paths.
        for (std::size_t index : singleSectionFilterCases()) {
            const goldens::SosFilterCase& golden = goldens::sosFilterCases[index];
            Biquad<float> narrow(sectionFromGolden<float>(golden.sections, 0));

            double worst{ 0.0 };
            double scale{ 0.0 };
            for (std::size_t i = 0; i < floatInput.size(); ++i) {
                const double narrowOutput = static_cast<double>(narrow.filter(floatInput[i]));
                worst = std::max(worst, std::abs(narrowOutput - golden.noiseResponse[i]));
                scale = std::max(scale, std::abs(golden.noiseResponse[i]));
            }
            worstRelative = std::max(worstRelative, worst / scale);
            std::cout << "\t" << golden.name << ": worst |float - scipy| " << atFullPrecision(worst)
                      << " against a peak output of " << atFullPrecision(scale) << std::endl;
            // Measured 1.8e-7 of the peak output on the order-1 section and 1.04e-5 on the
            // order-2 one, whose transposed state runs at about 38 times the output; 1e-4 is ten
            // times the worst measured.
            failed |= checkClose(worst, 0.0, 1e-4 * scale,
                                 std::string("float tracks scipy's double output for ") + golden.name);
        }
        // Measured 1.0e-5 of the peak in float against 4.3e-8 for the same run in Biquad<double>
        // on the float-narrowed samples, so 1e-6 sits between the two.
        failed |= check(worstRelative > 1e-6,
                        "and the run really is in float, worst difference from the golden "
                            + atFullPrecision(worstRelative) + " of the peak output");

        const goldens::SosFilterCase& golden = goldens::sosFilterCases[singleSectionFilterCases().front()];
        Biquad<float> narrow(sectionFromGolden<float>(golden.sections, 0));
        narrow.resetState(700.0f);
        float worstDeviation{ 0.0f };
        for (std::size_t i = 0; i < 400; ++i)
            worstDeviation = std::max(worstDeviation, std::abs(narrow.filter(700.0f) - 700.0f));
        failed |= checkClose(static_cast<double>(worstDeviation), 0.0, 700.0 * 1e-5,
                             "a seeded float section holds a constant 700, worst deviation over 400 samples");
        return failed ? 1 : 0;
    }

    // The oracle is the difference equation at the top of Biquad.h, y = b0*x + s1, with the NEW
    // b0 and the s1 the OLD design left behind.
    int runSetCoefficientsKeepsTheState() {
        bool failed{ false };
        const std::vector<std::size_t> indices(singleSectionFilterCases());
        if (indices.size() < 2)
            return check(false, "there are two single-section goldens to change between") ? 1 : 0;

        // The order-2 design goes FIRST: a first-order section keeps s2 at zero for ever, which
        // would hide a cleared state.
        const goldens::SosFilterCase& first = goldens::sosFilterCases[indices.back()];
        const goldens::SosFilterCase& second = goldens::sosFilterCases[indices.front()];
        const BiquadCoefficients<double> before(sectionFromGolden<double>(first.sections, 0));
        const BiquadCoefficients<double> after(sectionFromGolden<double>(second.sections, 0));

        Biquad<double> biquad(before);
        for (std::size_t i = 0; i < 64; ++i)
            biquad.filter(goldens::noiseInput[i]);
        const double state1 = biquad.getState1();
        const double state2 = biquad.getState2();
        // Without this the case would still pass on a setCoefficients that zeroed the state.
        failed |= check(state1 != 0.0 && state2 != 0.0,
                        "the state is away from rest before the design changes, s1=" + atFullPrecision(state1)
                            + " s2=" + atFullPrecision(state2));

        biquad.setCoefficients(after);
        failed |= check(biquad.getState1() == state1 && biquad.getState2() == state2,
                        "setCoefficients leaves both state words exactly where they were, s1="
                            + atFullPrecision(biquad.getState1()) + " s2="
                            + atFullPrecision(biquad.getState2()));
        failed |= check(biquad.getCoefficients().a1 == after.a1 && after.a1 != before.a1,
                        "and the design really did change, a1 " + atFullPrecision(before.a1) + " -> "
                            + atFullPrecision(biquad.getCoefficients().a1));

        const double x = goldens::noiseInput[64];
        const double expected = after.b0 * x + state1;
        const double got = biquad.filter(x);
        failed |= check(got == expected,
                        "and the first sample after the change is b0*x + s1 with the OLD s1, got "
                            + atFullPrecision(got) + " want " + atFullPrecision(expected));
        // The jump a reset would have caused, so the equality above is known to be worth something.
        Biquad<double> reset(after);
        const double afterReset = reset.filter(x);
        failed |= check(std::abs(got - afterReset) > 1e-3,
                        "and resetting instead would have moved that sample by "
                            + atFullPrecision(std::abs(got - afterReset)));
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "impulseResponseMatchesScipy", &runImpulseResponseMatchesScipy },
        { "stepResponseMatchesScipy", &runStepResponseMatchesScipy },
        { "noiseResponseMatchesScipy", &runNoiseResponseMatchesScipy },
        { "steadyStateInitMatchesScipyZi", &runSteadyStateInitMatchesScipyZi },
        { "processMatchesSampleLoop", &runProcessMatchesSampleLoop },
        { "responseMatchesScipyGrid", &runResponseMatchesScipyGrid },
        { "floatAgreesWithDouble", &runFloatAgreesWithDouble },
        { "setCoefficientsKeepsTheState", &runSetCoefficientsKeepsTheState },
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
