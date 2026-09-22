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

// The single second-order section.
//
// Every oracle here is scipy or an identity that holds for any difference equation, never this
// library's own output: the time-domain cases run the golden designs that scipy filtered with
// sosfilt, the steady-state case is compared against scipy.signal.sosfilt_zi, and the response
// cases against sosfreqz. The designs used are the golden cascades that happen to have exactly one
// section, so that "what the cascade did" and "what one biquad does" are the same statement.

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
    // testTypes.cpp and testSosFilter.cpp each have their own reader of the same layout, on
    // purpose: they differ in what they return and in the sample type, and a shared header would be
    // one more file for parallel work to collide on. Change the layout and all three move. The same
    // goes for runTimeDomainCase, which exists here and in testSosFilter.cpp with different
    // signatures -- this one takes its tolerance as an argument, that one reads a file constant.
    template <std::floating_point T>
    [[nodiscard]] BiquadCoefficients<T> sectionFromGolden(const double* sections, std::size_t index) {
        const double* row = sections + 6 * index;
        return BiquadCoefficients<T>{ static_cast<T>(row[0]), static_cast<T>(row[1]), static_cast<T>(row[2]),
                                      static_cast<T>(row[4]), static_cast<T>(row[5]) };
    }

    // scipy's sosfilt output for a one-section cascade IS the output of one biquad, so these are
    // the golden cases this suite can use. Two of the fifteen qualify: the order-1 and the order-2
    // low-pass at 6 Hz and 1000 Hz.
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

    // One time-domain comparison, shared by the impulse, step and noise cases: they differ only in
    // which golden signal goes in and which golden output comes back.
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

    // Measured worst absolute error against scipy.signal.sosfilt over both single-section goldens:
    // exactly 0 for all three signals, on MSVC 14.44 and on GCC 11.4. scipy's sosfilt runs the same
    // direct form II transposed recursion in the same order, so every sample comes out bit for bit
    // identical. The tolerance is not 0 all the same: the first compiler that contracts one of
    // those multiply-adds into a single fused instruction will move the last bit without anything
    // being wrong, and 1e-14 is where that stops being round-off and starts being a defect. The
    // printed worst error is what to read if this ever stops being 0.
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

            // scipy.signal.sosfilt_zi is the state a section settles into for a UNIT input, so
            // seeding with 1 is what has to reproduce it, coefficient for coefficient.
            biquad.resetState(1.0);
            failed |= checkClose(biquad.getState1(), golden.initialState[0], 1e-14,
                                 std::string("s1 after resetState(1) is sosfilt_zi for ") + golden.name);
            failed |= checkClose(biquad.getState2(), golden.initialState[1], 1e-14, "and so is s2");

            // And the point of seeding: no start-up transient at all. The first output is already
            // the settled one, and stays there.
            const double level = 700.0;
            const double dcGain = (section.b0 + section.b1 + section.b2) / (1.0 + section.a1 + section.a2);
            biquad.resetState(level);
            double worst{ 0.0 };
            for (std::size_t i = 0; i < 400; ++i)
                worst = std::max(worst, std::abs(biquad.filter(level) - level * dcGain));
            failed |= checkClose(worst, 0.0, 1e-12,
                                 std::string("a seeded section holds a constant 700 from the first sample for ")
                                     + golden.name + ", worst deviation over 400 samples");

            // The negative half of the same statement: from rest, the first output is NOT the
            // settled value, so the assertion above is about the seeding and not about the input.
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

        // Sample by sample.
        Biquad<double> reference(section);
        std::vector<double> oneAtATime(input.size());
        for (std::size_t i = 0; i < input.size(); ++i)
            oneAtATime[i] = reference.filter(input[i]);

        // Into a separate buffer.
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

        // In place. Reading sample i before writing sample i is what makes this legal, and getting
        // it wrong would filter already-filtered samples from the second sample onwards.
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

        // process does not reset: two halves in two calls are one call over the whole signal. If it
        // reset, the second half would restart the transient and the seam would be visible.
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

        // The state after a block is the state after the same samples one at a time.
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
                // Phase is only meaningful where there is something left to have a phase: below
                // about 1e-12 of the pass band the golden itself is round-off, and comparing its
                // argument would be comparing two different roundings of zero.
                if (wantMagnitude > 1e-12)
                    worstPhase = std::max(worstPhase, std::abs(std::arg(got) - design.phaseRad[i]));
            }
        }

        std::cout << "\t" << indices.size() << " single-section golden designs, worst relative |H| error "
                  << atFullPrecision(worstMagnitude) << " (" << worstMagnitudeName << "), worst phase error "
                  << atFullPrecision(worstPhase) << " rad" << std::endl;
        // Measured worst 3.2e-10 relative on |H| and 5.5e-12 rad on the phase across the 40
        // single-section designs, at the same points on MSVC 14.44 and GCC 11.4. That is much
        // larger than round-off, and it is not a defect on either side: evaluating a narrow-band
        // direct-form response near DC is ill-conditioned. The order-2 low-pass at 0.5 Hz and
        // 1000 Hz has a1 = -1.9956 and a2 = 0.9956, so at z^-1 near 1 the denominator falls from
        // about 2 to about 5e-6 -- five and a half digits cancel -- and the numerator of a
        // high-pass, which is b0*(1 - z^-1)^2, cancels the same way. scipy loses those digits too;
        // the two differ because numpy reaches z^-1 through exp(-i*w) and this library through
        // cos(w) and -sin(w), which disagree in the last bit. 1e-9 is three times the worst
        // measured. The frequencies where the answer is NOT ill-conditioned are asserted far more
        // tightly below, against the same goldens.
        failed |= checkClose(worstMagnitude, 0.0, 1e-9, "every |H| on the scipy grid, worst relative error");
        failed |= checkClose(worstPhase, 0.0, 1e-9, "and every phase, worst absolute error in radians");

        // DC and Nyquist are the two frequencies the grid deliberately never lands on, and they are
        // the two where the answer is a finite expression rather than a transcendental one:
        // z^-1 is exactly +1 and exactly -1.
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

        // And the two shapes those numbers have to take: a low-pass passes DC and stops Nyquist, a
        // high-pass does the opposite. This is what a sign error in the evaluation would break
        // while every relative comparison above still passed.
        std::size_t lowPassChecked{ 0 };
        std::size_t highPassChecked{ 0 };
        for (std::size_t index : indices) {
            const goldens::SosDesign& design = goldens::sosDesigns[index];
            const Biquad<double> biquad(sectionFromGolden<double>(design.sections, 0));
            if (std::strcmp(design.response, "lowPass") == 0) {
                ++lowPassChecked;
                // secondHz is 0 for a low-pass, so magnitudeAtSecondHz is scipy's own gain at DC
                // for this design -- which is 1 only to about 1.6e-12 on the narrowest of them,
                // because the section's coefficients are rounded doubles. Comparing against 1
                // instead would be asserting that scipy's design is exact, which it is not, so the
                // oracle is the golden and the distance from 1 is a separate, looser statement.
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

        // The double side of the comparison is scipy's own sosfilt output, not a Biquad<double> run
        // here: Biquad<double> reproduces that golden bit for bit, so using it as the reference
        // would compare two of this library's own paths and assert nothing about either.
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
            // Measured 1.8e-7 of the peak output on the order-1 section and 1.04e-5 on the order-2
            // one. float carries about 6e-8 of relative resolution, and a 6 Hz design at 1000 Hz
            // has its poles at radius 0.974, so the transposed state runs at roughly 1/(1-0.974)
            // = 38 times the output and carries that much of the rounding with it: a few float
            // epsilons times 38 is the 1e-5 seen. 1e-4 is ten times the worst measured. This is
            // the reason a float filter is worth having as second-order sections and not as one
            // expanded polynomial, where the same amplification applies to the whole order at once.
            failed |= checkClose(worst, 0.0, 1e-4 * scale,
                                 std::string("float tracks scipy's double output for ") + golden.name);
        }
        // And what says the float section was really the thing under test: the worst difference has
        // to be AT LEAST the size float round-off makes it. Measured 1.0e-5 of the peak on the
        // order-2 section; the same case with Biquad<double> in place of Biquad<float>, still fed
        // the float-narrowed samples, gives 4.3e-8, because then the only error left is the input
        // quantisation. 1e-6 sits between the two, and float's mantissa cannot grow.
        failed |= check(worstRelative > 1e-6,
                        "and the run really is in float, worst difference from the golden "
                            + atFullPrecision(worstRelative) + " of the peak output");

        // The steady state is the case where float has to agree to much better than that, because a
        // constant is not accumulating anything: the seeded output is one division.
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

    // setCoefficients exists as something other than "build a new Biquad" only because it leaves
    // the state alone, and the header promises exactly that. Nothing else in the tree exercises the
    // promise: testInstantiation calls it on a default-constructed object whose state is already
    // zero and then resets it anyway, and SosFilter calls it on freshly built sections, so a
    // setCoefficients that zeroed s1_ and s2_ passed the whole suite.
    //
    // The oracle is the difference equation at the top of Biquad.h, written out here against the
    // NEW coefficients and the state the OLD design left behind: y = b0*x + s1. That is what
    // "continuous in the state" means, and it is a statement a reader can check against the header
    // rather than against this library's own output.
    int runSetCoefficientsKeepsTheState() {
        bool failed{ false };
        const std::vector<std::size_t> indices(singleSectionFilterCases());
        if (indices.size() < 2)
            return check(false, "there are two single-section goldens to change between") ? 1 : 0;

        // The order-2 design goes FIRST, because a first-order section has b2 = a2 = 0 and so keeps
        // s2 at zero for ever: starting from that one, half the assertion below would be zero
        // against zero and could not tell a preserved state from a cleared one.
        const goldens::SosFilterCase& first = goldens::sosFilterCases[indices.back()];
        const goldens::SosFilterCase& second = goldens::sosFilterCases[indices.front()];
        const BiquadCoefficients<double> before(sectionFromGolden<double>(first.sections, 0));
        const BiquadCoefficients<double> after(sectionFromGolden<double>(second.sections, 0));

        Biquad<double> biquad(before);
        for (std::size_t i = 0; i < 64; ++i)
            biquad.filter(goldens::noiseInput[i]);
        const double state1 = biquad.getState1();
        const double state2 = biquad.getState2();
        // Without this the case would still pass on a setCoefficients that zeroed the state, because
        // zero equals zero.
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
        // The jump a reset would have caused, so that the equality above is known to be worth
        // something: same sample, same new design, state thrown away.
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
