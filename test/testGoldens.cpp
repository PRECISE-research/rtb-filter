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

// The goldens have no other caller until the suites that use them land, and an uncompiled header
// rots invisibly. This suite includes every one of them and asserts the invariants that hold by
// construction, so that a generator change that quietly breaks a table is caught by the commit that
// makes it rather than by whichever suite happens to use that table next.
//
// Nothing here tests the library. Every assertion is about the golden data itself.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstring>
#include <iostream>
#include <iterator>
#include <string>
#include <vector>

#include "support/Check.h"
#include "support/Signals.h"
#include "support/goldens/Adaptive.h"
#include "support/goldens/Designer.h"
#include "support/goldens/Filtering.h"
#include "support/goldens/FrequencyResponse.h"
#include "support/goldens/LegacyCascade.h"
#include "support/goldens/Polynomial.h"
#include "support/goldens/ResponseGrid.h"
#include "support/goldens/StateSpace.h"
#include "support/goldens/ZeroLag.h"

using namespace rtb::test;

namespace {

    // A section is six numbers: b0, b1, b2, a0, a1, a2. Its gain at DC is the ratio of the two sums,
    // which is z = 1 in both polynomials.
    [[nodiscard]] double sectionGainAtDc(const double* section) {
        return (section[0] + section[1] + section[2]) / (section[3] + section[4] + section[5]);
    }

    [[nodiscard]] double cascadeGainAtDc(const goldens::SosDesign& design) {
        double gain = 1.0;
        for (std::size_t s = 0; s < design.sectionCount; ++s)
            gain *= sectionGainAtDc(design.sections + 6 * s);
        return gain;
    }

    [[nodiscard]] bool isSameText(const char* left, const char* right) {
        return std::strcmp(left, right) == 0;
    }

    int runArraySizesAreConsistent() {
        bool failed{ false };
        failed |= check(goldens::responseGridPointCount == std::size(goldens::responseGridNormalised),
                        "the response grid holds as many points as it says it does");
        failed |= check(goldens::sosDesignCount == std::size(goldens::sosDesigns),
                        "the designer table holds as many designs as it says it does");
        failed |= check(goldens::secondOrderDesignCount == std::size(goldens::secondOrderDesigns),
                        "the second-order table holds as many designs as it says it does");
        failed |= check(goldens::legacyCascadeCount == std::size(goldens::legacyCascades),
                        "the legacy cascade table holds as many rows as it says it does");
        failed |= check(goldens::transferFunctionCaseCount == std::size(goldens::transferFunctionCases),
                        "the lfilter table holds as many cases as it says it does");
        failed |= check(goldens::sosFilterCaseCount == std::size(goldens::sosFilterCases),
                        "the sosfilt table holds as many cases as it says it does");
        failed |= check(goldens::filtfiltCaseCount == std::size(goldens::filtfiltCases),
                        "the sosfiltfilt table holds as many cases as it says it does");
        failed |= check(goldens::evaluationCaseCount == std::size(goldens::evaluationCases),
                        "the polyval table holds as many cases as it says it does");
        failed |= check(goldens::productCaseCount == std::size(goldens::productCases),
                        "the convolve table holds as many cases as it says it does");
        failed |= check(goldens::stateSpaceSignalCount == std::size(goldens::stateSpaceSignals),
                        "the state-space signal table holds as many signals as it says it does");
        failed |= check(goldens::stateSpaceSequenceCount == std::size(goldens::stateSpaceSequences),
                        "the state-space sequence table holds as many rows as it says it does");
        failed |= check(goldens::stateSpaceResponseCount == std::size(goldens::stateSpaceResponses),
                        "the state-space response table holds as many rows as it says it does");
        failed |= check(goldens::combCaseCount == std::size(goldens::combCases),
                        "the comb table holds as many cases as it says it does");
        failed |= check(goldens::lineCancellerCaseCount == std::size(goldens::lineCancellerCases),
                        "the line-canceller table holds as many cases as it says it does");
        failed |= check(goldens::combGridPointCount == std::size(goldens::combGridHz),
                        "the comb grid holds as many points as it says it does");
        failed |= check(goldens::impulseLength == std::size(goldens::impulseInput)
                            && goldens::stepLength == std::size(goldens::stepInput)
                            && goldens::noiseLength == std::size(goldens::noiseInput),
                        "the three streaming inputs are as long as the header says");
        failed |= check(goldens::offlineLength == std::size(goldens::constantInput)
                            && goldens::offlineLength == std::size(goldens::rampInput)
                            && goldens::offlineLength == std::size(goldens::sineInput),
                        "the three offline inputs are as long as the header says");
        failed |= check(goldens::longRampLength == std::size(goldens::longRampInput),
                        "the zero-lag ramp is as long as the header says");
        // These four drive loop bounds in testFiltfilt against the arrays they describe, so a count
        // left larger than its array by a generator change reads off the end there rather than
        // failing here. Six doubles per section, as scipy lays a section out.
        failed |= check(6 * goldens::rampTableSectionCount == std::size(goldens::rampTableSections),
                        "the zero-lag ramp design holds as many sections as it says it does");
        failed |= check(goldens::rampPadCaseCount == std::size(goldens::rampPadCases),
                        "the pad-length-against-a-ramp table holds as many cases as it says it does");
        failed |= check(goldens::padLengthCaseCount == std::size(goldens::padLengthCases),
                        "the default-pad-length table holds as many cases as it says it does");
        failed |= check(goldens::padModeCaseCount == std::size(goldens::padModeCases),
                        "the pad-mode table holds as many cases as it says it does");

        // Sizes that follow from the structure rather than from a count written next to them.
        bool cascadeSizesFollow{ true };
        for (const goldens::LegacyCascade& cascade : goldens::legacyCascades)
            cascadeSizesFollow &= (cascade.coefficientCount == 2 * cascade.sectionCount + 1);
        failed |= check(cascadeSizesFollow, "every legacy cascade has 2*sections+1 coefficients");

        bool productSizesFollow{ true };
        for (const goldens::ProductCase& product : goldens::productCases)
            productSizesFollow &= (product.productCount == product.firstCount + product.secondCount - 1);
        failed |= check(productSizesFollow, "every polynomial product is as long as its two factors imply");

        bool sectionCountsFollow{ true };
        for (const goldens::SosDesign& design : goldens::sosDesigns) {
            const bool isBand = isSameText(design.response, "bandPass") || isSameText(design.response, "bandStop");
            const std::size_t expected = isBand ? design.order : (design.order + 1) / 2;
            sectionCountsFollow &= (design.sectionCount == expected);
        }
        failed |= check(sectionCountsFollow,
                        "every design has ceil(order/2) sections, or one per prototype pole pair for a band");
        return failed ? 1 : 0;
    }

    int runResponseGridIsMonotonic() {
        bool failed{ false };
        bool increasing{ true };
        for (std::size_t i = 1; i < std::size(goldens::responseGridNormalised); ++i)
            increasing &= (goldens::responseGridNormalised[i] > goldens::responseGridNormalised[i - 1]);
        failed |= check(increasing, "the normalised response grid is strictly increasing");
        failed |= check(goldens::responseGridNormalised[0] > 0.0, "the grid starts above DC");
        // Strictly below Nyquist, so that a design with a zero at Nyquist never has its phase
        // sampled where the response is exactly zero.
        failed |= check(goldens::responseGridNormalised[std::size(goldens::responseGridNormalised) - 1] < 0.5,
                        "the grid stops below Nyquist");
        failed |= checkClose(goldens::responseGridRadiansPerSample[7],
                             goldens::responseGridNormalised[7] * 2.0 * 3.14159265358979323846, 0.0,
                             "the radians-per-sample grid is the normalised grid times two pi, exactly");
        return failed ? 1 : 0;
    }

    int runLowPassDesignsHaveUnitDcGain() {
        bool failed{ false };
        std::size_t counted{ 0 };
        for (const goldens::SosDesign& design : goldens::sosDesigns) {
            if (!isSameText(design.response, "lowPass"))
                continue;
            ++counted;
            // 5e-11 and not 1e-12 because the tightest design here, 0.5 Hz at 1 kHz, has a1 within
            // 3e-3 of -2, so 1 + a1 + a2 cancels away eleven digits before the division. Measured
            // worst over the eighty designs: 1.74e-11, at order 7 of that same configuration.
            failed |= checkClose(cascadeGainAtDc(design), 1.0, 5e-11, std::string("dc gain of ") + design.name);
        }
        failed |= check(counted == 80, "eighty low-pass designs were checked");
        return failed ? 1 : 0;
    }

    int runHighPassDesignsHaveZeroDcGain() {
        bool failed{ false };
        std::size_t counted{ 0 };
        for (const goldens::SosDesign& design : goldens::sosDesigns) {
            if (!isSameText(design.response, "highPass"))
                continue;
            ++counted;
            failed |= checkClose(cascadeGainAtDc(design), 0.0, 1e-12, std::string("dc gain of ") + design.name);
        }
        failed |= check(counted == 80, "eighty high-pass designs were checked");
        return failed ? 1 : 0;
    }

    int runAllDesignSectionsAreStable() {
        bool failed{ false };
        // Jury for a second-order denominator: |a2| < 1 and |a1| < 1 + a2. Verified against 400000
        // random pairs; it never needs the roots, which at order 8 an expanded polynomial cannot
        // give reliably anyway.
        std::size_t sections{ 0 };
        bool stable{ true };
        for (const goldens::SosDesign& design : goldens::sosDesigns) {
            for (std::size_t s = 0; s < design.sectionCount; ++s) {
                const double* row = design.sections + 6 * s;
                const double a1 = row[4];
                const double a2 = row[5];
                stable &= (std::abs(a2) < 1.0) && (std::abs(a1) < 1.0 + a2);
                ++sections;
            }
        }
        failed |= check(stable, "every section of every design passes the Jury condition");
        failed |= check(sections > 400, "there is more than one section per design to check");

        bool normalised{ true };
        for (const goldens::SosDesign& design : goldens::sosDesigns)
            for (std::size_t s = 0; s < design.sectionCount; ++s)
                normalised &= (design.sections[6 * s + 3] == 1.0);
        failed |= check(normalised, "every section has a0 exactly one, as scipy writes it");
        return failed ? 1 : 0;
    }

    int runDesignEdgeGainsAreMinusThreeDecibels() {
        bool failed{ false };
        // The one exact statement there is about a Butterworth: whatever its order, it is 3.0103 dB
        // down at every band edge it has. The one grid these designs share does not land on any of
        // their edges, so the response AT the edges is committed as scalars beside the arrays,
        // and this case is what says those scalars belong to the design they sit next to. Measured
        // worst over the two hundred designs: 7.0e-12, at high-pass order 10, 0.5 Hz at 1 kHz,
        // where 1 + a1 + a2 cancels eleven digits before the division.
        const double atMinusThreeDecibels = std::pow(10.0, goldens::minusThreeDecibels / 20.0);
        std::size_t bandDesigns{ 0 };
        double worstEdge{ 0.0 };
        double worstDcRoute{ 0.0 };
        for (const goldens::SosDesign& design : goldens::sosDesigns) {
            worstEdge = std::max(worstEdge, std::abs(design.magnitudeAtFirstHz - atMinusThreeDecibels));
            if (isSameText(design.response, "bandPass") || isSameText(design.response, "bandStop")) {
                ++bandDesigns;
                worstEdge = std::max(worstEdge, std::abs(design.magnitudeAtSecondHz - atMinusThreeDecibels));
            } else {
                // secondHz is 0 for a low-pass or a high-pass, so magnitudeAtSecondHz is the gain at
                // DC -- which the sections give independently as the product of their own. Two
                // routes to one number, agreeing to 6.7e-16 across the hundred and sixty designs.
                worstDcRoute = std::max(worstDcRoute,
                                        std::abs(design.magnitudeAtSecondHz - cascadeGainAtDc(design)));
            }
        }
        failed |= checkClose(worstEdge, 0.0, 1e-10, "every design is 3.0103 dB down at every band edge it has");
        failed |= checkClose(worstDcRoute, 0.0, 1e-14,
                             "and the gain committed at DC is the product of the sections' own");
        failed |= check(bandDesigns == 40, "forty of the designs are band designs, with two edges each");
        return failed ? 1 : 0;
    }

    int runLegacyCascadeGainMatchesSectionCount() {
        bool failed{ false };
        for (const goldens::LegacyCascade& cascade : goldens::legacyCascades) {
            const double want = static_cast<double>(cascade.sectionCount) * goldens::minusThreeDecibels;
            failed |= checkClose(cascade.gainAtCutoffDb, want, 1e-6,
                                 "cascade gain at cutoff is the section count times -3.0103 dB, order "
                                     + std::to_string(cascade.order) + " at "
                                     + std::to_string(static_cast<int>(cascade.cutoffHz)) + " Hz");
        }
        // The same design read off the expanded polynomial instead of section by section. The two
        // agree to twelve digits while the polynomial is well conditioned and part company at order
        // 7, which is the defect the characterisation pins and the reason the expanded numbers are
        // recorded as a band.
        std::size_t agreeing{ 0 };
        std::size_t disagreeing{ 0 };
        for (const goldens::LegacyCascade& cascade : goldens::legacyCascades) {
            if (std::abs(cascade.expandedGainAtCutoffDb - cascade.gainAtCutoffDb) < 1e-6)
                ++agreeing;
            else
                ++disagreeing;
        }
        failed |= check(agreeing == 18, "eighteen of the cascades expand without losing the gain");
        failed |= check(disagreeing == 6, "six of them lose it, the order 7 and 8 designs at 6 Hz");
        return failed ? 1 : 0;
    }

    int runStateSpaceResponsesArePlausible() {
        bool failed{ false };
        std::size_t prewarped{ 0 };
        std::size_t legacyBelowCutoff{ 0 };
        std::size_t legacyRows{ 0 };
        bool dcGainIsOne{ true };
        for (const goldens::StateSpaceResponse& row : goldens::stateSpaceResponses) {
            dcGainIsOne &= (std::abs(row.dcGain - 1.0) < 1e-9);
            if (isSameText(row.mode, "correctedPrewarped")) {
                ++prewarped;
                failed |= checkCloseRel(row.minusThreeDbHz, row.cutoffHz, 1e-9,
                                        "pre-warped cutoff lands on the frequency that was asked for");
                failed |= checkClose(row.gainAtCutoffDb, goldens::minusThreeDecibels, 1e-9,
                                     "pre-warped gain at the cutoff is -3.0103 dB");
            }
            if (isSameText(row.mode, "legacy")) {
                ++legacyRows;
                if (row.minusThreeDbHz < row.cutoffHz)
                    ++legacyBelowCutoff;
            }
        }
        failed |= check(dcGainIsOne, "every mode passes DC at unit gain");
        failed |= check(prewarped > 0 && prewarped == legacyRows,
                        "every sample rate and cutoff pair has all three modes");
        failed |= check(legacyBelowCutoff == legacyRows,
                        "the legacy recursion is always down 3 dB below the cutoff it was asked for");
        return failed ? 1 : 0;
    }

    int runCombNullsAreAtTheHarmonics() {
        bool failed{ false };
        // The grid is linear from DC to Nyquist, so a harmonic of the fundamental is every
        // (pointCount - 1) * fundamental / (rate/2) points and the midway point between two
        // harmonics is halfway between those. Both have to be grid points or this case reads the
        // lobes instead of the nulls, so both are checked before they are used rather than counted
        // out in a comment that a change to the grid would quietly falsify.
        const std::size_t perHarmonic = static_cast<std::size_t>(
            goldens::combFundamentalHz * static_cast<double>(goldens::combGridPointCount - 1)
            / (0.5 * goldens::combSampleRateHz));
        failed |= check(perHarmonic >= 2 && perHarmonic % 2 == 0,
                        "the comb grid carries an even number of points per harmonic");
        failed |= checkClose(goldens::combGridHz[perHarmonic], goldens::combFundamentalHz, 0.0,
                             "the fundamental is exactly a grid point");
        failed |= checkClose(goldens::combGridHz[perHarmonic / 2], 0.5 * goldens::combFundamentalHz, 0.0,
                             "and so is the midpoint between two harmonics");
        for (const goldens::CombCase& comb : goldens::combCases) {
            const bool notching = isSameText(comb.response, "notching");
            double worstNull{ 0.0 };
            double worstUnity{ 0.0 };
            for (std::size_t i = 0; i < goldens::combGridPointCount; i += perHarmonic / 2) {
                const bool onHarmonic = (i % perHarmonic) == 0;
                const bool wantsNull = (onHarmonic == notching);
                const double magnitude = comb.magnitude[i];
                if (wantsNull)
                    worstNull = std::max(worstNull, magnitude);
                else
                    worstUnity = std::max(worstUnity, std::abs(magnitude - 1.0));
            }
            const std::string what = std::string(comb.form) + " " + comb.response;
            // 1e-11: the null is exact in exact arithmetic, and what is left is the rounding of
            // exp(-jwD) at D = 40. Measured worst over the ten cases: 1.17e-12.
            failed |= checkClose(worstNull, 0.0, 1e-11, what + ": the nulls are nulls");
            failed |= checkClose(worstUnity, 0.0, 1e-11, what + ": the pass points are at unit gain");
        }
        return failed ? 1 : 0;
    }

    int runPolynomialProductsMatchTheirFactors() {
        bool failed{ false };
        // Convolving the two factors again is an independent route to the product, so this catches a
        // table where the rows have drifted out of step with each other.
        double worst{ 0.0 };
        for (const goldens::ProductCase& product : goldens::productCases) {
            for (std::size_t k = 0; k < product.productCount; ++k) {
                std::complex<double> sum{ 0.0, 0.0 };
                for (std::size_t i = 0; i < product.firstCount; ++i) {
                    if (k < i || k - i >= product.secondCount)
                        continue;
                    const std::complex<double> left(product.first[2 * i], product.first[2 * i + 1]);
                    const std::size_t j = k - i;
                    const std::complex<double> right(product.second[2 * j], product.second[2 * j + 1]);
                    sum += left * right;
                }
                const std::complex<double> stored(product.product[2 * k], product.product[2 * k + 1]);
                worst = std::max(worst, std::abs(sum - stored));
            }
        }
        failed |= checkClose(worst, 0.0, 1e-12, "every stored product is the convolution of its factors");
        return failed ? 1 : 0;
    }

    int runFilteringInputsMatchTheSignalHelpers() {
        bool failed{ false };
        // The committed inputs and test/support/Signals.h have to agree, or a suite that builds its
        // input with the helper is comparing against an output produced from different samples.
        // Every generator in that header is called from here, makeStep included: a template nobody
        // instantiates is never compiled, so an unused one is not type-checked either.
        const std::vector<double> impulse = makeImpulse<double>(goldens::impulseLength, 0, 1.0);
        const std::vector<double> step = makeStep<double>(goldens::stepLength, 0, 1.0);
        const std::vector<double> constant = makeConstant<double>(goldens::offlineLength, 700.0);
        const std::vector<double> ramp = makeRamp<double>(goldens::offlineLength, 0.01, 0.0);
        const std::vector<double> sine = makeSine<double>(goldens::offlineLength, 3.0, 1000.0, 1.0, 0.0);
        double worst{ 0.0 };
        for (std::size_t i = 0; i < goldens::impulseLength; ++i)
            worst = std::max(worst, std::abs(impulse[i] - goldens::impulseInput[i]));
        for (std::size_t i = 0; i < goldens::stepLength; ++i)
            worst = std::max(worst, std::abs(step[i] - goldens::stepInput[i]));
        for (std::size_t i = 0; i < goldens::offlineLength; ++i) {
            worst = std::max(worst, std::abs(constant[i] - goldens::constantInput[i]));
            worst = std::max(worst, std::abs(ramp[i] - goldens::rampInput[i]));
            worst = std::max(worst, std::abs(sine[i] - goldens::sineInput[i]));
        }
        failed |= checkClose(worst, 0.0, 1e-15, "the signal helpers reproduce the committed inputs");
        const std::vector<double> fromGoldenNoise = fromGolden<double>(goldens::noiseInput, goldens::noiseLength);
        failed |= check(fromGoldenNoise.size() == goldens::noiseLength,
                        "fromGolden copies the committed noise at its full length");
        failed |= checkClose(fromGoldenNoise[goldens::noiseLength - 1],
                             goldens::noiseInput[goldens::noiseLength - 1], 0.0,
                             "fromGolden copies the last noise sample exactly");
        return failed ? 1 : 0;
    }

    int runFrequencyResponseCounterExampleIsAsymmetric() {
        bool failed{ false };
        // The complex case only earns its place if the two sign conventions actually disagree on it.
        // Recompute H from the stored coefficients both ways: at exp(-jw), which is what scipy and
        // the z^-1 convention mean, and at exp(+jw), which is what the library evaluates today.
        const std::complex<double> b0(goldens::complexNumerator[0], goldens::complexNumerator[1]);
        const std::complex<double> b1(goldens::complexNumerator[2], goldens::complexNumerator[3]);
        const std::complex<double> a0(goldens::complexDenominator[0], goldens::complexDenominator[1]);
        const std::complex<double> a1(goldens::complexDenominator[2], goldens::complexDenominator[3]);
        const double w = goldens::counterExampleRadiansPerSample;
        const std::complex<double> negative = std::exp(std::complex<double>(0.0, -w));
        const std::complex<double> positive = std::exp(std::complex<double>(0.0, w));
        const std::complex<double> atNegative = (b0 + b1 * negative) / (a0 + a1 * negative);
        const std::complex<double> atPositive = (b0 + b1 * positive) / (a0 + a1 * positive);

        failed |= checkCloseRel(std::abs(atNegative), goldens::complexMagnitudeAtCounterExample, 1e-14,
                                "the stored complex magnitude is H evaluated at exp(-jw)");
        failed |= checkCloseRel(std::arg(atNegative), goldens::complexPhaseRadAtCounterExample, 1e-14,
                                "the stored complex phase is arg H at exp(-jw)");
        failed |= check(std::abs(std::abs(atPositive) - std::abs(atNegative)) > 0.005,
                        "the two conventions give magnitudes that differ by more than 0.005");
        failed |= check(std::arg(atPositive) * std::arg(atNegative) > 0.0
                            || std::abs(std::arg(atPositive) + std::arg(atNegative)) > 0.1,
                        "and phases that are not each other's negation, so a compensating sign cannot hide");

        // The second-order real design at the same point is what testLegacyBehaviour pins. The
        // value recorded for it before this refresh, also from scipy, was -2.705878368795703 rad;
        // this golden is an independent run of scipy and agrees with it to 1e-12.
        failed |= checkClose(goldens::secondOrderPhaseRadAtCounterExample, -2.705878368795703, 1e-12,
                             "the real second-order phase agrees with the published measurement");
        failed |= check(goldens::secondOrderPhaseRadAtCounterExample < 0.0,
                        "the real second-order phase is negative at 20 Hz");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "arraySizesAreConsistent", &runArraySizesAreConsistent },
        { "responseGridIsMonotonic", &runResponseGridIsMonotonic },
        { "lowPassDesignsHaveUnitDcGain", &runLowPassDesignsHaveUnitDcGain },
        { "highPassDesignsHaveZeroDcGain", &runHighPassDesignsHaveZeroDcGain },
        { "allDesignSectionsAreStable", &runAllDesignSectionsAreStable },
        { "designEdgeGainsAreMinusThreeDecibels", &runDesignEdgeGainsAreMinusThreeDecibels },
        { "legacyCascadeGainMatchesSectionCount", &runLegacyCascadeGainMatchesSectionCount },
        { "stateSpaceResponsesArePlausible", &runStateSpaceResponsesArePlausible },
        { "combNullsAreAtTheHarmonics", &runCombNullsAreAtTheHarmonics },
        { "polynomialProductsMatchTheirFactors", &runPolynomialProductsMatchTheirFactors },
        { "filteringInputsMatchTheSignalHelpers", &runFilteringInputsMatchTheSignalHelpers },
        { "frequencyResponseCounterExampleIsAsymmetric", &runFrequencyResponseCounterExampleIsAsymmetric },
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
