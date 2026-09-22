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

// COMPILE COVERAGE. A class template only compiles the members somebody calls, so a member nobody
// calls can be wrong -- a misspelled data member, a conversion that does not exist, a body that was
// never valid for one of the two sample types -- and the build stays green for years. The explicit
// instantiations below compile every member of every class template for float and for double, so
// this file failing to build is the point of it as much as the cases are.
//
// This is the ONE file that names everything: every class template, every free design function and
// every streamable type in the library. Several of them have their own suite as well, and that is
// not a duplication -- a suite tests what its subject computes, and nothing in it says that the
// subject exists for both sample types or that its operator<< compiles. When a class is added to
// lib/rtb/Filter it is added here in the same commit, or it has no compile coverage at all.
//
// Two defects were still in the library when it was written, and both are here as measurements
// rather than as claims:
//
//   * StateSpaceFilter's operator<< printed filter.lasValue_, a member that does not exist. It had
//     been there since 2016 because operator<< is a friend, and explicit instantiation of a class
//     does NOT instantiate a friend free function. That is why streamsEveryType exists as a case:
//     the instantiation block alone would not have caught it.
//   * butter2ndOrder put doubles into a braced initialiser list for Polynomial<float>, so the whole
//     float side of the designer was ill-formed and nothing said so.
//
// Every case here also asserts a number, so that "it links" is not the whole of the coverage. The
// numbers are analytic identities a design has to satisfy whatever its coefficients are -- unit
// gain at DC, exactly 20*log10(1/sqrt(2)) at a Butterworth cutoff, a notch and its complementary
// peak summing to one, an adaptive canceller driving its own residual to zero -- and never this
// library's own output. What a designer's coefficients are is testDesigner's subject, against
// scipy; what is needed here is an assertion that cannot pass when the design is wrong.

#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <span>
#include <sstream>
#include <string>
#include <vector>

#include "rtb/Filter/AdaptiveLineCanceller.h"
#include "rtb/Filter/Biquad.h"
#include "rtb/Filter/CombFilter.h"
#include "rtb/Filter/Designer.h"
#include "rtb/Filter/DirectFormFilter.h"
#include "rtb/Filter/FrequencyResponse.h"
#include "rtb/Filter/LmsFilter.h"
#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/SosFilter.h"
#include "rtb/Filter/SosFilterBank.h"
#include "rtb/Filter/StateSpaceFilter.h"
#include "rtb/Filter/TransferFunction.h"
#include "rtb/Filter/Types.h"
#include "support/Check.h"

namespace rtb {
    namespace filter {
        template struct BiquadCoefficients<double>;
        template struct BiquadCoefficients<float>;
        template struct SosParameters<double>;
        template struct SosParameters<float>;
        template class Biquad<double>;
        template class Biquad<float>;
        template class SosFilter<double>;
        template class SosFilter<float>;
        template class SosFilterBank<double>;
        template class SosFilterBank<float>;
        template class Polynomial<double>;
        template class Polynomial<float>;
        template class TransferFunction<double>;
        template class TransferFunction<float>;
        template class DirectFormFilter<double>;
        template class DirectFormFilter<float>;
        template class StateSpaceFilter<double>;
        template class StateSpaceFilter<float>;
        template class CombFilter<double>;
        template class CombFilter<float>;
        template class LmsFilter<double>;
        template class LmsFilter<float>;
        template class AdaptiveLineCanceller<double>;
        template class AdaptiveLineCanceller<float>;
    }// namespace filter
}// namespace rtb

using namespace rtb::filter;
using namespace rtb::test;

// butter2ndOrder and the pre-1.0 butter live only in the deprecated namespace now, and compile
// coverage for them -- butter<float> not compiling at all was one of the defects this refresh
// started from -- means calling them, so the diagnostic is off for the rest of this file and back
// on at its foot. The warnings themselves are asserted by compatibilityShim.oldSpellingWarns.
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4996)
#elif defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif

namespace {

    [[nodiscard]] bool contains(const std::string& text, const std::string& phrase) {
        return text.find(phrase) != std::string::npos;
    }

    constexpr double pi = 3.14159265358979323846;

    // 20*log10(1/sqrt(2)), the gain a Butterworth has at its own cutoff, as the closest double to
    // it: the correctly rounded value ends 125 and not 120.
    constexpr double minusThreeDecibels = -3.0102999566398125;

    // The tolerances one sample type needs, gathered so that the same body runs for both. float
    // carries about seven significant digits, so the same assertions hold to about six. Each number
    // is a round one above the worst error measured across every case in this file, and the
    // headroom that leaves is not uniform: of the six that have a worst error at all, the tightest
    // is 13x on the float response and the loosest 257x on the double settled output. It is
    // headroom rather than a shrug because the errors an assertion here is meant to catch are whole
    // decibels and whole per cent -- what even the tightest of them rules out is a compiler change
    // rather than a wrong design. Every figure below is identical on MSVC 14.44 Release, MSVC 14.44
    // Debug, clang-cl 19.1.5 and GCC 11.4, which is what makes it a recorded measurement rather
    // than one build's luck.
    struct Tolerances {
        // Arithmetic that is exact in both types, so this is round-off on the sample type alone.
        // Measured worst 0 in both: every assertion that uses this one is on a value that comes
        // back bit for bit, and the tolerance is there for the day one of them does not.
        double coefficient;
        // RELATIVE error on a settled output that has to equal the constant that produced it.
        // Measured worst 3.9e-15 for double, at the fixed-step block form of StateSpaceFilter, and
        // 2.6e-7 for float, which the several assertions on a settled 700 share.
        double settled;
        // ABSOLUTE error on a gain a correct design makes exactly 1, exactly 0, or exactly
        // -3.0103 dB. Measured worst 3.6e-14 for double, at the null of the notch, and 7.8e-6 for
        // float, at the DC gain of the deprecated order-4 expanded cascade -- which is the second
        // widest for double, at 2.7e-14.
        double response;
        // Residual of an adaptive filter that has converged on a signal it can cancel exactly.
        // Measured worst 9.2e-14 for double and 3.6e-7 for float, both the line canceller on a
        // tone at its own fundamental.
        double adaptive;
    };

    // StateSpaceFilter::pass is deprecated and is still a member template that only compiles when
    // somebody calls it, which is what this file is for. The diagnostic is off around the call and
    // nowhere else.
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4996)
#elif defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif
    template <typename T>
    [[nodiscard]] std::vector<T> callDeprecatedPass(StateSpaceFilter<T>& filter, const std::vector<T>& values,
                                                    double cutoffHz) {
        return filter.pass(values, cutoffHz);
    }
#if defined(_MSC_VER)
#pragma warning(pop)
#elif defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif

    // |H| in decibels at a frequency, evaluated through the class that will run the design rather
    // than from the coefficients directly, so that a design and the filter built from it have to
    // agree for the assertion to pass.
    template <typename T>
    [[nodiscard]] double gainDbAt(const BiquadCoefficients<T>& section, double frequencyHz,
                                  double sampleRateHz) {
        const Biquad<T> biquad(section);
        return 20.0 * std::log10(std::abs(biquad.getResponseAt(2.0 * pi * frequencyHz / sampleRateHz)));
    }

    template <typename T>
    [[nodiscard]] double gainDbAt(const SosParameters<T>& design, double frequencyHz) {
        const SosFilter<T> filter(design);
        return 20.0 * std::log10(std::abs(filter.getResponseAt(2.0 * pi * frequencyHz / design.sampleRateHz)));
    }

    // |H| in decibels of an order-N Butterworth low-pass produced by the bilinear transform: the
    // analog magnitude 1/sqrt(1 + (w/wc)^(2N)) read at the pre-warped frequency, which is exactly
    // what the transform makes of it -- the shape stays the analog one and the frequency axis
    // becomes its tangent. It is an identity of that design rather than anything measured here, it
    // is -3.0103 dB at the cutoff for the same reason, and it is wrong for a design of the wrong
    // order or the wrong cutoff, which a DC gain of 1 is not.
    [[nodiscard]] double butterworthGainDb(std::size_t order, double frequencyHz, double cutoffHz,
                                           double sampleRateHz) {
        const double ratio =
            std::tan(pi * frequencyHz / sampleRateHz) / std::tan(pi * cutoffHz / sampleRateHz);
        return -10.0 * std::log10(1.0 + std::pow(ratio, 2.0 * static_cast<double>(order)));
    }

    // One period of a sine, sampled, for the cases that need a bounded non-constant input.
    template <typename T>
    [[nodiscard]] T sineAt(std::size_t index, double frequencyHz, double sampleRateHz, double amplitude) {
        return static_cast<T>(amplitude
                              * std::sin(2.0 * pi * frequencyHz * static_cast<double>(index) / sampleRateHz));
    }

    // ---------------------------------------------------------------------------------------------
    // Polynomial and TransferFunction: the analysis pair, which stay complex inside.
    // ---------------------------------------------------------------------------------------------
    template <typename T>
    bool instantiateAnalysisTypes(const std::string& suffix, const Tolerances& tolerance) {
        bool failed{ false };

        // Polynomial: both scalar constructors, both complex ones, the accessors, the scalar
        // division, and evaluation. 1 + 2z + 3z^2 at z = 2 is 1 + 4 + 12 = 17.
        Polynomial<T> polynomial({ static_cast<T>(1), static_cast<T>(2), static_cast<T>(3) });
        failed |= check(polynomial.getSize() == 3, "a three-coefficient polynomial has size 3" + suffix);
        failed |= check(polynomial.getOrder() == 2, "and order 2" + suffix);
        failed |= checkCloseRel(static_cast<double>(polynomial.getCoefficient(2).real()), 3.0,
                                tolerance.coefficient, "and keeps its leading coefficient" + suffix);
        failed |= checkCloseRel(static_cast<double>(polynomial.evaluateAt(std::complex<T>(2, 0)).real()), 17.0,
                                tolerance.coefficient, "1 + 2z + 3z^2 is 17 at z = 2" + suffix);

        const std::vector<T> asVector{ static_cast<T>(1), static_cast<T>(1) };
        Polynomial<T> fromVector(asVector);
        const std::vector<std::complex<T>> asComplexVector{ std::complex<T>(1, 0), std::complex<T>(1, 0) };
        Polynomial<T> fromComplexVector(asComplexVector);
        Polynomial<T> fromComplexList({ std::complex<T>(1, 0), std::complex<T>(1, 0) });
        failed |= check(fromVector.getSize() == 2 && fromComplexVector.getSize() == 2
                            && fromComplexList.getSize() == 2,
                        "the four constructors agree on the same polynomial" + suffix);

        // The two free function templates on Polynomial. (1 + z)*(1 + z) is 1 + 2z + z^2, and
        // (1 + z) + (1 + z) is 2 + 2z.
        Polynomial<T> product(multiply(fromVector, fromVector));
        failed |= check(product.getSize() == 3, "multiply gives the convolution length" + suffix);
        failed |= checkCloseRel(static_cast<double>(product.getCoefficient(1).real()), 2.0,
                                tolerance.coefficient, "and the middle coefficient is 2" + suffix);
        Polynomial<T> viaOperator(fromVector * fromVector);
        failed |= check(viaOperator.getSize() == product.getSize(),
                        "operator* is the same thing as multiply" + suffix);
        Polynomial<T> sum(add(fromVector, fromVector));
        failed |= checkCloseRel(static_cast<double>(sum.getCoefficient(0).real()), 2.0,
                                tolerance.coefficient, "add doubles every coefficient" + suffix);
        Polynomial<T> halved(sum);
        halved.divideByScalar(std::complex<T>(2, 0));
        failed |= checkCloseRel(static_cast<double>(halved.getCoefficient(0).real()), 1.0,
                                tolerance.coefficient, "and divideByScalar puts it back" + suffix);

        const double sampleRateHz = 1000.0;
        TransferFunction<T> design(rtb::Filter::butter2ndOrder<T>(100.0, sampleRateHz));
        TransferFunction<T> multiplied(design * design);
        failed |= check(multiplied.getDenominatorSize() == 5, "operator* multiplies the polynomials" + suffix);
        TransferFunction<T> defaultConstructed;
        failed |= checkClose(defaultConstructed.getGainAt(1.0), 0.0, 0.0,
                             "a default transfer function is the identity" + suffix);
        TransferFunction<T> withRate(polynomial, polynomial, sampleRateHz);
        failed |= checkClose(withRate.getSamplingFrequency(), sampleRateHz, 0.0,
                             "the three-argument constructor takes the rate" + suffix);

        std::vector<double> bodeX, bodeGain, bodePhase;
        design.getBode(bodeX, bodeGain, bodePhase);
        failed |= check(bodeX.size() == 499 && bodeGain.size() == 499 && bodePhase.size() == 499,
                        "getBode fills one point per hertz up to Nyquist" + suffix);
        return failed;
    }

    // ---------------------------------------------------------------------------------------------
    // Designer.h: every free design function, plus the deprecated spellings that forward into it.
    // ---------------------------------------------------------------------------------------------
    template <typename T>
    bool instantiateDesigners(const std::string& suffix, const Tolerances& tolerance) {
        bool failed{ false };
        const double sampleRateHz = 1000.0;
        const double cutoffHz = 100.0;
        const double lowHz = 40.0;
        const double highHz = 200.0;
        const double centreHz = 50.0;
        const double qualityFactor = 1.0 / std::sqrt(2.0);

        // The prototype tables the cascades are built from. These two are not templates -- the
        // prototype is the same table whatever the sample type -- so they are called once per
        // sample type and asserted on the identity that links them.
        const std::vector<double> dampingRatios(butterworthDampingRatios(4));
        const std::vector<double> qualityFactors(butterworthQualityFactors(4));
        failed |= check(dampingRatios.size() == 2 && qualityFactors.size() == 2,
                        "an order-4 prototype has two damping ratios and two quality factors" + suffix);
        failed |= checkCloseRel(qualityFactors.front(), 1.0 / (2.0 * dampingRatios.front()), 1e-15,
                                "and Q is 1/(2 zeta) for the first of them" + suffix);

        // The six single sections. Every one of them is 3.0103 dB down at the frequency it was
        // asked for, which is the definition of the cutoff and not a measurement of ours.
        const BiquadCoefficients<T> lowPass(lowPassBiquad<T>(cutoffHz, sampleRateHz, qualityFactor));
        const BiquadCoefficients<T> highPass(highPassBiquad<T>(cutoffHz, sampleRateHz, qualityFactor));
        const BiquadCoefficients<T> firstOrderLow(firstOrderLowPassBiquad<T>(cutoffHz, sampleRateHz));
        const BiquadCoefficients<T> firstOrderHigh(firstOrderHighPassBiquad<T>(cutoffHz, sampleRateHz));
        const BiquadCoefficients<T> notch(notchBiquad<T>(centreHz, 30.0, sampleRateHz));
        const BiquadCoefficients<T> peak(peakBiquad<T>(centreHz, 30.0, sampleRateHz));
        failed |= check(isStable(lowPass) && isStable(highPass) && isStable(firstOrderLow)
                            && isStable(firstOrderHigh) && isStable(notch) && isStable(peak),
                        "all six single-section designs are stable" + suffix);
        failed |= checkClose(gainDbAt(lowPass, cutoffHz, sampleRateHz), minusThreeDecibels,
                             tolerance.response, "the second-order low-pass turns over at its cutoff" + suffix);
        failed |= checkClose(gainDbAt(highPass, cutoffHz, sampleRateHz), minusThreeDecibels,
                             tolerance.response, "and so does the second-order high-pass" + suffix);
        failed |= checkClose(gainDbAt(firstOrderLow, cutoffHz, sampleRateHz), minusThreeDecibels,
                             tolerance.response, "and the first-order low-pass" + suffix);
        failed |= checkClose(gainDbAt(firstOrderHigh, cutoffHz, sampleRateHz), minusThreeDecibels,
                             tolerance.response, "and the first-order high-pass" + suffix);

        // The notch and the peak share a denominator and their numerators sum to it, so the two
        // responses add to exactly 1 at every frequency. That identity is what makes them a pair,
        // and it fails for any other numerator -- including one that is merely close.
        const Biquad<T> notchFilter(notch);
        const Biquad<T> peakFilter(peak);
        const double radiansAtCentre = 2.0 * pi * centreHz / sampleRateHz;
        failed |= checkClose(std::abs(notchFilter.getResponseAt(radiansAtCentre)), 0.0, tolerance.response,
                             "the notch has a null at its centre" + suffix);
        failed |= checkClose(std::abs(notchFilter.getResponseAt(0.0)), 1.0, tolerance.response,
                             "and passes DC untouched" + suffix);
        failed |= checkClose(std::abs(peakFilter.getResponseAt(radiansAtCentre)), 1.0, tolerance.response,
                             "the peak passes its own centre" + suffix);
        failed |= checkClose(std::abs(notchFilter.getResponseAt(0.6 * radiansAtCentre)
                                      + peakFilter.getResponseAt(0.6 * radiansAtCentre)),
                             1.0, tolerance.response, "and the two sum to one between them" + suffix);

        // The cascades. Section counts are asserted because a design that silently rounds an odd
        // order up to the next even one is the pre-1.0 defect this refresh started from.
        const SosParameters<T> lowPassCascade(butterworthLowPass<T>(4, cutoffHz, sampleRateHz));
        const SosParameters<T> highPassCascade(butterworthHighPass<T>(3, cutoffHz, sampleRateHz));
        const SosParameters<T> bandPass(butterworthBandPass<T>(2, lowHz, highHz, sampleRateHz));
        const SosParameters<T> bandStop(butterworthBandStop<T>(2, lowHz, highHz, sampleRateHz));
        const SosParameters<T> viaResponse(
            butterworth<T>(Response::LowPass, 4, cutoffHz, highHz, sampleRateHz));
        // The zero-lag correction is an ANALOG identity that the bilinear transform warps, so it is
        // asserted where a zero-lag design is actually used. At 100 Hz on a 1 kHz rate the warping
        // is worth 0.17 dB; at 6 Hz it is 0.0006 dB, and 6 Hz on a 1 kHz rate is the marker filter
        // the library exists for.
        const double zeroLagCutoffHz = 6.0;
        const SosParameters<T> zeroLag(butterworthZeroLagLowPass<T>(4, zeroLagCutoffHz, sampleRateHz));
        const SosParameters<T> notchBank(harmonicNotchBank<T>(centreHz, 30.0, sampleRateHz, 4));
        const SosParameters<T> sections(butter<T>(5, cutoffHz, sampleRateHz));
        const SosParameters<T> identicalSections(cascadedButterworthLowPass<T>(2, cutoffHz, sampleRateHz));
        failed |= check(isStable(lowPassCascade) && isStable(highPassCascade) && isStable(bandPass)
                            && isStable(bandStop) && isStable(viaResponse) && isStable(zeroLag)
                            && isStable(notchBank) && isStable(sections) && isStable(identicalSections),
                        "every cascade design is stable" + suffix);
        failed |= check(lowPassCascade.sections.size() == 2 && highPassCascade.sections.size() == 2,
                        "order 4 and order 3 both take two sections" + suffix);
        failed |= check(bandPass.sections.size() == 2 && bandStop.sections.size() == 2,
                        "a prototype order of 2 gives a band design two sections" + suffix);
        failed |= check(notchBank.sections.size() == 4,
                        "and four harmonics below Nyquist give four notches" + suffix);
        failed |= check(sections.sections.size() == 3, "butter designs an odd order as three sections" + suffix);
        failed |= check(identicalSections.sections.size() == 2,
                        "and cascadedButterworthLowPass designs the two identical ones" + suffix);

        failed |= checkClose(gainDbAt(lowPassCascade, cutoffHz), minusThreeDecibels, tolerance.response,
                             "the order-4 low-pass turns over at its cutoff" + suffix);
        failed |= checkClose(gainDbAt(highPassCascade, cutoffHz), minusThreeDecibels, tolerance.response,
                             "and so does the order-3 high-pass" + suffix);
        failed |= checkClose(gainDbAt(bandPass, lowHz), minusThreeDecibels, tolerance.response,
                             "the band-pass turns over at its lower edge" + suffix);
        failed |= checkClose(gainDbAt(bandPass, highHz), minusThreeDecibels, tolerance.response,
                             "and at its upper edge" + suffix);
        failed |= checkClose(gainDbAt(bandStop, lowHz), minusThreeDecibels, tolerance.response,
                             "the band-stop turns over at its lower edge" + suffix);
        failed |= checkClose(gainDbAt(bandStop, highHz), minusThreeDecibels, tolerance.response,
                             "and at its upper edge" + suffix);
        failed |= checkClose(gainDbAt(sections, cutoffHz), minusThreeDecibels, tolerance.response,
                             "and so does the odd-order butter" + suffix);
        // The honest-name cascade is the one design that is NOT 3.0103 dB down at its cutoff: two
        // identical Q = 1/sqrt(2) sections are 3.0103 dB down each. Asserting the old number is
        // what keeps the old behaviour available rather than quietly repaired.
        failed |= checkClose(gainDbAt(identicalSections, cutoffHz), 2.0 * minusThreeDecibels,
                             tolerance.response,
                             "while two identical sections are twice that far down" + suffix);

        // butterworth(Response::LowPass, ...) is butterworthLowPass with the response chosen at run
        // time, so the two have to be the same filter and not merely similar ones.
        bool sameDesign = (viaResponse.sections.size() == lowPassCascade.sections.size());
        for (std::size_t k = 0; sameDesign && k < viaResponse.sections.size(); ++k)
            sameDesign = (viaResponse.sections[k].b0 == lowPassCascade.sections[k].b0)
                         && (viaResponse.sections[k].a1 == lowPassCascade.sections[k].a1)
                         && (viaResponse.sections[k].a2 == lowPassCascade.sections[k].a2);
        failed |= check(sameDesign,
                        "the run-time response selector gives the same low-pass, coefficient for "
                        "coefficient" + suffix);

        // The bank of notches keeps DC, which is the whole reason to prefer it to a comb on a
        // signal with an offset, and nulls every harmonic it was asked for.
        const SosFilter<T> notchBankFilter(notchBank);
        failed |= checkClose(std::abs(notchBankFilter.getResponseAt(0.0)), 1.0, tolerance.response,
                             "the harmonic notch bank passes DC" + suffix);
        for (std::size_t harmonic = 1; harmonic <= 4; ++harmonic) {
            const double harmonicHz = static_cast<double>(harmonic) * centreHz;
            failed |= checkClose(std::abs(notchBankFilter.getResponseAt(2.0 * pi * harmonicHz / sampleRateHz)),
                                 0.0, tolerance.response,
                                 "and nulls harmonic " + std::to_string(harmonic) + suffix);
        }

        // The zero-lag design is deliberately WIDER than the cutoff it was asked for, because it is
        // going to be applied twice: it is the SQUARE of its magnitude that is 3.0103 dB down.
        const double zeroLagGainDb = gainDbAt(zeroLag, zeroLagCutoffHz);
        failed |= check(zeroLagGainDb > minusThreeDecibels,
                        "a single pass of the zero-lag design is wider than its cutoff" + suffix);
        // 0.01 dB and not tolerance.response, for the warping reason above. Measured residual is
        // 0.00059 dB for double and 0.00047 dB for float.
        failed |= checkClose(2.0 * zeroLagGainDb, minusThreeDecibels, 0.01,
                             "and two passes of it land on the cutoff that was asked for" + suffix);

        // multiPassCutoffCorrection and butterworthDcGroupDelay are not templates either, and both
        // have a closed form that does not need a golden.
        failed |= checkClose(multiPassCutoffCorrection(4, 1), 1.0, 0.0,
                             "one pass needs no cutoff correction at all" + suffix);
        failed |= check(multiPassCutoffCorrection(4, 2) < 1.0,
                        "and two passes need the design made wider" + suffix);
        // tau = [(N mod 2) + 2*sum(zeta_k)] / (2 pi fc), which at order 2 is sqrt(2)/(2 pi fc) --
        // the 0.2251/f0 of van den Bogert et al. 2013 to nine parts in 100000.
        failed |= checkCloseRel(butterworthDcGroupDelay(2, cutoffHz), 0.2251 / cutoffHz, 1e-3,
                                "the order-2 DC group delay is the published 0.2251/f0" + suffix);

        // The deprecated spellings, which are function templates of their own and so are compiled
        // only where somebody calls them. butter<float> not compiling at all was one of the defects
        // this refresh started from.
        TransferFunction<T> fromAngle(rtb::Filter::butter2ndOrder<T>(std::tan(pi * cutoffHz / sampleRateHz)));
        TransferFunction<T> design(rtb::Filter::butter2ndOrder<T>(cutoffHz, sampleRateHz));
        TransferFunction<T> cascade(rtb::Filter::butter<T>(4, cutoffHz, sampleRateHz));
        failed |= checkClose(fromAngle.getGainAt(0.0), 0.0, tolerance.response,
                             "butter2ndOrder from a pre-warped angle passes DC" + suffix);
        failed |= checkClose(design.getGainAt(0.0), 0.0, tolerance.response,
                             "butter2ndOrder from a cutoff and a rate passes DC" + suffix);
        failed |= checkClose(cascade.getGainAt(0.0), 0.0, tolerance.response, "and so does butter(4)" + suffix);
        failed |= checkClose(design.getSamplingFrequency(), sampleRateHz, 0.0,
                             "the design carries its sampling frequency" + suffix);
        failed |= check(design.getNumeratorSize() == 3 && design.getDenominatorSize() == 3,
                        "a second-order design has three coefficients each side" + suffix);
        failed |= check(cascade.getDenominatorSize() == 5,
                        "and the two-section cascade has five" + suffix);
        failed |= check(std::abs(design.getPhaseAt(0.0)) < 1e-6, "the phase at DC is zero" + suffix);
        // The DC assertions above cannot catch a wrong design: this transfer function is built so
        // that 1 + a1 + a2 equals b0 + b1 + b2 identically, which makes its DC gain exactly 1 for
        // ANY value of b0. Measured by putting a factor of 1 + 1e-9 on b0 and watching every DC
        // assertion in this case still pass. What pins the shape is the gain at the cutoff, so
        // that is asserted too, and it is the assertion a perturbed coefficient trips.
        failed |= checkClose(design.getGainAt(2.0 * pi * cutoffHz / sampleRateHz), minusThreeDecibels,
                             tolerance.response, "and it is 3.0103 dB down at its own cutoff" + suffix);
        failed |= checkClose(static_cast<double>(design.getDenominatorCoefficient(0).real()), 1.0,
                             tolerance.coefficient, "the denominator is normalised to a0 = 1" + suffix);
        failed |= checkCloseRel(static_cast<double>(design.getNumeratorCoefficient(2).real()),
                                static_cast<double>(design.getNumeratorCoefficient(0).real()),
                                tolerance.coefficient, "and the numerator is symmetric, b2 = b0" + suffix);
        return failed;
    }

    // ---------------------------------------------------------------------------------------------
    // FrequencyResponse.h: both responseAtHz overloads, both freqz overloads and the group delay.
    // Everything here takes hertz and answers in decibels and radians, and everything here answers
    // in double whatever the design was stored as -- so the sample type under test is the design's,
    // and what the float half of this case says is that a float design still has a response and
    // that the same assertions hold of it.
    // ---------------------------------------------------------------------------------------------
    template <typename T>
    bool instantiateFrequencyResponse(const std::string& suffix, const Tolerances& tolerance) {
        bool failed{ false };
        const double sampleRateHz = 1000.0;
        const double cutoffHz = 100.0;
        constexpr std::size_t order = 4;
        const SosParameters<T> design(butterworthLowPass<T>(order, cutoffHz, sampleRateHz));

        // responseAtHz on a cascade, at four frequencies rather than at DC alone, against the
        // closed form of the filter that was asked for.
        for (const int frequencyHz : { 0, 50, 100, 200 }) {
            const double magnitude = std::abs(responseAtHz(design, static_cast<double>(frequencyHz)));
            failed |= checkClose(20.0 * std::log10(magnitude),
                                 butterworthGainDb(order, static_cast<double>(frequencyHz), cutoffHz,
                                                   sampleRateHz),
                                 tolerance.response,
                                 "the cascade response at " + std::to_string(frequencyHz)
                                     + " Hz is the analytic one" + suffix);
        }

        // The transfer-function overload, which reads the rate off the design it is handed. The
        // deprecated second-order designer is what still returns a TransferFunction carrying one.
        const TransferFunction<T> secondOrder(rtb::Filter::butter2ndOrder<T>(cutoffHz, sampleRateHz));
        for (const int frequencyHz : { 50, 100, 200 }) {
            const double magnitude =
                std::abs(responseAtHz(secondOrder, static_cast<double>(frequencyHz)));
            failed |= checkClose(20.0 * std::log10(magnitude),
                                 butterworthGainDb(2, static_cast<double>(frequencyHz), cutoffHz,
                                                   sampleRateHz),
                                 tolerance.response,
                                 "the transfer-function response at " + std::to_string(frequencyHz)
                                     + " Hz is the analytic one" + suffix);
        }

        // The default grid: 512 logarithmically spaced points over [sampleRateHz/1e4, Nyquist].
        const FrequencyResponse defaultBand(freqz(design));
        const std::size_t points = defaultBand.frequencyHz.size();
        failed |= check(points == 512 && defaultBand.gainDb.size() == 512
                            && defaultBand.phaseRad.size() == 512,
                        "freqz fills three columns of 512 points by default" + suffix);
        failed |= checkClose(defaultBand.frequencyHz.front(), sampleRateHz / 1e4, 0.0,
                             "the default band starts four decades below Nyquist" + suffix);
        failed |= checkClose(defaultBand.frequencyHz.back(), 0.5 * sampleRateHz, 0.0,
                             "and ends exactly on Nyquist" + suffix);

        // A low-pass has a transmission zero at Nyquist, so the far end of the default band is
        // where the gain floor and the missing phase both show: |H| there is measured EXACTLY zero
        // in both sample types, because b0 + b1 z^-1 + b2 z^-2 with (1, 2, 1) at z^-1 = -1 cancels
        // to the last bit whatever the coefficients are stored as.
        failed |= checkClose(defaultBand.gainDb.back(), gainDbFloor, 1e-9,
                             "the gain at Nyquist is the floor and not minus infinity" + suffix);
        failed |= check(std::isnan(defaultBand.phaseRad.back()),
                        "and a point with no magnitude has no phase" + suffix);
        failed |= check(std::isnan(groupDelaySeconds(defaultBand, points - 1)),
                        "so there is no group delay to report there either" + suffix);

        // |H| of a Butterworth falls with frequency, so the grid has to fall too. The sweep starts
        // at the cutoff because that is where the fall is worth asserting: from there up to the
        // floor, the smallest step between consecutive log-grid points is a measured 0.334 dB and
        // no round-off can reorder those. Below the cutoff the design is flat -- the double one to
        // 1e-14 dB -- and there the round-off of evaluating it does reorder neighbours: measured,
        // 69 inversions of up to 1.4e-14 dB on the double grid, against none at all on the float
        // one, whose stored coefficients are perturbed far enough to droop monotonically instead.
        bool fallsFromTheCutoff{ true };
        for (std::size_t i = 1; i < points; ++i) {
            if (defaultBand.frequencyHz[i - 1] >= cutoffHz
                && defaultBand.gainDb[i] > defaultBand.gainDb[i - 1]) {
                fallsFromTheCutoff = false;
            }
        }
        failed |= check(fallsFromTheCutoff,
                        "and the gain falls from the cutoff upward, point by point" + suffix);

        // The cutoff gain read back off that grid, which lands no point on 100 Hz: interpolated
        // between the two that bracket it, in the logarithm of the frequency, because that is how
        // the grid was laid out. What the interpolation costs is the curvature of the response over
        // one grid step, a measured 0.0028 dB in both sample types; a design turning over at the
        // wrong frequency misses the assertion by decibels.
        std::size_t above = 0;
        while (above < points && defaultBand.frequencyHz[above] < cutoffHz)
            ++above;
        failed |= check(above > 0 && above < points,
                        "the default band has the cutoff strictly inside it" + suffix);
        if (above > 0 && above < points) {
            const double lowHz = defaultBand.frequencyHz[above - 1];
            const double highHz = defaultBand.frequencyHz[above];
            const double weight =
                (std::log(cutoffHz) - std::log(lowHz)) / (std::log(highHz) - std::log(lowHz));
            const double interpolatedGainDb =
                defaultBand.gainDb[above - 1]
                + weight * (defaultBand.gainDb[above] - defaultBand.gainDb[above - 1]);
            failed |= checkClose(interpolatedGainDb, minusThreeDecibels, 0.01,
                                 "and the grid interpolates to 3.0103 dB down at the cutoff" + suffix);
        }

        // The transfer-function grid, with its band given rather than defaulted. The two ends are
        // PLACED on minHz and maxHz rather than computed from a logarithm, so a grid asked to stop
        // at the cutoff has a point exactly on it, and the gain there is what a cutoff means.
        const FrequencyResponse band(freqz(secondOrder, 65, Spacing::Logarithmic, 10.0, cutoffHz));
        failed |= check(band.frequencyHz.size() == 65 && band.gainDb.size() == 65,
                        "a 65-point grid has 65 points" + suffix);
        failed |= checkClose(band.frequencyHz.back(), cutoffHz, 0.0,
                             "whose last one is placed exactly on the edge that was asked for"
                                 + suffix);
        failed |= checkClose(band.gainDb.back(), minusThreeDecibels, tolerance.response,
                             "where the second-order design is 3.0103 dB down" + suffix);

        // The group delay at DC against Designer.h's closed form, on a linear grid: a delay is a
        // derivative with respect to frequency, and a central difference of one wants an even
        // spacing. The band stops a sixtieth of the way to the cutoff because the closed form is a
        // statement about DC and a real design's delay has begun to droop above that.
        const double markerCutoffHz = 6.0;
        const SosParameters<T> marker(butterworthLowPass<T>(2, markerCutoffHz, sampleRateHz));
        const FrequencyResponse nearDc(freqz(marker, 201, Spacing::Linear, 0.001, 0.101));
        const double delaySeconds = groupDelaySeconds(nearDc, 1);
        // 1e-3 and not tolerance.response: what is left is the bilinear transform's warping, which
        // the closed form of the analog prototype does not carry. Measured 1.18e-4 relative for
        // double and 9.99e-5 for float, and the gap between the order-1 and the order-2 delay at
        // this cutoff is 0.011 s, three hundred times the tolerance, so a delay belonging to the
        // wrong order could not pass.
        failed |= checkCloseRel(delaySeconds, butterworthDcGroupDelay(2, markerCutoffHz), 1e-3,
                                "the group delay near DC is the closed form of the prototype" + suffix);
        // Index 0 has no neighbour below it and falls back to a one-sided difference. On this grid
        // the two agree to a measured 2.1e-8 relative, so the fallback is covered without a second
        // oracle.
        failed |= checkCloseRel(groupDelaySeconds(nearDc, 0), delaySeconds, 1e-6,
                                "and the one-sided difference at the first point agrees with it"
                                    + suffix);
        return failed;
    }

    // ---------------------------------------------------------------------------------------------
    // The run-time filters: the atom, the cascade, the bank and the general direct form.
    // ---------------------------------------------------------------------------------------------
    template <typename T>
    bool instantiateRunTimeFilters(const std::string& suffix, const Tolerances& tolerance) {
        bool failed{ false };
        const double cutoffHz = 100.0;
        const double sampleRateHz = 1000.0;
        const std::vector<T> constantInput(400, static_cast<T>(700));

        // A second-order low-pass built by hand from the bilinear transform, so that the one thing
        // asserted -- a constant in gives that constant out -- does not depend on a designer.
        BiquadCoefficients<T> section;
        {
            const double angle = std::tan(pi * cutoffHz / sampleRateHz);
            const double norm = 1.0 / (1.0 + std::sqrt(2.0) * angle + angle * angle);
            section.b0 = static_cast<T>(angle * angle * norm);
            section.b1 = static_cast<T>(2.0 * angle * angle * norm);
            section.b2 = section.b0;
            section.a1 = static_cast<T>(2.0 * (angle * angle - 1.0) * norm);
            section.a2 = static_cast<T>((1.0 - std::sqrt(2.0) * angle + angle * angle) * norm);
        }
        failed |= check(isStable(section), "the hand-built second-order section is stable" + suffix);

        Biquad<T> biquad(section);
        Biquad<T> defaultBiquad;
        defaultBiquad.setCoefficients(biquad.getCoefficients());
        biquad.resetState(static_cast<T>(700));
        failed |= checkCloseRel(static_cast<double>(biquad.filter(static_cast<T>(700))), 700.0, tolerance.settled,
                                "a seeded biquad passes a constant 700 straight through" + suffix);
        std::vector<T> biquadBlock(constantInput);
        defaultBiquad.resetState();
        defaultBiquad.process(std::span<const T>(biquadBlock), std::span<T>(biquadBlock));
        failed |= checkCloseRel(static_cast<double>(biquadBlock.back()), 700.0, tolerance.settled,
                                "and process gets there too" + suffix);
        failed |= checkClose(std::abs(biquad.getResponseAt(0.0)), 1.0, tolerance.response,
                             "and its response at DC is unity" + suffix);
        failed |= check(std::isfinite(static_cast<double>(defaultBiquad.getState1()))
                            && std::isfinite(static_cast<double>(defaultBiquad.getState2())),
                        "and both state words are finite afterwards" + suffix);

        SosParameters<T> cascadeParameters;
        cascadeParameters.sampleRateHz = sampleRateHz;
        cascadeParameters.sections.push_back(section);
        cascadeParameters.sections.push_back(section);
        failed |= check(isStable(cascadeParameters), "the two-section cascade is stable" + suffix);

        SosFilter<T> sosFilter(cascadeParameters);
        SosFilter<T> defaultSosFilter;
        defaultSosFilter.setParameters(cascadeParameters);
        failed |= check(sosFilter.getSectionCount() == 2, "the cascade holds two sections" + suffix);
        failed |= checkClose(sosFilter.getSampleRateHz(), sampleRateHz, 0.0,
                             "and carries its sample rate" + suffix);
        failed |= check(sosFilter.getParameters().sections.size() == 2,
                        "and hands its design back" + suffix);
        failed |= check(sosFilter.getSections().size() == 2, "and its sections with it" + suffix);
        sosFilter.resetState(static_cast<T>(700));
        failed |= checkCloseRel(static_cast<double>(sosFilter.filter(static_cast<T>(700))), 700.0,
                                tolerance.settled,
                                "a seeded cascade passes a constant 700 straight through" + suffix);
        failed |= check(sosFilter.isLastInputFinite(), "and says its last input was finite" + suffix);
        std::vector<T> cascadeBlock(constantInput);
        defaultSosFilter.resetState();
        defaultSosFilter.process(std::span<T>(cascadeBlock));
        failed |= checkCloseRel(static_cast<double>(cascadeBlock.back()), 700.0, tolerance.settled,
                                "and the single-span process gets there too" + suffix);
        const std::vector<T> cascadePassed(defaultSosFilter.pass(constantInput, InitialState::SteadyState));
        failed |= checkCloseRel(static_cast<double>(cascadePassed.front()), 700.0, tolerance.settled,
                                "and a steady-state pass is settled from the first sample" + suffix);
        const std::vector<T> zeroLagged(sosFilter.filtfilt(constantInput));
        failed |= checkCloseRel(static_cast<double>(zeroLagged.front()), 700.0, tolerance.settled,
                                "and filtfilt reproduces a constant exactly" + suffix);
        failed |= check(sosFilter.getDefaultPadLength() > 0,
                        "and reports the pad length it would use" + suffix);
        failed |= checkClose(std::abs(sosFilter.getResponseAt(0.0)), 1.0, tolerance.response,
                             "and the cascade response at DC is unity" + suffix);
        const TransferFunction<T> expanded(sosFilter.toTransferFunction());
        failed |= check(expanded.getDenominatorSize() == 5,
                        "and expanding it gives a fourth-order denominator" + suffix);

        // The bank: the same cascade on several channels at once. Each channel is seeded with its
        // own steady value, so the assertion is that the three channels come back different and
        // each settled on its own level -- one shared state array would make them all the same.
        constexpr std::size_t channelCount = 3;
        SosFilterBank<T> bank(cascadeParameters, channelCount);
        SosFilterBank<T> defaultBank;
        defaultBank.setChannelCount(channelCount);
        defaultBank.setParameters(cascadeParameters);
        failed |= check(bank.getChannelCount() == channelCount && bank.getSectionCount() == 2,
                        "the bank holds three channels of a two-section cascade" + suffix);
        failed |= checkClose(bank.getSampleRateHz(), sampleRateHz, 0.0,
                             "and carries the sample rate with it" + suffix);
        failed |= check(defaultBank.getChannelCount() == channelCount
                            && defaultBank.getParameters().sections.size() == 2,
                        "and a default-constructed one takes both after the fact" + suffix);

        const std::vector<T> steadyPerChannel{ static_cast<T>(700), static_cast<T>(-12),
                                               static_cast<T>(0.25) };
        std::vector<T> frameOut(channelCount, T{});
        bank.resetState(std::span<const T>(steadyPerChannel));
        bank.processFrame(std::span<const T>(steadyPerChannel), std::span<T>(frameOut));
        for (std::size_t channel = 0; channel < channelCount; ++channel) {
            failed |= checkCloseRel(static_cast<double>(frameOut[channel]),
                                    static_cast<double>(steadyPerChannel[channel]), tolerance.settled,
                                    "seeded channel " + std::to_string(channel)
                                        + " passes its own constant through" + suffix);
            failed |= check(bank.isLastInputFinite(channel),
                            "and channel " + std::to_string(channel) + " saw a finite sample" + suffix);
        }
        failed |= checkCloseRel(static_cast<double>(bank.filter(0, steadyPerChannel[0])),
                                static_cast<double>(steadyPerChannel[0]), tolerance.settled,
                                "and the single-channel entry point agrees with the frame" + suffix);
        failed |= check(std::isfinite(static_cast<double>(bank.getState1(1, 2)))
                            && std::isfinite(static_cast<double>(bank.getState2(1, 2))),
                        "and both state words of the last section of the last channel are finite"
                            + suffix);
        bank.resetState();
        failed |= checkClose(static_cast<double>(bank.getState1(0, 0)), 0.0, 0.0,
                             "and resetState puts the bank back to rest" + suffix);

        // The general direct form: both constructors, setTransferFunction, filter, pass, both
        // resetState overloads and both process overloads.
        const TransferFunction<T> design(rtb::Filter::butter2ndOrder<T>(cutoffHz, sampleRateHz));
        DirectFormFilter<T> filter(design);
        DirectFormFilter<T> defaultFilter;
        defaultFilter.setTransferFunction(design);
        const std::vector<T> filtered(filter.pass(constantInput));
        failed |= check(filtered.size() == constantInput.size(), "pass returns one sample per sample" + suffix);
        failed |= checkCloseRel(static_cast<double>(filtered.back()), 700.0, tolerance.settled,
                                "a constant 700 comes back out as 700" + suffix);
        defaultFilter.resetState();
        double last{ 0.0 };
        for (std::size_t i = 0; i < constantInput.size(); ++i)
            last = static_cast<double>(defaultFilter.filter(constantInput[i]));
        failed |= checkCloseRel(last, static_cast<double>(filtered.back()), tolerance.coefficient,
                                "and sample by sample gives the same answer as pass" + suffix);
        std::vector<T> directBlock(constantInput);
        std::vector<T> directOut(constantInput.size(), T{});
        defaultFilter.resetState(static_cast<T>(700));
        defaultFilter.process(std::span<const T>(directBlock), std::span<T>(directOut));
        failed |= checkCloseRel(static_cast<double>(directOut.front()), 700.0, tolerance.settled,
                                "a seeded direct form is settled from its first block sample" + suffix);
        defaultFilter.process(std::span<T>(directBlock));
        failed |= check(defaultFilter.getOrder() == 2 && defaultFilter.getState().size() == 2,
                        "and an order-2 design carries two state words" + suffix);
        failed |= check(defaultFilter.getNumeratorCoefficients().size() == 3
                            && defaultFilter.getDenominatorCoefficients().size() == 3
                            && defaultFilter.getTransferFunction().getNumeratorSize() == 3
                            && defaultFilter.isLastInputFinite(),
                        "and hands back real coefficients, its design and its non-finite flag" + suffix);
        return failed;
    }

    // ---------------------------------------------------------------------------------------------
    // StateSpaceFilter: both entry points, the observers, both resetState overloads and pass.
    // ---------------------------------------------------------------------------------------------
    template <typename T>
    bool instantiateStateSpaceFilter(const std::string& suffix, const Tolerances& tolerance) {
        bool failed{ false };
        const double sampleRateHz = 1000.0;
        const double stateSpaceCutoffHz = 6.0;
        const std::vector<T> constantInput(400, static_cast<T>(700));

        StateSpaceFilter<T> stateSpace(typename StateSpaceFilter<T>::Parameters{ .cutoffHz = stateSpaceCutoffHz });
        for (std::size_t i = 0; i < 4000; ++i)
            stateSpace.filter(static_cast<T>(700), static_cast<double>(i) / sampleRateHz);
        failed |= checkCloseRel(static_cast<double>(stateSpace.getFilteredValue()), 700.0, tolerance.settled,
                                "the state-space filter settles on a constant input" + suffix);
        failed |= checkClose(static_cast<double>(stateSpace.getFilteredFirstDerivative()), 0.0, 1e-3,
                             "with no velocity left" + suffix);
        failed |= checkClose(static_cast<double>(stateSpace.getFilteredSecondDerivative()), 0.0, 1e-3,
                             "and no acceleration" + suffix);
        failed |= check(stateSpace.isInitialised() && stateSpace.isLastInputFinite()
                            && !stateSpace.wasLastSampleSeeded(),
                        "and it is initialised, saw a finite sample and did not reseed on it" + suffix);
        failed |= checkCloseRel(static_cast<double>(stateSpace.getLastRawValue()), 700.0, 0.0,
                                "and it kept the raw input the trapezoid needs" + suffix);
        stateSpace.filterTimeStep(static_cast<T>(700), 1.0 / sampleRateHz);
        failed |= checkCloseRel(static_cast<double>(stateSpace.getFilteredValue()), 700.0, tolerance.settled,
                                "filterTimeStep keeps it there" + suffix);
        failed |= checkClose(stateSpace.getLastTime(), 4000.0 / sampleRateHz, 1e-9,
                             "and advances the clock by the step it was given" + suffix);

        // Both block entry points, which are the same recursion over a span.
        std::vector<T> blockOut(constantInput.size(), T{});
        stateSpace.process(std::span<const T>(constantInput), std::span<T>(blockOut), 1.0 / sampleRateHz);
        failed |= checkCloseRel(static_cast<double>(blockOut.back()), 700.0, tolerance.settled,
                                "the fixed-step block form stays settled" + suffix);
        std::vector<double> times(constantInput.size(), 0.0);
        for (std::size_t i = 0; i < times.size(); ++i)
            times[i] = stateSpace.getLastTime() + static_cast<double>(i + 1) / sampleRateHz;
        stateSpace.process(std::span<const T>(constantInput), std::span<const double>(times),
                           std::span<T>(blockOut));
        failed |= checkCloseRel(static_cast<double>(blockOut.back()), 700.0, tolerance.settled,
                                "and so does the timestamped one" + suffix);

        stateSpace.resetState();
        failed |= checkClose(static_cast<double>(stateSpace.getFilteredValue()), 0.0, 0.0,
                             "resetState clears the value" + suffix);
        stateSpace.resetState(1.0, static_cast<T>(2), static_cast<T>(3), static_cast<T>(4));
        failed |= checkClose(static_cast<double>(stateSpace.getFilteredValue()), 2.0, 0.0,
                             "the four-argument resetState takes the value it is given" + suffix);
        const std::vector<T> passed(callDeprecatedPass(stateSpace, constantInput, stateSpaceCutoffHz));
        failed |= check(passed.size() == constantInput.size(),
                        "state-space pass returns one sample per sample" + suffix);
        return failed;
    }

    // ---------------------------------------------------------------------------------------------
    // The interference-rejection trio: comb, LMS/NLMS and the Widrow line canceller.
    // ---------------------------------------------------------------------------------------------
    template <typename T>
    bool instantiateInterferenceFilters(const std::string& suffix, const Tolerances& tolerance) {
        bool failed{ false };
        const double sampleRateHz = 1000.0;
        const double fundamentalHz = 50.0;

        // CombFilter. 1000/50 is exactly 20 samples, which is what the feedback form needs.
        typename CombFilter<T>::Parameters combParameters;
        combParameters.fundamentalHz = fundamentalHz;
        combParameters.sampleRateHz = sampleRateHz;
        combParameters.feedback = 0.9;
        CombFilter<T> comb(combParameters);
        CombFilter<T> defaultComb;
        defaultComb.setParameters(combParameters);
        failed |= check(comb.getDelaySamples() == 20,
                        "a 50 Hz comb at 1 kHz is a twenty-sample delay line" + suffix);
        failed |= checkClose(comb.getSampleRateHz(), sampleRateHz, 0.0,
                             "and carries its sample rate" + suffix);
        // BW = (1-r) f0 / pi and the pole radius is r^(1/D), both closed forms of the design.
        failed |= checkCloseRel(comb.getNotchBandwidthHz(), 0.1 * fundamentalHz / pi, 1e-12,
                                "its notch width is (1-r) f0 / pi" + suffix);
        failed |= checkCloseRel(comb.getPoleRadius(), std::pow(0.9, 1.0 / 20.0), 1e-12,
                                "and its poles sit at r to the power 1/D" + suffix);
        failed |= check(comb.getPoleRadius() < 1.0, "which is inside the unit circle" + suffix);
        // The notching feedback comb has an exact zero at DC and at every harmonic of f0, and unit
        // gain midway between two of them. Both are properties of (1 - z^-D), not measurements.
        failed |= checkClose(std::abs(comb.getResponseAt(0.0)), 0.0, tolerance.response,
                             "the notching comb kills DC outright" + suffix);
        failed |= checkClose(std::abs(comb.getResponseAt(2.0 * pi * fundamentalHz / sampleRateHz)), 0.0,
                             tolerance.response, "and its fundamental" + suffix);
        failed |= checkClose(std::abs(comb.getResponseAt(pi * fundamentalHz / sampleRateHz)), 1.0,
                             tolerance.response, "and passes the midpoint between two nulls" + suffix);

        // 3000 samples because the transient decays as the pole radius r^(1/D) = 0.99476 per
        // sample, which is an e-fold every 191 samples: 3000 leaves 3*0.99476^3000 = 4.4e-7 of the
        // amplitude behind, and 400 would still be holding 0.12 of it.
        std::vector<T> combInput(3000, T{});
        for (std::size_t i = 0; i < combInput.size(); ++i)
            combInput[i] = sineAt<T>(i, fundamentalHz, sampleRateHz, 3.0);
        std::vector<T> combOut(combInput.size(), T{});
        comb.resetState();
        comb.process(std::span<const T>(combInput), std::span<T>(combOut));
        // 1e-5 and not tolerance.adaptive: what is left here is the remains of the transient, not
        // round-off, and it is the same 1.3e-7 in both sample types.
        failed |= checkClose(static_cast<double>(combOut.back()), 0.0, 1e-5,
                             "and a pure 50 Hz tone is gone by the end of the block" + suffix);
        comb.resetState(static_cast<T>(1));
        comb.process(std::span<T>(combOut));
        failed |= check(comb.isLastInputFinite(), "the comb saw only finite samples" + suffix);
        typename CombFilter<T>::Parameters feedforward(combParameters);
        feedforward.form = CombFilter<T>::Form::Feedforward;
        feedforward.response = CombFilter<T>::Response::Peaking;
        CombFilter<T> lobe(feedforward);
        failed |= checkClose(std::abs(lobe.getResponseAt(0.0)), 1.0, tolerance.response,
                             "the feedforward peaking comb passes DC instead" + suffix);
        // r = 1 - pi*BW/f0 and BW = (1-r)*f0/pi are each other's inverse, which is the only thing
        // a caller ever needs of the two free helpers. A round trip on its own survives a
        // consistent error in both of them -- measured, by doubling one and halving the other --
        // so the outward leg is pinned to its closed form before the trip is asserted.
        failed |= checkCloseRel(combBandwidthFromFeedback(fundamentalHz, 0.9), 0.1 * fundamentalHz / pi,
                                1e-12, "the comb bandwidth helper is (1-r) f0 / pi" + suffix);
        failed |= checkCloseRel(combFeedbackFromBandwidth(fundamentalHz,
                                                          combBandwidthFromFeedback(fundamentalHz, 0.9)),
                                0.9, 1e-12, "and the two comb helpers invert each other" + suffix);

        // LmsFilter. A desired signal that is exactly twice the reference is a one-tap system
        // inside the canceller's span, so its residual has to go to zero -- the analytic property
        // of NLMS on a noiseless model it can reproduce, and nothing to do with our output. The
        // weights are NOT the assertion: a sinusoidal reference makes the autocorrelation matrix
        // rank 2, so they converge to one of the many vectors that cancel and not to the one that
        // generated the signal.
        typename LmsFilter<T>::Parameters lmsParameters;
        lmsParameters.taps = 4;
        lmsParameters.stepSize = 0.5;
        LmsFilter<T> lms(lmsParameters);
        LmsFilter<T> defaultLms;
        defaultLms.setParameters(lmsParameters);
        failed |= check(lms.getParameters().taps == 4 && lms.getWeights().size() == 4,
                        "a four-tap canceller carries four weights" + suffix);
        T residual{};
        for (std::size_t i = 0; i < 4000; ++i) {
            const T reference = sineAt<T>(i, 37.0, sampleRateHz, 1.0);
            residual = lms.filter(static_cast<T>(2) * reference, reference);
        }
        failed |= checkClose(static_cast<double>(residual), 0.0, tolerance.adaptive,
                             "and cancels a reference it can reproduce exactly" + suffix);
        failed |= check(lms.getReferencePower() > static_cast<T>(0) && lms.isLastInputFinite(),
                        "with a positive reference power and a finite last input" + suffix);
        failed |= check(std::isfinite(static_cast<double>(lms.getEstimate())),
                        "and a finite interference estimate" + suffix);
        const std::vector<T> desired(64, static_cast<T>(1));
        const std::vector<T> reference(64, static_cast<T>(1));
        std::vector<T> lmsOut(64, T{});
        lms.process(std::span<const T>(desired), std::span<const T>(reference), std::span<T>(lmsOut));
        failed |= check(lms.getWeights().front() != static_cast<T>(0),
                        "a converged canceller holds a weight it learned" + suffix);
        lms.resetState();
        failed |= checkClose(static_cast<double>(lms.getWeights().front()), 0.0, 0.0,
                             "and resetState takes the learned weights with it" + suffix);
        const std::vector<T> warmStart(4, static_cast<T>(0.5));
        lms.setWeights(std::span<const T>(warmStart));
        failed |= checkClose(static_cast<double>(lms.getWeights()[2]), 0.5, 0.0,
                             "and setWeights puts a known weight vector back" + suffix);

        // AdaptiveLineCanceller. Its reference is generated internally, so a pure tone at its
        // fundamental is exactly in its span: the residual goes to zero and the recovered
        // amplitude is the injected one.
        typename AdaptiveLineCanceller<T>::Parameters cancellerParameters;
        cancellerParameters.fundamentalHz = fundamentalHz;
        cancellerParameters.sampleRateHz = sampleRateHz;
        cancellerParameters.harmonics = 2;
        cancellerParameters.stepSize = 0.05;
        AdaptiveLineCanceller<T> canceller(cancellerParameters);
        AdaptiveLineCanceller<T> defaultCanceller;
        defaultCanceller.setParameters(cancellerParameters);
        failed |= check(canceller.getWeights().size() == 4,
                        "two harmonics are four weights, a cosine and a sine each" + suffix);
        T cancelled{};
        for (std::size_t i = 0; i < 4000; ++i)
            cancelled = canceller.filter(sineAt<T>(i, fundamentalHz, sampleRateHz, 3.0));
        failed |= checkClose(static_cast<double>(cancelled), 0.0, tolerance.adaptive,
                             "the line canceller removes a tone at its own fundamental" + suffix);
        // hypot of the two converged weights, which is the injected amplitude once the residual is
        // at tolerance.adaptive. Measured 3.6e-15 relative for double and 3.2e-7 for float.
        failed |= checkCloseRel(static_cast<double>(canceller.getHarmonicAmplitude(1)), 3.0, 1e-5,
                                "and recovers the amplitude it cancelled" + suffix);
        failed |= check(std::isfinite(static_cast<double>(canceller.getHarmonicPhase(1)))
                            && std::isfinite(static_cast<double>(canceller.getInterferenceEstimate()))
                            && canceller.isLastInputFinite(),
                        "with a finite phase, a finite estimate and a finite last input" + suffix);
        // The reference is a phase accumulator, so after 4000 samples it has to still be inside one
        // turn: an accumulator that was not wrapped would be 4000*2*pi*50/1000 = 1257 radians here,
        // and its sine would be losing digits to cancellation.
        failed |= check(canceller.getPhase() >= 0.0 && canceller.getPhase() < 2.0 * pi,
                        "and a phase accumulator still inside one turn" + suffix);
        std::vector<T> cancellerBlock(64, static_cast<T>(1));
        std::vector<T> cancellerOut(64, T{});
        canceller.process(std::span<const T>(cancellerBlock), std::span<T>(cancellerOut));
        canceller.process(std::span<T>(cancellerBlock));
        canceller.resetState();
        failed |= checkClose(static_cast<double>(canceller.getWeights().front()), 0.0, 0.0,
                             "and resetState clears the weights it had learned" + suffix);
        // mu = pi*BW/fs and BW = mu*fs/pi are each other's inverse, the same way the comb's two
        // helpers are, and the outward leg is pinned to its closed form for the same reason.
        failed |= checkCloseRel(lineCancellerBandwidth(0.05, sampleRateHz), 0.05 * sampleRateHz / pi,
                                1e-12, "the line canceller bandwidth helper is mu fs / pi" + suffix);
        failed |= checkCloseRel(lineCancellerStepFromBandwidth(
                                    lineCancellerBandwidth(0.05, sampleRateHz), sampleRateHz),
                                0.05, 1e-12, "and the two step-size helpers invert each other" + suffix);
        return failed;
    }

    // Every class template and every free function template, for one sample type.
    template <typename T>
    int runInstantiation(const std::string& typeName, const Tolerances& tolerance) {
        bool failed{ false };
        const std::string suffix = " <" + typeName + ">";
        failed |= instantiateAnalysisTypes<T>(suffix, tolerance);
        failed |= instantiateDesigners<T>(suffix, tolerance);
        failed |= instantiateFrequencyResponse<T>(suffix, tolerance);
        failed |= instantiateRunTimeFilters<T>(suffix, tolerance);
        failed |= instantiateStateSpaceFilter<T>(suffix, tolerance);
        failed |= instantiateInterferenceFilters<T>(suffix, tolerance);
        return failed ? 1 : 0;
    }

    int runInstantiatesForDouble() {
        return runInstantiation<double>("double", Tolerances{ .coefficient = 1e-12,
                                                             .settled = 1e-12,
                                                             .response = 1e-12,
                                                             .adaptive = 1e-11 });
    }

    int runInstantiatesForFloat() {
        return runInstantiation<float>("float", Tolerances{ .coefficient = 1e-5,
                                                           .settled = 1e-5,
                                                           .response = 1e-4,
                                                           .adaptive = 1e-5 });
    }

    int runStreamsEveryType() {
        bool failed{ false };
        // Explicit class instantiation does not instantiate a friend free operator<<, so every one
        // of these has to be called from somewhere to be compiled at all. That is how
        // StateSpaceFilter's operator<< referred to a member called lasValue_ for nine years.

        Polynomial<double> polynomial({ 1.0, 2.0, 3.0 });
        std::ostringstream polynomialStream;
        polynomialStream << polynomial;
        const std::string polynomialText(polynomialStream.str());
        std::cout << "\tPolynomial<double>: " << polynomialText << std::endl;
        failed |= check(contains(polynomialText, "[("), "the polynomial stream opens with a bracket");
        failed |= check(contains(polynomialText, "(3,0)]"), "and ends on its leading coefficient");

        TransferFunction<double> design(rtb::Filter::butter2ndOrder<double>(100.0, 1000.0));
        std::ostringstream designStream;
        designStream << design;
        const std::string designText(designStream.str());
        failed |= check(contains(designText, "Num: "), "the transfer function stream names its numerator");
        failed |= check(contains(designText, "Den: "), "and its denominator");

        DirectFormFilter<double> filter(design);
        filter.filter(1.0);
        std::ostringstream filterStream;
        filterStream << filter;
        const std::string filterText(filterStream.str());
        failed |= check(contains(filterText, "Num: "), "the filter stream includes its transfer function");
        failed |= check(contains(filterText, "State"), "and labels its state");
        failed |= check(contains(filterText, "s: ") && contains(filterText, "lastInputFinite="),
                        "and prints its state words and the non-finite flag");

        // A value that is exact in binary and distinctive in the output. The first sample seeds the
        // filter, so lastValue_ is exactly 0.5 here: if operator<< printed some other member, or
        // failed to print the value at all, this is the assertion that says so.
        StateSpaceFilter<double> stateSpace;
        stateSpace.filter(0.5, 0.0);
        std::ostringstream stateSpaceStream;
        stateSpaceStream << stateSpace;
        const std::string stateSpaceText(stateSpaceStream.str());
        std::cout << "\tStateSpaceFilter<double>: " << stateSpaceText << std::endl;
        failed |= check(contains(stateSpaceText, "Current time : "), "the state-space stream prints the time");
        failed |= check(contains(stateSpaceText, "Current value : 0.5"),
                        "and the filtered value it actually holds");
        failed |= check(contains(stateSpaceText, "Current first derivative : "), "and the first derivative");
        failed |= check(contains(stateSpaceText, "Current second derivative : "), "and the second");

        BiquadCoefficients<double> section{ 0.5, 0.25, 0.125, -0.5, 0.25 };
        SosParameters<double> cascadeParameters;
        cascadeParameters.sampleRateHz = 1000.0;
        cascadeParameters.sections.push_back(section);
        std::ostringstream typesStream;
        typesStream << section << " | " << cascadeParameters;
        const std::string typesText(typesStream.str());
        failed |= check(contains(typesText, "b0=0.5"), "the section coefficients stream");
        failed |= check(contains(typesText, "sampleRateHz=1000"), "and so do the cascade parameters");

        Biquad<double> biquad(section);
        biquad.filter(1.0);
        std::ostringstream biquadStream;
        biquadStream << biquad;
        const std::string biquadText(biquadStream.str());
        failed |= check(contains(biquadText, "Biquad b0=0.5"), "the biquad stream names its coefficients");
        failed |= check(contains(biquadText, "s1="), "and its state");

        SosFilter<double> sosFilter(cascadeParameters);
        sosFilter.filter(1.0);
        std::ostringstream sosStream;
        sosStream << sosFilter;
        const std::string sosText(sosStream.str());
        failed |= check(contains(sosText, "SosFilter over"), "the cascade stream names the class");
        failed |= check(contains(sosText, "state [0] s1="), "and the state of its one section");
        failed |= check(contains(sosText, "lastInputFinite=true"), "and the non-finite flag");

        SosFilterBank<double> bank(cascadeParameters, 2);
        bank.filter(0, 1.0);
        std::ostringstream bankStream;
        bankStream << bank;
        const std::string bankText(bankStream.str());
        failed |= check(contains(bankText, "SosFilterBank of 2 channels over"),
                        "the bank stream names the class and its channel count");
        failed |= check(contains(bankText, "state [0][channel 0] s1="),
                        "and the section-major state of its first channel");
        failed |= check(contains(bankText, "lastInputFinite[channel 0]=true"),
                        "and the per-channel non-finite flag");

        CombFilter<double> comb;
        comb.filter(1.0);
        std::ostringstream combStream;
        combStream << comb;
        const std::string combText(combStream.str());
        std::cout << "\tCombFilter<double>: " << combText << std::endl;
        failed |= check(contains(combText, "CombFilter feedback notching"),
                        "the comb stream names its form and its response");
        failed |= check(contains(combText, "delaySamples=40"), "and the delay line the design came to");
        failed |= check(contains(combText, "poleRadius=") && contains(combText, "bandwidthHz="),
                        "and the two numbers that say whether it is stable and how wide it is");

        LmsFilter<double> lms(LmsFilter<double>::Parameters{ .taps = 2 });
        lms.filter(1.0, 1.0);
        std::ostringstream lmsStream;
        lmsStream << lms;
        const std::string lmsText(lmsStream.str());
        std::cout << "\tLmsFilter<double>: " << lmsText << std::endl;
        failed |= check(contains(lmsText, "LmsFilter taps=2"), "the LMS stream names its tap count");
        failed |= check(contains(lmsText, "normalisation=Power"), "and which update rule it is running");
        failed |= check(contains(lmsText, "weight [0] = ") && contains(lmsText, "weight [1] = "),
                        "and every weight it holds");

        AdaptiveLineCanceller<double> canceller;
        canceller.filter(1.0);
        std::ostringstream cancellerStream;
        cancellerStream << canceller;
        const std::string cancellerText(cancellerStream.str());
        std::cout << "\tAdaptiveLineCanceller<double>: " << cancellerText << std::endl;
        failed |= check(contains(cancellerText, "AdaptiveLineCanceller fundamentalHz=50"),
                        "the line canceller stream names its fundamental");
        failed |= check(contains(cancellerText, "harmonics=3"), "and how many harmonics it tracks");
        failed |= check(contains(cancellerText, "harmonic 3 cos="),
                        "and the weight pair of the last of them");

        // FrequencyResponse is the one streamable type here that is not a class template, so it has
        // no float half in the block below: freqz answers in double whatever the design it was
        // handed is stored as. Its operator<< is a summary and not a table -- 512 points printed
        // would bury whatever was printed beside them -- so what is asserted is the band and the
        // extreme gains, the floor at Nyquist among them.
        const FrequencyResponse response(freqz(butterworthLowPass<double>(4, 100.0, 1000.0)));
        std::ostringstream responseStream;
        responseStream << response;
        const std::string responseText(responseStream.str());
        std::cout << "\tFrequencyResponse: " << responseText << std::endl;
        failed |= check(contains(responseText, "FrequencyResponse points=512"),
                        "the response stream names the class and the size of its grid");
        failed |= check(contains(responseText, "from 0.1 Hz to 500 Hz"), "and the band it covers");
        failed |= check(contains(responseText, "gainDb -400 to "),
                        "and the extreme gains, the floor among them");

        // The same types, instantiated for float, because a friend operator<< is a separate
        // specialisation for every sample type and only the one that is called gets compiled.
        // Each one goes into a stream of its own, as above: streamed into a shared buffer they
        // would all be greppable through each other, and "the float polynomial streams too" would
        // be satisfied by the transfer function, which prints a polynomial of its own.
        Polynomial<float> floatPolynomial({ 1.0f, 2.0f, 3.0f });
        TransferFunction<float> floatDesign(rtb::Filter::butter2ndOrder<float>(100.0, 1000.0));
        DirectFormFilter<float> floatFilter(floatDesign);
        floatFilter.filter(1.0f);
        StateSpaceFilter<float> floatStateSpace;
        floatStateSpace.filter(0.5f, 0.0);
        BiquadCoefficients<float> floatSection{ 0.5f, 0.25f, 0.125f, -0.5f, 0.25f };
        SosParameters<float> floatCascadeParameters;
        floatCascadeParameters.sampleRateHz = 1000.0;
        floatCascadeParameters.sections.push_back(floatSection);
        Biquad<float> floatBiquad(floatSection);
        floatBiquad.filter(1.0f);
        SosFilter<float> floatSosFilter(floatCascadeParameters);
        floatSosFilter.filter(1.0f);
        SosFilterBank<float> floatBank(floatCascadeParameters, 2);
        floatBank.filter(0, 1.0f);
        CombFilter<float> floatComb;
        floatComb.filter(1.0f);
        LmsFilter<float> floatLms(LmsFilter<float>::Parameters{ .taps = 2 });
        floatLms.filter(1.0f, 1.0f);
        AdaptiveLineCanceller<float> floatCanceller;
        floatCanceller.filter(1.0f);
        const auto streamed = [](const auto& value) {
            std::ostringstream stream;
            stream << value;
            return stream.str();
        };
        failed |= check(contains(streamed(floatPolynomial), "[("), "the float polynomial streams too");
        const std::string floatDesignText(streamed(floatDesign));
        failed |= check(contains(floatDesignText, "Num: ") && contains(floatDesignText, "Den: "),
                        "and so does the float transfer function");
        failed |= check(contains(streamed(floatFilter), "State"), "and the float filter");
        failed |= check(contains(streamed(floatStateSpace), "Current value : 0.5"),
                        "and the float state-space filter");
        failed |= check(contains(streamed(floatSection), "b0=0.5"), "and the float section coefficients");
        failed |= check(contains(streamed(floatCascadeParameters), "sampleRateHz=1000"),
                        "and the float cascade parameters");
        failed |= check(contains(streamed(floatBiquad), "Biquad b0=0.5"), "and the float biquad");
        failed |= check(contains(streamed(floatSosFilter), "SosFilter over"), "and the float cascade");
        failed |= check(contains(streamed(floatBank), "SosFilterBank of 2 channels over"),
                        "and the float bank");
        failed |= check(contains(streamed(floatComb), "CombFilter feedback notching"), "and the float comb");
        failed |= check(contains(streamed(floatLms), "LmsFilter taps=2"), "and the float LMS canceller");
        failed |= check(contains(streamed(floatCanceller), "AdaptiveLineCanceller fundamentalHz=50"),
                        "and the float line canceller");
        return failed ? 1 : 0;
    }

    // The sample type is constrained to std::floating_point, and this is how that is asserted
    // without the assertion being unable to fail. static_assert(!requires { typename
    // Polynomial<int>; }) written inline would not do it: an unsatisfied constraint on a template
    // parameter is a substitution failure only in the immediate context of the requires-expression,
    // and anything the library rejected some other way would be a hard error that stops the
    // translation unit rather than a red test. A named concept over the type-id yields false, so
    // both directions are assertions: the floating-point types must still work.
    template <typename T>
    concept CanInstantiatePolynomial = requires { typename Polynomial<T>; };

    template <typename T>
    concept CanInstantiateTransferFunction = requires { typename TransferFunction<T>; };

    template <typename T>
    concept CanInstantiateDirectFormFilter = requires { typename DirectFormFilter<T>; };

    template <typename T>
    concept CanInstantiateStateSpaceFilter = requires { typename StateSpaceFilter<T>; };

    template <typename T>
    concept CanInstantiateBiquad = requires { typename Biquad<T>; };

    template <typename T>
    concept CanInstantiateSosFilter = requires { typename SosFilter<T>; };

    template <typename T>
    concept CanInstantiateSosFilterBank = requires { typename SosFilterBank<T>; };

    template <typename T>
    concept CanInstantiateCombFilter = requires { typename CombFilter<T>; };

    template <typename T>
    concept CanInstantiateLmsFilter = requires { typename LmsFilter<T>; };

    template <typename T>
    concept CanInstantiateAdaptiveLineCanceller = requires { typename AdaptiveLineCanceller<T>; };

    template <typename T>
    concept CanInstantiateBiquadCoefficients = requires { typename BiquadCoefficients<T>; };

    template <typename T>
    concept CanInstantiateSosParameters = requires { typename SosParameters<T>; };

    // The free designers carry the same constraint, and a class type-id would not exercise them.
    template <typename T>
    concept CanDesignButterworth = requires { butter<T>(2u, 6.0, 1000.0); };

    // So do the free functions that describe a design, which take the constraint through the
    // SosParameters they are handed rather than on a parameter of their own.
    template <typename T>
    concept CanEvaluateFrequencyResponse = requires { freqz(SosParameters<T>{}); };

    static_assert(CanInstantiatePolynomial<double> && CanInstantiatePolynomial<float>);
    static_assert(!CanInstantiatePolynomial<int> && !CanInstantiatePolynomial<unsigned>);
    static_assert(!CanInstantiatePolynomial<std::complex<double>>);
    static_assert(CanInstantiateTransferFunction<double> && !CanInstantiateTransferFunction<int>);
    static_assert(CanInstantiateDirectFormFilter<double> && !CanInstantiateDirectFormFilter<int>);
    static_assert(CanInstantiateStateSpaceFilter<double> && !CanInstantiateStateSpaceFilter<int>);
    static_assert(CanInstantiateBiquad<double> && CanInstantiateBiquad<float> && !CanInstantiateBiquad<int>);
    static_assert(CanInstantiateSosFilter<double> && CanInstantiateSosFilter<float>
                  && !CanInstantiateSosFilter<int>);
    static_assert(CanInstantiateSosFilterBank<double> && CanInstantiateSosFilterBank<float>
                  && !CanInstantiateSosFilterBank<int>);
    static_assert(CanInstantiateCombFilter<double> && CanInstantiateCombFilter<float>
                  && !CanInstantiateCombFilter<int>);
    static_assert(CanInstantiateLmsFilter<double> && CanInstantiateLmsFilter<float>
                  && !CanInstantiateLmsFilter<int>);
    static_assert(CanInstantiateAdaptiveLineCanceller<double> && CanInstantiateAdaptiveLineCanceller<float>
                  && !CanInstantiateAdaptiveLineCanceller<int>);
    static_assert(CanInstantiateBiquadCoefficients<double> && !CanInstantiateBiquadCoefficients<int>);
    static_assert(CanInstantiateSosParameters<double> && !CanInstantiateSosParameters<int>);
    static_assert(CanDesignButterworth<double> && !CanDesignButterworth<int>);
    static_assert(CanEvaluateFrequencyResponse<double> && CanEvaluateFrequencyResponse<float>
                  && !CanEvaluateFrequencyResponse<int>);

    int runRejectsNonFloatingPointTypes() {
        bool failed{ false };
        failed |= check(CanInstantiatePolynomial<double> && CanInstantiatePolynomial<float>,
                        "Polynomial takes float and double");
        failed |= check(!CanInstantiatePolynomial<int> && !CanInstantiatePolynomial<unsigned>,
                        "and rejects int and unsigned");
        failed |= check(!CanInstantiatePolynomial<std::complex<double>>,
                        "and rejects a complex sample type, which the run-time path never supported");
        failed |= check(CanInstantiateTransferFunction<double> && !CanInstantiateTransferFunction<int>,
                        "TransferFunction takes double and rejects int");
        failed |= check(CanInstantiateDirectFormFilter<double> && !CanInstantiateDirectFormFilter<int>,
                        "DirectFormFilter takes double and rejects int");
        failed |= check(CanInstantiateStateSpaceFilter<double> && !CanInstantiateStateSpaceFilter<int>,
                        "StateSpaceFilter takes double and rejects int");
        failed |= check(CanInstantiateBiquad<double> && CanInstantiateBiquad<float>
                            && !CanInstantiateBiquad<int>,
                        "Biquad takes float and double and rejects int");
        failed |= check(CanInstantiateSosFilter<double> && CanInstantiateSosFilter<float>
                            && !CanInstantiateSosFilter<int>,
                        "SosFilter takes float and double and rejects int");
        failed |= check(CanInstantiateSosFilterBank<double> && CanInstantiateSosFilterBank<float>
                            && !CanInstantiateSosFilterBank<int>,
                        "SosFilterBank takes float and double and rejects int");
        failed |= check(CanInstantiateCombFilter<double> && CanInstantiateCombFilter<float>
                            && !CanInstantiateCombFilter<int>,
                        "CombFilter takes float and double and rejects int");
        failed |= check(CanInstantiateLmsFilter<double> && CanInstantiateLmsFilter<float>
                            && !CanInstantiateLmsFilter<int>,
                        "LmsFilter takes float and double and rejects int");
        failed |= check(CanInstantiateAdaptiveLineCanceller<double>
                            && CanInstantiateAdaptiveLineCanceller<float>
                            && !CanInstantiateAdaptiveLineCanceller<int>,
                        "AdaptiveLineCanceller takes float and double and rejects int");
        failed |= check(CanInstantiateBiquadCoefficients<double> && !CanInstantiateBiquadCoefficients<int>,
                        "and so does the coefficient struct they share");
        failed |= check(CanInstantiateSosParameters<double> && !CanInstantiateSosParameters<int>,
                        "and the cascade design they are carried in");
        failed |= check(CanDesignButterworth<double> && !CanDesignButterworth<int>,
                        "butter designs for double and rejects int");
        failed |= check(CanEvaluateFrequencyResponse<double> && CanEvaluateFrequencyResponse<float>
                            && !CanEvaluateFrequencyResponse<int>,
                        "freqz answers for float and double and rejects int");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "instantiatesForDouble", &runInstantiatesForDouble },
        { "instantiatesForFloat", &runInstantiatesForFloat },
        { "streamsEveryType", &runStreamsEveryType },
        { "rejectsNonFloatingPointTypes", &runRejectsNonFloatingPointTypes },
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

#if defined(_MSC_VER)
#pragma warning(pop)
#elif defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic pop
#endif
