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
// Every case here also asserts a number, so that "it links" is not the whole of the coverage.

#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <span>
#include <sstream>
#include <string>
#include <vector>

#include "rtb/Filter/Biquad.h"
#include "rtb/Filter/Designer.h"
#include "rtb/Filter/DirectFormFilter.h"
#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/SosFilter.h"
#include "rtb/Filter/StateSpaceFilter.h"
#include "rtb/Filter/TransferFunction.h"
#include "rtb/Filter/Types.h"
#include "support/Check.h"

// The four-argument resetState ignores all four of its arguments and resets to zero instead, which
// is a defect with a fix and a test of its own still to come. Two compilers report it, in two
// different places, and the pragma below answers only one of them.
//
// MSVC diagnoses the INSTANTIATION, and the explicit instantiation below is the only one in the
// project, so its four C4100 (measured: four, with the pragma taken out) appear here and nowhere
// else, and disabling C4100 around that block is what keeps the MSVC build at zero warnings. It is
// scoped to the block so that nothing else in this file loses C4100.
//
// clang-cl diagnoses the DEFINITION: four -Wunused-parameter in StateSpaceFilter.tpp from every
// translation unit that includes the header and is compiled at /W4, which clang-cl maps to
// -Wall -Wextra. This pragma silences them in none of those, this one included; only the fix to
// resetState will. GCC never emits them: -Wunused-parameter is in -Wextra, which the test targets
// do not turn on, and MSVC's C4100 is what the pragma above answers.
//
// Answering any of it by editing the library here would mean fixing an unrelated defect inside a
// commit whose job is compile coverage.
#ifdef _MSC_VER
#pragma warning(push)
#pragma warning(disable : 4100)
#endif

namespace rtb {
    namespace filter {
        template class Biquad<double>;
        template class Biquad<float>;
        template class SosFilter<double>;
        template class SosFilter<float>;
        template class Polynomial<double>;
        template class Polynomial<float>;
        template class TransferFunction<double>;
        template class TransferFunction<float>;
        template class DirectFormFilter<double>;
        template class DirectFormFilter<float>;
        template class StateSpaceFilter<double>;
        template class StateSpaceFilter<float>;
    }// namespace filter
}// namespace rtb

#ifdef _MSC_VER
#pragma warning(pop)
#endif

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

    // 20*log10(1/sqrt(2)), the gain a Butterworth has at its own cutoff.
    constexpr double minusThreeDecibels = -3.0102999566398120;

    // Every class template and every free function template, for one sample type. The tolerances
    // are passed in because the same body has to hold for float, where the useful agreement is
    // around six digits rather than fifteen.
    template <typename T>
    int runInstantiation(const std::string& typeName, double coefficientTolerance, double dcTolerance,
                         double gainTolerance) {
        bool failed{ false };
        const std::string suffix = " <" + typeName + ">";

        // Polynomial: both scalar constructors, both complex ones, the accessors, the scalar
        // division, and evaluation. 1 + 2z + 3z^2 at z = 2 is 1 + 4 + 12 = 17.
        Polynomial<T> polynomial({ static_cast<T>(1), static_cast<T>(2), static_cast<T>(3) });
        failed |= check(polynomial.getSize() == 3, "a three-coefficient polynomial has size 3" + suffix);
        failed |= check(polynomial.getOrder() == 2, "and order 2" + suffix);
        failed |= checkCloseRel(static_cast<double>(polynomial.getCoefficient(2).real()), 3.0,
                                coefficientTolerance, "and keeps its leading coefficient" + suffix);
        failed |= checkCloseRel(static_cast<double>(polynomial.evaluateAt(std::complex<T>(2, 0)).real()), 17.0,
                                coefficientTolerance, "1 + 2z + 3z^2 is 17 at z = 2" + suffix);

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
                                coefficientTolerance, "and the middle coefficient is 2" + suffix);
        Polynomial<T> viaOperator(fromVector * fromVector);
        failed |= check(viaOperator.getSize() == product.getSize(),
                        "operator* is the same thing as multiply" + suffix);
        Polynomial<T> sum(add(fromVector, fromVector));
        failed |= checkCloseRel(static_cast<double>(sum.getCoefficient(0).real()), 2.0,
                                coefficientTolerance, "add doubles every coefficient" + suffix);
        Polynomial<T> halved(sum);
        halved.divideByScalar(std::complex<T>(2, 0));
        failed |= checkCloseRel(static_cast<double>(halved.getCoefficient(0).real()), 1.0,
                                coefficientTolerance, "and divideByScalar puts it back" + suffix);

        // Both deprecated butter2ndOrder overloads, the deprecated butter, and the two designers
        // that replaced them. A low-pass passes DC at unit gain, whatever the sample type, which is
        // the one thing that has to survive the narrowing to float.
        const double cutoffHz = 100.0;
        const double sampleRateHz = 1000.0;
        TransferFunction<T> fromAngle(rtb::Filter::butter2ndOrder<T>(std::tan(pi * cutoffHz / sampleRateHz)));
        TransferFunction<T> design(rtb::Filter::butter2ndOrder<T>(cutoffHz, sampleRateHz));
        TransferFunction<T> cascade(rtb::Filter::butter<T>(4, cutoffHz, sampleRateHz));
        SosParameters<T> sections(butter<T>(5, cutoffHz, sampleRateHz));
        SosParameters<T> identicalSections(cascadedButterworthLowPass<T>(2, cutoffHz, sampleRateHz));
        failed |= checkClose(fromAngle.getGainAt(0.0), 0.0, dcTolerance,
                             "butter2ndOrder from a pre-warped angle passes DC" + suffix);
        failed |= checkClose(design.getGainAt(0.0), 0.0, dcTolerance,
                             "butter2ndOrder from a cutoff and a rate passes DC" + suffix);
        failed |= checkClose(cascade.getGainAt(0.0), 0.0, dcTolerance, "and so does butter(4)" + suffix);
        failed |= check(sections.sections.size() == 3 && isStable(sections),
                        "butter designs an odd order as three stable sections" + suffix);
        failed |= check(identicalSections.sections.size() == 2 && isStable(identicalSections),
                        "and cascadedButterworthLowPass designs the two identical ones" + suffix);
        failed |= checkClose(design.getSamplingFrequency(), sampleRateHz, 0.0,
                             "the design carries its sampling frequency" + suffix);
        failed |= check(design.getNumeratorSize() == 3 && design.getDenominatorSize() == 3,
                        "a second-order design has three coefficients each side" + suffix);
        failed |= check(cascade.getDenominatorSize() == 5,
                        "and the two-section cascade has five" + suffix);
        failed |= check(std::abs(design.getPhaseAt(0.0)) < 1e-6,
                        "the phase at DC is zero" + suffix);
        // The DC assertions above cannot catch a wrong design: this transfer function is built so
        // that 1 + a1 + a2 equals b0 + b1 + b2 identically, which makes its DC gain exactly 1 for
        // ANY value of b0. Measured by putting a factor of 1 + 1e-9 on b0 and watching every DC
        // assertion in this case still pass. What pins the shape is the gain at the cutoff, so
        // that is asserted too, and it is the assertion a perturbed coefficient trips.
        failed |= checkClose(design.getGainAt(2.0 * pi * cutoffHz / sampleRateHz), minusThreeDecibels,
                             gainTolerance, "and it is 3.0103 dB down at its own cutoff" + suffix);
        failed |= checkClose(static_cast<double>(design.getDenominatorCoefficient(0).real()), 1.0, coefficientTolerance,
                             "the denominator is normalised to a0 = 1" + suffix);
        failed |= checkCloseRel(static_cast<double>(design.getNumeratorCoefficient(2).real()),
                                static_cast<double>(design.getNumeratorCoefficient(0).real()), coefficientTolerance,
                                "and the numerator is symmetric, b2 = b0" + suffix);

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

        // Filter: both constructors, setTransferFunction, filter, pass, resetState. A constant in
        // gives that constant out once the transient is over.
        DirectFormFilter<T> filter(design);
        DirectFormFilter<T> defaultFilter;
        defaultFilter.setTransferFunction(design);
        const std::vector<T> constantInput(400, static_cast<T>(700));
        const std::vector<T> filtered(filter.pass(constantInput));
        failed |= check(filtered.size() == constantInput.size(), "pass returns one sample per sample" + suffix);
        failed |= checkCloseRel(static_cast<double>(filtered.back()), 700.0, dcTolerance,
                                "a constant 700 comes back out as 700" + suffix);
        defaultFilter.resetState();
        double last{ 0.0 };
        for (std::size_t i = 0; i < constantInput.size(); ++i)
            last = static_cast<double>(defaultFilter.filter(constantInput[i]));
        failed |= checkCloseRel(last, static_cast<double>(filtered.back()), coefficientTolerance,
                                "and sample by sample gives the same answer as pass" + suffix);

        // Types, Biquad and SosFilter: the vocabulary struct, the atom and the cascade for this
        // sample type. The design is a second-order low-pass built by hand from the same cutoff, so
        // that the one thing asserted -- a constant in gives that constant out -- does not depend on
        // a designer that has not been rewritten yet.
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
        failed |= checkCloseRel(static_cast<double>(biquad.filter(static_cast<T>(700))), 700.0, dcTolerance,
                                "a seeded biquad passes a constant 700 straight through" + suffix);
        std::vector<T> biquadBlock(constantInput);
        defaultBiquad.resetState();
        defaultBiquad.process(std::span<const T>(biquadBlock), std::span<T>(biquadBlock));
        failed |= checkCloseRel(static_cast<double>(biquadBlock.back()), 700.0, dcTolerance,
                                "and process gets there too" + suffix);
        failed |= checkClose(std::abs(biquad.getResponseAt(0.0)), 1.0, dcTolerance,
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
        failed |= checkCloseRel(static_cast<double>(sosFilter.filter(static_cast<T>(700))), 700.0, dcTolerance,
                                "a seeded cascade passes a constant 700 straight through" + suffix);
        failed |= check(sosFilter.isLastInputFinite(), "and says its last input was finite" + suffix);
        std::vector<T> cascadeBlock(constantInput);
        defaultSosFilter.resetState();
        defaultSosFilter.process(std::span<T>(cascadeBlock));
        failed |= checkCloseRel(static_cast<double>(cascadeBlock.back()), 700.0, dcTolerance,
                                "and the single-span process gets there too" + suffix);
        const std::vector<T> cascadePassed(defaultSosFilter.pass(constantInput, InitialState::SteadyState));
        failed |= checkCloseRel(static_cast<double>(cascadePassed.front()), 700.0, dcTolerance,
                                "and a steady-state pass is settled from the first sample" + suffix);
        failed |= checkClose(std::abs(sosFilter.getResponseAt(0.0)), 1.0, dcTolerance,
                             "and the cascade response at DC is unity" + suffix);
        const TransferFunction<T> expanded(sosFilter.toTransferFunction());
        failed |= check(expanded.getDenominatorSize() == 5,
                        "and expanding it gives a fourth-order denominator" + suffix);

        // StateSpaceFilter: both filter entry points, the three observers, pass and both resetState
        // overloads. The four-argument one ignores its arguments today; this only asserts that it
        // compiles and leaves a defined state behind, because pinning what it does would be
        // asserting the defect.
        const double stateSpaceCutoffHz = 6.0;
        StateSpaceFilter<T> stateSpace(typename StateSpaceFilter<T>::Parameters{ .cutoffHz = stateSpaceCutoffHz });
        for (std::size_t i = 0; i < 4000; ++i)
            stateSpace.filter(static_cast<T>(700), static_cast<double>(i) / sampleRateHz);
        failed |= checkCloseRel(static_cast<double>(stateSpace.getFilteredValue()), 700.0, dcTolerance,
                                "the state-space filter settles on a constant input" + suffix);
        failed |= checkClose(static_cast<double>(stateSpace.getFilteredFirstDerivative()), 0.0, 1e-3,
                             "with no velocity left" + suffix);
        failed |= checkClose(static_cast<double>(stateSpace.getFilteredSecondDerivative()), 0.0, 1e-3,
                             "and no acceleration" + suffix);
        stateSpace.filterTimeStep(static_cast<T>(700), 1.0 / sampleRateHz);
        failed |= checkCloseRel(static_cast<double>(stateSpace.getFilteredValue()), 700.0, dcTolerance,
                                "filterTimeStep keeps it there" + suffix);
        stateSpace.resetState();
        failed |= checkClose(static_cast<double>(stateSpace.getFilteredValue()), 0.0, 0.0,
                             "resetState clears the value" + suffix);
        stateSpace.resetState(1.0, 2.0, 3.0, 4.0);
        failed |= check(std::isfinite(static_cast<double>(stateSpace.getFilteredValue())),
                        "the four-argument resetState leaves a finite value behind" + suffix);
        const std::vector<T> passed(callDeprecatedPass(stateSpace, constantInput, stateSpaceCutoffHz));
        failed |= check(passed.size() == constantInput.size(),
                        "state-space pass returns one sample per sample" + suffix);

        return failed ? 1 : 0;
    }

    int runInstantiatesForDouble() {
        return runInstantiation<double>("double", 1e-12, 1e-12, 1e-12);
    }

    int runInstantiatesForFloat() {
        // float carries about seven significant digits, so the same assertions hold to about six.
        // Measured worst relative error across this case is 1.7e-7 on MSVC 14.44 and on GCC 11.4,
        // so 1e-5 is roughly sixty times the observed spread rather than a shrug.
        return runInstantiation<float>("float", 1e-5, 1e-5, 1e-5);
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

        // The same four, instantiated for float, because a friend operator<< is a separate
        // specialisation for every sample type and only the one that is called gets compiled.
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
        std::ostringstream floatStream;
        floatStream << floatPolynomial << floatDesign << floatFilter << floatStateSpace << floatSection
                    << floatCascadeParameters << floatBiquad << floatSosFilter;
        const std::string floatText(floatStream.str());
        failed |= check(contains(floatText, "[("), "the float polynomial streams too");
        failed |= check(contains(floatText, "Num: ") && contains(floatText, "Den: "),
                        "and so does the float transfer function");
        failed |= check(contains(floatText, "State"), "and the float filter");
        failed |= check(contains(floatText, "Current value : 0.5"), "and the float state-space filter");
        failed |= check(contains(floatText, "Biquad b0=0.5"), "and the float biquad");
        failed |= check(contains(floatText, "SosFilter over"), "and the float cascade");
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
    concept CanInstantiateBiquadCoefficients = requires { typename BiquadCoefficients<T>; };

    // The free designers carry the same constraint, and a class type-id would not exercise them.
    template <typename T>
    concept CanDesignButterworth = requires { butter<T>(2u, 6.0, 1000.0); };

    static_assert(CanInstantiatePolynomial<double> && CanInstantiatePolynomial<float>);
    static_assert(!CanInstantiatePolynomial<int> && !CanInstantiatePolynomial<unsigned>);
    static_assert(!CanInstantiatePolynomial<std::complex<double>>);
    static_assert(CanInstantiateTransferFunction<double> && !CanInstantiateTransferFunction<int>);
    static_assert(CanInstantiateDirectFormFilter<double> && !CanInstantiateDirectFormFilter<int>);
    static_assert(CanInstantiateStateSpaceFilter<double> && !CanInstantiateStateSpaceFilter<int>);
    static_assert(CanInstantiateBiquad<double> && CanInstantiateBiquad<float> && !CanInstantiateBiquad<int>);
    static_assert(CanInstantiateSosFilter<double> && CanInstantiateSosFilter<float>
                  && !CanInstantiateSosFilter<int>);
    static_assert(CanInstantiateBiquadCoefficients<double> && !CanInstantiateBiquadCoefficients<int>);
    static_assert(CanDesignButterworth<double> && !CanDesignButterworth<int>);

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
        failed |= check(CanInstantiateBiquadCoefficients<double> && !CanInstantiateBiquadCoefficients<int>,
                        "and so does the coefficient struct they share");
        failed |= check(CanDesignButterworth<double> && !CanDesignButterworth<int>,
                        "butter designs for double and rejects int");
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
