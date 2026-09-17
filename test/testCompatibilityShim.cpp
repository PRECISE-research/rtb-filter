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

// The pre-1.0 spellings, written the way the surveyed consumers write them: rtosim, CEINMS,
// cometa_middleware, three biospine_ws packages, upper_limb_control. Nothing in this file may be
// "tidied" into the new namespace -- the old spelling is the subject.
//
// Deliberately not covered here, because it is not a compile-time question: whether the old spelling
// actually warns. Building this file with the diagnostic on would make the suite noisy without
// asserting anything, so the probe that answers it is a separate target and a separate CTest test,
// compatibilityShim.oldSpellingWarns.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <string>
#include <type_traits>
#include <vector>

// Only these two headers to begin with, because three surveyed call sites include only these two
// and still write TransferFunction. Whether Designer.h goes on providing TransferFunction
// transitively is part of what this file checks.
#include "rtb/Filter/Designer.h"
#include "rtb/Filter/Filter.h"

#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/StateSpaceFilter.h"
#include "support/Check.h"
#include "support/goldens/LegacyCascade.h"

// The old namespace is deprecated on purpose and this translation unit exists to use it, so the
// diagnostic is turned off for the whole of it and turned back on at the foot of the file. Scoped
// with push/pop rather than simply left off, so that the state is restored rather than leaked into
// anything included after it.
#if defined(_MSC_VER)
#pragma warning(push)
#pragma warning(disable : 4996)
#elif defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif

using namespace rtb::test;

namespace {

    constexpr double cutoffHz{ 6.0 };
    constexpr double sampleRateHz{ 1000.0 };

    // Takes the alias, not the class, so that the template argument has to be deduced through it.
    template <typename T>
    T firstSample(rtb::Filter::Filter<T>& filter) {
        return filter.filter(T{ 1 });
    }

    int runOldNamespaceStillResolves() {
        bool failed{ false };

        // Fully qualified, as CEINMS and cometa_middleware write it.
        rtb::Filter::TransferFunction<> designedWithDefaultArgument(
            rtb::Filter::butter2ndOrder<double>(cutoffHz, sampleRateHz));
        rtb::Filter::Filter<double> oldFilter(designedWithDefaultArgument);
        failed |= check(oldFilter.filter(1.0) > 0.0, "rtb::Filter::Filter<double> filters a sample");

        // TransferFunction<>(b, a) and TransferFunction<>(b, a, fs): the two constructors the
        // consumers that paste MATLAB coefficients use, with the default template argument.
        const std::vector<double> numerator{ 0.6998, -1.3995, 0.6998 };
        const std::vector<double> denominator{ 1.0, -1.3073, 0.4918 };
        rtb::Filter::TransferFunction<> twoArgument(numerator, denominator);
        rtb::Filter::TransferFunction<> threeArgument(numerator, denominator, 50.0);
        failed |= check(twoArgument.getSamplingFrequency() == 0.0,
                        "rtb::Filter::TransferFunction<>(b, a) leaves the sampling frequency at zero");
        failed |= checkClose(threeArgument.getSamplingFrequency(), 50.0, 0.0,
                             "rtb::Filter::TransferFunction<>(b, a, fs) keeps the sampling frequency");

        // Polynomial from a vector of complex, which cometa_middleware builds its high-pass from,
        // and then the transfer function it builds out of the pair -- both the polynomial spelling
        // it uses and the coefficient-vector spelling, which has to work for complex vectors too.
        const std::vector<std::complex<double>> complexNumerator{ 0.9565, -1.9131, 0.9565 };
        const std::vector<std::complex<double>> complexDenominator{ 1.0, -1.9112, 0.9150 };
        rtb::Filter::Polynomial<double> fromComplex(complexNumerator);
        rtb::Filter::Polynomial<double> complexDenominatorPolynomial(complexDenominator);
        failed |= check(fromComplex.getSize() == 3,
                        "rtb::Filter::Polynomial<double> takes a vector of complex");
        rtb::Filter::TransferFunction<double> fromComplexPolynomials(fromComplex,
                                                                     complexDenominatorPolynomial, 2000.0);
        rtb::Filter::TransferFunction<double> fromComplexVectors(complexNumerator,
                                                                 complexDenominator, 2000.0);
        failed |= checkClose(fromComplexPolynomials.getSamplingFrequency(), 2000.0, 0.0,
                             "TransferFunction<double>(bPolynomial, aPolynomial, fs) still compiles");
        failed |= checkClose(fromComplexVectors.getNumeratorCoefficient(1).real(),
                             fromComplexPolynomials.getNumeratorCoefficient(1).real(), 0.0,
                             "and TransferFunction<double>(bVector, aVector, fs) gives the same coefficients");
        rtb::Filter::TransferFunction<double> fromComplexVectorsNoRate(complexNumerator, complexDenominator);
        failed |= check(fromComplexVectorsNoRate.getSamplingFrequency() == 0.0,
                        "the two-argument complex-vector spelling leaves the sampling frequency at zero");

        // Default construction and then setTransferFunction: the biospine_ws pattern.
        rtb::Filter::Filter<double> lateInitialised;
        lateInitialised.setTransferFunction(designedWithDefaultArgument);
        failed |= check(lateInitialised.filter(1.0) > 0.0,
                        "default construction then setTransferFunction still works");

        // StateSpaceFilter with the per-sample cutoff, and the observers rtosim reads afterwards.
        rtb::Filter::StateSpaceFilter<double> oldStateSpace;
        oldStateSpace.filter(0.0, 0.0, 8.0);
        oldStateSpace.filter(1.0, 0.01, 8.0);
        failed |= check(oldStateSpace.getFilteredValue() > 0.0,
                        "rtb::Filter::StateSpaceFilter<double>::filter(v, t, f0) advances the state");
        failed |= check(oldStateSpace.getFilteredFirstDerivative() > 0.0,
                        "and getFilteredFirstDerivative reads it back");
        oldStateSpace.resetState();
        failed |= check(oldStateSpace.getFilteredSecondDerivative() == 0.0,
                        "and resetState() clears it");
        return failed ? 1 : 0;
    }

    int runUsingNamespaceStillCompiles() {
        bool failed{ false };

        // Nine surveyed files open the namespace wholesale and then write the names unqualified.
        using namespace rtb::Filter;

        TransferFunction<> designed(butter<double>(2, cutoffHz, sampleRateHz));
        Filter<double> unqualifiedFilter(designed);
        StateSpaceFilter<double> unqualifiedStateSpace;
        Polynomial<double> unqualifiedPolynomial({ 1.0, 2.0 });

        failed |= check(unqualifiedFilter.filter(1.0) > 0.0, "unqualified Filter<double> filters");
        failed |= check(unqualifiedStateSpace.filter(1.0, 0.0, 6.0) == 1.0,
                        "unqualified StateSpaceFilter<double> seeds from its first sample");
        failed |= check(unqualifiedPolynomial.getOrder() == 1,
                        "unqualified Polynomial<double> reports its order");
        failed |= check(designed.getSamplingFrequency() == sampleRateHz,
                        "unqualified butter<double>(2, fc, fs) carries the sampling frequency");

        // butter2ndOrder<double>(fc, fs), unqualified, as cycling-controller writes it.
        TransferFunction<> secondOrder(butter2ndOrder<double>(cutoffHz, sampleRateHz));
        failed |= check(secondOrder.getSamplingFrequency() == sampleRateHz,
                        "unqualified butter2ndOrder<double>(fc, fs) does too");
        return failed ? 1 : 0;
    }

    int runOldFreeFunctionsStillResolve() {
        bool failed{ false };

        rtb::Filter::Polynomial<double> p1({ 1.0, 2.0 });
        rtb::Filter::Polynomial<double> p2({ 1.0, -2.0 });

        // multiply and add are free function templates, so they have to be re-exported by name:
        // argument-dependent lookup on Polynomial finds them in rtb::filter, never in rtb::Filter.
        const rtb::Filter::Polynomial<double> product(rtb::Filter::multiply<double>(p1, p2));
        const rtb::Filter::Polynomial<double> sum(rtb::Filter::add<double>(p1, p2));

        failed |= checkClose(product.getCoefficient(2).real(), -4.0, 0.0,
                             "rtb::Filter::multiply<double> convolves the coefficients");
        failed |= checkClose(sum.getCoefficient(0).real(), 2.0, 0.0,
                             "rtb::Filter::add<double> adds them");

        // A braced initialiser list where a Polynomial is expected: the pre-1.0 demo's scalar
        // multiply, and its complex counterpart. Polynomial's VECTOR constructors are explicit now,
        // and these spellings depend on the initializer-list ones staying implicit.
        const rtb::Filter::Polynomial<double> doubled(rtb::Filter::multiply<double>(p1, { 2.0 }));
        const rtb::Filter::Polynomial<double> rotated(
            rtb::Filter::multiply<double>(p1, { std::complex<double>(2.0, 2.0) }));
        failed |= checkClose(doubled.getCoefficient(1).real(), 4.0, 0.0,
                             "multiply<double>(p, { 2 }) still scales the coefficients");
        failed |= checkClose(rotated.getCoefficient(1).imag(), 4.0, 0.0,
                             "and multiply<double>(p, { Complex(2, 2) }) still rotates them");

        // TransferFunction<double>({ { 1, 2 } }, p): a braced list on one side and a Polynomial on
        // the other, which is the demo's (1 + 2i)/p2. The coefficient-vector constructors must not
        // make this ambiguous.
        const rtb::Filter::TransferFunction<double> fromBracedNumerator({ { 1.0, 2.0 } }, p1);
        failed |= checkClose(fromBracedNumerator.getNumeratorCoefficient(0).imag(), 2.0, 0.0,
                             "TransferFunction<double>({ { 1, 2 } }, p) keeps the imaginary part");

        // The enum was public API even though nothing in the survey names it. It has no
        // counterpart in rtb::filter: it moved into the deprecated namespace whole when butter
        // stopped returning a transfer function, because Response in Types.h does its job and has
        // a fourth case.
        //
        // What is asserted is the UNDERLYING VALUES, not that the enumerators differ from each
        // other. A consumer that wrote one of these to a configuration file or a database column
        // reads back an integer, so reordering the three would break it silently; comparing the
        // enumerators against each other could not fail for any spelling of the enum.
        failed |= check(static_cast<int>(rtb::Filter::Type::LowPass) == 0,
                        "rtb::Filter::Type::LowPass is still 0");
        failed |= check(static_cast<int>(rtb::Filter::Type::HighPass) == 1,
                        "HighPass is still 1");
        failed |= check(static_cast<int>(rtb::Filter::Type::BandPass) == 2,
                        "and BandPass is still 2");
        return failed ? 1 : 0;
    }

    int runOldSpellingsGiveTheSameNumbers() {
        bool failed{ false };

        // The old name and the new name have to be the same entity, not two that happen to agree, so
        // every pair below is asserted at zero tolerance.
        // rtb::Filter::butter and rtb::filter::butter are deliberately NOT the same filter any
        // more -- the new one is a true 4th-order Butterworth -- so the pair asserted here is the
        // deprecated spelling against the implementation it forwards to, which must stay one
        // entity. oldButterMatchesLegacyCascadeGoldens is what pins the numbers themselves.
        rtb::Filter::TransferFunction<> oldDesign(rtb::Filter::butter<double>(4, cutoffHz, sampleRateHz));
        rtb::filter::TransferFunction<> newDesign(
            rtb::filter::detail::legacyExpandedCascade<double>(4, cutoffHz, sampleRateHz));

        rtb::Filter::Filter<double> oldFilter(oldDesign);
        rtb::filter::DirectFormFilter<double> newFilter(newDesign);

        for (int i{ 0 }; i < 8; ++i) {
            const double sample{ (i == 0) ? 0.0 : 1.0 };
            const double oldValue{ oldFilter.filter(sample) };
            const double newValue{ newFilter.filter(sample) };
            failed |= checkClose(oldValue, newValue, 0.0,
                                 "old and new spellings filter sample " + std::to_string(i) + " identically");
        }

        rtb::Filter::StateSpaceFilter<double> oldStateSpace;
        rtb::filter::StateSpaceFilter<double> newStateSpace;
        double time{ 0.0 };
        for (int i{ 0 }; i < 4; ++i) {
            const double sample{ (i == 0) ? 0.0 : 1.0 };
            failed |= checkClose(oldStateSpace.filter(sample, time, 8.0),
                                 newStateSpace.filter(sample, time, 8.0), 0.0,
                                 "old and new state-space spellings agree at step " + std::to_string(i));
            time += 0.01;
        }
        failed |= checkClose(oldStateSpace.getFilteredFirstDerivative(),
                             newStateSpace.getFilteredFirstDerivative(), 0.0,
                             "and so do their first derivatives");
        return failed ? 1 : 0;
    }

    // rtb::Filter::Filter is no longer a class but an alias template for rtb::filter::DirectFormFilter,
    // and an alias template is not a class name in every context. The forms below are the ones the
    // survey shows, written out so that a restriction that does apply is a compile error here rather
    // than in somebody's build.
    int runOldClassAliasStillResolves() {
        bool failed{ false };

        rtb::Filter::TransferFunction<> design(rtb::Filter::butter2ndOrder<double>(cutoffHz, sampleRateHz));

        // Construction from a TransferFunction (cometa_middleware) and the alias with its default
        // argument, which is the class's default argument and not a second copy of it.
        rtb::Filter::Filter<double> fromDesign(design);
        rtb::Filter::Filter<> fromDefaultArgument(design);
        failed |= checkClose(fromDesign.filter(1.0), fromDefaultArgument.filter(1.0), 0.0,
                             "rtb::Filter::Filter<double> and rtb::Filter::Filter<> are the same type");

        // Default construction and then setTransferFunction (biospine_ws).
        rtb::Filter::Filter<double> lateInitialised;
        lateInitialised.setTransferFunction(design);
        failed |= check(lateInitialised.filter(1.0) > 0.0,
                        "the alias default-constructs and takes a transfer function afterwards");

        // A vector of them, and push_back of a temporary, which is how cometa_middleware builds one
        // filter per EMG channel. A type that cannot be a template argument would fail here.
        std::vector<rtb::Filter::Filter<double>> perChannel;
        perChannel.push_back(rtb::Filter::Filter<double>(design));
        perChannel.emplace_back(design);
        failed |= check(perChannel.size() == 2, "std::vector<rtb::Filter::Filter<double>> holds them");
        failed |= checkClose(perChannel.at(0).filter(1.0), perChannel.at(1).filter(1.0), 0.0,
                             "and a pushed temporary filters the same as an emplaced one");

        // The alias names exactly the renamed class, not a distinct type that behaves like it.
        static_assert(std::is_same_v<rtb::Filter::Filter<double>, rtb::filter::DirectFormFilter<double>>);
        static_assert(std::is_same_v<rtb::Filter::Filter<>, rtb::filter::DirectFormFilter<double>>);
        failed |= check(std::is_same_v<rtb::Filter::Filter<double>, rtb::filter::DirectFormFilter<double>>,
                        "rtb::Filter::Filter<double> is rtb::filter::DirectFormFilter<double>");

        // Deduced through the alias in a function parameter, which is how the pre-1.0 demo's
        // stepResponse helper is written.
        failed |= check(firstSample(fromDesign) > 0.0, "and it deduces as a function parameter");
        return failed ? 1 : 0;
    }

    // The members that were renamed rather than moved. Each old name is asserted against the new one
    // at zero tolerance, because a forwarder that computed something slightly different would be a
    // silent numerical change in code that never asked to be changed.
    int runDeprecatedMembersStillForward() {
        bool failed{ false };

        rtb::filter::Polynomial<double> polynomial({ 3.0, -2.0, 5.0 });
        const std::complex<double> point(0.0, 1.0);
        const std::complex<double> fromOldName{ polynomial.solveFor(point) };
        const std::complex<double> fromNewName{ polynomial.evaluateAt(point) };
        failed |= checkClose(fromOldName.real(), fromNewName.real(), 0.0,
                             "Polynomial::solveFor forwards to evaluateAt, real part");
        failed |= checkClose(fromOldName.imag(), fromNewName.imag(), 0.0,
                             "and imaginary part");

        rtb::filter::TransferFunction<> design(rtb::Filter::butter2ndOrder<double>(cutoffHz, sampleRateHz));
        for (unsigned i{ 0 }; i < 3; ++i) {
            const std::string index{ std::to_string(i) };
            failed |= checkClose(design.b(i).real(), design.getNumeratorCoefficient(i).real(), 0.0,
                                 "TransferFunction::b(" + index + ") forwards to getNumeratorCoefficient");
            failed |= checkClose(design.a(i).real(), design.getDenominatorCoefficient(i).real(), 0.0,
                                 "TransferFunction::a(" + index + ") forwards to getDenominatorCoefficient");
        }

        // getOrder, getSize, getCoefficient, getSamplingFrequency and the getFiltered* observers
        // gained const and [[nodiscard]] and kept their names, so a const object must be able to
        // answer all of them. A non-const accessor would not compile here.
        const rtb::filter::Polynomial<double> constantPolynomial(polynomial);
        const rtb::filter::TransferFunction<> constantDesign(design);
        failed |= check(constantPolynomial.getOrder() == 2 && constantPolynomial.getSize() == 3,
                        "a const Polynomial still reports its order and size");
        failed |= checkClose(constantPolynomial.getCoefficient(0).real(), 3.0, 0.0,
                             "and its coefficients");
        failed |= check(constantDesign.getNumeratorSize() == 3 && constantDesign.getDenominatorSize() == 3,
                        "a const TransferFunction still reports its polynomial sizes");
        failed |= checkClose(constantDesign.getSamplingFrequency(), sampleRateHz, 0.0,
                             "and its sampling frequency");

        rtb::filter::StateSpaceFilter<double> stateSpace;
        stateSpace.filter(0.0, 0.0, 8.0);
        stateSpace.filter(1.0, 0.01, 8.0);
        const rtb::filter::StateSpaceFilter<double>& constantStateSpace{ stateSpace };
        failed |= checkClose(constantStateSpace.getFilteredValue(), stateSpace.getFilteredValue(), 0.0,
                             "and a const StateSpaceFilter still reports its filtered value");
        return failed ? 1 : 0;
    }

    // butter is the one entry point whose MEANING changed: rtb::filter::butter is now a true
    // Nth-order Butterworth, and the pre-1.0 cascade of identical sections survives only as this
    // deprecated overload. So the old spelling is pinned against an oracle that is not this
    // library -- tools/goldens/legacyCascade.py replicates the pre-1.0 arithmetic operation for
    // operation in Python -- and at ZERO tolerance, because "bit-identical to what it returned
    // before" is the whole of the promise being kept here.
    int runOldButterMatchesLegacyCascadeGoldens() {
        bool failed{ false };
        std::size_t compared{ 0 };
        for (const goldens::LegacyCascade& golden : goldens::legacyCascades) {
            const rtb::Filter::TransferFunction<> design(
                rtb::Filter::butter<double>(static_cast<unsigned>(golden.order), golden.cutoffHz,
                                            golden.sampleRateHz));
            const std::string label = " for butter(" + std::to_string(golden.order) + ", "
                                    + std::to_string(static_cast<int>(golden.cutoffHz)) + ", "
                                    + std::to_string(static_cast<int>(golden.sampleRateHz)) + ")";
            failed |= check(design.getNumeratorSize() == golden.coefficientCount
                                && design.getDenominatorSize() == golden.coefficientCount,
                            "the expanded polynomials are " + std::to_string(golden.coefficientCount)
                                + " coefficients long" + label);
            if (design.getNumeratorSize() != golden.coefficientCount
                || design.getDenominatorSize() != golden.coefficientCount)
                continue;
            ++compared;
            double worstNumerator{ 0.0 };
            double worstDenominator{ 0.0 };
            for (std::size_t i = 0; i < golden.coefficientCount; ++i) {
                worstNumerator = std::max(
                    worstNumerator,
                    std::abs(design.getNumeratorCoefficient(static_cast<unsigned>(i)).real() - golden.numerator[i]));
                worstDenominator = std::max(
                    worstDenominator,
                    std::abs(design.getDenominatorCoefficient(static_cast<unsigned>(i)).real() - golden.denominator[i]));
            }
            failed |= checkClose(worstNumerator, 0.0, 0.0,
                                 "every numerator coefficient is element-wise identical" + label);
            failed |= checkClose(worstDenominator, 0.0, 0.0, "and every denominator coefficient too" + label);
        }
        failed |= check(compared == goldens::legacyCascadeCount,
                        "all twenty-four golden cascades were compared, not none");

        // float has to go on compiling, which it did not before 1.0: the narrowing is explicit now.
        const rtb::Filter::TransferFunction<float> single(rtb::Filter::butter<float>(4, 6.0f, 1000.0f));
        failed |= check(single.getDenominatorSize() == 5, "and butter<float> still designs a cascade");

        // The new spelling is a DIFFERENT filter, and this is the number that says so: four
        // identical sections are 4 * -3.0103 dB down at the cutoff where a true 8th-order
        // Butterworth is -3.0103 dB down. If these two ever agreed, one of them would be wrong.
        const rtb::filter::SosParameters<> trueEighthOrder(rtb::filter::butter<double>(8, cutoffHz, sampleRateHz));
        const rtb::filter::SosParameters<> oldCascade(
            rtb::filter::cascadedButterworthLowPass<double>(4, cutoffHz, sampleRateHz));
        failed |= check(trueEighthOrder.sections.size() == 4 && oldCascade.sections.size() == 4,
                        "both designs are four sections, so the difference is not the section count");
        failed |= check(trueEighthOrder.sections.front().a1 != oldCascade.sections.front().a1,
                        "but they are not the same filter, which is what the deprecation message says");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "oldNamespaceStillResolves", &runOldNamespaceStillResolves },
        { "usingNamespaceStillCompiles", &runUsingNamespaceStillCompiles },
        { "oldFreeFunctionsStillResolve", &runOldFreeFunctionsStillResolve },
        { "oldSpellingsGiveTheSameNumbers", &runOldSpellingsGiveTheSameNumbers },
        { "oldClassAliasStillResolves", &runOldClassAliasStillResolves },
        { "deprecatedMembersStillForward", &runDeprecatedMembersStillForward },
        { "oldButterMatchesLegacyCascadeGoldens", &runOldButterMatchesLegacyCascadeGoldens },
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
