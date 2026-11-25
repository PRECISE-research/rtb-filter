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

// The pre-1.0 spellings, as the surveyed consumers write them: nothing here may be "tidied" into
// the new namespace. Whether it warns is a separate target, compatibilityShim.oldSpellingWarns.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <string>
#include <type_traits>
#include <vector>

// Only these two, because three surveyed call sites include only these and write TransferFunction.
#include "rtb/Filter/Designer.h"
#include "rtb/Filter/Filter.h"

#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/StateSpaceFilter.h"
#include "support/Check.h"
#include "support/goldens/LegacyCascade.h"

// This unit exists to use the deprecated namespace; push/pop so the state is not leaked onwards.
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

        rtb::Filter::TransferFunction<> designedWithDefaultArgument(
            rtb::Filter::butter2ndOrder<double>(cutoffHz, sampleRateHz));
        rtb::Filter::Filter<double> oldFilter(designedWithDefaultArgument);
        failed |= check(oldFilter.filter(1.0) > 0.0, "rtb::Filter::Filter<double> filters a sample");

        const std::vector<double> numerator{ 0.6998, -1.3995, 0.6998 };
        const std::vector<double> denominator{ 1.0, -1.3073, 0.4918 };
        rtb::Filter::TransferFunction<> twoArgument(numerator, denominator);
        rtb::Filter::TransferFunction<> threeArgument(numerator, denominator, 50.0);
        failed |= check(twoArgument.getSamplingFrequency() == 0.0,
                        "rtb::Filter::TransferFunction<>(b, a) leaves the sampling frequency at zero");
        failed |= checkClose(threeArgument.getSamplingFrequency(), 50.0, 0.0,
                             "rtb::Filter::TransferFunction<>(b, a, fs) keeps the sampling frequency");

        // Polynomial from a vector of complex, which cometa_middleware builds its high-pass from.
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

        rtb::Filter::Filter<double> lateInitialised;
        lateInitialised.setTransferFunction(designedWithDefaultArgument);
        failed |= check(lateInitialised.filter(1.0) > 0.0,
                        "default construction then setTransferFunction still works");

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

        TransferFunction<> secondOrder(butter2ndOrder<double>(cutoffHz, sampleRateHz));
        failed |= check(secondOrder.getSamplingFrequency() == sampleRateHz,
                        "unqualified butter2ndOrder<double>(fc, fs) does too");
        return failed ? 1 : 0;
    }

    int runOldFreeFunctionsStillResolve() {
        bool failed{ false };

        rtb::Filter::Polynomial<double> p1({ 1.0, 2.0 });
        rtb::Filter::Polynomial<double> p2({ 1.0, -2.0 });

        // Free function templates need re-exporting by name: ADL finds them in rtb::filter only.
        const rtb::Filter::Polynomial<double> product(rtb::Filter::multiply<double>(p1, p2));
        const rtb::Filter::Polynomial<double> sum(rtb::Filter::add<double>(p1, p2));

        failed |= checkClose(product.getCoefficient(2).real(), -4.0, 0.0,
                             "rtb::Filter::multiply<double> convolves the coefficients");
        failed |= checkClose(sum.getCoefficient(0).real(), 2.0, 0.0,
                             "rtb::Filter::add<double> adds them");

        // Polynomial's VECTOR constructors are explicit now; these need the list ones implicit.
        const rtb::Filter::Polynomial<double> doubled(rtb::Filter::multiply<double>(p1, { 2.0 }));
        const rtb::Filter::Polynomial<double> rotated(
            rtb::Filter::multiply<double>(p1, { std::complex<double>(2.0, 2.0) }));
        failed |= checkClose(doubled.getCoefficient(1).real(), 4.0, 0.0,
                             "multiply<double>(p, { 2 }) still scales the coefficients");
        failed |= checkClose(rotated.getCoefficient(1).imag(), 4.0, 0.0,
                             "and multiply<double>(p, { Complex(2, 2) }) still rotates them");

        // The coefficient-vector constructors must not make this spelling ambiguous.
        const rtb::Filter::TransferFunction<double> fromBracedNumerator({ { 1.0, 2.0 } }, p1);
        failed |= checkClose(fromBracedNumerator.getNumeratorCoefficient(0).imag(), 2.0, 0.0,
                             "TransferFunction<double>({ { 1, 2 } }, p) keeps the imaginary part");

        // The UNDERLYING VALUES, because a consumer that wrote one to a configuration file reads
        // back an integer: comparing the enumerators against each other could not fail.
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

        // Zero tolerance, because each pair has to be one entity and not two that agree. The two
        // butters differ now, so the deprecated spelling is paired with what it forwards to.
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

    // rtb::Filter::Filter is now an alias template, and an alias template is not a class name in
    // every context; the forms below are the ones the survey shows.
    int runOldClassAliasStillResolves() {
        bool failed{ false };

        rtb::Filter::TransferFunction<> design(rtb::Filter::butter2ndOrder<double>(cutoffHz, sampleRateHz));

        // The alias's default argument is the class's, not a second copy of it.
        rtb::Filter::Filter<double> fromDesign(design);
        rtb::Filter::Filter<> fromDefaultArgument(design);
        failed |= checkClose(fromDesign.filter(1.0), fromDefaultArgument.filter(1.0), 0.0,
                             "rtb::Filter::Filter<double> and rtb::Filter::Filter<> are the same type");

        rtb::Filter::Filter<double> lateInitialised;
        lateInitialised.setTransferFunction(design);
        failed |= check(lateInitialised.filter(1.0) > 0.0,
                        "the alias default-constructs and takes a transfer function afterwards");

        // A type that cannot be a template argument would fail here.
        std::vector<rtb::Filter::Filter<double>> perChannel;
        perChannel.push_back(rtb::Filter::Filter<double>(design));
        perChannel.emplace_back(design);
        failed |= check(perChannel.size() == 2, "std::vector<rtb::Filter::Filter<double>> holds them");
        failed |= checkClose(perChannel.at(0).filter(1.0), perChannel.at(1).filter(1.0), 0.0,
                             "and a pushed temporary filters the same as an emplaced one");

        static_assert(std::is_same_v<rtb::Filter::Filter<double>, rtb::filter::DirectFormFilter<double>>);
        static_assert(std::is_same_v<rtb::Filter::Filter<>, rtb::filter::DirectFormFilter<double>>);
        failed |= check(std::is_same_v<rtb::Filter::Filter<double>, rtb::filter::DirectFormFilter<double>>,
                        "rtb::Filter::Filter<double> is rtb::filter::DirectFormFilter<double>");

        // Deduced through the alias in a function parameter, as the pre-1.0 demo writes it.
        failed |= check(firstSample(fromDesign) > 0.0, "and it deduces as a function parameter");
        return failed ? 1 : 0;
    }

    // Zero tolerance: a forwarder computing something else would be a silent numerical change.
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

        // These observers gained const and kept their names, so a non-const one fails to compile.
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

    // butter is the one entry point whose MEANING changed, so the old spelling is pinned against
    // tools/goldens/legacyCascade.py at ZERO tolerance: bit-identical is the whole promise.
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

        // Four identical sections are 4 * -3.0103 dB down where a true 8th-order one is -3.0103.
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
