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

#include <complex>
#include <cstring>
#include <iostream>
#include <string>
#include <vector>

// Only these two headers to begin with, because three surveyed call sites include only these two
// and still write TransferFunction. Whether Designer.h goes on providing TransferFunction
// transitively is part of what this file checks.
#include "rtb/Filter/Designer.h"
#include "rtb/Filter/Filter.h"

#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/StateSpaceFilter.h"
#include "support/Check.h"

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

        // Polynomial from a vector of complex, which cometa_middleware builds its high-pass from.
        const std::vector<std::complex<double>> complexCoefficients{ 0.9565, -1.9131, 0.9565 };
        rtb::Filter::Polynomial<double> fromComplex(complexCoefficients);
        failed |= check(fromComplex.getSize() == 3,
                        "rtb::Filter::Polynomial<double> takes a vector of complex");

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

        // The enum was public API even though nothing in the survey names it.
        const rtb::Filter::Type lowPass{ rtb::Filter::Type::LowPass };
        failed |= check(lowPass == rtb::filter::Type::LowPass,
                        "rtb::Filter::Type still names the enumerators");
        return failed ? 1 : 0;
    }

    int runOldSpellingsGiveTheSameNumbers() {
        bool failed{ false };

        // The old name and the new name have to be the same entity, not two that happen to agree, so
        // every pair below is asserted at zero tolerance.
        rtb::Filter::TransferFunction<> oldDesign(rtb::Filter::butter<double>(4, cutoffHz, sampleRateHz));
        rtb::filter::TransferFunction<> newDesign(rtb::filter::butter<double>(4, cutoffHz, sampleRateHz));

        rtb::Filter::Filter<double> oldFilter(oldDesign);
        rtb::filter::Filter<double> newFilter(newDesign);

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

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "oldNamespaceStillResolves", &runOldNamespaceStillResolves },
        { "usingNamespaceStillCompiles", &runUsingNamespaceStillCompiles },
        { "oldFreeFunctionsStillResolve", &runOldFreeFunctionsStillResolve },
        { "oldSpellingsGiveTheSameNumbers", &runOldSpellingsGiveTheSameNumbers },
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
