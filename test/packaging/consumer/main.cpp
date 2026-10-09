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

// A consumer of the PACKAGE, so everything it uses has to have survived being installed and
// exported. No test harness: test/support is not installed.

#include <cmath>
#include <complex>
#include <iostream>
#include <string>
#include <vector>

#include "rtb/Filter/All.h"

// The pre-1.0 include paths. Filter.h is the one All.h leaves out, being the compatibility header.
#include "rtb/Filter/Designer.h"
#include "rtb/Filter/Filter.h"
#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/StateSpaceFilter.h"
#include "rtb/Filter/TransferFunction.h"

// The deprecation diagnostic is left on, but nothing here is fatal and nothing here proves the
// shim warns; test/cases/compatibilityShim.cmake does that.

namespace {

    bool failed{ false };

    void check(bool condition, const std::string& what) {
        std::cout << "\t" << what << (condition ? " (PASS)" : " (FAIL)") << std::endl;
        if (!condition)
            failed = true;
    }

    void checkClose(double got, double want, double tolerance, const std::string& what) {
        const double error = std::abs(got - want);
        check(error <= tolerance, what + " got=" + std::to_string(got) + " want=" + std::to_string(want)
                                      + " |error|=" + std::to_string(error));
    }

    void useTheCurrentApi() {
        const rtb::filter::SosParameters<double> design(rtb::filter::butter<double>(4, 6.0, 1000.0));
        check(design.sections.size() == 2, "butter(4, 6, 1000) is two second-order sections");
        check(design.sampleRateHz == 1000.0, "and carries its sample rate");

        rtb::filter::SosFilter<double> lowPass(design);

        // 1e-12 is far tighter than a wrong cascade and far looser than the measured 1e-16.
        checkClose(std::abs(lowPass.getResponseAt(0.0)), 1.0, 1e-12, "the DC gain is one");

        // Not a numerical assertion: only that the sample loop runs and climbs from rest.
        double previous{ 0.0 };
        bool increasing{ true };
        bool finite{ true };
        for (int i = 0; i < 10; ++i) {
            const double y{ lowPass.filter(1.0) };
            finite = finite && std::isfinite(y);
            increasing = increasing && (y > previous) && (y < 1.0);
            previous = y;
        }
        check(finite, "ten filtered samples are finite");
        check(increasing, "and rise from zero towards the step without overshooting it");
        check(lowPass.isLastInputFinite(), "and the filter says its last input was finite");

        std::cout << "\tten samples of a unit step end at " << previous << std::endl;
    }

    // One use of every pre-1.0 spelling 1.x promises to keep compiling; the point is the compile.
    void useEveryDeprecatedSpelling() {
        rtb::Filter::Filter<double> oldFilter;
        oldFilter.setTransferFunction(rtb::Filter::butter2ndOrder<double>(6.0, 1000.0));
        check(std::isfinite(oldFilter.filter(1.0)), "rtb::Filter::Filter<double> still filters");

        const rtb::Filter::TransferFunction<double> oldCascade(rtb::Filter::butter<double>(4, 6.0, 1000.0));
        const rtb::Filter::TransferFunction<> oldSecondOrder(rtb::Filter::butter2ndOrder<double>(6.0, 1000.0));
        const rtb::Filter::TransferFunction<> oldPrewarped(rtb::Filter::butter2ndOrder<double>(0.0188918));
        check(oldCascade.getNumeratorSize() == 5, "the deprecated butter still expands the cascade");
        check(oldSecondOrder.getNumeratorSize() == 3 && oldPrewarped.getNumeratorSize() == 3,
              "and both butter2ndOrder overloads still return a biquad");

        check(std::isfinite(oldSecondOrder.b(0).real()) && std::isfinite(oldSecondOrder.a(0).real()),
              "TransferFunction::b(i) and a(i) still read coefficients");

        const std::vector<double> numerator{ 0.6998, -1.3995, 0.6998 };
        const std::vector<double> denominator{ 1.0, -1.3073, 0.4918 };
        const rtb::Filter::TransferFunction<> pasted(numerator, denominator);
        const rtb::Filter::TransferFunction<> pastedWithRate(numerator, denominator, 50.0);
        const std::vector<std::complex<double>> complexNumerator{ 0.9565, -1.9131, 0.9565 };
        rtb::Filter::Polynomial<double> fromComplex(complexNumerator);
        check(pasted.getSamplingFrequency() == 0.0 && pastedWithRate.getSamplingFrequency() == 50.0,
              "both TransferFunction<> coefficient constructors still compile");
        check(std::isfinite(fromComplex.solveFor(std::complex<double>(0.0, 1.0)).real()),
              "Polynomial from complex coefficients, and solveFor, still compile");

        const rtb::Filter::Polynomial<double> doubled(rtb::Filter::multiply(fromComplex, { 2.0 }));
        const rtb::Filter::Polynomial<double> summed(rtb::Filter::add(fromComplex, fromComplex));
        check(doubled.getSize() == 3 && summed.getSize() == 3, "multiply and add still resolve");

        const rtb::Filter::Type oldType{ rtb::Filter::Type::LowPass };
        check(oldType == rtb::Filter::Type::LowPass, "the pre-1.0 Type enum still exists");

        rtb::Filter::StateSpaceFilter<double> stateSpace;
        stateSpace.filter(0.0, 0.0, 8.0);
        stateSpace.filter(1.0, 0.01, 8.0);
        check(std::isfinite(stateSpace.getFilteredValue())
                  && std::isfinite(stateSpace.getFilteredFirstDerivative())
                  && std::isfinite(stateSpace.getFilteredSecondDerivative()),
              "StateSpaceFilter::filter(value, time, cutoff) and the observers still compile");
        stateSpace.resetState();
        const std::vector<double> passed(stateSpace.pass(std::vector<double>(10, 1.0), 6.0));
        check(passed.size() == 10, "and so does the 1 ms pass()");
    }

    // Nine surveyed files open the old namespace wholesale and qualify nothing.
    void useTheOpenNamespace() {
        using namespace rtb::Filter;
        Filter<double> unqualified(butter2ndOrder<double>(6.0, 1000.0));
        TransferFunction<> alsoUnqualified(butter<double>(2, 6.0, 1000.0));
        StateSpaceFilter<double> stateSpace;
        check(std::isfinite(unqualified.filter(1.0)) && alsoUnqualified.getNumeratorSize() == 3
                  && std::isfinite(stateSpace.filter(1.0, 0.0, 6.0)),
              "\"using namespace rtb::Filter;\" still brings in the old names unqualified");
    }

    // An option that silently did nothing would be worse than not having one.
    void checkTheMathDefinesOption() {
#if defined(_USE_MATH_DEFINES)
        const bool reached{ true };
#else
        const bool reached{ false };
#endif
        const bool expected{ CONSUMER_EXPECTS_USE_MATH_DEFINES != 0 };
        check(reached == expected,
              std::string("_USE_MATH_DEFINES ") + (expected ? "reaches" : "does not reach")
                  + " this translation unit");
    }

    // The library's own suite compares the header against PROJECT_VERSION; this against what a
    // consumer was told through the package.
    void checkTheReportedVersion() {
        const std::string fromCMake(CONSUMER_PACKAGE_VERSION);
        check(!fromCMake.empty(), "CMake reported a version for the package");
        check(fromCMake == std::string(RTB_FILTER_VERSION_STRING),
              "the version CMake reported, " + fromCMake + ", is the headers' "
                  + std::string(rtb::filter::versionString));
    }
}// namespace

int main() {
    std::cout << "consuming rtb::Filter by " << CONSUMER_MODE << std::endl;
    useTheCurrentApi();
    useEveryDeprecatedSpelling();
    useTheOpenNamespace();
    checkTheMathDefinesOption();
    checkTheReportedVersion();
    return failed ? 1 : 0;
}
