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

// A consumer of the PACKAGE, not of the source tree: it is compiled by a separate CMake project
// against whatever find_package, add_subdirectory or FetchContent handed it, so everything it uses
// has to have survived being installed and exported. It deliberately includes no test harness --
// test/support is not installed, and a consumer that needed it would not be a consumer.
//
// What it is here to catch is the class of defect the library's own suite cannot see, because the
// library's own suite compiles against the source directory with the whole of lib/ on the include
// path: a header missing from the install list, an include of a sibling that resolved only because
// the build tree is flat, a compile definition or a language standard that did not make it into the
// exported target, a .tpp that was never installed beside its header.

#include <cmath>
#include <complex>
#include <iostream>
#include <string>
#include <vector>

// The umbrella, which is the whole public API in one line.
#include "rtb/Filter/All.h"

// The five pre-1.0 include paths, all still written by surveyed consumers and all still resolving.
// Filter.h is the one All.h leaves out, because it is the compatibility header.
#include "rtb/Filter/Designer.h"
#include "rtb/Filter/Filter.h"
#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/StateSpaceFilter.h"
#include "rtb/Filter/TransferFunction.h"

// The pre-1.0 spellings below are deprecated on purpose and the diagnostic is left on, because a
// consumer build is exactly where the migration message belongs. What that costs, measured: GCC
// 11.4 reports -Wdeprecated-declarations by default, and MSVC 19.44 says nothing, because C4996 is
// a level 3 warning and this project sets no /W flag. Neither is fatal here -- nothing adds -Werror
// or /WX -- and neither is what proves the shim warns; test/cases/compatibilityShim.cmake builds a
// probe with warnings on and fails unless the compiler names the deprecation.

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

    // The new API: design a true 4th-order Butterworth and run a constant through it.
    void useTheCurrentApi() {
        const rtb::filter::SosParameters<double> design(rtb::filter::butter<double>(4, 6.0, 1000.0));
        check(design.sections.size() == 2, "butter(4, 6, 1000) is two second-order sections");
        check(design.sampleRateHz == 1000.0, "and carries its sample rate");

        rtb::filter::SosFilter<double> lowPass(design);

        // The DC gain, from the response at z = 1. A cascade whose sections were normalised wrongly
        // -- or one assembled from a header that did not survive the install -- lands somewhere
        // else; 1e-12 is far tighter than any such mistake and far looser than the 1e-16 the
        // arithmetic actually achieves.
        checkClose(std::abs(lowPass.getResponseAt(0.0)), 1.0, 1e-12, "the DC gain is one");

        // Ten samples of a step. Not a numerical assertion -- a 6 Hz filter at 1 kHz is nowhere
        // near settled after ten samples, and pinning the value here would duplicate the library's
        // own tests against an oracle this project does not have. What it asserts is that the
        // sample loop runs, stays finite, and climbs towards the step from rest.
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

    // One use of every pre-1.0 spelling that 1.x promises to keep compiling. The point is the
    // compile: if any of this stops resolving, a surveyed consumer stops building.
    void useEveryDeprecatedSpelling() {
        // The class-template alias, default-constructed and given its design later, which is how
        // every biospine package writes it.
        rtb::Filter::Filter<double> oldFilter;
        oldFilter.setTransferFunction(rtb::Filter::butter2ndOrder<double>(6.0, 1000.0));
        check(std::isfinite(oldFilter.filter(1.0)), "rtb::Filter::Filter<double> still filters");

        // The deprecated designers: the order-N cascade, the two-argument second order and the
        // one-argument pre-warped overload.
        const rtb::Filter::TransferFunction<double> oldCascade(rtb::Filter::butter<double>(4, 6.0, 1000.0));
        const rtb::Filter::TransferFunction<> oldSecondOrder(rtb::Filter::butter2ndOrder<double>(6.0, 1000.0));
        const rtb::Filter::TransferFunction<> oldPrewarped(rtb::Filter::butter2ndOrder<double>(0.0188918));
        check(oldCascade.getNumeratorSize() == 5, "the deprecated butter still expands the cascade");
        check(oldSecondOrder.getNumeratorSize() == 3 && oldPrewarped.getNumeratorSize() == 3,
              "and both butter2ndOrder overloads still return a biquad");

        // The deprecated member spellings.
        check(std::isfinite(oldSecondOrder.b(0).real()) && std::isfinite(oldSecondOrder.a(0).real()),
              "TransferFunction::b(i) and a(i) still read coefficients");

        // TransferFunction from hand-pasted MATLAB coefficients, two-argument and three-argument,
        // and a Polynomial built from a vector of complex, which cometa_middleware does.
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

        // The free functions, which nine surveyed files reach through "using namespace rtb::Filter".
        const rtb::Filter::Polynomial<double> doubled(rtb::Filter::multiply(fromComplex, { 2.0 }));
        const rtb::Filter::Polynomial<double> summed(rtb::Filter::add(fromComplex, fromComplex));
        check(doubled.getSize() == 3 && summed.getSize() == 3, "multiply and add still resolve");

        // The pre-1.0 designer enum, which nothing ever used and which was public anyway.
        const rtb::Filter::Type oldType{ rtb::Filter::Type::LowPass };
        check(oldType == rtb::Filter::Type::LowPass, "the pre-1.0 Type enum still exists");

        // The state-space filter with its per-sample cutoff and the hard-coded 1 ms pass(), plus
        // the three observers rtosim reads after every sample.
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

    // The unqualified spelling: nine surveyed files open the old namespace wholesale and then call
    // butter and name Filter<double> with no qualification at all.
    void useTheOpenNamespace() {
        using namespace rtb::Filter;
        Filter<double> unqualified(butter2ndOrder<double>(6.0, 1000.0));
        TransferFunction<> alsoUnqualified(butter<double>(2, 6.0, 1000.0));
        StateSpaceFilter<double> stateSpace;
        check(std::isfinite(unqualified.filter(1.0)) && alsoUnqualified.getNumeratorSize() == 3
                  && std::isfinite(stateSpace.filter(1.0, 0.0, 6.0)),
              "\"using namespace rtb::Filter;\" still brings in the old names unqualified");
    }

    // _USE_MATH_DEFINES is a compile definition on the exported target while
    // FILTER_DEFINE_USE_MATH_DEFINES is on, and nothing at all when it is off. The library stopped
    // needing it at 1.0 -- it takes its constants from <numbers> -- so the only thing keeping it is
    // the consumer translation units that were getting M_PI out of the <cmath> we include for them.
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

    // The version the headers carry has to be the version CMake published, or find_package(Filter
    // 1.0) and #if RTB_FILTER_VERSION would be answering from different numbers. The library's own
    // suite compares the header against PROJECT_VERSION; this compares it against what a consumer
    // was told through the package.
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
