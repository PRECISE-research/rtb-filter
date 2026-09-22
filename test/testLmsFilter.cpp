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

// The transversal LMS / NLMS noise canceller.
//
// The oracle for the two identification cases is SYSTEM IDENTIFICATION, not a residual: the golden
// pair is d = h * u for a committed 4-tap h and a fixed-seed reference, so a converged canceller
// has to produce h itself, tap by tap. A small residual is easy to reach by accident -- a filter
// that simply learned to predict d from u a sample at a time would also have one -- and recovering
// the taps is not.
//
// Everything else is an identity that holds for any correct implementation and needs no golden:
// the running power against the exact sum over the same window, a leaked solution against the
// unleaked one, a warm start against a run that reached the same weights, and the LMS step bound,
// which the goldens carry as 1/(taps * mean square) for this reference.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstring>
#include <iostream>
#include <limits>
#include <numbers>
#include <span>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "rtb/Filter/LmsFilter.h"
#include "support/Check.h"
#include "support/Signals.h"
#include "support/goldens/Adaptive.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    // The contract's compile-time half. These are the assertions the sample loop cannot make at
    // run time, and they belong here rather than in testRealTimeSafety so that adding this suite
    // touches no file anybody else is editing. They can fail: dropping a noexcept or letting a
    // member throw fails the build of this file.
    static_assert(noexcept(std::declval<LmsFilter<double>&>().filter(0.0, 0.0)));
    static_assert(noexcept(std::declval<LmsFilter<float>&>().filter(0.0f, 0.0f)));
    static_assert(noexcept(std::declval<LmsFilter<double>&>().resetState()));
    static_assert(noexcept(std::declval<LmsFilter<double>&>().getWeights()));
    static_assert(noexcept(std::declval<LmsFilter<double>&>().getEstimate()));
    static_assert(noexcept(std::declval<LmsFilter<double>&>().getReferencePower()));
    static_assert(noexcept(std::declval<LmsFilter<double>&>().getParameters()));
    static_assert(noexcept(std::declval<LmsFilter<double>&>().isLastInputFinite()));
    static_assert(noexcept(std::declval<LmsFilter<double>&>().process(
        std::span<const double>{}, std::span<const double>{}, std::span<double>{})));
    // Set-up is allowed to throw and must not be marked otherwise, or a bad step size would
    // terminate instead of being reportable.
    static_assert(!noexcept(std::declval<LmsFilter<double>&>().setParameters(
        LmsFilter<double>::Parameters{})));
    static_assert(!noexcept(std::declval<LmsFilter<double>&>().setWeights(std::span<const double>{})));

    // The golden system, reference and desired signal, in the sample type under test.
    template <std::floating_point T>
    [[nodiscard]] std::vector<T> goldenSystem() {
        return fromGolden<T>(goldens::firSystem, goldens::firTapCount);
    }

    template <std::floating_point T>
    [[nodiscard]] std::vector<T> goldenReference() {
        return fromGolden<T>(goldens::firReference, goldens::referenceLength);
    }

    template <std::floating_point T>
    [[nodiscard]] std::vector<T> goldenDesired() {
        return fromGolden<T>(goldens::firDesired, goldens::referenceLength);
    }

    // Runs the golden pair through a canceller and returns the worst tap error against the golden
    // system. Every identification case is this, with different parameters.
    template <std::floating_point T>
    [[nodiscard]] double worstTapErrorAfterRun(const typename LmsFilter<T>::Parameters& parameters,
                                               std::size_t passes) {
        LmsFilter<T> canceller(parameters);
        const std::vector<T> reference = goldenReference<T>();
        const std::vector<T> desired = goldenDesired<T>();
        for (std::size_t pass = 0; pass < passes; ++pass) {
            for (std::size_t i = 0; i < reference.size(); ++i)
                canceller.filter(desired[i], reference[i]);
        }
        const std::vector<T> system = goldenSystem<T>();
        double worst = 0.0;
        const std::span<const T> weights = canceller.getWeights();
        for (std::size_t k = 0; k < system.size(); ++k)
            worst = std::max(worst, std::abs(static_cast<double>(weights[k] - system[k])));
        return worst;
    }

    // NLMS recovers the golden FIR exactly. Measured worst tap error on one pass of the 1024-sample
    // reference: 0 on MSVC 14.44 and on GCC 11.4, against numpy's 0 for the same recursion. The
    // tolerance is 1e-12 and not 0 because a compiler that contracts one of the multiply-adds moves
    // the last bits, and because the same run in float is a separate case below. A canceller that
    // had learned nothing would sit at 2.885, the largest tap, twelve orders above the tolerance.
    int runNlmsIdentifiesAnFirSystem() {
        bool failed{ false };
        LmsFilter<double>::Parameters parameters;
        parameters.taps = goldens::firTapCount;
        parameters.stepSize = 0.5;
        parameters.normalisation = LmsFilter<double>::Normalisation::Power;
        failed |= checkClose(worstTapErrorAfterRun<double>(parameters, 1), 0.0, 1e-12,
                             "NLMS at mu=0.5 recovers every tap of the golden FIR");

        // A second step size, so that the case is about the rule and not about one lucky number.
        parameters.stepSize = 1.0;
        failed |= checkClose(worstTapErrorAfterRun<double>(parameters, 1), 0.0, 1e-12,
                             "and so does NLMS at mu=1.0");
        return failed ? 1 : 0;
    }

    // Unnormalised LMS, well below its bound of 0.2554 for this reference. Measured worst tap error
    // after one pass: 1.1e-16 at mu=0.05 and 7.2e-16 at mu=0.2, matching numpy to the last bit.
    // The tolerance is the design's 1e-9, which is still eight orders below the smallest tap.
    int runLmsIdentifiesAnFirSystem() {
        bool failed{ false };
        LmsFilter<double>::Parameters parameters;
        parameters.taps = goldens::firTapCount;
        parameters.normalisation = LmsFilter<double>::Normalisation::None;
        parameters.stepSize = 0.05;
        failed |= checkClose(worstTapErrorAfterRun<double>(parameters, 1), 0.0, 1e-9,
                             "LMS at mu=0.05 recovers every tap of the golden FIR");

        // 0.2 is 78 per cent of the bound: still convergent, and the case says so rather than
        // leaving the bound untested from below.
        parameters.stepSize = 0.2;
        failed |= check(parameters.stepSize < goldens::lmsStepBound,
                        "mu=0.2 is below the golden bound 1/(taps * mean square)");
        failed |= checkClose(worstTapErrorAfterRun<double>(parameters, 1), 0.0, 1e-9,
                             "and LMS at mu=0.2 recovers them too");
        return failed ? 1 : 0;
    }

    // The bound is 1/(taps * E[u^2]) = 0.2554 for this reference, and the golden carries it. Below
    // it the weights stay put for as long as the run lasts; above it they grow geometrically and
    // reach infinity and then NaN. Ten passes of the 1024-sample reference are needed for that at
    // mu=0.3: after one pass the weights are only at 2e32, which is large but finite, and a case
    // that stopped there would be asserting "big" rather than "diverged".
    //
    // The run is bounded -- 10240 calls, no loop that waits for a condition -- so a class that
    // failed to diverge would fail this case rather than hang it, and the arithmetic that produces
    // the infinity is ordinary IEEE overflow, so nothing here throws or traps.
    int runLmsDivergesAboveTheStepBound() {
        bool failed{ false };
        failed |= checkClose(goldens::lmsStepBound, 0.25536005982462917, 1e-15,
                            "the golden step bound for this reference");

        LmsFilter<double>::Parameters parameters;
        parameters.taps = goldens::firTapCount;
        parameters.normalisation = LmsFilter<double>::Normalisation::None;

        parameters.stepSize = 0.2;
        LmsFilter<double> stable(parameters);
        const std::vector<double> reference = goldenReference<double>();
        const std::vector<double> desired = goldenDesired<double>();
        for (std::size_t pass = 0; pass < 10; ++pass) {
            for (std::size_t i = 0; i < reference.size(); ++i)
                stable.filter(desired[i], reference[i]);
        }
        bool stableIsFinite{ true };
        for (const double weight : stable.getWeights())
            stableIsFinite = stableIsFinite && std::isfinite(weight);
        failed |= check(stableIsFinite, "mu=0.2, below the bound, leaves every weight finite");
        failed |= checkClose(worstTapErrorAfterRun<double>(parameters, 10), 0.0, 1e-9,
                             "and still identifying the system after 10240 samples");

        parameters.stepSize = 0.3;
        failed |= check(parameters.stepSize > goldens::lmsStepBound, "mu=0.3 is above the bound");
        LmsFilter<double> divergent(parameters);
        double lastError{ 0.0 };
        for (std::size_t pass = 0; pass < 10; ++pass) {
            for (std::size_t i = 0; i < reference.size(); ++i)
                lastError = divergent.filter(desired[i], reference[i]);
        }
        bool anyNonFinite{ false };
        for (const double weight : divergent.getWeights())
            anyNonFinite = anyNonFinite || !std::isfinite(weight);
        failed |= check(anyNonFinite, "mu=0.3, above the bound, drives the weights non-finite");
        failed |= check(!std::isfinite(lastError), "and the output with them, without throwing");
        return failed ? 1 : 0;
    }

    int runNlmsRejectsStepSizeOutOfRange() {
        bool failed{ false };
        LmsFilter<double>::Parameters parameters;
        parameters.taps = 4;
        parameters.normalisation = LmsFilter<double>::Normalisation::Power;

        parameters.stepSize = 0.0;
        failed |= checkThrows([parameters] { LmsFilter<double> f(parameters); }, "stepSize=0",
                              "NLMS rejects a step size of zero");
        parameters.stepSize = -0.5;
        failed |= checkThrows([parameters] { LmsFilter<double> f(parameters); }, "stepSize=-0.5",
                              "and a negative one");
        parameters.stepSize = 2.0;
        failed |= checkThrows([parameters] { LmsFilter<double> f(parameters); }, "stepSize=2",
                              "and the open upper bound");
        // 3.5 and not 2.5, so that no phrase asserted here is a prefix of another: "stepSize=2"
        // would be found in a message that named 2.5, and the case would pass on an implementation
        // that reported the wrong one of the two.
        parameters.stepSize = 3.5;
        failed |= checkThrows([parameters] { LmsFilter<double> f(parameters); }, "stepSize=3.5",
                              "and anything above it");
        // The bound belongs to the rule, so 2.5 is only a sign check away from legal under the
        // unnormalised rule. Asserting that it is ACCEPTED there is what stops the range check from
        // being written once for both.
        parameters.stepSize = 2.5;
        parameters.normalisation = LmsFilter<double>::Normalisation::None;
        LmsFilter<double> unnormalised(parameters);
        failed |= checkClose(unnormalised.getParameters().stepSize, 2.5, 0.0,
                             "while unnormalised LMS accepts 2.5, whose bound depends on the data");
        parameters.stepSize = 0.0;
        failed |= checkThrows([parameters] { LmsFilter<double> f(parameters); }, "stepSize=0",
                              "and rejects a step size of zero all the same");
        return failed ? 1 : 0;
    }

    int runRejectsBadParameters() {
        bool failed{ false };
        LmsFilter<double>::Parameters parameters;
        parameters.taps = 0;
        failed |= checkThrows([parameters] { LmsFilter<double> f(parameters); }, "taps=0",
                              "a canceller with no taps is rejected");

        // The other end of the same parameter. Without a check of its own this is std::length_error
        // out of std::vector, which is not the contract and names nothing; the ceiling is the
        // buffers' own max_size, so the message is checked against that rather than against a
        // constant that would be wrong on a 32-bit build.
        parameters.taps = std::numeric_limits<std::size_t>::max();
        failed |= checkThrows([parameters] { LmsFilter<double> f(parameters); },
                              "got taps=" + std::to_string(std::numeric_limits<std::size_t>::max()),
                              "and a tap count no buffer could hold, naming the value");

        parameters.taps = 4;
        parameters.leakage = -1e-3;
        failed |= checkThrows([parameters] { LmsFilter<double> f(parameters); }, "leakage=-0.001",
                              "a negative leakage is rejected");

        parameters.leakage = 0.0;
        parameters.regularisation = -1e-3;
        failed |= checkThrows([parameters] { LmsFilter<double> f(parameters); },
                              "regularisation=-0.001",
                              "a negative regularisation is rejected");

        parameters.regularisation = 1e-6;
        parameters.stepSize = 0.5;
        parameters.leakage = 4.0;
        failed |= checkThrows([parameters] { LmsFilter<double> f(parameters); }, "leakage=4",
                              "and a leakage that would flip the sign of the weight decay");

        // setParameters is the only way in, so a rejected set of parameters must leave the object
        // describing the one it had. Otherwise a caught exception hands back a filter whose buffers
        // and parameters disagree.
        LmsFilter<double> canceller;
        const std::size_t before = canceller.getParameters().taps;
        LmsFilter<double>::Parameters bad;
        bad.taps = 0;
        bool refused{ false };
        try {
            canceller.setParameters(bad);
        } catch (const std::invalid_argument&) {
            // Caught rather than left to checkThrows because the assertion is about the object
            // afterwards, and checkThrows cannot hand that back.
            refused = true;
        }
        failed |= check(refused, "setParameters refuses the bad design");
        failed |= check(canceller.getParameters().taps == before && canceller.getWeights().size() == before,
                        "and leaves the previous design in place");
        return failed ? 1 : 0;
    }

    // Leakage subtracts a multiple of the weight vector from every update, so the fixed point moves
    // from the exact solution towards zero, and further for a larger leakage. That is a property of
    // the rule and needs no golden: the unleaked run recovers the golden FIR, whose norm is known,
    // and every leaked run has to sit strictly below it and below the one before.
    int runLeakageShrinksTheWeights() {
        bool failed{ false };
        LmsFilter<double>::Parameters parameters;
        parameters.taps = goldens::firTapCount;
        parameters.stepSize = 0.5;
        parameters.normalisation = LmsFilter<double>::Normalisation::Power;

        const std::vector<double> reference = goldenReference<double>();
        const std::vector<double> desired = goldenDesired<double>();
        const double leakages[]{ 0.0, 0.001, 0.01, 0.05, 0.2 };
        double previousNorm = std::numeric_limits<double>::infinity();
        for (const double leakage : leakages) {
            parameters.leakage = leakage;
            LmsFilter<double> canceller(parameters);
            for (std::size_t i = 0; i < reference.size(); ++i)
                canceller.filter(desired[i], reference[i]);
            double norm{ 0.0 };
            for (const double weight : canceller.getWeights())
                norm += weight * weight;
            norm = std::sqrt(norm);
            std::cout << "\tleakage=" << leakage << " gives ||w||=" << atFullPrecision(norm) << std::endl;
            failed |= check(norm < previousNorm, "a larger leakage gives a strictly smaller ||w||");
            previousNorm = norm;
        }

        // The unleaked run is the reference point, and it is the golden system's own norm: without
        // it the monotone chain above would also pass for a filter that learned nothing at all.
        parameters.leakage = 0.0;
        LmsFilter<double> unleaked(parameters);
        for (std::size_t i = 0; i < reference.size(); ++i)
            unleaked.filter(desired[i], reference[i]);
        double unleakedNorm{ 0.0 };
        double systemNorm{ 0.0 };
        for (const double weight : unleaked.getWeights())
            unleakedNorm += weight * weight;
        for (std::size_t k = 0; k < goldens::firTapCount; ++k)
            systemNorm += goldens::firSystem[k] * goldens::firSystem[k];
        failed |= checkCloseRel(std::sqrt(unleakedNorm), std::sqrt(systemNorm), 1e-12,
                                "and the unleaked solution is the golden system's own norm");
        return failed ? 1 : 0;
    }

    // regularisation is the eps in mu/(eps + ||u||^2), and it does two separate jobs. The reference
    // here is scaled down by 1e-3 so that ||u||^2 is about 1.03e-5 and eps is in the same range as
    // the power rather than seven orders below it, which is where the default 1e-6 sits on the
    // unscaled golden pair and why the rest of the suite cannot see it at all.
    //
    // Measured after 200 samples at mu=1.0 on that scaled pair: ||w|| is the golden system's own
    // norm 3.2751342549439095 for eps of 0, 1e-9 and 1e-6, and 2.917 / 0.0744 / 7.52e-4 / 7.52e-6
    // for 1e-4, 1e-2, 1 and 100. Far above the power the step is mu*||u||^2/eps, so the weights a
    // fixed number of samples in are proportional to 1/eps -- the factor of 100 between the last
    // two, asserted below, is that law and not a recorded number.
    int runRegularisationFloorsTheNlmsStep() {
        bool failed{ false };
        LmsFilter<double>::Parameters parameters;
        parameters.taps = goldens::firTapCount;
        parameters.stepSize = 1.0;
        parameters.normalisation = LmsFilter<double>::Normalisation::Power;

        const auto normAfter = [&parameters](double regularisation) {
            LmsFilter<double>::Parameters p = parameters;
            p.regularisation = regularisation;
            LmsFilter<double> canceller(p);
            for (std::size_t i = 0; i < 200; ++i)
                canceller.filter(goldens::firDesired[i] * 1e-3, goldens::firReference[i] * 1e-3);
            double norm{ 0.0 };
            for (const double weight : canceller.getWeights())
                norm += weight * weight;
            return std::sqrt(norm);
        };

        double systemNorm{ 0.0 };
        for (std::size_t k = 0; k < goldens::firTapCount; ++k)
            systemNorm += goldens::firSystem[k] * goldens::firSystem[k];
        systemNorm = std::sqrt(systemNorm);

        // Below the reference power, eps is invisible: the solution is still the golden system.
        // Scaling both signals by the same factor leaves the system identical, which is why the
        // expected value is the golden norm and not a number this suite measured.
        for (const double small : { 0.0, 1e-9, 1e-6 }) {
            failed |= checkCloseRel(normAfter(small), systemNorm, 1e-12,
                                    "eps well below ||u||^2 leaves the golden solution alone");
        }

        // From there up it throttles, strictly and monotonically.
        double previous = normAfter(1e-6);
        for (const double eps : { 1e-4, 1e-2, 1.0, 100.0 }) {
            const double norm = normAfter(eps);
            std::cout << "\teps=" << eps << " gives ||w||=" << atFullPrecision(norm) << " after 200 samples"
                      << std::endl;
            failed |= check(norm < previous, "a larger eps gives a strictly smaller ||w||");
            previous = norm;
        }
        // Far above the power the step is mu*||u||^2/eps, so a hundredfold eps is a hundredfold
        // smaller weight vector at a fixed sample count. That is the law the parameter obeys, and
        // a denominator that ignored eps could not produce it.
        failed |= checkCloseRel(normAfter(1.0) / normAfter(100.0), 100.0, 1e-3,
                                "and a hundredfold eps is a hundredfold smaller step");

        // The other job: eps is what stops a silent reference from dividing by zero. With eps = 0
        // and a reference of zeros there is no step to take, and the guard in the update has to
        // refuse it rather than compute stepSize/0 -- which would put an infinity in every weight
        // and a NaN in the next estimate.
        LmsFilter<double>::Parameters silent = parameters;
        silent.regularisation = 0.0;
        LmsFilter<double> canceller(silent);
        bool refused{ true };
        for (std::size_t i = 0; i < 10; ++i) {
            const double error = canceller.filter(1.0, 0.0);
            refused = refused && (error == 1.0);
            for (const double weight : canceller.getWeights())
                refused = refused && (weight == 0.0);
        }
        failed |= check(refused,
                        "a silent reference with eps=0 leaves the weights at rest instead of dividing by zero");
        failed |= check(std::isfinite(canceller.getEstimate()) && std::isfinite(canceller.getReferencePower()),
                        "and leaves the estimate and the running power finite");
        return failed ? 1 : 0;
    }

    // The application the class exists for: a measurement that carries a signal plus interference
    // that a reference channel can predict. The signal is a 3 Hz sine at 1 kHz, the interference is
    // the golden FIR driven by the golden reference, and the assertion is against the SIGNAL, which
    // is known exactly -- not against a residual the canceller reports about itself.
    //
    // The reference is 1024 samples and is cycled 8 times. Cycling is honest here because the
    // canceller has no memory beyond its 4 taps and the reference's statistics do not change; the
    // interference is recomputed by convolving the cycled reference, so the three samples at each
    // wrap are the ones the system really produces and not the golden desired signal restarted.
    //
    // Measured residual RMS over the last 1024 samples at mu=0.005: 0.0576, against an interference
    // RMS of 3.22 -- 35 dB of cancellation. The threshold is 0.10, which is 1.7 times the measured
    // value and 32 times below the interference, so gradient noise moving between compilers does
    // not fail it and a canceller that stopped adapting could not pass it.
    int runNlmsCancelsCorrelatedNoise() {
        bool failed{ false };
        constexpr std::size_t passes = 8;
        const std::size_t total = passes * goldens::referenceLength;

        std::vector<double> reference(total);
        for (std::size_t i = 0; i < total; ++i)
            reference[i] = goldens::firReference[i % goldens::referenceLength];

        // The interference is the golden system driven by that reference, written out here rather
        // than read from goldens::firDesired because the cycled reference is not the golden one
        // after the first wrap.
        std::vector<double> interference(total, 0.0);
        for (std::size_t i = 0; i < total; ++i) {
            for (std::size_t k = 0; k < goldens::firTapCount && k <= i; ++k)
                interference[i] += goldens::firSystem[k] * reference[i - k];
        }
        const std::vector<double> signal = makeSine<double>(total, 3.0, 1000.0, 1.0, 0.0);

        LmsFilter<double>::Parameters parameters;
        parameters.taps = goldens::firTapCount;
        parameters.stepSize = 0.005;
        parameters.normalisation = LmsFilter<double>::Normalisation::Power;
        LmsFilter<double> canceller(parameters);

        std::vector<double> cleaned(total);
        for (std::size_t i = 0; i < total; ++i)
            cleaned[i] = canceller.filter(signal[i] + interference[i], reference[i]);

        const std::size_t window = goldens::referenceLength;
        double residual{ 0.0 };
        double interferenceEnergy{ 0.0 };
        for (std::size_t i = total - window; i < total; ++i) {
            const double difference = cleaned[i] - signal[i];
            residual += difference * difference;
            interferenceEnergy += interference[i] * interference[i];
        }
        const double residualRms = std::sqrt(residual / static_cast<double>(window));
        const double interferenceRms = std::sqrt(interferenceEnergy / static_cast<double>(window));
        std::cout << "\tresidual RMS=" << atFullPrecision(residualRms)
                  << " against interference RMS=" << atFullPrecision(interferenceRms) << std::endl;
        failed |= check(residualRms < 0.10, "NLMS leaves less than 0.10 RMS of the 3.22 RMS interference");
        failed |= check(residualRms < interferenceRms / 20.0, "which is more than 26 dB of cancellation");

        // The signal itself must survive: a canceller that subtracted everything would also have a
        // small residual against zero, and this is what separates the two.
        double signalEnergy{ 0.0 };
        double cleanedEnergy{ 0.0 };
        for (std::size_t i = total - window; i < total; ++i) {
            signalEnergy += signal[i] * signal[i];
            cleanedEnergy += cleaned[i] * cleaned[i];
        }
        failed |= checkCloseRel(std::sqrt(cleanedEnergy), std::sqrt(signalEnergy), 0.05,
                                "and the 3 Hz signal comes through with its amplitude");
        return failed ? 1 : 0;
    }

    // The running power is a difference of squares and drifts; the refresh is what bounds that.
    // Both filters below see the same 1e6 samples, so the only difference between them is the
    // refresh, and the exact sum over the window is computed here from the samples that are still
    // in it -- the identity the running sum is supposed to hold.
    int runPowerRefreshKeepsTheRunningSumExact() {
        bool failed{ false };
        constexpr std::size_t taps = 4;
        constexpr std::size_t sampleCount = 1000000;

        LmsFilter<double>::Parameters refreshed;
        refreshed.taps = taps;
        refreshed.stepSize = 0.5;
        refreshed.normalisation = LmsFilter<double>::Normalisation::Power;
        // A zero step size is not allowed, so the weights are kept still by feeding a zero desired
        // signal instead: the error is then minus the estimate, which starts at zero and stays
        // there. Nothing here depends on the weights; the window and the power do all the work.
        // 1000000 is a whole number of 4000-sample intervals, so the last sample of the run is a
        // refresh and the running sum is then the window sum itself. That turns the assertion below
        // from a tolerance on whatever partial interval the run happened to end in -- which the
        // unrefreshed sum would also have passed, its drift being smaller than any relative
        // tolerance worth writing -- into an equality that any drift at all fails.
        refreshed.powerRefreshInterval = 4000;
        LmsFilter<double>::Parameters unrefreshed = refreshed;
        unrefreshed.powerRefreshInterval = 0;

        LmsFilter<double> withRefresh(refreshed);
        LmsFilter<double> withoutRefresh(unrefreshed);
        std::vector<double> window(taps, 0.0);
        for (std::size_t i = 0; i < sampleCount; ++i) {
            const double reference = goldens::firReference[i % goldens::referenceLength];
            withRefresh.filter(0.0, reference);
            withoutRefresh.filter(0.0, reference);
            // The same window, kept independently, so that the expected value is not read out of
            // the object under test.
            for (std::size_t k = taps - 1; k > 0; --k)
                window[k] = window[k - 1];
            window[0] = reference;
        }
        double exact{ 0.0 };
        for (const double value : window)
            exact += value * value;

        const double refreshedPower = withRefresh.getReferencePower();
        const double unrefreshedPower = withoutRefresh.getReferencePower();
        std::cout << "\tafter " << sampleCount << " samples the unrefreshed running sum is off by "
                  << atFullPrecision(std::abs(unrefreshedPower - exact)) << std::endl;
        // The tolerance is 1e-14 and not zero only because the class sums the window in circular
        // order and this case sums it newest-first, and floating-point addition does not associate:
        // two orderings of four values differ by an ulp or two, which at this scale is 4e-16. The
        // unrefreshed sum is 6.9e-12 away, three orders above that, so the two are told apart.
        failed |= checkClose(refreshedPower, exact, 1e-14,
                             "the refreshed running power equals the exact window sum");
        // The drift recorded in the header, on this reference with these taps: 6.9e-12 absolute,
        // 4.4e-12 relative. The assertion is only that it is NOT exact, which is what says the
        // refresh is doing something -- a class that recomputed every sample would pass the check
        // above and fail this one, and the two together are what pin the design.
        failed |= check(unrefreshedPower != exact,
                        "while the unrefreshed one has drifted away from it");
        failed |= check(std::abs(unrefreshedPower - exact) < 1e-9,
                        "by a small amount over this run, which is why it is easy to miss");
        return failed ? 1 : 0;
    }

    // A reference sample that is FINITE but whose square is not. The running power is a sum of
    // squares, so |u| above 1.8e19 in float or 1.3e154 in double overflows it to +inf, and the
    // eviction taps samples later computes inf - inf = NaN. Nothing in the non-finite input policy
    // covers this: every input really was finite, so isLastInputFinite() stays true, and a NaN
    // denominator makes the guard in the update refuse every step from then on -- a canceller that
    // has silently stopped learning, with no observer that says so. 1e30f is not an exotic value:
    // it is what a "missing data" sentinel on a reference channel looks like after a unit
    // conversion.
    //
    // The overflow is fed BEFORE the filter has learned anything, so the assertion is that it
    // converges afterwards at all. A canceller whose running power stayed NaN keeps the weights it
    // had -- which is what makes a case run on an already-converged filter pass without the repair
    // -- and here those weights are nearly zero, 2.885 away from the largest golden tap.
    int runRepairsAnOverflowedReferencePower() {
        bool failed{ false };
        const std::vector<float> reference = goldenReference<float>();
        const std::vector<float> desired = goldenDesired<float>();

        LmsFilter<float>::Parameters parameters;
        parameters.taps = goldens::firTapCount;
        parameters.stepSize = 0.5;
        parameters.normalisation = LmsFilter<float>::Normalisation::Power;
        LmsFilter<float> canceller(parameters);
        for (std::size_t i = 0; i < 8; ++i)
            canceller.filter(desired[i], reference[i]);

        canceller.filter(1.0f, 1e30f);
        failed |= check(canceller.isLastInputFinite(),
                        "an overflowing reference is still a finite input, and the flag says so");
        // taps samples to push it back out of the window, and the sum is exact from there.
        for (std::size_t i = 0; i < goldens::firTapCount; ++i)
            canceller.filter(desired[8 + i], reference[8 + i]);
        const float powerAfterTheWindow = canceller.getReferencePower();
        std::cout << "\trunning power once the overflowing sample has left the window: "
                  << atFullPrecision(powerAfterTheWindow) << std::endl;
        failed |= check(std::isfinite(powerAfterTheWindow),
                        "the running power is finite again once the overflow has left the window");
        failed |= check(powerAfterTheWindow > 0.0f, "and positive, so the NLMS step is taken again");

        for (std::size_t i = 8 + goldens::firTapCount; i < reference.size(); ++i)
            canceller.filter(desired[i], reference[i]);
        double worst{ 0.0 };
        for (std::size_t k = 0; k < goldens::firTapCount; ++k)
            worst = std::max(worst, std::abs(static_cast<double>(canceller.getWeights()[k])
                                             - goldens::firSystem[k]));
        std::cout << "\tworst tap error after the overflow: " << atFullPrecision(worst) << std::endl;
        failed |= checkClose(worst, 0.0, 1e-5,
                             "and the canceller identifies the golden FIR from there as if nothing had happened");

        // The same in double, where the overflow threshold is 1.3e154 rather than 1.8e19, and with
        // the periodic refresh off, so that nothing but the repair can clear the NaN.
        LmsFilter<double>::Parameters wide;
        wide.taps = goldens::firTapCount;
        wide.stepSize = 0.5;
        wide.normalisation = LmsFilter<double>::Normalisation::Power;
        wide.powerRefreshInterval = 0;
        LmsFilter<double> wideCanceller(wide);
        const std::vector<double> wideReference = goldenReference<double>();
        const std::vector<double> wideDesired = goldenDesired<double>();
        for (std::size_t i = 0; i < 8; ++i)
            wideCanceller.filter(wideDesired[i], wideReference[i]);
        wideCanceller.filter(1.0, 1e200);
        for (std::size_t i = 8; i < wideReference.size(); ++i)
            wideCanceller.filter(wideDesired[i], wideReference[i]);
        failed |= check(std::isfinite(wideCanceller.getReferencePower()),
                        "the running power recovers in double with the periodic refresh disabled");
        double wideWorst{ 0.0 };
        for (std::size_t k = 0; k < goldens::firTapCount; ++k)
            wideWorst = std::max(wideWorst,
                                 std::abs(wideCanceller.getWeights()[k] - goldens::firSystem[k]));
        failed |= checkClose(wideWorst, 0.0, 1e-12, "and it recovers the golden FIR again");
        return failed ? 1 : 0;
    }

    // A warm start is the point of setWeights: a canceller handed the converged weights produces
    // the converged output from its very first sample, instead of paying the transient again.
    int runWarmStartFromSetWeights() {
        bool failed{ false };
        LmsFilter<double>::Parameters parameters;
        parameters.taps = goldens::firTapCount;
        parameters.stepSize = 0.5;
        parameters.normalisation = LmsFilter<double>::Normalisation::Power;

        const std::vector<double> reference = goldenReference<double>();
        const std::vector<double> desired = goldenDesired<double>();

        // Warm-started from the golden system itself -- the weights a converged run reaches -- so
        // the expected output is the exact zero the identity d = h*u gives, not a number this
        // library produced. The first taps-1 samples are excluded: the window is still filling, so
        // the estimate is missing terms the desired signal has, which is arithmetic and not an
        // error.
        LmsFilter<double> warm(parameters);
        const std::vector<double> system = goldenSystem<double>();
        warm.setWeights(std::span<const double>(system));
        double worstAfterFill{ 0.0 };
        for (std::size_t i = 0; i < reference.size(); ++i) {
            const double error = warm.filter(desired[i], reference[i]);
            if (i + 1 >= goldens::firTapCount)
                worstAfterFill = std::max(worstAfterFill, std::abs(error));
        }
        failed |= checkClose(worstAfterFill, 0.0, 1e-12,
                             "a canceller warm-started with the system cancels from the first full window");

        LmsFilter<double> cold(parameters);
        double worstColdFirstTen{ 0.0 };
        for (std::size_t i = 0; i < 10; ++i)
            worstColdFirstTen = std::max(worstColdFirstTen, std::abs(cold.filter(desired[i], reference[i])));
        failed |= check(worstColdFirstTen > 1.0,
                        "while a cold start pays a transient the warm one does not");

        const double single{ 1.0 };
        failed |= checkThrows([&warm, &single] { warm.setWeights(std::span<const double>(&single, 1)); },
                              "weights.size()=1", "setWeights rejects a size that is not the tap count");
        const double poisoned[]{ 1.0, 2.0, std::numeric_limits<double>::quiet_NaN(), 4.0 };
        failed |= checkThrows([&warm, &poisoned] { warm.setWeights(std::span<const double>(poisoned, 4)); },
                              "weight 2 is not finite", "and a non-finite weight, naming which one");

        // A refused setWeights must leave the weights it had, for the same reason a refused
        // setParameters leaves the design it had.
        bool unchanged{ true };
        for (std::size_t k = 0; k < system.size(); ++k)
            unchanged = unchanged && (warm.getWeights()[k] == system[k]);
        failed |= check(unchanged, "and leaves the previous weights in place when it refuses");
        return failed ? 1 : 0;
    }

    int runHoldsLastOutputOnNonFiniteInput() {
        bool failed{ false };
        LmsFilter<double>::Parameters parameters;
        parameters.taps = goldens::firTapCount;
        parameters.stepSize = 0.5;
        LmsFilter<double> canceller(parameters);

        const std::vector<double> reference = goldenReference<double>();
        const std::vector<double> desired = goldenDesired<double>();
        for (std::size_t i = 0; i < 64; ++i)
            canceller.filter(desired[i], reference[i]);

        const std::vector<double> weightsBefore(canceller.getWeights().begin(), canceller.getWeights().end());
        const double powerBefore = canceller.getReferencePower();
        const double estimateBefore = canceller.getEstimate();
        const double lastGoodOutput = canceller.filter(desired[64], reference[64]);
        failed |= check(canceller.isLastInputFinite(), "a finite pair leaves isLastInputFinite true");

        // That sample has to have MOVED the state, or every "left untouched" assertion below would
        // also hold for a canceller that never changes anything.
        bool movedOnTheGoodSample{ false };
        for (std::size_t k = 0; k < weightsBefore.size(); ++k)
            movedOnTheGoodSample = movedOnTheGoodSample || (canceller.getWeights()[k] != weightsBefore[k]);
        failed |= check(movedOnTheGoodSample, "and moves the weights");
        failed |= check(canceller.getReferencePower() != powerBefore, "and the running power");
        failed |= check(canceller.getEstimate() != estimateBefore, "and the interference estimate");

        const double nan = std::numeric_limits<double>::quiet_NaN();
        const double infinity = std::numeric_limits<double>::infinity();
        const double badPairs[][2]{ { nan, reference[65] },
                                    { desired[65], nan },
                                    { infinity, reference[65] },
                                    { desired[65], -infinity } };
        const std::vector<double> weightsAtHold(canceller.getWeights().begin(), canceller.getWeights().end());
        const double powerAtHold = canceller.getReferencePower();
        const double estimateAtHold = canceller.getEstimate();
        for (const double* pair : badPairs) {
            const double held = canceller.filter(pair[0], pair[1]);
            failed |= checkClose(held, lastGoodOutput, 0.0, "a non-finite input holds the last output");
            failed |= check(!canceller.isLastInputFinite(), "and reports itself through the flag");
            failed |= checkClose(canceller.getReferencePower(), powerAtHold, 0.0,
                                 "and leaves the running power untouched");
            failed |= checkClose(canceller.getEstimate(), estimateAtHold, 0.0,
                                 "and the interference estimate with it");
            bool weightsHeld{ true };
            for (std::size_t k = 0; k < weightsAtHold.size(); ++k)
                weightsHeld = weightsHeld && (canceller.getWeights()[k] == weightsAtHold[k]);
            failed |= check(weightsHeld, "and does not adapt");
        }

        // The stream continues exactly where it was: the samples after the dropouts are the samples
        // they would have been if the dropouts had never been offered.
        LmsFilter<double> clean(parameters);
        for (std::size_t i = 0; i <= 64; ++i)
            clean.filter(desired[i], reference[i]);
        double worst{ 0.0 };
        for (std::size_t i = 65; i < 256; ++i) {
            const double afterDropouts = canceller.filter(desired[i], reference[i]);
            const double never = clean.filter(desired[i], reference[i]);
            worst = std::max(worst, std::abs(afterDropouts - never));
        }
        failed |= checkClose(worst, 0.0, 0.0, "and the run continues bit for bit as if they had not arrived");
        failed |= check(canceller.isLastInputFinite(), "the flag is true again after a finite pair");
        return failed ? 1 : 0;
    }

    int runProcessMatchesSampleLoop() {
        bool failed{ false };
        LmsFilter<double>::Parameters parameters;
        parameters.taps = goldens::firTapCount;
        parameters.stepSize = 0.5;
        const std::vector<double> reference = goldenReference<double>();
        const std::vector<double> desired = goldenDesired<double>();

        std::vector<double> bySample(reference.size());
        LmsFilter<double> sampleWise(parameters);
        // The two halves of the output pair, on every sample: filter() returns what is left and
        // getEstimate() is what was taken away, so they add back up to the sample that was offered.
        // The class computes the error as desired - estimate, so both sides carry the same rounding
        // and the worst difference over these 1024 samples is exactly 0 -- hence the tolerance.
        double worstSplit{ 0.0 };
        double largestEstimate{ 0.0 };
        for (std::size_t i = 0; i < reference.size(); ++i) {
            bySample[i] = sampleWise.filter(desired[i], reference[i]);
            worstSplit = std::max(worstSplit,
                                  std::abs(desired[i] - (sampleWise.getEstimate() + bySample[i])));
            largestEstimate = std::max(largestEstimate, std::abs(sampleWise.getEstimate()));
        }
        failed |= checkClose(worstSplit, 0.0, 0.0,
                             "the interference estimate and the error add back up to the desired sample");
        // And the estimate is an estimate of something: without this the identity above would also
        // hold for a canceller that subtracted nothing and returned the measurement unchanged.
        failed |= check(largestEstimate > 1.0, "with an estimate that is not trivially zero");

        // In two unequal blocks, so that a process() that reset anything would show up at the seam.
        std::vector<double> byBlock(reference.size());
        LmsFilter<double> blockWise(parameters);
        const std::size_t split = 300;
        blockWise.process(std::span<const double>(desired.data(), split),
                          std::span<const double>(reference.data(), split),
                          std::span<double>(byBlock.data(), split));
        blockWise.process(std::span<const double>(desired.data() + split, desired.size() - split),
                          std::span<const double>(reference.data() + split, reference.size() - split),
                          std::span<double>(byBlock.data() + split, byBlock.size() - split));
        double worst{ 0.0 };
        for (std::size_t i = 0; i < bySample.size(); ++i)
            worst = std::max(worst, std::abs(byBlock[i] - bySample[i]));
        failed |= checkClose(worst, 0.0, 0.0, "process in two blocks is the sample loop, bit for bit");

        // In place, writing over the desired signal.
        std::vector<double> inPlace = desired;
        LmsFilter<double> aliasing(parameters);
        aliasing.process(std::span<const double>(inPlace), std::span<const double>(reference),
                         std::span<double>(inPlace));
        worst = 0.0;
        for (std::size_t i = 0; i < bySample.size(); ++i)
            worst = std::max(worst, std::abs(inPlace[i] - bySample[i]));
        failed |= checkClose(worst, 0.0, 0.0, "and is correct when the output aliases the desired input");
        return failed ? 1 : 0;
    }

    int runResetStateReturnsToRest() {
        bool failed{ false };
        LmsFilter<double>::Parameters parameters;
        parameters.taps = goldens::firTapCount;
        parameters.stepSize = 0.5;
        LmsFilter<double> canceller(parameters);
        const std::vector<double> reference = goldenReference<double>();
        const std::vector<double> desired = goldenDesired<double>();
        for (std::size_t i = 0; i < 512; ++i)
            canceller.filter(desired[i], reference[i]);
        failed |= check(canceller.getReferencePower() > 0.0, "a run leaves the window loaded");

        canceller.resetState();
        bool cleared{ true };
        for (const double weight : canceller.getWeights())
            cleared = cleared && (weight == 0.0);
        failed |= check(cleared, "resetState clears the learned weights");
        failed |= checkClose(canceller.getReferencePower(), 0.0, 0.0, "and the running power");
        failed |= checkClose(canceller.getEstimate(), 0.0, 0.0, "and the interference estimate");
        failed |= check(canceller.getParameters().taps == goldens::firTapCount,
                        "and keeps the parameters, which are design and not state");

        // Same numbers as a freshly constructed one, which is the whole claim.
        LmsFilter<double> fresh(parameters);
        double worst{ 0.0 };
        for (std::size_t i = 0; i < 256; ++i)
            worst = std::max(worst, std::abs(canceller.filter(desired[i], reference[i])
                                             - fresh.filter(desired[i], reference[i])));
        failed |= checkClose(worst, 0.0, 0.0, "so the run after it is a run from new, bit for bit");
        return failed ? 1 : 0;
    }

    // float is an instantiation people use, and it is where the incremental power and the weight
    // update lose the most. Measured worst tap error after one pass in float: 2.4e-7 for both rules,
    // which is one ulp of the largest tap, 2.885. The tolerance is the design's 1e-5.
    int runFloatAgreesWithDouble() {
        bool failed{ false };
        LmsFilter<float>::Parameters narrow;
        narrow.taps = goldens::firTapCount;
        narrow.stepSize = 0.5;
        narrow.normalisation = LmsFilter<float>::Normalisation::Power;
        failed |= checkClose(worstTapErrorAfterRun<float>(narrow, 1), 0.0, 1e-5,
                             "NLMS in float recovers the golden FIR to 1e-5");

        LmsFilter<float>::Parameters unnormalised = narrow;
        unnormalised.normalisation = LmsFilter<float>::Normalisation::None;
        unnormalised.stepSize = 0.05;
        failed |= checkClose(worstTapErrorAfterRun<float>(unnormalised, 1), 0.0, 1e-5,
                             "and so does LMS in float");

        // The set-up contract is the same in float, and the message names the float value.
        LmsFilter<float>::Parameters bad = narrow;
        bad.stepSize = 2.5;
        failed |= checkThrows([bad] { LmsFilter<float> f(bad); }, "stepSize=2.5",
                              "and float set-up throws naming the value");
        return failed ? 1 : 0;
    }

    int runStreamsBothTypes() {
        bool failed{ false };
        LmsFilter<double>::Parameters parameters;
        parameters.taps = goldens::firTapCount;
        parameters.stepSize = 0.5;
        LmsFilter<double> canceller(parameters);
        const std::vector<double> reference = goldenReference<double>();
        const std::vector<double> desired = goldenDesired<double>();
        for (std::size_t i = 0; i < 64; ++i)
            canceller.filter(desired[i], reference[i]);

        std::ostringstream stream;
        stream << canceller;
        const std::string text = stream.str();
        failed |= check(text.find("LmsFilter taps=4") != std::string::npos, "the stream names the tap count");
        failed |= check(text.find("normalisation=Power") != std::string::npos, "and the rule in force");
        failed |= check(text.find("weight [3] = ") != std::string::npos, "and every weight");
        failed |= check(text.find("lastInputFinite=true") != std::string::npos, "and the non-finite flag");
        canceller.filter(std::numeric_limits<double>::quiet_NaN(), 0.0);
        std::ostringstream afterBadSample;
        afterBadSample << canceller;
        failed |= check(afterBadSample.str().find("lastInputFinite=false") != std::string::npos,
                        "which turns false after a NaN");

        // float has its own specialisation of operator<<, and nothing else here instantiates it.
        LmsFilter<float>::Parameters narrow;
        narrow.taps = 2;
        narrow.stepSize = 0.5;
        narrow.normalisation = LmsFilter<float>::Normalisation::None;
        LmsFilter<float> narrowCanceller(narrow);
        std::ostringstream floatStream;
        floatStream << narrowCanceller;
        failed |= check(floatStream.str().find("LmsFilter taps=2") != std::string::npos,
                        "and the float canceller streams too");
        failed |= check(floatStream.str().find("normalisation=None") != std::string::npos,
                        "naming the unnormalised rule");
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "nlmsIdentifiesAnFirSystem", &runNlmsIdentifiesAnFirSystem },
        { "lmsIdentifiesAnFirSystem", &runLmsIdentifiesAnFirSystem },
        { "lmsDivergesAboveTheStepBound", &runLmsDivergesAboveTheStepBound },
        { "nlmsRejectsStepSizeOutOfRange", &runNlmsRejectsStepSizeOutOfRange },
        { "rejectsBadParameters", &runRejectsBadParameters },
        { "leakageShrinksTheWeights", &runLeakageShrinksTheWeights },
        { "regularisationFloorsTheNlmsStep", &runRegularisationFloorsTheNlmsStep },
        { "nlmsCancelsCorrelatedNoise", &runNlmsCancelsCorrelatedNoise },
        { "powerRefreshKeepsTheRunningSumExact", &runPowerRefreshKeepsTheRunningSumExact },
        { "repairsAnOverflowedReferencePower", &runRepairsAnOverflowedReferencePower },
        { "warmStartFromSetWeights", &runWarmStartFromSetWeights },
        { "holdsLastOutputOnNonFiniteInput", &runHoldsLastOutputOnNonFiniteInput },
        { "processMatchesSampleLoop", &runProcessMatchesSampleLoop },
        { "resetStateReturnsToRest", &runResetStateReturnsToRest },
        { "floatAgreesWithDouble", &runFloatAgreesWithDouble },
        { "streamsBothTypes", &runStreamsBothTypes },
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
