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

// Biquad and SosFilter on torch::Tensor. Two oracles, so that the tensor path is never only compared
// against itself: scipy, through the goldens and at the tolerances testSosFilter and testFiltfilt
// use, and SosFilter<double>, bit for bit, because every element of a tensor sample has to come out
// exactly as an independent double filter fed that element's stream gives it.
//
// SosFilter.h is included before TensorSample.h here and after it in the example, so that both
// orders are compiled.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <span>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "rtb/Filter/AdaptiveLineCanceller.h"
#include "rtb/Filter/Biquad.h"
#include "rtb/Filter/CombFilter.h"
#include "rtb/Filter/Designer.h"
#include "rtb/Filter/DirectFormFilter.h"
#include "rtb/Filter/FrequencyResponse.h"
#include "rtb/Filter/LmsFilter.h"
#include "rtb/Filter/Polynomial.h"
#include "rtb/Filter/Sample.h"
#include "rtb/Filter/SosFilter.h"
#include "rtb/Filter/SosFilterBank.h"
#include "rtb/Filter/StateSpaceFilter.h"
#include "rtb/Filter/TensorSample.h"
#include "rtb/Filter/TransferFunction.h"
#include "rtb/Filter/Types.h"
#include "support/Check.h"
#include "support/Signals.h"
#include "support/TensorCheck.h"
#include "support/goldens/Filtering.h"
#include "support/goldens/ZeroLag.h"

template class rtb::filter::Biquad<torch::Tensor>;
template class rtb::filter::SosFilter<torch::Tensor>;

using namespace rtb::filter;
using namespace rtb::test;

using Tensor = torch::Tensor;

namespace {

    // Six doubles per section, as scipy lays them out: b0, b1, b2, a0, a1, a2.
    [[nodiscard]] SosParameters<double> parametersFromGolden(const double* sections, std::size_t sectionCount) {
        SosParameters<double> sos;
        // The goldens carry no sample rate, and nothing here depends on one: the contract wants it.
        sos.sampleRateHz = 1000.0;
        for (std::size_t k = 0; k < sectionCount; ++k) {
            const double* row = sections + 6 * k;
            sos.sections.push_back(BiquadCoefficients<double>{ row[0], row[1], row[2], row[4], row[5] });
        }
        return sos;
    }

    [[nodiscard]] SosParameters<double> parametersFromGolden(const goldens::SosFilterCase& golden) {
        return parametersFromGolden(golden.sections, golden.sectionCount);
    }

    // The order-4 low-pass at 6 Hz and 1000 Hz: two sections, narrow enough that the state is far
    // from the output.
    [[nodiscard]] SosParameters<double> twoSectionDesign() {
        return parametersFromGolden(goldens::sosFilterCases[3]);
    }

    // Element (i, j) of a [rows, columns] batch at tick n is noise[n] * (1 + i) + 100 * j, so that no
    // two elements carry the same stream and a transposed or broadcast result cannot pass.
    [[nodiscard]] std::vector<std::vector<double>> distinctStreams(std::size_t rows, std::size_t columns) {
        std::vector<std::vector<double>> streams;
        for (std::size_t i = 0; i < rows; ++i) {
            for (std::size_t j = 0; j < columns; ++j) {
                std::vector<double> stream(goldens::noiseLength);
                for (std::size_t n = 0; n < goldens::noiseLength; ++n)
                    stream[n] = goldens::noiseInput[n] * (1.0 + static_cast<double>(i)) + 100.0 * static_cast<double>(j);
                streams.push_back(std::move(stream));
            }
        }
        return streams;
    }

    [[nodiscard]] std::vector<SosFilter<double>> doubleFilters(const SosParameters<double>& design, std::size_t count) {
        return std::vector<SosFilter<double>>(count, SosFilter<double>(design));
    }

    // Every state word of a tensor cascade against the per-element double cascades.
    void compareStates(BitComparison& comparison, const SosFilter<Tensor>& tensor,
                       const std::vector<SosFilter<double>>& doubles) {
        for (std::size_t k = 0; k < tensor.getSectionCount(); ++k) {
            std::vector<double> state1, state2;
            for (const SosFilter<double>& reference : doubles) {
                state1.push_back(reference.getSections()[k].getState1());
                state2.push_back(reference.getSections()[k].getState2());
            }
            compareBits(comparison, tensor.getSections()[k].getState1(), state1);
            compareBits(comparison, tensor.getSections()[k].getState2(), state2);
        }
    }

    // ---------------------------------------------------------------------------------------------
    // 1. Compile coverage

    template <typename F>
    concept HasResponseAt = requires(const F& f) { f.getResponseAt(0.0); };

    template <typename F>
    concept HasTransferFunction = requires(const F& f) { f.toTransferFunction(); };

    template <typename F>
    concept HasTruncateControl = requires(F& f) {
        f.setTruncateStateGradient(true);
        f.getTruncateStateGradient();
    };

    template <typename F>
    concept HasDetachState = requires(F& f) { f.detachState(); };

    template <typename F>
    concept HasSetState = requires(F& f) { f.setState(f.getState1(), f.getState2()); };

    // Named concepts, because an unsatisfied constraint is a substitution failure only in the
    // immediate context of a requires-expression.
    template <typename T>
    concept CanInstantiateSosFilterBank = requires { typename SosFilterBank<T>; };
    template <typename T>
    concept CanInstantiateDirectFormFilter = requires { typename DirectFormFilter<T>; };
    template <typename T>
    concept CanInstantiateStateSpaceFilter = requires { typename StateSpaceFilter<T>; };
    template <typename T>
    concept CanInstantiateCombFilter = requires { typename CombFilter<T>; };
    template <typename T>
    concept CanInstantiateLmsFilter = requires { typename LmsFilter<T>; };
    template <typename T>
    concept CanInstantiateAdaptiveLineCanceller = requires { typename AdaptiveLineCanceller<T>; };
    template <typename T>
    concept CanInstantiatePolynomial = requires { typename Polynomial<T>; };
    template <typename T>
    concept CanInstantiateTransferFunction = requires { typename TransferFunction<T>; };
    template <typename T>
    concept CanDesignButterworth = requires { butterworthLowPass<T>(2u, 6.0, 1000.0); };
    template <typename T>
    concept CanEvaluateFrequencyResponse = requires { freqz(SosParameters<T>{}); };

    static_assert(Sample<Tensor>);
    // The sample loop throws at Tensor and does not at double; the reset to rest and the observers
    // throw at neither.
    static_assert(!noexcept(std::declval<SosFilter<Tensor>&>().filter(std::declval<Tensor>())));
    static_assert(!noexcept(std::declval<SosFilter<Tensor>&>().process(std::span<const Tensor>(),
                                                                      std::span<Tensor>())));
    static_assert(!noexcept(std::declval<SosFilter<Tensor>&>().process(std::span<Tensor>())));
    static_assert(!noexcept(std::declval<SosFilter<Tensor>&>().resetState(std::declval<Tensor>())));
    static_assert(!noexcept(std::declval<const SosFilter<Tensor>&>().getDefaultPadLength()));
    static_assert(!noexcept(std::declval<Biquad<Tensor>&>().filter(std::declval<Tensor>())));
    static_assert(!noexcept(std::declval<Biquad<Tensor>&>().resetState(std::declval<Tensor>())));
    static_assert(noexcept(std::declval<SosFilter<double>&>().filter(1.0)));
    static_assert(noexcept(std::declval<SosFilter<Tensor>&>().resetState()));
    static_assert(noexcept(std::declval<const SosFilter<Tensor>&>().isLastInputFinite()));
    static_assert(noexcept(std::declval<Biquad<Tensor>&>().resetState()));
    // Analysis is in double; a per-channel tensor design has no single response.
    static_assert(HasResponseAt<SosFilter<double>> && !HasResponseAt<SosFilter<Tensor>>);
    static_assert(HasResponseAt<Biquad<double>> && !HasResponseAt<Biquad<Tensor>>);
    static_assert(HasTransferFunction<SosFilter<double>> && !HasTransferFunction<SosFilter<Tensor>>);
    // The autograd controls exist at Tensor only, so the floating API is unchanged.
    static_assert(HasTruncateControl<SosFilter<Tensor>> && !HasTruncateControl<SosFilter<double>>);
    static_assert(HasDetachState<SosFilter<Tensor>> && !HasDetachState<SosFilter<double>>);
    static_assert(HasDetachState<Biquad<Tensor>> && !HasDetachState<Biquad<double>>);
    static_assert(HasSetState<Biquad<Tensor>> && !HasSetState<Biquad<double>>);
    // Every exclusion of the scope, pinned rather than accidental.
    static_assert(CanInstantiateSosFilterBank<double> && !CanInstantiateSosFilterBank<Tensor>);
    static_assert(CanInstantiateDirectFormFilter<double> && !CanInstantiateDirectFormFilter<Tensor>);
    static_assert(CanInstantiateStateSpaceFilter<double> && !CanInstantiateStateSpaceFilter<Tensor>);
    static_assert(CanInstantiateCombFilter<double> && !CanInstantiateCombFilter<Tensor>);
    static_assert(CanInstantiateLmsFilter<double> && !CanInstantiateLmsFilter<Tensor>);
    static_assert(CanInstantiateAdaptiveLineCanceller<double> && !CanInstantiateAdaptiveLineCanceller<Tensor>);
    static_assert(CanInstantiatePolynomial<double> && !CanInstantiatePolynomial<Tensor>);
    static_assert(CanInstantiateTransferFunction<double> && !CanInstantiateTransferFunction<Tensor>);
    static_assert(CanDesignButterworth<double> && !CanDesignButterworth<Tensor>);
    static_assert(CanEvaluateFrequencyResponse<double> && !CanEvaluateFrequencyResponse<Tensor>);

    int runInstantiatesForTensor() {
        bool failed{ false };
        const SosParameters<Tensor> design = convertParameters<Tensor>(twoSectionDesign());
        const Tensor level = torch::full({ 3 }, 1.0, torch::kDouble);

        Biquad<Tensor> biquad;
        biquad.setCoefficients(design.sections[0]);
        Biquad<Tensor> fromCoefficients(biquad.getCoefficients());
        Tensor y = fromCoefficients.filter(level);
        std::vector<Tensor> biquadOut(2);
        const std::vector<Tensor> biquadIn{ level, level };
        fromCoefficients.process(std::span<const Tensor>(biquadIn), std::span<Tensor>(biquadOut));
        fromCoefficients.resetState(level);
        fromCoefficients.setState(fromCoefficients.getState1(), fromCoefficients.getState2());
        fromCoefficients.detachState();
        fromCoefficients.resetState();
        std::ostringstream text;
        text << fromCoefficients << "\n" << design.sections[0] << "\n" << design;

        SosFilter<Tensor> unconfigured;
        SosFilter<Tensor> filter(design);
        unconfigured.setParameters(filter.getParameters());
        failed |= check(filter.getSectionCount() == 2 && filter.getSections().size() == 2,
                        "a converted design builds a two-section tensor cascade");
        failed |= checkClose(filter.getSampleRateHz(), 1000.0, 0.0, "and carries its sample rate");
        filter.setTruncateStateGradient(filter.getTruncateStateGradient());
        std::vector<Tensor> samples{ level, level, level };
        std::vector<Tensor> out(samples.size());
        filter.process(std::span<const Tensor>(samples), std::span<Tensor>(out));
        filter.process(std::span<Tensor>(samples));
        filter.detachState();
        text << "\n" << filter;
        filter.resetState();
        const std::vector<Tensor> zeroStart(filter.pass(samples));
        const std::vector<Tensor> settledStart(filter.pass(samples, InitialState::SteadyState));
        failed |= check(zeroStart.size() == 3 && settledStart.size() == 3, "pass returns one sample per sample");
        const std::vector<Tensor> zeroLag(filter.filtfilt(std::vector<Tensor>(20, level), PadMode::Odd, 15));
        failed |= check(zeroLag.size() == 20, "and so does filtfilt");
        failed |= check(filter.getDefaultPadLength() == 15,
                        "the default pad length of the order-4 design is scipy's 15, measured "
                            + std::to_string(filter.getDefaultPadLength()));
        failed |= check(filter.isLastInputFinite(), "and every sample was finite");

        // One identity: a seeded low-pass passes a constant at a DC gain of 1, in every element.
        filter.resetState(level);
        y = filter.filter(level);
        const std::vector<double> settled(elementsOf<double>(y));
        double worst{ 0.0 };
        for (double value : settled)
            worst = std::max(worst, std::abs(value - 1.0));
        // Measured 8.5e-15 on GCC 11.4 with libtorch 2.7.0, which is the double cascade's own: the
        // coefficients are rounded, so their DC gain is not exactly 1. 1e-12 is the scipy tolerance.
        failed |= checkClose(worst, 0.0, 1e-12, "a seeded low-pass returns the constant it was seeded with");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 2. convertParameters

    int runConvertsADesignBitForBit() {
        bool failed{ false };
        std::vector<std::pair<std::string, SosParameters<double>>> designs;
        std::vector<SosParameters<float>> narrowDesigns;
        for (std::size_t order = 1; order <= 8; ++order) {
            designs.emplace_back("butterworthLowPass order " + std::to_string(order) + ", 6 Hz at 1000 Hz",
                                 butterworthLowPass<double>(order, 6.0, 1000.0));
            narrowDesigns.push_back(butterworthLowPass<float>(order, 6.0, 1000.0));
        }
        designs.emplace_back("butterworthZeroLagLowPass order 2, 6 Hz at 2400 Hz",
                             butterworthZeroLagLowPass<double>(2, 6.0, 2400.0));
        narrowDesigns.push_back(butterworthZeroLagLowPass<float>(2, 6.0, 2400.0));

        BitComparison asDouble, asDoubleTensor, asFloat, asFloatTensor;
        bool layoutsAreRight{ true };
        for (std::size_t d = 0; d < designs.size(); ++d) {
            const SosParameters<double>& design = designs[d].second;
            const SosParameters<double> same = convertParameters<double>(design);
            const SosParameters<float> narrow = convertParameters<float>(design);
            const SosParameters<Tensor> wide = convertParameters<Tensor>(design);
            const SosParameters<Tensor> narrowTensor = convertParameters<Tensor>(design, torch::kFloat);
            layoutsAreRight = layoutsAreRight && same.sampleRateHz == design.sampleRateHz
                           && narrow.sampleRateHz == design.sampleRateHz && wide.sampleRateHz == design.sampleRateHz
                           && wide.sections.size() == design.sections.size()
                           && narrowTensor.sections.size() == design.sections.size();
            for (std::size_t k = 0; k < design.sections.size(); ++k) {
                const BiquadCoefficients<double>& c = design.sections[k];
                const double want[]{ c.b0, c.b1, c.b2, c.a1, c.a2 };
                const BiquadCoefficients<double>& s = same.sections[k];
                const double gotSame[]{ s.b0, s.b1, s.b2, s.a1, s.a2 };
                const BiquadCoefficients<float>& n = narrow.sections[k];
                const float gotNarrow[]{ n.b0, n.b1, n.b2, n.a1, n.a2 };
                const BiquadCoefficients<float>& f = narrowDesigns[d].sections[k];
                const float wantNarrow[]{ f.b0, f.b1, f.b2, f.a1, f.a2 };
                const BiquadCoefficients<Tensor>& w = wide.sections[k];
                const Tensor gotWide[]{ w.b0, w.b1, w.b2, w.a1, w.a2 };
                const BiquadCoefficients<Tensor>& t = narrowTensor.sections[k];
                const Tensor gotNarrowTensor[]{ t.b0, t.b1, t.b2, t.a1, t.a2 };
                for (std::size_t i = 0; i < 5; ++i) {
                    compareBits(asDouble, gotSame[i], want[i]);
                    compareBits(asFloat, gotNarrow[i], wantNarrow[i]);
                    layoutsAreRight = layoutsAreRight && gotWide[i].dim() == 0
                                   && gotWide[i].scalar_type() == torch::kDouble && gotNarrowTensor[i].dim() == 0
                                   && gotNarrowTensor[i].scalar_type() == torch::kFloat;
                    compareBits(asDoubleTensor, gotWide[i], std::vector<double>{ want[i] });
                    compareBits(asFloatTensor, gotNarrowTensor[i], std::vector<float>{ wantNarrow[i] });
                }
            }
        }
        failed |= check(layoutsAreRight, "every coefficient is a 0-d tensor of the dtype asked for, and the "
                                         "section count and the sample rate come across");
        failed |= checkBitEqual(asDouble, "convertParameters<double> is the identity");
        failed |= checkBitEqual(asDoubleTensor, "a kDouble tensor design holds the double coefficients exactly");
        failed |= checkBitEqual(asFloat, "convertParameters<float> is butterworth...<float>, bit for bit");
        failed |= checkBitEqual(asFloatTensor, "and so is a kFloat tensor design");

        const SosParameters<Tensor> trainable =
            convertParameters<Tensor>(designs[3].second, torch::TensorOptions(torch::kDouble).requires_grad(true));
        failed |= check(trainable.sections[1].a1.requires_grad() && trainable.sections[1].a1.is_leaf(),
                        "options with requires_grad make every coefficient a leaf that takes a gradient");

        // Options that name no dtype take the default argument's, kDouble, and not torch's default.
        const SosParameters<double>& lowPass = designs[3].second;
        const SosParameters<Tensor> undeclared =
            convertParameters<Tensor>(lowPass, torch::TensorOptions().requires_grad(true));
        BitComparison asUndeclared;
        std::size_t notDouble{ 0 };
        for (std::size_t k = 0; k < lowPass.sections.size(); ++k) {
            const BiquadCoefficients<double>& c = lowPass.sections[k];
            const BiquadCoefficients<Tensor>& t = undeclared.sections[k];
            const double want[]{ c.b0, c.b1, c.b2, c.a1, c.a2 };
            const Tensor got[]{ t.b0, t.b1, t.b2, t.a1, t.a2 };
            for (std::size_t i = 0; i < 5; ++i) {
                notDouble += (got[i].scalar_type() == torch::kDouble && got[i].requires_grad()) ? 0 : 1;
                compareBits(asUndeclared, got[i].to(torch::kDouble), std::vector<double>{ want[i] });
            }
        }
        failed |= check(notDouble == 0, "options with requires_grad and no dtype give kDouble leaves, coefficients "
                                        "that are not " + std::to_string(notDouble));
        failed |= checkBitEqual(asUndeclared, "holding the double coefficients exactly");
        failed |= checkThrows([&] { (void)convertParameters<Tensor>(designs[0].second, torch::kInt64); },
                              "convertParameters: options must name a floating-point dtype, got kLong",
                              "an integer dtype is refused, naming it");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 3. Validation at set-up

    // A design whose every coefficient is a [5] tensor holding the value of design's.
    [[nodiscard]] SosParameters<Tensor> perElementDesign(const SosParameters<double>& design, std::int64_t elements) {
        SosParameters<Tensor> wide;
        wide.sampleRateHz = design.sampleRateHz;
        for (const BiquadCoefficients<double>& c : design.sections)
            wide.sections.push_back(BiquadCoefficients<Tensor>{
                torch::full({ elements }, c.b0, torch::kDouble), torch::full({ elements }, c.b1, torch::kDouble),
                torch::full({ elements }, c.b2, torch::kDouble), torch::full({ elements }, c.a1, torch::kDouble),
                torch::full({ elements }, c.a2, torch::kDouble) });
        return wide;
    }

    int runRejectsInvalidTensorParameters() {
        bool failed{ false };
        const SosParameters<Tensor> valid = convertParameters<Tensor>(twoSectionDesign());
        SosFilter<Tensor> filter(valid);
        SosFilter<Tensor> twin(valid);
        const std::vector<std::vector<double>> streams = distinctStreams(1, 4);
        const std::vector<Tensor> series = seriesOf(streams, { 4 });
        for (std::size_t n = 0; n < 10; ++n) {
            (void)filter.filter(series[n]);
            (void)twin.filter(series[n]);
        }

        SosParameters<Tensor> undefinedB1 = valid;
        undefinedB1.sections[1].b1 = Tensor();
        failed |= checkThrows([&] { filter.setParameters(undefinedB1); },
                              "section 1 coefficient b1 must be a defined floating-point tensor, got undefined",
                              "an undefined coefficient is refused, naming it");

        SosParameters<Tensor> integerA2 = valid;
        integerA2.sections[0].a2 = torch::tensor(0, torch::kInt64);
        failed |= checkThrows([&] { filter.setParameters(integerA2); },
                              "section 0 coefficient a2 must be a defined floating-point tensor, got kLong[] on cpu",
                              "an integer coefficient is refused, naming its dtype");

        SosParameters<Tensor> wideB0 = valid;
        wideB0.sections[1].b0 = torch::full({ 8 }, 0.5, torch::kDouble);
        failed |= checkThrows([&] { filter.setParameters(wideB0); },
                              "section 1 coefficient b0 must have the shape, dtype and device of section 0's b0, "
                              "got kDouble[8] on cpu where b0 is kDouble[] on cpu",
                              "a coefficient of another shape than section 0's b0 is refused");

        SosParameters<Tensor> floatA1 = valid;
        floatA1.sections[1].a1 = valid.sections[1].a1.to(torch::kFloat);
        failed |= checkThrows([&] { filter.setParameters(floatA1); },
                              "section 1 coefficient a1 must have the shape, dtype and device of section 0's b0, "
                              "got kFloat[] on cpu where b0 is kDouble[] on cpu",
                              "and so is one of another dtype");

        const SosParameters<Tensor> perElement = perElementDesign(twoSectionDesign(), 5);
        SosParameters<Tensor> nanAtThree = perElement;
        Tensor a1 = perElement.sections[1].a1.clone();
        a1[3] = std::numeric_limits<double>::quiet_NaN();
        nanAtThree.sections[1].a1 = a1;
        failed |= checkThrows([&] { filter.setParameters(nanAtThree); },
                              "section 1 coefficient a1 is not finite, got a1[3]=nan",
                              "a NaN in one element of a per-channel coefficient is refused, naming the element");

        SosParameters<Tensor> unstableAtTwo = perElement;
        Tensor a2 = perElement.sections[0].a2.clone();
        a2[2] = 1.5;
        unstableAtTwo.sections[0].a2 = a2;
        failed |= checkThrows([&] { filter.setParameters(unstableAtTwo); },
                              "section 0 is unstable: the Jury condition |a2| < 1 and |a1| < 1 + a2 fails at "
                              "element 2, got a1=",
                              "an unstable element of a per-channel section is refused, naming the element");
        failed |= checkThrows([&] { filter.setParameters(unstableAtTwo); }, ", a2=1.5",
                              "and the message carries the value that is wrong");
        failed |= check(isStable(perElement) && isStable(valid) && !isStable(unstableAtTwo),
                        "isStable answers per element for a tensor design");

        // Every refusal came before anything was stored.
        BitComparison afterRefusals;
        for (std::size_t n = 10; n < 40; ++n) {
            const Tensor got = filter.filter(series[n]);
            compareBits(afterRefusals, got, elementsOf<double>(twin.filter(series[n])));
        }
        failed |= checkBitEqual(afterRefusals, "after six refusals the filter is bit-equal to its twin");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 4. scipy

    // Measured worst absolute error against scipy.signal.sosfilt for SosFilter<double>: exactly 0 on
    // GCC 11.4 (testSosFilter), and the tensor path is bit-equal to it; the tolerance is that suite's.
    constexpr double timeDomainTolerance = 1e-12;

    int runMatchesScipyOnEveryGolden() {
        bool failed{ false };
        const double* const inputs[]{ goldens::impulseInput, goldens::stepInput, goldens::noiseInput };
        const std::size_t lengths[]{ goldens::impulseLength, goldens::stepLength, goldens::noiseLength };
        const double* goldens::SosFilterCase::* const outputs[]{ &goldens::SosFilterCase::impulseResponse,
                                                                  &goldens::SosFilterCase::stepResponse,
                                                                  &goldens::SosFilterCase::noiseResponse };
        const char* const names[]{ "impulse", "step", "noise" };
        double worst{ 0.0 };
        std::size_t compared{ 0 };
        for (std::size_t index = 0; index < goldens::sosFilterCaseCount; ++index) {
            const goldens::SosFilterCase& golden = goldens::sosFilterCases[index];
            const SosParameters<Tensor> design = convertParameters<Tensor>(parametersFromGolden(golden));
            for (std::size_t signal = 0; signal < 3; ++signal) {
                SosFilter<Tensor> filter(design);
                const double* want = golden.*outputs[signal];
                double caseWorst{ 0.0 };
                for (std::size_t i = 0; i < lengths[signal]; ++i) {
                    const Tensor y = filter.filter(torch::full({ 1 }, inputs[signal][i], torch::kDouble));
                    caseWorst = std::max(caseWorst, std::abs(y.item<double>() - want[i]));
                }
                worst = std::max(worst, caseWorst);
                ++compared;
                failed |= checkClose(caseWorst, 0.0, timeDomainTolerance,
                                     std::string(names[signal]) + " response matches scipy for " + golden.name);
            }
        }
        std::cout << "\tworst absolute error across " << compared << " cascade-and-signal pairs: "
                  << atFullPrecision(worst) << std::endl;
        failed |= check(compared == 45, "fifteen cascades times three signals, measured " + std::to_string(compared));
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 5. Bit for bit against SosFilter<double>

    int runMatchesDoubleBitForBit() {
        bool failed{ false };
        const std::vector<std::vector<double>> streams = distinctStreams(4, 3);
        const std::vector<Tensor> series = seriesOf(streams, { 4, 3 });
        BitComparison viaFilter, viaProcess, viaPassZero, viaPassSteady;

        for (std::size_t index = 0; index < goldens::sosFilterCaseCount; ++index) {
            const SosParameters<double> design = parametersFromGolden(goldens::sosFilterCases[index]);
            const SosParameters<Tensor> tensorDesign = convertParameters<Tensor>(design);

            SosFilter<Tensor> tensor(tensorDesign);
            std::vector<SosFilter<double>> doubles = doubleFilters(design, streams.size());
            for (std::size_t n = 0; n < series.size(); ++n) {
                std::vector<double> want(streams.size());
                for (std::size_t e = 0; e < streams.size(); ++e)
                    want[e] = doubles[e].filter(streams[e][n]);
                compareBits(viaFilter, tensor.filter(series[n]), want);
            }
            compareStates(viaFilter, tensor, doubles);

            SosFilter<Tensor> blockwise(tensorDesign);
            std::vector<Tensor> processed(series.size());
            blockwise.process(std::span<const Tensor>(series), std::span<Tensor>(processed));
            std::vector<SosFilter<double>> blockDoubles = doubleFilters(design, streams.size());
            std::vector<std::vector<double>> processedDoubles(streams);
            for (std::size_t e = 0; e < streams.size(); ++e)
                blockDoubles[e].process(std::span<double>(processedDoubles[e]));

            SosFilter<Tensor> passing(tensorDesign);
            const std::vector<Tensor> fromZero(passing.pass(series));
            const std::vector<Tensor> fromSteady(passing.pass(series, InitialState::SteadyState));
            SosFilter<double> passingDouble(design);
            std::vector<std::vector<double>> fromZeroDoubles, fromSteadyDoubles;
            for (std::size_t e = 0; e < streams.size(); ++e) {
                fromZeroDoubles.push_back(passingDouble.pass(streams[e]));
                fromSteadyDoubles.push_back(passingDouble.pass(streams[e], InitialState::SteadyState));
            }

            for (std::size_t n = 0; n < series.size(); ++n) {
                std::vector<double> wantProcess(streams.size()), wantZero(streams.size()), wantSteady(streams.size());
                for (std::size_t e = 0; e < streams.size(); ++e) {
                    wantProcess[e] = processedDoubles[e][n];
                    wantZero[e] = fromZeroDoubles[e][n];
                    wantSteady[e] = fromSteadyDoubles[e][n];
                }
                compareBits(viaProcess, processed[n], wantProcess);
                compareBits(viaPassZero, fromZero[n], wantZero);
                compareBits(viaPassSteady, fromSteady[n], wantSteady);
            }
        }
        failed |= checkBitEqual(viaFilter, "filter() on a [4, 3] batch equals 12 double cascades over 15 designs");
        failed |= checkBitEqual(viaProcess, "and so does process()");
        failed |= checkBitEqual(viaPassZero, "and pass() from rest");
        failed |= checkBitEqual(viaPassSteady, "and pass() from the steady state");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 6. Per-channel designs

    // Row r of every coefficient is design r's, as a [designs, 1] column that broadcasts over a
    // [designs, columns] batch.
    [[nodiscard]] SosParameters<Tensor> stackedDesign(const std::vector<SosParameters<double>>& designs) {
        SosParameters<Tensor> stacked;
        stacked.sampleRateHz = designs.front().sampleRateHz;
        const std::int64_t rows = static_cast<std::int64_t>(designs.size());
        for (std::size_t k = 0; k < designs.front().sections.size(); ++k) {
            std::vector<double> b0, b1, b2, a1, a2;
            for (const SosParameters<double>& design : designs) {
                b0.push_back(design.sections[k].b0);
                b1.push_back(design.sections[k].b1);
                b2.push_back(design.sections[k].b2);
                a1.push_back(design.sections[k].a1);
                a2.push_back(design.sections[k].a2);
            }
            stacked.sections.push_back(BiquadCoefficients<Tensor>{ tensorOf(b0, { rows, 1 }), tensorOf(b1, { rows, 1 }),
                                                                   tensorOf(b2, { rows, 1 }), tensorOf(a1, { rows, 1 }),
                                                                   tensorOf(a2, { rows, 1 }) });
        }
        return stacked;
    }

    int runPerChannelCoefficientsBroadcast() {
        bool failed{ false };
        // Two order-4 cascades of two sections each, a low-pass and a high-pass, so that a row
        // filtered with the other row's design is wrong in every sample.
        const std::vector<SosParameters<double>> designs{ parametersFromGolden(goldens::sosFilterCases[3]),
                                                          parametersFromGolden(goldens::sosFilterCases[12]) };
        const SosParameters<Tensor> stacked = stackedDesign(designs);
        const std::vector<std::vector<double>> streams = distinctStreams(2, 3);
        const std::vector<Tensor> series = seriesOf(streams, { 2, 3 });

        SosFilter<Tensor> tensor(stacked);
        std::vector<SosFilter<double>> doubles;
        for (std::size_t e = 0; e < streams.size(); ++e)
            doubles.emplace_back(designs[e / 3]);
        BitComparison streaming, settled;
        for (std::size_t n = 0; n < series.size(); ++n) {
            std::vector<double> want(streams.size());
            for (std::size_t e = 0; e < streams.size(); ++e)
                want[e] = doubles[e].filter(streams[e][n]);
            compareBits(streaming, tensor.filter(series[n]), want);
        }
        compareStates(streaming, tensor, doubles);
        failed |= checkBitEqual(streaming, "row r of a [2, 3] batch through [2, 1] coefficients is row r's design");

        const std::vector<Tensor> fromSteady(tensor.pass(series, InitialState::SteadyState));
        for (std::size_t e = 0; e < streams.size(); ++e) {
            SosFilter<double> reference(designs[e / 3]);
            const std::vector<double> want(reference.pass(streams[e], InitialState::SteadyState));
            for (std::size_t n = 0; n < series.size(); ++n)
                compareBits(settled, elementsOf<double>(fromSteady[n])[e], want[n]);
        }
        failed |= checkBitEqual(settled, "and so is the steady-state seeding, which broadcasts the same way");

        // A section is first-order only where every row's is: an order-1 row stacked with an
        // order-2 row takes the order-2 pad.
        const SosFilter<Tensor> mixed(stackedDesign(
            { parametersFromGolden(goldens::sosFilterCases[0]), parametersFromGolden(goldens::sosFilterCases[1]) }));
        failed |= check(mixed.getDefaultPadLength() == 9,
                        "an order-1 row stacked with an order-2 row gets the order-2 default pad of 9, not 6, "
                        "measured " + std::to_string(mixed.getDefaultPadLength()));
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 7. The steady state

    int runSteadyStateMatchesDoubleAndScipyZi() {
        bool failed{ false };
        const std::vector<double> levels{ 1.0, 700.0, -3.25, 1e-3 };
        const Tensor levelTensor = tensorOf(levels, { 4 });
        BitComparison states, outputs;
        double worstZi{ 0.0 };
        for (std::size_t index = 0; index < goldens::sosFilterCaseCount; ++index) {
            const goldens::SosFilterCase& golden = goldens::sosFilterCases[index];
            const SosParameters<double> design = parametersFromGolden(golden);
            SosFilter<Tensor> tensor(convertParameters<Tensor>(design));
            std::vector<SosFilter<double>> doubles = doubleFilters(design, levels.size());
            tensor.resetState(levelTensor);
            for (std::size_t e = 0; e < levels.size(); ++e)
                doubles[e].resetState(levels[e]);
            compareStates(states, tensor, doubles);

            // sosfilt_zi is the state for a unit input, which element 0 was seeded with.
            for (std::size_t k = 0; k < golden.sectionCount; ++k) {
                worstZi = std::max(worstZi, std::abs(elementsOf<double>(tensor.getSections()[k].getState1())[0]
                                                     - golden.initialState[2 * k]));
                worstZi = std::max(worstZi, std::abs(elementsOf<double>(tensor.getSections()[k].getState2())[0]
                                                     - golden.initialState[2 * k + 1]));
            }

            for (std::size_t n = 0; n < 50; ++n) {
                std::vector<double> want(levels.size());
                for (std::size_t e = 0; e < levels.size(); ++e)
                    want[e] = doubles[e].filter(levels[e]);
                compareBits(outputs, tensor.filter(levelTensor), want);
            }
        }
        failed |= checkBitEqual(states, "resetState with a [4] tensor of levels seeds every state word as "
                                        "the double cascades do, over 15 designs");
        failed |= checkBitEqual(outputs, "and the 50 samples after it are theirs too");
        // The tolerance testSosFilter uses for the double cascade.
        failed |= checkClose(worstZi, 0.0, 1e-14, "the element seeded with 1 holds scipy's sosfilt_zi");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 8. The non-finite hold, per element

    int runHoldsNonFiniteElementwise() {
        bool failed{ false };
        const SosParameters<double> design = twoSectionDesign();
        std::vector<std::vector<double>> streams = distinctStreams(1, 4);
        constexpr double nan = std::numeric_limits<double>::quiet_NaN();
        constexpr double inf = std::numeric_limits<double>::infinity();
        // Element, tick, value: before any valid sample, alone, two in one tick, every element.
        const struct {
            std::size_t element;
            std::size_t tick;
            double value;
        } bad[]{ { 2, 0, nan }, { 1, 5, nan }, { 3, 9, inf }, { 0, 9, -inf }, { 0, 30, nan }, { 1, 30, inf },
                 { 2, 30, -inf }, { 3, 30, nan }, { 2, 31, nan } };
        std::vector<bool> tickIsBad(goldens::noiseLength, false);
        for (const auto& b : bad) {
            streams[b.element][b.tick] = b.value;
            tickIsBad[b.tick] = true;
        }
        const std::vector<Tensor> series = seriesOf(streams, { 4 });

        SosFilter<Tensor> tensor(convertParameters<Tensor>(design));
        std::vector<SosFilter<double>> doubles = doubleFilters(design, streams.size());
        BitComparison outputs;
        std::size_t flagErrors{ 0 };
        std::size_t nonFiniteOutputs{ 0 };
        for (std::size_t n = 0; n < series.size(); ++n) {
            std::vector<double> want(streams.size());
            for (std::size_t e = 0; e < streams.size(); ++e)
                want[e] = doubles[e].filter(streams[e][n]);
            const Tensor y = tensor.filter(series[n]);
            compareBits(outputs, y, want);
            for (double value : elementsOf<double>(y))
                nonFiniteOutputs += std::isfinite(value) ? 0 : 1;
            if (tensor.isLastInputFinite() == tickIsBad[n])
                ++flagErrors;
        }
        compareStates(outputs, tensor, doubles);
        failed |= checkBitEqual(outputs, "every element is held exactly as an independent double cascade holds "
                                         "it, and every state word ends as theirs");
        failed |= check(nonFiniteOutputs == 0, "no output element is non-finite, measured "
                                                   + std::to_string(nonFiniteOutputs));
        failed |= check(flagErrors == 0, "isLastInputFinite is false on exactly the five ticks with a "
                                         "non-finite element, ticks it got wrong " + std::to_string(flagErrors));

        // A seed with one NaN element rests that element alone, at +0, and seeds the others.
        const std::vector<double> levels{ 700.0, nan, -2.0, 5.0 };
        const Tensor levelTensor = tensorOf(levels, { 4 });
        const SosParameters<double> highPass = parametersFromGolden(goldens::sosFilterCases[12]);
        BitComparison seeded;
        std::size_t negativeZeros{ 0 };
        for (const SosParameters<double>& seededDesign : { design, highPass }) {
            SosFilter<Tensor> seededTensor(convertParameters<Tensor>(seededDesign));
            std::vector<SosFilter<double>> seededDoubles = doubleFilters(seededDesign, levels.size());
            seededTensor.resetState(levelTensor);
            for (std::size_t e = 0; e < levels.size(); ++e)
                seededDoubles[e].resetState(levels[e]);
            compareStates(seeded, seededTensor, seededDoubles);
            for (const Biquad<Tensor>& section : seededTensor.getSections()) {
                negativeZeros += std::signbit(elementsOf<double>(section.getState1())[1]) ? 1 : 0;
                negativeZeros += std::signbit(elementsOf<double>(section.getState2())[1]) ? 1 : 0;
            }
            // The held output: a sample that is all NaN returns it.
            std::vector<double> held(levels.size());
            for (std::size_t e = 0; e < levels.size(); ++e)
                held[e] = seededDoubles[e].filter(nan);
            compareBits(seeded, seededTensor.filter(torch::full({ 4 }, nan, torch::kDouble)), held);
            failed |= check(seededTensor.isLastInputFinite() == false, "an all-NaN sample clears the flag");
        }
        failed |= checkBitEqual(seeded, "a seed with one NaN element rests that element and seeds the others, "
                                        "as four double cascades do, for a low-pass and a high-pass");
        failed |= check(negativeZeros == 0, "and the rested element's states are +0, negative zeros "
                                                + std::to_string(negativeZeros));
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 9. The layout lock

    int runRefusesAnotherLayout() {
        bool failed{ false };
        const SosParameters<Tensor> design = convertParameters<Tensor>(twoSectionDesign());
        const std::vector<Tensor> series = seriesOf(distinctStreams(1, 4), { 4 });
        SosFilter<Tensor> filter(design);
        SosFilter<Tensor> twin(design);
        for (std::size_t n = 0; n < 20; ++n) {
            (void)filter.filter(series[n]);
            (void)twin.filter(series[n]);
        }

        failed |= checkThrows([&] { (void)filter.filter(torch::zeros({ 3 }, torch::kDouble)); },
                              "SosFilter::filter: a sample of kDouble[3] on cpu after the filter was primed with "
                              "kDouble[4] on cpu; resetState() first to change it",
                              "a primed filter refuses a sample of another shape, naming both");
        failed |= checkThrows([&] { (void)filter.filter(series[20].to(torch::kFloat)); },
                              "a sample of kFloat[4] on cpu after the filter was primed with kDouble[4] on cpu",
                              "and one of another dtype");
        failed |= checkThrows([&] { (void)filter.filter(Tensor()); },
                              "a sample of undefined after the filter was primed with kDouble[4] on cpu",
                              "and an undefined one");

        const Tensor got = filter.filter(series[20]);
        const Tensor want = twin.filter(series[20]);
        bool statesEqual{ true };
        for (std::size_t k = 0; k < filter.getSectionCount(); ++k)
            statesEqual = statesEqual
                       && torch::equal(filter.getSections()[k].getState1(), twin.getSections()[k].getState1())
                       && torch::equal(filter.getSections()[k].getState2(), twin.getSections()[k].getState2());
        failed |= check(torch::equal(got, want) && statesEqual,
                        "after three refusals the next sample equals the twin's, and so does every state word");

        filter.resetState();
        const Tensor narrower = filter.filter(torch::ones({ 3 }, torch::kDouble));
        failed |= check(narrower.sizes() == torch::IntArrayRef({ 3 }), "resetState() lets a [3] sample prime it");
        failed |= checkThrows([&] { (void)filter.filter(series[21]); },
                              "a sample of kDouble[4] on cpu after the filter was primed with kDouble[3] on cpu",
                              "which then locks [3]");
        filter.resetState(torch::ones({ 2, 2 }, torch::kDouble));
        failed |= check(filter.filter(torch::ones({ 2, 2 }, torch::kDouble)).sizes() == torch::IntArrayRef({ 2, 2 }),
                        "and resetState(steadyValue) re-primes to the seed's layout");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 10. Coefficients may not grow a sample

    int runRefusesCoefficientsThatGrowTheSample() {
        bool failed{ false };
        const SosParameters<Tensor> stacked = stackedDesign(
            { parametersFromGolden(goldens::sosFilterCases[3]), parametersFromGolden(goldens::sosFilterCases[12]) });
        SosFilter<Tensor> filter(stacked);
        failed |= checkThrows([&] { (void)filter.filter(torch::zeros({ 2 }, torch::kDouble)); },
                              "SosFilter::filter: coefficients of kDouble[2, 1] on cpu would grow a sample of "
                              "kDouble[2] on cpu",
                              "[2, 1] coefficients refuse a [2] sample in filter");
        failed |= checkThrows([&] { filter.resetState(torch::zeros({ 2 }, torch::kDouble)); },
                              "SosFilter::resetState: coefficients of kDouble[2, 1] on cpu would grow a sample of "
                              "kDouble[2] on cpu",
                              "and in resetState");
        failed |= checkThrows([&] { (void)filter.filter(torch::zeros({ 2, 3 }, torch::kFloat)); },
                              "a sample of kFloat[2, 3] on cpu for coefficients of kDouble[2, 1] on cpu",
                              "and a sample of another dtype than theirs");
        failed |= checkThrows([&] { (void)filter.filter(torch::zeros({ 2, 3 }, torch::kInt64)); },
                              "the sample must be a defined floating-point tensor, got kLong[2, 3] on cpu",
                              "and an integer sample");

        // Nothing was primed by the refusals: the filter is still a fresh one.
        const std::vector<Tensor> series = seriesOf(distinctStreams(2, 3), { 2, 3 });
        SosFilter<Tensor> fresh(stacked);
        bool equal{ true };
        for (std::size_t n = 0; n < 20; ++n)
            equal = equal && torch::equal(filter.filter(series[n]), fresh.filter(series[n]));
        failed |= check(equal, "after the refusals it accepts a [2, 3] batch and equals a fresh filter on it");
        SosFilter<Tensor> column(stacked);
        failed |= check(column.filter(torch::ones({ 2, 1 }, torch::kDouble)).sizes() == torch::IntArrayRef({ 2, 1 }),
                        "and a [2, 1] sample is accepted too, which the coefficients do not grow");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 11. kFloat

    int runFloatTensorMatchesFloat() {
        bool failed{ false };
        std::vector<std::vector<float>> streams;
        for (const std::vector<double>& stream : distinctStreams(1, 3)) {
            std::vector<float> narrow(stream.size());
            for (std::size_t n = 0; n < stream.size(); ++n)
                narrow[n] = static_cast<float>(stream[n]);
            streams.push_back(std::move(narrow));
        }
        const std::vector<Tensor> series = seriesOf(streams, { 3 });
        BitComparison viaFilter, viaPassSteady;
        for (std::size_t index = 0; index < goldens::sosFilterCaseCount; ++index) {
            const SosParameters<double> design = parametersFromGolden(goldens::sosFilterCases[index]);
            SosFilter<Tensor> tensor(convertParameters<Tensor>(design, torch::kFloat));
            std::vector<SosFilter<float>> floats(streams.size(), SosFilter<float>(convertParameters<float>(design)));
            for (std::size_t n = 0; n < series.size(); ++n) {
                std::vector<float> want(streams.size());
                for (std::size_t e = 0; e < streams.size(); ++e)
                    want[e] = floats[e].filter(streams[e][n]);
                compareBits(viaFilter, tensor.filter(series[n]), want);
            }
            const std::vector<Tensor> fromSteady(tensor.pass(series, InitialState::SteadyState));
            for (std::size_t e = 0; e < streams.size(); ++e) {
                const std::vector<float> want(floats[e].pass(streams[e], InitialState::SteadyState));
                for (std::size_t n = 0; n < series.size(); ++n)
                    compareBits(viaPassSteady, elementsOf<float>(fromSteady[n])[e], want[n]);
            }
            failed |= check(tensor.filter(series[0]).scalar_type() == torch::kFloat,
                            std::string("and the output is kFloat for ") + goldens::sosFilterCases[index].name);
        }
        failed |= checkBitEqual(viaFilter, "a kFloat [3] batch equals three SosFilter<float> over 15 designs");
        failed |= checkBitEqual(viaPassSteady, "and so does pass() from the steady state, where 1.0 + a1 is computed");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 12. Biquad

    int runBiquadMatchesDoubleBitForBit() {
        bool failed{ false };
        const std::vector<std::vector<double>> streams = distinctStreams(1, 3);
        const std::vector<Tensor> series = seriesOf(streams, { 3 });
        BitComparison streaming, processed, seeded, restored;
        std::size_t sectionsChecked{ 0 };
        for (std::size_t index = 0; index < goldens::sosFilterCaseCount; ++index) {
            const SosParameters<double> design = parametersFromGolden(goldens::sosFilterCases[index]);
            const SosParameters<Tensor> tensorDesign = convertParameters<Tensor>(design);
            for (std::size_t k = 0; k < design.sections.size(); ++k) {
                ++sectionsChecked;
                // Never reset: the first sample primes it with zeros of its own shape.
                Biquad<Tensor> tensor(tensorDesign.sections[k]);
                std::vector<Biquad<double>> doubles(streams.size(), Biquad<double>(design.sections[k]));
                for (std::size_t n = 0; n < series.size(); ++n) {
                    std::vector<double> want(streams.size());
                    for (std::size_t e = 0; e < streams.size(); ++e)
                        want[e] = doubles[e].filter(streams[e][n]);
                    compareBits(streaming, tensor.filter(series[n]), want);
                }

                Biquad<Tensor> block(tensorDesign.sections[k]);
                std::vector<Tensor> out(series.size());
                block.process(std::span<const Tensor>(series), std::span<Tensor>(out));
                for (std::size_t e = 0; e < streams.size(); ++e) {
                    Biquad<double> reference(design.sections[k]);
                    std::vector<double> want(streams[e].size());
                    reference.process(std::span<const double>(streams[e]), std::span<double>(want));
                    for (std::size_t n = 0; n < series.size(); ++n)
                        compareBits(processed, elementsOf<double>(out[n])[e], want[n]);
                }

                tensor.resetState(series[7]);
                std::vector<double> state1, state2;
                for (std::size_t e = 0; e < streams.size(); ++e) {
                    doubles[e].resetState(streams[e][7]);
                    state1.push_back(doubles[e].getState1());
                    state2.push_back(doubles[e].getState2());
                }
                compareBits(seeded, tensor.getState1(), state1);
                compareBits(seeded, tensor.getState2(), state2);

                // setState takes the handles as they are; a copy continues exactly as the original.
                Biquad<Tensor> copy(tensorDesign.sections[k]);
                copy.setState(tensor.getState1(), tensor.getState2());
                failed |= check(copy.getState1().is_same(tensor.getState1()) && copy.getState2().is_same(tensor.getState2()),
                                "setState keeps the handles it is given");
                for (std::size_t n = 8; n < 40; ++n)
                    compareBits(restored, copy.filter(series[n]), elementsOf<double>(tensor.filter(series[n])));
            }
        }
        failed |= check(sectionsChecked == 43, "every section of the fifteen golden cascades, measured "
                                                   + std::to_string(sectionsChecked));
        failed |= checkBitEqual(streaming, "a lazily primed Biquad on a [3] batch equals three double biquads");
        failed |= checkBitEqual(processed, "and so does process()");
        failed |= checkBitEqual(seeded, "and resetState(steadyValue)");
        failed |= checkBitEqual(restored, "and a biquad given another's state by setState continues as it does");

        // detachState cuts the gradient and keeps the values.
        Biquad<Tensor> live(convertParameters<Tensor>(twoSectionDesign()).sections[0]);
        const Tensor x = series[3].clone().requires_grad_(true);
        (void)live.filter(x);
        const std::vector<double> before1 = elementsOf<double>(live.getState1());
        const bool wasLive = live.getState1().requires_grad() && live.getState2().requires_grad();
        live.detachState();
        BitComparison detached;
        compareBits(detached, live.getState1(), before1);
        failed |= check(wasLive && !live.getState1().requires_grad() && !live.getState2().requires_grad(),
                        "detachState takes a live state out of the graph");
        failed |= checkBitEqual(detached, "and leaves its values alone");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 13. Streaming

    int runStreamsTensorFilters() {
        bool failed{ false };
        const auto streamed = [](const auto& value) {
            std::ostringstream stream;
            stream << value;
            return stream.str();
        };
        const auto contains = [](const std::string& text, const std::string& phrase) {
            return text.find(phrase) != std::string::npos;
        };

        const SosParameters<Tensor> design = convertParameters<Tensor>(twoSectionDesign());
        Biquad<Tensor> biquad(design.sections[0]);
        const std::string unprimedBiquad = streamed(biquad);
        std::cout << "\tBiquad<torch::Tensor> before priming: " << unprimedBiquad << std::endl;
        failed |= check(contains(unprimedBiquad, "Biquad b0=1.2023116209030059e-07")
                            && contains(unprimedBiquad, "s1=undefined s2=undefined"),
                        "an unprimed Biquad names its coefficients by value and its state as undefined");
        (void)biquad.filter(torch::ones({ 3 }, torch::kDouble));
        failed |= check(contains(streamed(biquad), "s1=kDouble[3] on cpu"),
                        "and a primed one names the layout of its state");

        SosFilter<Tensor> filter(design);
        const std::string unprimed = streamed(filter);
        std::cout << "\tSosFilter<torch::Tensor> before priming: " << unprimed << std::endl;
        failed |= check(contains(unprimed, "SosFilter over SosParameters sampleRateHz=1000 sections=2"),
                        "an unprimed SosFilter names the class and the design");
        failed |= check(contains(unprimed, "state [1] s1=undefined"), "and its state as undefined");
        (void)filter.filter(torch::full({ 4 }, std::numeric_limits<double>::quiet_NaN(), torch::kDouble));
        const std::string primed = streamed(filter);
        std::cout << "\tSosFilter<torch::Tensor> after a NaN sample: " << primed << std::endl;
        failed |= check(contains(primed, "state [1] s1=kDouble[4] on cpu") && contains(primed, "lastInputFinite=false"),
                        "a primed one names the layout of its state and the non-finite flag");

        const SosParameters<Tensor> stacked = stackedDesign(
            { parametersFromGolden(goldens::sosFilterCases[3]), parametersFromGolden(goldens::sosFilterCases[12]) });
        failed |= check(contains(streamed(stacked), "[0] b0=kDouble[2, 1] on cpu"),
                        "a per-channel design names the layout of its coefficients");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 14. filtfilt

    // Relative to the signal, as testFiltfilt measures it: worst 5.2e-13 there, and 1e-10 is its
    // tolerance; the tensor path is bit-equal to the double one, so it is held to the same.
    constexpr double scipyTolerance = 1e-10;

    [[nodiscard]] double scaleOf(const double* values, std::size_t length) {
        double scale{ 1.0 };
        for (std::size_t i = 0; i < length; ++i)
            scale = std::max(scale, std::abs(values[i]));
        return scale;
    }

    // One row per tick, one column per element.
    [[nodiscard]] std::vector<std::vector<double>> elementsOfSeries(const std::vector<Tensor>& series) {
        std::vector<std::vector<double>> elements;
        elements.reserve(series.size());
        for (const Tensor& tick : series)
            elements.push_back(elementsOf<double>(tick));
        return elements;
    }

    int runFiltfiltMatchesScipyAndDouble() {
        bool failed{ false };
        BitComparison againstDouble;
        double worst{ 0.0 };
        std::string worstName;
        std::size_t compared{ 0 };

        // The six designs at the default odd padding, with the four signals as the elements of one
        // [4] batch, so that one filtfilt call answers for all four.
        const double* const inputs[]{ goldens::constantInput, goldens::rampInput, goldens::sineInput,
                                      goldens::noiseInput };
        const char* const inputNames[]{ "constant", "ramp", "sine", "noise" };
        std::vector<std::vector<double>> signals;
        for (const double* input : inputs)
            signals.push_back(fromGolden<double>(input, goldens::offlineLength));
        const std::vector<Tensor> batch = seriesOf(signals, { 4 });
        for (std::size_t index = 0; index < goldens::filtfiltCaseCount; ++index) {
            const goldens::FiltfiltCase& golden = goldens::filtfiltCases[index];
            const SosParameters<double> design = parametersFromGolden(golden.sections, golden.sectionCount);
            const SosFilter<Tensor> tensor(convertParameters<Tensor>(design));
            const SosFilter<double> reference(design);
            failed |= check(tensor.getDefaultPadLength() == golden.padLength
                                && tensor.getDefaultPadLength() == reference.getDefaultPadLength(),
                            std::string("the default pad length for ") + golden.name + " is scipy's "
                                + std::to_string(golden.padLength) + ", measured "
                                + std::to_string(tensor.getDefaultPadLength()));
            const std::vector<std::vector<double>> got = elementsOfSeries(tensor.filtfilt(batch));
            const double* const outputs[]{ golden.constantOutput, golden.rampOutput, golden.sineOutput,
                                           golden.noiseOutput };
            for (std::size_t s = 0; s < signals.size(); ++s) {
                const std::vector<double> want(reference.filtfilt(signals[s]));
                double caseWorst{ 0.0 };
                for (std::size_t n = 0; n < got.size(); ++n) {
                    compareBits(againstDouble, got[n][s], want[n]);
                    caseWorst = std::max(caseWorst, std::abs(got[n][s] - outputs[s][n]));
                }
                caseWorst /= scaleOf(outputs[s], got.size());
                if (caseWorst > worst) {
                    worst = caseWorst;
                    worstName = std::string(golden.name) + " on " + inputNames[s];
                }
                ++compared;
                failed |= checkClose(caseWorst, 0.0, scipyTolerance,
                                     std::string("filtfilt matches scipy.signal.sosfiltfilt for ") + golden.name
                                         + " on " + inputNames[s]);
            }
        }

        // The other three pad modes, on a [2] batch of the ramp and the noise.
        std::vector<std::vector<double>> padModeSignals{
            fromGolden<double>(goldens::rampInput, goldens::padModeSignalLength),
            fromGolden<double>(goldens::noiseInput, goldens::padModeSignalLength) };
        const std::vector<Tensor> padModeBatch = seriesOf(padModeSignals, { 2 });
        for (std::size_t index = 0; index < goldens::padModeCaseCount; ++index) {
            const goldens::PadModeCase& golden = goldens::padModeCases[index];
            const PadMode padMode = (std::strcmp(golden.padMode, "even") == 0)       ? PadMode::Even
                                    : (std::strcmp(golden.padMode, "constant") == 0) ? PadMode::Constant
                                                                                     : PadMode::None;
            const SosParameters<double> design = parametersFromGolden(golden.sections, golden.sectionCount);
            const SosFilter<Tensor> tensor(convertParameters<Tensor>(design));
            const SosFilter<double> reference(design);
            const std::vector<std::vector<double>> got = elementsOfSeries(tensor.filtfilt(padModeBatch, padMode));
            const double* const outputs[]{ golden.rampOutput, golden.noiseOutput };
            for (std::size_t s = 0; s < padModeSignals.size(); ++s) {
                const std::vector<double> want(reference.filtfilt(padModeSignals[s], padMode));
                double caseWorst{ 0.0 };
                for (std::size_t n = 0; n < got.size(); ++n) {
                    compareBits(againstDouble, got[n][s], want[n]);
                    caseWorst = std::max(caseWorst, std::abs(got[n][s] - outputs[s][n]));
                }
                caseWorst /= scaleOf(outputs[s], got.size());
                if (caseWorst > worst) {
                    worst = caseWorst;
                    worstName = std::string(golden.name) + " " + golden.padMode;
                }
                ++compared;
                failed |= checkClose(caseWorst, 0.0, scipyTolerance,
                                     std::string("filtfilt with ") + golden.padMode + " padding matches scipy for "
                                         + golden.name);
            }
        }

        std::size_t padLengthsRight{ 0 };
        for (std::size_t index = 0; index < goldens::padLengthCaseCount; ++index) {
            const goldens::PadLengthCase& golden = goldens::padLengthCases[index];
            const SosParameters<double> design = parametersFromGolden(golden.sections, golden.sectionCount);
            const SosFilter<Tensor> tensor(convertParameters<Tensor>(design));
            padLengthsRight += (tensor.getDefaultPadLength() == golden.padLength
                                && tensor.getDefaultPadLength() == SosFilter<double>(design).getDefaultPadLength())
                                   ? 1
                                   : 0;
        }
        failed |= check(padLengthsRight == goldens::padLengthCaseCount,
                        "the default pad length is scipy's and the double filter's for all eight pad-length "
                        "designs, measured " + std::to_string(padLengthsRight));

        std::cout << "\t" << compared << " design-and-signal pairs, worst error relative to the signal "
                  << atFullPrecision(worst) << " (" << worstName << ")" << std::endl;
        failed |= check(compared == 42, "six designs times four signals and nine pad-mode cases times two, "
                                        "measured " + std::to_string(compared));
        failed |= checkBitEqual(againstDouble, "and every sample equals SosFilter<double>::filtfilt");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 15. filtfilt is const

    int runFiltfiltDoesNotDisturbStreamingState() {
        bool failed{ false };
        const SosParameters<Tensor> design = convertParameters<Tensor>(
            parametersFromGolden(goldens::filtfiltCases[2].sections, goldens::filtfiltCases[2].sectionCount));
        const std::vector<Tensor> series = seriesOf(distinctStreams(1, 3), { 3 });

        SosFilter<Tensor> streaming(design);
        SosFilter<Tensor> undisturbed(design);
        for (std::size_t n = 0; n < 100; ++n) {
            (void)streaming.filter(series[n]);
            (void)undisturbed.filter(series[n]);
        }

        const std::vector<Tensor> firstHundred(series.begin(), series.begin() + 100);
        const std::vector<Tensor> zeroLag(streaming.filtfilt(firstHundred));
        failed |= check(zeroLag.size() == firstHundred.size(), "the zero-lag pass returns one sample per sample");
        // A batch of another layout than the stream's: the scratch copy is reseeded from it.
        const std::vector<Tensor> wider(streaming.filtfilt(seriesOf(distinctStreams(2, 5), { 2, 5 })));
        failed |= check(wider.front().sizes() == torch::IntArrayRef({ 2, 5 }),
                        "and a [2, 5] batch goes through a filter streaming [3] samples");

        std::size_t moved{ 0 };
        for (std::size_t k = 0; k < streaming.getSectionCount(); ++k) {
            if (!torch::equal(streaming.getSections()[k].getState1(), undisturbed.getSections()[k].getState1())
                || !torch::equal(streaming.getSections()[k].getState2(), undisturbed.getSections()[k].getState2()))
                ++moved;
        }
        failed |= check(moved == 0, "every state word of the streaming filter is untouched, sections that moved "
                                        + std::to_string(moved));

        std::size_t differences{ 0 };
        for (std::size_t n = 100; n < series.size(); ++n) {
            if (!torch::equal(streaming.filter(series[n]), undisturbed.filter(series[n])))
                ++differences;
        }
        failed |= check(differences == 0, "so the rest of the stream is what it would have been, differing samples "
                                              + std::to_string(differences));

        // The control that says the comparison could have failed.
        streaming.resetState();
        failed |= check(!torch::equal(streaming.filter(series[0]), undisturbed.filter(series[0])),
                        "while a filter that HAD been reset produces a different next sample");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 16. The gradient through the state

    int runGradientIsTheImpulseResponse() {
        bool failed{ false };
        constexpr std::size_t ticks = goldens::impulseLength;
        const std::int64_t width = static_cast<std::int64_t>(ticks);
        double worst{ 0.0 }, worstCut{ 0.0 };
        std::size_t cutGradients{ 0 };
        std::string worstName;

        for (std::size_t index = 0; index < goldens::sosFilterCaseCount; ++index) {
            const goldens::SosFilterCase& golden = goldens::sosFilterCases[index];
            const SosParameters<Tensor> design = convertParameters<Tensor>(parametersFromGolden(golden));
            // Element m of a [128] batch carries x_0 at tick 0 and zero after, and the loss is the
            // sum over n of element n of y_n. The elements are independent, so dL/dx_0[m] is
            // dy_m/dx_0, the impulse response at m, and one backward pass gives all 128 of them.
            const auto gradient = [&](bool truncate, bool detachAfterFirst) {
                SosFilter<Tensor> filter(design);
                filter.setTruncateStateGradient(truncate);
                const Tensor x0 = torch::ones({ width }, torch::kDouble).requires_grad_(true);
                const Tensor zero = torch::zeros({ width }, torch::kDouble);
                Tensor loss = torch::zeros({}, torch::kDouble);
                for (std::size_t n = 0; n < ticks; ++n) {
                    loss = loss + filter.filter(n == 0 ? x0 : zero)[static_cast<std::int64_t>(n)];
                    if (n == 0 && detachAfterFirst)
                        filter.detachState();
                }
                loss.backward();
                return elementsOf<double>(x0.grad());
            };

            const std::vector<double> throughState = gradient(false, false);
            double caseWorst{ 0.0 };
            for (std::size_t n = 0; n < ticks; ++n)
                caseWorst = std::max(caseWorst, std::abs(throughState[n] - golden.impulseResponse[n]));
            if (caseWorst > worst) {
                worst = caseWorst;
                worstName = golden.name;
            }
            failed |= checkClose(caseWorst, 0.0, 1e-12,
                                 std::string("dy_n/dx_0 is scipy's impulse response h[n] for ") + golden.name);

            // Truncating, or detaching after the first sample, leaves only the direct path: h[0] at
            // n = 0 and nothing after.
            for (const std::vector<double>& cut : { gradient(true, false), gradient(false, true) }) {
                worstCut = std::max(worstCut, std::abs(cut[0] - golden.impulseResponse[0]));
                for (std::size_t n = 1; n < ticks; ++n)
                    cutGradients += (cut[n] == 0.0) ? 0 : 1;
            }
        }
        std::cout << "\tworst |dy_n/dx_0 - h[n]| over 15 cascades and 128 lags: " << atFullPrecision(worst) << " ("
                  << worstName << ")" << std::endl;
        failed |= checkClose(worstCut, 0.0, 1e-12, "with the state cut, dy_0/dx_0 is still h[0]");
        failed |= check(cutGradients == 0, "and dy_n/dx_0 is exactly 0 for every n >= 1, under truncation and "
                                           "after detachState, non-zero gradients "
                                               + std::to_string(cutGradients));

        // Truncation cuts a seeded state too: it is a function of the coefficients as well as of the
        // seed. With the state cut, the first output of a one-section cascade is b0 x plus a constant,
        // so of the five coefficients only b0 takes a gradient from it, and that gradient is sum(x);
        // and the held output, all a NaN sample returns, takes none.
        const std::vector<double> seedLevels{ 700.0, -3.25, 1.0 };
        const Tensor seed = tensorOf(seedLevels, { 3 });
        const Tensor allNan = torch::full({ 3 }, std::numeric_limits<double>::quiet_NaN(), torch::kDouble);
        const auto trainable = torch::TensorOptions(torch::kDouble).requires_grad(true);
        SosFilter<Tensor> live(convertParameters<Tensor>(twoSectionDesign()));
        const SosParameters<Tensor> twoSections = convertParameters<Tensor>(twoSectionDesign(), trainable);
        SosFilter<Tensor> truncated(twoSections);
        truncated.setTruncateStateGradient(true);
        live.resetState(seed);
        truncated.resetState(seed);
        std::size_t liveWords{ 0 };
        BitComparison seededValues;
        for (std::size_t k = 0; k < truncated.getSectionCount(); ++k) {
            const Biquad<Tensor>& section = truncated.getSections()[k];
            liveWords += (section.getState1().requires_grad() ? 1 : 0) + (section.getState2().requires_grad() ? 1 : 0);
            compareBits(seededValues, section.getState1(), elementsOf<double>(live.getSections()[k].getState1()));
            compareBits(seededValues, section.getState2(), elementsOf<double>(live.getSections()[k].getState2()));
        }
        const Tensor held = truncated.filter(allNan);
        compareBits(seededValues, held, elementsOf<double>(live.filter(allNan)));
        held.sum().backward();
        for (const BiquadCoefficients<Tensor>& c : twoSections.sections) {
            for (const Tensor& coefficient : { c.b0, c.b1, c.b2, c.a1, c.a2 })
                liveWords += (coefficient.grad().defined() && coefficient.grad().item<double>() != 0.0) ? 1 : 0;
        }
        failed |= check(liveWords == 0, "truncating, resetState(steadyValue) leaves neither a seeded state nor the "
                                        "held output in the graph of trainable coefficients, live ones "
                                            + std::to_string(liveWords));
        failed |= checkBitEqual(seededValues, "and seeds the same values as without truncation");

        const SosParameters<Tensor> oneSection =
            convertParameters<Tensor>(parametersFromGolden(goldens::sosFilterCases[1]), trainable);
        SosFilter<Tensor> first(oneSection);
        first.setTruncateStateGradient(true);
        first.resetState(seed);
        const Tensor x = tensorOf(std::vector<double>{ 0.5, 2.0, -1.25 }, { 3 });
        first.filter(x).sum().backward();
        const BiquadCoefficients<Tensor>& c = oneSection.sections[0];
        std::size_t throughTheSeed{ 0 };
        for (const Tensor& coefficient : { c.b1, c.b2, c.a1, c.a2 })
            throughTheSeed += (coefficient.grad().defined() && coefficient.grad().item<double>() != 0.0) ? 1 : 0;
        failed |= check(throughTheSeed == 0, "and dy_0/d(b1, b2, a1, a2) is 0 after a truncated seeding, non-zero "
                                             + std::to_string(throughTheSeed) + " of 4");
        failed |= checkClose(c.b0.grad().item<double>(), 1.25, 0.0, "while dy_0/db0 is sum(x) exactly");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 17. Central differences

    int runGradientsMatchCentralDifferences() {
        bool failed{ false };
        const SosParameters<double> design =
            parametersFromGolden(goldens::filtfiltCases[1].sections, goldens::filtfiltCases[1].sectionCount);
        constexpr std::int64_t length = 64;
        constexpr double h = 1e-6;
        constexpr double eps = std::numeric_limits<double>::epsilon();
        std::vector<double> input(static_cast<std::size_t>(length)), weight(static_cast<std::size_t>(length));
        for (std::size_t n = 0; n < input.size(); ++n) {
            input[n] = 5.0 + goldens::noiseInput[n];
            weight[n] = 1.0 + static_cast<double>(n % 7) / 7.0;
        }
        const Tensor x = tensorOf(input, { length, 1 });
        const Tensor w = tensorOf(weight, { length, 1 });

        const auto causalLoss = [&](const SosParameters<Tensor>& parameters, const Tensor& samples) {
            SosFilter<Tensor> filter(parameters);
            return (torch::stack(filter.pass(samples.unbind(0))) * w).sum();
        };
        const auto zeroLagLoss = [&](const SosParameters<Tensor>& parameters, const Tensor& samples) {
            const SosFilter<Tensor> filter(parameters);
            return (torch::stack(filter.filtfilt(samples.unbind(0))) * w).sum();
        };
        // The same L through SosFilter<long double>, whose 64-bit significand leaves its rounding at
        // 2^-11 of the double path's: the reference for what one evaluation of L rounds away.
        const SosParameters<long double> wideDesign = convertParameters<long double>(design);
        const auto referenceLoss = [&](bool zeroLag, const std::vector<double>& samples) {
            SosFilter<long double> filter(wideDesign);
            const std::vector<long double> wide(samples.begin(), samples.end());
            const std::vector<long double> out = zeroLag ? filter.filtfilt(wide) : filter.pass(wide);
            long double sum{ 0.0L };
            for (std::size_t n = 0; n < out.size(); ++n)
                sum += static_cast<long double>(weight[n]) * out[n];
            return sum;
        };

        // L is linear in x, so L at a unit impulse at k IS dL/dx_k, which the long double filter
        // gives to its own precision: the oracle for autograd, at 1e-12 of max(1, |dL/dx_k|), the
        // tolerance of gradientIsTheImpulseResponse made relative because dL/dx_k through filtfilt
        // reaches 90 near the ends, where every pad sample carries 2 x_0. Measured worst 1.7e-15
        // causal and 1.4e-14 through filtfilt.
        //
        // And a central difference of a linear L has no truncation error: it is the gradient plus
        // (r+ - r-) / step, where r is the rounding of one evaluation of L and the step is the one
        // the sample really took. The bound is twice (|r+| + |r-|) / step, with r measured against
        // the long double L, plus the autograd allowance. A bound of 10 eps |L| / h, which assumes L
        // is rounded once, is exceeded 2.9 times causal and 25 times through filtfilt: the
        // recursion carries every rounding through its poles. This check illustrates that and adds
        // no power beyond the oracle: |D - g| <= |r+ - r-| / step + |g* - g|, so it cannot fail
        // while the oracle passes. Where long double is double (MSVC), r cannot be measured and it
        // is skipped; the oracle still holds there, its own rounding far below 1e-12.
        constexpr bool roundingIsMeasurable = std::numeric_limits<long double>::digits > std::numeric_limits<double>::digits;
        const SosParameters<Tensor> fixed = convertParameters<Tensor>(design);
        constexpr double autogradTolerance = 1e-12;
        const auto checkSamples = [&](const auto& loss, bool zeroLag, const std::string& what) {
            bool sampleFailed{ false };
            const Tensor live = x.clone().requires_grad_(true);
            loss(fixed, live).backward();
            const std::vector<double> gradient = elementsOf<double>(live.grad());
            double worstAutograd{ 0.0 }, worstRatio{ 0.0 }, worstError{ 0.0 }, worstAllowed{ 0.0 };
            double worstOnceRounded{ 0.0 };
            std::size_t worstAt{ 0 }, worstAutogradAt{ 0 };
            torch::NoGradGuard noGrad;
            for (std::size_t k = 0; k < input.size(); ++k) {
                std::vector<double> impulse(input.size(), 0.0);
                impulse[k] = 1.0;
                const double exact = static_cast<double>(referenceLoss(zeroLag, impulse));
                const double autogradAllowed = autogradTolerance * std::max(1.0, std::abs(exact));
                if (std::abs(gradient[k] - exact) / autogradAllowed > worstAutograd) {
                    worstAutograd = std::abs(gradient[k] - exact) / autogradAllowed;
                    worstAutogradAt = k;
                }

                std::vector<double> up(input), down(input);
                up[k] = input[k] + h;
                down[k] = input[k] - h;
                const double lossUp = loss(fixed, tensorOf(up, { length, 1 })).template item<double>();
                const double lossDown = loss(fixed, tensorOf(down, { length, 1 })).template item<double>();
                const double step = up[k] - down[k];
                const double centralDifference = (lossUp - lossDown) / step;
                const double roundingUp = std::abs(static_cast<double>(lossUp - referenceLoss(zeroLag, up)));
                const double roundingDown = std::abs(static_cast<double>(lossDown - referenceLoss(zeroLag, down)));
                const double allowed = 2.0 * (roundingUp + roundingDown) / step + autogradAllowed;
                const double error = std::abs(gradient[k] - centralDifference);
                if (error / allowed > worstRatio) {
                    worstRatio = error / allowed;
                    worstError = error;
                    worstAllowed = allowed;
                    worstAt = k;
                }
                worstOnceRounded =
                    std::max(worstOnceRounded,
                             error / (10.0 * eps * std::max(std::abs(lossUp), std::abs(lossDown)) / h));
            }
            sampleFailed |= check(worstAutograd <= 1.0,
                                  what + ": autograd is dL/dx_k, L at a unit impulse at k in long double, at "
                                         "every one of the " + std::to_string(input.size()) + " samples, worst at "
                                         + atFullPrecision(worstAutograd) + " of its tolerance, at sample "
                                         + std::to_string(worstAutogradAt) + " where dL/dx_k is "
                                         + atFullPrecision(gradient[worstAutogradAt]));
            if (!roundingIsMeasurable) {
                std::cout << "\t" << what << ": long double is double here, so the rounding of L cannot be "
                                              "measured and the central-difference bound is not checked" << std::endl;
                return sampleFailed;
            }
            std::cout << "\t" << what << ": worst |autograd - central difference| " << atFullPrecision(worstError)
                      << " at sample " << worstAt << ", where the derived bound is " << atFullPrecision(worstAllowed)
                      << "; 10 eps |L| / h is exceeded up to " << atFullPrecision(worstOnceRounded) << " times"
                      << std::endl;
            sampleFailed |= check(worstRatio <= 1.0, what + ": central differences at h = 1e-6 agree within the "
                                                            "derived bound at every sample, worst at "
                                                            + atFullPrecision(worstRatio) + " of it");
            return sampleFailed;
        };
        failed |= checkSamples(causalLoss, false, "causal");
        failed |= checkSamples(zeroLagLoss, true, "through filtfilt, both ends included");

        // Coefficients, causal from rest and through filtfilt, where each pass is seeded with a steady
        // state computed from the coefficients, a dependence the gradient has to carry too. L is not
        // linear in a1, so a central difference D(h) is also off by its h^2 term: at a relative step
        // of 1e-6 that is 3.9e-6 of dL/da1 through filtfilt, shrinking 100 times per decade of h.
        // (4 D(h) - D(2h)) / 3 removes it, leaving h^4, and is held to 1e-6 relative.
        const auto coefficientCheck = [&](const auto& loss, const auto& coefficientOf, const std::string& name) {
            const SosParameters<Tensor> trainable =
                convertParameters<Tensor>(design, torch::TensorOptions(torch::kDouble).requires_grad(true));
            loss(trainable, x).backward();
            const double autograd = coefficientOf(trainable.sections[0]).grad().template item<double>();
            torch::NoGradGuard noGrad;
            const double value = coefficientOf(design.sections[0]);
            const auto centralDifference = [&](double relativeStep) {
                SosParameters<double> up(design), down(design);
                coefficientOf(up.sections[0]) = value + relativeStep * std::abs(value);
                coefficientOf(down.sections[0]) = value - relativeStep * std::abs(value);
                const double lossUp = loss(convertParameters<Tensor>(up), x).template item<double>();
                const double lossDown = loss(convertParameters<Tensor>(down), x).template item<double>();
                return (lossUp - lossDown) / (coefficientOf(up.sections[0]) - coefficientOf(down.sections[0]));
            };
            const double plain = centralDifference(1e-6);
            const double extrapolated = (4.0 * plain - centralDifference(2e-6)) / 3.0;
            return checkCloseRel(autograd, extrapolated, 1e-6,
                                 "dL/d" + name + " of section 0 agrees with a central difference at a relative step "
                                 "of 1e-6, extrapolated (the plain one is off by "
                                     + atFullPrecision(std::abs(plain - autograd) / std::abs(autograd)) + ")");
        };
        const auto b0 = [](auto& c) -> auto& { return c.b0; };
        const auto a1 = [](auto& c) -> auto& { return c.a1; };
        failed |= coefficientCheck(causalLoss, b0, "b0, causal,");
        failed |= coefficientCheck(causalLoss, a1, "a1, causal,");
        failed |= coefficientCheck(zeroLagLoss, b0, "b0 through filtfilt and its seeds,");
        failed |= coefficientCheck(zeroLagLoss, a1, "a1 through filtfilt and its seeds,");

        // A streaming filter that truncates its state gradient, reused for a zero-lag pass: filtfilt
        // runs on a copy, and the copy must not truncate, or the gradient keeps only the lag-0 path.
        const auto zeroLagGradient = [&](bool truncate) {
            SosFilter<Tensor> filter(fixed);
            filter.setTruncateStateGradient(truncate);
            const Tensor live = x.clone().requires_grad_(true);
            (torch::stack(filter.filtfilt(live.unbind(0))) * w).sum().backward();
            failed |= check(filter.getTruncateStateGradient() == truncate, "filtfilt leaves the filter's own flag alone");
            return elementsOf<double>(live.grad());
        };
        BitComparison truncating;
        compareBits(truncating, tensorOf(zeroLagGradient(true), { length }), zeroLagGradient(false));
        failed |= checkBitEqual(truncating, "dL/dx through filtfilt is the same whether or not the filter "
                                            "truncates its state gradient");
        return failed ? 1 : 0;
    }

    // ---------------------------------------------------------------------------------------------
    // 18. NaN and the gradient

    int runNonFiniteInputNeverReachesTheGradient() {
        bool failed{ false };
        const SosParameters<Tensor> design =
            convertParameters<Tensor>(twoSectionDesign(), torch::TensorOptions(torch::kDouble).requires_grad(true));
        constexpr std::int64_t length = 64;
        constexpr std::int64_t width = 4;
        std::vector<double> values(static_cast<std::size_t>(length * width)), weights(values.size());
        for (std::size_t i = 0; i < values.size(); ++i) {
            values[i] = goldens::noiseInput[i % goldens::noiseLength];
            weights[i] = 1.0 + static_cast<double>(i % 5) / 5.0;
        }
        const std::size_t badAt[]{ 10 * width + 1, 20 * width + 3, 20 * width + 0, 40 * width + 2, 41 * width + 2 };
        values[badAt[0]] = std::numeric_limits<double>::quiet_NaN();
        values[badAt[1]] = std::numeric_limits<double>::infinity();
        values[badAt[2]] = -std::numeric_limits<double>::infinity();
        values[badAt[3]] = std::numeric_limits<double>::quiet_NaN();
        values[badAt[4]] = std::numeric_limits<double>::quiet_NaN();
        const Tensor x = tensorOf(values, { length, width }).requires_grad_(true);
        const Tensor w = tensorOf(weights, { length, width });

        SosFilter<Tensor> filter(design);
        const Tensor loss = (torch::stack(filter.pass(x.unbind(0))) * w).sum();
        loss.backward();
        failed |= check(std::isfinite(loss.item<double>()), "the loss over a series with five non-finite samples is "
                                                            "finite, " + atFullPrecision(loss.item<double>()));

        const std::vector<double> inputGradient = elementsOf<double>(x.grad());
        std::size_t nonFinite{ 0 }, nonZero{ 0 };
        for (double g : inputGradient) {
            nonFinite += std::isfinite(g) ? 0 : 1;
            nonZero += (g != 0.0) ? 1 : 0;
        }
        failed |= check(nonFinite == 0, "every input gradient is finite, non-finite " + std::to_string(nonFinite));
        failed |= check(nonZero + std::size(badAt) == inputGradient.size(),
                        "and every one is non-zero except at the five held samples, non-zero "
                            + std::to_string(nonZero) + " of " + std::to_string(inputGradient.size()));
        BitComparison atBad;
        for (std::size_t i : badAt)
            compareBits(atBad, inputGradient[i], 0.0);
        failed |= checkBitEqual(atBad, "the gradient at each held sample is exactly +0");

        // The values, not only their finiteness. With the non-finite samples held where they are, L
        // is still linear in the finite ones, and zero when they are all zero, so dL/dx at a finite
        // sample is L of a unit impulse there: SosFilter<long double> fed each element's stream
        // with the same samples held gives it, at the oracle tolerance of
        // gradientsMatchCentralDifferences. A guarded path that cut the graph through a held state
        // would leave every sample before the hold short of the gradient that crosses it.
        const SosParameters<long double> wideDesign = convertParameters<long double>(twoSectionDesign());
        double worstHeld{ 0.0 };
        std::size_t worstHeldAt{ 0 }, finiteCompared{ 0 };
        for (std::size_t e = 0; e < static_cast<std::size_t>(width); ++e) {
            for (std::size_t n = 0; n < static_cast<std::size_t>(length); ++n) {
                const std::size_t at = n * static_cast<std::size_t>(width) + e;
                if (!std::isfinite(values[at]))
                    continue;
                std::vector<long double> impulse(static_cast<std::size_t>(length), 0.0L);
                for (std::size_t m = 0; m < impulse.size(); ++m) {
                    const double sample = values[m * static_cast<std::size_t>(width) + e];
                    if (!std::isfinite(sample))
                        impulse[m] = static_cast<long double>(sample);
                }
                impulse[n] = 1.0L;
                SosFilter<long double> reference(wideDesign);
                const std::vector<long double> response = reference.pass(impulse);
                long double exact{ 0.0L };
                for (std::size_t m = 0; m < response.size(); ++m)
                    exact += static_cast<long double>(weights[m * static_cast<std::size_t>(width) + e]) * response[m];
                const double error = std::abs(inputGradient[at] - static_cast<double>(exact))
                                     / (1e-12 * std::max(1.0, std::abs(static_cast<double>(exact))));
                ++finiteCompared;
                if (error > worstHeld) {
                    worstHeld = error;
                    worstHeldAt = at;
                }
            }
        }
        failed |= check(finiteCompared == 251 && worstHeld <= 1.0,
                        "every one of the " + std::to_string(finiteCompared) + " finite samples' gradients is L "
                        "of a unit impulse there with the same samples held, worst at " + atFullPrecision(worstHeld)
                            + " of its tolerance, at tick " + std::to_string(worstHeldAt / width) + " of element "
                            + std::to_string(worstHeldAt % width));

        std::size_t coefficientsChecked{ 0 }, coefficientsNonFinite{ 0 };
        for (const BiquadCoefficients<Tensor>& c : design.sections) {
            for (const Tensor& coefficient : { c.b0, c.b1, c.b2, c.a1, c.a2 }) {
                ++coefficientsChecked;
                const Tensor g = coefficient.grad();
                coefficientsNonFinite += (g.defined() && std::isfinite(g.item<double>())) ? 0 : 1;
            }
        }
        failed |= check(coefficientsChecked == 10 && coefficientsNonFinite == 0,
                        "and so is the gradient of every one of the ten coefficients, non-finite or missing "
                            + std::to_string(coefficientsNonFinite));
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "instantiatesForTensor", &runInstantiatesForTensor },
        { "convertsADesignBitForBit", &runConvertsADesignBitForBit },
        { "rejectsInvalidTensorParameters", &runRejectsInvalidTensorParameters },
        { "matchesScipyOnEveryGolden", &runMatchesScipyOnEveryGolden },
        { "matchesDoubleBitForBit", &runMatchesDoubleBitForBit },
        { "perChannelCoefficientsBroadcast", &runPerChannelCoefficientsBroadcast },
        { "steadyStateMatchesDoubleAndScipyZi", &runSteadyStateMatchesDoubleAndScipyZi },
        { "holdsNonFiniteElementwise", &runHoldsNonFiniteElementwise },
        { "refusesAnotherLayout", &runRefusesAnotherLayout },
        { "refusesCoefficientsThatGrowTheSample", &runRefusesCoefficientsThatGrowTheSample },
        { "floatTensorMatchesFloat", &runFloatTensorMatchesFloat },
        { "biquadMatchesDoubleBitForBit", &runBiquadMatchesDoubleBitForBit },
        { "streamsTensorFilters", &runStreamsTensorFilters },
        { "filtfiltMatchesScipyAndDouble", &runFiltfiltMatchesScipyAndDouble },
        { "filtfiltDoesNotDisturbStreamingState", &runFiltfiltDoesNotDisturbStreamingState },
        { "gradientIsTheImpulseResponse", &runGradientIsTheImpulseResponse },
        { "gradientsMatchCentralDifferences", &runGradientsMatchCentralDifferences },
        { "nonFiniteInputNeverReachesTheGradient", &runNonFiniteInputNeverReachesTheGradient },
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
