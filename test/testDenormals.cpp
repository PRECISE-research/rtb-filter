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

// The opt-in denormal guard. The oracle is IEEE 754 itself, and every operand is read through a
// volatile so the multiply happens at run time. The speed is measured in Denormals.h, not here.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

#include "rtb/Filter/Biquad.h"
#include "rtb/Filter/Denormals.h"
#include "rtb/Filter/Types.h"
#include "support/Check.h"

using namespace rtb::filter;
using namespace rtb::test;

namespace {

    // Taking and dropping the mode cannot throw: it is a register write.
    static_assert(std::is_nothrow_default_constructible_v<ScopedDenormalsAreZero>);
    static_assert(std::is_nothrow_destructible_v<ScopedDenormalsAreZero>);
    // Copying or moving one would restore the same saved mode twice.
    static_assert(!std::is_copy_constructible_v<ScopedDenormalsAreZero>);
    static_assert(!std::is_move_constructible_v<ScopedDenormalsAreZero>);
    static_assert(noexcept(ScopedDenormalsAreZero::getControlWord()));
    static_assert(noexcept(ScopedDenormalsAreZero::getFlushBits()));
    // Which bits the guard sets is a property of the build, not of the run.
    static_assert(ScopedDenormalsAreZero::getFlushBits() == 0 || ScopedDenormalsAreZero::isSupported());

    // Flush-to-zero is about the RESULT, so both operands have to be normal: the smallest normal
    // double is 2.2250738585072014e-308, and 1e-200 * 1e-120 is an exact 1e-320.
    [[nodiscard]] double subnormalResult() {
        volatile double small = 1e-200;
        volatile double scale = 1e-120;
        return small * scale;
    }

    // Denormals-are-zero is about the operands, so this is zero only when the DAZ bit is set.
    [[nodiscard]] double normalResultFromSubnormalOperand(double subnormalOperand) {
        volatile double operand = subnormalOperand;
        volatile double scale = 1e300;
        return operand * scale;
    }

    // scipy.signal.butter(2, 6, fs=1000, output='sos'), narrow enough to decay for a long time.
    [[nodiscard]] BiquadCoefficients<double> design() {
        return BiquadCoefficients<double>{ 0.00034605039306804346, 0.00069210078613608691,
                                           0.00034605039306804346, -1.9467269991440905,
                                           0.94811120071636265 };
    }

    constexpr std::size_t quietSamples = 30000;

    struct BurstResult {
        std::vector<double> output;
        std::size_t subnormalStateSamples{ 0 };
        std::size_t samplesUntilStateIsZero{ quietSamples + 1 };
    };

    // One impulse, then silence: the state decays into the subnormal range before it reaches zero.
    [[nodiscard]] BurstResult runBurst() {
        BurstResult result;
        result.output.reserve(quietSamples + 1);
        Biquad<double> biquad(design());
        result.output.push_back(biquad.filter(1.0));
        for (std::size_t i = 0; i < quietSamples; ++i) {
            result.output.push_back(biquad.filter(0.0));
            const bool subnormal = std::fpclassify(biquad.getState1()) == FP_SUBNORMAL
                                   || std::fpclassify(biquad.getState2()) == FP_SUBNORMAL;
            if (subnormal)
                ++result.subnormalStateSamples;
            if (biquad.getState1() == 0.0 && biquad.getState2() == 0.0
                && result.samplesUntilStateIsZero == quietSamples + 1)
                result.samplesUntilStateIsZero = i + 1;
        }
        return result;
    }

    int runSubnormalArithmeticIsFlushed() {
        bool failed{ false };
        const double smallestNormal = std::numeric_limits<double>::min();

        const double outsideBefore = subnormalResult();
        failed |= check(std::fpclassify(outsideBefore) == FP_SUBNORMAL,
                        "outside the scope a product that underflows is a subnormal number, got "
                            + atFullPrecision(outsideBefore));
        failed |= check(outsideBefore != 0.0, "and is not zero");
        failed |= check(std::abs(outsideBefore) < smallestNormal,
                        "which is below the smallest normal " + atFullPrecision(smallestNormal));

        const double subnormalOperand = std::numeric_limits<double>::denorm_min() * 1e5;
        failed |= check(std::fpclassify(subnormalOperand) == FP_SUBNORMAL,
                        "and the DAZ probe really starts from a subnormal operand, got "
                            + atFullPrecision(subnormalOperand));
        const double dazOutsideBefore = normalResultFromSubnormalOperand(subnormalOperand);
        failed |= check(dazOutsideBefore != 0.0,
                        "scaling it back up to a normal result outside the scope gives "
                            + atFullPrecision(dazOutsideBefore));

        // Called through volatile pointers so the arithmetic cannot be scheduled before the guard
        // sets the mode: Clang 18 at -O3 did exactly that with the probes inlined, and reported the
        // product unflushed while the control word said otherwise.
        double (*volatile flushProbe)() = &subnormalResult;
        double (*volatile dazProbe)(double) = &normalResultFromSubnormalOperand;
        double inside{ 0.0 };
        double dazInside{ 0.0 };
        std::uint64_t insideWord{ 0 };
        {
            const ScopedDenormalsAreZero guard;
            inside = flushProbe();
            dazInside = dazProbe(subnormalOperand);
            insideWord = ScopedDenormalsAreZero::getControlWord();
        }

        // isSupported() is checked against what the machine did, not taken on trust.
        const std::uint64_t flushBits = ScopedDenormalsAreZero::getFlushBits();
        if (ScopedDenormalsAreZero::isSupported()) {
            failed |= checkClose(inside, 0.0, 0.0,
                                 "inside the scope the same underflowing product is exactly zero");
            failed |= checkClose(dazInside, 0.0, 0.0,
                                 "and a subnormal operand scaled to a normal result is zero too, so "
                                 "DAZ is set and not only FTZ");
            // Measured by driving MXCSR by hand on a 12th Gen Intel Core i7-1265U: with FTZ set
            // and DAZ clear the two probes above give 0 and 4.94066e-19, with DAZ set and FTZ clear
            // 9.99989e-321 and 0, so each probe fails on its own bit.
            failed |= check(flushBits != 0,
                            "a build that claims support names the bits it sets, got "
                                + std::to_string(flushBits));
            failed |= check((insideWord & flushBits) == flushBits,
                            "and every one of them is set inside the scope, control word "
                                + std::to_string(insideWord) + ", bits "
                                + std::to_string(flushBits));
        } else {
            failed |= check(inside == outsideBefore,
                            "this build has no control register, so the product is unchanged, got "
                                + atFullPrecision(inside));
            failed |= check(dazInside == dazOutsideBefore,
                            "and so is the subnormal operand, got " + atFullPrecision(dazInside));
            failed |= check(flushBits == 0,
                            "and there are no bits to set, got " + std::to_string(flushBits));
        }

        std::cout << "\tguard supported on this build: "
                  << (ScopedDenormalsAreZero::isSupported() ? "yes" : "no") << ", control word "
                  << ScopedDenormalsAreZero::getControlWord() << std::endl;

        // Without this the case would pass for a guard that set the mode and never restored it.
        const double outsideAfter = subnormalResult();
        failed |= check(std::fpclassify(outsideAfter) == FP_SUBNORMAL,
                        "after the scope the product is a subnormal number again, got "
                            + atFullPrecision(outsideAfter));
        failed |= checkClose(outsideAfter, outsideBefore, 0.0, "and is exactly the value it was before");
        return failed ? 1 : 0;
    }

    int runModeIsRestoredAfterTheScope() {
        bool failed{ false };
        const std::uint64_t before = ScopedDenormalsAreZero::getControlWord();
        std::uint64_t insideOuter{ 0 };
        std::uint64_t insideInner{ 0 };
        std::uint64_t betweenScopes{ 0 };
        {
            const ScopedDenormalsAreZero outer;
            insideOuter = ScopedDenormalsAreZero::getControlWord();
            {
                const ScopedDenormalsAreZero inner;
                insideInner = ScopedDenormalsAreZero::getControlWord();
            }
            // A guard that restored a default rather than what it found would switch the outer
            // scope off here.
            betweenScopes = ScopedDenormalsAreZero::getControlWord();
        }
        const std::uint64_t after = ScopedDenormalsAreZero::getControlWord();

        std::cout << "\tcontrol word before=" << before << " inside=" << insideOuter
                  << " nested=" << insideInner << " after the inner scope=" << betweenScopes
                  << " after=" << after << std::endl;

        if (ScopedDenormalsAreZero::isSupported()) {
            // Unless the word really changes, "it was restored" is about a register nobody wrote.
            failed |= check(insideOuter != before,
                            "the control word changes inside the scope, before "
                                + std::to_string(before) + " inside " + std::to_string(insideOuter));
        }
        failed |= check(insideInner == insideOuter, "a nested guard leaves it where the outer one set it");
        failed |= check(betweenScopes == insideOuter,
                        "and restores the outer mode when it ends, not the thread's original");
        failed |= check(after == before, "and the outer guard restores the mode the thread started with");

        // Why this is a destructor: a filter loop that throws must not leave the mode set.
        std::uint64_t duringThrow{ 0 };
        bool caught{ false };
        try {
            const ScopedDenormalsAreZero guard;
            duringThrow = ScopedDenormalsAreZero::getControlWord();
            throw std::runtime_error("unwind through the guard");
        } catch (const std::runtime_error&) {
            caught = true;
        }
        failed |= check(caught, "an exception thrown inside the scope propagates");
        failed |= check(ScopedDenormalsAreZero::getControlWord() == before,
                        "and the mode is restored while it unwinds, control word "
                            + std::to_string(ScopedDenormalsAreZero::getControlWord()));
        if (ScopedDenormalsAreZero::isSupported()) {
            failed |= check(duringThrow != before,
                            "with the mode really having been set before the throw, control word "
                                + std::to_string(duringThrow));
        }
        return failed ? 1 : 0;
    }

    int runBiquadOnlyChangesInTheSubnormalRange() {
        bool failed{ false };
        const double smallestNormal = std::numeric_limits<double>::min();

        const BurstResult plain = runBurst();
        BurstResult guarded;
        {
            const ScopedDenormalsAreZero guard;
            guarded = runBurst();
        }

        std::cout << "\tone impulse then " << quietSamples << " zeros: samples with a subnormal state "
                  << plain.subnormalStateSamples << " without the guard, "
                  << guarded.subnormalStateSamples << " with it; state reaches exactly zero after "
                  << plain.samplesUntilStateIsZero << " and " << guarded.samplesUntilStateIsZero
                  << " samples" << std::endl;

        // Measured 3544 subnormal-state samples out of 30000; the exact count depends on rounding.
        failed |= check(plain.subnormalStateSamples > 500,
                        "without the guard the state spends hundreds of samples in the subnormal "
                        "range, measured " + std::to_string(plain.subnormalStateSamples));
        if (ScopedDenormalsAreZero::isSupported()) {
            failed |= check(guarded.subnormalStateSamples == 0,
                            "inside the guard it spends none at all, measured "
                                + std::to_string(guarded.subnormalStateSamples));
            failed |= check(guarded.samplesUntilStateIsZero < plain.samplesUntilStateIsZero,
                            "and the state reaches exactly zero sooner, "
                                + std::to_string(guarded.samplesUntilStateIsZero) + " against "
                                + std::to_string(plain.samplesUntilStateIsZero) + " samples");
        }

        // What the guard costs in accuracy. Measured worst difference 2.1098e-307, which is 9.5
        // times the smallest normal, because flushing a state word perturbs a recursion whose two
        // terms nearly cancel; 1e-300 is four thousand times that and 1e-296 of the peak output.
        double worstDifference{ 0.0 };
        double peakOutput{ 0.0 };
        std::size_t differingSamples{ 0 };
        for (std::size_t i = 0; i < plain.output.size(); ++i) {
            const double difference = std::abs(plain.output[i] - guarded.output[i]);
            if (difference != 0.0)
                ++differingSamples;
            worstDifference = std::max(worstDifference, difference);
            peakOutput = std::max(peakOutput, std::abs(plain.output[i]));
        }
        failed |= check(worstDifference < 1e-300,
                        "the guard moves no output by as much as 1e-300, worst difference "
                            + atFullPrecision(worstDifference) + ", which is "
                            + atFullPrecision(worstDifference / smallestNormal)
                            + " times the smallest normal and "
                            + atFullPrecision(worstDifference / peakOutput)
                            + " of the peak output");
        if (ScopedDenormalsAreZero::isSupported()) {
            // Without this the bound above would hold for a guard that did nothing at all.
            failed |= check(differingSamples > 0,
                            "while it does change the output somewhere, differing samples "
                                + std::to_string(differingSamples));
        }
        return failed ? 1 : 0;
    }

    struct Case {
        const char* name;
        int (*run)();
    };

    constexpr Case cases[]{
        { "subnormalArithmeticIsFlushed", &runSubnormalArithmeticIsFlushed },
        { "modeIsRestoredAfterTheScope", &runModeIsRestoredAfterTheScope },
        { "biquadOnlyChangesInTheSubnormalRange", &runBiquadOnlyChangesInTheSubnormalRange },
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
