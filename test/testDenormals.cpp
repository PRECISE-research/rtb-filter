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

// The opt-in denormal guard.
//
// The oracle is IEEE 754 itself, not a golden: a product of two normal numbers whose exact result
// is below the smallest normal is a subnormal number, and the whole claim of this class is that
// inside its scope that same product is zero instead and that the previous mode comes back
// afterwards. Every operand is read through a volatile, so the multiply happens at run time on the
// machine running the test rather than in the compiler's own arithmetic, which has no MXCSR.
//
// WHAT IS NOT ASSERTED HERE: the speed. The measurement that says the guard is worth taking on this
// CPU -- 3.8x on a burst followed by 30000 zeros, 25x on the samples where the state is subnormal
// -- is recorded in Denormals.h. A wall-clock assertion on a shared machine fails for reasons that
// have nothing to do with the code, so what this suite pins is the MECHANISM the measurement rests
// on: that the state really does spend samples in the subnormal range, and that the guard really
// does remove them.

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

    // A product of two NORMAL numbers whose exact result is subnormal: flush-to-zero is about the
    // RESULT, so this is the probe the FTZ bit acts on and the DAZ bit does not. Both operands
    // have to be normal for that to hold, which is why they are this far apart: the smallest
    // normal double is 2.2250738585072014e-308, so an operand of 1e-308 is itself subnormal and a
    // probe built on one is a second DAZ probe that comes out zero with FTZ clear. 1e-200 and
    // 1e-120 are normal and their exact product 1e-320 is subnormal.
    [[nodiscard]] double subnormalResult() {
        volatile double small = 1e-200;
        volatile double scale = 1e-120;
        return small * scale;
    }

    // A SUBNORMAL operand scaled up to a normal result: denormals-are-zero is about the operands,
    // so this is zero only when the DAZ bit is set, and is untouched by FTZ alone.
    [[nodiscard]] double normalResultFromSubnormalOperand(double subnormalOperand) {
        volatile double operand = subnormalOperand;
        volatile double scale = 1e300;
        return operand * scale;
    }

    // scipy.signal.butter(2, 6, fs=1000, output='sos'): the flagship design, and narrow enough that
    // its state takes tens of thousands of samples to decay, which is the case the guard is for.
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

    // One impulse, then silence. Exactly the case a recursive filter meets when an acquisition goes
    // quiet: the state never reaches zero by arithmetic, it decays into the subnormal range first.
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

        double inside{ 0.0 };
        double dazInside{ 0.0 };
        std::uint64_t insideWord{ 0 };
        {
            const ScopedDenormalsAreZero guard;
            inside = subnormalResult();
            dazInside = normalResultFromSubnormalOperand(subnormalOperand);
            insideWord = ScopedDenormalsAreZero::getControlWord();
        }

        // isSupported() is not taken on trust: it is checked against what the machine actually did.
        // A build that lands on the no-op path must say so AND must leave the arithmetic alone; a
        // build that claims support must really flush. Either half alone would pass for a guard
        // that quietly did nothing on a platform it claimed.
        const std::uint64_t flushBits = ScopedDenormalsAreZero::getFlushBits();
        if (ScopedDenormalsAreZero::isSupported()) {
            failed |= checkClose(inside, 0.0, 0.0,
                                 "inside the scope the same underflowing product is exactly zero");
            failed |= checkClose(dazInside, 0.0, 0.0,
                                 "and a subnormal operand scaled to a normal result is zero too, so "
                                 "DAZ is set and not only FTZ");
            // The bits are also checked where they live, as a second witness to the arithmetic
            // above rather than as a substitute for it. Measured on a 12th Gen Intel Core i7-1265U
            // by driving MXCSR by hand: with FTZ set and DAZ clear, 1e-200 * 1e-120 is 0 and the
            // subnormal operand scaled back to a normal result survives as 4.94066e-19; with DAZ
            // set and FTZ clear it is the other way round, 9.99989e-321 and 0, so each probe above
            // fails on its own bit.
            //
            // Which bits those are is asked of the class and not read out of a macro of the header
            // under test: a #if on an implementation detail deletes its assertion silently the day
            // the detail is renamed, and leaves the case passing.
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

        // And the mode came back: the same expression is a subnormal again. Without this the case
        // would pass for a guard that set the mode and never restored it.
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
            // An inner scope restores what it found, which is the OUTER scope's mode and not the
            // mode the thread started with. A guard that restored a remembered default instead
            // would leave the outer scope silently switched off here.
            betweenScopes = ScopedDenormalsAreZero::getControlWord();
        }
        const std::uint64_t after = ScopedDenormalsAreZero::getControlWord();

        std::cout << "\tcontrol word before=" << before << " inside=" << insideOuter
                  << " nested=" << insideInner << " after the inner scope=" << betweenScopes
                  << " after=" << after << std::endl;

        if (ScopedDenormalsAreZero::isSupported()) {
            // The negative control for the whole case: unless the word really changes, "it was
            // restored" is a statement about a register nobody wrote.
            failed |= check(insideOuter != before,
                            "the control word changes inside the scope, before "
                                + std::to_string(before) + " inside " + std::to_string(insideOuter));
        }
        failed |= check(insideInner == insideOuter, "a nested guard leaves it where the outer one set it");
        failed |= check(betweenScopes == insideOuter,
                        "and restores the outer mode when it ends, not the thread's original");
        failed |= check(after == before, "and the outer guard restores the mode the thread started with");

        // An exception unwinding through the scope is the reason this is a destructor and not a
        // pair of calls: a filter loop that throws must not leave the caller's thread in
        // flush-to-zero mode for the rest of the program.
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

        // The mechanism the measurement in Denormals.h rests on. Measured 3544 subnormal-state
        // samples out of 30000 on this design, which is 12 per cent of a quiet period; the bound
        // below is loose because the exact count depends on how the last few bits of a decaying
        // state round, and the statement worth pinning is "hundreds of samples, not a handful".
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

        // What the guard COSTS in accuracy, stated as an assertion rather than as a promise.
        //
        // The natural bound -- "it moves nothing by more than the smallest normal number" -- is
        // FALSE, and measuring it is how that was found: the worst difference is 2.1098e-307, which
        // is 9.5 times the smallest normal. Flushing one state word to zero perturbs a recursion
        // whose next step is 1.9467*s1 + s2 with the two terms nearly cancelling, so the
        // perturbation is amplified for a few samples before it decays. What is true is that the
        // difference stays of the ORDER of the smallest normal: 1e-300 is four thousand times the
        // measured worst case and still 1e-296 of the impulse response's own peak of 3.46e-4. The
        // trade is that the output is IEEE-exact everywhere the answer is a normal number, and is
        // wrong by numbers no instrument, and no other part of a calculation, can represent as a
        // meaningful quantity.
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
            // Without this the bound above would also hold for a guard that did nothing at all.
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
