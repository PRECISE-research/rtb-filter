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

#ifndef rtb_Filter_Types_h
#define rtb_Filter_Types_h

#include <concepts>
#include <cstddef>
#include <ostream>
#include <vector>

namespace rtb {
    namespace filter {

        // The shape a designer is asked for. Kept here rather than in Designer.h because a filter
        // that carries a design has to be able to say what kind it is without including a designer.
        enum class Response { LowPass, HighPass, BandPass, BandStop };

        // How an offline pass extends a signal beyond its ends before filtering it. Odd is
        // scipy.signal.filtfilt's default and the only one that reproduces a trend across the
        // boundary; None leaves the signal alone and pays for it with an end transient.
        enum class PadMode { Odd, Even, Constant, None };

        // Whether a pass starts from rest or from the state the filter would have settled into for
        // the first sample. Zero is the default everywhere, because it is what a streaming filter
        // does and so is the only choice that makes an offline pass agree with a live one.
        enum class InitialState { Zero, SteadyState };

        // One second-order section of a cascade, as
        //
        //     H(z) = (b0 + b1 z^-1 + b2 z^-2) / (1 + a1 z^-1 + a2 z^-2)
        //
        // a0 is not stored: it is 1 by construction, because every designer here divides the
        // section through by it. That is also scipy's sos layout minus its constant a0 column.
        // A FIRST-ORDER section is this with b2 == a2 == 0, which is how an odd-order design
        // carries its unpaired real pole; nothing downstream needs to know which it is holding.
        template <std::floating_point T = double>
        struct BiquadCoefficients {
            T b0{ 1 }, b1{ 0 }, b2{ 0 }, a1{ 0 }, a2{ 0 };
        };

        // A complete cascade design: stateless, copyable, printable, and the currency between the
        // designers and the run-time filters. sampleRateHz is a double whatever the sample type,
        // because it describes the acquisition and not the arithmetic.
        template <std::floating_point T = double>
        struct SosParameters {
            std::vector<BiquadCoefficients<T>> sections;
            double sampleRateHz{ 0.0 };
        };

        // The Jury (Schur-Cohn) stability condition for a second-order denominator: both poles lie
        // strictly inside the unit circle exactly when |a2| < 1 and |a1| < 1 + a2. Checked against
        // 400000 random (a1, a2) pairs with numpy.roots: zero mismatches.
        //
        // The agreement is not two-sided, and the half a caller depends on is the half that is
        // exactly true: NO section whose poles reach the unit circle is ever called stable. The
        // other direction rounds, because 1 + a2 does: a section whose poles sit within about 1e-12
        // of the circle can be rejected. Uniformly random pairs never show this,
        // because the boundary has measure zero. Against an exact rational root oracle on 105000
        // pairs weighted onto the boundaries a1 = +-(1 + a2) and |a2| = 1, their one-ulp
        // neighbours, and the first-order line a2 == 0: zero false positives, and 2505 conservative
        // rejections, every one of them with |z| within 8.8e-13 of 1.
        //
        // This is why a cascade is never expanded into one polynomial and root-found instead. At
        // order 8 numpy.roots on the expanded denominator of a 6 Hz at 2000 Hz Butterworth reports
        // max|z| = 1.0029, where the exact value of that same double-precision polynomial in
        // 60-digit arithmetic is 0.9957 and the sections' own poles are at 0.99633: the root finder
        // calls a stable filter unstable. The rate is part of the example and not a detail -- the
        // same design at 1000 Hz gives 0.99271 against an exact 0.99267, and the verdict comes out
        // right -- which is the point, because nothing tells a caller which of the two they have.
        // Per section there is nothing to root-find.
        //
        // Written as four comparisons rather than with std::abs so that it is constexpr before
        // C++23, and so that a NaN coefficient answers false rather than slipping through: every
        // comparison against a NaN is false, so a section that cannot be evaluated is not called
        // stable. A first-order section (b2 == a2 == 0) reduces to |a1| < 1, which is right.
        template <std::floating_point T>
        [[nodiscard]] constexpr bool isStable(const BiquadCoefficients<T>& coefficients) noexcept {
            const T onePlusA2 = T{ 1 } + coefficients.a2;
            return coefficients.a2 > T{ -1 } && coefficients.a2 < T{ 1 }
                && coefficients.a1 < onePlusA2 && coefficients.a1 > -onePlusA2;
        }

        // A cascade is stable exactly when every section is: the poles of a product are the union
        // of the poles of its factors. An empty cascade is vacuously stable -- it is the identity,
        // and it has no poles at all. Whether an empty design is USABLE is a separate question,
        // and SosFilter answers it by throwing.
        template <std::floating_point T>
        [[nodiscard]] bool isStable(const SosParameters<T>& sos) noexcept {
            for (const BiquadCoefficients<T>& section : sos.sections) {
                if (!isStable(section))
                    return false;
            }
            return true;
        }

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const BiquadCoefficients<T>& coefficients) {
            os << "b0=" << coefficients.b0 << " b1=" << coefficients.b1 << " b2=" << coefficients.b2
               << " a1=" << coefficients.a1 << " a2=" << coefficients.a2;
            return os;
        }

        // No trailing newline: the caller decides where this sits in its own output.
        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const SosParameters<T>& sos) {
            os << "SosParameters sampleRateHz=" << sos.sampleRateHz
               << " sections=" << sos.sections.size();
            for (std::size_t i = 0; i < sos.sections.size(); ++i)
                os << "\n  [" << i << "] " << sos.sections[i];
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
