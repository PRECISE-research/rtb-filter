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

        // Here rather than in Designer.h so that a filter carrying a design can say what kind it is
        // without including a designer.
        enum class Response { LowPass, HighPass, BandPass, BandStop };

        // How an offline pass extends a signal beyond its ends before filtering it. Odd is
        // scipy.signal.filtfilt's default and the only one that reproduces a trend across the
        // boundary; None leaves the signal alone and pays for it with an end transient.
        enum class PadMode { Odd, Even, Constant, None };

        // Zero is the default everywhere, because it is what a streaming filter does and so is the
        // only choice that makes an offline pass agree with a live one.
        enum class InitialState { Zero, SteadyState };

        // One second-order section, H(z) = (b0 + b1 z^-1 + b2 z^-2) / (1 + a1 z^-1 + a2 z^-2). a0
        // is not stored: it is 1 by construction, which is scipy's sos layout minus its a0 column.
        // A FIRST-ORDER section is this with b2 == a2 == 0, which is how an odd-order design
        // carries its unpaired real pole; nothing downstream needs to know which it is holding.
        template <std::floating_point T = double>
        struct BiquadCoefficients {
            T b0{ 1 }, b1{ 0 }, b2{ 0 }, a1{ 0 }, a2{ 0 };
        };

        // A complete cascade design, the currency between the designers and the run-time filters.
        // sampleRateHz is a double whatever the sample type: it describes the acquisition, not the
        // arithmetic.
        template <std::floating_point T = double>
        struct SosParameters {
            std::vector<BiquadCoefficients<T>> sections;
            double sampleRateHz{ 0.0 };
        };

        // The Jury (Schur-Cohn) stability condition for a second-order denominator: both poles lie
        // strictly inside the unit circle exactly when |a2| < 1 and |a1| < 1 + a2. Checked against
        // 400000 random (a1, a2) pairs with numpy.roots: zero mismatches. The agreement is
        // one-sided, and the half a caller depends on is the exact half -- NO section whose poles
        // reach the circle is ever called stable, while one within about 1e-12 of it can be
        // rejected. Per section there is nothing to root-find, which is why a cascade is never
        // expanded and root-found instead: at order 8 numpy.roots reports max|z| = 1.0029 for the
        // expanded 6 Hz at 2000 Hz denominator whose exact value is 0.9957, calling a stable filter
        // unstable.
        //
        // Four comparisons rather than std::abs, so that it is constexpr before C++23 and so that a
        // NaN coefficient answers false: every comparison against a NaN is false.
        template <std::floating_point T>
        [[nodiscard]] constexpr bool isStable(const BiquadCoefficients<T>& coefficients) noexcept {
            const T onePlusA2 = T{ 1 } + coefficients.a2;
            return coefficients.a2 > T{ -1 } && coefficients.a2 < T{ 1 }
                && coefficients.a1 < onePlusA2 && coefficients.a1 > -onePlusA2;
        }

        // A cascade is stable exactly when every section is. An empty one is vacuously stable;
        // whether an empty design is USABLE is a separate question, and SosFilter throws on it.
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
