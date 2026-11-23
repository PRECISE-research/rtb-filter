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

#ifndef rtb_Filter_Biquad_h
#define rtb_Filter_Biquad_h

#include <cassert>
#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <ostream>
#include <span>
#include <type_traits>
#include <utility>

#include "Sample.h"
#include "Types.h"

namespace rtb {
    namespace filter {

        // One second-order section, in direct form II transposed.
        //
        //     y[n]  = b0*x[n] + s1
        //     s1    = b1*x[n] - a1*y[n] + s2
        //     s2    = b2*x[n] - a2*y[n]
        //
        // DF2T rather than DF1 or DF2 because it keeps its two accumulators at the scale of the
        // OUTPUT rather than of an intermediate, which is what makes a narrow-band low-pass usable
        // in float, and because it needs two state words instead of four. Cost per sample: 5
        // multiplies, 4 adds, 2 state loads and 2 state stores, no branch and no division.
        //
        // This is the raw atom, deliberately unguarded: filter() does not test its input for NaN or
        // infinity, does not bound-check and does not validate its coefficients. SosFilter is the
        // level that validates a design once at set-up and holds the last valid output for a
        // non-finite input; use Biquad directly only where both are already known to be sound. At
        // torch::Tensor (TensorSample.h) it does not check a sample's layout either, and its state
        // is primed with zeros of the first sample's.
        //
        // Distinct objects are safe to use from different threads; one object is not.
        template <Sample T = double>
        class Biquad {

        public:
            using Coefficients = BiquadCoefficients<T>;

            Biquad() = default;
            explicit Biquad(const Coefficients& coefficients) noexcept : c_(coefficients) { }

            // Does not touch the state, so a coefficient change mid-stream is continuous rather
            // than a jump back to zero; resetState() is the caller's to make.
            void setCoefficients(const Coefficients& coefficients) noexcept { c_ = coefficients; }
            [[nodiscard]] const Coefficients& getCoefficients() const noexcept { return c_; }

            T filter(T x) noexcept(std::floating_point<T>) {
                if constexpr (!std::floating_point<T>) {
                    if (!TensorOps<T>::isDefined(s1_))
                        s1_ = s2_ = TensorOps<T>::zerosLike(x);
                }
                const T y = c_.b0 * x + s1_;
                s1_ = c_.b1 * x - c_.a1 * y + s2_;
                s2_ = c_.b2 * x - c_.a2 * y;
                return y;
            }

            // Correct when out and in are the same memory: sample i is read before it is written.
            // A size mismatch is a programming error and not a run-time condition, so it is an
            // assert rather than a throw -- the sample loop is noexcept.
            void process(std::span<const T> in, std::span<T> out) noexcept(std::floating_point<T>) {
                assert(in.size() == out.size());
                for (std::size_t i = 0; i < in.size(); ++i)
                    out[i] = filter(in[i]);
            }

            void resetState() noexcept { s1_ = s2_ = T{}; }

            // Seed the state with the fixed point of the recursion for a constant input, so that the
            // very first output is already the settled one. For x0 = 1 this is
            // scipy.signal.lfilter_zi for the same section, to 4.4e-16 worst case over the goldens.
            // A section with 1 + a1 + a2 == 0 has a pole at z = 1 and no finite steady state, so the
            // division below produces an infinity; SosFilter refuses such a section at set-up.
            void resetState(T steadyValue) noexcept(std::floating_point<T>) {
                if constexpr (std::floating_point<T>) {
                    const T y = steadyValue * (c_.b0 + c_.b1 + c_.b2) / (T{ 1 } + c_.a1 + c_.a2);
                    s1_ = (c_.b1 + c_.b2) * steadyValue - (c_.a1 + c_.a2) * y;
                    s2_ = c_.b2 * steadyValue - c_.a2 * y;
                } else {
                    // 1.0 + a1 is bit-equal to T{ 1 } + a1 here, because the scalar takes the tensor's
                    // dtype and addition commutes. Not in the floating branch: at float it promotes.
                    const T y = steadyValue * (c_.b0 + c_.b1 + c_.b2) / (1.0 + c_.a1 + c_.a2);
                    s1_ = (c_.b1 + c_.b2) * steadyValue - (c_.a1 + c_.a2) * y;
                    s2_ = c_.b2 * steadyValue - c_.a2 * y;
                }
            }

            [[nodiscard]] T getState1() const noexcept { return s1_; }
            [[nodiscard]] T getState2() const noexcept { return s2_; }

            void setState(T state1, T state2) requires (!std::floating_point<T>) {
                s1_ = std::move(state1);
                s2_ = std::move(state2);
            }

            // Cuts the gradient at the state; the values do not change.
            void detachState() requires (!std::floating_point<T>) {
                if (TensorOps<T>::isDefined(s1_))
                    s1_ = TensorOps<T>::detach(s1_);
                if (TensorOps<T>::isDefined(s2_))
                    s2_ = TensorOps<T>::detach(s2_);
            }

            // H(z) at z = exp(j*radiansPerSample), evaluated in z^-1 by Horner. Always in double: a
            // float design evaluated in float would report the type's round-off as the filter's.
            [[nodiscard]] std::complex<double> getResponseAt(double radiansPerSample) const noexcept
                requires std::floating_point<T> {
                const std::complex<double> zInverse(std::cos(radiansPerSample), -std::sin(radiansPerSample));
                const std::complex<double> numerator =
                    static_cast<double>(c_.b0)
                    + zInverse * (static_cast<double>(c_.b1) + zInverse * static_cast<double>(c_.b2));
                const std::complex<double> denominator =
                    1.0 + zInverse * (static_cast<double>(c_.a1) + zInverse * static_cast<double>(c_.a2));
                return numerator / denominator;
            }

        private:
            Coefficients c_{};
            T s1_{}, s2_{};
        };

        // Pinned so that a state word or a virtual table added here fails the build rather than
        // slipping through as a slower filter.
        static_assert(std::is_trivially_copyable_v<Biquad<double>>);
        static_assert(std::is_trivially_copyable_v<Biquad<float>>);
        static_assert(sizeof(Biquad<double>) == 56, "Biquad<double> is five coefficients and two state words");
        static_assert(sizeof(Biquad<float>) == 28, "Biquad<float> is five coefficients and two state words");

        template <Sample T>
        std::ostream& operator<<(std::ostream& os, const Biquad<T>& biquad) {
            if constexpr (std::floating_point<T>) {
                os << "Biquad " << biquad.getCoefficients() << " s1=" << biquad.getState1()
                   << " s2=" << biquad.getState2();
            } else {
                os << "Biquad " << biquad.getCoefficients() << " s1=" << TensorOps<T>::describe(biquad.getState1())
                   << " s2=" << TensorOps<T>::describe(biquad.getState2());
            }
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
