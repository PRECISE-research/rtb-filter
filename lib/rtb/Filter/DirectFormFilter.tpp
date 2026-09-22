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

#ifndef rtb_Filter_DirectFormFilter_tpp
#define rtb_Filter_DirectFormFilter_tpp

#include <algorithm>
#include <cassert>
#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <ostream>
#include <span>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "DirectFormFilter.h"

namespace rtb {
    namespace filter {

        namespace detail {

            // The same job as asText in SosFilter.tpp, and deliberately a second definition under a
            // different name: both headers are compiled into the same translation unit by the tests,
            // so one shared spelling would have to live in a header that neither of the two owns.
            // Every number in a diagnostic is printed at max_digits10 so that the value named in the
            // message is the value the caller passed and not a six-digit rounding of it.
            template <typename T>
            [[nodiscard]] inline std::string coefficientText(const std::complex<T>& value) {
                std::ostringstream stream;
                stream << std::setprecision(std::numeric_limits<T>::max_digits10)
                       << value.real() << (value.imag() < T{ 0 } ? " - " : " + ")
                       << std::abs(value.imag()) << "i";
                return stream.str();
            }

            template <typename T>
            [[nodiscard]] inline std::string realText(T value) {
                std::ostringstream stream;
                stream << std::setprecision(std::numeric_limits<T>::max_digits10) << value;
                return stream.str();
            }

            // A coefficient is real when its imaginary part is zero to within a relative tolerance,
            // and the tolerance is relative to the coefficient's own magnitude with a floor of one,
            // so that it means the same thing for a coefficient of 1e-6 as for one of 1e6. 1e-12
            // rather than the type's epsilon: a value that survived a bilinear transform and a
            // polynomial multiplication carries a few ulps of imaginary dirt, and a value that was
            // MEANT to be complex is never within twelve digits of the real axis by accident.
            //
            // The case this exists for is the one that must NOT throw: a consumer that declares its
            // coefficient vectors as std::vector<std::complex<double>> and fills them with real
            // literals. Those have an imaginary part of exactly zero and are real.
            template <typename T>
            [[nodiscard]] inline bool isRealCoefficient(const std::complex<T>& value) noexcept {
                const T scale = std::max(T{ 1 }, std::abs(value.real()));
                return std::abs(value.imag()) <= static_cast<T>(1e-12) * scale;
            }

            // Both parts, and tested BEFORE the one above, because the two questions overlap in a
            // way that makes the diagnostic wrong otherwise: an infinite real part divided by a[0]
            // leaves a NaN in the imaginary part on both compilers here, so an infinity that was
            // never complex arrives at isRealCoefficient as "inf + nani" and is reported as a
            // complex coefficient.
            template <typename T>
            [[nodiscard]] inline bool isFiniteCoefficient(const std::complex<T>& value) noexcept {
                return std::isfinite(value.real()) && std::isfinite(value.imag());
            }
        }// namespace detail

        template <std::floating_point T>
        DirectFormFilter<T>::DirectFormFilter(const TransferFunction<T>& tf) {
            setTransferFunction(tf);
        }

        template <std::floating_point T>
        void DirectFormFilter<T>::setTransferFunction(const TransferFunction<T>& tf) {
            const std::size_t numeratorSize = tf.getNumeratorSize();
            const std::size_t denominatorSize = tf.getDenominatorSize();
            // An empty polynomial has no leading coefficient to normalise by and no difference
            // equation to run; Polynomial reports its order as SIZE_MAX for one, which is how it
            // used to reach the sample loop.
            if (numeratorSize == 0)
                throw std::invalid_argument("DirectFormFilter::setTransferFunction: the numerator must not be "
                                            "empty, got numeratorSize=0");
            if (denominatorSize == 0)
                throw std::invalid_argument("DirectFormFilter::setTransferFunction: the denominator must not be "
                                            "empty, got denominatorSize=0");

            const std::size_t width = std::max(numeratorSize, denominatorSize);
            std::vector<T> numerator(width, T{});
            std::vector<T> denominator(width, T{});
            for (std::size_t i = 0; i < numeratorSize; ++i) {
                const std::complex<T> value = tf.getNumeratorCoefficient(i);
                if (!detail::isFiniteCoefficient(value))
                    throw std::invalid_argument("DirectFormFilter::setTransferFunction: every numerator "
                                                "coefficient must be finite, got b[" + std::to_string(i)
                                                + "]=" + detail::coefficientText(value));
                if (!detail::isRealCoefficient(value))
                    throw std::invalid_argument("DirectFormFilter::setTransferFunction: run-time filtering is "
                                                "real-valued, but numerator coefficient b[" + std::to_string(i)
                                                + "] is not real, got " + detail::coefficientText(value));
                numerator[i] = value.real();
            }
            for (std::size_t i = 0; i < denominatorSize; ++i) {
                const std::complex<T> value = tf.getDenominatorCoefficient(i);
                if (!detail::isFiniteCoefficient(value))
                    throw std::invalid_argument("DirectFormFilter::setTransferFunction: every denominator "
                                                "coefficient must be finite, got a[" + std::to_string(i)
                                                + "]=" + detail::coefficientText(value));
                if (!detail::isRealCoefficient(value))
                    throw std::invalid_argument("DirectFormFilter::setTransferFunction: run-time filtering is "
                                                "real-valued, but denominator coefficient a[" + std::to_string(i)
                                                + "] is not real, got " + detail::coefficientText(value));
                denominator[i] = value.real();
            }

            // Dividing through by a[0] is what makes the recursion above a difference equation for
            // y[n] rather than for a[0]*y[n]. TransferFunction normalises already, so this is
            // normally a division by exactly 1; it is done anyway so that the invariant a[0] == 1
            // belongs to this class and not to the argument's history.
            //
            // Which is also why the coefficients are tested for finiteness where they are read and
            // not after this division: a design whose leading coefficient is subnormal has already
            // been divided through by it before it gets here -- a[0] = 1e-320 under a numerator of
            // 1 arrives as b[0] = inf -- so the overflow is a coefficient of this transfer function
            // and is named as one above.
            //
            // Zero is all that is left to test here: a non-finite a[0] was refused as a coefficient
            // by the loop above, and TransferFunction::normalize() skips its division when a[0] is
            // zero rather than throwing, so a zero one arrives unnormalised and only this stops it.
            const T leading = denominator[0];
            if (leading == T{})
                throw std::invalid_argument("DirectFormFilter::setTransferFunction: the leading denominator "
                                            "coefficient must not be zero, got a[0]="
                                            + detail::realText(leading));
            for (std::size_t i = 0; i < width; ++i) {
                numerator[i] /= leading;
                denominator[i] /= leading;
            }
            denominator[0] = T{ 1 };

            // Everything is allocated before anything is stored, and the stores are moves, so a
            // std::bad_alloc leaves the filter describing the design it already had rather than one
            // its coefficients do not implement.
            TransferFunction<T> validated = tf;
            std::vector<T> newState(width - 1, T{});

            tf_ = std::move(validated);
            b_ = std::move(numerator);
            a_ = std::move(denominator);
            s_ = std::move(newState);
            resetState();
        }

        template <std::floating_point T>
        T DirectFormFilter<T>::filter(T x) noexcept {
            if (!std::isfinite(x)) {
                lastInputFinite_ = false;
                return lastOutput_;
            }
            lastInputFinite_ = true;
            const std::size_t n = s_.size();
            if (n == 0) {
                // A pure gain has no state at all, and the loop below would read b_[1].
                lastOutput_ = b_[0] * x;
                return lastOutput_;
            }
            const T y = b_[0] * x + s_[0];
            for (std::size_t k = 0; k + 1 < n; ++k)
                s_[k] = b_[k + 1] * x + s_[k + 1] - a_[k + 1] * y;
            s_[n - 1] = b_[n] * x - a_[n] * y;
            lastOutput_ = y;
            return y;
        }

        template <std::floating_point T>
        void DirectFormFilter<T>::process(std::span<const T> in, std::span<T> out) noexcept {
            assert(in.size() == out.size());
            // Sample i is read before sample i is written and no other sample is touched, which is
            // what makes this correct when the two spans are the same memory.
            for (std::size_t i = 0; i < in.size(); ++i)
                out[i] = filter(in[i]);
        }

        template <std::floating_point T>
        void DirectFormFilter<T>::process(std::span<T> samples) noexcept {
            process(std::span<const T>(samples), samples);
        }

        template <std::floating_point T>
        void DirectFormFilter<T>::resetState() noexcept {
            for (T& state : s_)
                state = T{};
            lastOutput_ = T{};
            lastInputFinite_ = true;
        }

        template <std::floating_point T>
        void DirectFormFilter<T>::resetState(T steadyValue) noexcept {
            T numeratorSum{};
            T denominatorSum{};
            for (std::size_t i = 0; i < b_.size(); ++i) {
                numeratorSum += b_[i];
                denominatorSum += a_[i];
            }
            const T settled = steadyValue * numeratorSum / denominatorSum;
            // One test for both ways a seed can be unusable, because both arrive here as a
            // non-finite settled value: a steadyValue that is itself a NaN or an infinity, which is
            // what a first-sample sensor dropout looks like, and a finite one through a filter whose
            // coefficient sums make the DC gain infinite. Either would be written straight into the
            // state and from there into every later output, while filter() saw nothing but finite
            // samples and isLastInputFinite() went on reporting true -- the one failure the
            // non-finite input policy exists to prevent, arriving through the door marked "I trust
            // this sample". A seed that cannot be used is no seed, so this falls back to rest.
            if (!std::isfinite(settled)) {
                resetState();
                return;
            }
            // Accumulated from the far end inwards, so that the sum over j > k is built once rather
            // than recomputed for every k: s[k] is s[k+1] plus this tap's own contribution.
            T running{};
            for (std::size_t k = s_.size(); k-- > 0;) {
                running += b_[k + 1] * steadyValue - a_[k + 1] * settled;
                s_[k] = running;
            }
            // The held output for a non-finite first sample is the settled one, not zero: a filter
            // that was told what it is starting from should not answer a dropout with 0.
            lastOutput_ = settled;
            lastInputFinite_ = true;
        }

        template <std::floating_point T>
        std::vector<T> DirectFormFilter<T>::pass(const std::vector<T>& values, InitialState initialState) {
            if (initialState == InitialState::SteadyState && !values.empty())
                resetState(values.front());
            else
                resetState();
            std::vector<T> filtered;
            filtered.reserve(values.size());
            for (T value : values)
                filtered.push_back(filter(value));
            return filtered;
        }

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const DirectFormFilter<T>& filter) {
            // A newline and not std::endl: this writes a whole object, and when the caller wants it
            // on disk is the caller's to decide, as it is for every other stream operator here.
            os << filter.getTransferFunction();
            os << "State\n";
            os << "s: ";
            for (T state : filter.getState())
                os << state << " ";
            os << "\n";
            os << "lastInputFinite=" << (filter.isLastInputFinite() ? "true" : "false") << "\n";
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
