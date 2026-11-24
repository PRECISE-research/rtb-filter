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

#ifndef rtb_Filter_TransferFunction_tpp
#define rtb_Filter_TransferFunction_tpp

#include <algorithm>
#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <iomanip>
#include <limits>
#include <numbers>
#include <ostream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "TransferFunction.h"

namespace rtb {
    namespace filter {

        template <std::floating_point T>
        std::string TransferFunction<T>::coefficientText(Complex value) {

            // At max_digits10: "1e-300" and "0" are different mistakes.
            std::ostringstream text;
            text << std::setprecision(std::numeric_limits<T>::max_digits10)
                 << "(" << value.real() << ", " << value.imag() << ")";
            return text.str();
        }

        template <std::floating_point T>
        void TransferFunction<T>::requireFiniteCoefficients(const Polynomial<T>& polynomial, const char* which) {

            for (std::size_t i{ 0 }; i < polynomial.getSize(); ++i) {
                const Complex coefficient{ polynomial.getCoefficient(i) };
                if (!std::isfinite(coefficient.real()) || !std::isfinite(coefficient.imag()))
                    throw std::invalid_argument(std::string("TransferFunction: every ") + which
                                                + " coefficient must be finite, got " + which + "["
                                                + std::to_string(i) + "]="
                                                + coefficientText(coefficient));
            }
        }

        template <std::floating_point T>
        void TransferFunction<T>::validate() const {

            requireFiniteCoefficients(numerator_, "numerator");
            requireFiniteCoefficients(denominator_, "denominator");

            const Complex leading{ denominator_.getCoefficient(0) };
            double largest{ 0. };
            for (std::size_t i{ 0 }; i < denominator_.getSize(); ++i)
                largest = std::max(largest, static_cast<double>(std::abs(denominator_.getCoefficient(i))));

            if (std::abs(leading) == T{ 0 })
                throw std::invalid_argument("TransferFunction: the denominator's leading coefficient "
                                            "must not be zero, got a0=" + coefficientText(leading));

            // Relative, not absolute: a denominator scaled by 1e-300 throughout is a perfectly good
            // one, while an a0 below eps of the largest coefficient is a zero that round-off moved.
            const double smallest{ static_cast<double>(std::numeric_limits<T>::epsilon()) * largest };
            if (static_cast<double>(std::abs(leading)) < smallest) {
                std::ostringstream largestText;
                largestText << std::setprecision(std::numeric_limits<T>::max_digits10) << largest;
                throw std::invalid_argument("TransferFunction: the denominator's leading coefficient is "
                                            "below the rounding error of the largest one, got a0="
                                            + coefficientText(leading)
                                            + " against max|a|=" + largestText.str());
            }
        }

        template <std::floating_point T>
        void  TransferFunction<T>::normalize() {

            // No zero test: validate() has already refused a leading coefficient too small to
            // divide by.
            Complex const normalFactor(getDenominatorCoefficient(0));
            numerator_.divideByScalar(normalFactor);
            denominator_.divideByScalar(normalFactor);
        }

        // Two designs put in series were sampled at one rate or at the other, never at neither.
        template <std::floating_point T>
        double TransferFunction<T>::combineSamplingFrequencies(double left, double right) {

            // A non-finite value first, and separately: two NaNs are not two different rates.
            if (!std::isfinite(left) || !std::isfinite(right)) {
                std::ostringstream text;
                text << std::setprecision(std::numeric_limits<double>::max_digits10)
                     << "TransferFunction: a sampling frequency must be a finite number, got "
                     << left << " and " << right;
                throw std::invalid_argument(text.str());
            }
            // Zero is "not stated", so the rate that is stated wins rather than counting as a
            // disagreement.
            if (left == 0.)
                return right;
            if (right == 0.)
                return left;

            // Relative and not ==, because a rate is as often computed as written: 1.0 / 0.0005 is
            // 2000.0000000000005 against a literal 2000. 1e-9 relative is a millihertz at 1 MHz.
            if (std::abs(left - right) <= 1e-9 * std::max(std::abs(left), std::abs(right)))
                return left;

            std::ostringstream text;
            text << std::setprecision(std::numeric_limits<double>::max_digits10)
                 << "TransferFunction: cascaded transfer functions must agree on the sampling "
                    "frequency, got " << left << " and " << right;
            throw std::invalid_argument(text.str());
        }

        template <std::floating_point T>
        std::size_t TransferFunction<T>::firstComplexCoefficient(const Polynomial<T>& polynomial) noexcept {

            // 4096 ulp of T rather than a constant: measured by expanding Butterworth poles one
            // root at a time, the imaginary part left where zero belongs is 0.03 to 0.22 ulp at
            // orders 4 to 10 in float as in double, so a constant tuned to double refuses float
            // designs that are real by construction. 4096 ulp is 9.1e-13 for double and 4.9e-4 for
            // float.
            for (std::size_t i{ 0 }; i < polynomial.getSize(); ++i) {
                const Complex coefficient{ polynomial.getCoefficient(i) };
                const T bound{ T{ 4096 } * std::numeric_limits<T>::epsilon()
                               * std::max(T{ 1 }, std::abs(coefficient.real())) };
                if (std::abs(coefficient.imag()) > bound)
                    return i;
            }
            return everyCoefficientIsReal;
        }

        template <std::floating_point T>
        void TransferFunction<T>::cacheRealCoefficients() {

            numeratorComplexIndex_ = firstComplexCoefficient(numerator_);
            denominatorComplexIndex_ = firstComplexCoefficient(denominator_);

            realNumerator_.clear();
            realDenominator_.clear();
            if (numeratorComplexIndex_ == everyCoefficientIsReal) {
                realNumerator_.reserve(numerator_.getSize());
                for (std::size_t i{ 0 }; i < numerator_.getSize(); ++i)
                    realNumerator_.push_back(numerator_.getCoefficient(i).real());
            }
            if (denominatorComplexIndex_ == everyCoefficientIsReal) {
                realDenominator_.reserve(denominator_.getSize());
                for (std::size_t i{ 0 }; i < denominator_.getSize(); ++i)
                    realDenominator_.push_back(denominator_.getCoefficient(i).real());
            }
        }

        template <std::floating_point T>
        void TransferFunction<T>::requireReal(const Polynomial<T>& polynomial,
                                              std::size_t complexIndex,
                                              const char* which) {

            if (complexIndex != everyCoefficientIsReal)
                throw std::invalid_argument(std::string("TransferFunction: the ") + which
                                            + " has a genuinely complex coefficient, got " + which + "["
                                            + std::to_string(complexIndex) + "]="
                                            + coefficientText(polynomial.getCoefficient(complexIndex)));
        }

        template <std::floating_point T>
        const std::vector<T>& TransferFunction<T>::getRealNumerator() const {

            requireReal(numerator_, numeratorComplexIndex_, "numerator");
            return realNumerator_;
        }

        template <std::floating_point T>
        const std::vector<T>& TransferFunction<T>::getRealDenominator() const {

            requireReal(denominator_, denominatorComplexIndex_, "denominator");
            return realDenominator_;
        }

        template <std::floating_point T>
        TransferFunction<T>  TransferFunction<T>::operator* (const TransferFunction<T>& tf) const {

            return TransferFunction<T>(numerator_*tf.numerator_, denominator_*tf.denominator_,
                                       combineSamplingFrequencies(samplingFrequency_, tf.samplingFrequency_));
        }

        // Evaluated at z^-1 = exp(-jw), which is what H(z) on the unit circle means once the
        // coefficients are indexed by delay. Measured on b = {1, 0.5j}, a = {1, -0.3 + 0.2j} at
        // w = 0.12566370614359174: scipy.signal.freqz gives |H| = 1.5334738, arg H = +0.1229965 rad.
        template <std::floating_point T>
        typename TransferFunction<T>::Complex TransferFunction<T>::getResponseAt(double radiansPerSample) const {

            // cos and -sin rather than exp(Complex(0, -w)): the same two numbers, and no exponential.
            const Complex zInverse(static_cast<T>(std::cos(radiansPerSample)),
                                   static_cast<T>(-std::sin(radiansPerSample)));
            return numerator_.evaluateAt(zInverse) / denominator_.evaluateAt(zInverse);
        }

        // Floored at 1e-20, which is -400 dB: a transmission zero makes |H| exactly zero and
        // log10(0) is -inf, and -400 dB is 380 dB below anything a double filter can resolve.
        template <std::floating_point T>
        double TransferFunction<T>::decibels(Complex response) {

            constexpr double smallestGain{ 1e-20 };
            return 20 * std::log10(std::max(static_cast<double>(std::abs(response)), smallestGain));
        }

        template <std::floating_point T>
        double TransferFunction<T>::getGainAt(double radiansPerSample) const {

            return decibels(getResponseAt(radiansPerSample));
        }

        template <std::floating_point T>
        double TransferFunction<T>::getPhaseAt(double radiansPerSample) const {

            return static_cast<double>(std::arg(getResponseAt(radiansPerSample)));
        }

        template <std::floating_point T>
        void TransferFunction<T>::getBode(std::vector<double>& xValues, std::vector<double>& gain, std::vector<double>& phase) const {

            // The grid is one point per hertz strictly below Nyquist, so it is empty for any rate of
            // 2 Hz or less. Bounded above because the loop counts to ceil(fs/2) in an integer, which
            // is undefined from 2*2^32 up: measured, fs = 9e9 gave 205032704 points on MSVC 14.44.
            constexpr double largestSamplingFrequency{ 1e9 };
            if (!(samplingFrequency_ > 2.) || samplingFrequency_ > largestSamplingFrequency) {
                std::ostringstream text;
                text << std::setprecision(std::numeric_limits<double>::max_digits10)
                     << "TransferFunction: getBode needs a sampling frequency above 2 Hz and at most "
                     << largestSamplingFrequency << " Hz, got samplingFrequency=" << samplingFrequency_;
                throw std::invalid_argument(text.str());
            }

            xValues.clear();
            gain.clear();
            phase.clear();

            const std::size_t pointCount{ static_cast<std::size_t>(std::ceil(samplingFrequency_ / 2.)) };
            for (std::size_t i{ 1 }; i < pointCount; ++i) {
                double w{ 2 * std::numbers::pi / samplingFrequency_ * static_cast<double>(i) };
                const Complex response{ getResponseAt(w) };
                xValues.push_back(static_cast<double>(i));
                gain.push_back(decibels(response));
                phase.push_back(static_cast<double>(std::arg(response)));
            }
        }

        template <std::floating_point U>
        std::ostream& operator<<(std::ostream& os, const TransferFunction<U>& tf) {

            os << "Num: " << tf.numerator_ << "\n";
            os << "Den: " << tf.denominator_ << "\n";
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
