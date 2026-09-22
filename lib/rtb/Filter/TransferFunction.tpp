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

            // At max_digits10, because the values these messages carry are the ones somebody has to
            // recognise in their own source: "1e-300" and "0" are different mistakes.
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

        // A denominator whose leading coefficient is zero is not a transfer function. normalize()
        // used to test for exactly that and then silently skip the normalisation, so the object went
        // on to answer questions about a filter nobody had asked for: a0 = 0 means the recurrence
        // has no y[n] term at all.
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

            // Relative, not absolute. A denominator scaled by 1e-300 throughout is a perfectly good
            // one and normalising by it is exact; an a0 below eps of the largest coefficient carries
            // no information about the design, because adding it to that largest coefficient does
            // not change it, so it is a zero that round-off moved -- and dividing the rest of the
            // design by it multiplies them by 1e16 or more.
            //
            // The message says exactly that, and not "too small to normalise by", which is false for
            // the case that reaches this test from the other side: a denominator of {1, 1e300, 1e300}
            // has a0 = 1, which is exact and divides exactly. What is wrong with that one is the span
            // of its coefficients, and the test rejects it for the same reason -- an a0 that the rest
            // of the denominator cannot see.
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

            // No zero test: validate() has already refused a leading coefficient that is zero or
            // too small to divide by, so there is exactly one thing left to do here.
            Complex const normalFactor(getDenominatorCoefficient(0));
            numerator_.divideByScalar(normalFactor);
            denominator_.divideByScalar(normalFactor);
        }

        // Two designs put in series were sampled at one rate or at the other, never at neither.
        // The previous operator* dropped both and returned 0, so
        // butter<double>(2, 300, 2000) * TransferFunction<double>(bHighPass, aHighPass, 2000) --
        // how cometa_middleware builds its EMG band-pass -- came back saying it had no sampling
        // rate, and getBode on the result had no grid to walk.
        template <std::floating_point T>
        double TransferFunction<T>::combineSamplingFrequencies(double left, double right) {

            // A NaN or an infinity first, and separately, because it is not a disagreement: two
            // NaNs are not two different rates, they are one unusable value on each side, and
            // "must agree ..., got nan and nan" said the opposite of what is wrong.
            if (!std::isfinite(left) || !std::isfinite(right)) {
                std::ostringstream text;
                text << std::setprecision(std::numeric_limits<double>::max_digits10)
                     << "TransferFunction: a sampling frequency must be a finite number, got "
                     << left << " and " << right;
                throw std::invalid_argument(text.str());
            }
            // Zero is "not stated": it is what the two-argument constructor leaves behind, and what
            // the pasted-coefficient consumers never set. The rate that IS stated wins, rather than
            // the two of them counting as a disagreement.
            if (left == 0.)
                return right;
            if (right == 0.)
                return left;

            // Compared with a relative tolerance and not with ==, because a sampling rate is as
            // often computed as written: 1.0 / 0.0005 is 2000.0000000000005 and the literal on the
            // other side of a cascade is 2000, and one part in 1e16 is not a disagreement about
            // anything. 1e-9 relative is a millihertz at 1 MHz, far below the closest two rates
            // anyone would cascade and far above what arithmetic on the same rate can move it by.
            // The left one is returned, so the answer does not depend on which of two equal rates
            // the comparison happened to look at.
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

            // 4096 ulp of T, rather than a constant. Measured by expanding the poles of a
            // Butterworth one root at a time into a running product -- how a root-based designer
            // builds a denominator -- the imaginary part left where zero belongs is 6.9e-18 to
            // 4.2e-17 at orders 4 to 10 in double, and 3.7e-9 to 2.6e-8 in float: 0.03 to 0.22 ulp
            // of the type in BOTH cases, which is what says the bound belongs in ulp. A constant
            // tuned to double is 4000x too tight for float, and every one of those float designs
            // would be refused as complex although it is real by construction. 4096 ulp is
            // 9.1e-13 for double, which is where a 1e-12 bound was, and 4.9e-4 for float.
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

            // Only built when they are asked for by being real. A genuinely complex design keeps
            // its vectors empty and its index, which is what the accessor turns into a message.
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
        const std::vector<T>& TransferFunction<T>::requireReal(const std::vector<T>& cached,
                                                               const Polynomial<T>& polynomial,
                                                               std::size_t complexIndex,
                                                               const char* which) const {

            if (complexIndex != everyCoefficientIsReal)
                throw std::invalid_argument(std::string("TransferFunction: the ") + which
                                            + " has a genuinely complex coefficient, got " + which + "["
                                            + std::to_string(complexIndex) + "]="
                                            + coefficientText(polynomial.getCoefficient(complexIndex)));
            return cached;
        }

        template <std::floating_point T>
        const std::vector<T>& TransferFunction<T>::getRealNumerator() const {

            return requireReal(realNumerator_, numerator_, numeratorComplexIndex_, "numerator");
        }

        template <std::floating_point T>
        const std::vector<T>& TransferFunction<T>::getRealDenominator() const {

            return requireReal(realDenominator_, denominator_, denominatorComplexIndex_, "denominator");
        }

        template <std::floating_point T>
        TransferFunction<T>  TransferFunction<T>::operator* (const TransferFunction<T>& tf) const {

            return TransferFunction<T>(numerator_*tf.numerator_, denominator_*tf.denominator_,
                                       combineSamplingFrequencies(samplingFrequency_, tf.samplingFrequency_));
        }

        // Evaluated at z^-1 = exp(-jw), because that is what H(z) on the unit circle means once
        // the coefficients are indexed by delay: H(e^{jw}) = sum_k b_k e^{-jwk} / sum_k a_k e^{-jwk}.
        // The previous form evaluated the polynomials at exp(+jw) and getPhaseAt negated the answer
        // afterwards -- two errors that cancel exactly for real coefficients, where H(e^{-jw}) is the
        // conjugate of H(e^{+jw}), and do not cancel for complex ones. Measured on b = {1, 0.5j},
        // a = {1, -0.3 + 0.2j} at exactly w = 2*pi*20/1000 = 0.12566370614359174: scipy.signal.freqz
        // gives |H| = 1.5334738 and arg H = +0.1229965 rad, where the previous form returned
        // 1.5234253 and -0.2536208. Both pairs were re-measured at that w rather than copied: the
        // previous form's numbers are 1.5234260 and -0.2536187 at w = 0.12566, five decimal places,
        // which is a different point on the circle.
        //
        // The point on the circle is formed once and handed to both polynomials. It used to be built
        // twice per response, and getBode asked for the response four times per point.
        template <std::floating_point T>
        typename TransferFunction<T>::Complex TransferFunction<T>::getResponseAt(double radiansPerSample) const {

            // The angle is an angle in radians per sample and is always a double; the point it is
            // turned into is a std::complex<T>. Spelling that conversion out is what lets T be
            // float. cos and -sin rather than exp(Complex(0, -w)): the same two numbers, because
            // exp of a purely imaginary argument is exactly (cos, sin), and no exponential.
            const Complex zInverse(static_cast<T>(std::cos(radiansPerSample)),
                                   static_cast<T>(-std::sin(radiansPerSample)));
            return numerator_.evaluateAt(zInverse) / denominator_.evaluateAt(zInverse);
        }

        // Floored at 1e-20, which is -400 dB. A transmission zero makes |H| exactly zero -- a
        // notch at its own centre frequency, an FIR null, a comb tooth -- and log10(0) is -inf, so
        // the gain of a filter that does exactly what it was designed to do could not be plotted,
        // averaged or compared. -400 dB is 380 dB below anything a double-precision filter can
        // resolve, so nothing that was a number before is now a different number.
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

            // No negation. It was there to undo the sign of the exponent above, and with the
            // exponent right there is nothing to undo.
            return static_cast<double>(std::arg(getResponseAt(radiansPerSample)));
        }

        template <std::floating_point T>
        void TransferFunction<T>::getBode(std::vector<double>& xValues, std::vector<double>& gain, std::vector<double>& phase) const {

            // The grid is one point per hertz strictly below Nyquist, so it is empty for any rate
            // of 2 Hz or less, not just for a missing one: the loop below simply produced nothing
            // and the caller got three empty vectors and no reason. A transfer function built from
            // pasted coefficients has no rate at all unless the caller passed one, which is most of
            // them, and measured before this test existed, fs = 2, 1 and 0.5 each returned three
            // empty vectors without a word.
            //
            // Bounded above as well, because the loop counts to ceil(fs/2) in an integer: a rate at
            // or above 2*2^32 makes that conversion undefined -- measured, fs = 9e9 truncated to
            // 205032704 points on MSVC 14.44 -- and a rate just below it would append 4.29e9
            // doubles to each of three vectors. 1e9 Hz is five orders above anything this library
            // is asked to filter; a rate near the top of what is left asks for 5e8 points and runs
            // out of memory, which is a diagnosable failure rather than a wrong loop count.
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

            // One response per point. It used to call getGainAt and then getPhaseAt, each of which
            // evaluated both polynomials and built the point on the circle twice.
            const std::size_t pointCount{ static_cast<std::size_t>(std::ceil(samplingFrequency_ / 2.)) };
            for (std::size_t i{ 1 }; i < pointCount; ++i) {
                double w{ 2 * std::numbers::pi / samplingFrequency_ * i };
                const Complex response{ getResponseAt(w) };
                xValues.push_back(static_cast<double>(i));
                gain.push_back(decibels(response));
                phase.push_back(static_cast<double>(std::arg(response)));
            }
        }

        template <std::floating_point U>
        std::ostream& operator<<(std::ostream& os, const TransferFunction<U>& tf) {

            // A newline and not std::endl: when this reaches the disk is the caller's to decide.
            os << "Num: " << tf.numerator_ << "\n";
            os << "Den: " << tf.denominator_ << "\n";
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
