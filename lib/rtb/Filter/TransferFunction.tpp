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

            if (left == right)
                return left;
            // Zero is "not stated": it is what the two-argument constructor leaves behind, and what
            // the pasted-coefficient consumers never set. The rate that IS stated wins, rather than
            // the two of them counting as a disagreement.
            if (left == 0.)
                return right;
            if (right == 0.)
                return left;

            std::ostringstream text;
            text << std::setprecision(std::numeric_limits<double>::max_digits10)
                 << "TransferFunction: cascaded transfer functions must agree on the sampling "
                    "frequency, got " << left << " and " << right;
            throw std::invalid_argument(text.str());
        }

        template <std::floating_point T>
        TransferFunction<T>  TransferFunction<T>::operator* (const TransferFunction<T>& tf) const {

            return TransferFunction<T>(numerator_*tf.numerator_, denominator_*tf.denominator_,
                                       combineSamplingFrequencies(samplingFrequency_, tf.samplingFrequency_));
        }

        template <std::floating_point T>
        typename TransferFunction<T>::Complex TransferFunction<T>::getResponseAt(double w) const {

            // w is an angle in radians per sample and is always a double; the point it is turned
            // into is a std::complex<T>. Spelling that conversion out is what lets T be float.
            return numerator_.evaluateAt(std::exp(Complex(0, static_cast<T>(w))))
                 / denominator_.evaluateAt(std::exp(Complex(0, static_cast<T>(w))));
        }

        template <std::floating_point T>
        double TransferFunction<T>::getGainAt(double w) const {

            return 20 * std::log10(std::abs(getResponseAt(w)));
        }

        template <std::floating_point T>
        double TransferFunction<T>::getPhaseAt(double w) const {

            return -std::arg<T>(getResponseAt(w));
        }

        template <std::floating_point T>
        void TransferFunction<T>::getBode(std::vector<double>& xValues, std::vector<double>& gain, std::vector<double>& phase) const {

            xValues.clear();
            gain.clear();
            phase.clear();

            for (unsigned i{ 1 }; i < static_cast<unsigned>(std::ceil(samplingFrequency_ / 2.)); ++i) {
                double w{ 2 * std::numbers::pi / samplingFrequency_ * i };
                xValues.push_back(i);
                gain.push_back(getGainAt(w));
                phase.push_back(getPhaseAt(w));
            }
        }

        template <std::floating_point U>
        std::ostream& operator<<(std::ostream& os, const TransferFunction<U>& tf) {

            os << "Num: " << tf.numerator_ << std::endl;
            os << "Den: " << tf.denominator_ << std::endl;
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
