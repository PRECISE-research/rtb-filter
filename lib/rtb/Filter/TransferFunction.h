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

#ifndef rtb_Filter_TransferFunction_h
#define rtb_Filter_TransferFunction_h

#include <cmath>
#include <complex>
#include <concepts>
#include <cstddef>
#include <ostream>
#include <vector>

#include "DeprecatedNamespace.h"
#include "Polynomial.h"

namespace rtb {
    namespace filter {

        template <std::floating_point T = double>
        class TransferFunction {

        public:
            typedef std::complex<T> Complex;

            TransferFunction() : samplingFrequency_(0.), numerator_({ { 1 } }), denominator_({ { 1 } }) { }

            TransferFunction(const Polynomial<T>& numerator, const Polynomial<T>& denominator) :
                samplingFrequency_(0.), numerator_(numerator), denominator_(denominator) {
                normalize();
            }

            TransferFunction(const Polynomial<T>& numerator, const Polynomial<T>& denominator, double samplingFrequency) :
                samplingFrequency_(samplingFrequency), numerator_(numerator), denominator_(denominator) {
                normalize();
            }

            // A pair of coefficient vectors, not just a pair of polynomials, because that is how the
            // coefficients arrive: every surveyed consumer that pastes a MATLAB design writes
            // TransferFunction<>(b, a) or TransferFunction<>(b, a, fs) with two std::vector<double>,
            // and one builds its high-pass from std::vector<std::complex<double>>. Polynomial's
            // vector constructors are explicit, so without these those spellings stop compiling.
            //
            // Constrained templates rather than plain std::vector parameters, so that a braced
            // initialiser list still means a Polynomial and only a Polynomial. "{ 1 }" builds a
            // Polynomial and a std::vector equally well, so TransferFunction<T>({ 1 }, { 1 }) --
            // DirectFormFilter's default state -- would otherwise be ambiguous between the two pairs
            // of constructors. A template parameter is never deduced from a braced list at all,
            // which takes these overloads out of that contest and leaves exactly one reading.
            template <std::same_as<std::vector<T>> Coefficients>
            TransferFunction(const Coefficients& numerator, const Coefficients& denominator) :
                TransferFunction(Polynomial<T>(numerator), Polynomial<T>(denominator)) { }

            template <std::same_as<std::vector<T>> Coefficients>
            TransferFunction(const Coefficients& numerator, const Coefficients& denominator,
                             double samplingFrequency) :
                TransferFunction(Polynomial<T>(numerator), Polynomial<T>(denominator), samplingFrequency) { }

            template <std::same_as<std::vector<std::complex<T>>> Coefficients>
            TransferFunction(const Coefficients& numerator, const Coefficients& denominator) :
                TransferFunction(Polynomial<T>(numerator), Polynomial<T>(denominator)) { }

            template <std::same_as<std::vector<std::complex<T>>> Coefficients>
            TransferFunction(const Coefficients& numerator, const Coefficients& denominator,
                             double samplingFrequency) :
                TransferFunction(Polynomial<T>(numerator), Polynomial<T>(denominator), samplingFrequency) { }

            TransferFunction operator* (const TransferFunction<T>& tf) const;
            [[nodiscard]] Complex getNumeratorCoefficient(std::size_t i) const { return numerator_.getCoefficient(i); }
            [[nodiscard]] Complex getDenominatorCoefficient(std::size_t i) const { return denominator_.getCoefficient(i); }
            // The old names. One letter each, in a public header, for the two things a reader most
            // needs to tell apart -- b is the numerator, a is the denominator, and neither says so.
            // They keep their unsigned parameter so that no call site changes meaning.
            [[deprecated("use getDenominatorCoefficient")]] Complex a(unsigned i) const { return getDenominatorCoefficient(i); }
            [[deprecated("use getNumeratorCoefficient")]] Complex b(unsigned i) const { return getNumeratorCoefficient(i); }
            // Not noexcept: both evaluate the polynomials through at().
            [[nodiscard]] double getGainAt(double w) const;
            [[nodiscard]] double getPhaseAt(double w) const;
            void getBode(std::vector<double>& xValues, std::vector<double>& gain, std::vector<double>& phase) const;
            [[nodiscard]] double getSamplingFrequency() const noexcept { return samplingFrequency_; }
            void setSamplingFrequency(double samplingFrequency) noexcept { samplingFrequency_ = samplingFrequency; }

            [[nodiscard]] std::size_t getNumeratorSize() const noexcept { return numerator_.getSize(); }
            [[nodiscard]] std::size_t getDenominatorSize() const noexcept { return denominator_.getSize(); }

            template <std::floating_point U>
            friend std::ostream& operator<<(std::ostream& os, const TransferFunction<U>& tf);

        private:
            Complex getResponseAt(double w) const;
            void normalize();
            double samplingFrequency_;
            Polynomial<T> numerator_, denominator_;
        };
    }// namespace filter

    // The pre-1.0 spelling of the names above. DeprecatedNamespace.h says why the attribute is
    // repeated here; declaring names inside the namespace is not a use of it, so our own headers do
    // not warn.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {
        using filter::TransferFunction;
    }// namespace Filter
}// namespace rtb

// The definitions. They sit in a .tpp so that this header stays the interface; it is included
// here, inside the guard, because a class template has no separate translation unit.
#include "TransferFunction.tpp"

#endif
