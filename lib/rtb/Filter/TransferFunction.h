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
#include <string>
#include <vector>

#include "DeprecatedNamespace.h"
#include "Polynomial.h"

namespace rtb {
    namespace filter {

        // A rational transfer function H(z) = B(z)/A(z), stored normalised so that a0 is 1, with an
        // optional sampling frequency that is 0 when the caller did not state one. Design-time only:
        // DirectFormFilter and SosFilter take their coefficients from here once.
        //
        // The constructors throw std::invalid_argument naming the offending coefficient -- every
        // coefficient must be finite, and the denominator's leading coefficient must be neither zero
        // nor below the rounding error of the largest one. operator* throws on sampling frequencies
        // that differ or are not finite, getBode when there is no grid to walk, and
        // getRealNumerator/getRealDenominator when the design is genuinely complex. The other
        // observers neither throw nor allocate.
        //
        // Distinct objects are safe to use from different threads; one object is not.
        template <std::floating_point T = double>
        class TransferFunction {

        public:
            using Complex = std::complex<T>;

            TransferFunction() : samplingFrequency_(0.), numerator_({ { 1 } }), denominator_({ { 1 } }) {
                cacheRealCoefficients();
            }

            TransferFunction(const Polynomial<T>& numerator, const Polynomial<T>& denominator) :
                samplingFrequency_(0.), numerator_(numerator), denominator_(denominator) {
                validate();
                normalize();
                cacheRealCoefficients();
            }

            TransferFunction(const Polynomial<T>& numerator, const Polynomial<T>& denominator, double samplingFrequency) :
                samplingFrequency_(samplingFrequency), numerator_(numerator), denominator_(denominator) {
                validate();
                normalize();
                cacheRealCoefficients();
            }

            // Constrained templates rather than plain std::vector parameters, so that a braced
            // initialiser list still means a Polynomial: "{ 1 }" builds either equally well, and a
            // template parameter is never deduced from a braced list at all.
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
            [[deprecated("use getDenominatorCoefficient")]] Complex a(unsigned i) const { return getDenominatorCoefficient(i); }
            [[deprecated("use getNumeratorCoefficient")]] Complex b(unsigned i) const { return getNumeratorCoefficient(i); }
            // H(e^{jw}) at an angle in radians per sample.
            [[nodiscard]] Complex getResponseAt(double radiansPerSample) const;
            [[nodiscard]] double getGainAt(double radiansPerSample) const;
            [[nodiscard]] double getPhaseAt(double radiansPerSample) const;
            // The pre-1.0 name and signature; freqz in FrequencyResponse.h is the shape 1.0 adds.
            void getBode(std::vector<double>& xValues, std::vector<double>& gain, std::vector<double>& phase) const;
            [[nodiscard]] double getSamplingFrequency() const noexcept { return samplingFrequency_; }
            void setSamplingFrequency(double samplingFrequency) noexcept { samplingFrequency_ = samplingFrequency; }

            [[nodiscard]] std::size_t getNumeratorSize() const noexcept { return numerator_.getSize(); }
            [[nodiscard]] std::size_t getDenominatorSize() const noexcept { return denominator_.getSize(); }

            [[nodiscard]] const Polynomial<T>& getNumerator() const noexcept { return numerator_; }
            [[nodiscard]] const Polynomial<T>& getDenominator() const noexcept { return denominator_; }

            // The coefficients as real numbers, cached at construction. An imaginary part counts as
            // zero up to 4096 ulp of T times max(1, |real|) -- 9.1e-13 for double, 4.9e-4 for float
            // -- because expanding conjugate pole pairs leaves a fraction of an ulp where zero
            // belongs; anything above that throws, naming the index and the value.
            [[nodiscard]] const std::vector<T>& getRealNumerator() const;
            [[nodiscard]] const std::vector<T>& getRealDenominator() const;

            template <std::floating_point U>
            friend std::ostream& operator<<(std::ostream& os, const TransferFunction<U>& tf);

        private:
            void validate() const;
            [[nodiscard]] static double combineSamplingFrequencies(double left, double right);
            static void requireFiniteCoefficients(const Polynomial<T>& polynomial, const char* which);
            [[nodiscard]] static std::string coefficientText(Complex value);
            [[nodiscard]] static double decibels(Complex response);
            void normalize();
            void cacheRealCoefficients();
            [[nodiscard]] static std::size_t firstComplexCoefficient(const Polynomial<T>& polynomial) noexcept;
            static void requireReal(const Polynomial<T>& polynomial, std::size_t complexIndex,
                                    const char* which);
            // The sentinel for "no coefficient is genuinely complex"; any other value is the index
            // of the first one that is, so that the message can name it.
            static constexpr std::size_t everyCoefficientIsReal{ static_cast<std::size_t>(-1) };

            double samplingFrequency_;
            Polynomial<T> numerator_, denominator_;
            std::vector<T> realNumerator_, realDenominator_;
            std::size_t numeratorComplexIndex_{ everyCoefficientIsReal };
            std::size_t denominatorComplexIndex_{ everyCoefficientIsReal };
        };
    }// namespace filter

    // The pre-1.0 spelling of the names above. DeprecatedNamespace.h says why the attribute is
    // repeated on every reopening.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {
        using filter::TransferFunction;
    }// namespace Filter
}// namespace rtb

#include "TransferFunction.tpp"

#endif
