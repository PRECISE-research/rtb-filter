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

        // A rational transfer function H(z) = B(z)/A(z), stored normalised so that a0 is 1, with
        // an optional sampling frequency that is 0 when the caller did not state one. This is a
        // design-time object: DirectFormFilter and SosFilter are what run in a sample loop, and
        // they take their coefficients from here once.
        //
        // SET-UP THROWS, AND SAYS WHICH VALUE. The constructors validate the whole design and throw
        // std::invalid_argument naming the offending coefficient: every coefficient of both
        // polynomials must be finite, and the denominator's leading coefficient must be neither
        // zero nor below the rounding error of the largest one, because normalising by it is what
        // the stored form means. operator* throws when its two operands state sampling frequencies
        // that differ, or when either is not finite. getBode throws when there is no grid to walk,
        // and getRealNumerator/getRealDenominator throw when the design is genuinely complex and a
        // real-valued filter cannot have it. The default constructor validates nothing: its 1/1
        // satisfies the invariant by construction.
        //
        // The observers do not throw otherwise. getResponseAt, getGainAt, getPhaseAt and the
        // coefficient accessors allocate nothing and answer for any object that exists; getBode is
        // the exception and says so, because it fills three vectors.
        //
        // There is no non-finite INPUT policy here, because nothing is filtered here. What this
        // class refuses is a non-finite coefficient, at set-up, so that the filters built from it
        // never have to.
        //
        // Distinct objects are safe to use from different threads. One object is not:
        // setSamplingFrequency writes a member with no synchronisation.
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
            // H(e^{jw}) itself, at an angle in radians per sample. Public, because the two
            // observers below throw away most of it: a caller that wants both the gain and the
            // phase, or the response as a complex number, had to ask for the same evaluation twice
            // and then rebuild it. Biquad and SosFilter already spell it this way.
            //
            // Not noexcept: it evaluates the polynomials through at().
            [[nodiscard]] Complex getResponseAt(double radiansPerSample) const;
            [[nodiscard]] double getGainAt(double radiansPerSample) const;
            [[nodiscard]] double getPhaseAt(double radiansPerSample) const;
            // A get* that writes through three references, where the conventions would ask for upd*
            // or for a returned struct. It is the pre-1.0 name and the pre-1.0 signature, kept so
            // that the call sites the survey found keep compiling; freqz in FrequencyResponse.h is
            // the shape 1.0 adds, and it returns a FrequencyResponse.
            void getBode(std::vector<double>& xValues, std::vector<double>& gain, std::vector<double>& phase) const;
            [[nodiscard]] double getSamplingFrequency() const noexcept { return samplingFrequency_; }
            void setSamplingFrequency(double samplingFrequency) noexcept { samplingFrequency_ = samplingFrequency; }

            [[nodiscard]] std::size_t getNumeratorSize() const noexcept { return numerator_.getSize(); }
            [[nodiscard]] std::size_t getDenominatorSize() const noexcept { return denominator_.getSize(); }

            // The polynomials themselves, by reference, for a caller that wants to evaluate or
            // cascade them without going through this class's own observers one coefficient at a
            // time.
            [[nodiscard]] const Polynomial<T>& getNumerator() const noexcept { return numerator_; }
            [[nodiscard]] const Polynomial<T>& getDenominator() const noexcept { return denominator_; }

            // The coefficients as real numbers, which is what a filter needs: run-time filtering in
            // this library is real-valued, and Polynomial stays complex because analysis wants it.
            //
            // What "real" means here, stated because the choice is not forced: an imaginary part of
            // exactly zero is real at any scale, and so is one below 4096 ulp of T times
            // max(1, |real|) -- 9.1e-13 for double, 4.9e-4 for float. The bound is there because
            // expanding conjugate pole pairs into one polynomial leaves a fifth of an ulp where
            // zero belongs, and a design that is real by construction should not be refused for the
            // round-off of its own expansion; it is in ulp rather than a constant because that
            // round-off is the same fraction of an ulp in float as in double, and a constant tuned
            // to double refuses float designs. Anything above the bound throws std::invalid_argument
            // naming the index and the value: it is a genuinely complex design, and silently
            // dropping the imaginary part would filter a signal with coefficients the caller never
            // wrote.
            //
            // Computed once, at construction, and returned by reference. The alternative -- build
            // them on demand into a mutable member -- buys back two small vectors on an object that
            // already holds two, on a path that is design-time and never the sample loop.
            [[nodiscard]] const std::vector<T>& getRealNumerator() const;
            [[nodiscard]] const std::vector<T>& getRealDenominator() const;

            template <std::floating_point U>
            friend std::ostream& operator<<(std::ostream& os, const TransferFunction<U>& tf);

        private:
            // Set-up validation, per the library's contract: everything that a caller's data can be
            // wrong about is rejected here, with a message naming the value, rather than turning
            // into a NaN somewhere in a filtered signal. The default constructor does not run it:
            // its 1/1 satisfies the invariant by construction.
            void validate() const;
            [[nodiscard]] static double combineSamplingFrequencies(double left, double right);
            static void requireFiniteCoefficients(const Polynomial<T>& polynomial, const char* which);
            [[nodiscard]] static std::string coefficientText(Complex value);
            [[nodiscard]] static double decibels(Complex response);
            void normalize();
            void cacheRealCoefficients();
            [[nodiscard]] static std::size_t firstComplexCoefficient(const Polynomial<T>& polynomial) noexcept;
            // Checks only, and returns nothing: a version of this that took the cached vector and
            // handed it back was a reference to a parameter, which is a dangling reference the day
            // somebody calls it with a temporary. Both call sites return the member themselves.
            static void requireReal(const Polynomial<T>& polynomial, std::size_t complexIndex,
                                    const char* which);
            // The index of the first coefficient that is genuinely complex, or this when there is
            // none. Kept rather than a bool so that the message can name the coefficient.
            static constexpr std::size_t everyCoefficientIsReal{ static_cast<std::size_t>(-1) };

            double samplingFrequency_;
            Polynomial<T> numerator_, denominator_;
            std::vector<T> realNumerator_, realDenominator_;
            std::size_t numeratorComplexIndex_{ everyCoefficientIsReal };
            std::size_t denominatorComplexIndex_{ everyCoefficientIsReal };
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
