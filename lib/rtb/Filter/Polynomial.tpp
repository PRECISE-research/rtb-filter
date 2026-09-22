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

#ifndef rtb_Filter_Polynomial_tpp
#define rtb_Filter_Polynomial_tpp

#include <algorithm>
#include <complex>
#include <concepts>
#include <cstddef>
#include <ostream>
#include <stdexcept>
#include <utility>
#include <vector>

#include "Polynomial.h"

namespace rtb {
    namespace filter {

        template <std::floating_point T>
        Polynomial<T>::Polynomial(std::vector<Complex> coefficients) :
            coefficients_(std::move(coefficients)) {

            initialise();
        }

        template <std::floating_point T>
        Polynomial<T>::Polynomial(const std::vector<T>& coefficients)
        {
            for (auto c : coefficients)
                coefficients_.push_back(c);

            initialise();
        }

        template <std::floating_point T>
        Polynomial<T>::Polynomial(const std::initializer_list<Complex>& coefficients) :
            coefficients_(coefficients) {

            initialise();
        }

        template <std::floating_point T>
        Polynomial<T>::Polynomial(const std::initializer_list<T>& coefficients) {

            for (auto c : coefficients)
                coefficients_.push_back(c);

            initialise();
        }

        // A polynomial with no coefficients is not a polynomial, and the class had no way of saying
        // so: size_ - 1 on an empty vector is SIZE_MAX, which getOrder() then reported and
        // DirectFormFilter used to size its state. The throw names the count because that is the
        // whole of the offending value.
        template <std::floating_point T>
        void Polynomial<T>::initialise() {

            if (coefficients_.empty())
                throw std::invalid_argument("Polynomial: the coefficient list must not be empty, "
                                            "got 0 coefficients");
            removeHighOrderZeroCoefficients();
        }

        template <std::floating_point T>
        void Polynomial<T>::updateOrderAndSize() {

            size_ = coefficients_.size();
            order_ = size_ - 1;
        }

        // Whether a top coefficient is zero is a property of that coefficient, not of the sum of all
        // of them. The sum guard let {1, -1, 0} through untrimmed -- its coefficients cancel, so the
        // sum is zero -- and it reported order 2 for a polynomial of order 1, while the neighbouring
        // {1, -2, 0} was trimmed to order 1. It also protected the one case the guard was presumably
        // written for, the all-zero polynomial, by keeping every zero rather than one; the loop below
        // stops at one coefficient instead, so the zero polynomial has order 0 like any other
        // constant. Nothing a downstream pastes in from MATLAB moves: a designed numerator ends in a
        // non-zero coefficient, and a band-pass numerator whose coefficients sum to exactly zero
        // (b = {g, 0, -3g, 0, 3g, 0, -g}) was untouched under the old rule and is untouched under
        // this one.
        template <std::floating_point T>
        void Polynomial<T>::removeHighOrderZeroCoefficients() {

            while (coefficients_.size() > 1 && coefficients_.back() == Complex{ 0 })
                coefficients_.pop_back();

            updateOrderAndSize();
        }

        template <std::floating_point T>
        Polynomial<T> Polynomial<T>::zeros(std::size_t degree) {

            // Built through the vector constructor and then widened, rather than by handing that
            // constructor degree + 1 zeros: it would trim every one of them back to a single zero,
            // which is the right answer for a polynomial and the wrong one for an accumulator.
            Polynomial<T> result(std::vector<Complex>{ Complex{ 0 } });
            result.coefficients_.assign(degree + 1, Complex{ 0 });
            result.updateOrderAndSize();
            return result;
        }

        template <std::floating_point T>
        std::size_t Polynomial<T>::getOrder() const noexcept {

            return order_;
        }

        template <std::floating_point T>
        std::size_t Polynomial<T>::getSize() const noexcept {

            return size_;
        }

        template <std::floating_point T>
        Polynomial<T> add(const Polynomial<T>& p1, const Polynomial<T>& p2) {

            using Complex = typename Polynomial<T>::Complex;

            // One correctly sized vector, filled in the order the previous form filled it -- p1's
            // coefficient and then p2's, at each index -- so no sum is reassociated and no bit moves.
            std::vector<Complex> sum(std::max(p1.getSize(), p2.getSize()), Complex{ 0 });
            for (std::size_t i{ 0 }; i < p1.getSize(); ++i)
                sum.at(i) += p1.coefficients_.at(i);
            for (std::size_t i{ 0 }; i < p2.getSize(); ++i)
                sum.at(i) += p2.coefficients_.at(i);

            return Polynomial<T>(std::move(sum));
        }

        template <std::floating_point T>
        Polynomial<T> multiply(const Polynomial<T>& p1, const Polynomial<T>& p2) {

            using Complex = typename Polynomial<T>::Complex;

            // Direct convolution into one correctly sized vector: the product of a polynomial with
            // m coefficients and one with n has exactly m + n - 1 of them. The previous form built
            // three vectors of 2*(m + n) - 1 elements, left the whole upper half at zero, and then
            // trimmed with find_if. When the product was the zero polynomial -- p * {0} -- find_if
            // ran off the end, returned rend(), and its base() was begin(), so the trim produced an
            // EMPTY coefficient vector and a polynomial of order SIZE_MAX.
            //
            // Each output coefficient still accumulates in ascending i, which is the order the
            // previous k, i loop used, so the sum is reassociated nowhere and the bits do not move.
            std::vector<Complex> product(p1.getSize() + p2.getSize() - 1, Complex{ 0 });
            for (std::size_t i{ 0 }; i < p1.getSize(); ++i)
                for (std::size_t j{ 0 }; j < p2.getSize(); ++j)
                    product.at(i + j) += p1.coefficients_.at(i)*p2.coefficients_.at(j);

            return Polynomial<T>(std::move(product));
        }

        template <std::floating_point T>
        void Polynomial<T>::divideByScalar(Complex value){

            for (Complex& c : coefficients_)
                c /= value;
        }

        // Horner's rule, from the highest power down: one complex multiply and one complex add per
        // coefficient, and no power is ever formed. The previous form summed coefficient*pow(value, i),
        // which cost accuracy and portability for nothing. Measured on {3, -2, 5} at z = i, where the
        // exact answer is (-2, -2): the power sum gives an imaginary part of -1.9999999999999993 on
        // both MSVC 14.44 and GCC 11.4, Horner gives -2 exactly. At z = 0 the power sum has to evaluate
        // pow(0, 0), which libstdc++ computes as exp(0*log(0)) and returns NaN, so every polynomial
        // evaluated at the origin came back NaN on GCC while MSVC returned the right answer. It is also
        // what lets Polynomial<float> evaluate at all: std::pow promotes a complex<float> base to
        // complex<double>, and complex<float> has no operator* taking one.
        template <std::floating_point T>
        typename Polynomial<T>::Complex Polynomial<T>::evaluateAt(Complex value) const {

            Complex r{ 0 };
            for (std::size_t i{ size_ }; i > 0; --i)
                r = r*value + coefficients_.at(i - 1);
            return r;
        }

        template <std::floating_point T>
        Polynomial<T> Polynomial<T>::operator* (const Polynomial<T>& p) const {

            return multiply(*this, p);
        }

        template <std::floating_point T>
        std::ostream& operator<< (std::ostream& os, const Polynomial<T>& p) {

            // An index loop, so that the separator is a property of the position rather than of the
            // iterator arithmetic: "end() - 1" is only well defined because the class now refuses an
            // empty coefficient list, and a form that reads correctly for one coefficient does not
            // depend on that.
            os << "[";
            for (std::size_t i{ 0 }; i < p.coefficients_.size(); ++i) {
                if (i > 0)
                    os << ", ";
                os << p.coefficients_.at(i);
            }
            os << "]";

            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
