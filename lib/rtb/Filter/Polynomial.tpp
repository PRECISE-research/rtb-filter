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

        // The test is on the top coefficient, not on the sum of all of them: {1, -1, 0} sums to zero
        // and used to survive untrimmed. Stopping at one coefficient gives the zero polynomial
        // order 0, like any other constant.
        template <std::floating_point T>
        void Polynomial<T>::removeHighOrderZeroCoefficients() {

            while (coefficients_.size() > 1 && coefficients_.back() == Complex{ 0 })
                coefficients_.pop_back();

            updateOrderAndSize();
        }

        template <std::floating_point T>
        Polynomial<T> Polynomial<T>::zeros(std::size_t degree) {

            // Widened after construction: handing the constructor degree + 1 zeros would trim every
            // one of them back to a single zero.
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

        // Horner's rule, so that no power is ever formed. Measured on {3, -2, 5} at z = i, exactly
        // (-2, -2): a sum of coefficient*pow(value, i) gives an imaginary part of -1.9999999999999993
        // on MSVC 14.44 and GCC 11.4, and at z = 0 libstdc++ returns NaN for pow(0, 0).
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
