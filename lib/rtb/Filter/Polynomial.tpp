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
#include <vector>

#include "Polynomial.h"

namespace rtb {
    namespace filter {

        template <std::floating_point T>
        Polynomial<T>::Polynomial(const std::vector<Complex>& coefficients) :
            coefficients_(coefficients) {

            removeHighOrderZeroCoefficients();
            updateOrderAndSize();
        }

        template <std::floating_point T>
        Polynomial<T>::Polynomial(const std::vector<T>& coefficients)
        {
            for (auto c : coefficients)
                coefficients_.push_back(c);

            removeHighOrderZeroCoefficients();
            updateOrderAndSize();
        }

        template <std::floating_point T>
        Polynomial<T>::Polynomial(const std::initializer_list<Complex>& coefficients) :
            coefficients_(coefficients) {

            removeHighOrderZeroCoefficients();
            updateOrderAndSize();
        }

        template <std::floating_point T>
        Polynomial<T>::Polynomial(const std::initializer_list<T>& coefficients) {

            for (auto c : coefficients)
                coefficients_.push_back(c);

            removeHighOrderZeroCoefficients();
            updateOrderAndSize();
        }

        template <std::floating_point T>
        Polynomial<T>::Polynomial(const Polynomial<T>& rhs) :
            coefficients_(rhs.coefficients_),
            order_(rhs.order_),
            size_(rhs.size_) { }

        template <std::floating_point T>
        Polynomial<T>& Polynomial<T>::operator=(const Polynomial<T>& rhs)  {

            coefficients_ = rhs.coefficients_;
            order_ = rhs.order_;
            size_ = rhs.size_;
            return *this;
        }

        template <std::floating_point T>
        void Polynomial<T>::updateOrderAndSize() {

            size_ = coefficients_.size();
            order_ = size_ - 1;
        }

        template <std::floating_point T>
        void Polynomial<T>::removeHighOrderZeroCoefficients() {

            Complex sum(0);
            for (auto c : coefficients_)
                sum += c;

            if (coefficients_.size() > 1 && std::abs(sum) != 0) {
                auto it = std::find_if(coefficients_.rbegin(), coefficients_.rend(), [](Complex v){ return std::abs(v) != 0;      });
                coefficients_.erase(it.base(), coefficients_.end());
            }
            updateOrderAndSize();
        }

        template <std::floating_point T>
        Polynomial<T>::Polynomial(size_t order) :
            coefficients_(order + 1, .0), order_(order), size_(order + 1) { }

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

            Polynomial<T> result(std::max(p1.getOrder(), p2.getOrder()));
            for (unsigned i{ 0 }; i < result.getSize(); ++i) {
                if (i < p1.getSize())
                    result.coefficients_.at(i) += p1.coefficients_.at(i);
                if (i < p2.getSize())
                    result.coefficients_.at(i) += p2.coefficients_.at(i);
            }
            result.removeHighOrderZeroCoefficients();
            return result;
        }

        template <std::floating_point T>
        Polynomial<T> multiply(const Polynomial<T>& p1, const Polynomial<T>& p2) {

            typedef typename Polynomial<T>::Complex Complex;

            size_t resultOrder(p1.getOrder() + p2.getOrder());
            Polynomial<T> result(resultOrder);
            if (resultOrder == 0) {
                result.coefficients_.at(0) = p1.coefficients_.at(0)*p2.coefficients_.at(0);
            }
            else {
                std::vector<Complex> resultCoefficients(2 * resultOrder + 1);
                std::vector<Complex> temp1(2 * resultOrder + 1), temp2(2 * resultOrder + 1);
                for (unsigned i{ 0 }; i < p1.getSize(); ++i)
                    temp1.at(i) = p1.coefficients_.at(i);

                for (unsigned i{ 0 }; i < p2.getSize(); ++i)
                    temp2.at(i) = p2.coefficients_.at(i);

                for (unsigned k{ 0 }; k < resultCoefficients.size() - 1; ++k)
                    for (unsigned i{ 0 }; i <= k; ++i)
                        resultCoefficients.at(k) += temp1.at(i)*temp2.at(k - i);

                auto it = std::find_if(resultCoefficients.rbegin(), resultCoefficients.rend(), [](Complex v){ return std::abs(v) != 0;      });

                Polynomial<T> polyResult(std::vector<Complex>(resultCoefficients.begin(), it.base()));
                result = polyResult;
            }
            return result;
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

            os << "[";
            for (auto c(p.coefficients_.begin()); c != p.coefficients_.end() - 1; ++c)
                os << *c << ", ";
            os << p.coefficients_.back() << "]";

            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
