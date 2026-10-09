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

#ifndef rtb_Filter_Polynomial_h
#define rtb_Filter_Polynomial_h

#include <complex>
#include <concepts>
#include <cstddef>
#include <initializer_list>
#include <ostream>
#include <type_traits>
#include <vector>

#include "DeprecatedNamespace.h"

namespace rtb {
    namespace filter {

        // A polynomial in z as a coefficient list indexed by power: coefficient k multiplies z^k.
        // Complex throughout, because analysis needs it even when the design that arrives is real.
        //
        // INVARIANT: at least one coefficient, and the last one is never zero, so getOrder() is the
        // degree of the polynomial and not of the array it was handed; zeros() is the exception.
        //
        // The constructors throw std::invalid_argument on an empty coefficient list, getCoefficient
        // throws std::out_of_range, and the other observers cannot fail. A non-finite coefficient is
        // held and evaluated, not refused: TransferFunction is the boundary that refuses one.
        //
        // Distinct objects are safe to use from different threads; one object is not.
        template <std::floating_point T = double>
        class Polynomial {

        public:
            using Complex = std::complex<T>;
            Polynomial() = delete;
            // The initializer-list constructors stay implicit: call sites depend on it.
            explicit Polynomial(const std::vector<T>& coefficients);
            explicit Polynomial(std::vector<Complex> coefficients);
            Polynomial(const std::initializer_list<Complex>& coefficients);
            Polynomial(const std::initializer_list<T>& coefficients);

            // degree + 1 zero coefficients: the one polynomial here that carries trailing zeros on
            // purpose, a fixed-length accumulator whose order is the degree it was asked for.
            [[nodiscard]] static Polynomial<T> zeros(std::size_t degree);
            [[nodiscard]] Complex evaluateAt(Complex value) const;
            [[deprecated("use evaluateAt")]] Complex solveFor(Complex value) const { return evaluateAt(value); }
            [[nodiscard]] std::size_t getOrder() const noexcept;
            [[nodiscard]] std::size_t getSize() const noexcept;
            [[nodiscard]] Complex getCoefficient(std::size_t i) const { return coefficients_.at(i); }
            void divideByScalar(Complex value);

            template <std::floating_point U>
            friend Polynomial<U> multiply(const Polynomial<U>& p1, const Polynomial<U>& p2);

            Polynomial operator* (const Polynomial<T>& p) const;

            template <std::floating_point U>
            friend Polynomial<U> add(const Polynomial<U>& p1, const Polynomial<U>& p2);

            template <std::floating_point U>
            friend std::ostream& operator<< (std::ostream& os, const Polynomial<U>& p);

        private:
            void initialise();
            void removeHighOrderZeroCoefficients();
            void updateOrderAndSize();
            std::vector<Complex> coefficients_;
            std::size_t order_{ 0 };
            std::size_t size_{ 0 };
        };

        // Declared at namespace scope as well as befriended above: a friend declaration may not
        // carry a default template argument.
        template <std::floating_point T = double>
        Polynomial<T> multiply(const Polynomial<T>& p1, const Polynomial<T>& p2);

        template <std::floating_point T = double>
        Polynomial<T> add(const Polynomial<T>& p1, const Polynomial<T>& p2);

        // Below the declarations above and not next to the class: a static_assert on
        // Polynomial<double> instantiates its friend declarations of multiply and add, and GCC 11.4
        // then refuses the default template argument on the redeclaration that follows.
        static_assert(std::is_nothrow_move_constructible_v<Polynomial<double>>);
        static_assert(std::is_nothrow_move_assignable_v<Polynomial<double>>);
        static_assert(std::is_nothrow_move_constructible_v<Polynomial<float>>);
        static_assert(std::is_nothrow_move_assignable_v<Polynomial<float>>);
    }// namespace filter

    // The pre-1.0 spelling of the names above. DeprecatedNamespace.h says why the attribute is
    // repeated on every reopening.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {
        using filter::Polynomial;
        using filter::multiply;
        using filter::add;
    }// namespace Filter
}// namespace rtb

#include "Polynomial.tpp"

#endif
