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
#include <vector>

#include "DeprecatedNamespace.h"

namespace rtb {
    namespace filter {

        // A polynomial in z as a coefficient list indexed by power: coefficient k multiplies z^k,
        // which is the indexing a filter's delay line already uses. Complex throughout, because
        // analysis -- roots, a response on the unit circle, a cascade of designed sections -- needs
        // it even when the design that arrives is real.
        //
        // INVARIANT. There is always at least one coefficient, and the last one is never zero, so
        // getOrder() is the degree of the polynomial and not of the array it was handed. The single
        // exception is zeros(), which is documented below and is a fixed-length accumulator rather
        // than a polynomial anybody evaluates.
        //
        // SET-UP THROWS, THE OBSERVERS DO NOT. Every constructor validates: a coefficient list has
        // to have at least one coefficient, and an empty one throws std::invalid_argument naming
        // the count. After that evaluateAt, getOrder, getSize, divideByScalar, multiply and add
        // cannot fail for any Polynomial that exists; getCoefficient throws std::out_of_range for
        // an index the polynomial does not have, which is a bounds error and not a value error.
        // multiply, add and the constructors allocate; nothing here belongs in a sample loop.
        //
        // There is deliberately no non-finite coefficient policy. This class is the algebra, and it
        // will hold and evaluate a NaN. TransferFunction is the boundary that refuses one, because
        // that is where a coefficient stops being a number and becomes a filter.
        //
        // Distinct objects are safe to use from different threads. One object is not: divideByScalar
        // rewrites every coefficient in place with no synchronisation at all.
        template <std::floating_point T = double>
        class Polynomial {

        public:
            typedef std::complex<T> Complex;
            Polynomial() = delete;
            Polynomial(const std::vector<T>& coefficients);
            Polynomial(const std::vector<Complex>& coefficients);
            Polynomial(const std::initializer_list<Complex>& coefficients);
            Polynomial(const std::initializer_list<T>& coefficients);
            Polynomial(const Polynomial<T>& rhs);
            Polynomial<T>& operator=(const Polynomial<T>& rhs);

            Polynomial(size_t order);
            [[nodiscard]] Complex evaluateAt(Complex value) const;
            // The old name for evaluateAt. It evaluated the polynomial at a point and never solved
            // anything, which is the only reason it is being renamed; the body is unchanged, so the
            // forwarder costs one inlined call and returns the same bits.
            [[deprecated("use evaluateAt")]] Complex solveFor(Complex value) const { return evaluateAt(value); }
            // getOrder, getSize and getCoefficient keep their names: get* already reads as a
            // non-modifying accessor, so there is nothing to migrate away from.
            [[nodiscard]] std::size_t getOrder() const noexcept;
            [[nodiscard]] std::size_t getSize() const noexcept;
            // Not noexcept: at() is what makes an out-of-range index a throw rather than undefined
            // behaviour, and that is worth keeping until the bounds are part of the type.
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
            // Every constructor ends here. An empty coefficient list used to leave order_ at
            // size_ - 1 == SIZE_MAX, which a filter then used as a state length: allocation of
            // SIZE_MAX complex numbers, and "count_ % size_" a division by zero.
            void initialise();
            void removeHighOrderZeroCoefficients();
            void updateOrderAndSize();
            std::vector<Complex> coefficients_;
            size_t order_;
            size_t size_;
        };

        // Declared at namespace scope as well as befriended above, because a friend declaration may
        // not carry a default template argument: this is where multiply<> and add<> get theirs.
        template <std::floating_point T = double>
        Polynomial<T> multiply(const Polynomial<T>& p1, const Polynomial<T>& p2);

        template <std::floating_point T = double>
        Polynomial<T> add(const Polynomial<T>& p1, const Polynomial<T>& p2);
    }// namespace filter

    // The pre-1.0 spelling of the names above. DeprecatedNamespace.h says why the attribute is
    // repeated here; declaring names inside the namespace is not a use of it, so our own headers do
    // not warn.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {
        using filter::Polynomial;
        using filter::multiply;
        using filter::add;
    }// namespace Filter
}// namespace rtb

// The definitions. They sit in a .tpp so that this header stays the interface; it is included
// here, inside the guard, because a class template has no separate translation unit.
#include "Polynomial.tpp"

#endif
