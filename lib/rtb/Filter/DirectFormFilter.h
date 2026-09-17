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

#ifndef rtb_Filter_DirectFormFilter_h
#define rtb_Filter_DirectFormFilter_h

#include <complex>
#include <concepts>
#include <cstddef>
#include <ostream>
#include <vector>

#include "DeprecatedNamespace.h"
#include "TransferFunction.h"

namespace rtb {
    namespace filter {

        template <std::floating_point T = double>
        class DirectFormFilter {

        public:
            typedef std::complex<T> Complex;
            DirectFormFilter();
            DirectFormFilter(const TransferFunction<T>& tf);
            void setTransferFunction(const TransferFunction<T>& tf);
            void resetState();
            T filter(T value);
            std::vector<T> pass(const std::vector<T>& values);
            template <std::floating_point U>
            friend std::ostream& operator<< (std::ostream& os, const DirectFormFilter<U>& tf);
        private:
            Complex directCoefficientsProduct() const;
            Complex feedbackCoefficientsProduct() const;
            void pushInput(Complex valueX);
            void updateOutputState(Complex valueY);
            TransferFunction<T> tf_;
            std::vector<Complex>  x_;
            std::vector<Complex>  y_;
            size_t count_;
            size_t n_, m_;
        };
    }// namespace filter

    // The pre-1.0 spelling of the name above. DeprecatedNamespace.h says why the attribute is
    // repeated here; declaring names inside the namespace is not a use of it, so our own headers do
    // not warn.
    //
    // An alias template rather than a using-declaration, because the class itself was renamed. It
    // carries the same default argument as the class, so rtb::Filter::Filter<> keeps meaning
    // rtb::Filter::Filter<double>; the attribute is not repeated on it, because the namespace
    // already carries one and two attributes on one name is two diagnostics for one mistake.
    //
    // What an alias template cannot do, and what none of the surveyed call sites does: be explicitly
    // or partially specialised, appear in an elaborated-type-specifier ("class Filter<double> f;"),
    // or be the injected-class-name inside its own definition. Everything the survey shows -- a
    // declaration, construction from a TransferFunction, a vector element type, a deduced function
    // parameter -- an alias template does.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {
        template <std::floating_point T = double>
        using Filter = filter::DirectFormFilter<T>;
    }// namespace Filter
}// namespace rtb

// The definitions. They sit in a .tpp so that this header stays the interface; it is included
// here, inside the guard, because a class template has no separate translation unit.
#include "DirectFormFilter.tpp"

#endif
