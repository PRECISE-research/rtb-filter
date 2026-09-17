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

#ifndef rtb_Filter_Filter_h
#define rtb_Filter_Filter_h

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
        class Filter {

        public:
            typedef std::complex<T> Complex;
            Filter();
            Filter(const TransferFunction<T>& tf);
            void setTransferFunction(const TransferFunction<T>& tf);
            void resetState();
            T filter(T value);
            std::vector<T> pass(const std::vector<T>& values);
            template <std::floating_point U>
            friend std::ostream& operator<< (std::ostream& os, const Filter<U>& tf);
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

    // The pre-1.0 spelling of the names above. DeprecatedNamespace.h carries the attribute and the
    // message; this reopening is plain, so including our own headers does not warn.
    namespace Filter {
        using filter::Filter;
    }// namespace Filter
}// namespace rtb

// The definitions. They sit in a .tpp so that this header stays the interface; it is included
// here, inside the guard, because a class template has no separate translation unit.
#include "Filter.tpp"

#endif
