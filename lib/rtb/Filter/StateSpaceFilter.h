/* -------------------------------------------------------------------------- *
 * Copyright (c) 2010-2016                                                    *
 * T. van den Bogert, E. Ceseracciu, C. Pizzolato, M. Reggiani                *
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

#ifndef rtb_Filter_StateSpaceFilter_h
#define rtb_Filter_StateSpaceFilter_h

#include <concepts>
#include <ostream>
#include <vector>

#include "DeprecatedNamespace.h"

namespace rtb {
    namespace filter {

        template <std::floating_point T = double>
        class StateSpaceFilter {

        public:
            StateSpaceFilter();
            void resetState();
            void resetState(double lastTime, double lastValue, double lastFirstDerivative, double lastSecondDerivative);
            // `f0` cutoff frequency. Neither of these is [[nodiscard]]: both advance the state, and
            // reading the value back through the observers afterwards is how rtosim uses them.
            T filter(T value, double time, double f0);
            // Was filter_dt. It has never been in a release -- it was split out of filter() on this
            // branch -- so there is no old name to forward from.
            T filterTimeStep(T value, double dt, double f0);
            [[nodiscard]] T getFilteredValue() const noexcept { return lastValue_; }
            [[nodiscard]] T getFilteredFirstDerivative() const noexcept { return lastFirstDerivative_; }
            [[nodiscard]] T getFilteredSecondDerivative() const noexcept { return lastSecondDerivative_; }
            std::vector<T> pass(const std::vector<T>& values, double f0);
            template <std::floating_point U>
            friend std::ostream& operator<< (std::ostream& os, const StateSpaceFilter<U>& tf);
        private:
            double lastTime_;
            T lastValue_;
            T lastFirstDerivative_;
            T lastSecondDerivative_;
        };
    }// namespace filter

    // The pre-1.0 spelling of the names above. DeprecatedNamespace.h says why the attribute is
    // repeated here; declaring names inside the namespace is not a use of it, so our own headers do
    // not warn.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {
        using filter::StateSpaceFilter;
    }// namespace Filter
}// namespace rtb

// The definitions. They sit in a .tpp so that this header stays the interface; it is included
// here, inside the guard, because a class template has no separate translation unit.
#include "StateSpaceFilter.tpp"

#endif
