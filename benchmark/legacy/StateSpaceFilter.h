/* -------------------------------------------------------------------------- *
 * Copyright (c) 2010-2026                                                    *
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

/* Vendored verbatim from commit b7424de (lib/rtb/Filter/StateSpaceFilter.h), the state of this library
 * before the 1.0 work, so that the old code and the new code are timed in one binary with
 * one set of flags. The ONLY change is the namespace, rtb::Filter -> rtb::filter::legacy,
 * on the one line that opens it and the one that closes it. Everything else is the code as
 * it shipped, including the warnings it draws and the defects doc/migration.md lists.
 * Nothing here is to be repaired: a repair would make the baseline a filter nobody ran. */

#ifndef rtb_Filter_StateSpaceFilter_h
#define rtb_Filter_StateSpaceFilter_h
#include <array>
#include <iostream>
#include <vector>
#include <complex>

namespace rtb {
    namespace filter { namespace legacy {

        template<typename T = double>
        class StateSpaceFilter {

        public:
            typedef std::complex<T> Complex;
            StateSpaceFilter();
            void resetState();
            void resetState(double lastTime, double lastValue, double lastFirstDerivative, double lastSecondDerivative);

            T filter(T value, double time, double f0);
            T getFilteredValue() {
                return lastValue_;
            };
            T getFilteredFirstDerivative()
            {
                return lastFirstDerivative_;
            };
            T getFilteredSecondDerivative()
            {
                return lastSecondDerivative_;
            };
            std::vector<T> pass(const std::vector<T>& values, double f0);
            template<typename U>
            friend std::ostream& operator<< (std::ostream& os, const StateSpaceFilter<U>& tf);
        private:
            double lastTime_;
            T lastValue_;
            T lastFirstDerivative_;
            T lastSecondDerivative_;
        };
    }}
} // namespace

#include "StateSpaceFilter.cpp"

#endif
