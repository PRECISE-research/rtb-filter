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

#ifndef rtb_Filter_StateSpaceFilter_tpp
#define rtb_Filter_StateSpaceFilter_tpp

#include <concepts>
#include <limits>
#include <numbers>
#include <ostream>
#include <vector>

#include "StateSpaceFilter.h"

namespace rtb {
    namespace filter {

        template <std::floating_point T>
        StateSpaceFilter<T>::StateSpaceFilter() :
            lastTime_(std::numeric_limits<double>::infinity()),
            lastValue_(0.0),
            lastFirstDerivative_(0.0),
            lastSecondDerivative_(0.0)
        { }


        template <std::floating_point T>
        T StateSpaceFilter<T>::filterTimeStep(T value, double dt, double f0) {
            double h = dt;
            double a = (2 * std::numbers::pi * f0) * (2 * std::numbers::pi * f0);
            double b = std::numbers::sqrt2 * 2 * std::numbers::pi * f0;
            double denom = 4 + 2 * h * b + h * h * a;
            double A = (4 + 2 * h * b - h * h * a) / denom;
            double B = 4 * h / denom;
            double C = -4 * h * a / denom;
            double D = (4 - 2 * h * b - h * h * a) / denom;
            double E = 2 * h * h * a / denom;
            double F = 4 * h * a / denom;
            double y = A * lastValue_ + B * lastFirstDerivative_ + E * (value + lastValue_) / 2;
            double yd = C * lastValue_ + D * lastFirstDerivative_ + F * (value + lastValue_) / 2;
            // The recursion runs in double whatever T is, so a float filter keeps double-precision
            // state through the step and rounds once on the way out. The three conversions are
            // written out because an implicit one is a warning the compiler is right to give: at
            // T = float these lines do lose digits, and the loss should be somebody's decision
            // rather than a silent consequence of the state being narrower than the arithmetic.
            lastSecondDerivative_ = static_cast<T>((yd - lastFirstDerivative_) / h);

            lastValue_ = static_cast<T>(y);
            lastFirstDerivative_ = static_cast<T>(yd);
            return lastValue_;
        }

        template <std::floating_point T>
        T StateSpaceFilter<T>::filter(T value, double time, double f0) {

            if (time < lastTime_)
            {
                lastValue_ = value;
                lastFirstDerivative_ = 0.0;
                lastSecondDerivative_ = 0.0;
            }
            else
            {
                filterTimeStep(value, time - lastTime_, f0);
            }
            lastTime_ = time;
            return lastValue_;
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::resetState() {
            lastTime_ = std::numeric_limits<double>::infinity();
            lastValue_ = 0.0;
            lastFirstDerivative_ = 0.0;
            lastSecondDerivative_ = 0.0;
        }

        template <std::floating_point T>
        void StateSpaceFilter<T>::resetState(double lastTime, double lastValue, double lastFirstDerivative, double lastSecondDerivative) {
            lastTime_ = std::numeric_limits<double>::infinity();
            lastValue_ = 0.0;
            lastFirstDerivative_ = 0.0;
            lastSecondDerivative_ = 0.0;
        }

        template <std::floating_point T>
        std::vector<T> StateSpaceFilter<T>::pass(const std::vector<T>& values, double f0) {

            resetState();
            std::vector<T> filteredValues;
            double time(0.), timeDelta(0.001);
            for (auto val : values) {
                filteredValues.push_back(filter(val, time, f0));
                time += timeDelta;
            }
            return filteredValues;
        }

        template <std::floating_point T>
        std::ostream & operator<< (std::ostream& os, const StateSpaceFilter<T>& filter) {
            os << "Current time : " << filter.lastTime_ << std::endl;
            os << "Current value : " << filter.lastValue_ << std::endl;
            os << "Current first derivative : " << filter.lastFirstDerivative_ << std::endl;
            os << "Current second derivative : " << filter.lastSecondDerivative_ << std::endl;

            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
