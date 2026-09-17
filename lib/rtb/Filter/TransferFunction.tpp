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

#ifndef rtb_Filter_TransferFunction_tpp
#define rtb_Filter_TransferFunction_tpp

#include <cmath>
#include <complex>
#include <concepts>
#include <numbers>
#include <ostream>
#include <vector>

#include "TransferFunction.h"

namespace rtb {
    namespace filter {

        template <std::floating_point T>
        void  TransferFunction<T>::normalize() {

            Complex const normalFactor(getDenominatorCoefficient(0));
            if (std::abs(normalFactor) != 0) {
                numerator_.divideByScalar(normalFactor);
                denominator_.divideByScalar(normalFactor);
            }
        }

        template <std::floating_point T>
        TransferFunction<T>  TransferFunction<T>::operator* (const TransferFunction<T>& tf) const {

            return TransferFunction<T>(numerator_*tf.numerator_, denominator_*tf.denominator_);
        }

        template <std::floating_point T>
        typename TransferFunction<T>::Complex TransferFunction<T>::getResponseAt(double w) const {

            // w is an angle in radians per sample and is always a double; the point it is turned
            // into is a std::complex<T>. Spelling that conversion out is what lets T be float.
            return numerator_.evaluateAt(std::exp(Complex(0, static_cast<T>(w))))
                 / denominator_.evaluateAt(std::exp(Complex(0, static_cast<T>(w))));
        }

        template <std::floating_point T>
        double TransferFunction<T>::getGainAt(double w) const {

            return 20 * std::log10(std::abs(getResponseAt(w)));
        }

        template <std::floating_point T>
        double TransferFunction<T>::getPhaseAt(double w) const {

            return -std::arg<T>(getResponseAt(w));
        }

        template <std::floating_point T>
        void TransferFunction<T>::getBode(std::vector<double>& xValues, std::vector<double>& gain, std::vector<double>& phase) const {

            xValues.clear();
            gain.clear();
            phase.clear();

            for (unsigned i{ 1 }; i < static_cast<unsigned>(std::ceil(samplingFrequency_ / 2.)); ++i) {
                double w{ 2 * std::numbers::pi / samplingFrequency_ * i };
                xValues.push_back(i);
                gain.push_back(getGainAt(w));
                phase.push_back(getPhaseAt(w));
            }
        }

        template <std::floating_point U>
        std::ostream& operator<<(std::ostream& os, const TransferFunction<U>& tf) {

            os << "Num: " << tf.numerator_ << std::endl;
            os << "Den: " << tf.denominator_ << std::endl;
            return os;
        }
    }// namespace filter
}// namespace rtb

#endif
