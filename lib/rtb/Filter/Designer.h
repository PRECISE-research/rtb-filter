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

#ifndef rtb_Filter_Designer_h
#define rtb_Filter_Designer_h

#include <cmath>
#include <concepts>
#include <numbers>

#include "DeprecatedNamespace.h"
#include "Polynomial.h"
#include "TransferFunction.h"

namespace rtb {
    namespace filter {
        enum class Type { LowPass, HighPass, BandPass };

        template <std::floating_point T = double>
        TransferFunction<T> butter2ndOrder(double wc) {
            double const k1{ std::numbers::sqrt2*wc };
            double const k2{ wc*wc };
            double const b0{ k2 / (1 + k1 + k2) };
            double const b1{ 2 * b0 };
            double const b2{ b0 };
            double const a0{ 1 };
            double const a1{ -2 * b0*(1. / k2 - 1.) };
            double const a2{ b0 + b1 + b2 - a1 - 1. };
            // The coefficients are derived in double whatever T is, so that a float design is the
            // double design rounded once at the end rather than a cascade of single-precision
            // intermediates. The conversion has to be written out: a braced initialiser list does
            // not narrow, so { b0, b1, b2 } is ill-formed for Polynomial<float> and butter2ndOrder
            // could not be instantiated for float at all.
            Polynomial<T> num({ static_cast<T>(b0), static_cast<T>(b1), static_cast<T>(b2) });
            Polynomial<T> den({ static_cast<T>(a0), static_cast<T>(a1), static_cast<T>(a2) });
            return TransferFunction<T>(num, den);
        }

        template <std::floating_point T = double>
        TransferFunction<T> butter2ndOrder(double fc, double fs) {

            double const wc{ std::tan((std::numbers::pi*fc) / fs) };
            TransferFunction<T> tf(butter2ndOrder<T>(wc));
            tf.setSamplingFrequency(fs);
            return tf;
        }

        template <std::floating_point T = double>
        TransferFunction<T> butter(unsigned order, double fc, double fs) {
            TransferFunction<T> tf(butter2ndOrder<T>(fc, fs));
            for (unsigned i{ 2 }; i < order; i += 2)
                tf = tf*butter2ndOrder<T>(fc, fs);
            tf.setSamplingFrequency(fs);
            return tf;
        }
    }// namespace filter

    // The pre-1.0 spelling of the names above. DeprecatedNamespace.h says why the attribute is
    // repeated here; declaring names inside the namespace is not a use of it, so our own headers do
    // not warn.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {
        using filter::Type;
        using filter::butter2ndOrder;
        using filter::butter;
    }// namespace Filter
}// namespace rtb

#endif
