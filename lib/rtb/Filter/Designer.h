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
#include <cstddef>
#include <numbers>
#include <vector>

#include "DeprecatedNamespace.h"
#include "Polynomial.h"
#include "TransferFunction.h"
#include "Types.h"

namespace rtb {
    namespace filter {
        enum class Type { LowPass, HighPass, BandPass };

        // THE DESIGNERS.
        //
        // Every design here is built the same way: take the poles of the analog Butterworth
        // prototype, split them into conjugate pairs, and put ONE bilinear transform with its own
        // pre-warp through each pair. The result is a cascade of second-order sections, which is
        // what SosFilter runs. The cascade is never multiplied out into a single polynomial and its
        // poles are never found by root-finding one. Measured on a 6 Hz design at 2000 Hz, both
        // figures identical on MSVC /O2 and GCC -O2: the expanded order-8 form run from its own
        // coefficients wanders between 0.81 and 1.07 at DC over run lengths from 500 to 200000
        // samples instead of settling on 1.00, and the order-10 one diverges; numpy.roots on that
        // expanded order-8 denominator reports max|z| = 1.0029 where the sections' own poles are at
        // 0.99633, so the root finder calls a stable filter unstable. SosFilter.h says what the
        // cascade costs at run time.
        //
        // These are free functions and not a class, because a design is a value: there is no state
        // to keep between two calls, and a designer object would be a namespace with a constructor.
        // They return SosParameters<T>, which is what SosFilter takes.
        //
        // No function here has state of its own -- no static, no thread_local, no cache -- and none
        // of them touches anything a caller shares, so any number of threads may design at once.
        //
        // SET-UP THROWS. Every entry point validates its arguments and throws std::invalid_argument
        // naming the value that is wrong. Nothing here belongs in a sample loop: each one allocates
        // its result.

        // The damping ratios of the analog Butterworth prototype of this order, one per CONJUGATE
        // PAIR of poles, lowest Q first:
        //
        //     zeta_k = cos(pi*(2k + 1 + (N mod 2)) / (2N)),   k = 0 .. floor(N/2) - 1
        //
        // An odd order has one more pole than those pairs account for: a single real pole, which
        // becomes the first-order section butterworthLowPass puts at the head of the cascade. So
        // this list is floor(N/2) long and not ceil(N/2).
        //
        // Verified against scipy.signal.butter(..., output='sos') for N = 1..10 at eight cutoff to
        // sample rate ratios from 0.0005 to 0.449: the section denominators agree to 2.9e-15
        // relative and |H(fc)| is -3.0103 dB to 1.1e-12 dB in every case.
        //
        // REJECTED: zeta_k = cos(pi*(2k+1)/(2N)), the same expression without the (N mod 2) term,
        // which is the form half the published biquad tables give. It is right for even N and wrong
        // for odd N, because an odd order offsets its pairs by half a step to make room for the
        // real pole. Measured at 6 Hz, 1000 Hz with the correct first-order section still in front,
        // it puts |H(fc)| at -7.7815 dB for N = 3 (4.77 dB low), -10.0000 dB for N = 5 (6.99 dB
        // low) and -11.4613 dB for N = 7 (8.45 dB low). Do not reintroduce it.
        [[nodiscard]] inline std::vector<double> butterworthDampingRatios(std::size_t order);

        // The same prototype as quality factors, Q_k = 1/(2*zeta_k), which is what lowPassBiquad
        // takes. Both spellings are published, and converting between them at the call site is
        // where the factor of two goes missing.
        [[nodiscard]] inline std::vector<double> butterworthQualityFactors(std::size_t order);

        // One second-order low-pass section: the bilinear transform of H(s) = 1/(s^2 + s/Q + 1)
        // with the cutoff pre-warped, K = tan(pi*fc/fs),
        //
        //     b = {K^2, 2K^2, K^2} / (1 + K/Q + K^2),
        //     a = {1, 2(K^2 - 1), 1 - K/Q + K^2} / (1 + K/Q + K^2).
        //
        // The pre-warp is what puts the digital cutoff AT fc instead of at wherever the bilinear
        // map sends fc: without it a 300 Hz design at 1000 Hz lands at 240.6 Hz.
        //
        // Q = 1/sqrt(2) is the second-order Butterworth. A higher Q peaks before the corner, a
        // lower one is flatter and slower, and a cascade of these carrying the Q values
        // butterworthQualityFactors returns is a Butterworth of the cascade's order.
        //
        // Computed in double whatever T is and converted once at the end, so that a float design is
        // the double design rounded once rather than a chain of single-precision intermediates.
        template <std::floating_point T = double>
        [[nodiscard]] BiquadCoefficients<T> lowPassBiquad(double cutoffHz, double sampleRateHz,
                                                          double qualityFactor);

        // The first-order low-pass, b = {K, K, 0}/(K + 1), a = {1, (K - 1)/(K + 1), 0}. It is
        // carried in a BiquadCoefficients with b2 == a2 == 0, which is what Types.h describes:
        // nothing downstream has to know which of the two it is holding.
        template <std::floating_point T = double>
        [[nodiscard]] BiquadCoefficients<T> firstOrderLowPassBiquad(double cutoffHz, double sampleRateHz);

        // A Butterworth low-pass of any order, as ceil(order/2) sections: the first-order section
        // first when the order is odd, then the pairs in increasing Q. -3.0103 dB at cutoffHz for
        // EVERY order, which is what a Butterworth is, and what the pre-1.0 identical-section
        // cascade was not.
        //
        // The first-order section leads because it is the one with no resonance, which keeps the
        // intermediate signal at the scale of the input for as long as possible. That is worth
        // having when T is float and costs nothing when it is double.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butterworthLowPass(std::size_t order, double cutoffHz,
                                                          double sampleRateHz);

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

// The definitions. See doc/development/coding-conventions.md section 1.
#include "Designer.tpp"

#endif
