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

#ifndef rtb_Filter_FrequencyResponse_h
#define rtb_Filter_FrequencyResponse_h

#include <complex>
#include <concepts>
#include <cstddef>
#include <ostream>
#include <vector>

#include "Biquad.h"
#include "TransferFunction.h"
#include "Types.h"

namespace rtb {
    namespace filter {

        // What a design does to a sinusoid, sampled over a band of frequencies.
        //
        // EVERYTHING HERE IS IN HERTZ, which is the reason this file exists separately from the
        // getResponseAt observers on Biquad, SosFilter and TransferFunction: those take radians per
        // sample, and converting at every call site is how a factor of two pi goes missing.
        //
        // A cascade's response is the product of its sections' responses, never the response of an
        // expanded polynomial: measured on the golden 6th-order 0.5 Hz low-pass at 1000 Hz, the
        // product agrees with scipy.signal.sosfreqz to 1.2e-10 dB, while the expanded form reports
        // -13.2 dB at 0.1 Hz, where the design is flat.
        //
        // These functions allocate, and throw std::invalid_argument naming the value that is wrong.
        struct FrequencyResponse {
            std::vector<double> frequencyHz;
            std::vector<double> gainDb;
            std::vector<double> phaseRad;
        };

        // How freqz lays its points out between minHz and maxHz. Logarithmic is the default because
        // these designs do everything interesting in the bottom per cent of the band: the 512-point
        // log grid puts 246 points below a 6 Hz cutoff at 1000 Hz, where one point per hertz puts
        // five. Linear is for structure repeating at a fixed spacing, such as a notch bank.
        enum class Spacing { Linear, Logarithmic };

        // The magnitude this file stops answering below, and the decibel value that is: the gain is
        // 20*log10(max(|H|, magnitudeFloor)). A transmission zero makes |H| exactly zero and
        // log10(0) is -inf; -400 dB is 380 dB below what a double-precision filter can resolve. The
        // same floor decides whether a point has a PHASE at all, which is the paragraph on freqz.
        inline constexpr double magnitudeFloor = 1e-20;
        inline constexpr double gainDbFloor = -400.0;// 20*log10(magnitudeFloor), exactly

        // H(z) of a cascade at z = exp(2*pi*j*frequencyHz/sampleRateHz), as the product of the
        // section responses. Always evaluated in double, whatever the coefficients are stored as,
        // so that a float design's round-off is not reported as the filter's.
        //
        // Throws when sos.sampleRateHz is not finite and positive, when any section carries a
        // coefficient that is not finite, when frequencyHz is not finite, or when the two ratio to
        // an infinite angle. An UNSTABLE cascade is NOT refused, nor is a frequency above Nyquist
        // or below zero, where H is still defined; freqz refuses those for its GRID. A cascade with
        // no sections answers exactly 1.
        template <std::floating_point T = double>
        [[nodiscard]] std::complex<double> responseAtHz(const SosParameters<T>& sos, double frequencyHz);

        // The same for a transfer function, which carries its own sampling frequency. Throws when
        // that frequency is not finite and positive, and when frequencyHz is not finite.
        //
        // In double for this overload too, through this file's own Horner loop rather than
        // TransferFunction::getResponseAt, which evaluates in the type it stores: otherwise one
        // function name would answer at analysis quality for a float cascade and at float quality
        // for a float transfer function. What double arithmetic does NOT rescue is a float design
        // that was EXPANDED: a 4th-order 6 Hz Butterworth at 1000 Hz as one float polynomial
        // reports +0.314 dB at 1 Hz, where the design is down by 2.6e-6 dB.
        template <std::floating_point T = double>
        [[nodiscard]] std::complex<double> responseAtHz(const TransferFunction<T>& tf, double frequencyHz);

        // The response over a grid of `points` frequencies from minHz to maxHz inclusive.
        //
        // minHz = maxHz = 0 asks for the default band, [sampleRateHz/1e4, sampleRateHz/2], ending
        // AT Nyquist rather than short of it, because that is where a low-pass has its zero. Both
        // ends are the default or neither, and both are placed exactly on minHz and maxHz: a grid
        // built out of a logarithm and an exponential lands an ulp or two past maxHz.
        //
        // A POINT WHOSE MAGNITUDE IS AT OR BELOW magnitudeFloor HAS NO PHASE, and phaseRad is a
        // quiet NaN there: std::arg answers 0 at a transmission zero, which is a number and not a
        // phase, and the group delay built from it came back NEGATIVE for 48 of 200 committed
        // designs -- butter(5, 6 Hz, 1000 Hz) reported -0.0302 s where the delay is +3.05e-5 s.
        //
        // THE PHASE IS UNWRAPPED ALONG THE GRID, each point placed on the branch nearest the last
        // point that HAS a phase, which is numpy.unwrap's rule and stops a notch from putting a
        // jump of 2*pi in the middle of a continuous curve. It assumes the true phase moves by less
        // than pi between adjacent points and cannot detect a violation, so a design whose group
        // delay is long compared with the grid spacing needs MORE POINTS.
        //
        // Throws std::invalid_argument naming the value when points is below 2, when minHz or maxHz
        // is not finite, when minHz is not positive, when maxHz is above Nyquist, when minHz is not
        // below maxHz, when the sampling rate is not finite and positive, or when a section carries
        // a coefficient that is not finite. The design is checked before the band.
        template <std::floating_point T = double>
        [[nodiscard]] FrequencyResponse freqz(const SosParameters<T>& sos, std::size_t points = 512,
                                              Spacing spacing = Spacing::Logarithmic,
                                              double minHz = 0.0, double maxHz = 0.0);

        template <std::floating_point T = double>
        [[nodiscard]] FrequencyResponse freqz(const TransferFunction<T>& tf, std::size_t points = 512,
                                              Spacing spacing = Spacing::Logarithmic,
                                              double minHz = 0.0, double maxHz = 0.0);

        // The group delay at one grid point, in seconds: tau = -(1/2pi) dphase/df, by a central
        // difference of the UNWRAPPED phase over the two neighbouring points, and by a one-sided
        // difference at the two ends of the grid. The central form is second order in the spacing:
        // on a 0.0005 Hz linear grid it agrees with the forward difference to 2e-8 relative.
        //
        // NaN when either of the two points it differences has no phase -- both neighbours of a
        // notch, and the top of a default band that ends on a transmission zero. A central
        // difference never reads the point it is asked about, so a LONE point with no phase still
        // has a delay, taken across it.
        //
        // Throws std::invalid_argument naming the value when frequencyHz and phaseRad are different
        // lengths, when there are fewer than two points, when index is not below the number of
        // points, or when the two frequencies it differences are equal.
        [[nodiscard]] inline double groupDelaySeconds(const FrequencyResponse& response, std::size_t index);

        // A summary line, not a table: a response is 512 points by default.
        inline std::ostream& operator<<(std::ostream& os, const FrequencyResponse& response);
    }// namespace filter
}// namespace rtb

#include "FrequencyResponse.tpp"

#endif
