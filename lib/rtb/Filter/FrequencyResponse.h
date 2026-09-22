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

        // What a design does to a sinusoid, sampled over a band of frequencies: the answer to "is
        // this the filter I asked for", and the numbers a plot, a report or a comparison against
        // MATLAB is made of.
        //
        // EVERYTHING HERE IS IN HERTZ, and that is the whole reason this file exists separately from
        // the getResponseAt observers on Biquad, SosFilter and TransferFunction. Those take radians
        // per sample, which is the unit the difference equation is written in; a person reading a
        // response has a cutoff in hertz and a sample rate in hertz, and doing the conversion at
        // every call site is how a factor of two pi goes missing.
        //
        // A CASCADE'S RESPONSE IS THE PRODUCT OF ITS SECTIONS' RESPONSES, and this file never
        // expands one into a single polynomial to evaluate it. That is not a preference. Measured on
        // the golden 6th-order 0.5 Hz low-pass at 1000 Hz over the committed 32-point grid: the
        // product agrees with scipy.signal.sosfreqz to 1.2e-10 dB, and the same design expanded
        // into one numerator and one denominator and evaluated by Horner reports -13.2 dB at
        // 0.1 Hz, where the design is flat. How far out it lands depends on the order the sections
        // are multiplied in -- the same six sections convolved in reverse give -5.5 dB -- which is
        // itself the finding: the expansion is what loses it, its coefficients span twenty orders
        // of magnitude and a double cannot hold their differences, so a response taken that way
        // describes a filter nobody designed. SosFilter.h makes the same point about running one.
        //
        // These functions ALLOCATE and are design-time, not sample-loop: freqz fills three vectors.
        // Set-up rules apply, so they throw std::invalid_argument naming the value that is wrong.
        //
        // Distinct objects are safe to use from different threads. One object is not -- although
        // nothing here holds state, so the only sharing question is the SosParameters or the
        // TransferFunction being read, and reading one from two threads is fine as long as nobody is
        // writing it.
        struct FrequencyResponse {
            std::vector<double> frequencyHz;
            std::vector<double> gainDb;
            std::vector<double> phaseRad;
        };

        // How freqz lays its points out between minHz and maxHz.
        //
        // Logarithmic is the default because of what these filters are. A 6 Hz low-pass at 1000 Hz
        // does everything interesting in the bottom one per cent of the band, and a linear grid
        // spends its points where the answer is already known: TransferFunction::getBode, which is
        // one point per hertz, puts FIVE points below that cutoff and 494 above it, so the corner
        // the design is named after is drawn by five samples. The 512-point log grid below puts 246
        // points under 6 Hz. Linear is there for the cases that really are uniform in frequency --
        // a notch bank, a comb, anything with structure repeating at a fixed spacing -- where a log
        // grid crowds the first harmonic and starves the twentieth.
        enum class Spacing { Linear, Logarithmic };

        // The magnitude this file stops answering below, and the decibel value that is: the gain is
        // 20*log10(max(|H|, magnitudeFloor)). A transmission zero makes |H| exactly zero -- an FIR
        // null, a notch at its own centre, a comb tooth, a low-pass at Nyquist -- and log10(0) is
        // -inf, which cannot be plotted, averaged or compared, and propagates through any
        // arithmetic a caller does afterwards. -400 dB is 380 dB below what a double-precision
        // filter can resolve, so no gain that was a number before is a different number now.
        // TransferFunction::getGainAt floors at the same 1e-20; the two spellings are separate
        // because that one is a private member of a class template this header includes, and
        // closing the loop the other way would be a cycle.
        //
        // The same floor decides whether a point has a PHASE at all, which is the paragraph on
        // freqz below.
        inline constexpr double magnitudeFloor = 1e-20;
        inline constexpr double gainDbFloor = -400.0;// 20*log10(magnitudeFloor), exactly

        // H(z) of a cascade at z = exp(2*pi*j*frequencyHz/sampleRateHz), as the product of the
        // section responses. Always evaluated in double, whatever the coefficients are stored as,
        // because a response is an analysis quantity and evaluating a float design in float would
        // report the type's round-off as the filter's.
        //
        // Throws when sos.sampleRateHz is not finite and positive, when any section carries a
        // coefficient that is not finite -- naming the section and which of the five it is, as
        // SosFilter::setParameters does for the same design -- or when frequencyHz is not finite.
        // An UNSTABLE cascade is not refused: it has a response, a large finite one, and a caller
        // asking what an unstable design does is asking a fair question about a design SosFilter
        // will not run. It also refuses a frequencyHz and sampleRateHz whose ratio overflows --
        // 1e300 Hz at a rate of 1e-300 -- because the angle is then an infinity and every answer
        // built from it is a NaN.
        //
        // It does NOT refuse a frequency above Nyquist or below zero: H is periodic in w
        // with period 2*pi and conjugate-symmetric for real coefficients, so those points are
        // defined, and asking for one is how a caller checks what an alias lands on. freqz refuses
        // them for its GRID, where they would be a mistake rather than a question.
        //
        // A cascade with no sections answers exactly 1: the product over nothing is one, which is
        // the identity, and an identity is what a filter with no sections is. SosFilter refuses to
        // be built from such a design; describing one is a different question from running it.
        template <std::floating_point T = double>
        [[nodiscard]] std::complex<double> responseAtHz(const SosParameters<T>& sos, double frequencyHz);

        // The same for a transfer function, which carries its own sampling frequency. Throws when
        // that frequency is not finite and positive -- a TransferFunction built from pasted
        // coefficients has none unless the caller passed one -- and when frequencyHz is not finite.
        //
        // In double for this overload too, and for the same reason: the coefficients are read one
        // at a time through TransferFunction's public accessors and evaluated by this file's own
        // Horner loop, rather than by TransferFunction::getResponseAt, which evaluates in the type
        // it stores. Otherwise one function name would answer at analysis quality for a float
        // cascade and at float quality for a float transfer function. Measured on the
        // well-conditioned first-order b = {1, 0.5j}, a = {1, -0.3 + 0.2j} narrowed to float:
        // evaluating in float was 1.34e-7 relative away from the same coefficients widened to
        // double; the widened evaluation is 1.46e-8 from scipy, which is what the float STORAGE of
        // those coefficients costs and is all that is left to cost.
        //
        // What double arithmetic does NOT rescue is a float design that was expanded: a 4th-order
        // 6 Hz Butterworth at 1000 Hz written as one float polynomial reports +0.314 dB at 1 Hz,
        // where the design is down by 2.6e-6 dB and the same polynomial in double says so, because
        // the five coefficients whose cancellation it depends on are already wrong. Evaluating
        // them exactly is what makes that 0.314 dB rather than the 0.099 dB float arithmetic
        // reported: float's round-off was partly cancelling the damage float's storage had done.
        // The float CASCADE of that same design stays within 1.7e-4 dB of the double one across the
        // whole band. Narrow-band designs belong in sections at any precision, and in float the
        // margin is gone.
        template <std::floating_point T = double>
        [[nodiscard]] std::complex<double> responseAtHz(const TransferFunction<T>& tf, double frequencyHz);

        // The response over a grid of `points` frequencies from minHz to maxHz inclusive.
        //
        // minHz = maxHz = 0 asks for the default band, [sampleRateHz/1e4, sampleRateHz/2]: four
        // decades below the SAMPLE RATE, so 3.699 below Nyquist -- measured on a 5th-order 6 Hz
        // design at 1000 Hz the grid runs 0.1 Hz to 500 Hz -- which covers every design in this
        // library at every rate it is used at, and stops AT Nyquist rather than short of it because
        // that is where a low-pass has its zero and where a caller checking one looks -- the GAIN
        // there is that zero, and what the PHASE there is worth is the next paragraph. Both ends
        // are the default or neither; a zero in one argument alone is rejected as the out-of-range
        // value it is, rather than silently meaning something different from the zero beside it.
        //
        // A POINT WHOSE MAGNITUDE IS AT OR BELOW magnitudeFloor HAS NO PHASE, and phaseRad is a
        // quiet NaN there. The default band ends exactly AT Nyquist, which is exactly where every
        // low-pass and band-stop in this library puts a transmission zero: |H| is then zero --
        // measured, EXACTLY zero for 88 of the 200 committed designs, because b0 + b1 z^-1 + b2
        // z^-2 with (1, 2, 1) at z^-1 = -1 cancels to the last bit -- and std::arg answers 0 for
        // it, which is a number and not a phase. Unwrapped, that 0 lands anywhere within pi of its
        // neighbour, so the group delay built from it was out by three orders of magnitude and
        // came back NEGATIVE for 48 of those 200 designs: butter(5, 6 Hz, 1000 Hz) reported
        // -0.0302 s at the top of its default band where the delay is +3.05e-5 s. A NaN is the
        // same answer a caller cannot plot without noticing.
        //
        // The floor is deliberately the gain's, which makes the rule one sentence -- where the gain
        // is at its floor there is no phase -- and makes it conservative. A CASCADE's phase
        // survives far below it, because a product of section responses never cancels: measured,
        // the 10th-order 0.5 Hz design's group delay at 484 Hz, where |H| is 1.2e-41, is still
        // within 2e-4 of the analytic value, and it is refused with the rest. What is refused with
        // it is the case no magnitude distinguishes from that one -- a near-cancellation INSIDE a
        // section, which is what a notch, a band-stop and a low-pass at Nyquist are -- and it is
        // refused wherever it happens and not only at the edge a default band stops on.
        //
        // The two ends are placed exactly on minHz and maxHz. Building them out of a logarithm and
        // an exponential instead leaves the last point an ulp or two past maxHz, and a grid that was
        // asked to stop at Nyquist would then step over it.
        //
        // THE PHASE IS UNWRAPPED ALONG THE GRID. std::arg answers in (-pi, pi], so the phase of any
        // design steeper than a first-order one folds back by 2*pi one or more times across the
        // band, and a plot, a slope or a group delay taken from the folded values is wrong at every
        // fold. Each point is therefore placed on the branch nearest the last point that has a
        // phase:
        //
        //     phase[0] = arg(H(f[0]))
        //     phase[i] = phase[p] + remainder(arg(H(f[i])) - phase[p], 2*pi)
        //
        // where p is the last point before i whose magnitude cleared magnitudeFloor, which is i-1
        // unless a run of points that have no phase lies between them. That is numpy.unwrap's rule,
        // and its limit is worth stating because it is not a round-off limit: it assumes the true
        // phase moves by less than pi between adjacent grid points. It cannot detect a violation --
        // nothing in the samples distinguishes a step of 1.1*pi from one of -0.9*pi -- so a design
        // whose group delay is long compared with the grid spacing needs MORE POINTS, and no other
        // rule would rescue it. Stepping over a run of points with no phase rather than starting
        // again at its far end is what keeps a notch from putting a jump of 2*pi in the middle of
        // an otherwise continuous curve, and it makes the less-than-pi assumption apply to the
        // whole run at once, which is one more reason a design with a deep notch in it wants
        // points. phase[0] itself is the principal value, so the whole curve is only defined up to
        // the 2*pi that arg picked at the first point; freqz's default grid starts four decades
        // below the sample rate, so 3.699 below Nyquist, where every design in this library is
        // within a few degrees of its DC phase.
        //
        // Throws std::invalid_argument naming the value when points is below 2 (a grid of one point
        // has no spacing and no phase to unwrap along), when minHz or maxHz is not finite, when
        // minHz is not positive (a log grid has no zero, and the default band exists so that a
        // caller does not have to invent one), when maxHz is above Nyquist, when minHz is not below
        // maxHz, when the sampling rate is not finite and positive, or when a section carries a
        // coefficient that is not finite. The design is checked before the band, so a design with
        // no response is reported as that rather than as whatever the band would have been.
        template <std::floating_point T = double>
        [[nodiscard]] FrequencyResponse freqz(const SosParameters<T>& sos, std::size_t points = 512,
                                              Spacing spacing = Spacing::Logarithmic,
                                              double minHz = 0.0, double maxHz = 0.0);

        template <std::floating_point T = double>
        [[nodiscard]] FrequencyResponse freqz(const TransferFunction<T>& tf, std::size_t points = 512,
                                              Spacing spacing = Spacing::Logarithmic,
                                              double minHz = 0.0, double maxHz = 0.0);

        // The group delay at one grid point, in seconds: tau = -dphase/dw = -(1/2pi) dphase/df,
        // by a central difference of the UNWRAPPED phase over the two neighbouring points. It is
        // how long a narrow-band component around that frequency is held up by the filter, and for
        // a real-time caller it is the number that has to be traded against roll-off.
        //
        // A central difference rather than a one-sided one because its truncation error is second
        // order in the spacing, and the phase of these designs is smooth: on a 0.0005 Hz linear
        // grid the central and the forward difference of a 6 Hz Butterworth at 1000 Hz agree to
        // 2e-8 relative. At the two ends of the grid there is no neighbour on one side and the one-sided
        // difference is used instead, which is first order; the ends of a log grid are also where
        // its spacing is widest in absolute terms, so a caller that needs the delay AT a frequency
        // asks for a grid that has that frequency in its interior.
        //
        // Reading it off a FOLDED phase would be wrong by one whole period of the fold at every
        // point either side of a wrap, which is why freqz unwraps rather than leaving it to the
        // caller.
        //
        // NaN when either of the two points it differences has no phase -- the two top indices of
        // a default band that ends on a transmission zero, and both neighbours of a notch. It is
        // the difference of a NaN and it is the answer: there is no delay to report where there is
        // no phase, and a caller who wants one either moves the band or adds points until the
        // frequency it cares about has neighbours with a magnitude above magnitudeFloor. A central
        // difference never reads the point it is asked about, so a LONE point with no phase still
        // has a delay, taken across it; it is its two neighbours that do not.
        //
        // Throws std::invalid_argument naming the value when frequencyHz and phaseRad are different
        // lengths, when there are fewer than two points, when index is not below the number of
        // points, or when the two frequencies it differences are equal -- which cannot happen on a
        // grid freqz built, and can on one assembled by hand.
        [[nodiscard]] inline double groupDelaySeconds(const FrequencyResponse& response, std::size_t index);

        // A summary line, not a table: a response is 512 points by default and printing them all
        // would bury whatever a diagnostic was printed beside. The band and the extreme gains are
        // what says at a glance whether the thing in hand is the response that was wanted.
        inline std::ostream& operator<<(std::ostream& os, const FrequencyResponse& response);
    }// namespace filter
}// namespace rtb

// The definitions. They sit in a .tpp so that this header stays the interface; it is included
// here, inside the guard, because a function template has no separate translation unit.
#include "FrequencyResponse.tpp"

#endif
