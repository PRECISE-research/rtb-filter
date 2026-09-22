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

#ifndef rtb_Filter_CombFilter_h
#define rtb_Filter_CombFilter_h

#include <complex>
#include <concepts>
#include <cstddef>
#include <ostream>
#include <span>
#include <vector>

namespace rtb {
    namespace filter {

        // A comb filter: one delay line of D samples, and therefore one feature -- a null or a
        // peak -- at DC and at every multiple of fs/D up to Nyquist, all for the cost of a single
        // biquad. That is what makes it the cheapest way to take mains interference and its whole
        // harmonic series out of a recording: a 50 Hz notch bank at 2000 Hz needs nineteen biquads
        // to cover everything below Nyquist -- harmonicNotchBank(50, 30, 2000, 25) returns 19,
        // because the twentieth harmonic is 1000 Hz, which is Nyquist itself -- while a comb needs
        // two forty-sample delay lines and three multiplies.
        //
        // The four transfer functions, with z^-D the delay line and r the feedback:
        //
        //   Feedback    Notching   ((1+r)/2)*(1 - z^-D)/(1 - r*z^-D)
        //   Feedback    Peaking    ((1-r)/2)*(1 + z^-D)/(1 - r*z^-D)
        //   Feedforward Notching   (1 - z^-D)/2
        //   Feedforward Peaking    (1 + z^-D)/2
        //
        // The feedback forms are the useful ones for interference: their nulls are exact and
        // arbitrarily narrow, and |H| = 1 exactly midway between two nulls, so everything that is
        // not within a fraction of a hertz of a harmonic passes through untouched. The -3 dB width
        // of one null is (1-r)*f0/pi -- measured against the exact transfer function at f0 = 50 Hz
        // and fs = 2000 Hz, that formula underestimates the true width by 5.17 % at r = 0.9
        // (1.59155 Hz against 1.67377 Hz), by 2.54 % at r = 0.95, by 1.01 % at r = 0.98 and by
        // 0.50 % at r = 0.99. It is a design formula for a narrow comb, not an identity.
        //
        // The feedforward forms have no poles, so they are unconditionally stable and exactly
        // linear phase: the notching one delays by D/2 samples and its |H| is a sine lobe between
        // nulls rather than a flat passband, which is a very different thing to run a signal
        // through. Its -3 dB width is exactly f0/2. Use it when phase matters more than passband
        // flatness, and the feedback form otherwise.
        //
        // AN EXACT ZERO AT DC. Both notching forms have a null at DC -- it is the k = 0 member of
        // the harmonic series, and there is no way to keep it while keeping the others. A notching
        // comb therefore removes the mean of the signal, and for a force plate trace, a joint angle
        // or anything else whose absolute level is the measurement, that destroys the data while
        // leaving it looking perfectly plausible. For those signals use harmonicNotchBank(), whose
        // DC gain is 1.0 and which also accepts a fundamental that is not an exact divisor of the
        // sample rate.
        //
        // INTEGER DELAY ONLY. D = fs/f0 must be a whole number, and setParameters throws naming the
        // ratio and the nearest fundamental that does divide when it is not. The obvious repair --
        // a Thiran or Lagrange fractional delay in the feedback path -- is deliberately NOT
        // implemented. A fractional delay is an allpass or an FIR whose own phase is frequency
        // dependent, so the loop delay differs per harmonic; the effective pole radius, and with it
        // the notch width, then differs per harmonic too, and the single bound 0 <= r < 1 that
        // makes this class stable by construction no longer describes it. That is more machinery
        // and more failure modes than the two exact alternatives already in the library:
        // harmonicNotchBank() for a fixed arbitrary fundamental, AdaptiveLineCanceller() for one
        // that drifts.
        //
        // SET-UP THROWS, THE SAMPLE LOOP DOES NOT. The constructors and setParameters validate the
        // design, allocate the delay line and throw std::invalid_argument naming the value that is
        // wrong. After that filter, process, resetState and every observer are noexcept and
        // allocate nothing, so the filter can be called from a control or audio thread. The sample
        // loop contains no modulo either: the circular index wraps with a comparison.
        //
        // NON-FINITE INPUT POLICY, the same as SosFilter's and for the same reason. A NaN that
        // enters the delay line of a feedback comb is still there D samples later, is fed back, and
        // never leaves; one dropout from a sensor would destroy the rest of the recording. filter()
        // and process() therefore test each input sample and, for a non-finite one, return the last
        // valid output and leave the state completely untouched, so the samples after the bad one
        // are exactly the samples they would have been had it never been offered. That is a hold
        // and not an interpolation. isLastInputFinite() describes THE LAST SAMPLE OFFERED and
        // nothing else: after a process() over a block that contained a dropout but ended on a good
        // sample it is true again.
        //
        // Distinct objects are safe to use from different threads. One object is not: filter()
        // reads and writes the delay line and the circular index with no synchronisation at all.
        template <std::floating_point T = double>
        class CombFilter {

        public:
            // Nested rather than at namespace scope because rtb::filter::Response already names the
            // four shapes a Butterworth design can have, and a comb's notching/peaking choice is a
            // different question about a different object.
            enum class Response { Notching, Peaking };
            enum class Form { Feedforward, Feedback };

            struct Parameters {
                double fundamentalHz{ 50.0 };
                double sampleRateHz{ 2000.0 };
                Response response{ Response::Notching };
                Form form{ Form::Feedback };
                // r. Used by Form::Feedforward not at all, but validated for both forms, so that
                // switching the form on a Parameters that has been carried around does not
                // suddenly reject it.
                double feedback{ 0.98 };
                // How far sampleRateHz/fundamentalHz may sit from a whole number. The default
                // admits the rounding of an exact ratio written as a decimal and nothing else. It
                // is an ABSOLUTE tolerance on that ratio, so it is a tighter and tighter relative
                // statement as the delay grows: 1e-9 of a whole number is 2.5e-11 of a 40-sample
                // delay and 1e-16 of the ten-million-sample maximum.
                double integerDelayTolerance{ 1e-9 };
            };

            // NOT "= default", and that is a decision. A comb with no delay line has no sensible
            // sample loop: unlike SosFilter, which passes its input through when it holds no
            // sections, there is no delay length that means "not a comb yet". So the default
            // constructor builds the filter the default Parameters describe -- a 50 Hz notching
            // comb at 2000 Hz -- and the class has no state in which filter() is not usable. It
            // allocates D samples, which is the only reason it is not noexcept.
            CombFilter();
            explicit CombFilter(const Parameters& parameters);

            // Set-up. Validates, allocates the delay line and throws; never call it from a sample
            // loop. Resets the state, because the old delay line belongs to the old design.
            void setParameters(const Parameters& parameters);
            [[nodiscard]] const Parameters& getParameters() const noexcept { return p_; }
            [[nodiscard]] std::size_t getDelaySamples() const noexcept { return delayX_.size(); }
            [[nodiscard]] double getSampleRateHz() const noexcept { return p_.sampleRateHz; }

            // The -3 dB width of ONE comb feature: a null for Response::Notching, a peak for
            // Response::Peaking, which are the same width because they are set by the same pole.
            // (1-r)*f0/pi for Form::Feedback, with the accuracy measured at the top of this file;
            // exactly f0/2 for Form::Feedforward, where |H| is |sin(wD/2)| or |cos(wD/2)| and the
            // -3 dB points sit a quarter of the way to the next feature.
            //
            // This and getPoleRadius() describe the DESIGN, so they are computed from the double in
            // Parameters and not from the coefficients the recursion runs on, which for
            // CombFilter<float> are that design narrowed to float (2e-8 apart at r = 0.98). This is
            // the number to quote in a design document; what the samples do is what
            // floatAgreesWithDouble measures.
            [[nodiscard]] double getNotchBandwidthHz() const noexcept { return bandwidthHz_; }

            // The magnitude of every pole of the feedback form, r^(1/D): the D poles are the Dth
            // roots of r, so they sit on that circle, evenly spaced at the harmonics. 0 for
            // Form::Feedforward, which has no poles. Every pole is strictly inside the unit circle
            // for every r this class accepts, which is the whole of the stability argument --
            // there is no root-finding to do. The returned double is never above 1, and for 1 - r
            // below about D*eps it rounds up to exactly 1: the pole is still inside, the double is
            // not able to say so, and 1 - r is the quantity that carries the precision there.
            [[nodiscard]] double getPoleRadius() const noexcept;

            // The sample loop. noexcept, allocation-free, no modulo.
            T filter(T x) noexcept;

            // Block forms. They do NOT reset the state, so filtering a long signal in blocks is the
            // same as filtering it in one call, and they are correct when out and in are the same
            // memory. A size mismatch is a programming error, not a run-time condition: assert in
            // debug, undefined otherwise.
            void process(std::span<const T> in, std::span<T> out) noexcept;
            void process(std::span<T> samples) noexcept;

            void resetState() noexcept;

            // Seed the delay line with the state the filter would have settled into for a constant
            // input of steadyValue, so that there is no start-up transient. The delayed inputs are
            // steadyValue and the delayed outputs are steadyValue times the DC gain, which is 0 for
            // either notching form and 1 for either peaking form. Seeding a notching comb is
            // therefore how a caller says "the level I am starting from is not interference":
            // without it the first D samples of a 700 N force trace come out as 700 N and then
            // decay, and with it they come out as 0 from the first sample.
            //
            // A NON-FINITE steadyValue resets to rest instead of seeding: the seed goes straight
            // into the recursion, and nothing downstream would catch it while isLastInputFinite()
            // went on reporting true.
            void resetState(T steadyValue) noexcept;

            // False when the last sample offered to filter() or process() was a NaN or an infinity,
            // true again after the next finite sample. Reset by both resetState overloads and by
            // setParameters.
            [[nodiscard]] bool isLastInputFinite() const noexcept { return lastInputFinite_; }

            // H(z) at z = exp(j*radiansPerSample), from the closed form above rather than from a
            // run. Always evaluated in double, whatever the sample type: a response is an analysis
            // quantity, and evaluating a float design in float would report the type's round-off as
            // the filter's.
            [[nodiscard]] std::complex<double> getResponseAt(double radiansPerSample) const noexcept;

        private:
            Parameters p_{};
            // Sized D at set-up and never resized afterwards, which is what makes the sample loop
            // allocation-free. delayY_ is kept for the feedforward form too, where its coefficient
            // is zero: one wasted store per sample buys a sample loop with no branch on the form,
            // and it goes into a cache line the same iteration already wrote.
            //
            // Two lines of D and not the one a direct form II would need (v[n] = x[n] + r*v[n-D],
            // y[n] = g*(v[n] + s*v[n-D])). That halves the storage and is rejected anyway: its
            // single state settles at 1/(1-r) times the input at a harmonic -- fifty times at
            // r = 0.98, measured at 43 after 4000 samples of a unit sine -- so it loses five bits
            // of headroom exactly where a notching comb is asked to work hardest.
            std::vector<T> delayX_;
            std::vector<T> delayY_;
            // Reads and then writes the same slot: what is read is x[n-D] and y[n-D], what is
            // written is x[n] and y[n]. One index, not two.
            std::size_t readWriteIndex_{ 0 };
            T gain_{ 1 };
            T numeratorSign_{ -1 };
            T feedback_{ 0 };
            double bandwidthHz_{ 0.0 };
            T lastOutput_{};
            bool lastInputFinite_{ true };
        };

        // r = 1 - pi*bandwidthHz/fundamentalHz, the inverse of the width formula above. Throws
        // std::invalid_argument naming the value when the arguments are not positive and finite, or
        // when the width asked for is fundamentalHz/pi or wider: that needs r <= 0, which is a
        // filter with no feedback rather than a very wide notch.
        [[nodiscard]] inline double combFeedbackFromBandwidth(double fundamentalHz, double bandwidthHz);

        // bandwidthHz = (1-r)*fundamentalHz/pi. Throws unless fundamentalHz is positive and finite
        // and 0 <= feedback < 1.
        [[nodiscard]] inline double combBandwidthFromFeedback(double fundamentalHz, double feedback);

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const CombFilter<T>& filter);
    }// namespace filter
}// namespace rtb

// The definitions. They sit in a .tpp so that this header stays the interface; it is included
// here, inside the guard, because a class template has no separate translation unit.
#include "CombFilter.tpp"

#endif
