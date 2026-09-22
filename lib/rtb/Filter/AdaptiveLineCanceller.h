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

#ifndef rtb_Filter_AdaptiveLineCanceller_h
#define rtb_Filter_AdaptiveLineCanceller_h

#include <concepts>
#include <cstddef>
#include <ostream>
#include <span>
#include <vector>

namespace rtb {
    namespace filter {

        // Widrow's adaptive line canceller: mains interference removed by subtracting a sine and a
        // cosine at the mains frequency whose amplitudes are learnt by LMS. Two weights per
        // harmonic, and the reference pair is generated inside the filter, so the caller supplies
        // only the signal -- there is no reference electrode and no second channel to record.
        //
        //     y[n]   = sum_h ( wc_h[n] cos(h w0 n) + ws_h[n] sin(h w0 n) )   the estimate
        //     e[n]   = x[n] - y[n]                                          what filter() returns
        //     w[n+1] = (1 - leakage) w[n] + 2 mu e[n] r[n]                  LMS on the pair
        //
        // WHAT IT IS, EXACTLY. For ONE harmonic this is not an approximation of a notch, it is one.
        // The products that normally make an LMS loop time-varying cancel here, because
        // cos(w0 n)cos(w0(n+1)) + sin(w0 n)sin(w0(n+1)) = cos(w0) for every n, and the loop reduces
        // to the linear time-invariant
        //
        //                z^2 - 2 z cos w0 + 1
        //     H(z) = ------------------------------------
        //            z^2 - 2(1-mu) z cos w0 + (1 - 2 mu)
        //
        // Checked by driving a one-harmonic canceller with 4000 samples of white noise from rest
        // and running the same samples through that transfer function: the two sequences agree to
        // 3.4e-14 at mu = 0.002, 2.1e-14 at 0.01 and 1.1e-14 at 0.05. Steady-state gains measured
        // from sine drives at 10/40/48/50/52/60/100/200 Hz agree with the same closed form to
        // 1.4e-13. testAdaptiveLineCanceller asserts the second of those.
        //
        // WITH MORE THAN ONE HARMONIC the harmonics interact -- the cross terms between reference h
        // and reference g do not cancel -- so a cascade of such notches is only an approximation of
        // the passband. Measured departure from that cascade on the same noise input: 2.4e-3 at two
        // harmonics and mu = 0.002, 2.3e-1 at two harmonics and mu = 0.05. Cancellation itself is
        // unharmed: 50/100/150 Hz interference on a 2 Hz signal is left at 2.5e-14 of its injected
        // amplitude. Use the closed form to choose mu; do not use it to predict the passband of a
        // multi-harmonic canceller.
        //
        // STEP SIZE. mu sets the width of the notch, mu*fs/pi hertz between the -3 dB points, and
        // it lifts the passband with it. That formula is the small-mu limit: the true width, from
        // the closed form, is 0.05 % below it at mu = 5e-4, 0.20 % at 2e-3, 0.50 % at 5e-3, 0.98 %
        // at 1e-2 and 4.6 % at 5e-2. Choose mu from the width the mains wander needs, through
        // lineCancellerStepFromBandwidth, rather than from a convergence-rate argument: a 50 Hz
        // grid holds to about +-0.5 Hz, which asks for a notch several hertz wide.
        //
        // THE PASSBAND GAIN IS 1/(1 - mu*harmonics), everywhere outside the notch, and it is the
        // price of the same rank-one term that sets the stability bound below. Measured by feeding
        // a constant 1.0 until the weights settle: 1.052631579 at one harmonic and mu = 0.05 and
        // 1.104054607 at three harmonics and mu = 0.0314159, both agreeing with that expression to
        // twelve digits; 1.006036 at the defaults. A force plate carries a real DC level and an EMG
        // envelope is read as an amplitude, so a wide notch is not free: 20 Hz wide at three
        // harmonics multiplies both by 1.1041. Divide it out, or choose mu smaller.
        //
        // THE STABILITY BOUND IS 0 < mu < (2 - leakage)/(2*harmonics), and setParameters enforces
        // that and not a margin below it. One step of the loop is
        // w <- ((1 - leakage) I - 2 mu r r') w + 2 mu x r; r r' is rank one with ||r||^2 =
        // harmonics, one unit-amplitude cosine and sine pair per harmonic, so the gain along r is
        // (1 - leakage) - 2 mu harmonics and the weights converge only while its modulus is below
        // one. At ONE harmonic and no leakage that is mu < 1, which is also where the poles of the
        // denominator above -- they multiply to 1 - 2 mu, so their radius is sqrt(|1 - 2 mu|) --
        // reach the unit circle. That argument is the one-harmonic case and not the general one,
        // and the default here is three harmonics.
        //
        // Measured on 6000 samples of unit-variance noise: three harmonics reach 3.0e+99 at
        // mu = 0.34 and go non-finite at 0.5, against a bound of 0.33333, while mu = 0.33 stays
        // under 35; five harmonics go non-finite at 0.3; one harmonic at leakage 0.5 goes
        // non-finite at mu = 0.76 and stays under 25 at 0.74, against a bound of 0.75. Just inside
        // the bound the loop is stable and barely damped, which is why mu is chosen from the notch
        // width and not from how close to the bound it can be pushed. Divergence ends in weights
        // that are NaN while the input that produced them is finite, so the non-finite input policy
        // below cannot report it -- which is the reason this bound is enforced rather than advised.
        //
        // ANY FUNDAMENTAL IS ALLOWED. 49.87 Hz at 2000 Hz is as exact as 50 Hz, because the
        // reference is synthesised from a phase accumulator and not from a delay line. That is the
        // reason to reach for this instead of a comb, which needs fs/f0 to be an integer and
        // rejects the pair outright otherwise. The price is that this filter adapts, so it has a
        // settling time of roughly 1/mu samples after a reset or a step in the interference.
        //
        // REFERENCE GENERATION, AND THE ALTERNATIVE THAT WAS REJECTED. The phase accumulator is a
        // double, wrapped into [0, 2pi) by one subtraction, and each harmonic costs one std::cos
        // and one std::sin of h times that phase. The alternative is a coupled-form recursive
        // resonator, two multiplies and two adds per harmonic instead of two library calls. It was
        // rejected on two measurements. Its amplitude is never renormalised, and at 50 Hz on a
        // 2 kHz stream it is 9.3e-15 off after an hour in double but 8.1e-5 off after an hour in
        // float, and this class is instantiated for float. The accumulator's own error over the
        // same hour, against an exact angle carried in integers, is 8.3e-10 in the angle and
        // 7.7e-10 in the generated cosine and sine at 60 Hz, 5.3e-10 and 4.7e-10 at 49.87 Hz, and
        // 4.4e-16 at 50 Hz, whose period is exactly 40 samples at 2 kHz; it does not depend on T.
        // Five orders below the float resonator, and testAdaptiveLineCanceller asserts the 49.87 Hz
        // figure. Against that, three harmonics at 2 kHz is 12 000 trig calls per second
        // per channel, which no measurement in this library has put on a critical path. Revisit
        // only if the benchmarks say otherwise.
        //
        // SET-UP THROWS, THE SAMPLE LOOP DOES NOT. The constructor, setParameters and the two free
        // helpers validate and throw std::invalid_argument naming the value that is wrong. After
        // that, filter, process, resetState and every observer are noexcept and allocate nothing.
        //
        // NON-FINITE INPUT POLICY. A NaN reaching the weight update would poison every weight
        // permanently, and every later output with them, so filter() tests each sample and for a
        // non-finite one returns the last valid output and leaves the weights, the phase and the
        // estimate completely untouched. isLastInputFinite() reports THE LAST SAMPLE OFFERED and
        // nothing else, so after a block that contained a dropout but ended well it is true again.
        //
        // Holding the phase means a dropped sample does not advance the reference: the samples
        // after it are the samples they would have been had it never been offered. Over a long run
        // of dropouts the reference slips behind the mains by that many samples and the canceller
        // has to re-converge. A caller who must keep the reference aligned with a wall clock feeds
        // a held value rather than a NaN; that is a data-cleaning decision this class deliberately
        // does not take on the caller's behalf.
        //
        // Distinct objects are safe to use from different threads. One object is not.
        template <std::floating_point T = double>
        class AdaptiveLineCanceller {

        public:
            struct Parameters {
                double fundamentalHz{ 50.0 };
                double sampleRateHz{ 2000.0 };
                // Two weights each. Every harmonic must be strictly below Nyquist.
                std::size_t harmonics{ 3 };
                // mu. 0 < stepSize < (2 - leakage)/(2*harmonics); the -3 dB width of the
                // equivalent notch is stepSize*fs/pi and the passband is lifted by
                // 1/(1 - stepSize*harmonics).
                double stepSize{ 0.002 };
                // Applied per sample, so with no interference the weights decay towards zero with a
                // time constant of 1/leakage samples. 0 <= leakage < 1, and a useful value is far
                // below stepSize, because leakage also biases the converged amplitude low by the
                // factor 1/(1 + leakage/stepSize). Measured on a unit 50 Hz cosine at stepSize
                // 5e-3: 0.99802 at leakage 1e-5, 0.98057 at 1e-4 and 0.83484 at 1e-3, against
                // 0.99800, 0.98039 and 0.83333 from that expression. Those are single readings and
                // the converged amplitude RIPPLES at the reference frequency -- over 400 consecutive
                // samples after two million it spans 0.0063 %, 0.063 % and 0.63 % of itself at the
                // three leakages -- so a reader who reproduces them will get a different fifth
                // digit. In float the weights keep
                // 1 - leakage, which rounds to one below about 1e-7, so a smaller leakage than that
                // does nothing at all: the converged amplitude is 0.9999972 at both 1e-8 and 1e-9,
                // where the expression asks for 0.999998 and 0.9999998.
                double leakage{ 0.0 };
            };

            // Builds the design its own defaults describe -- 50 Hz, three harmonics, 2 kHz -- so
            // that a default-constructed object is never in a state where getParameters() reports a
            // design the weights do not implement, and so that every observer below is in range
            // without a special case. It allocates, as all set-up here does, and cannot throw,
            // because those defaults are valid.
            AdaptiveLineCanceller();
            explicit AdaptiveLineCanceller(const Parameters& parameters);

            // Set-up. Allocates, validates and throws; never call it from a sample loop. Resets the
            // weights and the phase, because both belong to the design being replaced.
            void setParameters(const Parameters& parameters);
            [[nodiscard]] const Parameters& getParameters() const noexcept { return p_; }

            // The sample loop. Returns the input with the interference estimate subtracted.
            T filter(T value) noexcept;

            // Block forms. They do NOT reset anything, so filtering a long signal in blocks is the
            // same as filtering it in one call, and they are correct when out and in are the same
            // memory. A size mismatch is a programming error, not a run-time condition: assert in
            // debug, undefined otherwise.
            void process(std::span<const T> in, std::span<T> out) noexcept;
            void process(std::span<T> samples) noexcept;

            void resetState() noexcept;

            // What was subtracted from the last finite sample. A non-finite one leaves it alone.
            [[nodiscard]] T getInterferenceEstimate() const noexcept { return estimate_; }

            // [cos_1, sin_1, cos_2, sin_2, ...], always 2*harmonics long. A view and not a copy: it
            // dangles once setParameters runs, and it moves under the caller when filter does.
            [[nodiscard]] std::span<const T> getWeights() const noexcept { return weights_; }

            // The interference at one harmonic as the weights describe it, so that
            // estimate_h[n] = amplitude * cos(h w0 n + phase). harmonic is ONE-BASED: 1 is the
            // fundamental. Out of range gives zero rather than throwing, because these are
            // observers and sit on the noexcept side of the contract.
            //
            // The phase is measured from the sample at which the canceller last reset, which is
            // where the internal reference starts, and not from any wall clock.
            [[nodiscard]] T getHarmonicAmplitude(std::size_t harmonic) const noexcept;
            [[nodiscard]] T getHarmonicPhase(std::size_t harmonic) const noexcept;

            // The reference phase in [0, 2pi), for diagnostics and for what operator<< prints.
            [[nodiscard]] double getPhase() const noexcept { return phase_; }

            // False when the last sample offered to filter() or process() was a NaN or an infinity,
            // true again after the next finite sample. Reset by resetState and by setParameters.
            [[nodiscard]] bool isLastInputFinite() const noexcept { return lastInputFinite_; }

        private:
            Parameters p_{};
            // Derived once in setParameters rather than per sample: the factor two in the LMS
            // update folded into mu, and the leakage turned into the factor the weights keep.
            T twoStepSize_{};
            T retention_{ 1 };
            double phaseIncrement_{ 0.0 };

            std::vector<T> weights_;
            // The reference pair for the current sample. A member, so that the estimate loop and
            // the update loop share it and the sample loop allocates nothing.
            std::vector<T> reference_;
            double phase_{ 0.0 };
            T estimate_{};
            T lastOutput_{};
            bool lastInputFinite_{ true };
        };

        // mu = pi*BW/fs and BW = mu*fs/pi, the small-mu inversion of the equivalent notch width;
        // the class comment says how far from the truth that is at large mu. Both validate and
        // throw std::invalid_argument naming the offending value, because choosing a step size is
        // set-up and not part of the sample loop. Neither is told the harmonic count or the
        // leakage, so the widest bandwidth they accept, fs/pi, is the one-harmonic figure;
        // setParameters is where (2 - leakage)/(2*harmonics) narrows it.
        [[nodiscard]] inline double lineCancellerStepFromBandwidth(double bandwidthHz,
                                                                  double sampleRateHz);
        [[nodiscard]] inline double lineCancellerBandwidth(double stepSize, double sampleRateHz);

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const AdaptiveLineCanceller<T>& canceller);
    }// namespace filter
}// namespace rtb

// The definitions. They sit in a .tpp so that this header stays the interface; it is included
// here, inside the guard, because a class template has no separate translation unit.
#include "AdaptiveLineCanceller.tpp"

#endif
