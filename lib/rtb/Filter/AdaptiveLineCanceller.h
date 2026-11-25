/* -------------------------------------------------------------------------- *
 * Copyright (c) 2010-2026 C. Pizzolato, M. Reggiani                          *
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
        // cosine at the mains frequency whose amplitudes are learnt by LMS. The reference pair is
        // generated inside the filter, so the caller supplies only the signal.
        //
        //     y[n]   = sum_h ( wc_h[n] cos(h w0 n) + ws_h[n] sin(h w0 n) )   the estimate
        //     e[n]   = x[n] - y[n]                                          what filter() returns
        //     w[n+1] = (1 - leakage) w[n] + 2 mu e[n] r[n]                  LMS on the pair
        //
        // For ONE harmonic this is not an approximation of a notch, it is one, of width mu*fs/pi
        // hertz with the passband lifted by 1/(1 - mu*harmonics); with more the harmonics interact
        // and that closed form no longer predicts the passband, though cancellation is unharmed.
        // doc/theory.md has the transfer function and the accuracy of both formulae, and
        // doc/adaptive.md the choice of parameters. Choose mu from the width the mains wander
        // needs, through lineCancellerStepFromBandwidth.
        //
        // 0 < mu < (2 - leakage)/(2*harmonics), enforced at set-up because beyond it the weights
        // diverge to NaN on finite input, which the non-finite input policy cannot report.
        //
        // ANY FUNDAMENTAL IS ALLOWED, because the reference comes from a phase accumulator and not
        // a delay line: 49.87 Hz at 2000 Hz is as exact as 50 Hz, where a comb refuses the pair.
        // The price is that it adapts, so it settles in roughly 1/mu samples.
        //
        // The constructor, setParameters and the two free helpers throw std::invalid_argument.
        // After that, filter, process, resetState and every observer are noexcept and allocate
        // nothing.
        //
        // A non-finite sample returns the last valid output and leaves the weights, the phase and
        // the estimate untouched; isLastInputFinite() reports THE LAST SAMPLE OFFERED. Because the
        // phase is held too, a long run of dropouts leaves the reference that many samples behind
        // the mains and the canceller has to re-converge.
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
                // mu, bounded as above.
                double stepSize{ 0.002 };
                // Applied per sample, so with no interference the weights decay with a time
                // constant of 1/leakage samples. 0 <= leakage < 1, and a useful value is far below
                // stepSize, because leakage also biases the converged amplitude low by
                // 1/(1 + leakage/stepSize). In float the weights keep 1 - leakage, which rounds to
                // one below about 1e-7, so a smaller leakage than that does nothing.
                double leakage{ 0.0 };
            };

            // Builds the design its own defaults describe, so that a default-constructed object
            // never reports a design its weights do not implement. On a moved-from object the
            // buffers are gone and the parameters are not, and filter() returns its input unchanged.
            AdaptiveLineCanceller();
            explicit AdaptiveLineCanceller(const Parameters& parameters);

            // Set-up. Allocates, validates and throws; never call it from a sample loop. Resets the
            // weights and the phase, because both belong to the design being replaced.
            void setParameters(const Parameters& parameters);
            [[nodiscard]] const Parameters& getParameters() const noexcept { return p_; }

            // Returns the input with the interference estimate subtracted.
            T filter(T value) noexcept;

            // They do NOT reset anything, so filtering a long signal in blocks is the same as
            // filtering it in one call, and out may be the same memory as in. A size mismatch is a
            // programming error: assert in debug, undefined otherwise.
            void process(std::span<const T> in, std::span<T> out) noexcept;
            void process(std::span<T> samples) noexcept;

            void resetState() noexcept;

            // What was subtracted from the last finite sample. A non-finite one leaves it alone.
            [[nodiscard]] T getInterferenceEstimate() const noexcept { return estimate_; }

            // [cos_1, sin_1, cos_2, sin_2, ...], always 2*harmonics long. A view and not a copy: it
            // dangles once setParameters runs, and it moves under the caller when filter does.
            [[nodiscard]] std::span<const T> getWeights() const noexcept { return weights_; }

            // estimate_h[n] = amplitude * cos(h w0 n + phase). harmonic is ONE-BASED, and out of
            // range gives zero rather than throwing. The phase is measured from the sample at which
            // the canceller last reset, not from any wall clock.
            [[nodiscard]] T getHarmonicAmplitude(std::size_t harmonic) const noexcept;
            [[nodiscard]] T getHarmonicPhase(std::size_t harmonic) const noexcept;

            // The reference phase in [0, 2pi).
            [[nodiscard]] double getPhase() const noexcept { return phase_; }

            // Describes THE LAST SAMPLE OFFERED. Reset by resetState and by setParameters.
            [[nodiscard]] bool isLastInputFinite() const noexcept { return lastInputFinite_; }

        private:
            Parameters p_{};
            // Derived once in setParameters: the factor two in the LMS update folded into mu, and
            // the leakage turned into the factor the weights keep.
            T twoStepSize_{};
            T retention_{ 1 };
            double phaseIncrement_{ 0.0 };

            std::vector<T> weights_;
            // A member, so that the estimate loop and the update loop share it and the sample loop
            // allocates nothing.
            std::vector<T> reference_;
            double phase_{ 0.0 };
            T estimate_{};
            T lastOutput_{};
            bool lastInputFinite_{ true };
        };

        // mu = pi*BW/fs and BW = mu*fs/pi, the small-mu inversion of the equivalent notch width.
        // Both throw std::invalid_argument. Neither is told the harmonic count or the leakage, so
        // the widest bandwidth they accept, fs/pi, is the one-harmonic figure.
        [[nodiscard]] inline double lineCancellerStepFromBandwidth(double bandwidthHz,
                                                                  double sampleRateHz);
        [[nodiscard]] inline double lineCancellerBandwidth(double stepSize, double sampleRateHz);

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const AdaptiveLineCanceller<T>& canceller);
    }// namespace filter
}// namespace rtb

#include "AdaptiveLineCanceller.tpp"

#endif
