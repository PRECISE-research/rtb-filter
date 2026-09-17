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

#ifndef rtb_Filter_LmsFilter_h
#define rtb_Filter_LmsFilter_h

#include <concepts>
#include <cstddef>
#include <ostream>
#include <span>
#include <string>
#include <vector>

namespace rtb {
    namespace filter {

        // A transversal LMS / NLMS adaptive noise canceller.
        //
        // It takes TWO inputs per sample: the contaminated measurement (desired) and a REFERENCE
        // that is correlated with the interference in it and uncorrelated with the signal being
        // measured -- an accelerometer on the frame for motion artefact, a spare electrode for
        // mains, the drive current for a stimulator. It adapts a taps-long FIR from the reference
        // towards the interference, subtracts that estimate, and returns what is left.
        //
        //     estimate[n] = sum_k w[k] * reference[n-k]
        //     error[n]    = desired[n] - estimate[n]        <- the return value, the cleaned signal
        //
        // The error is the output BECAUSE it is the output: the weights move to minimise the mean
        // square error, and the only part of the measurement the reference can predict is the
        // interference, so what survives the subtraction is the signal. There is no fixed frequency
        // anywhere here -- the interference can drift, and the canceller follows it. That is what a
        // notch cannot do, and what a reference input buys.
        //
        // WITHOUT a reference channel this is the wrong class. Use a notch or a comb for a known,
        // stable fundamental, and a canceller with an internally synthesised reference when the
        // interference is a sinusoid at a known frequency.
        //
        // TWO UPDATE RULES, AND TWO DIFFERENT STEP-SIZE CONVENTIONS. This is the one trap in the
        // class, so it is stated before anything else:
        //
        //   Normalisation::None  (LMS)   w[k] <- leak*w[k] + 2*mu * e[n] * u[n-k]
        //       stable for 0 < mu < 1/(taps * E[u^2]), where E[u^2] is the LONG-RUN mean square of
        //       the reference and not the mean square of whatever is in the window right now. The
        //       distinction matters: getReferencePower() is the instantaneous ||u||^2, which on the
        //       suite's own reference swings by a factor of 186 from sample to sample, so reading
        //       the bound off it at one sample gives anything from 0.20 to 38 times the right
        //       answer. Average getReferencePower() over a quiet stretch, or compute
        //       1/(taps * mean(u^2)) from a recording, as the goldens do. The two agree to 0.23
        //       per cent on the golden reference -- 0.25595 against the golden 0.25536 -- the
        //       difference being the first taps-1 partial windows, which are short a term or three
        //       and so read low. The factor 2 is the derivative of e^2 and is the original
        //       spelling of the rule; it is what makes the bound 1/(taps*E[u^2]) rather than twice
        //       that.
        //
        //   Normalisation::Power (NLMS)  w[k] <- leak*w[k] + mu/(eps + ||u||^2) * e[n] * u[n-k]
        //       stable for 0 < mu < 2, at any reference level, which is the whole point of
        //       normalising: mu stops depending on how loud the reference happens to be.
        //
        // Both conventions are the usual ones for their rule; they are not the same number, and an
        // LMS step copied into an NLMS parameter block converges at a quarter of the rate or not at
        // all. setParameters enforces the range that belongs to the rule that was asked for. NLMS
        // is the default because a step size that does not have to be re-tuned when the reference
        // gain changes is the one a caller can actually set.
        //
        // REFERENCE POWER IS KEPT INCREMENTALLY AND REFRESHED EXACTLY. ||u||^2 over the window is
        // maintained as power += newest^2 - evicted^2, which is O(1) instead of O(taps), and
        // recomputed from the window every powerRefreshInterval samples. The refresh is not
        // tidiness: the incremental form is a difference of squares with no lower bound at zero,
        // and it drifts. Measured on a fixed reference cycled for 1e6 samples with 4 taps, the
        // running sum ends 4.4e-12 relative away from the exact one in double and 2.4e-3 away in
        // float -- a float NLMS would be taking a step a quarter of a per cent wrong, and growing.
        //
        // The refresh bounds how LONG a bad value survives, not how bad it gets. On a reference of
        // +-10^x with x uniform on [-6, 6] (mt19937_64 seeded 12345), 4 taps, double, 4e6 samples,
        // the worst relative error of the running sum against the exact window sum was 2.4e9 with
        // no refresh and 7.6e7 at the default interval of 4096: a single loud sample poisons every
        // sum until the next recompute, so a reference with that kind of dynamic range wants a
        // short interval. On the same stream the raw recursion went NEGATIVE, to -8.6e-3, and was
        // not positive on 0.78 % of the samples.
        //
        // A running sum that is not finite, or has gone below zero, is therefore recomputed on the
        // spot rather than at the next interval. Both are states from which the incremental form
        // never returns by itself: a finite reference whose square overflows leaves +inf, and the
        // eviction taps samples later computes inf - inf. The denominator guard below would then
        // refuse every update for ever and no observer would say why. With that repair in place
        // the same 4e6-sample stream reaches a lowest running sum of 0 and leaves 3 samples in 4e6
        // at exactly zero, against 30994 non-positive without it. powerRefreshInterval = 0 disables
        // the PERIODIC refresh only -- it is there so that the drift above can be measured, and it
        // is not a setting; the repair is not disableable, because a canceller that has silently
        // stopped learning is not a measurement.
        //
        // A denominator that is still not positive after all that -- a silent reference with
        // regularisation 0 -- is guarded at run time, and that sample simply does not adapt.
        //
        // SET-UP THROWS, THE SAMPLE LOOP DOES NOT. The constructor, setParameters and setWeights
        // validate and throw std::invalid_argument naming the value that is wrong; setParameters is
        // also the only member that allocates, and a tap count that is legal but larger than the
        // machine will give it comes back as std::bad_alloc, which is a resource failure and not a
        // bad value. After that, filter, process, resetState and every observer are noexcept and
        // allocate nothing.
        //
        // NON-FINITE INPUT POLICY. If EITHER argument to filter() is a NaN or an infinity, the
        // sample is refused: the last error is returned again, the reference is not pushed into the
        // window, the running power is not touched and the weights do not adapt. One bad sample in
        // an adaptive filter is worse than in a fixed one -- it enters the weights, and the weights
        // never leave -- so the hold protects the whole run and not just the next output.
        // isLastInputFinite() describes the last PAIR offered and nothing before it, exactly as
        // SosFilter's flag does.
        //
        // DIVERGENCE IS NOT AN ERROR. An LMS step above its bound makes the weights grow without
        // limit; they reach infinity and then NaN, and the class keeps running and keeps returning
        // NaN. No throw, no trap, no unbounded loop: it is IEEE arithmetic doing what it was told,
        // and testLmsFilter asserts it. Test isfinite on getWeights() when the step size is not
        // known to be safe, or use NLMS, whose bound does not depend on the data.
        //
        // DELIBERATELY NOT HERE, so that a reader looking for one of them stops looking:
        //   * RLS. O(taps^2) per sample against this class's O(taps), and it buys its faster
        //     convergence with a forgetting factor and a regularisation policy that both have to be
        //     chosen per application. Its inverse-correlation update is numerically fragile -- in
        //     float it loses the symmetry of that matrix and diverges -- and the sample type here is
        //     a template parameter that people do instantiate as float.
        //   * Kalman and frequency-tracking adaptive notches. They need a frequency estimator,
        //     which is a second subsystem with its own failure modes and its own tuning. Mains is
        //     known to a fraction of a hertz, and an adaptive canceller's notch is wider than that.
        //   * Affine projection. It sits between LMS and RLS in both cost and complexity and needs
        //     a projection order, one more parameter with no obvious setting.
        //   * Frequency-domain block LMS. It needs an FFT. This library has no dependency and is
        //     not taking one, and a block algorithm has a block of latency, which the sample-by-
        //     sample contract that everything else here keeps does not.
        //
        // Distinct objects are safe to use from different threads. One object is not: filter()
        // reads and writes the weights and the window with no synchronisation at all.
        template <std::floating_point T = double>
        class LmsFilter {

        public:
            // Which update rule, and therefore which meaning the step size carries. See the
            // two-rule note above before choosing.
            enum class Normalisation { None, Power };

            struct Parameters {
                // The length of the adaptive FIR, in samples. It has to span the impulse response
                // from the reference sensor to the interference -- the delay plus the ringing --
                // and nothing longer: every extra tap is another weight driven only by the signal,
                // which is gradient noise added to the output for no cancellation in return. At
                // least 1, and at most what a std::vector<T> can hold; a count in between that the
                // machine cannot allocate raises std::bad_alloc rather than std::invalid_argument,
                // because that is a resource failure and not a bad value.
                std::size_t taps{ 32 };
                // NLMS: 0 < stepSize < 2. LMS: 0 < stepSize < 1/(taps * E[u^2]).
                double stepSize{ 0.5 };
                Normalisation normalisation{ Normalisation::Power };
                // Weight decay per sample, as a rate: the weights are multiplied by
                // 1 - stepSize*leakage before every update. It costs a little cancellation and buys
                // back a filter that forgets, which is what keeps the weights bounded when the
                // reference goes quiet or is not persistently exciting. 0 disables it.
                double leakage{ 0.0 };
                // eps in stepSize/(eps + ||u||^2). It is what stops a silent reference from turning
                // the NLMS step into a division by zero, so it is a floor on the denominator and
                // belongs well below the reference's own mean square. Ignored by LMS.
                double regularisation{ 1e-6 };
                // How often the running reference power is recomputed from the window on
                // schedule. 0 turns the schedule off; a running sum that has gone non-finite or
                // negative is repaired when it happens either way. See the measurements above.
                std::size_t powerRefreshInterval{ 4096 };
            };

            // A default-constructed canceller is a CONFIGURED one -- the defaults above, run
            // through setParameters. There is deliberately no half-built state in which
            // getParameters() reports 32 taps and getWeights() is empty, except on a moved-from
            // object, where the buffers are gone and the parameters are not: filter() returns the
            // desired sample unchanged there, which is the only thing it can do.
            LmsFilter();
            explicit LmsFilter(const Parameters& parameters);

            // Set-up. Allocates, validates and throws; never call it from a sample loop. It clears
            // the weights and the window, because a weight vector belongs to the tap count and to
            // the rule it was learned under. setWeights() puts a known weight vector back
            // afterwards.
            void setParameters(const Parameters& parameters);
            [[nodiscard]] const Parameters& getParameters() const noexcept { return p_; }

            // The sample loop. noexcept and allocation-free. Returns the error, which IS the
            // cleaned signal; getEstimate() is the interference that was subtracted to produce it.
            // Not [[nodiscard]], as on every other filter() in this library: advancing an adaptive
            // filter over samples whose output is not wanted -- priming it, or letting it track
            // through a stretch that is discarded -- is a real use and not a mistake.
            T filter(T desired, T reference) noexcept;

            // Block form. It does NOT reset anything, so filtering a long recording in blocks is
            // the same as filtering it in one call, and it is correct when out is the same memory
            // as desired or as reference, because sample i is read before sample i is written and
            // no other sample is touched. Mismatched sizes are a programming error and not a
            // run-time condition: assert in debug, undefined otherwise.
            void process(std::span<const T> desired, std::span<const T> reference,
                         std::span<T> out) noexcept;

            // Back to the state setParameters leaves: zero weights, empty window, zero power. THE
            // WEIGHTS GO TOO. They are learned state and not design -- that is the difference
            // between this class and a fixed filter -- and a reset that kept them would be no way
            // back from a diverged run. Keep a copy through getWeights() and restore it with
            // setWeights() when that is what was wanted.
            void resetState() noexcept;

            // The interference estimate that was subtracted from the last accepted sample.
            [[nodiscard]] T getEstimate() const noexcept { return estimate_; }

            // ||u||^2 over the tap window at this sample: the running sum described above. It is
            // maintained for both rules and not only for NLMS, at a cost of two multiplies and an
            // add per sample, because it is also how a caller estimates an LMS step size. It is an
            // INSTANTANEOUS value, so the LMS bound 1/(taps * E[u^2]) is 1 over its time average
            // and not 1 over any one reading of it; see the two-rule note above.
            [[nodiscard]] T getReferencePower() const noexcept { return power_; }

            // w[0] multiplies the newest reference sample and w[taps-1] the oldest, so when the
            // interference path is itself an FIR the converged weights ARE that FIR's taps in their
            // natural order. The span is valid until the next setParameters.
            [[nodiscard]] std::span<const T> getWeights() const noexcept { return weights_; }

            // Warm start. Throws on a size that is not the tap count, and on a non-finite weight --
            // that one goes straight into the recursion and nothing downstream would catch it. The
            // window, the running power and the refresh countdown are left alone, so this can be
            // called mid-stream to reload a weight vector saved earlier in the same run. So are the
            // last error and the last estimate: they describe the sample that was actually emitted,
            // and a dropout immediately after a warm start holds that sample rather than a zero
            // this call would have invented.
            void setWeights(std::span<const T> weights);

            // False when either argument of the last sample offered was a NaN or an infinity, true
            // again after the next finite pair. Reset by resetState and by setParameters.
            [[nodiscard]] bool isLastInputFinite() const noexcept { return lastInputFinite_; }

        private:
            // Every number in a diagnostic is printed at max_digits10, so that the value named in
            // the message is the value the caller passed and not a six-digit rounding of it: a step
            // size of 2.0000000001 is rejected, and "got 2" would send the reader looking in the
            // wrong place. A private member and not a shared free function: SosFilter.tpp has the
            // same three lines, and two definitions of one function template in a translation unit
            // that includes both headers is a redefinition error, not a duplicate the ODR forgives.
            [[nodiscard]] static std::string asText(double value);

            Parameters p_{};
            // Both are exactly taps long from setParameters onwards, which is what makes the sample
            // loop allocation-free. history_ is a circular window whose NEWEST sample sits at
            // writeIndex_.
            std::vector<T> weights_;
            std::vector<T> history_;
            std::size_t writeIndex_{ 0 };
            std::size_t sinceRefresh_{ 0 };
            T estimate_{};
            T error_{};
            T power_{};
            // Derived in setParameters and held in T, so that a float filter does no double
            // arithmetic per sample: 1 - stepSize*leakage, and the step with the LMS factor 2
            // already folded in.
            T leakFactor_{ 1 };
            T step_{};
            T regularisation_{};
            bool lastInputFinite_{ true };
        };

        template <std::floating_point T>
        std::ostream& operator<<(std::ostream& os, const LmsFilter<T>& filter);
    }// namespace filter
}// namespace rtb

// The definitions. They sit in a .tpp so that this header stays the interface; it is included
// here, inside the guard, because a class template has no separate translation unit.
#include "LmsFilter.tpp"

#endif
