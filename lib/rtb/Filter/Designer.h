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

#ifndef rtb_Filter_Designer_h
#define rtb_Filter_Designer_h

#include <concepts>
#include <cstddef>
#include <vector>

#include "DeprecatedNamespace.h"
#include "Polynomial.h"
#include "TransferFunction.h"
#include "Types.h"

namespace rtb {
    namespace filter {

        // The designers. Every design takes the poles of the analog Butterworth prototype, splits
        // them into conjugate pairs and puts one pre-warped bilinear transform through each pair,
        // giving the cascade of second-order sections SosFilter runs. It is never multiplied out
        // into a single polynomial: measured on a 6 Hz design at 2000 Hz, the expanded order-8 form
        // wanders between 0.60 and 1.07 at DC instead of settling on 1.00.
        //
        // Every entry point validates its arguments and the cascade it produced -- every
        // coefficient finite, every section stable -- and throws std::invalid_argument naming the
        // value that is wrong. Nothing here holds state, so any number of threads may design.

        // The damping ratios of the analog Butterworth prototype of this order, one per CONJUGATE
        // PAIR of poles, lowest Q first, so the list is floor(N/2) long: an odd order's remaining
        // real pole becomes the first-order section at the head of the cascade (doc/theory.md).
        // Dropping the (N mod 2) term, as half the published tables do, is right for even N and
        // wrong for odd: measured at 6 Hz, 1000 Hz, |H(fc)| is 4.77 dB low at N = 3.
        [[nodiscard]] inline std::vector<double> butterworthDampingRatios(std::size_t order);

        // The same prototype as quality factors, Q_k = 1/(2*zeta_k), which lowPassBiquad takes.
        [[nodiscard]] inline std::vector<double> butterworthQualityFactors(std::size_t order);

        // One second-order low-pass section: the bilinear transform of H(s) = 1/(s^2 + s/Q + 1) with
        // the cutoff pre-warped, K = tan(pi*fc/fs). Without the pre-warp a 300 Hz design at 1000 Hz
        // lands at 240.6 Hz. Q = 1/sqrt(2) is the second-order Butterworth.
        //
        // AT float, KEEP cutoffHz/sampleRateHz AT OR ABOVE 1e-3. Below it the rounded coefficients
        // stop passing DC at unit gain, and a section more than 1% off is refused; which cutoffs
        // are refused depends on how the coefficients round, so design in double instead and
        // convert. This holds for every low-pass built from this section and the first-order one.
        template <std::floating_point T = double>
        [[nodiscard]] BiquadCoefficients<T> lowPassBiquad(double cutoffHz, double sampleRateHz,
                                                          double qualityFactor);

        // The first-order low-pass, carried in a BiquadCoefficients with b2 == a2 == 0.
        template <std::floating_point T = double>
        [[nodiscard]] BiquadCoefficients<T> firstOrderLowPassBiquad(double cutoffHz, double sampleRateHz);

        // A Butterworth low-pass of any order, as ceil(order/2) sections: the first-order section
        // first when the order is odd -- it has no resonance -- then the pairs in increasing Q.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butterworthLowPass(std::size_t order, double cutoffHz,
                                                          double sampleRateHz);

        // One second-order high-pass section: the same denominator as lowPassBiquad, because the
        // poles are the same. Its zeros sit at z = 1, so it is exactly zero at DC.
        template <std::floating_point T = double>
        [[nodiscard]] BiquadCoefficients<T> highPassBiquad(double cutoffHz, double sampleRateHz,
                                                           double qualityFactor);

        template <std::floating_point T = double>
        [[nodiscard]] BiquadCoefficients<T> firstOrderHighPassBiquad(double cutoffHz, double sampleRateHz);

        // A Butterworth high-pass of any order, laid out exactly like butterworthLowPass.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butterworthHighPass(std::size_t order, double cutoffHz,
                                                           double sampleRateHz);

        // Butterworth band-pass and band-stop between lowHz and highHz. prototypeOrder is the order
        // of the LOW-PASS PROTOTYPE, so the design has 2*prototypeOrder poles and prototypeOrder
        // sections -- scipy.signal.butter(N, [low, high])'s convention; doc/theory.md has the pole
        // transform. The single REAL prototype pole of an odd order contributes two transformed
        // roots that belong to the SAME section; taking only one costs a pole, +3.8997 dB at the
        // lower edge of 0.5 to 6 Hz at 100 Hz. A narrow band hides that mistake, because there the
        // two roots are already conjugates.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butterworthBandPass(std::size_t prototypeOrder, double lowHz,
                                                           double highHz, double sampleRateHz);

        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butterworthBandStop(std::size_t prototypeOrder, double lowHz,
                                                           double highHz, double sampleRateHz);

        // The four designs behind one entry point, for a caller whose response is a run-time choice.
        // secondHz is the upper band edge for BandPass and BandStop and is IGNORED for LowPass and
        // HighPass; a response that is not one of the four enumerators is rejected naming the value.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butterworth(Response response, std::size_t order, double firstHz,
                                                   double secondHz, double sampleRateHz);

        // A notch: unit gain everywhere except a null at centreHz, whose -3 dB width is about
        // centreHz/qualityFactor. The RBJ audio-EQ cookbook form; measured |H(centreHz)| = 3.5e-14,
        // and the width is the approximation -- 1.6394 Hz at 50 Hz on 1000 Hz with Q = 30 against
        // f0/Q = 1.6667. NOT a band-stop, which takes two edges and rolls off over the band.
        template <std::floating_point T = double>
        [[nodiscard]] BiquadCoefficients<T> notchBiquad(double centreHz, double qualityFactor,
                                                        double sampleRateHz);

        // The complement of the notch: zero gain at DC and at Nyquist, unit gain at centreHz. The
        // two add up to exactly 1 at every frequency, so a signal split through both is unchanged.
        template <std::floating_point T = double>
        [[nodiscard]] BiquadCoefficients<T> peakBiquad(double centreHz, double qualityFactor,
                                                       double sampleRateHz);

        // A bank of notches at fundamentalHz, 2*fundamentalHz, ... up to `harmonics` of them, and
        // the tool for mains interference. A NON-INTEGER sampleRateHz/fundamentalHz is fine, which
        // is the reason to reach for this rather than for a comb filter. A harmonic at or above
        // Nyquist is DROPPED rather than folded down; getSectionCount() says how many are left. One
        // qualityFactor for every harmonic, because mains drift is proportional in hertz.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> harmonicNotchBank(double fundamentalHz, double qualityFactor,
                                                         double sampleRateHz, std::size_t harmonics);

        // The factor a cutoff has to be DIVIDED by when a design is applied more than once, so that
        // the combined response is still -3.0103 dB at the cutoff asked for. It is always below 1,
        // so the design is made wider and the passes narrow it back; passes = 1 gives exactly 1.
        // It is an analog identity (doc/theory.md), so dividing a cutoff IN HERTZ by it is exact
        // only for a small fc/fs: measured over orders 1 to 6 with 2 and 4 passes the combined gain
        // is -3.0102 dB at fc/fs = 0.001 and -2.979 dB at 0.02. Divide tan(pi*fc/fs) by it instead,
        // as butterworthZeroLagLowPass does, and it is exact at any ratio.
        [[nodiscard]] inline double multiPassCutoffCorrection(std::size_t order, std::size_t passes);

        // A low-pass to be run FORWARDS AND BACKWARDS over a recorded signal. Its pre-warped cutoff
        // tan(pi*cutoffHz/sampleRateHz) is divided by multiPassCutoffCorrection(order, 2), so it is
        // the forward-backward result and not the single pass that is 3.0103 dB down at cutoffHz,
        // at any cutoffHz/sampleRateHz; run once, this design is wider.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butterworthZeroLagLowPass(std::size_t order, double cutoffHz,
                                                                 double sampleRateHz);

        // The group delay of a causal Butterworth low-pass at DC, in seconds, which is what a
        // real-time caller trades for its roll-off. Exact for the analog prototype and therefore
        // approximate for the digital design: measured against a numerical derivative of the phase,
        // orders 1 to 8, 1.2e-4 relative at fc/fs = 0.006 and 5.6e-6 at 0.001. No sample rate
        // argument, because the analog prototype has none.
        [[nodiscard]] inline double butterworthDcGroupDelay(std::size_t order, double cutoffHz);

        // scipy's and MATLAB's spelling for butterworthLowPass, and a true Nth-order Butterworth.
        // Before 1.0 it cascaded ceil(order/2) IDENTICAL Q = 1/sqrt(2) sections and rounded an odd
        // order up; that filter is still cascadedButterworthLowPass. doc/migration.md has the rest.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butter(std::size_t order, double cutoffHz, double sampleRateHz);

        // The pre-1.0 behaviour under an honest name: `sections` IDENTICAL Q = 1/sqrt(2) biquads, so
        // |H(cutoffHz)| is -3.0103 dB TIMES sections and the -3 dB point is well below the cutoff
        // asked for -- 4.81 Hz for two sections at 6 Hz. Kept because a repeated identical low-pass
        // is a real idiom and published results were produced with it.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> cascadedButterworthLowPass(std::size_t sections, double cutoffHz,
                                                                  double sampleRateHz);

        namespace detail {

            // The pre-1.0 arithmetic, kept so that the deprecated rtb::Filter spellings return the
            // numbers they returned before 1.0, bit for bit. The order of the operations IS the
            // specification here: it is what the committed LegacyCascade goldens were produced with.
            template <std::floating_point T = double>
            [[nodiscard]] TransferFunction<T> legacyPrewarpedSecondOrder(double wc);

            template <std::floating_point T = double>
            [[nodiscard]] TransferFunction<T> legacySecondOrder(double fc, double fs);

            template <std::floating_point T = double>
            [[nodiscard]] TransferFunction<T> legacyExpandedCascade(unsigned order, double fc, double fs);
        }// namespace detail
    }// namespace filter

    // The pre-1.0 spelling of the names above. DeprecatedNamespace.h says why the attribute is
    // repeated on every reopening.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {

        // The pre-1.0 designer enum, kept here and only here because it was public; Response in
        // Types.h has taken over its job.
        enum class Type { LowPass, HighPass, BandPass };

        // NOT using-declarations of filter::butter and filter::butter2ndOrder: those names now mean
        // something else, and a using-declaration would make every unqualified call after "using
        // namespace rtb::Filter;" ambiguous. Opening both namespaces brings that ambiguity back
        // (MSVC 19.44 C2668), so migrate by qualifying the call site. The attribute is repeated on
        // each function because the semantics changed, not just the spelling.
        template <std::floating_point T = double>
        [[nodiscard]] [[deprecated("rtb::filter::butter now returns a true Nth-order Butterworth as "
                                   "second-order sections; this overload keeps the pre-1.0 "
                                   "identical-section cascade and its expanded-polynomial numbers. Use "
                                   "rtb::filter::cascadedButterworthLowPass for the old filter or "
                                   "rtb::filter::butter for a true Butterworth; see doc/migration.md")]]
        filter::TransferFunction<T> butter(unsigned order, double fc, double fs) {
            return filter::detail::legacyExpandedCascade<T>(order, fc, fs);
        }

        // butter2ndOrder's numbers were already right, so these two are deprecated for their
        // spelling and their return type only.
        template <std::floating_point T = double>
        [[nodiscard]] [[deprecated("use rtb::filter::butterworthLowPass(2, fc, fs), which returns "
                                   "second-order sections; see doc/migration.md")]]
        filter::TransferFunction<T> butter2ndOrder(double fc, double fs) {
            return filter::detail::legacySecondOrder<T>(fc, fs);
        }

        template <std::floating_point T = double>
        [[nodiscard]] [[deprecated("use rtb::filter::lowPassBiquad(fc, fs, 1/sqrt(2)); this overload "
                                   "took an already pre-warped tan(pi*fc/fs); see doc/migration.md")]]
        filter::TransferFunction<T> butter2ndOrder(double wc) {
            return filter::detail::legacyPrewarpedSecondOrder<T>(wc);
        }
    }// namespace Filter
}// namespace rtb

#include "Designer.tpp"

#endif
