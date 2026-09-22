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

#include <concepts>
#include <cstddef>
#include <vector>

#include "DeprecatedNamespace.h"
#include "Polynomial.h"
#include "TransferFunction.h"
#include "Types.h"

namespace rtb {
    namespace filter {

        // THE DESIGNERS.
        //
        // Every design here is built the same way: take the poles of the analog Butterworth
        // prototype, split them into conjugate pairs, and put ONE bilinear transform with its own
        // pre-warp through each pair. The result is a cascade of second-order sections, which is
        // what SosFilter runs. The cascade is never multiplied out into a single polynomial and its
        // poles are never found by root-finding one. Measured on a 6 Hz design at 2000 Hz, both
        // figures identical on MSVC /O2 and GCC -O2: the expanded order-8 form run from its own
        // coefficients wanders between 0.60 and 1.07 at DC, at every run length from 500 samples to
        // 200000, instead of settling on 1.00, and the order-10 one diverges; numpy.roots on that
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
        // SET-UP THROWS. Every entry point validates its arguments AND the section or cascade it
        // produced -- every coefficient finite, every section stable -- and throws
        // std::invalid_argument naming the value that is wrong. So a design that comes back is one
        // SosFilter will accept. Nothing here belongs in a sample loop: each one allocates its
        // result.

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

        // One second-order high-pass section: the same denominator as lowPassBiquad, because a
        // high-pass and a low-pass at the same cutoff and Q have the same poles, with the numerator
        // b = {1, -2, 1}/(1 + K/Q + K^2). Its zeros sit at z = 1, so it is exactly zero at DC.
        //
        // Verified against scipy.signal.butter(..., btype='highpass', output='sos') for N = 1..10
        // over six cutoff to rate ratios: worst |H| difference 6.3e-11, gain at the cutoff
        // -3.0103 dB, and an odd order has gain exactly 1.0 at Nyquist.
        template <std::floating_point T = double>
        [[nodiscard]] BiquadCoefficients<T> highPassBiquad(double cutoffHz, double sampleRateHz,
                                                           double qualityFactor);

        // The first-order high-pass, b = {1, -1, 0}/(K + 1), a = {1, (K - 1)/(K + 1), 0}.
        template <std::floating_point T = double>
        [[nodiscard]] BiquadCoefficients<T> firstOrderHighPassBiquad(double cutoffHz, double sampleRateHz);

        // A Butterworth high-pass of any order, laid out exactly like butterworthLowPass: the
        // first-order section first when the order is odd, then the pairs in increasing Q.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butterworthHighPass(std::size_t order, double cutoffHz,
                                                           double sampleRateHz);

        // Butterworth band-pass and band-stop between lowHz and highHz. prototypeOrder is the order
        // of the LOW-PASS PROTOTYPE, so the design has 2*prototypeOrder poles and prototypeOrder
        // sections -- the same convention as scipy.signal.butter(N, [low, high]).
        //
        // Both edges are 3.0103 dB down whatever the order, which is the definition of the band.
        // The algorithm is the analog low-pass to band-pass pole transform followed by a per-section
        // bilinear, never a polynomial expansion:
        //
        //   Wl = tan(pi*lowHz/fs), Wh = tan(pi*highHz/fs), w0^2 = Wl*Wh, BW = Wh - Wl
        //   for each prototype pole p:  a = BW*p/2 (band-pass) or BW/(2p) (band-stop)
        //                               d = sqrt(a^2 - w0^2),  the two roots are a +- d
        //   bilinear z = (1 + s)/(1 - s); numerator {1, 0, -1} (band-pass) or
        //   {1, -2cos(wc), 1} (band-stop), normalised at the band centre or at DC.
        //
        // THE ODD-ORDER CASE IS THE ONE TO GET RIGHT. Every complex prototype pole contributes two
        // transformed roots that belong to two different sections, one each with its conjugate. The
        // single REAL prototype pole of an odd order contributes two roots that belong to the SAME
        // section: den = {1, -(z1 + z2), z1*z2}, which is real whether d came out real or
        // imaginary. Taking only one of them -- which is what falls out of writing the loop the
        // obvious way -- costs a pole, and on a wide band it is not subtle: at 0.5 to 6 Hz on a
        // 100 Hz rate the dropped-root band-pass is +3.8997 dB at the lower edge and -9.9203 dB at
        // the upper one, against -3.0103 dB at both for the design below. On a narrow band d comes
        // out imaginary, z1 and z2 are already conjugates, and the two spellings agree exactly --
        // which is why the mistake survives any test that only looks at narrow bands.
        //
        // Verified against scipy for prototype orders 1..5 over four bands from 0.5-6 Hz at 100 Hz
        // to 100-300 Hz at 1 kHz: section denominators to 7.7e-15 relative, the full response to
        // 7.1e-12, both edges -3.0103 dB to 5.8e-11 dB.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butterworthBandPass(std::size_t prototypeOrder, double lowHz,
                                                           double highHz, double sampleRateHz);

        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butterworthBandStop(std::size_t prototypeOrder, double lowHz,
                                                           double highHz, double sampleRateHz);

        // The four designs behind one entry point, for a caller whose response is a run-time choice
        // -- read from a configuration file, say. secondHz is the upper band edge for BandPass and
        // BandStop, and is IGNORED for LowPass and HighPass, which have one edge: passing it a
        // value there is not an error, because a caller looping over the four responses with one
        // pair of frequencies is exactly who this overload is for.
        //
        // A response that is not one of the four enumerators -- a cast from an integer read out of
        // that configuration file -- is rejected naming the value, not quietly designed as one of
        // them.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butterworth(Response response, std::size_t order, double firstHz,
                                                   double secondHz, double sampleRateHz);

        // A notch: unit gain everywhere except a null at centreHz, whose -3 dB width is about
        // centreHz/qualityFactor. The RBJ audio-EQ cookbook form, with alpha = sin(w0)/(2Q),
        //
        //     b = {1, -2cos(w0), 1} / (1 + alpha),
        //     a = {1, -2cos(w0), 1 - alpha} / (1 + alpha).
        //
        // Measured: |H(DC)| = 1 to 1.1e-15, |H(centreHz)| = 3.5e-14, |H(Nyquist)| = 1 to 2.2e-16.
        // The width is the approximation, because alpha uses sin(w0) where the analog form uses the
        // tangent: at 50 Hz on a 10240 Hz rate with Q = 30 the -3 dB width is 1.6664 Hz against
        // f0/Q = 1.6667, and at 50 Hz on a 1000 Hz rate it is 1.6394, 1.7 per cent narrow.
        //
        // This is NOT a band-stop. butterworthBandStop takes the two edges of a band and rolls off
        // over it; a notch takes a centre and a Q and is as narrow as Q makes it. Use the notch for
        // a known interfering line, the band-stop for a region of the spectrum.
        template <std::floating_point T = double>
        [[nodiscard]] BiquadCoefficients<T> notchBiquad(double centreHz, double qualityFactor,
                                                        double sampleRateHz);

        // The complement of the notch: zero gain at DC and at Nyquist, unit gain at centreHz. Same
        // denominator, numerator alpha*{1, 0, -1}/(1 + alpha), which is the RBJ constant-0-dB-peak
        // band-pass. The two add up to exactly 1 at every frequency -- their numerators sum to
        // their shared denominator -- so a signal split through both and added back is unchanged.
        template <std::floating_point T = double>
        [[nodiscard]] BiquadCoefficients<T> peakBiquad(double centreHz, double qualityFactor,
                                                       double sampleRateHz);

        // A bank of notches at fundamentalHz, 2*fundamentalHz, ... up to `harmonics` of them, and
        // the tool for mains interference. DC gain is exactly 1 -- every section has unit DC gain,
        // so their product does -- and so is the gain at Nyquist.
        //
        // NON-INTEGER sampleRateHz/fundamentalHz is fine, and is the reason to reach for this
        // rather than for a comb filter: a comb needs an integer number of samples per period, so
        // a 49.87 Hz mains at 1000 Hz cannot be notched with one. Each section here is placed at
        // its own frequency with its own pre-warp, so nothing has to divide evenly.
        //
        // A harmonic at or above Nyquist is DROPPED rather than folded down or rejected: it is not
        // in the signal, and a bank asked for eight harmonics of 50 Hz at 1000 Hz is the seven that
        // fit. getSectionCount() on the filter says how many there are.
        //
        // ONE qualityFactor FOR EVERY HARMONIC, so every notch has the same RELATIVE width and the
        // kth is k times as wide in hertz. REJECTED: scaling it as k*qualityFactor to give every
        // notch the same width in hertz. Mains frequency drift is proportional -- a 0.2 per cent
        // excursion at 50 Hz is 0.1 Hz there and 1.0 Hz at the tenth harmonic -- so a constant
        // hertz width would let the high harmonics walk out of their own notches.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> harmonicNotchBank(double fundamentalHz, double qualityFactor,
                                                         double sampleRateHz, std::size_t harmonics);

        // The factor a cutoff has to be DIVIDED by when a design is going to be applied more than
        // once, so that the combined response is still -3.0103 dB at the cutoff that was asked for:
        //
        //     C = (2^(1/passes) - 1)^(1/(2*order))
        //
        // C is always below 1, so the design is made WIDER than the cutoff and the passes narrow it
        // back. Without it, a two-pass 4th-order filter asked for 6 Hz turns over at 4.81 Hz, which
        // is the same arithmetic as the pre-1.0 cascade and the same surprise.
        //
        // It comes from |H|^passes = 1/sqrt(2) with |H|^2 = 1/(1 + (f/fc)^(2*order)), which is an
        // ANALOG identity: the bilinear transform warps the frequency axis, so the digital result
        // is exact only in the limit of a small cutoff to rate ratio. Measured combined gain at the
        // cutoff, orders 1 to 6 with 2 and 4 passes: -3.0075 to -3.0097 dB at fc/fs = 0.006 (the
        // wide end of that interval is the four-pass family; two passes alone stay inside -3.0094
        // to -3.0097), -3.0102 dB at 0.001, and -2.979 dB at 0.02, where the warping is worth
        // 0.031 dB.
        //
        // passes = 1 gives exactly 1, which is the right answer and makes the correction safe to
        // apply unconditionally.
        [[nodiscard]] inline double multiPassCutoffCorrection(std::size_t order, std::size_t passes);

        // A low-pass to be run FORWARDS AND BACKWARDS over a recorded signal, which is the standard
        // offline biomechanics filter: the two passes cancel the phase exactly, and the magnitude
        // is applied twice. Designed at cutoffHz / multiPassCutoffCorrection(order, 2), so that the
        // forward-backward result -- not the single pass -- is 3.0103 dB down at cutoffHz.
        //
        // Run through a single pass this design is WIDER than cutoffHz, and deliberately so. Using
        // it once is a filter with the wrong cutoff.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butterworthZeroLagLowPass(std::size_t order, double cutoffHz,
                                                                 double sampleRateHz);

        // The group delay of a causal Butterworth low-pass at DC, in seconds:
        //
        //     tau = [(N mod 2) + 2*sum(zeta_k)] / (2*pi*fc)
        //
        // -- the sum of the per-section delays, which for a section of quality factor Q is
        // 1/(Q*wc) = 2*zeta/wc, plus 1/wc for the first-order section of an odd order. It is what a
        // real-time caller trades for its roll-off, and the number doc/real-time.md publishes.
        //
        // Exact for the analog prototype and therefore approximate for the digital design, by the
        // usual bilinear warping. Measured against a numerical derivative of the phase, orders 1 to
        // 8: 1.2e-4 relative at fc/fs = 0.006, 1.6e-5 at 0.002, 5.6e-6 at 0.001. It is a low-
        // frequency statement, and the error grows with fc/fs as the warping does.
        //
        // No sample rate argument, because the analog prototype has none. A design at a given
        // cutoff has the same DC group delay in seconds whatever rate it is sampled at, to the
        // accuracy above.
        [[nodiscard]] inline double butterworthDcGroupDelay(std::size_t order, double cutoffHz);

        // scipy's and MATLAB's spelling for a low-pass, and this IS a true Nth-order Butterworth:
        // -3.0103 dB at cutoffHz whatever the order. It is butterworthLowPass under the name most
        // callers already know.
        //
        // BEFORE 1.0 THIS FUNCTION DID SOMETHING ELSE. It cascaded ceil(order/2) IDENTICAL
        // Q = 1/sqrt(2) sections, so it was 3.0103 dB down per section -- -6.02 dB at order 4,
        // -9.03 dB at order 6 -- and it rounded an odd order up to the next even one. That
        // behaviour is still available, under cascadedButterworthLowPass below, and the old
        // spelling with the old expanded-polynomial return type is still available as the
        // deprecated rtb::Filter::butter. doc/migration.md has the numbers.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> butter(std::size_t order, double cutoffHz, double sampleRateHz);

        // The pre-1.0 behaviour under an honest name: `sections` IDENTICAL Q = 1/sqrt(2) biquads,
        // so |H(cutoffHz)| is -3.0103 dB TIMES sections, and the -3 dB point is well below the
        // cutoff that was asked for -- 4.81 Hz for two sections at 6 Hz, 4.28 Hz for three.
        //
        // It is kept, rather than deleted as a defect, because a repeated identical low-pass is a
        // real idiom -- Winter's biomechanics textbook filtering is written this way -- and because
        // published results were produced with it. What it is NOT is a Butterworth of order
        // 2*sections, and the name now says so.
        template <std::floating_point T = double>
        [[nodiscard]] SosParameters<T> cascadedButterworthLowPass(std::size_t sections, double cutoffHz,
                                                                  double sampleRateHz);

        namespace detail {

            // The pre-1.0 arithmetic, kept so that the deprecated rtb::Filter spellings return the
            // numbers they returned before 1.0 -- bit for bit, not to some tolerance. The bodies
            // are the pre-1.0 ones moved, not rewritten: the order of the operations IS the
            // specification here, because that is what the committed LegacyCascade goldens and
            // every downstream result were produced with.
            //
            // In rtb::filter::detail and not in rtb::Filter, because a deprecated namespace is not
            // a place to put an implementation: the forwarders in rtb::Filter are one line each and
            // vanish with the namespace in 2.0, and a test that wants the old numbers without the
            // deprecation warning can name these.
            template <std::floating_point T = double>
            [[nodiscard]] TransferFunction<T> legacyPrewarpedSecondOrder(double wc);

            template <std::floating_point T = double>
            [[nodiscard]] TransferFunction<T> legacySecondOrder(double fc, double fs);

            template <std::floating_point T = double>
            [[nodiscard]] TransferFunction<T> legacyExpandedCascade(unsigned order, double fc, double fs);
        }// namespace detail
    }// namespace filter

    // The pre-1.0 spelling of the names above. DeprecatedNamespace.h says why the attribute is
    // repeated here; declaring names inside the namespace is not a use of it, so our own headers do
    // not warn.
    namespace [[deprecated(RTB_FILTER_NAMESPACE_MOVED)]] Filter {

        // The pre-1.0 designer enum. Nothing in the library or in any surveyed consumer names it,
        // and a Response enum with four cases has taken over its job in Types.h, so it lives here
        // and only here: it was public, which is enough reason not to delete it outright.
        enum class Type { LowPass, HighPass, BandPass };

        // NOT using-declarations of filter::butter and filter::butter2ndOrder, because those names
        // now mean something else. Nine surveyed files write "using namespace rtb::Filter;" and
        // then call butter unqualified; a using-declaration here would put the new butter, which
        // returns SosParameters, into the same overload set as this one and make every one of those
        // calls ambiguous. So these are separate function templates that forward into
        // rtb::filter::detail, and after "using namespace rtb::Filter;" ALONE unqualified lookup
        // finds exactly one butter: this one.
        //
        // MIGRATE BY QUALIFYING, NOT BY OPENING BOTH. A file that keeps its "using namespace
        // rtb::Filter;" and adds "using namespace rtb::filter;" puts both butters in scope and the
        // call is ambiguous again -- MSVC 19.44 says "error C2668: 'rtb::Filter::butter': ambiguous
        // call to overloaded function", quoted here as it is printed so that a reader can find it
        // in a build log. Write rtb::filter::butter(...) at the call site instead.
        //
        // The attribute is on each function as well as on the namespace because the SEMANTICS
        // changed, not just the spelling: a caller who moves to rtb::filter::butter gets a
        // different filter, and the message has to say so where the call is.
        template <std::floating_point T = double>
        [[nodiscard]] [[deprecated("rtb::filter::butter now returns a true Nth-order Butterworth as "
                                   "second-order sections; this overload keeps the pre-1.0 "
                                   "identical-section cascade and its expanded-polynomial numbers. Use "
                                   "rtb::filter::cascadedButterworthLowPass for the old filter or "
                                   "rtb::filter::butter for a true Butterworth; see doc/migration.md")]]
        filter::TransferFunction<T> butter(unsigned order, double fc, double fs) {
            return filter::detail::legacyExpandedCascade<T>(order, fc, fs);
        }

        // butter2ndOrder's numbers were already right -- they match scipy to 2 ulp -- so these two
        // are deprecated for their spelling and their return type only, and forward to the pre-1.0
        // arithmetic so that not even the last digit moves.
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

// The definitions. See doc/development/coding-conventions.md section 1.
#include "Designer.tpp"

#endif
