# Changelog

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and the versions follow
[semantic versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - unreleased

The first version with tests, documentation and a stated contract. Two long-standing numerical defects
are corrected, and both corrections move results: see **Numerical behaviour changes** below, and
[doc/migration.md](doc/migration.md) for how to reproduce the old numbers.

### Added

* `Biquad`, a direct-form-II-transposed second-order section, and `SosFilter`, the cascade of them
  that every design in this library now runs through.
* `SosParameters` and `BiquadCoefficients` in `Types.h` as the currency between designers and filters,
  with `isStable()` by the Jury condition per section.
* A designer built from the analog prototype poles, with one pre-warped bilinear transform per
  conjugate pair: `butterworthLowPass`, `butterworthHighPass`, `butterworthBandPass`,
  `butterworthBandStop`, `butterworth`, `lowPassBiquad`, `highPassBiquad`,
  `firstOrderLowPassBiquad`, `firstOrderHighPassBiquad`, `notchBiquad`, `peakBiquad`,
  `harmonicNotchBank`, `butterworthDampingRatios` and `butterworthQualityFactors`.
* `cascadedButterworthLowPass`, the pre-1.0 `butter` under a name that says what it is.
* Zero-lag offline filtering: `SosFilter::filtfilt` matching `scipy.signal.sosfiltfilt`,
  `multiPassCutoffCorrection` and `butterworthZeroLagLowPass`. The latter applies the correction to
  the pre-warped cutoff, so its two passes are -3.0103 dB at the cutoff at any `fc/fs`; dividing the
  cutoff in hertz instead, the usual hand calculation, gives -2.94 dB at `fc/fs` = 0.06 (6 Hz at
  100 Hz) and -2.17 dB at 0.2.
* `butterworthDcGroupDelay`, the latency a causal design costs.
* Block APIs, which do not reset the state and are correct in place: `process(in, out)` on `Biquad`,
  `SosFilter`, `DirectFormFilter`, `CombFilter` and `AdaptiveLineCanceller`, and `process(samples)`
  on all of those but `Biquad`. The multi-input classes take the shape their inputs need:
  `SosFilterBank::processFrame(in, out)`, `LmsFilter::process(desired, reference, out)` and
  `StateSpaceFilter::process(in, out, dt)` / `process(in, times, out)`.
* Steady-state initialisation: `resetState(steadyValue)` on `Biquad`, `SosFilter`,
  `DirectFormFilter` and `CombFilter`, chained through the sections of a cascade, and
  `InitialState::SteadyState` for `pass()`. `SosFilterBank::resetState` takes one value per channel
  and `StateSpaceFilter::resetState(t, v, d, dd)` takes a whole state, which are different things.
* `SosFilterBank`: one design over many channels, structure-of-arrays state, `processFrame`.
* `DirectFormFilter`, replacing the pre-1.0 `Filter`, as a real-coefficient DF2T for FIRs and for
  hand-supplied `(b, a)` pairs.
* `FrequencyResponse.h`: `freqz` over a log- or linear-spaced grid in hertz, `responseAtHz`,
  `groupDelaySeconds`, and a -400 dB gain floor.
* `CombFilter`: feedforward and feedback, notching and peaking, with
  `combFeedbackFromBandwidth` and `combBandwidthFromFeedback`.
* `LmsFilter`: transversal LMS and NLMS noise cancellation from a reference channel, with leakage,
  regularisation and exact periodic refresh of the running reference power.
* `AdaptiveLineCanceller`: Widrow's canceller with an internally generated reference, with
  `lineCancellerStepFromBandwidth` and `lineCancellerBandwidth`.
* `Denormals.h`: `ScopedDenormalsAreZero`, an opt-in RAII flush-to-zero guard. The library never takes
  it itself.
* `Version.h` with macros and constants, read back by CMake so a vendored copy of the headers carries
  its own version; `All.h`, an umbrella header.
* A non-finite input policy on every filter class: a NaN or an infinity returns the last valid output
  and leaves the state untouched, reported by `isLastInputFinite()`.
* `StateSpaceFilter::filterTimeStep(value, dt)` as a full peer of `filter(value, time)`, which
  agrees with it on a stream with dropouts: a held sample's step is added to the next finite one's.
  With it, `Parameters` with `Mode`, `prewarp` and `TimestampPolicy`, `wasLastSampleSeeded()`,
  `isInitialised()` and `getLastRawValue()`.
* `Polynomial::zeros(degree)` and `Polynomial::evaluateAt` (Horner).
* `TransferFunction::getResponseAt` made public, plus `getNumerator`, `getDenominator`,
  `getRealNumerator`, `getRealDenominator`, `getNumeratorCoefficient` and
  `getDenominatorCoefficient`.
* A test suite written to the conventions in `doc/development/coding-conventions.md`, with golden
  data generated from scipy and numpy (`tools/generateGoldens.py`, `tools/requirements.txt`), a
  real-time safety suite that counts allocations, consumer packaging tests for `find_package`,
  `add_subdirectory` and `FetchContent`, and a compatibility suite that compiles every deprecated
  spelling and asserts that it warns.
* `torch::Tensor` as a sample type for `Biquad` and `SosFilter`, opt-in through
  `rtb/Filter/TensorSample.h`, the only header that includes libtorch; nothing else changes and the
  library still takes no dependency. Coefficients are tensors too (`SosParameters<torch::Tensor>`,
  from a double design by `convertParameters`), so gradients reach samples and coefficients, through
  the state by default (`setTruncateStateGradient`, `detachState`, Tensor only). Every element is
  filtered as an independent double filter would filter it, bit for bit at `kDouble` on the CPU,
  except `filtfilt`'s default pad on a per-channel design whose channels differ in order, and the
  non-finite hold applies per element. `filtfilt` takes and returns
  `std::vector<torch::Tensor>`, and gives the whole gradient whether or not the filter truncates. At Tensor the sample loop is not `noexcept` and allocates. The
  concept `Sample` that admits it is in `Sample.h`; `doc/tensor.md` has the contract.
* A dependency-free benchmark harness with the pre-1.0 implementation vendored as the baseline, and
  `doc/benchmarks.md`.
* `CMakePresets.json`, a continuous integration workflow, `.clang-tidy`, `.clangd`, `.editorconfig`,
  `CITATION.cff`, `NOTICE` and this changelog.

### Changed

* The namespace is `rtb::filter`. `rtb::Filter` is kept as a deprecated namespace that re-exports
  everything, for the whole of 1.x.
* **C++20 is required**, through `target_compile_features(rtb_filter INTERFACE cxx_std_20)`, which
  propagates to consumers. CMake 3.21 is the floor.
* `butter(order, cutoffHz, sampleRateHz)` is a true Nth-order Butterworth and returns
  `SosParameters<T>` instead of `TransferFunction<T>`.
* Run-time filtering is real-valued. `Polynomial` and `TransferFunction` stay complex for analysis;
  a filter refuses a genuinely complex coefficient at set-up, naming the index and the value. A
  coefficient stored as a `std::complex` with a zero imaginary part is real and still works.
* Every design and set-up entry point validates its arguments **and** the design it produced, and
  throws `std::invalid_argument` naming the offending value. That includes the design as rounded to
  `T`: a `float` low-pass whose rounded coefficients are more than 1% off unit gain at DC is
  refused, which happens below a `cutoffHz/sampleRateHz` of about 1e-3, and so is a `float` comb
  feedback that rounds to 1.
* The sample loop is `noexcept` and allocation-free on every class. The one exception is
  `StateSpaceFilter` under `TimestampPolicy::Throw`.
* Template bodies moved from `*.cpp` to `*.tpp`, which changes the installed file names.
* The CMake package is installed at `share/cmake/Filter`, with a redirect at the pre-1.0 `lib/Filter`.
  `find_package(Filter 0.x)` is still accepted by a 1.0.0 install while the compatibility namespace
  exists.
* `_USE_MATH_DEFINES` is still defined for consumers, now behind `FILTER_DEFINE_USE_MATH_DEFINES`
  (default on for 1.x).
* Frequency responses are evaluated in `z^-1` by Horner, once per point instead of four times.
* `TransferFunction::operator*` propagates the sampling frequency instead of discarding it.
* `StateSpaceFilter::resetState(time, value, firstDerivative, secondDerivative)` honours its four
  arguments. Before 1.0 it ignored them and reset to rest.
* `Polynomial`'s vector constructors are `explicit`. The initializer-list constructors are not.

### Deprecated

Everything here still compiles, warns, and is removed in 2.0.

* The namespace `rtb::Filter` and every name in it.
* `rtb::Filter::butter`, which keeps the pre-1.0 identical-section cascade and its expanded-polynomial
  numbers; `rtb::Filter::butter2ndOrder(fc, fs)` and `butter2ndOrder(wc)`.
* `rtb::Filter::Type`.
* `Polynomial::solveFor` (use `evaluateAt`).
* `TransferFunction::a(i)` and `b(i)` (use `getDenominatorCoefficient` and
  `getNumeratorCoefficient`).
* `StateSpaceFilter::filter(value, time, cutoffHz)` and `StateSpaceFilter::pass(values, cutoffHz)`.

### Removed

* `Polynomial(std::size_t)`, replaced by `Polynomial::zeros(degree)`. It was a non-explicit converting
  constructor under which `p{5}` and `p(5)` meant different things. No surveyed consumer used it.
* Filtering with genuinely complex coefficients.
* `<iostream>` from every public header, and with it the `std::ios_base::Init` object from every
  consumer translation unit. `<ostream>` is included where a stream operator needs it.
* `StateSpaceFilter::filter_dt`, which was split out of `filter` for 0.2.0 and became
  `filterTimeStep(value, dt)` before any release carried the old name.

### Fixed

* `StateSpaceFilter` averaged each sample with the previous filtered **output** where the derivation
  calls for the previous raw **input**, making it critically damped at `cutoffHz/sqrt(2)` instead of a
  second-order Butterworth at `cutoffHz`.
* `StateSpaceFilter` did not pre-warp its cutoff.
* `StateSpaceFilter` computed the acceleration as a backward difference of the first derivative, which
  is `0/0` on a repeated timestamp and produced a NaN that never left.
* `StateSpaceFilter::operator<<` did not compile (it named a member that does not exist), and its
  `pass()` hard-coded a 1 ms step with no way to say otherwise.
* `butter` above order 2 cascaded identical sections and silently rounded an odd order up.
* High-order designs were expanded into one polynomial and run in direct form, which loses the design:
  see the table below.
* No argument was validated anywhere: a cutoff at or above Nyquist produced an unstable filter, a
  cutoff of zero produced NaNs, a denominator leading with zero was silently ignored, and an empty
  `Polynomial` reported an order of `SIZE_MAX` and allocated against it.
* `getGainAt` and `getPhaseAt` evaluated at `e^{+jw}` with a compensating sign, which is right for real
  coefficients by cancellation and wrong for complex ones.
* `Polynomial::solveFor` evaluated by `std::pow` per term, which also made `Polynomial<float>` and
  `butter<float>` fail to compile.

### Numerical behaviour changes

Every change that moves an output, with how to get the old number back. Figures are measured on this
library unless stated.

| change | before | after | how to reproduce the old number |
|---|---|---|---|
| `butter(4, 6, 1000)` gain at 6 Hz | -6.0206 dB, true -3 dB at 4.8137 Hz | -3.0103 dB, -3 dB at 6.0000 Hz | `cascadedButterworthLowPass(2, 6, 1000)`, or `rtb::Filter::butter` for the exact old coefficients |
| `butter(6, 6, 1000)` gain at 6 Hz | -9.0309 dB, true -3 dB at 4.2844 Hz | -3.0103 dB, -3 dB at 6.0000 Hz | `cascadedButterworthLowPass(3, 6, 1000)` |
| `butter(8, 6, 1000)` gain at 6 Hz | -12.0412 dB, true -3 dB at 3.9574 Hz | -3.0103 dB, -3 dB at 6.0000 Hz | `cascadedButterworthLowPass(4, 6, 1000)` |
| `butter` at an odd order | silently promoted to the next even order | a true odd-order design, with a first-order section at the head of the cascade | `cascadedButterworthLowPass(ceil(order/2), ...)` |
| `butter(order, ...)` return type | `TransferFunction<T>` | `SosParameters<T>` | `rtb::Filter::butter`, which returns the old type and the old numbers bit for bit |
| `butter(8, 6, 2000)` step response, run from the expanded polynomial | does not settle; 1.069 at 500 samples, 0.709 at 4000, 0.813 at 40 000, 0.897 at 200 000 | 1.000000 as sections | do not; the expanded form is the defect |
| `butter(10, 6, 2000)` step response, run from the expanded polynomial | diverges past 1e39 by 4000 samples | 1.000000 as sections | do not |
| `StateSpaceFilter` gain at the cutoff, 6 Hz at 1 kHz | -9.5936 dB | -3.0103 dB | `Mode::Legacy` with `prewarp = false` |
| `StateSpaceFilter` -3 dB point, 6 Hz at 1 kHz | 2.7051 Hz (0.4509 x f0) | 6.0000 Hz | `Mode::Legacy` |
| `StateSpaceFilter` -3 dB point, 300 Hz at 1 kHz | 97.44 Hz | 300.00 Hz | `Mode::Legacy` |
| `StateSpaceFilter` -3 dB point, 6 Hz at 100 Hz | 2.5016 Hz | 6.0000 Hz | `Mode::Legacy` |
| `StateSpaceFilter` DC group delay at 6 Hz | 75.03 ms | 37.51 ms (= 0.2251/f0, van den Bogert et al. 2013) | `Mode::Legacy` |
| `StateSpaceFilter` pole damping ratio | 1.0, critically damped | 0.7071, Butterworth | `Mode::Legacy` |
| `StateSpaceFilter` step response overshoot, 8 Hz at a 1 ms step | none | 4.3 % (peak 1.04326) | `Mode::Legacy` |
| `StateSpaceFilter` second derivative, relative error | 3.14e-3 | 6.58e-6 | `Mode::Legacy` |
| `StateSpaceFilter` second derivative on a repeated timestamp | NaN, permanently | finite; value and first derivative unchanged | not reproducible; the old behaviour was a division by zero |
| `StateSpaceFilter::resetState(t, v, d, dd)` | ignored all four arguments and reset to rest | takes them | call `resetState()` instead |
| `StateSpaceFilter` with a non-finite sample | propagated for ever | held, state untouched | not reproducible, and not offered |
| `DirectFormFilter` output vs the pre-1.0 direct form I, 2000 samples of a constant 700 | — | order 2: 2.13e-14 apart; order 4: 9.75e-8; 20-tap FIR and a single tap: identical | nothing to reproduce; both forms agree to the last digits where the design is well conditioned |
| the same, for an expanded 6th-order 50 Hz notch at 10240 Hz | settles on 688.07162664985947 | 688.23566588708525 | the exact recursion in 60-digit arithmetic settles on 688.15624065170450, so neither form is right; design as sections |
| `getGainAt`/`getBode` at a transmission zero | `-inf` | -400 dB | none; `-inf` could not be plotted, averaged or compared |
| frequency response with **complex** coefficients, `b = {1, 0.5j}`, `a = {1, -0.3+0.2j}` at `w = 2*pi*20/1000` | \|H\| 1.5234253, phase -0.2536208 rad | \|H\| 1.5334738, phase +0.1229965 rad | none; the old answer was wrong. **Real coefficients do not move** |
| `Polynomial{1,-1,0}.getOrder()` | 2 | 1 | none; filtered values are unchanged, only the reported order and the state length |
| `Polynomial{0,0,0}.getOrder()` | 2 | 0, collapsing to `{0}` | none |
| `TransferFunction` with `a0 == 0`, or `a0` below the rounding error of the largest denominator coefficient | silently skipped normalisation and produced a different filter | throws, naming `a0` | none |
| `TransferFunction::operator*` sampling frequency | 0 | the operands' shared rate; throws when they disagree | `setSamplingFrequency(0)` on the result |
| `TransferFunction::getBode` with a sampling frequency at or below 2 Hz | returned three empty vectors and no reason | throws, naming both ends of the accepted range | none |
| `TransferFunction::getBode` with a sampling frequency above 1e9 Hz | a loop count of 205032704 on MSVC 14.44 for `fs = 9e9`, and undefined above that | throws | none |
| a cutoff of 0, a negative cutoff, or one at or above Nyquist | NaNs or an unstable filter, silently | throws, naming the value | none |
| a quality factor around 1e15 and above (1e16 for a notch) | returned a section the stability check rejects | throws | none |
| `multiPassCutoffCorrection` with an enormous pass count | returned exactly 0 | throws, naming `passes` and `order` | none |
| installed artefacts | `rtb/Filter/*.cpp` (four files, none of which compiles alone) | `rtb/Filter/*.tpp` | none; adjust any glob over the install tree |

`SosFilter::pass` and `DirectFormFilter::pass` still start from a **zero** state by default, which is
what a streaming filter does. Seeding from the first sample removes a transient worth 281.53 N on a
700 N force trace, but it is opt-in through `InitialState::SteadyState`, because changing the default
silently would move the first hundred samples of every result ever produced with this library.

## [0.2.0] - unreleased

A pin point: everything that was needed to make the pre-1.0 library configure and build on a modern
toolchain, and nothing that changes a number. Cut before any of the 1.0 corrections.

### Changed

* `cmake_minimum_required(VERSION 3.21)`, replacing 2.8.11, which is a hard configure error on
  CMake 4. Dropped the `if(UNIX)` compiler-flag block, `CMAKE_DEBUG_POSTFIX` and the inert
  `PATH_VARS`, and gated the tests, examples, install rules and `uninstall` target on
  `PROJECT_IS_TOP_LEVEL`.
* Added the `rtb::Filter` alias and `EXPORT_NAME Filter` to the in-tree target, so that an in-tree
  consumer spells the target the same way an installed one does.
* Fixed the package version and layout: `SameMajorVersion` with `ARCH_INDEPENDENT`, the config file
  under `share/cmake/Filter`, a build-tree export, and `check_required_components`. The pre-1.0
  package wrote an `ExactVersion` file at version 0.1.
* Modernised the uninstall script.
* `StateSpaceFilter::filter_dt` split out of `filter`, which had carried both behaviours.

### Added

* `.gitignore`, and `.gitattributes` checking every file out with LF line endings on every platform.
  The index was already LF, so this changed no content.

## [0.1.0] - 2017-11-28

The state of the library as it was used in production for the following years: `Polynomial`,
`TransferFunction`, `Filter`, `Designer.h` and `StateSpaceFilter`, header-only C++11 with CMake 2.8,
no README, no tests that assert anything, no CI and no tags. Recorded here retroactively so that "we
use the 2017 version" has a label.
