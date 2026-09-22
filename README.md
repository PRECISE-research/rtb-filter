# rtb::Filter

[![continuous integration](https://github.com/RealTimeBiomechanics/Filter/actions/workflows/continuous_integration.yml/badge.svg)](https://github.com/RealTimeBiomechanics/Filter/actions/workflows/continuous_integration.yml)

Header-only C++20 filters for biomechanics: Butterworth low-, high-, band-pass and band-stop designs
as second-order sections, zero-lag `filtfilt`, a variable-timestep state-space filter that also
returns velocity and acceleration, and comb and adaptive filters for mains interference.

## Thirty seconds

This is `examples/lowPassDesignAndApply.cpp` without its licence header. The file is compiled, run
and checked by the test suite, and a second test checks this block against it, so the two cannot
drift apart.

<!-- example: examples/lowPassDesignAndApply.cpp -->
```cpp
// Design a Butterworth low-pass, see what it is made of, run a signal through it one sample at a
// time, and check what came out against the gain the design promises at its cutoff.

#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <numbers>

#include "rtb/Filter/All.h"

int main() {
    using namespace rtb::filter;

    constexpr std::size_t count = 2000;
    constexpr std::size_t settledFrom = count / 2;

    // Second order, 6 Hz, for a stream sampled at 1000 Hz: one second-order section.
    const SosParameters<double> design = butterworthLowPass<double>(2, 6.0, 1000.0);
    std::cout << design << "\n";

    // A movement AT the cutoff, with mains on top of it. The second half of the run is a whole
    // number of periods of both and the start-up transient is long dead by then, so correlating it
    // against 6 Hz measures the gain the FILTER applied, not the one the design promises.
    SosFilter<double> lowPass(design);
    double filtered = 0.0;
    double cosine = 0.0;
    double sine = 0.0;
    for (std::size_t i = 0; i < count; ++i) {
        const double seconds = static_cast<double>(i) / design.sampleRateHz;
        const double atCutoff = 2.0 * std::numbers::pi * 6.0 * seconds;
        filtered = lowPass.filter(std::sin(atCutoff)                                         // the movement
                                  + 0.2 * std::sin(2.0 * std::numbers::pi * 50.0 * seconds));// the mains
        if (i >= settledFrom) {
            cosine += filtered * std::cos(atCutoff);
            sine += filtered * std::sin(atCutoff);
        }
    }
    const double measuredDb =
            20.0 * std::log10(2.0 * std::hypot(cosine, sine) / static_cast<double>(count - settledFrom));
    const double designDb = 20.0 * std::log10(std::abs(responseAtHz(design, 6.0)));
    std::cout << "last filtered sample " << filtered << ", gain at 6 Hz " << designDb
              << " dB from the design, " << measuredDb << " dB measured through it\n";

    // A Butterworth is 3.0103 dB down at its cutoff, whatever its order.
    if (std::abs(designDb + 3.0103) > 1e-3 || std::abs(measuredDb + 3.0103) > 0.01) {
        std::cerr << "expected -3.0103 dB at the cutoff, got " << designDb << " dB from the design and "
                  << measuredDb << " dB through the filter\n";
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}
```
<!-- end example -->

## Using it

The library is header-only and has no dependencies. It needs a C++20 compiler and, to consume it
through CMake, CMake 3.21. There is nothing to build and nothing to link.

```cmake
find_package(Filter 1.0 REQUIRED)
target_link_libraries(app PRIVATE rtb::Filter)
```

The other three ways in, in case an installed package is not what you have:

```cmake
include(FetchContent)
FetchContent_Declare(Filter GIT_REPOSITORY https://github.com/RealTimeBiomechanics/Filter.git
                            GIT_TAG v1.0.0)
FetchContent_MakeAvailable(Filter)
target_link_libraries(app PRIVATE rtb::Filter)
```

```cmake
add_subdirectory(external/Filter)
target_link_libraries(app PRIVATE rtb::Filter)
```

Or copy `lib/rtb/` into your own include path and write `#include "rtb/Filter/SosFilter.h"`. A
vendored copy carries its own version in `rtb/Filter/Version.h`, which is where the build system
reads it from as well. `rtb/Filter/All.h` includes every public header, for a first look or for a
consumer that re-exports the lot.

## Which filter should I use?

Latency is the group delay a causal design costs in its passband — at DC for a low-pass, from
`butterworthDcGroupDelay`, and read off `freqz` for the band-pass. The offline and adaptive entries
have no fixed lag of that kind. `doc/real-time.md` carries the full table and
`doc/choosing-a-filter.md` the reasoning.

| task | call | latency |
|---|---|---|
| Markers, joint angles, ground reaction, live | `butterworthLowPass<double>(2, 6.0, fs)` into `SosFilter` | 37.5 ms at 6 Hz |
| Markers or joint angles, recorded, no lag wanted | `butterworthZeroLagLowPass<double>(4, 6.0, fs)` into `SosFilter::filtfilt` | none |
| Raw EMG band-pass, 20 to 450 Hz | `butterworthBandPass<double>(2, 20.0, 450.0, fs)` | at 2 kHz: 12.1 ms at the 20 Hz edge, 0.9 ms at 100 Hz |
| EMG envelope: band-pass, rectify, low-pass | `butterworthLowPass<double>(2, 6.0, fs)` on the rectified signal | 37.5 ms at 6 Hz |
| Mains and its harmonics, `fs/f0` a whole number | `CombFilter` | delay-line dependent |
| Mains and its harmonics, `fs/f0` not a whole number | `harmonicNotchBank<double>(50.0, 30.0, fs, 5)` | notch-width dependent |
| Mains that drifts, no reference channel | `AdaptiveLineCanceller` | none, but it has to converge |
| Interference with a reference channel recorded | `LmsFilter` | none, but it has to converge |
| A stream whose timestamps are irregular, or when you need velocity and acceleration | `StateSpaceFilter` | 37.5 ms at 6 Hz |
| One design over many channels, a frame at a time | `SosFilterBank` | as the design |
| Coefficients pasted from MATLAB or scipy, order 6 or below | `TransferFunction` into `DirectFormFilter` | as the design |
| Checking what a design does | `freqz`, `responseAtHz`, `groupDelaySeconds` | — |

A notching comb has an exact zero at DC, so it removes the mean of the signal. For a force plate
trace, a joint angle or anything else whose absolute level is the measurement, use
`harmonicNotchBank`, whose DC gain is 1.

Angles must be unwrapped before they are filtered. These are linear filters on a scalar, and a jump
from +pi to -pi is filtered like any other jump.

## The numerical contract

**The difference equation.** Coefficient index *k* means *z^-k*:

    y[n] = sum_k b[k] x[n-k] - sum_{k>=1} a[k] y[n-k]

`a[0]` is normalised to 1 everywhere, and `BiquadCoefficients` does not store it at all. A
`TransferFunction` whose `a[0]` is zero, or below the rounding error of its largest denominator
coefficient, is refused rather than quietly turned into a different filter.

**Run-time filtering is real-valued.** `Polynomial` and `TransferFunction` stay complex, because
analysis needs them to be; the filters extract real coefficients and refuse a genuinely complex one,
naming the index and the value. A coefficient stored as a `std::complex` with a zero imaginary part
is real.

**Design and set-up throw.** Constructors, `setParameters`, `setTransferFunction` and every free
designer validate their arguments *and* the design they produced, and throw `std::invalid_argument`
with a message that names the offending value.

**The sample loop does not throw and does not allocate.** `filter`, `filterTimeStep`, `process`,
`processFrame`, `resetState` and every observer are `noexcept`. The single exception is
`StateSpaceFilter` under `TimestampPolicy::Throw`, which is how a caller asks to be told about a
timestamp that goes backwards.

**A non-finite input is held.** A NaN or an infinity in a recursive filter is permanent: it enters
the state and every later output is NaN. Each filter class therefore tests its input, and for a
non-finite sample returns its last valid output and leaves its state completely untouched, so the
samples after the bad one are the samples they would have been had it never been offered.
`isLastInputFinite()` reports it. This is a hold and not an interpolation. `Biquad`, the raw atom,
deliberately does not check.

**One object per channel per thread.** Distinct objects are safe to use from different threads; one
object is not.

## What changed in 1.0

Two numerical corrections move results that were produced with earlier versions.

* `butter(order, fc, fs)` is now a true Nth-order Butterworth, 3.0103 dB down at `fc` for every
  order. Before 1.0 it cascaded `ceil(order/2)` identical sections and so was 3.0103 dB down *per
  section* — 6.02 dB at order 4, 9.03 dB at order 6 — and rounded an odd order up.
  `cascadedButterworthLowPass` is that filter under an honest name.
* `StateSpaceFilter` averages the new sample with the previous **raw input**, not with the previous
  filtered output, and pre-warps its cutoff. It is now a second-order Butterworth at the cutoff it
  was asked for, where before it was critically damped well below it: at 6 Hz on a 1 kHz stream it
  was 9.59 dB down at 6 Hz and turned over at 2.705 Hz, with twice the group delay.
  `Mode::Legacy` reproduces the old recursion exactly.

`rtb::Filter` is now `rtb::filter`; the old namespace still compiles for the whole of 1.x and warns.
`doc/migration.md` has the two-column old-to-new table, how to reproduce pre-1.0 numbers, and how to
silence the warning. `CHANGELOG.md` has before-and-after numbers for everything that moves.

## Building the tests

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
cmake --build build
ctest --test-dir build --output-on-failure --no-tests=error
```

`CMakePresets.json` carries configurations for MSVC, clang-cl, GCC, Clang, a sanitizer build and a
clang-tidy build. `FILTER_BUILD_TESTING`, `FILTER_BUILD_EXAMPLES` and `FILTER_INSTALL` default to on
only when this project is the top-level one, so embedding it builds nothing extra;
`FILTER_BUILD_BENCHMARKS` is off even then.

The golden data the tests compare against is scipy's and numpy's output, committed as headers under
`test/support/goldens/` so that running the suite needs no Python. `python tools/generateGoldens.py`
rewrites them and `--check` exits non-zero if any is out of date; `tools/README.md` says which module
writes which header and which versions the committed copies were generated with.

## Documentation

| page | what is in it |
|---|---|
| [doc/README.md](doc/README.md) | the index of this directory |
| [doc/choosing-a-filter.md](doc/choosing-a-filter.md) | which filter for which signal, and why |
| [doc/migration.md](doc/migration.md) | every renamed spelling, the numerical changes, how to get the old numbers back |
| [doc/theory.md](doc/theory.md) | the formulas as they are implemented, with the measurements behind them |
| [doc/real-time.md](doc/real-time.md) | what allocates, what is `noexcept`, timestamps, denormals, latency |
| [doc/adaptive.md](doc/adaptive.md) | `LmsFilter` and `AdaptiveLineCanceller`, their parameters and their bounds |
| [doc/benchmarks.md](doc/benchmarks.md) | measured per-sample cost, and how it was measured |
| [doc/downstream-usage.md](doc/downstream-usage.md) | what known consumers call, and what the compatibility layer keeps working |
| [doc/development/coding-conventions.md](doc/development/coding-conventions.md) | what the code is written to |
| [CHANGELOG.md](CHANGELOG.md) | every release, and the numbers that move |

## Citing

[CITATION.cff](CITATION.cff) carries the machine-readable citation. `StateSpaceFilter` implements the
method of van den Bogert AJ, Geijtenbeek T, Even-Zohar O, Steenbrink F, Hardin EC (2013), *A
real-time system for biomechanical analysis of human movement and muscle function*, Medical &
Biological Engineering & Computing 51(10):1069-1077, [doi:10.1007/s11517-013-1076-z](https://doi.org/10.1007/s11517-013-1076-z).
Please cite that paper alongside this software when the state-space filter is used; [NOTICE](NOTICE)
records the attribution.

## Licence

Apache License 2.0. See [LICENSE.txt](LICENSE.txt).
