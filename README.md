# rtb::Filter

[![continuous integration](https://github.com/PRECISE-research/rtb-filter/actions/workflows/continuous_integration.yml/badge.svg)](https://github.com/PRECISE-research/rtb-filter/actions/workflows/continuous_integration.yml)

Header-only C++20 digital filters for real-time biomechanics: motion capture, joint angles, force
plates and EMG, one sample at a time or a whole trial at once. No dependencies, nothing to build;
libtorch only if you include `rtb/Filter/TensorSample.h`.

- Butterworth low-, high-, band-pass and band-stop designs as second-order sections, matching
  `scipy.signal.butter` to 1e-12 on the coefficients and `sosfilt` to 1e-12 on the output
- Zero-lag `filtfilt` for recorded data, with the multi-pass cutoff correction
- A variable-timestep state-space filter that also returns velocity and acceleration
  (van den Bogert et al. 2013), for streams whose samples do not arrive on a clock
- Notch, harmonic notch bank, comb, LMS and adaptive line canceller for mains interference
- A sample loop that never throws or allocates, and holds through NaN input
- Any filter runs from `SosParameters`, so you can also paste coefficients from MATLAB or scipy
- `Biquad` and `SosFilter` also run on `torch::Tensor` batches inside an autograd graph, each element
  bit for bit what the double filter gives at `kDouble` on the CPU, with one exception that
  [doc/tensor.md](doc/tensor.md) names

## Quickstart

```cmake
include(FetchContent)
FetchContent_Declare(Filter GIT_REPOSITORY https://github.com/PRECISE-research/rtb-filter.git
                            GIT_TAG v1.0.0)
FetchContent_MakeAvailable(Filter)
target_link_libraries(app PRIVATE rtb::Filter)
```

An installed copy is found with `find_package(Filter 1.0 REQUIRED)`. If CMake reports that it
could not find a package configuration file provided by "Filter", tell it where to look: add the
install prefix to `CMAKE_PREFIX_PATH`, or set `Filter_DIR` to this repository's build directory to
use it without installing. A vendored copy only needs `lib/rtb/` on the include path. The example below is `examples/quickstart.cpp`, compiled, run and
compared with this block by the test suite.

<!-- example: examples/quickstart.cpp -->
```cpp
// Design a Butterworth low-pass and run a signal through it one sample at a time.

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <numbers>

#include "rtb/Filter/All.h"

int main() {
    using namespace rtb::filter;

    // Second order, 6 Hz cutoff, for a stream sampled at 1000 Hz.
    const SosParameters<double> design = butterworthLowPass<double>(2, 6.0, 1000.0);
    SosFilter<double> lowPass(design);

    // 50 Hz mains at unit amplitude, one sample at a time; keep the peak of the last 100 outputs.
    double peak = 0.0;
    for (std::size_t i = 0; i < 1000; ++i) {
        const double seconds = static_cast<double>(i) / design.sampleRateHz;
        const double filtered = lowPass.filter(std::sin(2.0 * std::numbers::pi * 50.0 * seconds));
        if (i >= 900)
            peak = std::max(peak, std::abs(filtered));
    }

    const double promised = std::abs(responseAtHz(design, 50.0));
    std::cout << "gain at the cutoff: " << 20.0 * std::log10(std::abs(responseAtHz(design, 6.0)))
              << " dB\n50 Hz through the filter: peak " << peak << ", the design promised "
              << promised << "\n";
    return peak <= 1.01 * promised ? EXIT_SUCCESS : EXIT_FAILURE;
}
```
<!-- end example -->

Zero-lag filtering of a recorded trial, and the variable-timestep filter with derivatives:

```cpp
using namespace rtb::filter;

SosFilter<double> lowPass(butterworthZeroLagLowPass<double>(4, 6.0, 100.0));
std::vector<double> smoothed = lowPass.filtfilt(markerTrajectory);

StateSpaceFilter<double> angle({ .cutoffHz = 6.0 });
angle.filter(rawAngle, timeSeconds);
double velocity = angle.getFilteredFirstDerivative();
double acceleration = angle.getFilteredSecondDerivative();
```

More in [examples/](examples/), one file per use case, each run by the test suite.

## Choosing a filter

| signal | call | latency |
|---|---|---|
| Markers, joint angles, ground reaction, live | `butterworthLowPass(2, 6, fs)` into `SosFilter` | 37.5 ms at 6 Hz |
| The same, recorded | `butterworthZeroLagLowPass(4, 6, fs)` into `filtfilt` | none |
| Raw EMG, 20 to 450 Hz | `butterworthBandPass(2, 20, 450, fs)` | 12.1 ms at 20 Hz (2 kHz) |
| Mains and harmonics, `fs/f0` an integer | `CombFilter` | delay-line dependent |
| Mains and harmonics, any `f0` | `harmonicNotchBank(50, 30, fs, 5)` | notch-width dependent |
| Mains that drifts | `AdaptiveLineCanceller` | none, after convergence |
| Interference with a recorded reference | `LmsFilter` | none, after convergence |
| Irregular timestamps, or velocity and acceleration wanted | `StateSpaceFilter` | 37.5 ms at 6 Hz |
| Many channels, one design | `SosFilterBank` | as the design |
| A batch inside an autograd graph | `SosFilter<torch::Tensor>` | as the design |
| Coefficients from MATLAB or scipy, order 6 or below | `TransferFunction` into `DirectFormFilter` | as the design |
| Inspecting a design | `freqz`, `responseAtHz`, `groupDelaySeconds` | — |

Latency is the group delay at DC from `butterworthDcGroupDelay`. A notching comb removes the mean;
use `harmonicNotchBank` where the absolute level is the measurement. Unwrap angles before filtering.
[doc/choosing-a-filter.md](doc/choosing-a-filter.md) has the reasoning.

## Guarantees

- `y[n] = sum_k b[k] x[n-k] - sum_{k>=1} a[k] y[n-k]`, with `a[0]` normalised to 1. Index `k` means `z^-k`.
- Design and set-up validate everything and throw `std::invalid_argument` naming the offending value.
- `filter`, `process`, `resetState` and every observer are `noexcept` and allocation-free, except
  `StateSpaceFilter`'s `filter`, `filterTimeStep` and `process`, which throw under
  `TimestampPolicy::Throw`.
- A NaN or infinite input returns the last valid output and leaves the state untouched;
  `isLastInputFinite()` reports it.
- Run-time filtering is real-valued; `Polynomial` and `TransferFunction` stay complex for analysis.
- One object per channel per thread. Distinct objects are safe to use concurrently.

These are the floating-point guarantees. [doc/tensor.md](doc/tensor.md) says which hold at
`torch::Tensor`: the sample loop there is neither `noexcept` nor allocation-free.

Details in [doc/real-time.md](doc/real-time.md) and [doc/theory.md](doc/theory.md).

## Upgrading from 0.x

Two numerical corrections change results, and both keep the old numbers reachable:

- `butter(order > 2)` is now a true Butterworth, 3.01 dB down at the cutoff. Before, it cascaded
  identical sections: 6.02 dB down at order 4, 9.03 dB at order 6. Old numbers:
  `cascadedButterworthLowPass`, or the deprecated `rtb::Filter::butter`.
- `StateSpaceFilter` now cuts where it is asked to, with the published 0.2251/f group delay. Before,
  6 Hz on a 1 kHz stream turned over at 2.7 Hz with twice the lag. Old numbers: `Mode::Legacy`.

`rtb::Filter` is now `rtb::filter`; the old namespace compiles and warns throughout 1.x.
[doc/migration.md](doc/migration.md) has the full table, [CHANGELOG.md](CHANGELOG.md) every number
that moved.

## Building and testing

```sh
cmake --preset gcc          # or msvc, clang-cl, clang, asan-ubsan, tidy
cmake --build --preset gcc
ctest --preset gcc
```

`cmake --preset gcc-torch` adds the `torch::Tensor` suite and example. It needs libtorch, found
through `Torch_DIR` in the environment, and is off for every consumer.

Tests compare against scipy output committed under `test/support/goldens/`, so running them needs
no Python; `python tools/generateGoldens.py --check` verifies the goldens are current. Embedding the
project builds nothing but the library.

## Documentation

- [doc/choosing-a-filter.md](doc/choosing-a-filter.md): which filter for which signal
- [doc/migration.md](doc/migration.md): from 0.x to 1.0
- [doc/theory.md](doc/theory.md): the formulas as implemented, with the measurements behind them
- [doc/real-time.md](doc/real-time.md): allocation, exceptions, timestamps, denormals, latency
- [doc/adaptive.md](doc/adaptive.md): `LmsFilter` and `AdaptiveLineCanceller`
- [doc/benchmarks.md](doc/benchmarks.md): measured per-sample cost
- [doc/tensor.md](doc/tensor.md): `torch::Tensor` as the sample type, and which guarantees hold there
- [doc/development/coding-conventions.md](doc/development/coding-conventions.md): how the code is written
- [doc/README.md](doc/README.md): index

## Related work

This repository continues [RealTimeBiomechanics/Filter](https://github.com/RealTimeBiomechanics/Filter),
which holds the pre-1.0 code. The CMake package and target keep their names, `Filter` and
`rtb::Filter`, so a project that finds the old package finds this one.

Designs are checked against `scipy.signal` (`butter`, `sosfilt`, `sosfiltfilt`, `freqz`) and the
state-space filter against van den Bogert et al. (2013). The library is used by
[rtosim](https://github.com/RealTimeBiomechanics/rtosim) and [CEINMS](https://github.com/CEINMS/CEINMS).
Results tied to a release are reproduced from its tag and the numbers in [CHANGELOG.md](CHANGELOG.md).

## Citing

See [CITATION.cff](CITATION.cff). Cite Pizzolato C, Reggiani M, Modenese L, Lloyd DG (2017),
*Real-time inverse kinematics and inverse dynamics for lower limb applications using OpenSim*,
Comput Methods Biomech Biomed Engin 20(4):436–445,
[doi:10.1080/10255842.2016.1240789](https://doi.org/10.1080/10255842.2016.1240789).
`StateSpaceFilter` implements van den Bogert AJ, Geijtenbeek T,
Even-Zohar O, Steenbrink F, Hardin EC (2013), *A real-time system for biomechanical analysis of
human movement and muscle function*, Med Biol Eng Comput 51(10):1069–1077,
[doi:10.1007/s11517-013-1076-z](https://doi.org/10.1007/s11517-013-1076-z); cite it when the
state-space filter is used. Attribution is recorded in [NOTICE](NOTICE).

## Licence

Apache License 2.0, see [LICENSE.txt](LICENSE.txt).
