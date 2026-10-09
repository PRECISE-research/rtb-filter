# Documentation

| page | what is in it |
|---|---|
| [choosing-a-filter.md](choosing-a-filter.md) | which filter for which signal — markers, force plates, EMG, mains, variable-rate streams — and why there are no presets |
| [migration.md](migration.md) | every pre-1.0 spelling and what it became, the numbers that move, how to reproduce old results, the C++20 step |
| [real-time.md](real-time.md) | what allocates and what is `noexcept`, the non-finite policy, timestamps, latency, denormals, threads |
| [adaptive.md](adaptive.md) | `LmsFilter` and `AdaptiveLineCanceller`: which applies, every parameter and its bound, what is deliberately not provided |
| [theory.md](theory.md) | the formulas as implemented, with the measurements behind each decision |
| [benchmarks.md](benchmarks.md) | measured per-sample cost, the machine, and how much to trust it |
| [tensor.md](tensor.md) | `Biquad` and `SosFilter` on `torch::Tensor`: enabling it, what runs, which guarantees hold, gradients, parity and cost |
| [downstream-usage.md](downstream-usage.md) | what known consumers call, and what the compatibility layer keeps working |
| [development/coding-conventions.md](development/coding-conventions.md) | what the code is written to, and where it departs from that on purpose |

Also at the top of the repository: [README.md](../README.md) for the thirty-second example and the
numerical contract, [CHANGELOG.md](../CHANGELOG.md) for what each release changed and by how much,
and [CITATION.cff](../CITATION.cff) with [NOTICE](../NOTICE) for how to cite it.

## Where to start

* **New to the library.** The repository [README.md](../README.md), then
  [choosing-a-filter.md](choosing-a-filter.md).
* **Upgrading from a pre-1.0 version.** [migration.md](migration.md) first, then the "Numerical
  behaviour changes" section of [CHANGELOG.md](../CHANGELOG.md).
* **Putting a filter in a control loop.** [real-time.md](real-time.md).
* **Checking a design against a paper or against MATLAB.** [theory.md](theory.md), and `freqz` in
  `rtb/Filter/FrequencyResponse.h`.

The headers themselves carry the detail. Every public class states its contract, its measured
behaviour and its rejected alternatives above the class; these pages are the parts that span more
than one header.
