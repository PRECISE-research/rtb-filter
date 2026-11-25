# `torch::Tensor` as the sample type

`Biquad` and `SosFilter` also run on `torch::Tensor`: one tensor per tick, of any shape, inside an
autograd graph. This page says how to turn it on, what runs, which of the library's guarantees hold
there and which do not, and what was measured.

## Enabling it

Include `rtb/Filter/TensorSample.h` in a translation unit that already links libtorch, **before**
anything names a tensor filter. It is the only header in the library that includes `<torch/torch.h>`,
and `All.h` leaves it out. There is no macro and no CMake option for consumers: `rtb::Filter` does not
link torch, the installed package takes no `find_dependency(Torch)`, and a vendored copy of `lib/rtb/`
works the same way. A translation unit that never includes the header compiles exactly as before.

The order matters because the concept `Sample` that admits the type (`Sample.h`) is
`std::floating_point<T>` or a type `TensorSample.h` switches on, and a compiler may cache the answer
to a concept check. Without the header, `SosFilter<torch::Tensor>` fails its constraint at the point
of use.

```cpp
#include "rtb/Filter/Designer.h"
#include "rtb/Filter/SosFilter.h"
#include "rtb/Filter/TensorSample.h"

using namespace rtb::filter;

// T is double or torch::Tensor; the same lines compile at both.
SosFilter<T> causal{ convertParameters<T>(butterworthLowPass<double>(2, 6.0, fs)) };
SosFilter<T> zeroLag{ convertParameters<T>(butterworthZeroLagLowPass<double>(2, 6.0, fs)) };

T e = causal.filter(x);                          // per tick: a double, or a [muscles, trials] tensor
std::vector<T> envelope = zeroLag.filtfilt(xs);  // time-major, one T per tick
```

`examples/tensorZeroLagLowPass.cpp` is the complete version: a `[1200, 8, 3]` record through
`filtfilt` and `backward`, in which 0 of 28800 samples differ from the double path.

Building the tests and the example needs libtorch and an option that is off by default:

```sh
Torch_DIR=<directory holding TorchConfig.cmake> cmake --preset gcc-torch
cmake --build --preset gcc-torch -j 4
ctest --preset gcc-torch
```

With the option on, 322 tests are registered: the 303 that exist without it, 18 tensor cases and the
example. The CI job `linux-torch` installs the pinned CPU wheel `torch==2.7.0` and points
`CMAKE_PREFIX_PATH` at `torch.utils.cmake_prefix_path`. Windows with torch is not built.

## What runs and what does not

| class | at `torch::Tensor` | why not |
|---|---|---|
| `Biquad`, `SosFilter` | yes: `filter`, `process`, both `resetState`, `pass`, `filtfilt`, `getDefaultPadLength` | |
| `SosFilterBank` | no | its point is a structure-of-arrays layout, which a tensor already is; use `SosFilter<torch::Tensor>` on a `[channels]` tensor |
| `DirectFormFilter` | no | its parameters are a complex `TransferFunction`, so tensor support needs a second coefficient carrier; an FIR over a batch is `torch::conv1d` |
| `StateSpaceFilter` | no | it runs its recursion in double on purpose, so it needs its own tensor arithmetic |
| `CombFilter` | no | mains interference on raw EMG is an acquisition problem, not a model-side one |
| `LmsFilter`, `AdaptiveLineCanceller` | no | data-dependent per-sample branches, and the learned weights are state, not parameters |
| `Polynomial`, `TransferFunction`, `FrequencyResponse`, designers | no | complex-valued analysis, or design in double |
| `Biquad::getResponseAt`, `SosFilter::getResponseAt`, `SosFilter::toTransferFunction` | not declared | a per-channel design has no single response; analyse the double design with `responseAtHz` |

`testTensor` asserts every exclusion with a negative concept.

Designers stay in double. A gradient with respect to a cutoff is out of scope; coefficients computed
in torch from a tensor cutoff can still be passed in, and the filter differentiates whatever it is
given.

## Parameters

`SosParameters<torch::Tensor>` holds `BiquadCoefficients<torch::Tensor>`: five tensors, undefined by
default, so a default constructor allocates nothing and chooses no dtype or device.
`convertParameters<T>(design, options = torch::kDouble)` makes them from a double design:

| `T` | result |
|---|---|
| `double` | the design, unchanged |
| `float` | one `static_cast<float>` per coefficient; bit-equal to `butterworthLowPass<float>` and `butterworthZeroLagLowPass<float>` over 9 designs, 105 coefficients |
| `torch::Tensor` | 0-d tensors made with `options`, at `kDouble` when `options` names no dtype; an integer dtype throws `convertParameters: options must name a floating-point dtype, got kLong` |

`options` is ignored at a floating `T`.

Coefficients of one design share one shape, dtype and device: those of section 0's `b0`. They may be
0-d, which applies one design to every element, or any one shape that broadcasts onto the sample
without growing it. Coefficients of shape `[muscles, 1]` over samples of shape `[muscles, trials]`
give one cutoff per muscle.

## The layout lock

The first `filter` after construction, `setParameters` or `resetState()` primes the filter with the
sample's shape, dtype and device. `resetState(steadyValue)` primes it with the seed's layout. A later
sample of another layout is refused with `std::invalid_argument` naming both, before anything changes:

```
SosFilter::filter: a sample of kDouble[3] on cpu after the filter was primed with kDouble[4] on cpu; resetState() first to change it
```

`resetState()` returns the filter to unprimed. A refused sample leaves the filter bit-equal to one
that never saw it.

At priming the coefficients must also broadcast onto the sample without growing it, and share its
dtype and device:

```
SosFilter::filter: coefficients of kDouble[2, 1] on cpu would grow a sample of kDouble[2] on cpu; they must broadcast onto it without growing it
SosFilter::filter: a sample of kFloat[2, 3] on cpu for coefficients of kDouble[2, 1] on cpu; the dtype and the device must be theirs
SosFilter::filter: the sample must be a defined floating-point tensor, got kLong[2, 3] on cpu
```

`resetState(steadyValue)` says `SosFilter::resetState:` in the same messages. Mixed dtypes are refused
because torch's type promotion would otherwise compute in the wrong precision without a word: a 0-d
`kDouble` coefficient times `kFloat` samples runs in float.

## Validation

`setParameters` validates every coefficient of every section before it stores anything, and names the
first offending element by its flat, row-major index:

| failure | message |
|---|---|
| undefined or not floating point | `SosFilter::setParameters: section 1 coefficient b1 must be a defined floating-point tensor, got undefined` (an integer one says `got kLong[] on cpu`) |
| another shape, dtype or device than section 0's `b0` | `... coefficient b0 must have the shape, dtype and device of section 0's b0, got kDouble[8] on cpu where b0 is kDouble[] on cpu` |
| not finite | `... coefficient a1 is not finite, got a1[3]=nan` |
| unstable | `... section 0 is unstable: the Jury condition \|a2\| < 1 and \|a1\| < 1 + a2 fails at element 2, got a1=..., a2=1.5` |

## Trainable coefficients

`convertParameters<torch::Tensor>(design, torch::TensorOptions(torch::kDouble).requires_grad(true))`
makes every coefficient a leaf that autograd tracks. Two caveats:

* **An optimiser step on leaf coefficients bypasses the stability check.** The check runs in
  `setParameters`, not in the sample loop. `isStable(filter.getParameters())` checks the stepped
  coefficients without touching the filter. Calling `setParameters` again re-validates everything,
  but it also resets the filter to rest and unprimed, as it does for any new design.
* **Coefficients computed from something trainable must be set again before every forward pass.**
  `backward()` frees their graph, so a second backward through the same coefficients fails.

## Series

A series is `std::vector<torch::Tensor>`, time-major, one tensor per tick. The signature is
`std::vector<T>` at both instantiations, so generic code calls `filtfilt(series)` at double or tensor
alike. The recursion is sequential, so a `[time, ...]` tensor would be sliced per tick anyway, and
writing outputs into a preallocated tensor would be an in-place write inside the graph. The
conversions are one call each way:

```cpp
std::vector<torch::Tensor> xs = record.unbind(0);   // [time, ...] -> time-major vector
torch::Tensor y = torch::stack(filter.filtfilt(xs));
```

## The contract at `torch::Tensor`

| guarantee | floating point | `torch::Tensor` |
|---|---|---|
| Set-up validates and throws `std::invalid_argument` naming the value | yes | yes, per element: the first offending flat index and its value; also refuses undefined, integer and mixed-layout coefficients |
| Sample loop `noexcept` | yes | **no**: `noexcept(std::floating_point<T>)`; torch errors propagate, and a sample of another layout is refused with `std::invalid_argument` |
| Sample loop allocation-free | yes | **no**: every op allocates its result |
| Non-finite input held, state untouched | per sample | **per element**; equal to independent double filters, bit for bit |
| `isLastInputFinite()` | the last sample | false if any element of the last sample was non-finite |
| Non-finite seed rests | yes | per element, with exact +0 |
| Matches scipy goldens | 1e-12 (`sosfilt`), 1e-10 (`sosfiltfilt`) | same tolerances, and equals the double path bit for bit (`kDouble`, CPU) |
| `getResponseAt`, `toTransferFunction` | yes | not declared; analyse the double design |
| One object per thread | yes | yes; torch's intra-op threads live inside a single call |
| Denormal guard (`ScopedDenormalsAreZero`) | per calling thread | the calling thread only; neither it nor torch's `setFlushDenormal` is known to reach torch's intra-op pool threads, and with `torch::set_num_threads(1)` the calling thread is the only one |

The sample loop is not `noexcept` at tensors because a torch op throws `c10::Error` or
`std::bad_alloc`, and a `noexcept` member that throws calls `std::terminate` in the middle of a
training run. At `double` the specifier is `true`, so every `static_assert` in
`test/testRealTimeSafety.cpp` stands.

The non-finite rule is elementwise. Healthy ticks take a fast path: one `isfinite`, one `all()` and
one `item<bool>()`, then the cascade, whose op sequence is exactly the double expression sequence. A
tick with any non-finite element replaces those inputs by 0 **before** any arithmetic, runs the
cascade, and commits states and output with `where(finite, new, old)`. The guard is on the argument
because for `y = b0 * x` the gradient `dy/db0 = x`; clearing a NaN after the fact leaves it NaN. With
five non-finite input samples the loss and every input and coefficient gradient are finite, and the
gradient at each held sample is exactly +0. Moving the guard to the result makes all ten coefficient
gradients NaN. `item()` reads the answer back from the device: cheap on the CPU, one stall per tick
on a GPU.

## Gradients

Back-propagation runs through time, through the state, by default: every path from an input to an
output at lag 1 or more runs through the state.

| call | effect |
|---|---|
| `setTruncateStateGradient(true)` | every committed state, a seeded one and the held output included, is detached; the returned `y` stays live, so `dy_n/dx_0` is 0 for `n >= 1` |
| `detachState()` | cuts the graph now |
| `resetState()` | sets undefined handles, so there is no graph |
| `resetState(steadyValue)` | **keeps the seed's graph** unless truncating |

`setTruncateStateGradient`, `getTruncateStateGradient` and `detachState` (and `Biquad::setState`
and `Biquad::detachState`) exist at `torch::Tensor` only, so the floating API stays identical.

**Between two backward passes on a continuing stream, cut the state.** Without truncation the state
carries the graph of every sample before it, and `backward()` frees that graph, so a second backward
through outputs that came after the first fails with "Trying to backward through the graph a second
time". The same state also saved the coefficients it was computed from, so after an optimiser step
on trainable coefficients a backward through it fails with "modified by an inplace operation". Call
`detachState()` after each backward, or after each step, or set `setTruncateStateGradient(true)`.
`resetState()`, which starts a new stream, cuts it too.

The seed keeps its gradient on purpose. `filtfilt` seeds each pass from the first sample of the
padded signal, which is a function of the samples, and detaching it makes the gradient wrong within a
transient of both ends: on the test design it moves `dL/dx_15` through `filtfilt` from -25.75 to
-0.075. A caller that wants detach-on-reset passes `x0.detach()`.

`filtfilt` ignores `setTruncateStateGradient`. It runs on a scratch copy that never truncates, so a
streaming filter that truncates can be reused for a zero-lag pass and the gradient through that pass
is the whole one.

Measured:

| quantity | agreement |
|---|---|
| `dy_n/dx_0` against scipy's impulse response, 15 cascades x 128 lags | 1.6e-14 |
| sample gradients, causal and through `filtfilt`, against the exact gradient (`L` at a unit impulse, computed with `SosFilter<long double>`) | 1.4e-14 of max(1, \|dL/dx\|) |
| `b0` and `a1` of section 0 against central differences | 2.3e-8 and 6.4e-9 relative |

A central difference is itself limited by the recursion amplifying rounding through its poles; the
exact gradient above is the reference to judge the sample gradients by.

## Copies are snapshots

Nothing writes a tensor in place: state advances by replacing handles, which is what autograd needs,
because an in-place write to a tensor saved for backward is an error. So a copy of a filter is a
snapshot. `filtfilt` relies on it for its scratch copy, and so does the pattern of filtering a copy
and assigning it back on commit.

The snapshot is of the **state**. The coefficients of a copy are the same tensors as the original's,
handles to one storage, as they are the same tensors the filter was constructed from: that sharing
is what lets an optimiser train them. So an optimiser step, or any other in-place write to the
coefficients, changes the original and every copy together. For a copy with coefficients of its own,
construct a new filter from parameters whose tensors you have cloned.

The rule binds the caller too. The state accessors (`getState1()`, `getState2()`) return the state
tensors themselves, so an in-place write to one, `zero_()` for instance, alters the filter. The tensor `filter` returns is the held output itself, the same
tensor, and under truncation a detached view of the same storage; so is the last one `pass` returns.
Writing to it in place, `e.clamp_(0, 1)` for instance, changes what the next non-finite sample
returns. Clone it first, or use the out-of-place `torch::clamp`.

## Parity, and its scope

At `kDouble` on the CPU the tensor path equals the double path element by element, bit for bit,
because each tensor op rounds once and in the same order as the scalar expression. One exception:
`filtfilt` at its default pad length on a per-channel design whose channels disagree on which
sections are first order pads every channel by the longest default (an order-1 channel stacked with
an order-2 one gets 9 samples, not its own 6), so that channel differs from its own
`SosFilter<double>::filtfilt`; pass `padLength` explicitly and they agree. `testTensor` counts
mismatches with `memcmp`:

| check | mismatches |
|---|---|
| `filter`, `process`, `pass(Zero)`, `pass(SteadyState)` on a `[4, 3]` batch against 12 `SosFilter<double>` over the 15 golden cascades (about 47000 elements each) | 0 |
| per-channel `[2, 1]` coefficients; the steady state; the per-element non-finite hold | 0 |
| `kFloat` against `SosFilter<float>` (23040 elements) | 0 |
| `Biquad` | 0 |
| `filtfilt` under all four pad modes (10752 samples) | 0 |

Against scipy, the worst error is 0 for `sosfilt` over 45 cascade-signal pairs and 5.2e-13 relative
for `sosfiltfilt` over 42 pairs.

Parity is a statement about one libtorch build, CPU, `kDouble` and `kFloat`. CI pins `torch==2.7.0`
for that reason. Other dtypes and devices are accepted as one consistent set per filter, but GPU is
not tested. The tensor test files compile with `-ffp-contract=off` on GCC and Clang: the double
reference is compiled in the same file, and on a target with fused multiply-add (aarch64,
`-march=native`) contraction would move its last bit away from torch, which never fuses. The result
would be a parity failure, not a wrong filter. Code of your own that relies on the parity needs the
same flag ([real-time.md](real-time.md#reproducing-the-same-bits)). For the same reason the tensor code does not fuse ops
(`addcmul` and the like), and spells `1.0 + a1` where the floating code spells `T{ 1 } + a1`: the
former is bit-equal at tensors and would promote `float` to double.

## Cost

GCC 11.4, libtorch 2.7.0+cpu, one torch thread, an order-4 design of 2 sections on an `[8]` `kDouble`
sample, the shipped code including the non-finite check:

| case | per tick |
|---|---|
| no autograd | about 18 us |
| a tick with a non-finite element (the guarded path) | about 25 us |
| autograd recording, including the accumulation of a running loss | about 32-36 us |

Backward over 2000 ticks takes about 120 ms. Graph memory grows with the number of ticks, by about 9
nodes per section per tick. For comparison, an order-4 `SosFilter<double>` takes 5.64 ns per sample under GCC
([benchmarks.md](benchmarks.md)), so eight of them take about 45 ns where the `[8]` tensor takes
18 us: a tensor filter is for batches inside a graph, not for a control loop, as
[real-time.md](real-time.md) says.
