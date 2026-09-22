# Benchmarks

`benchmark/benchmarkFilter.cpp` times the library's sample loops against the pre-1.0 implementation,
which is vendored verbatim under `benchmark/legacy/` and compiled into the same binary. It is off by
default and is not a CTest test:

```sh
cmake -S . -B build -DFILTER_BUILD_BENCHMARKS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --target benchmarkFilter
```

The executable is `build/benchmark/benchmarkFilter` under a single-configuration generator (Ninja,
Makefiles) and `build/benchmark/Release/benchmarkFilter.exe` under a multi-configuration one (Visual
Studio, Xcode), which ignores `CMAKE_BUILD_TYPE` and takes `--config` instead. A full run is about
80 seconds.

The numbers below were taken with the process pinned to one performance core and raised to high
priority, which none of the above does. On Windows that is:

```powershell
$p = Start-Process build\benchmark\benchmarkFilter.exe -PassThru -RedirectStandardOutput run.txt
$p.ProcessorAffinity = 1; $p.PriorityClass = 'High'; $p.WaitForExit()
```

and on Linux `taskset -c 0 build/benchmark/benchmarkFilter`. Without it the same case landed on a
performance core in one run and an efficiency core in the next, and the table moved by a factor of
two.

A timing number depends on what else the machine is doing, so nothing here gates a build. The
regression gates that hold under any load are in `test/testRealTimeSafety.cpp`: zero allocations
across 100000 calls of the hot methods, and the `sizeof` and `noexcept` static asserts.

## Method

* One call is a whole pass over a pre-generated 16384-sample buffer, so the clock is read once per
  pass and not once per sample. The same buffers are handed to every case, so two variants of the
  same filter read the same bytes and the difference between them is arithmetic, not memory traffic.
  128 kB sits in L2 and not in L1, which is the honest middle: a buffer small enough to stay in L1
  would report a filter's arithmetic as free, and one large enough to stream from memory would
  report every filter as equally slow.
* A repetition repeats that call until at least 200 ms have gone by. Eleven repetitions, and the
  smallest is reported. Each repetition is itself a mean over the roughly 1400 passes that fill its
  window, so the reported figure is the mean of the least disturbed window and not a floor on the
  cost: on a machine that is busy for the whole session every window carries some interference and
  so does this number. That is why the table prints two runs and their spread, and why nothing
  smaller than the spread is read as a result below.
* Every result is handed to `consume()`, which is defined in a translation unit of its own and
  stores into a global `std::atomic<double>`. The compiler translating a case sees only the
  declaration, so it cannot prove the call has no effect; the one that sees the body cannot drop a
  store to an object with external linkage. **That this is enough is measured, not asserted**: the
  first two rows of every run time the same pure body with its result consumed and with its result
  thrown away (see below).
* Paired rows do the same work. Old and new are the same design with the same coefficients wherever
  a pair is shown, and the timed bodies are the same arithmetic: the `SosFilterBank` body sums every
  channel of every frame because the `std::vector<SosFilter>` body it is printed beside sums every
  channel it filters, and `process` and `pass` read the same input vector. For the general-form rows
  the coefficients are bit-identical: `detail::legacyExpandedCascade(order, 6, 1000)` and the
  pre-1.0 `butter(order, 6, 1000)` agree in every bit of every coefficient at orders 2 and 6, and
  the two implementations' outputs then differ only by summation order (2.8e-14 at order 2, 7.7e-8
  at order 6, where the expanded sixth-order recursion is ill-conditioned; the 20-tap FIR agrees to
  4.4e-16).

## The machine, the build and how much to trust the numbers

| | |
|---|---|
| Date | 2026-09-22 |
| CPU | 12th Gen Intel Core i7-1265U, 10 cores / 12 threads, `MaxClockSpeed` 2700 MHz (a 15 W hybrid part: two performance cores and eight efficiency cores) |
| OS | Windows 11 Pro 10.0.26200 |
| Compiler | MSVC 19.44.35228 (`_MSC_FULL_VER` 194435228), Visual Studio 2022 Community 17.14 |
| Flags | `/O2 /Ob2 /DNDEBUG /EHsc /MD -std:c++20 /W4`, Ninja, `CMAKE_BUILD_TYPE=Release` |
| Process | pinned to logical processor 0 at high priority |

**The machine was shared with other builds throughout, and its load moved between about 20 % and
100 % of the twelve threads while these numbers were taken, so they are indicative and not a
specification.** Eight full runs were made; the two recorded here are the two least disturbed, and
both are printed so that the spread is visible per row rather than hidden in a single column. The
first fourteen rows of the two agree to 1-3 %; the tail rows, where the machine got busy again,
disagree by up to a factor of two and a half. So:

* **A ratio between two rows of the same run is worth reading. An absolute nanosecond figure is
  not**, beyond an order of magnitude.
* A row whose two runs differ by more than about 20 % carries no conclusion on its own, and the
  reading below says so where it matters.
* Figures are given to three significant figures. The harness prints more; the extra digits are an
  artefact of the printing and not of the measurement.
* Where the reading leans on an old/new ratio, it also quotes the range that ratio took over all
  eight runs, so it is clear which ratios are a result and which are a coin toss.

No GCC or clang-cl table is recorded. Both were built and run (GCC 11.4.0, `-O3 -DNDEBUG -Wall
-std=c++20`, Ubuntu 22.04 under WSL2; clang-cl 19.1.5 with the same MSVC flags), both compile the
benchmark with zero warnings, and the GCC build prints the same `sizeof` for all seventeen types.
Their timings
carried the virtual machine's or the session's scheduling as much as the filters, and a table of
that is not worth keeping.

## Harness control

The same pure sum of squares over the 16384-sample buffer, timed twice: once with the result handed
to the sink, once with it thrown away. Best of two runs on each compiler, ns per sample.

| compiler | result consumed | result unused |
|---|---:|---:|
| MSVC 19.44 | 0.634 | 0.001 |
| clang-cl 19.1.5 | 0.881 | 0.002 |
| GCC 11.4.0 | 0.670 | 0.001 |

Four to seven hundred times, on all three. That is the pass being deleted outright, not run faster,
so the sink is what keeps every other row in this page from being a measurement of nothing. The two
rows are printed at the top of every run.

## Per-sample cost

| case | run 1 | run 2 | spread | old / new |
|---|---:|---:|---:|---:|
| `Biquad::filter` | 5.42 | 5.59 | 3 % | |
| `SosFilter::filter`, order 2 | 5.54 | 5.66 | 2 % | |
| `SosFilter::filter`, order 4 | 5.60 | 5.75 | 3 % | |
| `SosFilter::filter`, order 6 | 5.87 | 6.02 | 3 % | |
| `SosFilter::process` into the caller's buffer, 4096 samples | 5.64 | 5.78 | 2 % | |
| `SosFilter::pass`, returns a vector, 4096 samples | 5.71 | 5.83 | 2 % | |
| `DirectFormFilter::filter`, 2nd-order Butterworth | 4.79 | 4.91 | 3 % | |
| &nbsp;&nbsp;pre-1.0 `Filter::filter`, 2nd-order Butterworth | 26.7 | 26.9 | 1 % | **5.6x, 5.5x** |
| `DirectFormFilter::filter`, 6th-order expanded | 5.77 | 5.89 | 2 % | |
| &nbsp;&nbsp;pre-1.0 `Filter::filter`, 6th-order expanded | 53.9 | 54.8 | 2 % | **9.3x, 9.3x** |
| `DirectFormFilter::filter`, 20-tap FIR | 15.1 | 15.4 | 2 % | |
| &nbsp;&nbsp;pre-1.0 `Filter::filter`, 20-tap FIR | 78.3 | 79.0 | 1 % | **5.2x, 5.1x** |
| `StateSpaceFilter::filter`, constant dt | 9.15 | 11.6 | 27 % | |
| &nbsp;&nbsp;pre-1.0 `StateSpaceFilter::filter`, constant dt | 12.0 | 13.5 | 12 % | 1.3x, 1.2x |
| `StateSpaceFilter::filter`, 1 % jittered dt | 17.6 | 21.3 | 21 % | |
| &nbsp;&nbsp;pre-1.0 `StateSpaceFilter::filter`, 1 % jittered dt | 12.5 | 12.5 | 0 % | **0.71x, 0.59x** |
| `StateSpaceFilter::filter`, 1 % jittered dt, `prewarp = false` | 23.0 | 11.4 | 101 % | |
| `StateSpaceFilter::filterTimeStep`, constant dt | 19.4 | 7.94 | 145 % | |
| `CombFilter::filter`, 50 Hz notch at 2 kHz | 8.15 | 3.17 | 157 % | |
| `LmsFilter::filter`, 32 taps, NLMS | 52.8 | 56.7 | 7 % | |
| `AdaptiveLineCanceller::filter`, 3 harmonics | 124 | 115 | 8 % | |

## Multi-channel, per channel-sample

Every row filters the same 16384 samples: the frame count falls as the channel count rises. Order 4,
6 Hz at 1 kHz. Both bodies do one add per channel-sample.

| channels | bank, run 1 | bank, run 2 | `vector<SosFilter>`, run 1 | run 2 | bank / vector |
|---:|---:|---:|---:|---:|---:|
| 1 | 10.3 | 11.2 | 5.64 | 5.93 | 1.8x, 1.9x |
| 16 | 5.10 | 7.42 | 5.46 | 8.10 | 0.93x, 0.92x |
| 64 | 5.25 | 11.6 | 4.78 | 7.71 | 1.1x, 1.5x |
| 256 | 5.48 | 6.63 | 4.73 | 8.02 | 1.2x, 0.83x |

## Frequency response, per evaluation, degree 6

| case | run 1 | run 2 | spread | old / new |
|---|---:|---:|---:|---:|
| `TransferFunction::getResponseAt` | 109 | 93.3 | 17 % | |
| `TransferFunction::getGainAt` | 166 | 85.7 | 94 % | |
| &nbsp;&nbsp;pre-1.0 `TransferFunction::getGainAt` | 1990 | 2280 | 14 % | **12x, 27x** |

## sizeof

Printed by the same binary, because a size can differ between compilers and between `/MD` and `/MT`,
and a size quoted from a different build is a size for a different program. The GCC 11.4 build gives
the same number for every one of these.

| type | bytes |
|---|---:|
| `BiquadCoefficients<double>` | 40 |
| `Biquad<double>` | 56 |
| `Biquad<float>` | 28 |
| `SosParameters<double>` | 32 |
| `SosFilter<double>` | 72 |
| `SosFilterBank<double>` | 136 |
| `DirectFormFilter<double>` | 240 |
| `StateSpaceFilter<double>` | 144 |
| `CombFilter<double>` | 144 |
| `LmsFilter<double>` | 168 |
| `AdaptiveLineCanceller<double>` | 144 |
| `Polynomial<double>` | 40 |
| `TransferFunction<double>` | 152 |
| pre-1.0 `Filter<double>` | 160 |
| pre-1.0 `StateSpaceFilter<double>` | 32 |
| pre-1.0 `Polynomial<double>` | 40 |
| pre-1.0 `TransferFunction<double>` | 88 |

The three `sizeof` figures that matter are not the largest. `Biquad<double>` is 56 bytes with no
padding and is trivially copyable, so 256 channels of order-4 state is 28 kB of contiguous bytes.
`DirectFormFilter<double>` is 240 bytes because it carries the `TransferFunction` it was built from,
so that it can still be printed and read back; counting that, one object owns **seven** heap blocks
-- four inside the transfer function, three for the hot path -- against the pre-1.0 filter's four. All
seven are allocated once at set-up and the sample loop touches only the last three, which is the
part that matters, but the object is not small and a per-channel array of them is not a compact
layout. `SosFilter` is the one to reach for when there are many channels. pre-1.0
`StateSpaceFilter<double>` is 32 bytes against the new one's 144: the difference is the `Parameters`
struct and the cached coefficients, and the cache is what the constant-dt row above buys with it.

## What the numbers say

**The general filter is five to nine times faster, and that was a by-product.** The DF2T rewrite was
required for correctness -- the pre-1.0 recursion ran real data through `std::complex` arithmetic,
with eight 64-bit modulos and thirteen `at()` bounds checks per sample at order 2, and four
scattered heap blocks per object. Removing all of that gives 5.6x and 5.5x at order 2, 9.3x twice at
order 6 and 5.2x and 5.1x on a 20-tap FIR, on bit-identical coefficients, from the six best-agreeing
rows on the page (1-3 % between the two runs). Over all eight runs the three ratios stayed in
4.1-7.4, 4.7-10.6 and 3.6-5.2: the gap moves about, but it never came close to closing, and it is
the largest reliable one here.

**A cascade costs little more than its first section.** Orders 2, 4 and 6 are 5.54, 5.60 and 5.87 ns
in run 1 and 5.66, 5.75 and 6.02 in run 2 -- two more sections for about 0.35 ns, or 0.17 ns a
section, while a standalone `Biquad::filter` is 5.42. Both runs agree to 3 %, so this one is a
result. It is the shape to expect: a section's per-sample cost is the latency of its own feedback, a
multiply and two adds that cannot start until the previous sample's output exists, and sections
working on *different* samples overlap in the core's reorder window, so adding a section adds
instructions rather than latency. What that supports: a 6th-order Butterworth on 100 channels at
2 kHz is about 1.2 ms of CPU per second of data, or 0.12 % of one core.

**`SosFilter::filter` costs what a bare `Biquad::filter` costs** for a single section (5.54 against
5.42, and 5.66 against 5.59). The ratio was between 0.84 and 1.22 across all eight runs, i.e. the
two are the same within noise everywhere. The non-finite guard, the stored last output and the loop
over a heap vector of sections are not free in principle, but they do not show up here at all: they
fit in the slack of a loop whose critical path is the feedback.

**The block API is not about speed at this block size.** `process` into the caller's buffer and
`pass` returning a vector came out 5.64 against 5.71 and 5.78 against 5.83 -- about 1 %, inside the
2 % spread of both rows. `process` was the cheaper of the two in seven of the eight runs, by between
1 % and 81 %, and in the eighth `pass` was ahead by 0.4 %; no margin was ever larger than that run's
noise. One allocation and one free amortised over 4096
samples is a fraction of a nanosecond per sample, which this machine cannot see. `process` exists
because it does not reset, is in-place safe and allocates nothing at all -- which is what
`testRealTimeSafety` asserts and what a real-time thread needs -- not because it is faster here. At a
64-sample block the allocation would be sixty-four times more visible.

**`SosFilterBank` costs about twice a vector of filters at one channel and ties with it above that.**
1.8x and 1.9x at one channel, and it was worse there in all eight runs (1.2x to 2.3x). Above one
channel nothing separates them: the bank is slightly ahead at 16 channels in both runs (0.93x and
0.92x) by far less than the 45 % that row moved between the runs, and at 64 and 256 the two swap
places (1.1x and 1.2x in run 1, 1.5x and 0.83x in run 2). The structure-of-arrays state is
8 kB at 256 channels and the vector-of-filters layout is about 28 kB plus the objects, and both stay
in cache, so the layout the bank exists for has nothing to win yet. The bank's per-frame overhead is
real and is what the one-channel row shows: use it for a frame of many channels, not as a wrapper
around one. Where it should start to pay is channel counts and section counts whose state no longer
fits in L2, which is not measured here.

**The state-space filter did not get measurably faster on a steady clock, and is clearly slower on a
jittered one.** With a constant step the coefficient cache fires and nothing is recomputed; the
recorded runs put it 1.3x and 1.2x ahead of pre-1.0, which had seven divisions per sample (six by
the shared denominator, one by the step), but across the eight runs that ratio wandered between 0.81
and 1.40 -- it spans 1.0, so the steady-clock advantage is not established by these measurements,
whatever the division count suggests. With the step wandering by 1 % it is the other way and it is
not noise: 0.71x and 0.59x recorded, and between 0.32x and 0.71x in every one of the eight runs, so
the new filter costs 1.4 to 3 times the old one on irregular timestamps.

Where that goes is the tangent, not the coefficient recompute. In run 2, turning pre-warping off
brought the jittered row from 21.3 ns to 11.4, level with that run's constant-step row of 11.6: the
cache still missed on every sample and the coefficients were still rebuilt, and it cost nothing
measurable, while the `std::tan` cost 9.9 ns. Run 1's `prewarp = false` row came out at 23.0 ns,
above its own pre-warping-on row of 17.6, which cannot be the filter and is the machine; nothing is
read from it. This is the honest trade: the tangent is what puts the -3 dB point at the cutoff that
was asked for instead of 0.45 times it, and a caller filtering genuinely irregular timestamps who
does not need that accuracy can set `Parameters::prewarp = false`. Callers with a regular clock
should prefer `filterTimeStep`, which hands the recursion the same step by construction; it was the
cheaper of the two entry points in six of the eight runs, by 7.94 against 11.6 ns in the recorded
run 2, but its two recorded values are 145 % apart and it deserves a measurement on a quiet machine
before anyone counts on a number.

**The adaptive filters are the expensive ones, as designed.** `LmsFilter` at 32 taps is 52.8 and
56.7 ns, about 1.7 ns per tap for two passes over the window, and `AdaptiveLineCanceller` with three
harmonics is 124 and 115 ns, which is six `std::sin`/`std::cos` calls and very little else -- the
header records a recursive resonator as the rejected alternative, and 120 ns at 2 kHz is 0.024 % of
one core, so it stays rejected. Both rows agree to under 10 % between the runs. `CombFilter` is the
cheapest filter in the library, but its two runs are 8.15 and 3.17 ns, so only the ordering is worth
anything here.

**Evaluating a response is more than ten times faster, and it used to be the slowest thing here.**
`getGainAt` on a degree-6 transfer function was about 2000 ns and is between 86 and 166; the ratio
is 12.0x in one recorded run and 26.6x in the other, and it stayed between 12.0x and 27.3x across
all eight. The
pre-1.0 version called `std::pow(z, i)` once per coefficient, so fourteen times per evaluation for a
degree-6 transfer function; Horner in `z^-1` replaces those with twelve complex multiply-adds. The
`getResponseAt` and `getGainAt` rows did not separate -- 109 against 166 in one run and 93.3 against
85.7 in the other -- so the `std::abs` and `std::log10` that stand between them are below what this
machine could resolve. The reason the response is public is an interface one rather than a measured
one: a caller who wants both the gain and the phase evaluates once and keeps the complex number, and
`getBode` does exactly that, once per point where it used to do it twice.

## Not measured here

Allocation counts, operation counts per sample and `noexcept` are load-independent and belong in the
test suite, not on this page; `test/testRealTimeSafety.cpp` owns them. Compile time is not measured,
so the `-ftime-trace` cost of including the headers is not recorded. `Polynomial::solveFor` is timed
only through the pre-1.0 `getGainAt` row and not on its own at any degree. Nothing here is measured
in `float`, and nothing here is measured with a working set larger than L2, which is precisely where
the multi-channel bank is expected to start winning.
