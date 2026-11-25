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
  cost. The whole binary was then run three times per compiler; the tables print the smallest of the
  three and the spread across them, and nothing smaller than a row's spread is read as a result
  below.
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
| Date | 2026-09-23 |
| CPU | 12th Gen Intel Core i7-1265U, 10 cores / 12 threads, `MaxClockSpeed` 2700 MHz (a 15 W hybrid part: two performance cores and eight efficiency cores) |
| OS | Windows 11 Pro 10.0.26200 |
| MSVC | 19.44.35228 (`_MSC_FULL_VER` 194435228), Visual Studio 2022 Community 17.14, `/O2 /Ob2 /DNDEBUG /EHsc /MD -std:c++20 /W4`, Ninja, `CMAKE_BUILD_TYPE=Release` |
| GCC | 11.4.0, `-O2 -DNDEBUG -Wall -std=c++20`, Unix Makefiles, `CMAKE_BUILD_TYPE=Release`, Ubuntu 22.04 under WSL2 |
| Process | pinned to logical processor 0 at high priority; `taskset -c 0` under WSL2 |

**The machine was idle: nothing else was building or running, `LoadPercentage` was 15 % before the
session and 10 % after it, no compiler or linker process was alive at either end, and the WSL2
one-minute load average was 0.26 before the first Linux run and 1.00 after the third, which is the
benchmark's own single thread.** Three full runs were made per compiler, back to back.

Both compilers build the benchmark with zero warnings, and both print the same `sizeof` for all
seventeen types. clang-cl is not in this measurement.

* **Every MSVC row moved by 12 % or less across the three runs, and every GCC row but one moved by
  19 % or less** (the exception is the 16-channel bank row, 39 %). The median spread is 9 % on MSVC
  and 3 % on GCC, so the GCC column is the one that resolves small differences and the MSVC column
  is the one that says what the library costs on the platform it is mostly built for.
* **A ratio between two rows of the same run is worth reading. An absolute nanosecond figure is
  not**, beyond an order of magnitude -- and the two compilers disagree by up to a factor of 1.7 on
  the same row, which is a further reason not to quote one.
* Figures are given to three significant figures. The harness prints more; the extra digits are an
  artefact of the printing and not of the measurement.
* Where the reading leans on an old/new ratio, it also quotes the range that ratio took over all six
  runs.

Three statements from the previous, loaded-machine recording do not survive: the state-space
filter's steady-clock advantage, which was called unestablished, is now 1.08x to 1.37x in every one
of the six runs; `filterTimeStep`, whose two recorded values were 145 % apart, is the cheaper entry
point in all six; and `getResponseAt` and `getGainAt`, which were said not to separate, are 18 to
25 ns apart, many times either row's spread. The previous tail rows -- the comb, the adaptive
filters and the response rows -- were up to two and a half times slower than they are here even at
their own recorded best, which is what their spreads of 94 % to 157 % were warning about. In the
other direction the head rows are about 6 % to 12 % slower here than the figures recorded under
load, so the idle session is not uniformly faster; what it is, is internally consistent.

## Harness control

The same pure sum of squares over the 16384-sample buffer, timed twice: once with the result handed
to the sink, once with it thrown away. Best of three runs on each compiler, ns per sample.

| compiler | result consumed | result unused |
|---|---:|---:|
| MSVC 19.44 | 0.632 | 0.001 |
| GCC 11.4.0 | 0.643 | 0.001 |

The consumed row is the steadiest thing the binary prints: it agreed to 0.2 % across the three MSVC
runs and to 0.3 % across the three GCC ones. The unused row is at the printing resolution, so the
ratio between them is only known to be at least six hundred -- which is the pass being deleted
outright, not run faster. The sink is what keeps every other row on this page from being a
measurement of nothing, and the two rows are printed at the top of every run.

## Per-sample cost

Best of three runs; spread is the range across the three, relative to the smallest.

| case | MSVC | spread | GCC | spread | old / new |
|---|---:|---:|---:|---:|---:|
| `Biquad::filter` | 6.03 | 6 % | 3.57 | 1 % | |
| `SosFilter::filter`, order 2 | 6.06 | 8 % | 5.49 | 3 % | |
| `SosFilter::filter`, order 4 | 6.08 | 10 % | 5.64 | 2 % | |
| `SosFilter::filter`, order 6 | 6.35 | 10 % | 5.99 | <1 % | |
| `SosFilter::process` into the caller's buffer, 4096 samples | 5.99 | 11 % | 5.74 | 3 % | |
| `SosFilter::pass`, returns a vector, 4096 samples | 6.04 | 11 % | 5.77 | <1 % | |
| `DirectFormFilter::filter`, 2nd-order Butterworth | 5.11 | 10 % | 4.81 | <1 % | |
| &nbsp;&nbsp;pre-1.0 `Filter::filter`, 2nd-order Butterworth | 28.5 | 11 % | 22.5 | 1 % | **5.6x, 4.7x** |
| `DirectFormFilter::filter`, 6th-order expanded | 6.26 | 9 % | 4.86 | <1 % | |
| &nbsp;&nbsp;pre-1.0 `Filter::filter`, 6th-order expanded | 60.1 | 6 % | 48.9 | 8 % | **9.6x, 10.1x** |
| `DirectFormFilter::filter`, 20-tap FIR | 16.6 | 7 % | 12.8 | 2 % | |
| &nbsp;&nbsp;pre-1.0 `Filter::filter`, 20-tap FIR | 86.0 | 6 % | 71.1 | <1 % | **5.2x, 5.5x** |
| `StateSpaceFilter::filter`, constant dt | 10.0 | 9 % | 6.95 | 5 % | |
| &nbsp;&nbsp;pre-1.0 `StateSpaceFilter::filter`, constant dt | 13.1 | 8 % | 7.85 | 14 % | 1.3x, 1.1x |
| `StateSpaceFilter::filter`, 1 % jittered dt | 19.2 | 7 % | 15.9 | 19 % | |
| &nbsp;&nbsp;pre-1.0 `StateSpaceFilter::filter`, 1 % jittered dt | 13.2 | 10 % | 7.96 | 5 % | **0.69x, 0.50x** |
| `StateSpaceFilter::filter`, 1 % jittered dt, `prewarp = false` | 11.6 | 9 % | 10.0 | 10 % | |
| `StateSpaceFilter::filterTimeStep`, constant dt | 6.83 | 11 % | 5.25 | 1 % | |
| `CombFilter::filter`, 50 Hz notch at 2 kHz | 2.68 | 10 % | 1.60 | 2 % | |
| `LmsFilter::filter`, 32 taps, NLMS | 43.3 | 9 % | 37.2 | <1 % | |
| `AdaptiveLineCanceller::filter`, 3 harmonics | 48.6 | 9 % | 46.6 | 1 % | |

## Multi-channel, per channel-sample

Every row filters the same 16384 samples: the frame count falls as the channel count rises. Order 4,
6 Hz at 1 kHz. Both bodies do one add per channel-sample.

| channels | MSVC bank | `vector<SosFilter>` | bank / vector | GCC bank | `vector<SosFilter>` | bank / vector |
|---:|---:|---:|---:|---:|---:|---:|
| 1 | 10.9 | 6.03 | 1.8x | 7.16 | 5.65 | 1.3x |
| 16 | 5.53 | 6.00 | 0.92x | 4.43 | 3.10 | 1.4x |
| 64 | 5.88 | 5.24 | 1.1x | 4.50 | 3.03 | 1.5x |
| 256 | 5.50 | 5.17 | 1.1x | 4.84 | 4.58 | 1.1x |

Spreads across the three runs are 3 % to 12 % on the MSVC columns and 2 % to 17 % on the GCC ones,
except for the 16-channel GCC bank row, which moved by 39 % and is the least trustworthy number on
this page.

## Frequency response, per evaluation, degree 6

| case | MSVC | spread | GCC | spread | old / new |
|---|---:|---:|---:|---:|---:|
| `TransferFunction::getResponseAt` | 45.1 | 8 % | 44.2 | <1 % | |
| `TransferFunction::getGainAt` | 63.5 | 9 % | 68.9 | 5 % | |
| &nbsp;&nbsp;pre-1.0 `TransferFunction::getGainAt` | 1070 | 9 % | 2850 | 8 % | **16.8x, 41.4x** |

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
| `SosFilterBank<double>` | 128 |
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

**The general filter is five to ten times faster, and that was a by-product.** The DF2T rewrite was
required for correctness -- the pre-1.0 recursion ran real data through `std::complex` arithmetic,
with eight 64-bit modulos and thirteen `at()` bounds checks per sample at order 2, and four
scattered heap blocks per object. Removing all of that gives 5.6x and 4.7x at order 2, 9.6x and
10.1x at order 6 and 5.2x and 5.5x on a 20-tap FIR, on bit-identical coefficients. Over the six runs
the three ratios stayed in 4.6-5.7, 9.3-10.8 and 4.8-5.5, so all three are results and not coin
tosses. This is the largest reliable gap on the page.

**A cascade costs little more than its first section.** Orders 2, 4 and 6 are 6.06, 6.08 and 6.35 ns
under MSVC and 5.49, 5.64 and 5.99 under GCC -- two more sections for 0.29 ns and 0.50 ns, or 0.15
and 0.25 ns a section. Under MSVC that increment is inside the rows' own 8-10 % spread and could be
nothing; under GCC, where those rows moved by 0.3-3 %, it is resolved and real. It is the shape to
expect: a section's per-sample cost is the latency of its own feedback, a multiply and two adds that
cannot start until the previous sample's output exists, and sections working on *different* samples
overlap in the core's reorder window, so adding a section adds instructions rather than latency.
What that supports: a 6th-order Butterworth on 100 channels at 2 kHz is about 1.3 ms of CPU per
second of data, or 0.13 % of one core.

**`SosFilter::filter` costs what a bare `Biquad::filter` costs under MSVC, and half as much again
under GCC.** 6.06 against 6.03 on MSVC is 0.4 %, inside both rows' spread, so the non-finite guard,
the stored last output and the loop over a heap vector of sections do not show up there at all. On
GCC they do: 5.49 against 3.57 is 1.54x, against spreads of 1 % and 3 %, so the wrapper costs about
1.9 ns a sample on that compiler. A caller filtering one fixed second-order section on a hot path
and building with GCC has something to gain from `Biquad` directly; a caller on MSVC has not.

**The block API is not about speed at this block size.** `process` into the caller's buffer and
`pass` returning a vector came out 5.99 against 6.04 on MSVC and 5.74 against 5.77 on GCC -- under
1 % either way, inside every one of those rows' spreads. `process` was the cheaper of the two in
three of the six runs and `pass` in the other three, never by more than 2.3 %. One allocation and
one free amortised over 4096 samples is a fraction of a nanosecond per sample, which neither
compiler's build can see here. `process` exists because it does not reset, is in-place safe and
allocates nothing at all -- which is what `testRealTimeSafety` asserts and what a real-time thread
needs -- not because it is faster. At a 64-sample block the allocation would be sixty-four times
more visible.

**`SosFilterBank` never wins at these channel counts, and costs most at one channel.** It is 1.8x a
vector of filters at one channel under MSVC and 1.3x under GCC, which is its per-frame overhead
divided by a single channel and is the clearest thing the section says: use it for a frame of many
channels, not as a wrapper around one. Above one channel MSVC has the two close: the bank is 8 %
ahead at 16 channels, 12 % behind at 64 -- steady at 1.11x, 1.11x and 1.12x in the three runs -- and
level at 256, where the ratio wandered between 1.03x and 1.12x. GCC puts the vector of filters 1.5x
ahead at 64 channels, far outside those two rows' 2-3 % spreads, and 1.4x ahead at 16, where the
ratio was 1.43x, 1.44x and 1.91x and the bank row is the noisiest number on this page; the two are
level at 256. The structure-of-arrays state is 8 kB at 256 channels and the vector-of-filters
layout is about 28 kB plus the objects, and both stay in cache, so the layout the bank exists for
has nothing to win yet. Where it should start to pay is channel counts and section counts whose
state no longer fits in L2, which is not measured here.

**The state-space filter is faster on a steady clock and slower on a jittered one.** With a constant
step the coefficient cache fires and nothing is recomputed: 1.3x ahead of pre-1.0 under MSVC and
1.1x under GCC, and between 1.08x and 1.37x in every one of the six runs, so the advantage over a
pre-1.0 that did seven divisions per sample is now established rather than assumed. With the step
wandering by 1 % it is the other way and by more: 0.69x and 0.50x, and between 0.44x and 0.70x in
all six runs, so the new filter costs 1.4 to 2.3 times the old one on irregular timestamps.

Where that goes is mostly the tangent and not the coefficient recompute, and this now reproduces on
both compilers rather than in one run of two. Turning pre-warping off brings the jittered row from
19.2 ns to 11.6 under MSVC and from 15.9 to 10.0 under GCC, so `std::tan` is 7.6 and 5.8 ns of it.
What is left sits 1.6 ns (MSVC) and 3.1 ns (GCC) above the same compiler's constant-step row, and
that remainder is the cache missing on every sample and the coefficients being rebuilt: small, but
on GCC no longer zero. This is the honest trade: the tangent is what puts the -3 dB point at the
cutoff that was asked for instead of 0.45 times it, and a caller filtering genuinely irregular
timestamps who does not need that accuracy can set `Parameters::prewarp = false`. Callers with a
regular clock should prefer `filterTimeStep`, which hands the recursion the same step by
construction: 6.83 against 10.0 ns under MSVC and 5.25 against 6.95 under GCC, and cheaper in all
six runs, so the advice now rests on a measurement.

**The adaptive filters are the expensive ones, as designed.** `LmsFilter` at 32 taps is 43.3 ns
under MSVC and 37.2 under GCC, about 1.35 and 1.16 ns per tap for two passes over the window, and
`AdaptiveLineCanceller` with three harmonics is 48.6 and 46.6 ns, which is six `std::sin`/`std::cos`
calls and very little else -- the header records a recursive resonator as the rejected alternative,
and 49 ns at 2 kHz is 0.01 % of one core, so it stays rejected. `CombFilter` is the cheapest filter
in the library at 2.68 and 1.60 ns, and on a quiet machine that is a number and not just an
ordering.

**Evaluating a response is seventeen to forty times faster, and it used to be the slowest thing
here.** `getGainAt` on a degree-6 transfer function was 1070 ns under MSVC and 2850 under GCC, and
is now 63.5 and 68.9. The pre-1.0 version called `std::pow(z, i)` once per coefficient, so fourteen
times per evaluation for a degree-6 transfer function; Horner in `z^-1` replaces those with twelve
complex multiply-adds. The ratio is 16.8x on MSVC and 41.4x on GCC, and 16.1x to 44.2x across the
six runs: the spread between compilers is not the new code, whose two figures are within 9 % of each
other, but `std::pow`, which the two libraries implement at very different speeds. The two new rows
do separate, which the loaded machine could not show: `getResponseAt` is 45.1 against `getGainAt`'s
63.5 on MSVC and 44.2 against 68.9 on GCC, gaps of 18 and 25 ns against spreads of at most 9 %, so
the `std::abs` and the `std::log10` that stand between them cost about 20 ns -- a third of the whole
evaluation. That is one more reason the response is public: a caller who wants both the gain and the
phase evaluates once and keeps the complex number, and `getBode` does exactly that, once per point
where it used to do it twice.

## Not measured here

Allocation counts, operation counts per sample and `noexcept` are load-independent and belong in the
test suite, not on this page; `test/testRealTimeSafety.cpp` owns them. Compile time is not measured,
so the `-ftime-trace` cost of including the headers is not recorded. `Polynomial::solveFor` is timed
only through the pre-1.0 `getGainAt` row and not on its own at any degree. Nothing here is measured
in `float`, and nothing here is measured with a working set larger than L2, which is precisely where
the multi-channel bank is expected to start winning.
