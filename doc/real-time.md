# Real-time use

What you can call from a control thread, what you cannot, and what it costs.

## The split: set-up throws and allocates, the sample loop does neither

Every class in this library is in one of two phases at any moment.

**Set-up.** Constructors, `setParameters`, `setChannelCount`, `setTransferFunction`, `setWeights` and
every free design function validate their arguments and throw `std::invalid_argument` with a message
naming the offending value. They allocate. Call them while the stream is stopped, or before it starts.

**The sample loop.** `filter`, `filterTimeStep`, `process`, `processFrame`, `resetState` and every
observer are `noexcept` and allocate nothing at all. `test/testRealTimeSafety.cpp` asserts both, and
does it without a timer: the `noexcept` half is `static_assert`s on every one of those members for
every class — and, for the four `StateSpaceFilter` entry points that a `TimestampPolicy` can ask to
throw, `static_assert`s that they are *not* `noexcept`, so the one exception below is pinned down as
firmly as the rule — and the allocation half counts calls to a replacement `operator new` across
100 000 calls of each hot method. The suite's own negative control is `realTimeSafety.setupDoesAllocate`,
which asserts that set-up *does* allocate, so a dead counter fails rather than passing everything.

These allocate and are deliberately outside the contract, because each returns or fills a container:

| member | why |
|---|---|
| `SosFilter::pass`, `DirectFormFilter::pass`, `StateSpaceFilter::pass` | returns a new vector |
| `SosFilter::filtfilt` | pads, copies the sections and returns a new vector |
| `freqz` | fills three vectors |
| `TransferFunction::getBode` | fills three vectors |
| `SosFilter::toTransferFunction` | builds two polynomials |

`process(in, out)` is the streaming form of `pass`: it does not reset, it is correct when `out` and
`in` are the same memory, and it allocates nothing.

The one place a sample loop can throw is `StateSpaceFilter` under
`TimestampPolicy::Throw`, which is how a caller asks to be told about a timestamp that goes backwards
rather than have the filter recover from it. The default, `Reset`, cannot throw. The deprecated
`filter(value, time, cutoffHz)` is also outside the contract: it validates the cutoff on every call,
so it can throw from inside a loop, and it goes away with the overload in 2.0.

## Non-finite input

A NaN or an infinity in a recursive filter is permanent: it enters the state and every later output is
NaN, so one dropout from a sensor destroys the rest of a recording. Every filter class therefore tests
each input sample and, for a non-finite one, returns its last valid output and leaves its state
completely untouched. The samples after the bad one are exactly the samples they would have been had
it never been offered. `isLastInputFinite()` reports it.

Three things to know about that flag:

* It describes **the last sample offered** and nothing else. After a `process()` over a block that
  contained a dropout but ended on a good sample it is true again. A caller that has to know whether a
  whole block was clean tests the block, or drives the filter one sample at a time.
* `SosFilterBank` holds **per channel**: `isLastInputFinite(channel)`. A NaN on one electrode is that
  electrode's dropout and says nothing about its neighbours, so every other channel in the same frame
  is filtered normally.
* `LmsFilter` refuses the whole **pair**: if either the measurement or the reference is not finite the
  sample is dropped, the reference is not pushed into the window and the weights do not adapt. One bad
  sample in an adaptive filter is worse than in a fixed one, because it enters the weights and the
  weights never leave.

`Biquad`, the raw atom, deliberately does not check. The test is one comparison per sample against
five multiplies and four adds per section, and putting it there would pay for it once per section
instead of once per sample. Use `Biquad` directly only where the samples are known to be finite.

This is a hold, not an interpolation, and it is not a substitute for cleaning the data. What it buys
is that the damage is confined to the samples that were actually bad.

Two limits of the test:

* **It is on the input, not on the state.** A finite sample large enough to overflow inside the
  filter, a `FLT_MAX` "missing sample" sentinel into an `SosFilter<float>` for instance, leaves an
  infinity or a NaN in the state, every later output is NaN, and `isLastInputFinite()` stays true.
  Replace sentinels with NaN before filtering, or call `resetState()` when an output is not finite.
* **`filtfilt` on a recording that starts with a non-finite sample** begins its forward pass from
  rest instead of from the steady state, because there is no value to seed it with, so the start
  carries the full start-up transient. Trim a leading dropout first.

## `torch::Tensor` is not real-time

At `torch::Tensor` the sample loop is not `noexcept`, because torch ops throw, and it allocates, because
every op allocates its result. A tick of an order-4 design on an `[8]` `kDouble` sample costs about
18 us, where eight `SosFilter<double>` cost about 45 ns, and the non-finite check reads a value back
from the device on every tick. The tensor filters are for batches inside an autograd graph, not for a
control thread. Neither `ScopedDenormalsAreZero` nor torch's own `setFlushDenormal` is known to reach
torch's intra-op pool threads; with `torch::set_num_threads(1)` the calling thread is the only one.
[tensor.md](tensor.md) has the contract table and the measurements.

## Timestamps

`StateSpaceFilter` has two peer entry points. `filter(value, timeSeconds)` is handed an absolute
timestamp and works the step out; `filterTimeStep(value, dtSeconds)` is handed the step and adds it to
its own clock.

**Prefer `filterTimeStep`, or a time measured from the start of the stream.** A `double` holds about
2.4e-7 s of resolution near 1.8e9 s, which is where a Unix or ROS 2 clock sits, so a nominal 1 ms step
arrives quantised and the steps of a uniform stream differ from each other. The precision is already
gone in the caller's argument and nothing in this library can recover it. Measured at a 6 Hz cutoff
and 1 kHz on a signal of amplitude 1: the steps arrive up to 1.66e-7 s off, and the output ends up
1.45e-6 away from the same stream timed from zero — six good digits rather than the fifteen a double
carries. The same stream through `filterTimeStep` agrees with a relative clock to 1.1e-14.

A non-finite sample is held by both, and its time still counts. `filter` sees the gap in the next
timestamp; `filterTimeStep` adds the steps it held to the step of the next finite sample. The two
agree on a stream with dropouts, and the derivatives after a dropout are taken over the whole gap.

The awkward cases a real stream produces, and what happens:

| case | behaviour |
|---|---|
| first sample | becomes the state: output is the input, both derivatives zero |
| repeated timestamp | value and first derivative stay exactly where they were; the acceleration is read off the state equation and stays finite. The sample does become the previous raw input, so a repeat carrying a *different* value moves the sample after it |
| gap with `cutoffHz*dt >= 0.5` | with `prewarp` on (the default), reseeds from that sample, as from a first one, and `wasLastSampleSeeded()` reports it. With `prewarp` off the gap is filtered like any other step |
| timestamp strictly backwards, or not finite | follows `Parameters::outOfOrderTimestamps`: `Reset` (the default, and what pre-1.0 did) starts again, `Ignore` returns the current value, `Throw` reports it |
| non-finite sample | held, as above |

`wasLastSampleSeeded()` is worth polling on a stream you do not control: a stream arriving at twice
the cutoff or slower reseeds at every sample and is then not being filtered at all, while looking
exactly like a filter that is working.

## Latency

A causal filter costs lag. The DC group delay of a Butterworth low-pass is

    tau = [ (N mod 2) + 2*sum(zeta_k) ] / (2*pi*fc)   seconds

which `butterworthDcGroupDelay(order, cutoffHz)` returns. It takes no sample rate, because the analog
prototype has none: a design at a given cutoff has the same DC group delay whatever rate it is sampled
at, to the accuracy below. Milliseconds:

| order | 2 Hz | 4 Hz | 6 Hz | 10 Hz | 20 Hz | 50 Hz |
|---|---|---|---|---|---|---|
| 1 | 79.6 | 39.8 | 26.5 | 15.9 | 8.0 | 3.2 |
| 2 | 112.5 | 56.3 | 37.5 | 22.5 | 11.3 | 4.5 |
| 3 | 159.2 | 79.6 | 53.1 | 31.8 | 15.9 | 6.4 |
| 4 | 207.9 | 104.0 | 69.3 | 41.6 | 20.8 | 8.3 |
| 6 | 307.5 | 153.7 | 102.5 | 61.5 | 30.7 | 12.3 |
| 8 | 407.9 | 204.0 | 136.0 | 81.6 | 40.8 | 16.3 |

`StateSpaceFilter` is a second-order Butterworth, so its row is the order-2 one: 37.5 ms at 6 Hz.

The formula is exact for the analog prototype and therefore approximate for the digital design, by the
usual bilinear warping. Measured against a numerical derivative of the design's own phase, orders 1 to
8: 1.2e-4 relative at `fc/fs` = 0.006, 1.6e-5 at 0.002, 5.6e-6 at 0.001. It is a low-frequency
statement and the error grows with `fc/fs`.

The delay is not flat across the passband — it peaks near the corner. `freqz` plus
`groupDelaySeconds(response, index)` gives the delay at any frequency, by a central difference of the
unwrapped phase. For the order-2 6 Hz design at 1 kHz the delay is 37.8 ms at 0.5 Hz, 38.5 ms at 1 Hz
and 44.1 ms at 3 Hz. A band-pass is cheaper in its passband than its lower edge suggests: the
20-450 Hz prototype-order-2 EMG design at 2 kHz costs 12.1 ms at 20 Hz, 2.5 ms at 50 Hz and 0.9 ms at
100 Hz.

**Nothing in this library removes that lag.** If you need a zero-lag result and the data is recorded,
use `filtfilt`. If you need it live, the lag is the price of the roll-off and the only lever is a
lower order or a higher cutoff. An independent transcription of this filter elsewhere subtracts a
hard-coded 0.07 s from its timestamps to compensate for the lag; that constant is not in this library
and is not going to be, because the right compensation depends on the cutoff and the order.

## Denormals

A recursive filter whose input goes quiet does not reach zero. Its state decays geometrically and
spends hundreds of samples in the subnormal range on the way, where the arithmetic leaves the fast
path. Measured on a 12th Gen Intel Core i7-1265U with MSVC 14.44 `/O2 /fp:precise`, x64, the thread
pinned to one core, best of seven: one impulse followed by 30 000 zero samples through a
`Biquad<double>` holding the 6 Hz order-2 design at 1 kHz is 3544 samples (11.8 %) with at least one
state word subnormal, and

| | whole burst | per sample |
|---|---|---|
| no guard | 0.805 ms | 26.8 ns |
| inside a guard | 0.214 ms | 7.1 ns |

Isolating the band, by timing the same burst cut off before any subnormal appears and subtracting: 8.6
ns/sample in the normal range against 219 ns/sample subnormal, a factor of 25. Re-measured unpinned
and at normal priority in nine trials, the whole-burst ratio ranges from 3.63x to 4.09x around the
3.8x above, so the ratio carries the unguarded burst's run-to-run spread rather than cancelling it.

`ScopedDenormalsAreZero` in `Denormals.h` sets flush-to-zero and denormals-are-zero for the current
thread and restores the previous mode when it goes out of scope. It is RAII, it nests safely, and it
restores on an exception.

**The library never takes it itself**, and that is the point of it being a class the caller writes
down. Those bits belong to the thread's floating-point control register, not to any filter: setting
them inside `filter()` would change the arithmetic of every other computation on that thread — a
solver's convergence test, someone else's underflow-sensitive accumulation — invisibly, at a call the
caller made for an unrelated reason. Flushing subnormals is also a change to the **results** and not
only to the speed; it is not IEEE 754 arithmetic. Measured on the burst above, the guard moves 3741
outputs by something, and the worst difference is 2.1e-307, which is 9.5 times the smallest normal
number rather than below it, because flushing one state word perturbs a recursion whose next step
nearly cancels.

Take it around a whole processing block, where it is one register write for thousands of samples:

```cpp
{
    rtb::filter::ScopedDenormalsAreZero guard;
    bank.processFrame(in, out);
    // ... the rest of this block's work
}
```

`ScopedDenormalsAreZero::isSupported()` is false where this build has no register to write — a 32-bit
x86 build lands there — and constructing the object is then a no-op.

## Reproducing the same bits

The library is header-only, so its arithmetic is compiled with your flags. Where this documentation
says "bit for bit" — against the pre-1.0 numbers, between the double and the tensor path — it
means a build in which the compiler does not contract `a * b + c` into a fused
multiply-add, which rounds once where the two operations round twice.

GCC contracts by default, and Clang within a single expression, on any target that has the
instruction: aarch64, `-march=native`, and any x86-64-v3 toolchain. MSVC 2022
does not unless `/fp:contract` or `/fp:fast` is given. To get the same bits everywhere, compile the
code that includes these headers with `-ffp-contract=off` on GCC and Clang. The test suite does.

With contraction the results are as accurate, not less so; they differ from the reference in the
last digits. Measured on the suite's own cases with GCC 15.2 on x86-64-v3, the differences were
between 1e-16 and 1e-11.

## Threads

**Distinct objects are safe to use from different threads. One object is not.** Every `filter()` here
reads and writes its own state with no synchronisation at all. One instance per channel per thread.

That includes two threads taking different channels of the same `SosFilterBank`: `processFrame` and
`filter` both write the shared flag array and the shared held-output array, so a bank split across
threads is two banks.

The designers are free functions with no state of their own — no `static`, no `thread_local`, no
cache — so any number of threads may design at once. A `SosParameters` or a `TransferFunction` may be
read from several threads as long as nobody is writing it.

## Sizes, and what to reach for

From the benchmark binary on the machine in `doc/benchmarks.md`; GCC 11.4 gives the same numbers.

| type | bytes |
|---|---|
| `Biquad<double>` | 56 |
| `Biquad<float>` | 28 |
| `SosFilter<double>` | 72 |
| `SosFilterBank<double>` | 128 |
| `StateSpaceFilter<double>` | 152 |
| `CombFilter<double>` | 144 |
| `DirectFormFilter<double>` | 240 |

`Biquad<double>` is trivially copyable with no padding, so 256 channels of order-4 state is 28 kB of
contiguous bytes. `DirectFormFilter<double>` is the large one because it keeps the `TransferFunction`
it was built from so that it can still be printed and read back; counting that, one object owns seven
heap blocks against the pre-1.0 filter's four. All seven are allocated at set-up and the sample loop
touches only three of them, but a per-channel array of those objects is not a compact layout. Reach
for `SosFilterBank` when there are many channels of one design.

## Measuring it yourself

`doc/benchmarks.md` carries the recorded per-sample costs, the machine they were taken on, and how
much to trust them. To rerun them:

```sh
cmake -S . -B build -DFILTER_BUILD_BENCHMARKS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --target benchmarkFilter
```

Pin the process to one core and raise its priority before you read anything off it; the same case
landed on a performance core in one run and an efficiency core in the next, and the table moved by a
factor of two. `doc/benchmarks.md` has the commands for that on both platforms.

**A timing number depends on what else the machine is doing, so nothing timed gates this build.** The
regression gates are the load-independent ones in `test/testRealTimeSafety.cpp`: allocation counts,
`sizeof` and `noexcept`. Build Release with `NDEBUG` for anything you intend to measure — the span and
index `assert`s in the block APIs are live in a debug build, by design.
