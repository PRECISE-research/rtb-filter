# Migrating to 1.0

Every pre-1.0 spelling still compiles, with the two exceptions the table below marks as removed. It
warns, it goes on working for the whole of 1.x, and it is removed in 2.0. This page says what each one became, which numbers moved, and how to get the old
numbers back when you need them.

## Nothing changes if you only

* build a `TransferFunction` from coefficients you pasted in yourself and run it through
  `Filter<double>` — the class is now called `DirectFormFilter` and the old name is an alias for it;
* call `butter2ndOrder(fc, fs)`, or `butter(2, fc, fs)`, which was already a correct second-order
  Butterworth and still returns the same coefficients to the last bit;
* include `rtb/Filter/Filter.h`, `Designer.h`, `StateSpaceFilter.h`, `TransferFunction.h` or
  `Polynomial.h` — all five paths resolve, and `Designer.h` still gives you `TransferFunction`
  transitively;
* write `find_package(Filter REQUIRED)` and link `rtb::Filter`.

What does move is `butter` above order 2, and every `StateSpaceFilter` output. Both are below, with
the numbers.

## Old to new

| pre-1.0 | 1.0 | status |
|---|---|---|
| `namespace rtb::Filter` | `namespace rtb::filter` | deprecated namespace, removed in 2.0 |
| `rtb::Filter::Filter<T>` | `rtb::filter::DirectFormFilter<T>` | alias template, kept |
| `rtb::Filter::Polynomial<T>` | `rtb::filter::Polynomial<T>` | using-declaration, kept |
| `rtb::Filter::TransferFunction<T>` | `rtb::filter::TransferFunction<T>` | using-declaration, kept |
| `rtb::Filter::StateSpaceFilter<T>` | `rtb::filter::StateSpaceFilter<T>` | using-declaration, kept |
| `rtb::Filter::multiply`, `add` | `rtb::filter::multiply`, `add` | using-declarations, kept |
| `rtb::Filter::Type` | `rtb::filter::Response` in `Types.h` | the old enum lives on in the deprecated namespace only |
| `butter<T>(order, fc, fs)` returning `TransferFunction<T>` | `rtb::filter::butter<T>(order, fc, fs)` returning `SosParameters<T>`, used with `SosFilter` | **different filter above order 2**; see below |
| the old `butter`'s filter, under an honest name | `cascadedButterworthLowPass<T>(sections, fc, fs)` | new |
| `butter2ndOrder<T>(fc, fs)` | `butterworthLowPass<T>(2, fc, fs)`, or `lowPassBiquad<T>(fc, fs, 1/sqrt(2))` | deprecated forwarder, same numbers to the last bit; the migration target is 1 ulp away in `a2`, because the pre-1.0 expression computes it as a residual |
| `butter2ndOrder<T>(wc)` | `lowPassBiquad<T>(fc, fs, 1/sqrt(2))` | deprecated forwarder; the old one took an already pre-warped `tan(pi*fc/fs)` |
| `Polynomial::solveFor(v)` | `Polynomial::evaluateAt(v)` | deprecated member, same bits |
| `Polynomial(std::size_t degree)` | `Polynomial<T>::zeros(degree)` | **removed**, not deprecated |
| `Polynomial(const std::vector<...>&)` implicit | the same constructors, now `explicit` | initializer-list constructors stay implicit |
| `TransferFunction(vector, Polynomial)` and `(Polynomial, vector)`, one argument of each kind | `TransferFunction(Polynomial<T>(vector), polynomial)`, or two vectors, or two polynomials | **removed**: it relied on the implicit conversion in the row above |
| `TransferFunction::a(i)` | `getDenominatorCoefficient(i)` | deprecated member |
| `TransferFunction::b(i)` | `getNumeratorCoefficient(i)` | deprecated member |
| `TransferFunction::getBode(x, gain, phase)` | `freqz(design, points, spacing, minHz, maxHz)` in `FrequencyResponse.h` | `getBode` kept, unchanged signature |
| `StateSpaceFilter::filter(v, t, f0)` | `setParameters({.cutoffHz = f0})` once, then `filter(v, t)` | deprecated member |
| `StateSpaceFilter::pass(values, f0)` | `process(in, out, dt)`, or `filterTimeStep(v, dt)` per sample | deprecated member; `pass` assumed a 1 ms step |
| `StateSpaceFilter::resetState(t, v, d, dd)` | the same call | **it now honours its four arguments**; before 1.0 it ignored them and reset to rest |
| `Filter::filter/pass/resetState/setTransferFunction` | the same calls on `DirectFormFilter` | same signatures; results agree to rounding, not bit for bit, and two behaviours changed: complex coefficients are refused (below) and a non-finite input is held |

Three pre-1.0 behaviours could not be kept:

* **Filtering with genuinely complex coefficients.** Run-time filtering is real-valued now, and
  `setTransferFunction` refuses a coefficient whose imaginary part is above 4096 ulp of `T` times
  `max(1, |real|)` — 9.1e-13 for `double`, 4.9e-4 for `float` — naming the index and the value. A
  coefficient stored as a `std::complex` with a **zero** imaginary part is real and still works, which
  is the case that occurs in practice. If you really filtered with complex coefficients, split the
  signal into its real and imaginary parts and filter each.
* **`Polynomial` trimming.** Trailing zeros are removed unconditionally now, where before a
  sum-of-coefficients guard stopped it: `{1, -1, 0}` reports order 1 rather than 2, and `{0, 0, 0}`
  collapses to `{0}` and reports order 0. Filtered values do not change — the dropped coefficients
  are zero — but the reported order does, and so does the length of the filter's state.
* **Installed file names.** The four installed `rtb/Filter/*.cpp` template bodies are now `*.tpp`.
  Anything that globbed `*.cpp` over the install tree used to find four files that could not compile
  on their own and now finds none.

## Mechanical renames

The namespace rename is a `sed`, and so is the rest of the table above:

```sh
sed -i 's/rtb::Filter::/rtb::filter::/g; s/using namespace rtb::Filter;/using namespace rtb::filter;/g' src/*.cpp
```

after which `Filter<double>` becomes `DirectFormFilter<double>` and `solveFor` becomes `evaluateAt`.

**Do not open both namespaces at once.** A translation unit carrying both `using namespace
rtb::Filter;` and `using namespace rtb::filter;` has two `butter` templates in scope and every
unqualified call to it is ambiguous: MSVC 19.44 reports `error C2668: 'rtb::Filter::butter':
ambiguous call to overloaded function`, naming one of the two candidates rather than the spelling at
the call site — the deprecated one, whichever order the two using-directives are written in. `using
namespace rtb::Filter;` **alone** still finds exactly one `butter`, the deprecated one. Migrate a
file by qualifying the call — write `rtb::filter::butter(...)` — not by adding a second
using-directive.

## Deprecation policy

Everything deprecated here survives the whole of 1.x and is removed in 2.0. Nothing is removed in a
minor release.

The warning comes from the namespace, which every public header reopens carrying the attribute, and
from the individual functions whose *semantics* changed. To silence it while you migrate:

| compiler | flag |
|---|---|
| MSVC | `/wd4996` |
| GCC, Clang, clang-cl | `-Wno-deprecated-declarations` |

Silencing it is your decision and there is no option in this library that does it for you. Note one
compiler difference: GCC 11.4 says nothing about a qualified *type* name such as
`rtb::Filter::TransferFunction<double>`; it does report a qualified function name and anything reached
through a using-directive.

## The numbers that move

### `butter` above order 2

Before 1.0, `butter(order, fc, fs)` cascaded `ceil(order/2)` identical Q = 1/sqrt(2) sections, so it
was 3.0103 dB down *per section* at the cutoff instead of 3.0103 dB down in total, and an odd order
was silently rounded up to the next even one. Measured at `fc` = 6 Hz, `fs` = 1000 Hz:

| order | pre-1.0 gain at 6 Hz | pre-1.0 true -3 dB point | 1.0 gain at 6 Hz | 1.0 -3 dB point |
|---|---|---|---|---|
| 2 | -3.0103 dB | 6.0000 Hz | -3.0103 dB | 6.0000 Hz |
| 4 | -6.0206 dB | 4.8137 Hz | -3.0103 dB | 6.0000 Hz |
| 6 | -9.0309 dB | 4.2844 Hz | -3.0103 dB | 6.0000 Hz |
| 8 | -12.0412 dB | 3.9574 Hz | -3.0103 dB | 6.0000 Hz |

The return type changed with it, from `TransferFunction<T>` to `SosParameters<T>`, deliberately: a
call site that would silently pick up a different filter stops compiling instead.

**To keep the old filter**, ask for it by name:

```cpp
rtb::filter::SosFilter<double> f(rtb::filter::cascadedButterworthLowPass<double>(2, 6.0, 1000.0));
```

`cascadedButterworthLowPass(sections, ...)` takes the number of sections, which is what the old
`butter(order, ...)` meant by half its order. The cascade's own coefficients are recomputed from the
prototype rather than copied, so they are the old design to within the last bit rather than bit for
bit.

**To keep the old numbers exactly**, including the expanded-polynomial return type and every digit of
it, call the deprecated spelling, which forwards to the pre-1.0 arithmetic unchanged:

```cpp
rtb::filter::DirectFormFilter<double> f(rtb::Filter::butter<double>(4, 6.0, 1000.0));
```

Remember what that costs above order 6: an expanded polynomial of that order no longer describes the
filter it came from. `doc/theory.md` has the measurements.

### `StateSpaceFilter`

The pre-1.0 recursion averaged each new sample with the previous filtered **output** where the
derivation calls for the previous raw **input**. That is a different filter: critically damped at
`cutoffHz/sqrt(2)` rather than a second-order Butterworth at `cutoffHz`. 1.0 also pre-warps the
cutoff, so the digital -3 dB point is the one that was asked for. Measured on this library, driving
the filter with sinusoids at a fixed step:

| quantity | pre-1.0 | 1.0 | conditions |
|---|---|---|---|
| gain at the cutoff | -9.5936 dB | -3.0103 dB | 6 Hz at 1 kHz |
| -3 dB point | 2.7051 Hz (0.4509 x f0) | 6.0000 Hz | 6 Hz at 1 kHz |
| -3 dB point | 97.44 Hz | 300.00 Hz | 300 Hz at 1 kHz |
| -3 dB point | 2.5016 Hz | 6.0000 Hz | 6 Hz at 100 Hz |
| DC group delay | 75.03 ms | 37.51 ms | 6 Hz, any rate |
| damping ratio of the poles | 1.0 | 0.7071 | any |
| second derivative, relative error | 3.14e-3 | 6.58e-6 | 1 Hz sine, 20 Hz cutoff at 1 kHz |
| second derivative on a repeated timestamp | NaN, permanently | finite | any |
| step response overshoot | none, it is critically damped | 4.3 % | 8 Hz, 1 ms step |

That last row is the one to check if you threshold a filtered signal: a damping ratio of 1/sqrt(2)
overshoots and the pre-1.0 filter did not.

**To reproduce pre-1.0 results**, set the mode:

```cpp
rtb::filter::StateSpaceFilter<double>::Parameters p;
p.cutoffHz = 6.0;
p.mode = rtb::filter::StateSpaceFilter<double>::Mode::Legacy;
p.prewarp = false;               // Legacy and prewarp together are refused
filter.setParameters(p);
```

`Mode::Legacy` is the pre-1.0 recursion exactly, bit for bit, on any stream of finite samples with
finite, non-decreasing timestamps, in a build that does not fuse multiply-adds
([real-time.md](real-time.md#reproducing-the-same-bits)). It is not bit for bit on a stream that is not one of those: a
non-finite sample is now held rather than propagated for ever, and a timestamp that goes backwards
follows `Parameters::outOfOrderTimestamps` (whose default, `Reset`, is what pre-1.0 did). The
deprecated `filter(value, time, cutoffHz)` and `pass(values, cutoffHz)` filter in whatever mode the
object is in, so they reproduce the old numbers under `Mode::Legacy` and not otherwise.

### Everything else that moves

`CHANGELOG.md` lists the rest with before-and-after numbers: the frequency response now evaluated in
`z^-1` (which changes complex-coefficient answers and leaves real-coefficient ones where they were),
the -400 dB floor in place of `-inf` at a transmission zero, `a0 == 0` now throwing, the trimming
rule, and the designers now refusing arguments they used to accept silently.

## C++20

The library requires C++20 and says so through `target_compile_features(rtb_filter INTERFACE
cxx_std_20)`, which is a floor and propagates to anything that links `rtb::Filter`. The features on
the critical path are `std::span`, `std::floating_point` and `std::numbers`. MSVC 14.44 (Visual
Studio 2022) and GCC 10 suffice. For Clang the compiler is not the constraint — Clang 12 implements
every language feature these headers use — but all three of those are *library* names, so what
decides it is the standard library Clang is paired with: recent enough libstdc++ or libc++ rather
than a particular Clang. Nothing in this repository pins a minimum for any of the three, and CI
builds with whatever `ubuntu-latest` and `windows-latest` carry, so treat these as the floors the
features imply and not as versions the project tests.

If your project is on C++14 or C++17:

* set `set(CMAKE_CXX_STANDARD 20)` and `set(CMAKE_CXX_STANDARD_REQUIRED ON)`, or let the propagated
  requirement raise it for you;
* **remove any raw `-std=` flag** from `CMAKE_CXX_FLAGS`. A hand-written `-std=c++14` or `-std=c++1y`
  can land on the command line after the `-std=c++20` the feature requirement produced, silently
  downgrading the compile and turning every C++20 construct in these headers into an error. This is
  the one migration step that fails confusingly rather than clearly.

## `find_package` versions

`find_package(Filter 0.1 REQUIRED)` and any other `0.x` request are still accepted by a 1.0.0
install, deliberately: what such a call asks of the package is that `rtb::Filter` exists and that
`rtb/Filter/*.h` still compiles the consumer's code, and both are true while the compatibility
namespace is there. That acceptance goes away with the namespace in 2.0, so a `0.x` request is worth
updating at your leisure rather than in a hurry.

Everything else follows CMake's `SameMajorVersion`: the major must match, and the request must not be
newer than what is installed. A version *range* is read literally — `find_package(Filter 1.0...3.0)`
is satisfied by 1.0.0 here, where the generated `SameMajorVersion` file would refuse it.

The package directory moved from `lib/Filter` to `share/cmake/Filter`. A two-line redirect config is
still installed at the old location, so a hard-coded `-DFilter_DIR=<prefix>/lib/Filter` keeps
resolving. That redirect is also removed in 2.0.
