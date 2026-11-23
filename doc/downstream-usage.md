# How this library is used

A survey of the projects known to depend on `rtb::Filter`, made before the 1.0 changes, so that the
compatibility layer could be shaped around what is actually called rather than around what the API
happens to offer. This page is the public summary of it: which entry points are load-bearing, and what
1.0 keeps working for them.

## Who consumes it

The projects below that use `find_package` were written against the pre-1.0 package from
[RealTimeBiomechanics/Filter](https://github.com/RealTimeBiomechanics/Filter). The package and
target names are unchanged here, so they pick up 1.0 once it is the copy installed.

| project | how |
|---|---|
| [rtosim](https://github.com/RealTimeBiomechanics/rtosim) | `find_package(Filter REQUIRED)`, links `rtb::Filter`, and re-exports the five pre-1.0 headers from its own umbrella header |
| [CEINMS](https://github.com/CEINMS/CEINMS) | `find_package(Filter REQUIRED)`, links `rtb::Filter` |
| [cometa_middleware](https://github.com/RehabEngGroup/cometa_middleware) | `find_package(Filter REQUIRED)`, links `rtb::Filter` |
| several private ROS 2 packages | `find_package(Filter REQUIRED)` and `find_package(Filter 0.1 REQUIRED)`, link `rtb::Filter` |
| ceinms-nn (private) | vendors `lib/rtb/` at a pinned commit, with no CMake from this repository; uses `SosFilter` at `double` and at `torch::Tensor` (through `TensorSample.h`), `butterworthLowPass`, `butterworthZeroLagLowPass`, `responseAtHz` and `butterworthDcGroupDelay` |
| [xliu0105/catkin_ur](https://github.com/xliu0105/catkin_ur) | a **vendored copy** of a pre-1.0 release inside its own tree, included by path, with no `find_package` at all |

Nobody in the survey uses `add_subdirectory` on this source tree, and nobody sets `Filter_DIR` in
checked-in CMake, so the install and export layout is the integration path that matters.
xliu0105/catkin_ur's vendored copy is frozen: no change here reaches it, and no deprecation warning
does either.

One public project, [OpenSimRT](https://github.com/mitkof6/OpenSimRT), carries an independent hand
transcription of the state-space algorithm rather than consuming this package. It is not a consumer,
but it does carry the same pre-1.0 recursion, which is worth knowing if you compare results with it.

## What is actually called

The exercised surface is narrower than the API:

* **`Filter<double>`** (now `DirectFormFilter`) default-constructed as a member and given its
  coefficients later through `setTransferFunction`, then driven one sample at a time with `filter(x)`.
  This is the most common pattern by a wide margin.
* **`TransferFunction`** built from coefficient vectors pasted out of MATLAB — 4th- and 6th-order
  band-pass, band-stop and low-pass envelope designs, at four different sample rates in one project —
  and from `std::vector<std::complex<double>>` holding real-valued literals in another. Both spellings
  are live, and the default template argument `TransferFunction<>` is used in production code.
* **`butter<double>(2, fc, fs)`** at order 2 in every live consumer, with cutoffs from 0.25 Hz to
  300 Hz and rates from 20 Hz to 2000 Hz, several of them run-time values. Only catkin_ur's frozen
  copy uses order 4.
* **`butter2ndOrder<double>(fc, fs)`**, the two-argument form.
* **`TransferFunction::operator*`** to cascade a low-pass with a high-pass into an EMG band-pass.
* **`StateSpaceFilter<double>`** with the cutoff passed **per sample** as `filter(value, time, f0)`,
  and its three `getFiltered*` accessors. Cutoffs are empirically tuned per application and hard-coded
  at the call site: 5, 6, 8 and 10 Hz all appear. Both relative times (simulation or trial time
  starting near zero) and absolute epoch seconds from a ROS 2 clock are fed to it; both regimes are
  live.
* **`using namespace rtb::Filter;`** at file scope in nine of the surveyed files, with
  `butter`, `Filter<double>`, `TransferFunction<double>` and `StateSpaceFilter<double>` then written
  unqualified.
* The five header paths `rtb/Filter/{Filter,Designer,StateSpaceFilter,TransferFunction,Polynomial}.h`,
  included individually. Several files use `TransferFunction` while including only `Filter.h` and
  `Designer.h`, relying on `Designer.h` to provide it transitively.

Everything else in the pre-1.0 API — `Filter::pass`, `Filter::resetState`,
`StateSpaceFilter::pass`, the four-argument `resetState`, `getBode`, `getGainAt`, `getPhaseAt`,
`a(i)`, `b(i)`, `Polynomial::solveFor`, the `rtb::Filter::Type` enum, every `operator<<`, and every
`float` instantiation — is called by nothing outside this repository's own tests.

## What 1.0 keeps working

* **The package.** `find_package(Filter)` finds it, the imported target is still `rtb::Filter`, and a
  `find_package(Filter 0.1 REQUIRED)` still succeeds against a 1.0.0 install — deliberately, because
  what such a call asks for is that the target exists and the headers compile, and both are true while
  the compatibility namespace is there. The pre-1.0 config location `lib/Filter` keeps resolving
  through an installed redirect.
* **The include paths.** All five resolve; `Filter.h` is now a compatibility header that includes
  `DirectFormFilter.h`, and `Designer.h` still provides `TransferFunction` transitively.
* **The names.** `rtb::Filter` is a deprecated namespace that re-exports every pre-1.0 name, and
  `rtb::Filter::Filter<T>` is an alias template for `DirectFormFilter<T>` carrying the same default
  argument, so `Filter<>` still means `Filter<double>`. `using namespace rtb::Filter;` still finds
  exactly one `butter` — the deprecated one, with the pre-1.0 numbers. (Opening *both* namespaces in
  one translation unit makes that call ambiguous; `doc/migration.md` says to qualify instead.)
* **The numbers, where they were already right.** `butter2ndOrder` and `butter(2, ...)` return the
  same coefficients they always did, and a `TransferFunction` built from pasted coefficients filters
  the same way. Coefficients held as `std::complex` with a zero imaginary part are still real and
  still work.
* **The numbers that are not, on request.** `rtb::Filter::butter` at any order still returns the
  pre-1.0 expanded polynomial bit for bit, and `StateSpaceFilter::Mode::Legacy` reproduces the pre-1.0
  recursion exactly. Everything a consumer has already published can be reproduced without pinning an
  old release.
* **The per-sample cutoff.** `StateSpaceFilter::filter(value, time, cutoffHz)` is kept, because the
  surveyed call sites pass the cutoff on every call rather than storing it.
* **The `double` timestamp.** `filter` still takes a plain `double` for the time, and an absolute
  epoch value still works. It loses precision, as it always did; `doc/real-time.md` says by how much
  and what to do instead.

## What changes for a consumer

Three things, all of them in `doc/migration.md` with numbers:

1. **C++20.** The interface requirement is `cxx_std_20` and it propagates upward to anything linking
   `rtb::Filter`. Consumers on C++14 or C++17 need to raise their standard, and — this is the one that
   fails confusingly — to remove any raw `-std=` flag from `CMAKE_CXX_FLAGS`, which can land after the
   propagated `-std=c++20` and silently downgrade the compile.
2. **`butter` above order 2 is a different filter**, and its return type changed with it so that no
   call site silently picks up new numbers. Only catkin_ur's frozen copy uses order 4, so the live
   exposure is small.
3. **Every `StateSpaceFilter` output moves.** This is the one that affects published results, and it
   affects every consumer of that class. The old numbers are a one-line parameter change away.

Deprecation warnings appear at every pre-1.0 spelling. Nothing is removed before 2.0.
