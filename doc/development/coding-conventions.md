# Coding conventions

What this library is written to. Section 10 lists where it departs from these rules on purpose.

## 1. Names and file layout

Types are `PascalCase`; functions, members, locals, parameters and namespaces are `camelCase`. The
namespace is `rtb::filter`, all lower case.

```cpp
namespace rtb {
    namespace filter {
        enum class Response { LowPass, HighPass, BandPass, BandStop };
        template <Sample T = double>
        struct BiquadCoefficients { T b0{ 1 }, b1{ 0 }, b2{ 0 }, a1{ 0 }, a2{ 0 }; };
    }// namespace filter
}// namespace rtb
```

Short names taken from the literature -- `b0`, `a1`, `fc`, `fs`, `wc` -- keep the spelling the
literature gives them, because the point of the code is that it can be checked against a paper.

**Private data members end in an underscore**, so at the point of use a member is distinguishable
from a local without looking anything up: `c_` for the coefficients a filter holds, `s1_` and `s2_`
for its state, `p_` for its parameters.

**A header carries one type and is named after it.** `Biquad` is in `Biquad.h`. What is shared
rather than owned is grouped instead: the vocabulary types and `isStable` live in `Types.h`, the
free design functions in `Designer.h`.

**Definitions of more than a handful of lines go in `<Name>.tpp` beside the header**, so the file
you open is the interface. The `.tpp` has its own guard and includes its header back, which makes
it open on its own in an editor and makes either include order work. The header includes it at its
foot, *inside* the guard. Nothing includes a `.tpp` directly, and each one is listed in
`Filter_TEMPLATE_IMPLEMENTATION` in `lib/CMakeLists.txt`.

```cpp
// Polynomial.h, at the foot            // Polynomial.tpp, at the head
    }// namespace filter                #ifndef rtb_Filter_Polynomial_tpp
}// namespace rtb                       #define rtb_Filter_Polynomial_tpp
#include "Polynomial.tpp"               ...
#endif                                  #include "Polynomial.h"
```

A one-line accessor stays in the class -- `return c_;` is faster to read in place than to follow --
and when a body does move out, **a default argument stays on the declaration and is not repeated**,
which is the one mistake that compiles in isolation and then fails at the call site. `Biquad.h`
keeps its bodies in the header and says why in a comment: splitting them would separate a
derivation from the code it justifies. A stated exception is fine; a silent one is not.

**Header guards, not `#pragma once`**, closed by a bare `#endif`. Includes go in two blocks:
standard library first, then project headers, each block alphabetical. Indentation is four spaces
including the namespace bodies, and braces open on the same line.

## 2. Accessors

**`get*` reads, `upd*` modifies, `set*` replaces.** Do not overload on constness to mean two
different things: whether a call mutates would then depend on whether the object happens to be
const at that line, which the call site does not show.

```cpp
[[nodiscard]] const Coefficients& getCoefficients() const noexcept { return c_; }
void setCoefficients(const Coefficients& coefficients) noexcept;
```

Every accessor that does not modify is `const` and `[[nodiscard]]`. Return by reference, not by
value: a getter that copies its `std::vector` on every call is a cost the call site cannot see.

## 3. Types and loops

Index a container with the type it is sized in. `for (auto i(0); ...)` deduces `int`, which
signed/unsigned-compares against `size()`.

```cpp
for (std::size_t i = 0; i < sos.sections.size(); ++i)
```

Single-argument constructors are `explicit`. `BiquadCoefficients`, `SosParameters`, `Biquad` and
`SosFilter` are `template <Sample T = double>`, where `Sample` (in `Sample.h`) is
`std::floating_point<T>` or a type `TensorSample.h` switches on. Every other type is
`template <std::floating_point T = double>`: the constraint turns `Polynomial<int>` into a clear
error at the point of use instead of a wall of substitution failures, and `testInstantiation`
compiles the interface for both `float` and `double` so a member nobody calls cannot rot.

### Tensor branches

A member that has to differ at `torch::Tensor` keeps its floating text and gains a tensor branch
beside it, in the same body. Five rules:

1. The floating branch is the current text, inside `if constexpr (std::floating_point<T>)`, changed
   in nothing but its indentation. The byte-identical capture of section 7 proves it. The tensor
   work made one edit to floating text, and showed it byte-identical the same way: `detail::extend`
   in `SosFilter.tpp` doubles each end sample once instead of once per padded sample, which
   doubling being exact cannot move.
2. The tensor branch names no torch symbol. It goes through `TensorOps<T>` and operators on `T`;
   only `TensorSample.h` defines `TensorOps`, so a build without torch still compiles the branch
   that is never instantiated.
3. Never write a tensor in place. State advances by replacing handles; an in-place write to a
   tensor saved for backward is an autograd error, and it would make a copy something other than a
   snapshot.
4. A sample-loop member that can throw at a tensor is `noexcept(std::floating_point<T>)`, with the
   same tokens in the declaration and the out-of-line definition. A `noexcept` that throws calls
   `std::terminate` in the middle of a training run.
5. Guard a non-finite value on the argument, before the arithmetic. Clearing it from the result
   leaves the gradient NaN, because `d(b0 * x)/db0 = x`.

Where the same arithmetic would round differently at the two types, the branch splits: `1.0 + a1`
is bit-equal at tensors and would promote `float` to double, so it is the tensor spelling only.

## 4. The run-time contract

Stated once here and repeated above each class; it is what makes these filters usable from a
control thread.

- **Set-up throws.** Constructors, `setParameters` and the designers validate everything and throw
  `std::invalid_argument` naming the offending value: `"SosFilter::setParameters: sampleRateHz must
  be finite and positive, got ..."`. A message without the number sends the reader to a debugger.
- **The sample loop does not.** `filter`, `process`, `resetState` and the observers are `noexcept`
  and allocate nothing. Anything that allocates -- `pass()`, which returns a vector -- says so. This
  is the floating-point contract; at `torch::Tensor` the sample loop throws and allocates, and
  [doc/tensor.md](../tensor.md) says what holds there.
- **A non-finite input is held, not propagated.** One NaN in a recursive filter is permanent, so a
  non-finite sample returns the last valid output and leaves the state untouched; the samples after
  it are exactly the samples they would have been. A flag reports it. This confines the damage; it
  does not clean the data.
- **One object per thread.** Distinct objects are safe to use concurrently, a single object is not,
  because `filter()` reads and writes its state with no synchronisation at all.

## 5. Comments

**As few as possible, and none on code that says what it does.** A comment earns its place only by
stating a why the code cannot show: an invariant, a compiler quirk being worked around, or the
measurement behind a tolerance or a threshold, in one or two lines with the number. Derivations,
rejected alternatives and measurement stories belong in `doc/`, not next to the code.

Delete anything that narrates what the code does, restates a name, or has become false: a wrong
comment is worse than no comment, because it is trusted. When behaviour changes, check the comments
around it in the same commit.

## 6. Tests

Plain executables, no third-party framework. A case body collects failures rather than stopping at
the first, so every check runs and prints:

```cpp
bool failed{ false };
failed |= checkClose(got, want, 1e-12, "dc gain");
return failed ? 1 : 0;
```

`test/support/Check.h` holds `check`, `checkClose`, `checkCloseRel` and `checkThrows`. All return
the *failure* flag and print at `max_digits10`, so a one-ulp move shows up in a diff instead of
hiding behind a PASS.

**One CTest entry per named case**, registered from one `test/cases/<suite>.cmake` fragment per
suite, so that two people adding suites never edit the same file:

```cmake
filter_add_test_suite(testBiquad
    SOURCES testBiquad.cpp
    CASES   impulseResponseMatchesScipy stepResponseMatchesScipy ...)
```

- **Ask of every assertion: what would have to break for this to fail?** `checkThrows` insists on a
  phrase from the message, because `catch (const std::exception&)` passes for any throw at all.
- **Every new test carries a negative control**: break the behaviour, watch the case fail with the
  message it should, restore. A suite passing does not validate a test -- a vacuous test passes too.
- **A program that asserts nothing is not registered with `add_test`.** The `headerSelfContained`
  targets are compile-only and have nothing to run; every example, by contrast, checks its own
  answer and returns non-zero when it is wrong, which is what earns each of them an `add_test`.
- **Goldens come from scipy**, generated by `tools/generateGoldens.py` into `test/support/goldens/`
  and committed, so the suite itself needs no Python. They are never this library's own output: a
  test that compares the code against itself passes whatever the code does.
- **Tensor suites are registered with `TORCH`**: `filter_add_test_suite(testTensor TORCH ...)` and
  `filter_add_example(name TORCH)`. Such a target is not created while `FILTER_BUILD_TORCH_TESTS` is
  off, and when it is on it links torch. Parity with the double path is asserted with `memcmp`
  **and** against scipy, so the code is never only compared against itself.
- **Every suite compiles with `-ffp-contract=off` on GCC and Clang.** Several assert bit equality
  with a reference compiled in the same file, and fusing one of the two into multiply-adds, which
  GCC does by default wherever the target has FMA and torch never does, moves its last bit.
- **Always `ctest --no-tests=error`.** ctest exits 0 when it finds no tests at all, so without it an
  empty suite is indistinguishable from a green one.
- **`ctest` does not build.** Build first, or you are reading the last binary.

## 7. Changing behaviour, or not

**A behaviour-preserving change is shown byte-identical**, by diffing all test output rather than
by reading the change. On a single-config tree, from Git Bash on Windows or any shell on Linux:

```sh
cap() { cmake --build "$B" -j 3 >/dev/null 2>&1 || { echo BUILD-FAILED; return 1; }
        ( cd "$B" && ctest -j 3 -V --no-tests=error 2>&1 ) \
        | sed 's/\r$//' | sed 's/^[0-9]*: //' \
        | grep -vE "Test command|Test timeout|Working Directory|^$|^Start |Test #|sec$|tests passed|Total Test|Elapsed|Label Time|Environment variables" \
        | sort; }
cap > after.txt; git stash -q; cap > before.txt; git stash pop -q; diff before.txt after.txt
```

`sed 's/\r$//'` is not optional on Windows: MSVC and ctest emit CRLF, and without it every line
differs. With a multi-config generator add `--config Release` to the build and `-C Release` to
ctest. `build/` is git-ignored, so the stash does not touch it.

**A deliberate change states what moves before the run**, so the question afterwards is "did only
the predicted tests move" rather than "is this diff acceptable". **One concern per commit**: a
commit that fixes a defect does not also tidy comments. The message says what was wrong, how it was
found and what proves it fixed, in numbers rather than adjectives.

## 8. Measuring

**Profile before optimising.** Items picked out by reading code are not ranked by what they cost,
and most of them cost nothing measurable. **Do not measure on a busy machine**: competing work
spreads repeats of the same run by more than most changes are worth.

**Prefer a load-independent metric where one exists.** Allocation counts and per-sample operation
counts are deterministic under any load, and are the numbers a change has to move.
`testRealTimeSafety` counts allocations across 100000 calls by replacing the global `operator new`
and `operator delete`, and asserts that set-up *does* allocate, so a dead counter fails instead of
passing everything.

## 9. Build

`-Wall` on GCC and Clang, `/W4` on MSVC, and the build is clean. Keep it that way: the first
warning nobody fixes buys the next hundred. The flags sit on the tests and examples, not on the
interface library, so they are not pushed onto every consumer.

`.clang-tidy` at the root mechanises this document and only this document. Every check in it traces
to a rule here, and the ones that are off name what exempts them:

```sh
cmake -S . -B ../build/tidy -G Ninja
run-clang-tidy -p ../build/tidy 'lib/|test/'
```

`WarningsAsErrors` is empty. The backlog on code written before this document has not been
measured, and turning it on first would block the build on exactly that code.

## 10. Where this library departs from those rules and why

**The include directory is `rtb/Filter/`, although the namespace is `rtb::filter`.** Windows and
macOS file systems are case-insensitive, so a tree holding both spellings is not portable, and
every consumer already writes `#include "rtb/Filter/Designer.h"`. The directory keeps the name the
installed package has always had; the namespace takes the one section 1 asks for.

**Header guards are `rtb_Filter_<Name>_h`, not `<Name>_h`.** These headers are installed into
consumers' include paths, where a bare `Filter_h` or `Polynomial_h` would collide with somebody
else's; the `.tpp` guards take the same shape. `llvm-header-guard` is therefore not enabled, and
`.clang-tidy` exempts guard-shaped macros from the naming check.

**`std::initializer_list` constructors are not `explicit`.** Single-argument constructors are,
because `Polynomial<double> p; p = 5;` should not compile. The initializer-list constructor is the
exception: writing `Polynomial<double> den({ a0, a1, a2 })`, so the source reads like the
polynomial it builds, is the whole reason for having one.
