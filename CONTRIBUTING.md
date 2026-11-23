# Contributing

Bug reports, questions and pull requests are welcome.

By taking part you agree to the [code of conduct](CODE_OF_CONDUCT.md).

1. Create a branch from `main` and open a pull request against it.
2. Build and run the suite before you push; continuous integration runs the same on GCC, Clang
   and MSVC:

   ```sh
   cmake --preset gcc          # or msvc, clang-cl, clang
   cmake --build --preset gcc
   ctest --preset gcc
   ```

3. Follow [doc/development/coding-conventions.md](doc/development/coding-conventions.md). In
   particular, the sample loop stays `noexcept` and allocation-free, and set-up validates and
   throws `std::invalid_argument` naming the offending value.
4. A change that moves a number needs a line in [CHANGELOG.md](CHANGELOG.md) saying by how much.
5. Reference values come from scipy, never from this library's own output. If a change needs new
   ones, add them to `tools/goldens/` and regenerate with `python tools/generateGoldens.py`
   under the versions pinned in `tools/requirements.txt`.
6. Anything that changes what a pre-1.0 caller sees belongs in
   [doc/migration.md](doc/migration.md) as well.
