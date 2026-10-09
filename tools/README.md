# tools

## generateGoldens.py

Regenerates the committed golden headers under `test/support/goldens/`.

```sh
python -m pip install -r tools/requirements.txt
python tools/generateGoldens.py           # rewrite the headers
python tools/generateGoldens.py --check    # exit non-zero if any of them is out of date
```

Every module in `tools/goldens/` that defines `headerName` and `generate()` is an *area* and writes
exactly one header. The driver finds areas that way and from nothing else, so adding goldens means
adding one module and one header and editing nothing that anybody else is editing. `grid.py` and
`writer.py` define no `generate()` and are shared helpers rather than areas.

| module | header | what it holds |
|---|---|---|
| `responseGrid.py` | `ResponseGrid.h` | the normalised log-spaced frequency grid, and the -3 dB level |
| `designer.py` | `Designer.h` | `scipy.signal.butter` sections and `sosfreqz` response, low/high/band pass and band stop |
| `legacyCascade.py` | `LegacyCascade.h` | a replica of the pre-1.0 identical-biquad cascade |
| `filtering.py` | `Filtering.h` | `lfilter`, `sosfilt`, `sosfilt_zi` and `sosfiltfilt` output |
| `frequencyResponse.py` | `FrequencyResponse.h` | `freqz` for a real and a complex-coefficient transfer function |
| `polynomial.py` | `Polynomial.h` | `polyval` and `convolve` on fixed-seed complex polynomials |
| `stateSpace.py` | `StateSpace.h` | replicas of the pre-1.0 and corrected state-space recursions |
| `zeroLag.py` | `ZeroLag.h` | `sosfiltfilt` under every pad mode, and the pad-length table for a ramp |
| `adaptive.py` | `Adaptive.h` | comb and line-canceller closed forms, and an FIR system to identify |

### Rules the generated headers follow

* **Every number is `%.17g`**, which is `max_digits10` for a double, so a value round-trips through
  the compiler unchanged and a one-ulp move shows up in a diff.
* **The goldens are scipy's, numpy's, or a documented analytic replica.** They are never this
  library's own output, which would assert only that the code has not changed.
  `legacyCascade.py` and `stateSpace.py` are the two replicas, and each says in its docstring which
  lines of which file it transcribes and why.
* **No date and no library version inside a header.** Either would make a regeneration differ from
  the committed copy for no numerical reason. The versions are printed on stdout instead, and the
  ones this was last generated with are below.
* **Every random draw goes through `numpy.random.default_rng(seed)`** with a seed fixed in
  `grid.py`, one per signal, so that adding a signal later cannot shift the samples already
  committed.
* **Header guards are `goldens_<Name>_h`**, not the plain `<Name>_h` the conventions ask for,
  because `Designer.h` and `Polynomial.h` here sit beside library headers of the same name and a
  test includes both.

### Generated with

    numpy 2.5.0, scipy 1.18.0, python 3.13.14

`requirements.txt` pins those two exactly, and CI installs them from it: under numpy 1.26.4 with
scipy 1.15.3 four of the nine headers came back different in the last digit or two, on 5267 lines
between them. Even under the pins, another platform's libm rounds a few last digits differently
(measured: seven of nine headers on Linux against copies written on Windows), so `--check` compares
the text around the numbers exactly and each number against the largest magnitude on its line, to
1e-8 by default; `filtering.py` and `legacyCascade.py` declare a looser `checkTolerance` because
their expanded high-order polynomials are ill-conditioned by design. The check reports the worst
deviation. Regenerating on the machine that wrote the committed copies leaves `git diff` empty.
