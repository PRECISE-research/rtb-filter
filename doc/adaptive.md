# Adaptive filters

Two classes, for two different situations. `doc/theory.md` derives the equivalent notch and the
step-size bounds; this page is about choosing between them and setting their parameters.

## Which one

| you have | use |
|---|---|
| a known, stable fundamental and `fs/f0` a whole number | `CombFilter` — not adaptive at all, and the cheapest thing here |
| a known, stable fundamental and `fs/f0` not a whole number | `harmonicNotchBank` in `Designer.h` — also not adaptive |
| a fundamental that drifts, and no second channel | `AdaptiveLineCanceller` |
| a reference channel that carries the interference | `LmsFilter` |
| interference with no fixed frequency at all | `LmsFilter`; nothing else here will do it |

Reach for a fixed notch first. An adaptive filter has a settling time, a stability bound and a
passband cost, and none of those is worth paying when the interference sits still.

## `AdaptiveLineCanceller`

Widrow's canceller: it subtracts a sine and a cosine at the mains frequency whose amplitudes are
learnt by LMS, generating the reference pair internally from a phase accumulator. The caller supplies
only the signal — there is no reference electrode and no second channel to record.

```cpp
rtb::filter::AdaptiveLineCanceller<double>::Parameters p;
p.fundamentalHz = 49.87;
p.sampleRateHz  = 2000.0;
p.harmonics     = 3;
p.stepSize      = rtb::filter::lineCancellerStepFromBandwidth(4.0, 2000.0);
rtb::filter::AdaptiveLineCanceller<double> canceller(p);
// per sample:
const double clean = canceller.filter(raw);
```

**Any fundamental is allowed.** 49.87 Hz at 2000 Hz is as exact as 50 Hz, because the reference is
synthesised from a phase accumulator rather than from a delay line. That is the reason to reach for
this rather than a comb, which needs `fs/f0` to be an integer and refuses the pair outright otherwise.

### The parameters

| parameter | default | bound | what it does |
|---|---|---|---|
| `fundamentalHz` | 50 | > 0 | the line frequency |
| `sampleRateHz` | 2000 | > 0 | the stream's rate |
| `harmonics` | 3 | >= 1, and `harmonics*fundamentalHz` below Nyquist | two weights each |
| `stepSize` | 0.002 | `0 < mu < (2 - leakage) / (2*harmonics)` | the notch width |
| `leakage` | 0 | `0 <= leakage < 1` | weight decay per sample |

**Choose `stepSize` from the width you need, not from a convergence-rate argument.** The -3 dB width
of the equivalent notch is `stepSize*fs/pi` hertz, and `lineCancellerStepFromBandwidth(bandwidthHz,
sampleRateHz)` inverts it. A 50 Hz grid holds to about ±0.5 Hz, which asks for a notch several hertz
wide. That formula is the small-`mu` limit: measured 3 dB below unity, the true width is 0.05 % below
it at mu = 5e-4, 0.20 % at 2e-3, 0.50 % at 5e-3, 0.98 % at 1e-2 and 4.6 % at 5e-2. Measured 3 dB
below the lifted passband of the next paragraph instead, the same five cases are 0.05, 0.20, 0.50,
1.01 and 5.17 % *above* the formula, so which reference is meant decides the sign at the wide end.

**A wide notch is not free.** The passband gain is `1/(1 - stepSize*harmonics)` everywhere outside the
notch, measured to ten digits: 1.0526315789 at one harmonic and mu = 0.05, 1.1040547045 at three
harmonics and mu = pi/100 — which is `lineCancellerStepFromBandwidth(20.0, 2000.0)`, a 20 Hz notch —
and 1.3333333333 at five harmonics and mu = 0.05. At the defaults it is 1.006. A force plate carries
a real DC level and an EMG envelope is read as an amplitude, so a notch 20 Hz wide at three harmonics
multiplies both by 1.104. Divide it out, or choose a smaller step.

**The stability bound is enforced, not advised.** `setParameters` refuses a step size at or above
`(2 - leakage)/(2*harmonics)` and names `harmonics`, `leakage` and the expression, because the usual
fix is to ask for fewer harmonics. A step size past the bound is therefore an exception at set-up and
never a filter that runs: three harmonics at mu = 0.34 and five at mu = 0.3 are both refused, and so
is one harmonic at leakage 0.5 and mu = 0.76, each naming the bound it missed. What can be measured
is how little margin is left just inside it. On 6000 samples of unit-variance noise whose own largest
sample is 3.8, the defaults return at most 3.8 — broadband noise passes straight through — while
three harmonics at mu = 0.33, against a bound of 0.33333, swing to 30, and one harmonic at leakage
0.5 and mu = 0.74, against a bound of 0.75, to 20. A second draw of the same noise gives 34 and 24,
so the exact figures belong to the realisation and the order of magnitude does not. Just inside the
bound the loop is stable and barely damped, which is another reason to choose `mu` from the notch
width. Past it the weights would end NaN while the input that produced them is finite, so the
non-finite input policy could not report it — which is why the bound is enforced rather than
documented.

**Leakage** makes the weights decay towards zero with a time constant of `1/leakage` samples, which
keeps them bounded when the interference goes away. It biases the converged amplitude low by
`1/(1 + leakage/stepSize)`: measured on a unit 50 Hz cosine at `stepSize` 5e-3, the converged amplitude
is 0.99802 at leakage 1e-5, 0.98057 at 1e-4 and 0.83484 at 1e-3, against 0.99800, 0.98039 and 0.83333
from that expression. The amplitude ripples at the reference frequency — over 400 consecutive samples
after two million it spans 0.0063 %, 0.063 % and 0.63 % of itself at those three leakages — so those
are readings at one sample and not settled values. A useful value is far below the step size. In `float` the weights keep
`1 - leakage`, which rounds to one below about 1e-7, so a smaller leakage than that does nothing at
all.

### What it does well and badly

With **one** harmonic the canceller is exactly the notch its closed form describes, to 1e-14. With
more than one the harmonics interact — the cross terms between references do not cancel — so the
passband is only approximately a cascade of such notches: measured departure 2.4e-3 at two harmonics
and mu = 0.002, and 2.3e-1 at two harmonics and mu = 0.05. **Cancellation is unharmed**: 50/100/150 Hz
interference on a 2 Hz signal is left at 2.5e-14 of its injected amplitude. Use the closed form to
choose `mu`; do not use it to predict the passband of a multi-harmonic canceller.

On a fundamental drifting ±0.5 Hz with a 20 s period, a 2 Hz notch leaves 32.5 % of the interference
and a 20 Hz notch leaves 5.08 %, against 3.64 % for interference that does not drift at all through
the same notch. That is the trade the width buys.

`getHarmonicAmplitude(h)` and `getHarmonicPhase(h)` report the interference the weights currently
describe, one-based, so `1` is the fundamental. They are useful as a diagnostic: an amplitude that has
not settled is a canceller that has not converged.

## `LmsFilter`

A transversal LMS/NLMS canceller. It takes **two** inputs per sample — the contaminated measurement
and a reference correlated with the interference in it and uncorrelated with the signal being measured
— adapts a `taps`-long FIR from the reference towards the interference, subtracts that estimate, and
returns what is left.

```cpp
rtb::filter::LmsFilter<double>::Parameters p;
p.taps          = 16;
p.stepSize      = 0.5;                                        // NLMS: 0 < mu < 2
p.normalisation = rtb::filter::LmsFilter<double>::Normalisation::Power;
rtb::filter::LmsFilter<double> canceller(p);
// per sample: the return value IS the cleaned signal
const double clean = canceller.filter(measured, reference);
```

The error is the output because the weights move to minimise the mean square error, and the only part
of the measurement the reference can predict is the interference, so what survives the subtraction is
the signal. There is no fixed frequency anywhere in this class: the interference may drift, may be
broadband, and the canceller follows it. Without a reference channel this is the wrong class.

### The parameters

| parameter | default | bound | what it does |
|---|---|---|---|
| `taps` | 32 | >= 1 | the length of the adaptive FIR |
| `stepSize` | 0.5 | NLMS `0 < mu < 2`; LMS `0 < mu < 1/(taps * E[u^2])` | adaptation rate |
| `normalisation` | `Power` (NLMS) | — | which rule, and which step-size convention |
| `leakage` | 0 | `stepSize*leakage < 1` | weight decay per sample |
| `regularisation` | 1e-6 | >= 0 | `eps` in `mu/(eps + ||u||^2)`; NLMS only |
| `powerRefreshInterval` | 4096 | — | how often the running reference power is recomputed exactly |

**`taps` should span the impulse response from the reference sensor to the interference** — the delay
plus the ringing — and nothing longer. Every extra tap is another weight driven only by the signal,
which is gradient noise added to the output for no cancellation in return.

**The two rules carry two different step-size conventions**, and this is the one trap in the class. An
LMS step copied into an NLMS parameter block converges at a quarter of the rate or not at all.
`setParameters` enforces `0 < mu < 2` for NLMS and, for LMS, only `mu > 0`: the upper bound there is
`1/(taps * E[u^2])`, which depends on the reference and so cannot be checked at set-up. The message
names the whole bound; keeping to it is the caller's. NLMS is the default because a step size that
does not have to be re-tuned when the reference gain changes is the one a caller can actually set.

For LMS, `E[u^2]` in the bound is the **long-run** mean square of the reference, not the mean square
of whatever is in the window right now. `getReferencePower()` is the instantaneous window sum: on the
suite's own reference it swings by a factor of 186 from sample to sample, so one reading gives
anything from 0.20 to 38 times the right answer. Average it over a quiet stretch, or compute
`1/(taps * mean(u^2))` from a recording.

**Divergence above the bound is not an error.** The weights grow without limit, reach infinity, become
NaN, and the class keeps running and keeps returning NaN. No throw, no trap, no unbounded loop: it is
IEEE arithmetic doing what it was told. Test `isfinite` on `getWeights()` when the step size is not
known to be safe, or use NLMS.

**`regularisation`** is what stops a silent reference from turning the NLMS step into a division by
zero, so it is a floor on the denominator and belongs well below the reference's own mean square. Far
above it, the step becomes `mu*||u||^2/eps` and a hundredfold `eps` gives a hundredfold smaller weight
vector.

**`powerRefreshInterval`** is not a tuning knob. `||u||^2` is maintained incrementally as
`power += newest^2 - evicted^2`, which is O(1) instead of O(taps) but drifts: over 1e6 samples with 4
taps the running sum ends 4.4e-12 relative from the exact one in `double` and 2.4e-3 away in `float`.
The periodic recompute bounds how long a bad value survives, not how bad it gets — on a reference
spanning six orders of magnitude the worst relative error of the running sum was 2.4e9 with no refresh
and 7.6e7 at the default interval — so a reference with that kind of dynamic range wants a shorter
interval. A running sum that has gone non-finite or negative is recomputed on the spot whatever the
interval says, and that repair is not disableable: a canceller that has silently stopped learning is
not a measurement. `powerRefreshInterval = 0` turns off the *periodic* refresh only, and exists so
that the drift above can be measured.

`resetState()` clears the weights as well as the window, because weights are learned state and a reset
that kept them would be no way back from a diverged run. Keep a copy through `getWeights()` and put it
back with `setWeights()` when a warm start is what you want.

### What it does well

Identifying a known 4-tap FIR from its own reference, worst tap error after 1024 samples: 0 at NLMS
mu = 0.5 in `double`, 2.4e-7 in `float` — one ulp of the largest tap. On a 3 Hz sine at 1 kHz
contaminated by that FIR driven by a correlated reference, NLMS with 4 taps at mu = 0.005 leaves a
residual RMS of 0.0576 against an interference RMS of 3.2233, which is 35 dB of cancellation, while
the sine's own amplitude survives to 0.08 %. That last figure is the one to check on your own data: a
canceller that subtracted everything is not a canceller.

## Deliberately not provided

So that a reader looking for one of these stops looking.

**RLS.** O(taps²) per sample against these classes' O(taps), and it buys its faster convergence with a
forgetting factor and a regularisation policy that both have to be chosen per application. Its
inverse-correlation update is numerically fragile — in `float` it loses the symmetry of that matrix and
diverges — and the sample type here is a template parameter that people do instantiate as `float`.

**Kalman filters and frequency-tracking adaptive notches.** They need a frequency estimator, which is
a second subsystem with its own failure modes and its own tuning. Mains is known to a fraction of a
hertz, and an adaptive canceller's notch is wider than that at any usable step size.

**Affine projection.** It sits between LMS and RLS in both cost and complexity and needs a projection
order, one more parameter with no obvious setting.

**Frequency-domain block LMS.** It needs an FFT, which this library does not take: its one optional
dependency, libtorch, is reached only through `TensorSample.h`, for the tensor filters. A block
algorithm also has a block of latency, which the sample-by-sample contract everything else here keeps
does not.

**A fractional-delay comb.** A fractional delay has a frequency-dependent phase of its own, so the
loop delay differs per harmonic, and with it the effective pole radius and the notch width; the single
bound `0 <= r < 1` that makes `CombFilter` stable by construction stops describing it. That is more
machinery and more failure modes than the two exact alternatives already here.

## Both classes

Both follow the library contract: set-up validates and throws naming the value, the sample loop is
`noexcept` and allocates nothing, distinct objects are safe across threads and one object is not.

Both hold a non-finite input rather than letting it into the weights — `LmsFilter` refuses the whole
pair if either argument is not finite — and `isLastInputFinite()` reports the last sample offered.
Holding also means the reference is not advanced: over a long run of dropouts an
`AdaptiveLineCanceller`'s internal reference slips behind the mains by that many samples and the
canceller has to re-converge. A caller who must keep the reference aligned with a wall clock feeds a
held value rather than a NaN, which is a data-cleaning decision these classes deliberately do not take
on the caller's behalf.

Both are the expensive filters in this library, as designed: `doc/benchmarks.md` records `LmsFilter`
at 32 taps at about 53-57 ns per sample and `AdaptiveLineCanceller` with three harmonics at 115-124
ns, against about 5.5 ns for a `SosFilter`. At 2 kHz that is still 0.024 % of one core.
