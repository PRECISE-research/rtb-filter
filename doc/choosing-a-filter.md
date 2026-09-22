# Choosing a filter

The README table by signal, with the reasons. `doc/theory.md` has the derivations and `doc/adaptive.md`
the two adaptive classes.

## Markers, joint angles, joint moments

A low-pass Butterworth at 6 Hz is the default in this field because that is where the power in a
normal gait trajectory stops and the marker-reconstruction noise starts; Winter's textbook is where
the 6 Hz comes from, and it is a starting point and not a constant of nature. Fast movements, impacts
and children walking all put real content above it. Check with `freqz` on your own recording rather
than inheriting the number.

```cpp
rtb::filter::SosFilter<double> lowPass(rtb::filter::butterworthLowPass<double>(2, 6.0, sampleRateHz));
```

**Order 2 live, order 4 offline** is the usual split. Order 2 costs 37.5 ms of lag at 6 Hz and order 4
costs 69.3 ms; offline, a forward-backward pass has no lag at all and a steeper design costs nothing
but arithmetic.

**Unwrap angles before you filter them.** These are linear filters on a scalar. A joint angle that
jumps from +pi to -pi is filtered like any other jump, and the output swings through the whole range
on its way across. Unwrap the sequence first — this library does not do it for you, and cannot, because
it never sees more than one sample at a time.

If you need velocity or acceleration as well, see the variable-rate section below: differentiating a
filtered signal afterwards re-introduces the noise the filter removed, and `StateSpaceFilter` produces
the derivatives inside the filter instead.

## Recorded data with no lag wanted

Filter forwards, then backwards. The two phase responses cancel exactly, so a feature in the output
sits where it sat in the input — which matters when you are going to read an event time off it.

```cpp
rtb::filter::SosFilter<double> f(rtb::filter::butterworthZeroLagLowPass<double>(4, 6.0, sampleRateHz));
const std::vector<double> y = f.filtfilt(recorded);
```

`butterworthZeroLagLowPass` designs at `cutoffHz / multiPassCutoffCorrection(order, 2)`, so that the
**forward-backward result** is 3 dB down at the cutoff you asked for. Run that design through a single
pass and you have a filter with the wrong cutoff, deliberately wider than you asked for.

Two things to check before trusting the ends of the result: the default pad length is scipy's rule of
thumb and reproduces a *trend* across the boundary only to a couple of per cent (`doc/theory.md` has
the measured table — lengthen the pad if your recording ends on a ramp), and `filtfilt` is not causal,
so it cannot be streamed at all.

## Force plates and anything with a meaningful DC level

Whatever you do here, **do not use a notching comb**. Both notching comb forms have an exact zero at
DC — it is the `k = 0` member of the harmonic series, and there is no way to keep it while keeping the
others — so a comb removes the mean of the trace while leaving it looking perfectly plausible. A
constant 700 N decays geometrically towards nothing: through the 50 Hz comb at 2000 Hz with the
default feedback of 0.98 it is at 2.9e-2 after 20 000 samples and 3.4e-24 after 120 000.

For mains on a force plate use `harmonicNotchBank`, whose DC gain is exactly 1 because every section
in it has unit DC gain. For general smoothing a low-pass is fine: a Butterworth low-pass has gain 1 at
DC by construction.

The same warning applies to a high-pass. Use one on a force trace only if you mean to remove its
baseline.

## EMG

The usual chain is band-pass, rectify, low-pass:

```cpp
using namespace rtb::filter;
SosFilter<double> bandPass(butterworthBandPass<double>(2, 20.0, 450.0, sampleRateHz));
SosFilter<double> envelope(butterworthLowPass<double>(2, 6.0, sampleRateHz));
// per sample:
const double linear = std::abs(bandPass.filter(raw));
const double activation = envelope.filter(linear);
```

The 20 to 450 Hz band is the SENIAM and ISEK recommendation: below 20 Hz is movement artefact and
electrode-cable noise, above 450 Hz is mostly instrumentation noise, and the surface EMG power is
between. Raise the low edge towards 30 Hz if the recording has heavy motion artefact, and lower the
top edge if the sample rate does not leave room for it — `butterworthBandPass` refuses a band edge at
or above Nyquist rather than folding it down.

`prototypeOrder` 2 gives four poles and two sections; that is the common choice and costs 12.1 ms of
group delay at the 20 Hz edge and 0.9 ms at 100 Hz on a 2 kHz stream.

The envelope cutoff is the one that decides what the result means. 6 Hz is a smoothing envelope
comparable with the joint kinematics it will be regressed against; 2 Hz or below is a slow activation
estimate; above about 10 Hz it stops being an envelope. Rectification is `std::abs`, not a filter, and
it belongs between the two.

For many channels at once — an eight- or sixteen-electrode amplifier — use `SosFilterBank`, one bank
for the band-pass and one for the envelope. It holds one copy of the coefficients for the whole array
instead of one per channel, and its state is two flat arrays rather than a `std::vector` inside each
of 256 objects. The arithmetic per sample is identical: the bank is bit for bit what independent
`SosFilter`s give.

## Mains interference

Three tools, and which one applies is decided by two questions.

**Is `sampleRateHz / fundamentalHz` a whole number?** If it is — 50 Hz at 1000 Hz or 2000 Hz, 60 Hz at
1200 Hz — a `CombFilter` takes out the fundamental and its whole harmonic series for the cost of one
biquad. A 50 Hz notch bank at 2000 Hz needs nineteen sections to cover everything below Nyquist —
the twentieth harmonic is 1000 Hz, which is Nyquist itself and is dropped — while a comb needs two
forty-sample delay lines and three multiplies. If it is not — 60 Hz at 1000 Hz gives 16.667 —
`setParameters` throws rather than rounding, naming the nearest fundamental that does divide, and
`harmonicNotchBank` is the answer:

```cpp
rtb::filter::SosFilter<double> notches(
    rtb::filter::harmonicNotchBank<double>(49.87, 30.0, sampleRateHz, 5));
```

It places each notch at its own frequency with its own pre-warp, so nothing has to divide evenly, and
it drops any harmonic at or above Nyquist rather than folding it down.

**Does the fundamental drift?** A grid holds to about ±0.5 Hz, and a fixed notch narrow enough to be
harmless is also narrow enough for the interference to walk out of it. `AdaptiveLineCanceller` follows
it, needs no reference channel, and accepts any fundamental. It costs a settling time of roughly
`1/stepSize` samples and lifts the passband by `1/(1 - stepSize*harmonics)`.

**Do you have a reference channel?** If the interference is recorded somewhere it can be predicted
from — a spare electrode, an accelerometer on the frame, a stimulator's drive current — `LmsFilter`
subtracts it without assuming it is a sinusoid at all. That is the only one of the three that handles
interference with no fixed frequency.

Whatever you use, measure what is left. A canceller that has quietly stopped adapting and a notch that
the mains has walked out of both look like a filter that is working.

## Variable-rate streams, and derivatives

`StateSpaceFilter` is for a stream whose samples do not arrive at a fixed rate, and for when you want
velocity and acceleration as well as the filtered value. It filters each sample against whatever step
its timestamps say, without resampling first, and its derivatives are derivatives of the *filtered*
signal produced inside the filter — not a difference taken afterwards of an output that has already
been smoothed, which is how noise gets back in.

```cpp
rtb::filter::StateSpaceFilter<double> f({ .cutoffHz = 6.0 });
// per sample, with a step rather than an epoch timestamp:
f.filterTimeStep(value, dtSeconds);
const double q   = f.getFilteredValue();
const double qd  = f.getFilteredFirstDerivative();
const double qdd = f.getFilteredSecondDerivative();
```

It is a second-order Butterworth, so it is 3.0103 dB down at its cutoff and costs the order-2 lag:
37.5 ms at 6 Hz. Read `doc/real-time.md` on timestamps before feeding it epoch-sized ones.

For a stream that *does* arrive at a fixed rate and needs no derivatives, a `SosFilter` is the better
answer: any order you like, a design you can check against scipy, and a cheaper sample loop.

## Checking a design

```cpp
const rtb::filter::FrequencyResponse r = rtb::filter::freqz(design);
// r.frequencyHz, r.gainDb, r.phaseRad, 512 points, log-spaced from fs/1e4 to Nyquist
```

The log grid is the default because of what these filters are: a 6 Hz low-pass at 1 kHz does
everything interesting in the bottom one per cent of the band, and the log grid puts 246 of its 512
points below the cutoff where a one-point-per-hertz linear grid puts five. Use `Spacing::Linear` for
anything with structure repeating at a fixed spacing — a notch bank, a comb — where a log grid crowds
the first harmonic and starves the twentieth.

`groupDelaySeconds(r, index)` gives the lag at a grid point. The phase is unwrapped along the grid, and
is a quiet NaN wherever the magnitude is at the -400 dB floor, because a transmission zero has a
magnitude and no phase.

## There are no presets here

This library ships no `emgFilter()`, no `markerFilter()`, no `gaitDefaults` namespace, and that is a
decision rather than an omission.

A preset hides the two numbers that decide what a result means — the cutoff and the order — behind a
name that cannot state its own assumptions. Sample rates differ, populations differ, tasks differ, and
a 6 Hz marker cutoff that is right for adult overground walking is wrong for a drop landing. Worse, a
preset makes those choices invisible in the method section of the paper that used it, and a filter
cutoff is a result-shaping decision that belongs in writing.

What this library offers instead is that every design function names its arguments, `freqz` will show
you what you got, and `doc/theory.md` records the measured behaviour of every design in it. Write the
cutoff down at the call site, where the next reader will see it.

## What is out of scope

Stated so that a reader looking for one of these stops looking: RLS, Kalman filters, frequency-tracking
notches, FFT-based or frequency-domain methods, SIMD intrinsics, fractional-delay combs, a unit-typed
`Hz`, and Python or MATLAB bindings. `doc/adaptive.md` gives the reasons for the adaptive ones.
