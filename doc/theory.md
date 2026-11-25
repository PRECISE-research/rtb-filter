# Theory

The formulas as they are implemented, and the measurements behind the choices. Everything here is
reproducible from the library: the figures were taken by driving the shipped code, and the golden
comparisons come from `scipy` and `numpy` through `tools/generateGoldens.py`.

## The bilinear transform and pre-warping

Every design in this library starts as an analog prototype and becomes a digital filter through the
bilinear transform, `s = (2/h)*(1 - z^-1)/(1 + z^-1)` with `h = 1/fs`. It maps the whole imaginary
axis onto the unit circle, so a stable analog filter becomes a stable digital one, and it does that by
compressing the frequency axis: an analog frequency `W` lands at a digital frequency `w` with

    W = (2/h) * tan(w/2)

Nothing is exact about the correspondence except at DC. What pre-warping does is make it exact at
*one chosen frequency* as well: design the analog prototype at `W = (2/h)*tan(pi*fc/fs)` rather than
at `2*pi*fc`, and the cutoff comes out at `fc` after the transform. In the biquad designers that
appears as `K = tan(pi*fc/fs)` doing duty for the normalised analog frequency, which is why every
second-order low-pass section reads

    b = {K^2, 2K^2, K^2} / (1 + K/Q + K^2)
    a = {1, 2(K^2 - 1), 1 - K/Q + K^2} / (1 + K/Q + K^2)

and the high-pass with the same poles reads `b = {1, -2, 1} / (1 + K/Q + K^2)`.

The correction is not cosmetic. Without it a 300 Hz design on a 1 kHz stream turns over at 240.6 Hz.
At the ratios biomechanics normally works at — a 6 Hz cutoff on a 1 kHz stream is `fc/fs` = 0.006 —
the warping is worth about a tenth of a per cent, and it still costs nothing to correct.

## Why a cascade of identical sections is not a Butterworth

Running the same second-order Butterworth section `N` times gives

    |H(w)|^(2N) = [ 1 + (w/wc)^4 ]^(-N)

which is 3.0103 dB down *per section* at `wc`, not 3.0103 dB down in total. Its real half-power point
is at `wc * (2^(1/N) - 1)^(1/4)`. Measured on this library at `fc` = 6 Hz, `fs` = 1000 Hz:

| sections | gain at 6 Hz | true -3 dB point |
|---|---|---|
| 1 | -3.0103 dB | 6.0000 Hz |
| 2 | -6.0206 dB | 4.8137 Hz |
| 3 | -9.0309 dB | 4.2844 Hz |
| 4 | -12.0412 dB | 3.9574 Hz |

This is what `butter` did before 1.0, and it is a real filtering idiom — repeated identical low-pass
passes are how Winter's textbook describes filtering marker data — so it is kept, as
`cascadedButterworthLowPass(sections, fc, fs)`. What it is not is a Butterworth of order `2*sections`,
and the name now says so.

## Butterworth pole placement, and the odd-order term

An Nth-order Butterworth has its analog poles evenly spaced on the left half of a circle. Taken as
conjugate pairs, each pair is one second-order section with damping ratio

    zeta_k = cos( pi*(2k + 1 + (N mod 2)) / (2N) ),   k = 0 .. floor(N/2) - 1

and quality factor `Q_k = 1/(2*zeta_k)`. An odd order has one pole left over — a single real one —
which becomes a first-order section, carried in a `BiquadCoefficients` with `b2 = a2 = 0`.

| order | zeta per pair (lowest Q first) | first-order section |
|---|---|---|
| 1 | — | yes |
| 2 | 0.707107 | no |
| 3 | 0.500000 | yes |
| 4 | 0.923880, 0.382683 | no |
| 5 | 0.809017, 0.309017 | yes |
| 6 | 0.965926, 0.707107, 0.258819 | no |
| 7 | 0.900969, 0.623490, 0.222521 | yes |
| 8 | 0.980785, 0.831470, 0.555570, 0.195090 | no |

The `(N mod 2)` term is the part half the published biquad tables leave out, and it is right for even
`N` and wrong for odd `N`, because an odd order offsets its pairs by half a step to make room for the
real pole. With the correct first-order section still in front, the version without that term puts
`|H(fc)|` at -7.7815 dB for N = 3, -10.0000 dB for N = 5 and -11.4613 dB for N = 7, against -3.0103 dB.

The sections are ordered with the first-order one first and then the pairs in increasing Q, which
keeps the intermediate signal at the scale of the input for as long as possible — worth having when
`T` is `float`, free when it is `double`.

**A `float` low-pass needs `fc/fs` of at least 1e-3.** A low-pass section's gain at DC is
`(b0 + b1 + b2) / (1 + a1 + a2)`, and at a low cutoff both sums are differences of coefficients near 1
and 2 that come to about `(pi fc/fs)^2`. Rounding the coefficients to `float` moves each sum by about
one unit in its last place, so the gain is off by about `epsilon / (pi fc/fs)^2` while every section
is still stable. The low-pass designers refuse a section whose DC gain is more than 1% off once
rounded. Over orders 1 to 10 no design at or above `fc/fs` = 1e-3 is refused, and the highest refusal
measured is at 4.6e-4; below that, whether a given cutoff is refused depends on how its coefficients
happen to round, so a sweep of cutoffs throws here and there. Below the floor, design in `double`.

### Band-pass and band-stop

`butterworthBandPass(prototypeOrder, lowHz, highHz, fs)` transforms the low-pass prototype poles
before the bilinear step, so a prototype of order N gives 2N poles and N sections, which is
`scipy.signal.butter(N, [low, high])`'s convention. With `Wl = tan(pi*lowHz/fs)`,
`Wh = tan(pi*highHz/fs)`, `w0^2 = Wl*Wh` and `BW = Wh - Wl`, each prototype pole `p` becomes two
roots `a +- sqrt(a^2 - w0^2)` with `a = BW*p/2` for a band-pass and `a = BW/(2p)` for a band-stop.

The case to get right is the odd prototype order. Every *complex* prototype pole contributes two
transformed roots that belong to two different sections, one each with its conjugate; the single
*real* pole of an odd order contributes two roots that belong to the **same** section,
`den = {1, -(z1 + z2), z1*z2}`. Dropping one of them — which is what falls out of writing the loop the
obvious way — costs a pole. On a narrow band the two roots are already a conjugate pair and the two
spellings agree exactly, which is why the mistake survives any test that only looks at narrow bands.
On a wide one it does not: 0.5 to 6 Hz at 100 Hz comes out +3.8997 dB at the lower edge and -9.9203 dB
at the upper, against -3.0103 dB at both for the shipped design.

## Second-order sections versus one polynomial

A cascade is never multiplied out into a single numerator and denominator, and that is the single most
consequential decision in the library. The coefficients of an expanded narrow-band high-order design
span twenty orders of magnitude, and a double cannot hold their differences. Measured on this library,
DC gain after a unit step through a 6 Hz Butterworth low-pass at 2000 Hz, the same design run as
sections and expanded into one polynomial and run in direct form II transposed:

| order | 500 samples | 4 000 | 40 000 | 200 000 |
|---|---|---|---|---|
| 4, expanded | 0.973187 | 1.000000 | 1.000000 | 1.000000 |
| 6, expanded | 0.970250 | 1.0000432 | 1.0000427 | 1.0000386 |
| 8, expanded | 1.06935 | 0.709020 | 0.813040 | 0.896513 |
| 10, expanded | -27.005 | 1.33e+39 | NaN | NaN |
| 8, as sections | 1.109751 | 0.9999998 | 1.000000 | 1.000000 |
| 10, as sections | 1.156765 | 1.0000007 | 1.000000 | 1.000000 |

The order-8 expanded form does not converge on a wrong answer, which would at least be a bias; it
wanders, and which value you get depends on how long you ran it. Order 10 diverges outright. The same
design in sections settles on 1 in every case, because there every coefficient is of order one.
`scipy.signal.lfilter` on the same coefficients reproduces the same loss, so this is the
representation and not the recursion.

Root-finding an expanded polynomial is the same ill-conditioning arriving through a different door:
`numpy.roots` on the expanded order-8 denominator of that design reports a maximum pole radius of
1.0029 where the sections' own poles are at 0.99633, so the root finder calls a stable filter
unstable. Stability is therefore checked per section, by the Jury condition `|a2| < 1` and
`|a1| < 1 + a2`, which is exact and needs no root-finding at all. Checked against 400 000 random
`(a1, a2)` pairs: no mismatches, and no section whose poles reach the unit circle is ever called
stable.

The same holds for a frequency response. `freqz` evaluates a cascade as the product of its section
responses. Measured on the golden 6th-order 0.5 Hz low-pass at 1000 Hz, the product agrees with
`scipy.signal.sosfreqz` to 1.2e-10 dB, while the same design expanded and evaluated by Horner reports
-13.2 dB at 0.1 Hz, where the design is flat — and -5.5 dB if the sections are multiplied out in the
reverse order, which is how little the expanded coefficients are worth.

What this means for a caller: **design as sections; expand only to look at the numbers.**
`SosFilter::toTransferFunction()` exists for printing coefficients and comparing against a published
design, and says in its own comment not to filter with the result. `DirectFormFilter` is the right
structure for an FIR of any length and for a hand-pasted `(b, a)` pair up to about order 6 — which
covers what people paste out of MATLAB — and nothing above that.

## Zero-phase filtering and the multi-pass cutoff correction

Filtering a recording forwards and then backwards cancels the phase response exactly: the two passes
contribute `arg H(w)` and `-arg H(w)`. The price is that it is not causal and cannot be streamed, and
that the magnitude is applied twice, so a design that is 3.0103 dB down at `fc` is 6.02 dB down there
after a `filtfilt`.

The correction is an analog identity. Asking for `|H|^passes = 1/sqrt(2)` at `fc` with
`|H|^2 = 1/(1 + (f/fc)^(2*order))` gives a factor the cutoff must be **divided** by before the design
is made:

    C = (2^(1/passes) - 1)^(1/(2*order))

`C` is below 1, so the design is made wider than the cutoff asked for and the passes narrow it back.
`multiPassCutoffCorrection(2, 2)` is 0.802243, which is the 0.802 in Winter's textbook.
`butterworthZeroLagLowPass(order, fc, fs)` applies it for two passes so that the forward-backward
result, and not the single pass, is 3.0103 dB down at `fc`.

It is an analog identity, and the bilinear transform warps the frequency axis, so where it is
applied matters. `butterworthZeroLagLowPass` applies it to the pre-warped frequency, which is the
analog one: it designs at the cutoff `fc'` with `tan(pi fc'/fs) = tan(pi fc/fs) / C`, and the two
passes are then 3.0103 dB down at `fc` for any `fc/fs`, to rounding.

Dividing the cutoff **in hertz** by `C` and designing at `fc / C`, which is how the 0.802 is usually
applied by hand, is exact only in the limit of a small `fc/fs`. Measured combined gain at the cutoff
for that, designs at 6 Hz on a 1000 Hz stream (`fc/fs` = 0.006):

| order | two passes | four passes |
|---|---|---|
| 1 | -3.00945 dB | -3.00749 dB |
| 2 | -3.00963 dB | -3.00860 dB |
| 4 | -3.00971 dB | -3.00895 dB |
| 6 | -3.00973 dB | -3.00904 dB |

The residue is a function of the ratio, the order *and* the pass count, so it needs all three to be
quoted. At `fc/fs` = 0.001 the same eight cases lie between -3.01022 and -3.01028 dB, which is the
analog identity to five decimals. At 0.02 they have spread out: the two-pass order-2 design is
-3.00287 dB, 0.0074 dB off the 3.0103 it asked for, and the worst of the eight, order 1 over four
passes, is -2.97910 dB, 0.031 dB off. It grows quickly from there: two passes of an order-4 design
are -2.94 dB at `fc/fs` = 0.06, which is 6 Hz on a 100 Hz stream, and -2.17 dB at 0.2. `passes = 1`
gives exactly 1, so the correction is safe to apply unconditionally.

### Padding, and what it does not buy

`SosFilter::filtfilt` is `scipy.signal.sosfiltfilt` formula for formula: the signal is extended by
`padLength` samples at each end, each pass is seeded with the steady state for the first sample it
sees, and the padding is stripped at the end. Odd padding — reflecting the signal through its own end
point — is the only mode that continues a *trend* across the boundary rather than folding it back.

The default `padLength` is scipy's own `3*(2*sections + 1 - min(#{b2 == 0}, #{a2 == 0}))`, which is a
rule of thumb and not a bound on anything. A 2000-sample ramp of slope 0.01, spanning 0 to 19.99,
through a 6 Hz order-4 low-pass at 1000 Hz:

| padLength | worst \|y - ramp\| | per cent of the span |
|---|---|---|
| 15 (the default here) | 0.543172 | 2.72 % |
| 100 | 0.044646 | 0.22 % |
| 500 | 0.000168774 | 0.00084 % |
| 1000 | 1.07865e-07 | 5.4e-07 % |

Those are scipy's numbers as much as this library's. A **constant** input is exact at any pad length —
700 comes back to within 3.2e-10 — because the steady-state seeding is exact for a constant. If your
recording has a trend at its ends and you care about the last centimetre of it, lengthen the pad.

The same formulas run at `torch::Tensor`, and each pass's seed keeps its gradient: seeding from a
sample that is a function of the signal and detaching it would make the gradient wrong within a
transient of both ends. [tensor.md](tensor.md) has the numbers.

One place where this is deliberately not scipy: every pass goes through `filter()`, which holds its
last valid output for a non-finite sample, so a NaN in the middle of a signal leaves every output
finite here where `scipy.sosfiltfilt` returns all NaN.

## Steady-state initialisation

A recursive filter started from rest spends its first samples climbing from zero, which on a signal
with a real DC level is a large transient in the units of the measurement. Setting
`y[n] = y[n-1] = y` and `x[n] = x0` in the difference equation and solving gives the fixed point the
recursion would have reached:

    y  = x0 * (b0 + b1 + b2) / (1 + a1 + a2)        the DC gain times the input
    s1 = (b1 + b2)*x0 - (a1 + a2)*y
    s2 = b2*x0 - a2*y

for one section, and the obvious generalisation over the whole state for `DirectFormFilter`. For
`x0 = 1` this is `scipy.signal.lfilter_zi` and `scipy.signal.sosfilt_zi` for the same coefficients; the
two agree to 4.4e-16 over the golden designs, and bit for bit for the direct form.

In a cascade the seeding is **chained**: section k is seeded with the steady *output* of section k-1,
not with `steadyValue`, because that is what section k actually sees. Seeding every section with the
same value would be right only for a cascade whose sections each have unit DC gain, which no
Butterworth above order 2 has.

What it removes, measured on a constant 700 N through a 6 Hz second-order Butterworth at 1 kHz: from
rest the first output is 0.2422, the mean absolute error over the first 100 samples is 281.53 N, and
index 88 is the first sample within 0.1 % of 700. Seeded, the worst error over 400 samples is
1.2e-10.

`pass()` still defaults to `InitialState::Zero`, because that is what a streaming filter does and it
is the only choice under which an offline pass and a live loop agree sample for sample. Changing the
default silently would move the first hundred samples of every result anyone has ever produced with
this library.

## The state-space filter

`StateSpaceFilter` is the variable-timestep second-order low-pass of van den Bogert et al. (2013). It
is a mass-spring-damper driven by the input `u`:

    y'  = yd
    yd' = a*(u - y) - b*yd,      a = w0^2,  b = sqrt(2)*w0

The damping ratio is `b/(2*sqrt(a)) = 1/sqrt(2)`, which is what makes it a second-order Butterworth
rather than a critically damped filter. `y` is the filtered value and `yd` the filtered first
derivative — derivatives of the *filtered* signal, produced inside the filter, not a difference taken
afterwards of an output that has already been smoothed. That is the reason to reach for this class.

### One trapezoidal step

Writing `uMid` for the input averaged over the step and solving the two implicit equations together:

    den   = 4 + 2*h*b + h*h*a
    y [n] = [ (4 + 2*h*b - h*h*a)*y[n-1] + 4*h*yd[n-1] + 2*h*h*a*uMid ] / den
    yd[n] = [ -4*h*a*y[n-1] + (4 - 2*h*b - h*h*a)*yd[n-1] + 4*h*a*uMid ] / den

`h` is whatever the caller's timestamps say it is, which is the whole point of the class: a stream
whose samples arrive at irregular times is filtered without being resampled first. The price is that
the coefficients are rebuilt whenever `h` changes.

### Why the previous raw input and not the previous output

`uMid` is the new sample averaged with the previous **raw input**. Before 1.0 it was averaged with the
previous filtered **output**, which is a different filter altogether: substituting the output into its
own input term adds a pole, and the result is critically damped at `cutoffHz/sqrt(2)` instead of
Butterworth at `cutoffHz`. Measured on this library at 6 Hz on a 1 kHz stream, that filter was
9.5936 dB down at the cutoff it had been asked for, turned over at 2.7051 Hz — 0.4509 times the
cutoff — and had twice the group delay. `Mode::Legacy` is that recursion, kept for callers reproducing
published results.

### The acceleration

The second derivative is the right-hand side of the second state equation itself, evaluated at the new
state and the **current** raw input:

    ydd = a*(value - y) - b*yd

not a backward difference of `yd`. Measured against the analytic response of a filtered 1 Hz sine at a
20 Hz cutoff and 1 kHz: 6.58e-6 relative for the state equation, 3.14e-3 for the backward difference
and 1.26 for a midpoint form. It also removes a `0/0`: a repeated timestamp makes `h = 0`, which a
difference cannot divide by, and the state equation can — the acceleration stays finite and the value
and first derivative stay exactly where they were.

### Pre-warping and group delay

`w0` is `2*pi*cutoffHz` warped through the discretisation, `w0 = (2/h)*tan(pi*cutoffHz*h)`, so the
digital cutoff is the one that was asked for. Without it the cutoff lands low by
`tan(pi*f0*h)/(pi*f0*h)`: 300 Hz at 1 kHz turns over at 240.6 Hz, and 6 Hz at 100 Hz at 5.93 Hz.

A second-order Butterworth delays its passband at DC by `sqrt(2)/(2*pi*f0)` = `0.225079/f0` seconds
— 37.513 ms at 6 Hz, which is exactly what `butterworthDcGroupDelay(2, 6.0)` returns for the biquad
designers. The paper quotes 0.22/f. The bilinear transform preserves the DC group delay exactly (the
analog delay is multiplied by `dW/dw` and divided by the same factor when the sample period is put
back in), so without pre-warping the discretisation cannot change it. Measured on the shipped filter
as the steady lag of a slow ramp, the product of that delay and the cutoff is 0.225079 with
pre-warping off at every ratio tried, and with it on 0.225052 at `f0/fs` = 0.006, 0.223225 at 0.05,
0.194650 at 0.2 and 0.154123 at 0.3: pre-warping trades some of the delay for a cutoff that is
exactly where it was asked for, and the trade only becomes visible well above the ratios this filter
is normally used at. Group delay *rises* across the passband, so a figure read off the phase slope at
a fraction of `f0` rather than at DC comes out a couple of units in the fourth decimal higher.

### Reseeding on a long gap

The tangent above has no meaning once `cutoffHz*h` reaches 0.5, and a gap that long is a normal event
in a real-time stream — a dropped connection, a device that stopped and started. Rather than throw
from a sample loop that is otherwise `noexcept`, the filter starts again from that sample as it does
from a first one: the output is the input and both derivatives are zero. `wasLastSampleSeeded()`
reports it, which matters because a stream arriving at twice the cutoff or slower reseeds at every
sample and is then not being filtered at all, while looking exactly like a filter that is working.

## Comb filters

A delay of `D = fs/f0` samples gives a feature at DC and at every multiple of `fs/D` up to Nyquist,
for the arithmetic of a single biquad — three multiplies and two adds a sample, whatever `D` is. What
grows with `D` is the memory, not the work: `CombFilter` holds two `D`-sample lines, the input
history and the output history, for every form. With `z^-D` the delay and `r` the feedback:

| form | response | H(z) |
|---|---|---|
| Feedback | Notching | `((1+r)/2) * (1 - z^-D) / (1 - r*z^-D)` |
| Feedback | Peaking | `((1-r)/2) * (1 + z^-D) / (1 - r*z^-D)` |
| Feedforward | Notching | `(1 - z^-D) / 2` |
| Feedforward | Peaking | `(1 + z^-D) / 2` |

The feedback forms have `D` poles at the `D`th roots of `r`, so every pole sits on a circle of radius
`r^(1/D)` and the filter is stable exactly for `0 <= r < 1`. There is nothing to root-find. The
feedforward forms have no poles at all, are exactly linear phase, and delay by `D/2` samples; their
`|H|` is `|sin(wD/2)|` or `|cos(wD/2)|`, a lobe between nulls rather than a flat passband.

The -3 dB width of one feedback null is `(1-r)*f0/pi`, and that is a small-`(1-r)` design formula, not
an identity. Measured against the exact transfer function at f0 = 50 Hz, fs = 2000 Hz, D = 40:

| r | true width | `(1-r)*f0/pi` | error |
|---|---|---|---|
| 0.90 | 1.67377 Hz | 1.59155 Hz | 5.17 % |
| 0.95 | 0.81600 Hz | 0.79577 Hz | 2.54 % |
| 0.98 | 0.32151 Hz | 0.31831 Hz | 1.01 % |
| 0.99 | 0.15995 Hz | 0.15915 Hz | 0.50 % |

The feedforward width is exactly `f0/2`, whatever the formula would say.

**`D` must be a whole number.** A comb's delay is an integer number of samples, so 50 Hz at 1000 Hz
(D = 20) works and 60 Hz at 1000 Hz (D = 16.667) does not; `setParameters` throws, naming the ratio,
how far it is from a whole number, and the nearest fundamental that does divide. The obvious repair, a
Thiran or Lagrange fractional delay in the feedback path, is deliberately not implemented: a
fractional delay has a frequency-dependent phase of its own, so the loop delay differs per harmonic,
and with it the effective pole radius and the notch width, and the single bound `0 <= r < 1` stops
describing the filter. `harmonicNotchBank` handles a fixed arbitrary fundamental and
`AdaptiveLineCanceller` one that drifts.

**Both notching forms have an exact zero at DC**, because DC is the `k = 0` member of the harmonic
series and there is no way to keep it while keeping the others. A constant input does not settle on a
small number, it decays geometrically towards nothing, at a rate set by `D` and `r`: 700 N through
the 50 Hz comb at 2000 Hz with the default feedback of 0.98 is down to 2.9e-2 after 20 000 samples
and 3.4e-24 after 120 000, and through the 50 Hz comb at 1000 Hz, where `D` is 20, it is at 1.2e-6
after 20 000.
For a force plate trace, a joint angle, or anything else whose absolute level is the measurement, use
`harmonicNotchBank`, whose DC gain is exactly 1 because every RBJ notch section has unit DC gain.

## The adaptive line canceller

Widrow's canceller subtracts a sine and a cosine at the mains frequency whose amplitudes are learnt by
LMS, with the reference pair generated inside the filter:

    y[n]   = sum_h ( wc_h[n] cos(h w0 n) + ws_h[n] sin(h w0 n) )
    e[n]   = x[n] - y[n]
    w[n+1] = (1 - leakage) w[n] + 2 mu e[n] r[n]

For **one** harmonic this is not an approximation of a notch, it is one. The products that normally
make an LMS loop time-varying cancel, because `cos(w0 n)cos(w0(n+1)) + sin(w0 n)sin(w0(n+1)) = cos(w0)`
for every `n`, and the loop reduces to the linear time-invariant

                z^2 - 2 z cos w0 + 1
    H(z) = ------------------------------------
           z^2 - 2(1-mu) z cos w0 + (1 - 2 mu)

Driving a one-harmonic canceller with 4000 samples of white noise from rest and running the same
samples through that transfer function, the two sequences agree to 3.4e-14 at mu = 0.002, 2.1e-14 at
0.01 and 1.1e-14 at 0.05. With more than one harmonic the cross terms between references do not
cancel, so a cascade of such notches is only an approximation of the passband — use the closed form to
choose `mu`, not to predict the passband of a multi-harmonic canceller.

The -3 dB width of the equivalent notch is `mu*fs/pi`, again a small-`mu` limit: measured against an
absolute `1/sqrt(2)`, the true width is 0.05 % below it at mu = 5e-4, 0.20 % at 2e-3, 0.50 % at 5e-3,
0.98 % at 1e-2 and 4.6 % at 5e-2. Which reference is meant matters at the wide end, because the
passband this notch sits in is not at 1: measured 3 dB below the lifted passband instead, the same
five cases come out 0.05, 0.20, 0.50, 1.01 and 5.17 % *above* `mu*fs/pi`. The width is also not
symmetric about `f0` — at mu = 5e-2 the upper half is 17.4 Hz and the lower 12.9 Hz — so both edges
have to be found rather than one doubled. The passband gain is `1/(1 - mu*harmonics)` everywhere
outside the notch, and the stability bound is
`0 < mu < (2 - leakage)/(2*harmonics)`. `doc/adaptive.md` has what those mean for choosing parameters.

## LMS and NLMS step-size bounds

`LmsFilter` adapts an FIR from a reference channel towards the interference in a measurement and
returns what is left. The two rules carry two different step-size conventions, which is the one trap
in the class:

    Normalisation::None  (LMS)    w[k] <- leak*w[k] + 2*mu * e[n] * u[n-k]
                                  stable for 0 < mu < 1/(taps * E[u^2])

    Normalisation::Power (NLMS)   w[k] <- leak*w[k] + mu/(eps + ||u||^2) * e[n] * u[n-k]
                                  stable for 0 < mu < 2

`E[u^2]` in the LMS bound is the **long-run** mean square of the reference, not the mean square of
whatever is in the tap window right now. On the golden reference the instantaneous window power swings
by a factor of 186 from sample to sample, so reading the bound off one sample of
`getReferencePower()` gives anything from 0.20 to 38 times the right answer; the time average gives
0.25595 against the exact 0.25536, a difference of 0.23 % which is the first `taps-1` partial windows
reading low. Measured on a 4-tap identification of a known FIR, LMS at mu = 0.2 — 78 % of the bound —
still identifies the system to 1e-9 after 10240 samples, and at mu = 0.3 the weights and the output
are non-finite. The factor 2 is the derivative of `e^2` and is the original spelling of the rule; it is
what makes the bound `1/(taps*E[u^2])` and not twice that.

Divergence above the bound is not an error condition. The weights grow, reach infinity, become NaN,
and the class keeps running and keeps returning NaN: that is IEEE arithmetic doing what it was told.
Test `isfinite` on `getWeights()` when the step size is not known to be safe, or use NLMS, whose bound
does not depend on the data.

## References

* van den Bogert AJ, Geijtenbeek T, Even-Zohar O, Steenbrink F, Hardin EC (2013). A real-time system
  for biomechanical analysis of human movement and muscle function. *Medical & Biological Engineering
  & Computing* 51(10):1069-1077. doi:10.1007/s11517-013-1076-z — the state-space filter.
* Winter DA (2009). *Biomechanics and Motor Control of Human Movement*, 4th edition. Wiley — the
  6 Hz marker default and the dual-pass cutoff correction, whose factor for a second-order filter is
  the 0.802 computed above.
* Bristow-Johnson R. *Cookbook formulae for audio EQ biquad filter coefficients* — the notch and peak
  biquads, in the `alpha = sin(w0)/(2Q)` form used in `Designer.h`.
* Widrow B, Glover JR, McCool JM, Kaunitz J, Williams CS, Hearn RH, Zeidler JR, Dong E, Goodlin RC
  (1975). Adaptive noise cancelling: principles and applications. *Proceedings of the IEEE*
  63(12):1692-1716 — the LMS canceller and the adaptive line canceller.
* `scipy.signal` is the oracle for every design in the test suite; `tools/README.md` says which module
  generates which golden header.
