"""The frequency grid every design is sampled on, and the signals the filtering areas share.

No generate(), so the driver does not treat this as an area. It is here so that two areas comparing
against the same grid or driving a filter with the same samples cannot drift apart.
"""

import numpy

# Log-spaced and normalised to the sample rate, so one grid serves every sample rate: a design at
# sampleRateHz is evaluated at gridNormalised * sampleRateHz. The top point is 0.4999 and not 0.5
# because every low-pass and band-stop design has a zero at Nyquist: sampling there would commit a
# magnitude of zero and a phase that is whatever atan2(0, 0) happens to return on the machine.
#
# 32 points is about eight per decade over the three and a half decades below Nyquist, which
# resolves the corner and the roll-off of every design in the tables; the grid is here to sample the
# SHAPE of a response. It does not land on any design's cutoff, and one grid shared by two hundred
# designs at eight cutoff-to-rate ratios could not -- so the frequencies a test needs exactly
# are committed as scalars beside the arrays instead: see magnitudeAtFirstHz in designer.py. Every
# golden is a header a consumer compiles, so points that no assertion can name cost compile time and
# repository size for nothing.
gridPointCount = 32
gridTopNormalised = 0.4999
gridNormalised = numpy.logspace(-4.0, numpy.log10(gridTopNormalised), gridPointCount)

# The streaming lengths. 128 samples is 0.128 s at 1 kHz, which holds the whole transient of every
# design that has one that short, and the leading edge of the ones that do not: a 6 Hz second-order
# low-pass is 4 per cent off its final value at sample 128 and inside one per cent from sample 175,
# and the 6 Hz order-10 cascade has only reached 8 per cent of its step there. That costs nothing
# these goldens are for. They are compared sample by sample against lfilter and sosfilt, where an
# early sample discriminates as well as a late one -- the order-10 impulse response already reaches
# 3.7e-3 inside the window against a peak of 1.2e-2 -- and the steady state a cascade settles into is
# committed exactly and separately, as sosfilt_zi, in SosFilterCase::initialState.
impulseLength = 128
stepLength = 128
noiseLength = 256

# One seed per signal rather than one generator drawn from repeatedly, so that adding a signal later
# cannot shift the samples of the ones already committed.
noiseSeed = 20240917
systemSeed = 20240918
referenceSeed = 20240919
polynomialSeed = 20240920


def makeImpulse():
    signal = numpy.zeros(impulseLength)
    signal[0] = 1.0
    return signal


def makeStep():
    return numpy.ones(stepLength)


def makeNoise():
    return numpy.random.default_rng(noiseSeed).standard_normal(noiseLength)


def makeConstant():
    """700 N, the force-plate-sized constant the steady-state cases use."""
    return numpy.full(noiseLength, 700.0)


def makeRamp():
    return 0.01 * numpy.arange(noiseLength, dtype=float)


def makeSine():
    """3 Hz sampled at 1 kHz, written out as samples so that it means the same for every design."""
    # Written the way test/support/Signals.h writes it -- the increment once, then times the index
    # -- so that the committed samples and the helper's samples are the same doubles.
    radiansPerSample = 2.0 * numpy.pi * 3.0 / 1000.0
    return numpy.sin(radiansPerSample * numpy.arange(noiseLength, dtype=float))
