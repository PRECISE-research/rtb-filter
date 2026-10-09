"""The frequency grid every design is sampled on, and the signals the filtering areas share.

No generate(), so the driver does not treat this as an area. It is here so that two areas comparing
against the same grid or driving a filter with the same samples cannot drift apart.
"""

import numpy

# Normalised to the sample rate, so one grid serves every rate. The top point is 0.4999 and not 0.5
# because a design with a zero at Nyquist would commit whatever atan2(0, 0) returns.
gridPointCount = 32
gridTopNormalised = 0.4999
gridNormalised = numpy.logspace(-4.0, numpy.log10(gridTopNormalised), gridPointCount)

# 128 samples holds the leading edge of every design: the order-10 impulse response reaches 3.7e-3
# inside the window against a peak of 1.2e-2, and these are compared sample by sample.
impulseLength = 128
stepLength = 128
noiseLength = 256

# One seed per signal, so that adding one later cannot shift the samples already committed.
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
    # Spelled as test/support/Signals.h spells it, so that both give the same doubles.
    radiansPerSample = 2.0 * numpy.pi * 3.0 / 1000.0
    return numpy.sin(radiansPerSample * numpy.arange(noiseLength, dtype=float))
