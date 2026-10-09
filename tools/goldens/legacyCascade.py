"""A replica of the pre-1.0 Designer.h, so the characterisation tests have an oracle to pin against.

This is the one area whose numbers are not scipy's. It is an analytic replica of what
lib/rtb/Filter/Designer.h computes today: one bilinear second-order section repeated, the sections
multiplied out into a single expanded polynomial. The COEFFICIENTS are transcribed operation for
operation from butter2ndOrder(), butter() and Polynomial::multiply(), down to the order the products
are accumulated in, so they are the library's own coefficients rather than those of a correct
Butterworth. That is the point: these goldens say what the library designs, not what it should
design, and the deliberate fixes then have to say explicitly which of them they move.

The MAGNITUDES read off those coefficients are computed here, two ways, and neither is a claim about
how the library evaluates a polynomial: section by section, which is well conditioned, and as an
ascending power sum of the expanded coefficients, which is the ill-conditioned form. The gap between
the two is a property of the expanded polynomial and is what the "expanded" fields record.
"""

import math

import numpy
import scipy.optimize

from . import writer

# The expanded order-7 and order-8 polynomials are ill-conditioned by design; their -3 dB points
# move by up to 2e-4 of their scale between platforms.
checkTolerance = 1e-3
headerName = "LegacyCascade.h"

configurations = [
    (6.0, 1000.0),
    (6.0, 2000.0),
    (300.0, 1000.0),
]
maximumOrder = 8

# Kept in Python for the root finder below; the header takes its copy from ResponseGrid.h.
minusThreeDecibels = 20.0 * math.log10(1.0 / math.sqrt(2.0))


def secondOrderSection(cutoffHz, sampleRateHz):
    """butter2ndOrder(fc, fs), transcribed operation for operation."""
    wc = math.tan((math.pi * cutoffHz) / sampleRateHz)
    k1 = math.sqrt(2.0) * wc
    k2 = wc * wc
    b0 = k2 / (1.0 + k1 + k2)
    b1 = 2.0 * b0
    b2 = b0
    a0 = 1.0
    a1 = -2.0 * b0 * (1.0 / k2 - 1.0)
    a2 = b0 + b1 + b2 - a1 - 1.0
    return [b0, b1, b2], [a0, a1, a2]


def multiplyLikeLibrary(first, second):
    """Polynomial::multiply(), including its accumulation order and its trailing-zero trim.

    Direct convolution summed as sum over i of first[i]*second[k-i] with k ascending. Rearranging it
    would move the last digits, and these goldens exist to catch exactly that kind of move.
    """
    resultOrder = (len(first) - 1) + (len(second) - 1)
    if resultOrder == 0:
        return [first[0] * second[0]]
    size = 2 * resultOrder + 1
    left = [0.0] * size
    right = [0.0] * size
    for index, value in enumerate(first):
        left[index] = value
    for index, value in enumerate(second):
        right[index] = value
    accumulated = [0.0] * size
    for k in range(size - 1):
        for i in range(k + 1):
            accumulated[k] += left[i] * right[k - i]
    last = len(accumulated)
    while last > 0 and abs(accumulated[last - 1]) == 0.0:
        last -= 1
    return accumulated[:last]


def cascade(order, cutoffHz, sampleRateHz):
    """butter(order, fc, fs): one section, then one more for every even index below order."""
    numerator, denominator = secondOrderSection(cutoffHz, sampleRateHz)
    sections = 1
    index = 2
    while index < order:
        sectionNumerator, sectionDenominator = secondOrderSection(cutoffHz, sampleRateHz)
        numerator = multiplyLikeLibrary(numerator, sectionNumerator)
        denominator = multiplyLikeLibrary(denominator, sectionDenominator)
        sections += 1
        index += 2
    return numerator, denominator, sections


def expandedMagnitudeAt(numerator, denominator, radiansPerSample):
    """The expanded polynomial as an ascending power sum at e^{jw}: the ill-conditioned form.

    sum(c[i] * z**i) with i ascending, which is how much of the design's gain survives being
    multiplied out into one polynomial and added up term by term. Evaluating the same coefficients
    by Horner's rule gives a different answer in the last digits, and at order 8 in the first ones;
    that spread is the point, so this must stay the power sum whatever any evaluator elsewhere does.
    """
    z = numpy.exp(1j * radiansPerSample)
    top = numpy.sum(numpy.asarray(numerator) * z ** numpy.arange(len(numerator)))
    bottom = numpy.sum(numpy.asarray(denominator) * z ** numpy.arange(len(denominator)))
    return abs(top / bottom)


def sectionMagnitudeAt(sections, cutoffHz, sampleRateHz, radiansPerSample):
    """The same design evaluated section by section, which is the well-conditioned way to do it."""
    numerator, denominator = secondOrderSection(cutoffHz, sampleRateHz)
    return expandedMagnitudeAt(numerator, denominator, radiansPerSample) ** sections


def minusThreeDecibelHz(magnitude, sampleRateHz):
    """Where the cascade falls to 1/sqrt(2). Bracketed from near DC to just under Nyquist."""
    target = 1.0 / math.sqrt(2.0)

    def excess(frequencyHz):
        return magnitude(2.0 * math.pi * frequencyHz / sampleRateHz) - target

    low = sampleRateHz * 1e-6
    high = sampleRateHz * 0.4999
    return scipy.optimize.brentq(excess, low, high, xtol=1e-12, rtol=1e-14)


def generate():
    pieces = []
    pieces.append(writer.emitComment(
        "One row per (order, cutoff, sample rate). numerator and denominator are the expanded\n"
        "polynomials in ascending powers of z, a0 first, exactly as the library stores them, and\n"
        "their sizes are 2*sections+1.\n"
        "\n"
        "Two magnitudes, because they disagree and the disagreement is the point. gainAtCutoffDb\n"
        "and minusThreeDbHz come from the cascade evaluated section by section, which is\n"
        "well conditioned; that is what this design IS, and gainAtCutoffDb is sectionCount times\n"
        "-3.0103 dB to twelve digits. expandedGainAtCutoffDb and expandedMinusThreeDbHz come from\n"
        "the same design evaluated as an ascending power sum of its expanded coefficients, which is\n"
        "the ill-conditioned form, and at order 7 and 8 that costs 0.005 dB at 6 Hz/1 kHz and 2.8 dB\n"
        "at 6 Hz/2 kHz. That is a property of the expanded polynomial, not a statement about how any\n"
        "particular evaluator sums it. expandedDcGain is sum(b)/sum(a) from the same expanded\n"
        "polynomial, 1 for a sound design.\n"
        "\n"
        "The three expanded quantities depend on the order the terms are summed in, so they are a\n"
        "band and not a pin: a test must not demand them to the last digit, either of a compiler\n"
        "that contracts or reassociates differently or of an evaluator that does not sum ascending\n"
        "powers at all."))
    pieces.append("""    struct LegacyCascade {
        std::size_t order;
        std::size_t sectionCount;
        double cutoffHz;
        double sampleRateHz;
        const double* numerator;
        const double* denominator;
        std::size_t coefficientCount;
        double gainAtCutoffDb;
        double minusThreeDbHz;
        double expandedGainAtCutoffDb;
        double expandedMinusThreeDbHz;
        double expandedDcGain;
    };
""")
    rows = []
    index = 0
    for cutoffHz, sampleRateHz in configurations:
        for order in range(1, maximumOrder + 1):
            numerator, denominator, sections = cascade(order, cutoffHz, sampleRateHz)
            atCutoff = 2.0 * math.pi * cutoffHz / sampleRateHz
            gainDb = 20.0 * math.log10(sectionMagnitudeAt(sections, cutoffHz, sampleRateHz, atCutoff))
            cutoffFound = minusThreeDecibelHz(
                lambda w: sectionMagnitudeAt(sections, cutoffHz, sampleRateHz, w), sampleRateHz)
            expandedGainDb = 20.0 * math.log10(expandedMagnitudeAt(numerator, denominator, atCutoff))
            expandedCutoffFound = minusThreeDecibelHz(
                lambda w: expandedMagnitudeAt(numerator, denominator, w), sampleRateHz)
            expandedDcGain = expandedMagnitudeAt(numerator, denominator, 0.0)
            pieces.append(writer.emitDoubleArray("cascade%dNumerator" % index, numerator, perLine=3))
            pieces.append(writer.emitDoubleArray("cascade%dDenominator" % index, denominator, perLine=3))
            pieces.append("")
            rows.append("        { %d, %d, %s, %s, cascade%dNumerator, cascade%dDenominator, %d, %s, %s, %s, %s, %s },"
                        % (order, sections, writer.formatDouble(cutoffHz), writer.formatDouble(sampleRateHz),
                           index, index, len(numerator), writer.formatDouble(gainDb),
                           writer.formatDouble(cutoffFound), writer.formatDouble(expandedGainDb),
                           writer.formatDouble(expandedCutoffFound), writer.formatDouble(expandedDcGain)))
            index += 1

    pieces.append(writer.emitSizeConstant("legacyCascadeCount", len(rows)))
    pieces.append("    inline constexpr LegacyCascade legacyCascades[]{")
    pieces.extend(rows)
    pieces.append("    };")

    return writer.emitHeader(
        guardName="goldens_LegacyCascade_h",
        moduleName="legacyCascade",
        description="A replica of the pre-1.0 identical-biquad cascade, for the characterisation tests.",
        includes=["<cstddef>", "", '"support/goldens/ResponseGrid.h"'],
        body="\n".join(pieces))
