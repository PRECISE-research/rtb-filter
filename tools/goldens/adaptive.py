"""Closed-form comb responses, the Widrow canceller's equivalent notch, and an FIR system to identify.

Every number here comes from a transfer function written out in full, not from an adaptive run: an
adaptive filter checked against its own output would only be asserting that it is deterministic. The
FIR identification case is a system h, a reference u and the desired signal d = h * u, so a
converged NLMS has a weight vector to be compared against.
"""

import math

import numpy

from . import grid
from . import writer

headerName = "Adaptive.h"

combFundamentalHz = 50.0
combSampleRateHz = 2000.0
combFeedbacks = [0.9, 0.95, 0.98, 0.99]
# 201 points from DC to Nyquist is a spacing of 5 Hz, so every harmonic of the 50 Hz fundamental is
# a grid point (every tenth) and so is every midpoint between two harmonics (every tenth offset by
# five). Those are the only points the nulls-and-unit-gain assertion reads; the rest draw the lobes.
combGridPointCount = 201

lineCancellerFrequenciesHz = [10.0, 40.0, 48.0, 50.0, 52.0, 60.0, 100.0, 200.0]
lineCancellerStepSizes = [0.002, 0.01, 0.05]

firTapCount = 4
# NLMS at a step size of 0.5, run in numpy on this system and this reference, recovers the taps to
# 1.1e-16 after 256 samples and exactly after 1024, so a longer reference adds committed lines to a
# header and no coverage.
referenceLength = 1024


def combResponse(form, response, delaySamples, feedback, radiansPerSample):
    """The four closed forms, evaluated directly rather than filtered."""
    delayed = numpy.exp(-1j * radiansPerSample * delaySamples)
    if form == "feedback":
        if response == "notching":
            return ((1.0 + feedback) / 2.0) * (1.0 - delayed) / (1.0 - feedback * delayed)
        return ((1.0 - feedback) / 2.0) * (1.0 + delayed) / (1.0 - feedback * delayed)
    if response == "notching":
        return (1.0 - delayed) / 2.0
    return (1.0 + delayed) / 2.0


def lineCancellerResponse(stepSize, fundamentalHz, sampleRateHz, frequencyHz):
    """Widrow's steady-state equivalent notch, (z^2 - 2z cos w0 + 1)/(z^2 - 2(1-mu)z cos w0 + 1-2mu)."""
    w0 = 2.0 * math.pi * fundamentalHz / sampleRateHz
    z = numpy.exp(1j * 2.0 * math.pi * frequencyHz / sampleRateHz)
    top = z * z - 2.0 * z * math.cos(w0) + 1.0
    bottom = z * z - 2.0 * (1.0 - stepSize) * z * math.cos(w0) + (1.0 - 2.0 * stepSize)
    return top / bottom


def generate():
    delaySamples = int(round(combSampleRateHz / combFundamentalHz))
    frequenciesHz = numpy.linspace(0.0, combSampleRateHz / 2.0, combGridPointCount)
    radiansPerSample = 2.0 * math.pi * frequenciesHz / combSampleRateHz

    pieces = []
    pieces.append(writer.emitComment(
        "A comb at %g Hz sampled at %g Hz, so the delay line is exactly %d samples. The grid is\n"
        "linear and includes DC, every harmonic and every midpoint between harmonics, which is\n"
        "where the nulls and the unit-gain points are."
        % (combFundamentalHz, combSampleRateHz, delaySamples)))
    pieces.append(writer.emitDoubleConstant("combFundamentalHz", combFundamentalHz))
    pieces.append(writer.emitDoubleConstant("combSampleRateHz", combSampleRateHz))
    pieces.append(writer.emitSizeConstant("combDelaySamples", delaySamples))
    pieces.append(writer.emitSizeConstant("combGridPointCount", combGridPointCount))
    pieces.append(writer.emitDoubleArray("combGridHz", frequenciesHz))
    pieces.append("")
    pieces.append("""    struct CombCase {
        const char* form;
        const char* response;
        double feedback;
        double bandwidthHz;
        const double* magnitude;
    };
""")
    rows = []
    index = 0
    for form in ("feedback", "feedforward"):
        for response in ("notching", "peaking"):
            feedbacks = combFeedbacks if form == "feedback" else [0.0]
            for feedback in feedbacks:
                magnitude = numpy.abs(combResponse(form, response, delaySamples, feedback, radiansPerSample))
                # (1-r)*f0/pi is only meaningful for the resonant form; the feedforward comb's
                # lobes are set by the delay alone.
                bandwidthHz = (1.0 - feedback) * combFundamentalHz / math.pi if form == "feedback" else 0.0
                pieces.append(writer.emitDoubleArray("comb%dMagnitude" % index, magnitude))
                rows.append('        { "%s", "%s", %s, %s, comb%dMagnitude },'
                            % (form, response, writer.formatDouble(feedback),
                               writer.formatDouble(bandwidthHz), index))
                index += 1
    pieces.append("")
    pieces.append(writer.emitSizeConstant("combCaseCount", len(rows)))
    pieces.append("    inline constexpr CombCase combCases[]{")
    pieces.extend(rows)
    pieces.append("    };")
    pieces.append("")

    pieces.append(writer.emitComment(
        "The adaptive line canceller's steady-state gain at the eight probe frequencies, from the\n"
        "closed form rather than from a run. The -3 dB width of that notch is stepSize*fs/pi."))
    pieces.append("""    struct LineCancellerCase {
        double stepSize;
        double fundamentalHz;
        double sampleRateHz;
        double bandwidthHz;
        const double* frequencyHz;
        const double* magnitude;
        const double* phaseRad;
        std::size_t pointCount;
    };
""")
    pieces.append(writer.emitDoubleArray("lineCancellerFrequencyHz", lineCancellerFrequenciesHz))
    rows = []
    for index, stepSize in enumerate(lineCancellerStepSizes):
        responses = [lineCancellerResponse(stepSize, combFundamentalHz, combSampleRateHz, f)
                     for f in lineCancellerFrequenciesHz]
        pieces.append(writer.emitDoubleArray("lineCanceller%dMagnitude" % index,
                                             [abs(r) for r in responses]))
        pieces.append(writer.emitDoubleArray("lineCanceller%dPhaseRad" % index,
                                             [numpy.angle(r) for r in responses]))
        rows.append("        { %s, %s, %s, %s, lineCancellerFrequencyHz, lineCanceller%dMagnitude, "
                    "lineCanceller%dPhaseRad, %d },"
                    % (writer.formatDouble(stepSize), writer.formatDouble(combFundamentalHz),
                       writer.formatDouble(combSampleRateHz),
                       writer.formatDouble(stepSize * combSampleRateHz / math.pi),
                       index, index, len(lineCancellerFrequenciesHz)))
    pieces.append("")
    pieces.append(writer.emitSizeConstant("lineCancellerCaseCount", len(rows)))
    pieces.append("    inline constexpr LineCancellerCase lineCancellerCases[]{")
    pieces.extend(rows)
    pieces.append("    };")
    pieces.append("")

    pieces.append(writer.emitComment(
        "A %d-tap system to identify. desired is numpy.convolve(reference, system) truncated to the\n"
        "reference length, so it is exactly what the system produces from this reference with a\n"
        "zero initial state and nothing added. An NLMS run on this pair has to recover system\n"
        "itself, which is a far stronger statement than a small residual."
        % firTapCount))
    rng = numpy.random.default_rng(grid.systemSeed)
    system = rng.standard_normal(firTapCount)
    reference = numpy.random.default_rng(grid.referenceSeed).standard_normal(referenceLength)
    desired = numpy.convolve(reference, system)[:referenceLength]
    pieces.append(writer.emitSizeConstant("firTapCount", firTapCount))
    pieces.append(writer.emitSizeConstant("referenceLength", referenceLength))
    pieces.append(writer.emitDoubleArray("firSystem", system))
    pieces.append(writer.emitDoubleArray("firReference", reference))
    pieces.append(writer.emitDoubleArray("firDesired", desired))
    pieces.append("")
    pieces.append(writer.emitComment(
        "The LMS step bound for this reference, 1/(taps * mean square). On a reference of this\n"
        "kind a step size of 0.2 was measured to converge and 0.3 to diverge, against a bound of\n"
        "0.25."))
    pieces.append(writer.emitDoubleConstant("lmsStepBound",
                                            1.0 / (firTapCount * float(numpy.mean(reference ** 2)))))

    return writer.emitHeader(
        guardName="goldens_Adaptive_h",
        moduleName="adaptive",
        description="Comb and line-canceller closed forms, and an FIR system for the LMS tests.",
        includes=["<cstddef>"],
        body="\n".join(pieces))
