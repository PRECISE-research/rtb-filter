"""Replicas of the state-space filter's recursion: the one in the library today, and the corrected one.

Both are analytic replicas rather than scipy output, because scipy has no variable-timestep
second-order filter with derivatives to compare against. The legacy replica is transcribed from
lib/rtb/Filter/StateSpaceFilter.cpp operation for operation, including its first-sample seeding and
its backward-difference second derivative, so it pins what the library does today. The corrected
replica is the recursion the fix introduces: the trapezoid over the previous RAW input instead of
the previous filtered output, the acceleration read off the state equation, and an optional
pre-warp of the cutoff.

Both replicas were checked against a direct simulation and against each other in the z domain: the
matrices below reproduce the sample-by-sample recursion, which is why the same code can produce both
the sequences and the frequency-response table.
"""

import math

import numpy
import scipy.optimize

from . import writer

headerName = "StateSpace.h"

demoTimes = [0.01, 0.02, 0.032, 0.038, 0.05, 0.063, 0.07, 0.09, 0.102, 0.11, 0.119, 0.14]

# Both sequences are asserted sample by sample at a tolerance of zero, so their length buys coverage
# of the recursion's arithmetic and of nothing else, while every sample costs a line in a header that
# every consumer of the tests compiles. 400 samples at 1 kHz is 0.4 s, by which the legacy recursion
# at 6 Hz -- it turns over at 2.7 Hz -- has come within 3.5e-4 of its final value, so the whole
# settling is in the data. The sine only has to carry whole cycles, and 256 samples carry one and a
# quarter of them at 5 Hz.
stepSampleCount = 400
sineSampleCount = 256

# Whole cycles inside sineSampleCount samples at 1 kHz, with the zero crossings and the turning
# points that make an input the recursion has to follow, and still inside the 20 Hz cutoff.
sineFrequencyHz = 5.0

# Pre-warping needs cutoffHz * dt below 0.5, so the response table only carries the pairs where all
# three modes are defined. 300 Hz at 100 Hz is not a filter, and 300 Hz on the demo's 21 ms gap is
# not pre-warpable, which is itself part of the contract.
responsePairs = [(f0, fs) for fs in (100.0, 200.0, 1000.0, 2000.0)
                 for f0 in (2.0, 6.0, 10.0, 20.0, 50.0, 300.0)
                 if f0 / fs < 0.4]


def legacyCoefficients(cutoffHz, h):
    a = (2.0 * math.pi * cutoffHz) * (2.0 * math.pi * cutoffHz)
    b = math.sqrt(2.0) * 2.0 * math.pi * cutoffHz
    denom = 4.0 + 2.0 * h * b + h * h * a
    return dict(a=a, b=b,
                A=(4.0 + 2.0 * h * b - h * h * a) / denom,
                B=4.0 * h / denom,
                C=-4.0 * h * a / denom,
                D=(4.0 - 2.0 * h * b - h * h * a) / denom,
                E=2.0 * h * h * a / denom,
                F=4.0 * h * a / denom)


def correctedCoefficients(cutoffHz, h, prewarp):
    w0 = (2.0 / h) * math.tan(math.pi * cutoffHz * h) if prewarp else 2.0 * math.pi * cutoffHz
    a = w0 * w0
    b = math.sqrt(2.0) * w0
    inverse = 1.0 / (4.0 + 2.0 * h * b + h * h * a)
    return dict(a=a, b=b,
                A=(4.0 + 2.0 * h * b - h * h * a) * inverse,
                B=4.0 * h * inverse,
                C=-4.0 * h * a * inverse,
                D=(4.0 - 2.0 * h * b - h * h * a) * inverse,
                E=2.0 * h * h * a * inverse)


def runLegacy(times, values, cutoffHz):
    """StateSpaceFilter::filter(value, time, f0) as it stands today."""
    lastTime = math.inf
    value = 0.0
    firstDerivative = 0.0
    secondDerivative = 0.0
    valueOut, firstOut, secondOut = [], [], []
    for time, sample in zip(times, values):
        if time < lastTime:
            # The infinity sentinel makes this the first-sample branch, and it throws the
            # derivatives away rather than seeding them.
            value = sample
            firstDerivative = 0.0
            secondDerivative = 0.0
        else:
            h = time - lastTime
            c = legacyCoefficients(cutoffHz, h)
            # The defect: the trapezoid averages the input with the previous FILTERED output.
            y = c["A"] * value + c["B"] * firstDerivative + c["E"] * (sample + value) / 2.0
            yd = c["C"] * value + c["D"] * firstDerivative + c["F"] * (sample + value) / 2.0
            secondDerivative = (yd - firstDerivative) / h
            value = y
            firstDerivative = yd
        lastTime = time
        valueOut.append(value)
        firstOut.append(firstDerivative)
        secondOut.append(secondDerivative)
    return valueOut, firstOut, secondOut


def runCorrected(times, values, cutoffHz, prewarp):
    initialised = False
    lastTime = 0.0
    value = 0.0
    firstDerivative = 0.0
    secondDerivative = 0.0
    lastRawValue = 0.0
    valueOut, firstOut, secondOut = [], [], []
    for time, sample in zip(times, values):
        if not initialised:
            value = sample
            lastRawValue = sample
            firstDerivative = 0.0
            secondDerivative = 0.0
            initialised = True
        else:
            h = time - lastTime
            c = correctedCoefficients(cutoffHz, h, prewarp)
            middle = 0.5 * (sample + lastRawValue)
            y = c["A"] * value + c["B"] * firstDerivative + c["E"] * middle
            yd = c["C"] * value + c["D"] * firstDerivative - c["C"] * middle
            # The state equation itself, at the current raw input: no division by h, so a repeated
            # timestamp gives a finite acceleration instead of 0/0.
            secondDerivative = c["a"] * (sample - y) - c["b"] * yd
            value = y
            firstDerivative = yd
            lastRawValue = sample
        lastTime = time
        valueOut.append(value)
        firstOut.append(firstDerivative)
        secondOut.append(secondDerivative)
    return valueOut, firstOut, secondOut


def legacyMatrices(cutoffHz, h):
    c = legacyCoefficients(cutoffHz, h)
    matrix = numpy.array([[c["A"] + c["E"] / 2.0, c["B"]], [c["C"] + c["F"] / 2.0, c["D"]]])
    return matrix, numpy.array([c["E"] / 2.0, c["F"] / 2.0]), numpy.zeros(2)


def correctedMatrices(cutoffHz, h, prewarp):
    c = correctedCoefficients(cutoffHz, h, prewarp)
    matrix = numpy.array([[c["A"], c["B"]], [c["C"], c["D"]]])
    inputVector = numpy.array([c["E"] / 2.0, -c["C"] / 2.0])
    return matrix, inputVector, inputVector


def responseAt(matrices, radiansPerSample):
    matrix, current, previous = matrices
    z = numpy.exp(1j * radiansPerSample)
    resolvent = numpy.linalg.inv(numpy.eye(2) - matrix / z)
    return (resolvent @ (current + previous / z))[0]


def analyse(matrices, cutoffHz, sampleRateHz):
    dcGain = responseAt(matrices, 1e-12).real
    gainAtCutoffDb = 20.0 * math.log10(abs(responseAt(matrices, 2.0 * math.pi * cutoffHz / sampleRateHz)))

    def excess(frequencyHz):
        return abs(responseAt(matrices, 2.0 * math.pi * frequencyHz / sampleRateHz)) - 1.0 / math.sqrt(2.0)

    minusThreeDbHz = scipy.optimize.brentq(excess, sampleRateHz * 1e-7, sampleRateHz * 0.4999,
                                           xtol=1e-12, rtol=1e-14)
    # Group delay at DC, from the phase of a frequency small enough that the slope is still linear.
    small = 1e-6
    groupDelaySeconds = -numpy.angle(responseAt(matrices, small)) / (small * sampleRateHz)
    return dcGain, gainAtCutoffDb, minusThreeDbHz, groupDelaySeconds


def signals():
    stepTimes = [i * 0.001 for i in range(stepSampleCount)]
    stepValues = [0.0] + [1.0] * (stepSampleCount - 1)
    demoTimeList = [0.0] + list(demoTimes)
    demoValues = [0.0] + [1.0] * len(demoTimes)
    sineTimes = [i * 0.001 for i in range(sineSampleCount)]
    sineValues = [math.sin(2.0 * math.pi * sineFrequencyHz * t) for t in sineTimes]
    return [
        # name, times, values, cutoffHz, whether pre-warping is defined for every gap
        ("step, 1000 Hz", stepTimes, stepValues, 6.0, True),
        ("demo timestamps", demoTimeList, demoValues, 300.0, False),
        ("sine %g Hz, 1000 Hz" % sineFrequencyHz, sineTimes, sineValues, 20.0, True),
    ]


def generate():
    pieces = []
    pieces.append(writer.emitComment(
        "The inputs. times are absolute seconds, the way filter(value, time) takes them, and the\n"
        "first sample of every signal is the one that seeds the filter rather than filtering."))
    pieces.append("""    struct StateSpaceSignal {
        const char* name;
        double cutoffHz;
        const double* times;
        const double* values;
        std::size_t sampleCount;
    };
""")
    signalRows = []
    for index, (name, times, values, cutoffHz, _) in enumerate(signals()):
        pieces.append(writer.emitDoubleArray("signal%dTimes" % index, times, perLine=6))
        pieces.append(writer.emitDoubleArray("signal%dValues" % index, values, perLine=6))
        pieces.append("")
        signalRows.append('        { "%s", %s, signal%dTimes, signal%dValues, %d },'
                          % (name, writer.formatDouble(cutoffHz), index, index, len(times)))
    pieces.append(writer.emitSizeConstant("stateSpaceSignalCount", len(signalRows)))
    pieces.append("    inline constexpr StateSpaceSignal stateSpaceSignals[]{")
    pieces.extend(signalRows)
    pieces.append("    };")
    pieces.append("")

    pieces.append(writer.emitComment(
        'One row per signal and mode. mode is "legacy" for the recursion in the library today,\n'
        '"corrected" for the fixed one and "correctedPrewarped" for the fixed one with the cutoff\n'
        "pre-warped. A signal whose timestep makes cutoffHz*dt reach 0.5 has no pre-warped row,\n"
        "because pre-warping is not defined there and the fixed filter throws instead."))
    pieces.append("""    struct StateSpaceSequence {
        const char* signalName;
        const char* mode;
        double cutoffHz;
        std::size_t sampleCount;
        const double* value;
        const double* firstDerivative;
        const double* secondDerivative;
    };
""")
    sequenceRows = []
    sequenceIndex = 0
    for name, times, values, cutoffHz, prewarpable in signals():
        modes = [("legacy", lambda t, v, f: runLegacy(t, v, f)),
                 ("corrected", lambda t, v, f: runCorrected(t, v, f, False))]
        if prewarpable:
            modes.append(("correctedPrewarped", lambda t, v, f: runCorrected(t, v, f, True)))
        for mode, run in modes:
            value, first, second = run(times, values, cutoffHz)
            pieces.append(writer.emitDoubleArray("sequence%dValue" % sequenceIndex, value))
            pieces.append(writer.emitDoubleArray("sequence%dFirstDerivative" % sequenceIndex, first))
            pieces.append(writer.emitDoubleArray("sequence%dSecondDerivative" % sequenceIndex, second))
            pieces.append("")
            sequenceRows.append('        { "%s", "%s", %s, %d, sequence%dValue, sequence%dFirstDerivative, '
                                'sequence%dSecondDerivative },'
                                % (name, mode, writer.formatDouble(cutoffHz), len(value),
                                   sequenceIndex, sequenceIndex, sequenceIndex))
            sequenceIndex += 1
    pieces.append(writer.emitSizeConstant("stateSpaceSequenceCount", len(sequenceRows)))
    pieces.append("    inline constexpr StateSpaceSequence stateSpaceSequences[]{")
    pieces.extend(sequenceRows)
    pieces.append("    };")
    pieces.append("")

    pieces.append(writer.emitComment(
        "What each recursion actually is as a filter, taken from its own state matrices at a fixed\n"
        "timestep. The legacy rows are the measurement behind the defect: asking for 6 Hz at 1 kHz\n"
        "gives -3 dB at 2.705 Hz and -9.59 dB at the frequency that was asked for. The corrected\n"
        "rows are -3.0103 dB at the cutoff, exactly at the cutoff once pre-warped."))
    pieces.append("""    struct StateSpaceResponse {
        const char* mode;
        double cutoffHz;
        double sampleRateHz;
        double dcGain;
        double gainAtCutoffDb;
        double minusThreeDbHz;
        double dcGroupDelaySeconds;
    };
""")
    responseRows = []
    for cutoffHz, sampleRateHz in responsePairs:
        h = 1.0 / sampleRateHz
        for mode, matrices in (("legacy", legacyMatrices(cutoffHz, h)),
                               ("corrected", correctedMatrices(cutoffHz, h, False)),
                               ("correctedPrewarped", correctedMatrices(cutoffHz, h, True))):
            dcGain, gainDb, minusThreeDbHz, groupDelay = analyse(matrices, cutoffHz, sampleRateHz)
            responseRows.append('        { "%s", %s, %s, %s, %s, %s, %s },'
                                % (mode, writer.formatDouble(cutoffHz), writer.formatDouble(sampleRateHz),
                                   writer.formatDouble(dcGain), writer.formatDouble(gainDb),
                                   writer.formatDouble(minusThreeDbHz), writer.formatDouble(groupDelay)))
    pieces.append(writer.emitSizeConstant("stateSpaceResponseCount", len(responseRows)))
    pieces.append("    inline constexpr StateSpaceResponse stateSpaceResponses[]{")
    pieces.extend(responseRows)
    pieces.append("    };")

    return writer.emitHeader(
        guardName="goldens_StateSpace_h",
        moduleName="stateSpace",
        description="Replicas of the pre-1.0 and corrected state-space recursions, with their responses.",
        includes=["<cstddef>", "", '"support/goldens/ResponseGrid.h"'],
        body="\n".join(pieces))
