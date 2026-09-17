"""scipy.signal.sosfiltfilt under every pad mode, and the long ramp the pad-length table is measured on.

filtering.py already carries sosfiltfilt with its DEFAULTS -- odd padding, scipy's own padlen -- for
six designs and four signals. This area is the rest of the surface: the three other pad types, and a
signal long enough that a pad length of 1000 is legal.

The long ramp is committed DECIMATED, every 25th sample. The whole point of the table is how well a
LINEAR TREND survives the padding, and the reference for that is the ramp itself, which is exact
arithmetic and needs no golden at all; what scipy is needed for is that our numbers are scipy's
numbers at each pad length, and eighty points spread over two thousand says that as well as two
thousand would. The worst absolute error scipy itself makes against the exact ramp is committed
beside it as a scalar, so the table in the test is scipy's measurement and not ours.
"""

import numpy
import scipy.signal

from . import grid
from . import writer

headerName = "ZeroLag.h"

# 2000 samples at 1000 Hz, slope 0.01 per sample, so the signal runs from 0 to 19.99. It has to be
# longer than the largest pad length in the table, because scipy refuses a signal that is not.
longRampLength = 2000
longRampSlope = 0.01

# Every 25th sample: 80 points, enough to pin the shape and the ends without committing 2000 doubles
# four times over.
decimation = 25

padLengths = (100, 500, 1000)
padTypeNames = ("even", "constant", "none")


def longRamp():
    return longRampSlope * numpy.arange(longRampLength, dtype=float)


def defaultPadLength(sos):
    """scipy's own padlen for sosfiltfilt: 3*(2*nSections + 1 - min(#{b2 == 0}, #{a2 == 0}))."""
    sections = sos.shape[0]
    return int(3 * (2 * sections + 1 - min((sos[:, 2] == 0).sum(), (sos[:, 5] == 0).sum())))


def padModeCases():
    """Three designs, chosen to differ in section count and in where their pass band is."""
    return [
        ("lowPass order 2, 6 Hz at 1000 Hz", scipy.signal.butter(2, 6.0, fs=1000.0, output="sos")),
        ("lowPass order 4, 6 Hz at 1000 Hz", scipy.signal.butter(4, 6.0, fs=1000.0, output="sos")),
        ("bandStop prototype order 3, 48-52 Hz at 10240 Hz",
         scipy.signal.butter(3, [48.0, 52.0], btype="bandstop", fs=10240.0, output="sos")),
    ]


def rampTableDesign():
    """The design the documented pad-length table is measured on: 6 Hz order 4 at 1 kHz."""
    return scipy.signal.butter(4, 6.0, fs=1000.0, output="sos")


def padLengthCases():
    """Designs whose default pad length exercises every term of scipy's formula.

    Orders 1 to 6 of the same 6 Hz low-pass at 1000 Hz, plus two odd-order high-passes. The ODD
    orders are the point: scipy stores their unpaired real pole as a section with b2 and a2 both
    zero, and its padlen formula subtracts those, so orders 1, 3 and 5 are the only designs anywhere
    in the suite where that subtraction is not zero.

    Both counts come out equal for every design here -- Butterworth puts its first-order numerator
    and denominator in the same section -- so these rows do NOT discriminate between the minimum of
    the two counts and either one of them. They are written out beside the pad length all the same,
    because the count is what a reader has to check the formula against, and because a design that
    did separate them would show up here as two different numbers rather than as a silent pass.
    """
    result = []
    for order in range(1, 7):
        result.append(("lowPass order %d, 6 Hz at 1000 Hz" % order,
                       scipy.signal.butter(order, 6.0, fs=1000.0, output="sos")))
    for order in (3, 5):
        result.append(("highPass order %d, 6 Hz at 1000 Hz" % order,
                       scipy.signal.butter(order, 6.0, btype="highpass", fs=1000.0, output="sos")))
    return result


def generate():
    ramp = longRamp()
    pieces = []

    pieces.append(writer.emitComment(
        "The long ramp, committed in full because the tests drive the filter with it. 2000 samples\n"
        "of slope 0.01, which is 0 to 19.99."))
    pieces.append(writer.emitSizeConstant("longRampLength", longRampLength))
    pieces.append(writer.emitDoubleConstant("longRampSlope", longRampSlope))
    pieces.append("")
    pieces.append(writer.emitDoubleArray("longRampInput", ramp, perLine=8))
    pieces.append("")

    pieces.append(writer.emitComment(
        "How well a ramp survives sosfiltfilt at four pad lengths, on a 6 Hz order-4 low-pass at\n"
        "1000 Hz. maxAbsoluteError is scipy's own worst |sosfiltfilt(ramp) - ramp| over the whole\n"
        "2000 samples; trace is scipy's output every %dth sample, so that a library that got the\n"
        "error right by getting the whole signal wrong does not pass. padLength 0 is not a length:\n"
        "it is the spelling that asks for scipy's default, which for this design is %d."
        % (decimation, defaultPadLength(numpy.asarray(rampTableDesign(), dtype=float)))))
    pieces.append("""    struct RampPadCase {
        std::size_t padLength;
        double maxAbsoluteError;
        const double* trace;
    };
""")
    sos = numpy.asarray(rampTableDesign(), dtype=float)
    pieces.append(writer.emitDoubleArray("rampTableSections", sos.reshape(-1), perLine=6))
    pieces.append(writer.emitSizeConstant("rampTableSectionCount", sos.shape[0]))
    pieces.append(writer.emitSizeConstant("rampTraceLength", len(ramp[::decimation])))
    pieces.append(writer.emitSizeConstant("rampTraceDecimation", decimation))
    pieces.append("")
    rows = []
    for index, padLength in enumerate((defaultPadLength(sos),) + padLengths):
        filtered = scipy.signal.sosfiltfilt(sos, ramp, padlen=padLength)
        pieces.append(writer.emitDoubleArray("rampPad%dTrace" % index, filtered[::decimation]))
        pieces.append("")
        # The first row is written with padLength 0, the spelling that asks for the default, so
        # that the test exercises the formula rather than repeating its answer.
        rows.append("        { %d, %s, rampPad%dTrace },"
                    % (0 if index == 0 else padLength,
                       writer.formatDouble(numpy.max(numpy.abs(filtered - ramp))), index))
    pieces.append(writer.emitSizeConstant("rampPadCaseCount", len(rows)))
    pieces.append("    inline constexpr RampPadCase rampPadCases[]{")
    pieces.extend(rows)
    pieces.append("    };")
    pieces.append("")

    pieces.append(writer.emitComment(
        "scipy's own default padlen for designs that do and do not carry a first-order section.\n"
        "zeroSecondOrderNumerators and zeroSecondOrderDenominators are the two counts its formula\n"
        "takes the minimum of, written out so that a library that subtracted the wrong one of them\n"
        "is caught by the number and not only by the filtering."))
    pieces.append("""    struct PadLengthCase {
        const char* name;
        const double* sections;
        std::size_t sectionCount;
        std::size_t padLength;
        std::size_t zeroSecondOrderNumerators;
        std::size_t zeroSecondOrderDenominators;
    };
""")
    rows = []
    for index, (name, design) in enumerate(padLengthCases()):
        design = numpy.asarray(design, dtype=float)
        pieces.append(writer.emitDoubleArray("padLength%dSections" % index, design.reshape(-1), perLine=6))
        rows.append("        { \"%s\", padLength%dSections, %d, %d, %d, %d },"
                    % (name, index, design.shape[0], defaultPadLength(design),
                       int((design[:, 2] == 0).sum()), int((design[:, 5] == 0).sum())))
    pieces.append("")
    pieces.append(writer.emitSizeConstant("padLengthCaseCount", len(rows)))
    pieces.append("    inline constexpr PadLengthCase padLengthCases[]{")
    pieces.extend(rows)
    pieces.append("    };")
    pieces.append("")

    pieces.append(writer.emitComment(
        "The three pad types filtering.py does not cover, on the 256-sample ramp and noise every\n"
        "other filtering golden uses. scipy forces padlen to 0 for padtype None whatever is asked\n"
        "for, so the None rows are unpadded and the library has to do the same."))
    pieces.append("""    struct PadModeCase {
        const char* name;
        const char* padMode;
        const double* sections;
        std::size_t sectionCount;
        std::size_t padLength;
        const double* rampOutput;
        const double* noiseOutput;
    };
""")
    shortRamp = grid.makeRamp()
    noise = grid.makeNoise()
    pieces.append(writer.emitSizeConstant("padModeSignalLength", len(noise)))
    pieces.append("")
    rows = []
    index = 0
    for name, design in padModeCases():
        design = numpy.asarray(design, dtype=float)
        pieces.append(writer.emitDoubleArray("padMode%dSections" % index, design.reshape(-1), perLine=6))
        for padTypeName in padTypeNames:
            padType = None if padTypeName == "none" else padTypeName
            padLength = 0 if padType is None else defaultPadLength(design)
            for suffix, signal in (("Ramp", shortRamp), ("Noise", noise)):
                pieces.append(writer.emitDoubleArray(
                    "padMode%d%s%sOutput" % (index, padTypeName.capitalize(), suffix),
                    scipy.signal.sosfiltfilt(design, signal, padtype=padType)))
            rows.append('        { "%s", "%s", padMode%dSections, %d, %d, padMode%d%sRampOutput, '
                        'padMode%d%sNoiseOutput },'
                        % (name, padTypeName, index, design.shape[0], padLength,
                           index, padTypeName.capitalize(), index, padTypeName.capitalize()))
        pieces.append("")
        index += 1
    pieces.append(writer.emitSizeConstant("padModeCaseCount", len(rows)))
    pieces.append("    inline constexpr PadModeCase padModeCases[]{")
    pieces.extend(rows)
    pieces.append("    };")

    return writer.emitHeader(
        guardName="goldens_ZeroLag_h",
        moduleName="zeroLag",
        description="sosfiltfilt under every pad mode, and the pad-length table for a ramp.",
        includes=["<cstddef>"],
        body="\n".join(pieces))
