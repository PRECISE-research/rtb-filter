"""Butterworth designs straight out of scipy, as second-order sections plus their response.

Nothing here is computed by hand: the sections are scipy.signal.butter(..., output='sos') and the
response is scipy.signal.sosfreqz on the shared normalised grid. The one derived quantity is the
frequency in Hz, which is responseGridNormalised[i] * sampleRateHz on both sides.
"""

import numpy
import scipy.signal

from . import grid
from . import writer

headerName = "Designer.h"

# fc/fs runs from 0.0005 to 0.449, which spans the whole usable range of a bilinear design: the two
# ends are where such a design is worst conditioned.
lowPassConfigurations = [
    (0.5, 1000.0),
    (6.0, 1000.0),
    (6.0, 2000.0),
    (6.0, 100.0),
    (20.0, 1000.0),
    (100.0, 1000.0),
    (300.0, 1000.0),
    (449.0, 1000.0),
]

# 48-52 Hz at 10240 Hz is the downstream 50 Hz mains notch; the other three spread the band across
# the spectrum so that a transform that only works near DC is caught.
bandConfigurations = [
    (4.0, 20.0, 1000.0),
    (48.0, 52.0, 10240.0),
    (0.5, 6.0, 100.0),
    (100.0, 300.0, 1000.0),
]

maximumOrder = 10
maximumBandPrototypeOrder = 5


def designs():
    """Every design, in a fixed order, as dictionaries the emitter turns into table rows."""
    result = []
    for response in ("lowPass", "highPass"):
        bandType = "lowpass" if response == "lowPass" else "highpass"
        for cutoffHz, sampleRateHz in lowPassConfigurations:
            for order in range(1, maximumOrder + 1):
                sos = scipy.signal.butter(order, cutoffHz, btype=bandType, fs=sampleRateHz, output="sos")
                result.append(dict(name="%s order %d, %g Hz at %g Hz" % (response, order, cutoffHz, sampleRateHz),
                                   response=response, order=order, firstHz=cutoffHz, secondHz=0.0,
                                   sampleRateHz=sampleRateHz, sos=sos))
    for response in ("bandPass", "bandStop"):
        bandType = "bandpass" if response == "bandPass" else "bandstop"
        for lowHz, highHz, sampleRateHz in bandConfigurations:
            for order in range(1, maximumBandPrototypeOrder + 1):
                sos = scipy.signal.butter(order, [lowHz, highHz], btype=bandType, fs=sampleRateHz, output="sos")
                result.append(dict(name="%s prototype order %d, %g-%g Hz at %g Hz"
                                        % (response, order, lowHz, highHz, sampleRateHz),
                                   response=response, order=order, firstHz=lowHz, secondHz=highHz,
                                   sampleRateHz=sampleRateHz, sos=sos))
    return result


def generate():
    pieces = []

    pieces.append(writer.emitComment(
        "One row per design. sections is sectionCount rows of six, laid out exactly as scipy lays\n"
        "out an sos array: b0, b1, b2, a0, a1, a2, with a0 == 1. magnitude and phaseRad hold\n"
        "responseGridPointCount samples of abs(H) and angle(H) at responseGridNormalised[i] *\n"
        "sampleRateHz. secondHz is 0 for a low-pass or a high-pass and the upper band edge\n"
        "otherwise, and order is the prototype order, so a band design of order N is 2N poles.\n"
        "\n"
        "magnitudeAtFirstHz and magnitudeAtSecondHz are abs(H) evaluated AT firstHz and at\n"
        "secondHz, which the log-spaced grid never lands on. At a band edge a Butterworth is\n"
        "3.0103 dB down whatever its order, which is the one exact statement there is about these\n"
        "designs, so it is committed as a number rather than left to whichever grid point happens\n"
        "to be nearest. For a low-pass or a high-pass secondHz is 0, so magnitudeAtSecondHz is the\n"
        "gain at DC: 1 for a low-pass and 0 for a high-pass."))
    pieces.append("""    struct SosDesign {
        const char* name;
        const char* response;
        std::size_t order;
        double firstHz;
        double secondHz;
        double sampleRateHz;
        const double* sections;
        std::size_t sectionCount;
        const double* magnitude;
        const double* phaseRad;
        double magnitudeAtFirstHz;
        double magnitudeAtSecondHz;
    };
""")

    rows = []
    for index, design in enumerate(designs()):
        sos = numpy.asarray(design["sos"], dtype=float)
        frequenciesHz = grid.gridNormalised * design["sampleRateHz"]
        _, response = scipy.signal.sosfreqz(sos, worN=frequenciesHz, fs=design["sampleRateHz"])
        edgesHz = numpy.array([design["firstHz"], design["secondHz"]])
        _, atEdges = scipy.signal.sosfreqz(sos, worN=edgesHz, fs=design["sampleRateHz"])
        pieces.append(writer.emitDoubleArray("design%dSections" % index, sos.reshape(-1), perLine=6))
        pieces.append(writer.emitDoubleArray("design%dMagnitude" % index, numpy.abs(response)))
        pieces.append(writer.emitDoubleArray("design%dPhaseRad" % index, numpy.angle(response)))
        pieces.append("")
        rows.append('        { "%s", "%s", %d, %s, %s, %s, design%dSections, %d, design%dMagnitude, '
                    'design%dPhaseRad, %s, %s },'
                    % (design["name"], design["response"], design["order"],
                       writer.formatDouble(design["firstHz"]), writer.formatDouble(design["secondHz"]),
                       writer.formatDouble(design["sampleRateHz"]), index, sos.shape[0], index, index,
                       writer.formatDouble(abs(atEdges[0])), writer.formatDouble(abs(atEdges[1]))))

    pieces.append(writer.emitSizeConstant("sosDesignCount", len(rows)))
    pieces.append("    inline constexpr SosDesign sosDesigns[]{")
    pieces.extend(rows)
    pieces.append("    };")
    pieces.append("")

    # The expanded (b, a) form, for the one design the library already gets right.
    pieces.append(writer.emitComment(
        "butter2ndOrder's oracle: the same second-order low-pass in expanded (b, a) form. The\n"
        "library reproduces them to 3.7e-16 relative on b and 4.6e-16 on a, worst case over the\n"
        "eight designs and identical on MSVC 14.44 and GCC 11.4, which is two ulp, so a test that\n"
        "demands exact equality here would be wrong."))
    pieces.append("""    struct SecondOrderDesign {
        double cutoffHz;
        double sampleRateHz;
        double numerator[3];
        double denominator[3];
    };
""")
    secondOrderRows = []
    for cutoffHz, sampleRateHz in lowPassConfigurations:
        b, a = scipy.signal.butter(2, cutoffHz, btype="lowpass", fs=sampleRateHz, output="ba")
        secondOrderRows.append("        { %s, %s, { %s }, { %s } },"
                               % (writer.formatDouble(cutoffHz), writer.formatDouble(sampleRateHz),
                                  ", ".join(writer.formatDouble(v) for v in b),
                                  ", ".join(writer.formatDouble(v) for v in a)))
    pieces.append(writer.emitSizeConstant("secondOrderDesignCount", len(secondOrderRows)))
    pieces.append("    inline constexpr SecondOrderDesign secondOrderDesigns[]{")
    pieces.extend(secondOrderRows)
    pieces.append("    };")

    return writer.emitHeader(
        guardName="goldens_Designer_h",
        moduleName="designer",
        description="scipy.signal.butter second-order sections and their sosfreqz response.",
        includes=["<cstddef>", "", '"support/goldens/ResponseGrid.h"'],
        body="\n".join(pieces))
