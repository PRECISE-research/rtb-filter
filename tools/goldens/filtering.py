"""scipy.signal.lfilter, sosfilt, sosfilt_zi and sosfiltfilt output for the run-time filter tests.

The (b, a) cases are the ones a user hands the library directly: two Butterworth designs, a moving
average, a single tap, and the 6th-order 50 Hz notch a downstream package designs at 10240 Hz, which
is the ill-conditioned case an expanded direct form gets wrong.
"""

import numpy
import scipy.signal

from . import grid
from . import writer

# The 6th-order notch at 10240 Hz is ill-conditioned by design; another platform's summation order
# moves its impulse response by up to 3e-5 of its scale.
checkTolerance = 1e-4
headerName = "Filtering.h"


def transferFunctionCases():
    result = []
    for order in (2, 4):
        b, a = scipy.signal.butter(order, 6.0, btype="lowpass", fs=1000.0, output="ba")
        result.append(("butterworth order %d, 6 Hz at 1000 Hz" % order, b, a))
    result.append(("20-tap moving average", numpy.full(20, 1.0 / 20.0), numpy.array([1.0])))
    result.append(("single-tap fir, gain 0.7", numpy.array([0.7]), numpy.array([1.0])))
    b, a = scipy.signal.iirfilter(3, [48.0, 52.0], btype="bandstop", ftype="butter", fs=10240.0, output="ba")
    result.append(("6th-order 50 Hz notch at 10240 Hz, expanded", b, a))
    return result


def sosCases():
    result = []
    for order in range(1, 11):
        result.append(("lowPass order %d, 6 Hz at 1000 Hz" % order,
                       scipy.signal.butter(order, 6.0, btype="lowpass", fs=1000.0, output="sos")))
    result.append(("lowPass order 4, 300 Hz at 1000 Hz",
                   scipy.signal.butter(4, 300.0, btype="lowpass", fs=1000.0, output="sos")))
    result.append(("lowPass order 8, 6 Hz at 2000 Hz",
                   scipy.signal.butter(8, 6.0, btype="lowpass", fs=2000.0, output="sos")))
    result.append(("highPass order 4, 6 Hz at 1000 Hz",
                   scipy.signal.butter(4, 6.0, btype="highpass", fs=1000.0, output="sos")))
    result.append(("bandPass prototype order 2, 4-20 Hz at 1000 Hz",
                   scipy.signal.butter(2, [4.0, 20.0], btype="bandpass", fs=1000.0, output="sos")))
    result.append(("bandStop prototype order 3, 48-52 Hz at 10240 Hz",
                   scipy.signal.butter(3, [48.0, 52.0], btype="bandstop", fs=10240.0, output="sos")))
    return result


def filtfiltCases():
    return [
        ("lowPass order 2, 6 Hz at 1000 Hz", scipy.signal.butter(2, 6.0, fs=1000.0, output="sos")),
        ("lowPass order 4, 6 Hz at 1000 Hz", scipy.signal.butter(4, 6.0, fs=1000.0, output="sos")),
        ("lowPass order 6, 6 Hz at 1000 Hz", scipy.signal.butter(6, 6.0, fs=1000.0, output="sos")),
        ("lowPass order 4, 300 Hz at 1000 Hz", scipy.signal.butter(4, 300.0, fs=1000.0, output="sos")),
        ("highPass order 2, 6 Hz at 1000 Hz",
         scipy.signal.butter(2, 6.0, btype="highpass", fs=1000.0, output="sos")),
        ("bandStop prototype order 3, 48-52 Hz at 10240 Hz",
         scipy.signal.butter(3, [48.0, 52.0], btype="bandstop", fs=10240.0, output="sos")),
    ]


def generate():
    impulse = grid.makeImpulse()
    step = grid.makeStep()
    noise = grid.makeNoise()
    constant = grid.makeConstant()
    ramp = grid.makeRamp()
    sine = grid.makeSine()

    pieces = []
    pieces.append(writer.emitComment(
        "The three streaming inputs. noise is one draw of numpy.random.default_rng(%d)\n"
        ".standard_normal, committed rather than regenerated so that a test failure is about the\n"
        "filter and never about the samples." % grid.noiseSeed))
    pieces.append(writer.emitSizeConstant("impulseLength", len(impulse)))
    pieces.append(writer.emitSizeConstant("stepLength", len(step)))
    pieces.append(writer.emitSizeConstant("noiseLength", len(noise)))
    pieces.append("")
    pieces.append(writer.emitDoubleArray("impulseInput", impulse, perLine=8))
    pieces.append(writer.emitDoubleArray("stepInput", step, perLine=8))
    pieces.append(writer.emitDoubleArray("noiseInput", noise))
    pieces.append("")

    pieces.append(writer.emitComment(
        "The four offline inputs the zero-lag cases use. constant is 700 N, the force-plate-sized\n"
        "level whose steady-state reproduction is exact; ramp is 0.01 per sample; sine is 3 Hz\n"
        "sampled at 1000 Hz."))
    pieces.append(writer.emitSizeConstant("offlineLength", len(constant)))
    pieces.append("")
    pieces.append(writer.emitDoubleArray("constantInput", constant, perLine=8))
    pieces.append(writer.emitDoubleArray("rampInput", ramp, perLine=8))
    pieces.append(writer.emitDoubleArray("sineInput", sine))
    pieces.append("")

    pieces.append(writer.emitComment(
        "scipy.signal.lfilter on coefficients the user supplies directly. numerator and denominator\n"
        "are in ascending powers of z^-1 with a0 == 1, which is scipy's and MATLAB's order."))
    pieces.append("""    struct TransferFunctionCase {
        const char* name;
        const double* numerator;
        std::size_t numeratorSize;
        const double* denominator;
        std::size_t denominatorSize;
        const double* impulseResponse;
        const double* stepResponse;
        const double* noiseResponse;
    };
""")
    rows = []
    for index, (name, b, a) in enumerate(transferFunctionCases()):
        pieces.append(writer.emitDoubleArray("tf%dNumerator" % index, b))
        pieces.append(writer.emitDoubleArray("tf%dDenominator" % index, a))
        pieces.append(writer.emitDoubleArray("tf%dImpulseResponse" % index, scipy.signal.lfilter(b, a, impulse)))
        pieces.append(writer.emitDoubleArray("tf%dStepResponse" % index, scipy.signal.lfilter(b, a, step)))
        pieces.append(writer.emitDoubleArray("tf%dNoiseResponse" % index, scipy.signal.lfilter(b, a, noise)))
        pieces.append("")
        rows.append('        { "%s", tf%dNumerator, %d, tf%dDenominator, %d, tf%dImpulseResponse, '
                    'tf%dStepResponse, tf%dNoiseResponse },'
                    % (name, index, len(b), index, len(a), index, index, index))
    pieces.append(writer.emitSizeConstant("transferFunctionCaseCount", len(rows)))
    pieces.append("    inline constexpr TransferFunctionCase transferFunctionCases[]{")
    pieces.extend(rows)
    pieces.append("    };")
    pieces.append("")

    pieces.append(writer.emitComment(
        "scipy.signal.sosfilt from a zero state, and scipy.signal.sosfilt_zi, which is the state a\n"
        "cascade settles into for a unit input and so is what a steady-state initialisation has to\n"
        "reproduce. initialState holds sectionCount rows of two."))
    pieces.append("""    struct SosFilterCase {
        const char* name;
        const double* sections;
        std::size_t sectionCount;
        const double* initialState;
        const double* impulseResponse;
        const double* stepResponse;
        const double* noiseResponse;
    };
""")
    rows = []
    for index, (name, sos) in enumerate(sosCases()):
        sos = numpy.asarray(sos, dtype=float)
        pieces.append(writer.emitDoubleArray("sos%dSections" % index, sos.reshape(-1), perLine=6))
        pieces.append(writer.emitDoubleArray("sos%dInitialState" % index,
                                             numpy.asarray(scipy.signal.sosfilt_zi(sos)).reshape(-1), perLine=2))
        pieces.append(writer.emitDoubleArray("sos%dImpulseResponse" % index, scipy.signal.sosfilt(sos, impulse)))
        pieces.append(writer.emitDoubleArray("sos%dStepResponse" % index, scipy.signal.sosfilt(sos, step)))
        pieces.append(writer.emitDoubleArray("sos%dNoiseResponse" % index, scipy.signal.sosfilt(sos, noise)))
        pieces.append("")
        rows.append('        { "%s", sos%dSections, %d, sos%dInitialState, sos%dImpulseResponse, '
                    'sos%dStepResponse, sos%dNoiseResponse },'
                    % (name, index, sos.shape[0], index, index, index, index))
    pieces.append(writer.emitSizeConstant("sosFilterCaseCount", len(rows)))
    pieces.append("    inline constexpr SosFilterCase sosFilterCases[]{")
    pieces.extend(rows)
    pieces.append("    };")
    pieces.append("")

    pieces.append(writer.emitComment(
        "scipy.signal.sosfiltfilt with its defaults: odd padding, padlen\n"
        "3*(2*sections+1 - min(#{b2==0}, #{a2==0})). The pad length is written out because the\n"
        "library has to reproduce that formula, not just the filtering."))
    pieces.append("""    struct FiltfiltCase {
        const char* name;
        const double* sections;
        std::size_t sectionCount;
        std::size_t padLength;
        const double* constantOutput;
        const double* rampOutput;
        const double* sineOutput;
        const double* noiseOutput;
    };
""")
    rows = []
    for index, (name, sos) in enumerate(filtfiltCases()):
        sos = numpy.asarray(sos, dtype=float)
        sections = sos.shape[0]
        padLength = 3 * (2 * sections + 1 - min((sos[:, 2] == 0).sum(), (sos[:, 5] == 0).sum()))
        pieces.append(writer.emitDoubleArray("filtfilt%dSections" % index, sos.reshape(-1), perLine=6))
        for suffix, signal in (("Constant", constant), ("Ramp", ramp), ("Sine", sine), ("Noise", noise)):
            pieces.append(writer.emitDoubleArray("filtfilt%d%sOutput" % (index, suffix),
                                                 scipy.signal.sosfiltfilt(sos, signal)))
        pieces.append("")
        rows.append('        { "%s", filtfilt%dSections, %d, %d, filtfilt%dConstantOutput, '
                    'filtfilt%dRampOutput, filtfilt%dSineOutput, filtfilt%dNoiseOutput },'
                    % (name, index, sections, int(padLength), index, index, index, index))
    pieces.append(writer.emitSizeConstant("filtfiltCaseCount", len(rows)))
    pieces.append("    inline constexpr FiltfiltCase filtfiltCases[]{")
    pieces.extend(rows)
    pieces.append("    };")

    return writer.emitHeader(
        guardName="goldens_Filtering_h",
        moduleName="filtering",
        description="lfilter, sosfilt, sosfilt_zi and sosfiltfilt output for the run-time filters.",
        includes=["<cstddef>"],
        body="\n".join(pieces))
