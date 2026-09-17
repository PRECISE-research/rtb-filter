"""scipy.signal.freqz, including the complex-coefficient case the library gets wrong today.

The library evaluates its response at exp(+jw) and then negates the phase, two errors that cancel
for real coefficients and do not cancel for complex ones. The complex case below is the oracle that
separates the two conventions, so it has to come from scipy and not from the library.
"""

import numpy
import scipy.signal

from . import grid
from . import writer

headerName = "FrequencyResponse.h"

# The single point the complex counter-example is stated at: 20 Hz at a 1 kHz rate.
counterExampleRadiansPerSample = 2.0 * numpy.pi * 20.0 / 1000.0

complexNumerator = numpy.array([1.0 + 0.0j, 0.0 + 0.5j])
complexDenominator = numpy.array([1.0 + 0.0j, -0.3 + 0.2j])


def generate():
    radiansPerSample = grid.gridNormalised * 2.0 * numpy.pi
    realNumerator, realDenominator = scipy.signal.butter(4, 6.0, fs=1000.0, output="ba")
    _, realResponse = scipy.signal.freqz(realNumerator, realDenominator, worN=radiansPerSample)
    _, complexResponse = scipy.signal.freqz(complexNumerator, complexDenominator, worN=radiansPerSample)
    _, atCounterExample = scipy.signal.freqz(complexNumerator, complexDenominator,
                                             worN=numpy.array([counterExampleRadiansPerSample]))
    _, realAtCounterExample = scipy.signal.freqz(realNumerator, realDenominator,
                                                 worN=numpy.array([counterExampleRadiansPerSample]))
    secondOrderNumerator, secondOrderDenominator = scipy.signal.butter(2, 6.0, fs=1000.0, output="ba")
    _, secondOrderAtCounterExample = scipy.signal.freqz(secondOrderNumerator, secondOrderDenominator,
                                                        worN=numpy.array([counterExampleRadiansPerSample]))

    pieces = []
    pieces.append(writer.emitComment(
        "Radians per sample, responseGridNormalised[i] * 2*pi, so the grid stops just under pi."))
    pieces.append(writer.emitDoubleArray("responseGridRadiansPerSample", radiansPerSample))
    pieces.append("")

    pieces.append(writer.emitComment(
        "A real 4th-order Butterworth. For real coefficients the two sign conventions agree, so\n"
        "these numbers must not move when the response is rewritten in z^-1."))
    pieces.append(writer.emitDoubleArray("realNumerator", realNumerator))
    pieces.append(writer.emitDoubleArray("realDenominator", realDenominator))
    pieces.append(writer.emitSizeConstant("realNumeratorSize", len(realNumerator)))
    pieces.append(writer.emitSizeConstant("realDenominatorSize", len(realDenominator)))
    pieces.append(writer.emitDoubleArray("realMagnitude", numpy.abs(realResponse)))
    pieces.append(writer.emitDoubleArray("realPhaseRad", numpy.angle(realResponse)))
    pieces.append("")

    pieces.append(writer.emitComment(
        "b = {1, 0.5j}, a = {1, -0.3+0.2j}. Complex coefficients are asymmetric in w, so the sign\n"
        "of the exponent stops cancelling and this is where the two conventions part company."))
    pieces.append(writer.emitComplexArray("complexNumerator", complexNumerator))
    pieces.append(writer.emitComplexArray("complexDenominator", complexDenominator))
    pieces.append(writer.emitSizeConstant("complexNumeratorSize", len(complexNumerator)))
    pieces.append(writer.emitSizeConstant("complexDenominatorSize", len(complexDenominator)))
    pieces.append(writer.emitDoubleArray("complexMagnitude", numpy.abs(complexResponse)))
    pieces.append(writer.emitDoubleArray("complexPhaseRad", numpy.angle(complexResponse)))
    pieces.append("")

    pieces.append(writer.emitComment(
        "The single counter-example point, at 20 Hz for a 1000 Hz rate."))
    pieces.append(writer.emitDoubleConstant("counterExampleRadiansPerSample", counterExampleRadiansPerSample))
    pieces.append(writer.emitDoubleConstant("complexMagnitudeAtCounterExample", abs(atCounterExample[0])))
    pieces.append(writer.emitDoubleConstant("complexPhaseRadAtCounterExample", numpy.angle(atCounterExample[0])))
    pieces.append(writer.emitDoubleConstant("realMagnitudeAtCounterExample", abs(realAtCounterExample[0])))
    pieces.append(writer.emitDoubleConstant("realPhaseRadAtCounterExample", numpy.angle(realAtCounterExample[0])))
    pieces.append("")
    pieces.append(writer.emitComment(
        "The same point for the second-order design, which is what testLegacyBehaviour pins so that\n"
        "the real-coefficient answer is shown not to move when the convention is fixed."))
    pieces.append(writer.emitDoubleArray("secondOrderNumerator", secondOrderNumerator))
    pieces.append(writer.emitDoubleArray("secondOrderDenominator", secondOrderDenominator))
    pieces.append(writer.emitDoubleConstant("secondOrderMagnitudeAtCounterExample",
                                            abs(secondOrderAtCounterExample[0])))
    pieces.append(writer.emitDoubleConstant("secondOrderPhaseRadAtCounterExample",
                                            numpy.angle(secondOrderAtCounterExample[0])))

    return writer.emitHeader(
        guardName="goldens_FrequencyResponse_h",
        moduleName="frequencyResponse",
        description="scipy.signal.freqz for a real and a complex-coefficient transfer function.",
        includes=["<cstddef>", "", '"support/goldens/ResponseGrid.h"'],
        body="\n".join(pieces))
