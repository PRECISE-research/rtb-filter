"""The shared normalised frequency grid, written out once for every area that samples a response."""

import math

from . import grid
from . import writer

headerName = "ResponseGrid.h"


def generate():
    body = "\n".join([
        writer.emitComment(
            "Normalised to the sample rate: a design at sampleRateHz is evaluated at\n"
            "responseGridNormalised[i] * sampleRateHz, which is exactly how the generator evaluated\n"
            "it, so the product is the same double on both sides.\n"
            "Log-spaced from 1e-4 to just under 0.5, so the grid never lands on Nyquist."),
        writer.emitSizeConstant("responseGridPointCount", grid.gridPointCount),
        "",
        writer.emitDoubleArray("responseGridNormalised", grid.gridNormalised),
        "",
        writer.emitComment(
            "20*log10(1/sqrt(2)), the level every -3 dB statement in the suite is measured against.\n"
            "Spelled out here once so that no test carries its own rounded copy of it."),
        writer.emitDoubleConstant("minusThreeDecibels", 20.0 * math.log10(1.0 / math.sqrt(2.0))),
    ])
    return writer.emitHeader(
        guardName="goldens_ResponseGrid_h",
        moduleName="responseGrid",
        description="The frequency grid the response goldens are sampled on, and the -3 dB level.",
        includes=["<cstddef>"],
        body=body)
