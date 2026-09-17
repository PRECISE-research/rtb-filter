"""Shared formatting for the generated golden headers.

This module has no generate(), so the driver does not treat it as an area.
"""

import math

# Enough digits that every value round-trips through the C++ compiler unchanged. Anything shorter
# would quietly move the goldens by an ulp or two and make a tolerance of 1e-15 meaningless.
doubleFormat = "%.17g"

licenceBlock = """/* -------------------------------------------------------------------------- *
 * Copyright (c) 2010-2016 C. Pizzolato, M. Reggiani                          *
 *                                                                            *
 * Licensed under the Apache License, Version 2.0 (the "License");            *
 * you may not use this file except in compliance with the License.           *
 * You may obtain a copy of the License at:                                   *
 * http://www.apache.org/licenses/LICENSE-2.0                                 *
 *                                                                            *
 * Unless required by applicable law or agreed to in writing, software        *
 * distributed under the License is distributed on an "AS IS" BASIS,          *
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.   *
 * See the License for the specific language governing permissions and        *
 * limitations under the License.                                             *
 * -------------------------------------------------------------------------- */
"""

bannerTemplate = """
// GENERATED FILE -- DO NOT EDIT BY HAND.
//
// Written by tools/generateGoldens.py from tools/goldens/{moduleName}.py. To change it, change that
// module and rerun
//
//     python tools/generateGoldens.py
//
// then commit the result. Every number below is scipy or numpy output, or the analytic replica the
// module documents; none of it is this library's own output, because a golden taken from the code
// under test asserts only that the code has not changed, not that it is right.
//
// There is deliberately no date and no library version in this file. Either would make a
// regeneration differ from the committed copy even when every number is identical, and the
// freshness check is exactly "rerun the generator and see git diff stay empty". The versions this
// was last generated with are in tools/README.md.
//
// {description}
"""


def formatDouble(value):
    """One double, at repr quality. Refuses anything a C++ literal cannot carry."""
    number = float(value)
    if not math.isfinite(number):
        raise ValueError("a golden value is not finite: %r" % (value,))
    return doubleFormat % number


def emitHeader(guardName, moduleName, description, includes, body):
    """The whole file: licence, banner, guard, includes, namespace, body."""
    lines = [licenceBlock]
    lines.append(bannerTemplate.format(moduleName=moduleName, description=description))
    lines.append("#ifndef %s" % guardName)
    lines.append("#define %s" % guardName)
    lines.append("")
    for include in includes:
        # An empty entry is the blank line between the standard-library block and the project block.
        lines.append("#include %s" % include if include else "")
    if includes:
        lines.append("")
    lines.append("namespace goldens {")
    lines.append(body.rstrip("\n"))
    lines.append("}// namespace goldens")
    lines.append("")
    lines.append("#endif")
    lines.append("")
    return "\n".join(lines)


def emitDoubleArray(name, values, perLine=4, indent="    "):
    """inline constexpr double <name>[]{...}, wrapped so the file stays readable."""
    values = [formatDouble(v) for v in values]
    if not values:
        raise ValueError("golden array %s is empty" % name)
    lines = ["%sinline constexpr double %s[]{" % (indent, name)]
    for start in range(0, len(values), perLine):
        lines.append("%s    %s," % (indent, ", ".join(values[start:start + perLine])))
    lines.append("%s};" % indent)
    return "\n".join(lines)


def emitComplexArray(name, values, perLine=2, indent="    "):
    """A complex sequence as interleaved real, imaginary pairs."""
    flattened = []
    for value in values:
        flattened.append(complex(value).real)
        flattened.append(complex(value).imag)
    return emitDoubleArray(name, flattened, perLine=2 * perLine, indent=indent)


def emitSizeConstant(name, value, indent="    "):
    return "%sinline constexpr std::size_t %s = %d;" % (indent, name, int(value))


def emitDoubleConstant(name, value, indent="    "):
    return "%sinline constexpr double %s = %s;" % (indent, name, formatDouble(value))


def emitComment(text, indent="    "):
    return "\n".join("%s// %s" % (indent, line) for line in text.strip("\n").split("\n"))
