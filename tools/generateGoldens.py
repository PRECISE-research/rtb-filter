#!/usr/bin/env python3
"""Regenerate the committed golden headers under test/support/goldens/.

    python tools/generateGoldens.py            rewrite the headers
    python tools/generateGoldens.py --check    fail if any of them would change beyond rounding

Every module in tools/goldens/ that defines headerName and generate() is an area and writes exactly
one header. The driver finds them that way rather than from a list, so adding goldens is adding a
module and a header and editing nothing shared.

Rerunning on the machine that wrote them leaves git diff empty: the headers carry no date and no
library version, and every random draw goes through numpy.random.default_rng with a fixed seed.
Another platform's libm rounds a few last digits differently even under the pinned numpy and scipy,
so --check compares the numbers to a tolerance and the surrounding text exactly.
"""

import argparse
import importlib
import io
import math
import pathlib
import pkgutil
import re
import sys

# A __pycache__ beside the modules is untracked clutter in a tree whose freshness check is a diff.
sys.dont_write_bytecode = True

toolsDirectory = pathlib.Path(__file__).resolve().parent
repositoryRoot = toolsDirectory.parent
outputDirectory = repositoryRoot / "test" / "support" / "goldens"


def findAreaModules():
    sys.path.insert(0, str(toolsDirectory))
    import goldens

    areas = []
    for information in sorted(pkgutil.iter_modules(goldens.__path__), key=lambda i: i.name):
        module = importlib.import_module("goldens." + information.name)
        if hasattr(module, "generate") and hasattr(module, "headerName"):
            areas.append((information.name, module))
    return areas


def readExisting(path):
    if not path.exists():
        return None
    with io.open(path, "r", encoding="utf-8", newline="") as handle:
        return handle.read()


def writeHeader(path, text):
    with io.open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)


numberPattern = re.compile(r"-?(?:\d+\.\d*|\.\d+|\d+)(?:[eE][-+]?\d+)?")
# Relative to the larger magnitude; 1e-14 is about 45 ulp of a double, well above what a libm
# difference produces and far below any tolerance a test applies to these numbers.
checkTolerance = 1e-14


def compareWithinTolerance(existing, regenerated):
    """None when the two texts agree to within checkTolerance, else a reason."""
    if numberPattern.sub("#", existing) != numberPattern.sub("#", regenerated):
        return "the text around the numbers differs"
    worst = 0.0
    worstPair = None
    for old, new in zip(numberPattern.finditer(existing), numberPattern.findall(regenerated)):
        a, b = float(old.group(0)), float(new)
        if a == b:
            continue
        if not (math.isfinite(a) and math.isfinite(b)):
            return "%s became %s" % (old.group(0), new)
        relative = abs(a - b) / max(abs(a), abs(b))
        if relative > worst:
            worst = relative
            line = existing.count(chr(10), 0, old.start()) + 1
            worstPair = "%s became %s at line %d" % (old.group(0), new, line)
    if worst > checkTolerance:
        return "a number moved by %.3g relative: %s" % (worst, worstPair)
    return None if worst == 0.0 else "within tolerance, worst %.3g relative: %s" % (worst, worstPair)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true",
                       help="do not write; exit non-zero if any header is out of date")
    arguments = parser.parse_args()

    import numpy
    import scipy

    # On stdout, not in the headers, where a different scipy would show as a regenerated diff.
    print("numpy %s, scipy %s, python %d.%d.%d"
          % (numpy.__version__, scipy.__version__, *sys.version_info[:3]))

    outputDirectory.mkdir(parents=True, exist_ok=True)
    staleHeaders = []
    for name, module in findAreaModules():
        path = outputDirectory / module.headerName
        text = module.generate()
        existing = readExisting(path)
        if existing == text:
            print("  %-20s %-24s unchanged" % (name, module.headerName))
            continue
        if arguments.check:
            verdict = compareWithinTolerance(existing or "", text)
            if verdict is None or verdict.startswith("within tolerance"):
                print("  %-20s %-24s %s" % (name, module.headerName, verdict or "unchanged"))
                continue
            staleHeaders.append(module.headerName)
            print("  %-20s %-24s OUT OF DATE: %s" % (name, module.headerName, verdict))
        else:
            staleHeaders.append(module.headerName)
            writeHeader(path, text)
            print("  %-20s %-24s written, %d bytes" % (name, module.headerName, len(text)))

    if arguments.check and staleHeaders:
        print("out of date: %s" % ", ".join(staleHeaders))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
