#!/usr/bin/env python3
"""Regenerate the committed golden headers under test/support/goldens/.

    python tools/generateGoldens.py            rewrite the headers
    python tools/generateGoldens.py --check    fail if any of them would change

Every module in tools/goldens/ that defines headerName and generate() is an area and writes exactly
one header. The driver finds them that way rather than from a list, so adding goldens is adding a
module and a header and editing nothing shared.

Rerunning must leave git diff empty. That is why the generated headers carry no date and no library
version, and why every random draw goes through numpy.random.default_rng with a fixed seed.
"""

import argparse
import importlib
import io
import pathlib
import pkgutil
import sys

# The goldens package is imported from inside the repository, and a __pycache__ next to the modules
# is untracked clutter in a tree whose whole freshness check is "git diff is empty".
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
    # newline="" so that a stray CR would show up as a difference instead of being normalised away.
    with io.open(path, "r", encoding="utf-8", newline="") as handle:
        return handle.read()


def writeHeader(path, text):
    # LF on every platform, to match .gitattributes.
    with io.open(path, "w", encoding="utf-8", newline="\n") as handle:
        handle.write(text)


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--check", action="store_true",
                       help="do not write; exit non-zero if any header is out of date")
    arguments = parser.parse_args()

    import numpy
    import scipy

    # On stdout, not in the headers: a version stamped into a generated file makes a regeneration
    # differ from the committed copy on a machine with a different scipy, for no numerical reason.
    print("numpy %s, scipy %s, python %d.%d.%d"
          % (numpy.__version__, scipy.__version__, *sys.version_info[:3]))

    outputDirectory.mkdir(parents=True, exist_ok=True)
    staleHeaders = []
    for name, module in findAreaModules():
        path = outputDirectory / module.headerName
        text = module.generate()
        if readExisting(path) == text:
            print("  %-20s %-24s unchanged" % (name, module.headerName))
            continue
        staleHeaders.append(module.headerName)
        if arguments.check:
            print("  %-20s %-24s OUT OF DATE" % (name, module.headerName))
        else:
            writeHeader(path, text)
            print("  %-20s %-24s written, %d bytes" % (name, module.headerName, len(text)))

    if arguments.check and staleHeaders:
        print("out of date: %s" % ", ".join(staleHeaders))
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
