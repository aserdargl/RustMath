"""Exercise the stable command line shared by older and current RustMath binaries."""
import argparse
import json
import math
from fractions import Fraction
from pathlib import Path
import subprocess

CASES = {
    "2+3*4": 14, "(2+3)*4": 20, "2^5": 32, "1/3+1/6": 0.5,
    "sin(0)": 0, "cos(0)": 1, r"\sqrt{81}": 9, r"\frac{21}{7}": 3,
}


def invoke(cli, mode, source):
    return subprocess.check_output(
        [str(cli.resolve()), "--to", mode, source], text=True, encoding="utf8", timeout=30
    ).strip()


def check_values(candidate, baseline=None):
    for expr, expected in CASES.items():
        current = float(Fraction(invoke(candidate, "eval", expr)))
        reference = float(Fraction(invoke(baseline, "eval", expr))) if baseline else expected
        if not all(math.isclose(value, expected, rel_tol=1e-12, abs_tol=1e-14)
                   for value in (reference, current)):
            raise ValueError(f"{expr} expected {expected}, baseline {reference}, current {current}")


def compare(candidate, baseline=None):
    check_values(candidate, baseline)
    for expr in ["x^2=4", "1/3+1/6", "diff(x^3,x)"]:
        legacy = json.loads(invoke(candidate, "universal", expr))
        request = json.dumps({"schema_version": 1, "input": expr})
        versioned = json.loads(invoke(candidate, "universal-json", request))
        if (versioned.pop("schema_version", None) != 1 or legacy != versioned
                or legacy["status"] != "Solved"):
            raise ValueError(f"Incompatible wire response for {expr}")
    print(f"{len(CASES)} CLI cases and 3 wire cases passed")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("--baseline", type=Path)
    args = parser.parse_args()
    compare(args.candidate, args.baseline)
