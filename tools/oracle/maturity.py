"""Cross-check the installed RustMath Python binding. Optional local CAS executables only."""
import argparse
from fractions import Fraction
import json
import math
import subprocess

import mpmath as mp
import sympy as sp
import rustmath_py as rust


def solve(source):
    result = json.loads(rust.solve_universal_json(source))
    if result["status"] not in ("Solved", "NoSolution"):
        raise AssertionError((source, result))
    return result


def equations():
    x = sp.Symbol("x", real=True)
    cases = []
    for a in (2, 3, 5):
        for b in range(1, 5):
            for c in (-3, 0, 1, 4):
                source = f"abs({a}*x+{b})=x+({c})"
                ans = solve(source)
                actual = sorted(Fraction(r["exact"]) for r in ans["roots"])
                expected = sorted(Fraction(str(v)) for v in
                                  sp.solveset(sp.Abs(a*x+b)-x-c, x, domain=sp.S.Reals))
                if actual != expected or not ans["assurance"]["complete"]:
                    raise AssertionError((source, actual, expected))
                cases.append((a, b, c, expected))
    print(f"SymPy: {len(cases)} complete root sets")
    return cases


def moments():
    mp.mp.dps = 45
    count = 0
    for k in (1, 2, 3, 5):
        for m in (1, 2):
            for c in (1, 3):
                w = "" if k == 1 else f"x^{k-1}*"
                log = "ln(x)" if m == 1 else "ln(x)^2"
                src = f"integrate({w}{log}/(1+{c}*x^{k}),x)"
                result = solve(src)["result"]
                if not result.endswith(" + C"):
                    raise AssertionError((src, result))
                # Exercise the LaTeX emitted for the editor, independently of the AST.
                def primitive(t):
                    return rust.evaluate_formula(result[:-4], {"x": t})
                for lo, hi in ((0.25, 0.8), (0.8, 1.75)):
                    area = mp.quad(lambda x: x**(k-1)*mp.log(x)**m/(1+c*x**k), [lo, hi])
                    actual = primitive(hi) - primitive(lo)
                    if not math.isclose(actual, float(area), rel_tol=1e-7, abs_tol=1e-9):
                        raise AssertionError((src, lo, hi, actual, area))
                    count += 1
    print(f"mpmath: {count} primitive differences")


def external(cases, executable, wolfram):
    # Only generated integer literals are passed to the local CAS.
    program = []
    for a, b, c, _ in cases:
        if wolfram:
            program.append(f'Print["RM:",StringRiffle[ToString[#,InputForm]& /@ '
                           f'Sort[x /. Solve[Abs[{a} x+{b}]==x+({c}),x,Reals]],","]];')
        else:
            program.append(f'printf("RM:%a\\n",sort([solve(abs({a}*x+{b})=x+({c}),x)])):')
    code = "\n".join(program)
    cmd = [executable, "-noprompt", "-run", code+"\nQuit[]"] if wolfram else [executable, "-q"]
    run = subprocess.run(cmd, input="" if wolfram else code+"\nquit;\n", text=True,
                         capture_output=True, check=True, timeout=120)
    lines = [s.split("RM:", 1)[1].strip().strip("[]") for s in run.stdout.splitlines() if "RM:" in s]
    if len(lines) != len(cases):
        raise AssertionError((executable, len(lines), run.stderr))
    for line, case in zip(lines, cases):
        if [Fraction(s.strip()) for s in line.split(",") if s.strip()] != case[-1]:
            raise AssertionError((case, line))
    print(f"{executable}: {len(cases)} complete root sets")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wolfram-kernel")
    parser.add_argument("--cmaple")
    args = parser.parse_args()
    samples = equations()
    moments()
    if args.wolfram_kernel:
        external(samples, args.wolfram_kernel, True)
    if args.cmaple:
        external(samples, args.cmaple, False)
