"""Cross-check the installed RustMath Python binding. Optional local CAS executables only."""
import argparse
from fractions import Fraction
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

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
    cases = []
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
                    cases.append((k, m, c, Fraction(str(lo)), Fraction(str(hi)), actual))
    print(f"mpmath: {len(cases)} primitive differences")
    return cases


def maple(cases, executable):
    # Only generated integer literals are passed to the local CAS.
    program = []
    for a, b, c, _ in cases:
        program.append(f'printf("RM:%a\\n",sort([solve(abs({a}*x+{b})=x+({c}),x)])):')
    code = "\n".join(program)
    run = subprocess.run([executable, "-q"], input=code+"\nquit;\n", text=True,
                         capture_output=True, check=True, timeout=120)
    lines = [s.split("RM:", 1)[1].strip().strip("[]") for s in run.stdout.splitlines() if "RM:" in s]
    if len(lines) != len(cases):
        raise AssertionError((executable, len(lines), run.stderr))
    for line, case in zip(lines, cases):
        if [Fraction(s.strip()) for s in line.split(",") if s.strip()] != case[-1]:
            raise AssertionError((case, line))
    print(f"{executable}: {len(cases)} complete root sets")


def kernel_path(explicit=None):
    path = explicit or os.getenv("RUSTMATH_WOLFRAM_KERNEL")
    if path:
        return Path(path).expanduser().resolve(strict=True)
    found = shutil.which("WolframKernel")
    if found:
        return Path(found)
    if os.name == "nt":
        for folder in ("ProgramW6432", "ProgramFiles", "LOCALAPPDATA"):
            if folder not in os.environ:
                continue
            root = Path(os.environ[folder]) / "Wolfram Research"
            for product in ("Wolfram Engine", "WolframEngine", "Wolfram", "Mathematica"):
                paths = list((root / product).glob("*/WolframKernel.exe"))
                if paths:
                    return max(paths, key=lambda p: p.stat().st_mtime)
    raise FileNotFoundError("WolframKernel not found. Set --wolfram-kernel PATH.")


def wolfram_source(roots, areas):
    # No user-supplied expressions, credentials or cloud calls.
    lines = ['Clear[x];', 'Print["RM-READY"];']
    for i, (a, b, c, _) in enumerate(roots):
        lines.append(
            f'Print["RM-R{i}:",StringRiffle[ToString[#,InputForm]& /@ '
            f'SolveValues[Abs[{a} x+{b}]==x+({c}),x,Reals],","]];')
    for i, (k, m, c, lo, hi, _) in enumerate(areas):
        lines.append(
            f'Print["RM-I{i}:",ToString[InputForm[N[NIntegrate['
            f'x^({k}-1) Log[x]^{m}/(1+{c} x^{k}),{{x,{lo},{hi}}},'
            'WorkingPrecision->40],MachinePrecision]]]];')
    return "\n".join(lines) + "\n"


def check_wolfram(output, roots, areas):
    results = {}
    for line in output.splitlines():
        key, sep, value = line.strip().partition(":")
        if not sep or not key.startswith("RM-"):
            continue
        if key in results:
            raise ValueError(f"Repeated kernel result: {key}")
        results[key] = value.strip()
    for i, (*_, expected) in enumerate(roots):
        raw = results.pop(f"RM-R{i}", None)
        if raw is None:
            raise ValueError(f"Missing kernel root set {i}")
        actual = sorted(Fraction(v.strip()) for v in raw.split(",")) if raw else []
        if actual != expected:
            raise AssertionError((i, actual, expected))
    for i, (*_, expected) in enumerate(areas):
        raw = results.pop(f"RM-I{i}", None)
        if raw is None:
            raise ValueError(f"Missing kernel integral {i}")
        actual = float(raw.replace("*^", "e"))
        if not math.isclose(actual, expected, rel_tol=1e-7, abs_tol=1e-9):
            raise AssertionError((i, actual, expected))
    if results:
        raise ValueError(f"Unexpected results: {list(results)}")


def wolfram(roots, areas, explicit=None):
    kernel = kernel_path(explicit)
    with tempfile.TemporaryDirectory(suffix="_x") as tmp:
        script = Path(tmp) / "verify.wls"
        script.write_text(wolfram_source(roots, areas), encoding="ascii")
        flags = ["-noicon"] if os.name == "nt" else []
        run = subprocess.run(
            [str(kernel), *flags, "-noinit", "-noprompt", "-script", str(script)],
            stdin=subprocess.DEVNULL, capture_output=True, text=True, errors="replace",
            timeout=180, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    if "RM-READY" not in run.stdout.splitlines():
        raise RuntimeError(f"{kernel} did not start the test (exit {run.returncode}). Check activation with "
                           "wolframscript -activate. No Wolfram comparisons completed.")
    run.check_returncode()
    check_wolfram(run.stdout, roots, areas)
    print(f"Wolfram Engine: {len(roots)} complete root sets, {len(areas)} integrals")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wolfram", action="store_true", help="Find and test a local Wolfram Engine")
    parser.add_argument("--wolfram-kernel", help="Use this local WolframKernel executable")
    parser.add_argument("--cmaple")
    args = parser.parse_args()
    samples = equations()
    integrals = moments()
    if args.wolfram or args.wolfram_kernel:
        try:
            wolfram(samples, integrals, args.wolfram_kernel)
        except (OSError, RuntimeError, subprocess.SubprocessError, ValueError) as error:
            parser.exit(1, f"Wolfram verification failed: {error}\n")
    if args.cmaple:
        maple(samples, args.cmaple)
