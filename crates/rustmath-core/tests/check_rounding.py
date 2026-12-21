"""Compare CLI midpoint rounding against exact SymPy values (no float inputs)."""
import subprocess
import sys

import sympy as sp


def expected(value, mode, digits):
    scaled = abs(value) * 10**digits
    whole = int(sp.floor(scaled))
    delta = scaled - whole - sp.Rational(1, 2)
    if delta > 0 or (delta == 0 and (mode == "half-away" or whole % 2)):
        whole += 1
    sign = "-" if value < 0 and whole else ""
    if not digits:
        return sign + str(whole)
    a, b = divmod(whole, 10**digits)
    return f"{sign}{a}.{b:0{digits}d}"


def check(cli):
    count = 0
    for expr in ("sin(pi/6)+1", "cos(pi/3)+1", "1/2+sin(0)", "sqrt(2)^2/4",
                 "sin(pi/2)/2", "sqrt(2)^(-2)", "sin(-pi/6)", "sqrt(2)^2/4-1/10^80",
                 "cos(pi/3)+1/10^80", "sin(pi/6)/100+1", "1/2+sin(1/10^90)"):
        value = sp.sympify(expr)
        for digits in (0, 2):
            for mode in ("half-away", "half-even"):
                result = subprocess.check_output(
                    [cli, "--to", "decimal", "--digits", str(digits), "--rounding", mode, expr],
                    text=True, timeout=30,
                ).strip()
                want = expected(value, mode, digits)
                if result != want:
                    raise AssertionError((expr, digits, mode, want, result))
                count += 1
    print(f"{count} exact SymPy comparisons passed")


if __name__ == "__main__":
    check(sys.argv[1])
