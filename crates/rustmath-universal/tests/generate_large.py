"""Generate independent, deterministic parameter sweeps for the Rust lab."""
import argparse
import json
import math
from pathlib import Path

import mpmath as mp
import scipy.special as sc
import sympy as sp

COUNTS = dict(algebra=15000, integrals=20000, calculus=10000, differential=10000,
              linear_algebra=10000, optimization=5000, statistics=10000,
              special=10000, engineering=10000)
x, a, b = sp.symbols("x a b", real=True)
# The symbolic oracle runs once per template, never on solver output.
poly = a*x**3 + b*x**2 + x
derivative = sp.lambdify((x, a, b), sp.diff(poly, x), "math")
area = sp.lambdify((a, b), sp.integrate(poly, (x, 0, 2)), "math")
solution = sp.lambdify((x, a, b), b + sp.integrate(a*x**2, (x, 0, x)), "math")
det = sp.lambdify((a,b), sp.Matrix([[a,2,3],[1,b,4],[2,3,1]]).det(), "math")
mp.mp.dps = 50


def scalar(expr, expected):
    y = float(expected)
    assert math.isfinite(y)
    return expr, {"value": y}


def samples(expr, f):
    return expr, {"samples": [[t, float(f(t))] for t in (-1, 0, 0.5, 2)]}


def case(group, i):
    # Four variants per group, coefficients vary independently.
    n, kind = divmod(i, 4)
    p, q = 1 + n % 97, 1 + n // 97
    k = n+1
    if group == "algebra":
        if kind == 0:
            return f"{p}*x+{q}=0", {"roots": [[-q/p, 0]]}
        if kind == 1:
            return f"(x-{p})*(x+{q})=0", {"roots": [[p, 0], [-q, 0]]}
        if kind == 2:
            return scalar(f"({p}^2+{q})/({p}+{q})", sp.Rational(p*p+q, p+q))
        return samples(f"expand(({p}*x-{q})^3)", lambda t: (p*t-q)**3)
    if group == "integrals":
        if kind == 0:
            return scalar(f"integrate({p}*x^3+{q}*x^2+x,x,0,2)", area(p,q))
        if kind == 1:
            return scalar(f"integrate(x*cos({k}*x^2),x,0,1)", mp.sin(k)/(2*k))
        if kind == 2:
            return scalar(f"integrate({p}*x+{q},x,3,-1)", -4*(p+q))
        return f"integrate({p}*x^2+{q},x)", {"differences": [[t,p*t**3/3+q*t] for t in (-1,0,1,2)]}
    if group == "calculus":
        if kind == 0:
            return samples(f"diff({p}*x^3+{q}*x^2+x,x)", lambda t: derivative(t,p,q))
        if kind == 1:
            return samples(f"diff(sin({p}*x+{q}),x)", lambda t: p*math.cos(p*t+q))
        if kind == 2:
            return scalar(f"limit((x^2-{k*k})/(x-{k}),x,{k})", 2*k)
        return scalar(f"limit(({p}*x+1)/({q}*x+1),x,1)", (p+1)/(q+1))
    if group == "differential":
        if kind == 0:
            return samples(f"ode(y'={p}*x^2,y(0)={q})", lambda t: solution(t,p,q))
        if kind == 1:
            return samples(f"ode(y'={p}*x+{q},y(0)=1)", lambda t: 1+p*t*t/2+q*t)
        if kind == 2:
            return samples(f"ode(y'={p},y(1)={q})", lambda t: q+p*(t-1))
        return samples(f"ode(y''={p},y(0)={q},y'(0)=1)", lambda t: q+t+p*t*t/2)
    if group == "linear_algebra":
        rows, value = [
            (f"{p}&2\\\\3&{q}",p*q-6),
            (f"{p}&2&3\\\\1&{q}&4\\\\2&3&1",det(p,q)),
            (f"0&{p}\\\\{q}&1",-p*q),
            (f"{p}&{q}\\\\{2*p}&{2*q}",0),
        ][kind]
        return scalar(r"matrix(\det\begin{pmatrix}"+rows+r"\end{pmatrix})",value)
    if group == "optimization":
        return [
            scalar(f"global_minimize((x-{p})^2+{q},x,0,100)",q),
            scalar(f"maximize({q}-(x+{p})^2,x,-100,0)",q),
            scalar(f"global_minimize({p}*x+{q},x,-2,4)",q-2*p),
            scalar(f"maximize({p}*x^2-{q},x,-3,2)",9*p-q),
        ][kind]
    if group == "statistics":
        if kind == 0:
            return scalar(f"mean({p},0,{q})",(p+q)/3)
        if kind == 1:
            return scalar(f"variance([{p},{q}])",(p-q)**2/4)
        if kind == 2:
            return scalar(f"median([{p},{q},7])",sorted([p,q,7])[1])
        return scalar(f"normal_cdf({p},{q},20)", sc.ndtr((p-q)/20))
    if group == "special":
        name = ["erf","erfc","log1p","normalpdf"][kind]
        z = k/2500
        y = [sc.erf(z),sc.erfc(z),math.log1p(z),math.exp(-z*z/2)/math.sqrt(2*math.pi)][kind]
        return scalar(rf"certified(\operatorname{{{name}}}({k}/2500),14)",y)
    if group == "engineering":
        return [
            scalar(f"units({p} [kN] / {q} [mm^2] -> [MPa])",1000*p/q),
            scalar(f"units({k} [degC] -> [K])",k+273.15),
            scalar(f"units({p} [m] / {q} [s] -> [km/h])",3.6*p/q),
            scalar(f"units({k} [cm] -> [m])",k/100),
        ][kind]
    raise ValueError(group)


def generate(path, smoke):
    seen = set()
    with path.open("w", encoding="utf8") as out:
        for group, count in COUNTS.items():
            for i in range(count if not smoke else 16):
                expr, checks = case(group, i)
                if expr in seen:
                    raise ValueError(f"Duplicate: {expr}")
                seen.add(expr)
                row = dict(group=group, request=dict(input=expr), **checks)
                print(json.dumps(row, allow_nan=False, separators=(",",":")), file=out)
    print(f"{len(seen)} unique cases")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    generate(args.output, args.smoke)
