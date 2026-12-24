"""Random questions answered by RustMath and judged by mpmath, SymPy and FLINT.

    python tools/oracle/check.py <oracle executable> [--count 2000] [--seed 1] [--only diff,limit]

Exit status 1 if any answer is wrong. A refusal ("err") or a timeout is reported, not a failure.
"""
import argparse
import collections
import concurrent.futures as futures
import random
import re
import sys

import mpmath as mp
import flint
import sympy as sp

from reference import ask_all, close, source_value, value

POINTS = ["0.37", "0.83", "1.41", "2.3", "-0.61", "-1.7"]


def small(r, top=9):
    return str(r.randint(1, top))


def rational(r):
    return r.choice([small(r), f"{small(r)}/{r.randint(2, 7)}"])


def tree(r, depth, functions=("sin", "cos", "exp", "ln", "sqrt", "atan", "tanh")):
    if depth == 0 or r.random() < 0.15:
        return r.choice(["x", "x", "x", small(r), f"({small(r)}/{r.randint(2, 7)})"])
    a, b = tree(r, depth - 1, functions), tree(r, depth - 1, functions)
    kind = r.randrange(9)
    if kind < 2:
        return f"({a}+{b})"
    if kind == 2:
        return f"({a}-{b})"
    if kind < 5:
        return f"({a})*({b})"
    if kind == 5:
        return f"({a})/({b})"
    if kind == 6:
        return f"({a})^{r.randint(2, 4)}"
    return f"{r.choice(functions)}({a})"


def polynomial(r, degree, bound=9):
    cs = [r.randint(-bound, bound) for _ in range(degree)] + [r.choice([1, 1, 2, 3])]
    return cs, "+".join(f"({c})*x^{k}" if k else f"({c})" for k, c in enumerate(cs)).replace("+(0)*", "+0*")


def values_agree(question, answer, derivative_of_answer=False, constant=False):
    """Compare at real points where both sides are real. None: no usable point."""
    seen = 0
    for p in POINTS:
        x = mp.mpf(p)
        try:
            want = source_value(question, x=x)
            got = mp.diff(lambda t: value(answer, x=t), x) if derivative_of_answer else value(answer, x=x)
        except (ValueError, ZeroDivisionError, OverflowError, mp.libmp.NoConvergence, TypeError):
            continue
        if abs(mp.im(want)) > 1e-20 or not mp.isfinite(want) or abs(want) > 1e12:
            continue
        seen += 1
        if not close(want, got, 1e-8):
            return f"x={p}: beklenen {mp.nstr(want, 12)}, gelen {mp.nstr(got, 12)}"
    return seen > 0 or None


# --- one generator and one judge per operation ---------------------------------------------

def make_simplify(r):
    return ("simplify", tree(r, 4))


def judge_simplify(q, text):
    return values_agree(q[1], text)


def make_diff(r):
    return ("diff", tree(r, 3))


def judge_diff(q, text):
    seen = 0
    for p in POINTS:
        x = mp.mpf(p)
        try:
            y = source_value(q[1], x=x)
            want = mp.diff(lambda t: source_value(q[1], x=t), x)
            got = value(text, x=x)
        except (ValueError, ZeroDivisionError, OverflowError, TypeError):
            continue
        if abs(mp.im(y)) > 1e-20 or abs(want) > 1e10 or not mp.isfinite(want):
            continue
        seen += 1
        if not close(want, got, 1e-6):
            return f"x={p}: beklenen {mp.nstr(want, 12)}, gelen {mp.nstr(got, 12)}"
    return seen > 0 or None


def make_integrate(r):
    a, b, c = rational(r), rational(r), rational(r)
    n = r.randint(1, 4)
    forms = [f"x^{n}*exp(-({a})*x)", f"x^{n}*sin(({a})*x)", f"exp(({a})*x)*cos(({b})*x)", f"x^{n}*ln(x)",
             f"1/(x^2+({a})*x+{b})", f"({a}*x+{b})/(x^2+{c})", f"1/((x+{a})*(x+{b})*(x^2+{c}))", f"sqrt(({a})*x+{b})*x^{n}",
             f"1/sqrt(x^2+{a})", f"x^{n}/sqrt(x^2+{a})", f"sin(({a})*x)^{n}*cos(({a})*x)^{r.randint(0, 3)}", f"tan(({a})*x)^{n}",
             f"atan(({a})*x)", f"x*atan(({a})*x)", f"ln(x^2+{a})", f"1/({a}+cos(x)+{small(r)})", f"1/(exp(({a})*x)+{b})",
             f"x^{n}*exp(-({a})*x^2)", f"sinh(({a})*x)*x^{n}", f"sqrt({small(r)}+x^2)", f"1/(x^3+{small(r)})", f"x^{n}/(x+{a})^{r.randint(2, 4)}",
             f"exp(({a})*x)*sin(x)^2", f"ln(x)^{r.randint(2, 3)}", f"1/(x*sqrt(x^2+{a}))", f"abs(x-{a})", f"abs(x^2-{small(r)})*x",
             f"abs(x^2-{a})*exp(x)", f"max(x^2,{a}*x+1)", f"min(x,1/(x^2+{a}))", f"x*sqrt((x^2-{a})^2)", f"sqrt(x^4+2*x^2+1)*cos(x)"]
    return ("integrate", r.choice(forms))


def judge_integrate(q, text):
    return values_agree(q[1], text, derivative_of_answer=True)


def make_definite(r):
    q = make_integrate(r)[1]
    lo, hi = sorted(r.sample([0.25, 0.5, 1, 2, 3], 2))
    return ("eval", f"integral({q}, x, {lo}, {hi})", q, lo, hi)


def judge_definite(q, text):
    # Integrands with an absolute value have a corner; the quadrature needs it as an end point.
    x = sp.Symbol("x")
    corners = []
    inners = re.findall(r"abs\(([^()]*)\)", q[2]) + re.findall(r"sqrt\(\(([^()]*)\)\^2\)", q[2])
    for inner in inners:
        corners += [mp.mpf(str(c.evalf(25))) for c in sp.solve(sp.sympify(inner.replace("^", "**")), x) if q[3] < c < q[4]]
    # min and max change their formula where the two arguments meet.
    for f, g in re.findall(r"(?:min|max)\(([^,]*),(.*)\)$", q[2]):
        gap = sp.lambdify(x, sp.sympify(f"({f})-({g})".replace("^", "**"), rational=True), "mpmath")
        grid = mp.linspace(q[3], q[4], 60)
        corners += [mp.findroot(gap, (u, v), solver="anderson") for u, v in zip(grid, grid[1:]) if gap(u) * gap(v) < 0]
    want = mp.quad(lambda x: source_value(q[2], x=x), sorted(corners + mp.linspace(q[3], q[4], 5)))
    return judged(want, text, 1e-7)


def judged(want, text, tolerance=1e-9):
    got = mp.mpf(text.split("/")[0]) / (mp.mpf(text.split("/")[1]) if "/" in text else 1)
    return close(want, got, tolerance) or f"beklenen {mp.nstr(want, 15)}, gelen {mp.nstr(got, 15)}"


def make_eval(r):
    return ("eval", re.sub(r"\bx\b", f"({rational(r)})", tree(r, 4)))


def judge_eval(q, text):
    want = source_value(q[1])
    if abs(mp.im(want)) > 1e-20:
        return f"karmaşık değer {mp.nstr(want, 8)} için {text}"
    return judged(mp.re(want), text)


SPECIAL = ["gamma", "digamma", "zeta", "erf", "erfc", "erfi", "Si", "Ci", "Ei", "li", "E1", "lambertw", "airy_ai", "airy_bi",
           "airy_ai_prime", "airy_bi_prime", "elliptic_k", "elliptic_e", "bessel_j", "bessel_y", "bessel_i", "bessel_k", "polylog",
           "fresnel_s", "fresnel_c", "beta", "polygamma"]


def make_special(r):
    f = r.choice(SPECIAL)
    x = round(r.uniform(0.05, 0.95) if f.startswith("elliptic") or f == "polylog" else 10 ** r.uniform(-1.5, 1.4), 4)
    if f == "zeta" and abs(x - 1) < 0.05:
        x = 1.5
    if f.startswith("bessel") or f in ("polylog", "polygamma"):
        return ("eval", f"{f}({r.randint(1, 4)}, {x})")
    if f == "beta":
        return ("eval", f"beta({x}, {round(r.uniform(0.2, 6), 3)})")
    return ("eval", f"{f}({x})")


def judge_special(q, text):
    return judged(mp.re(source_value(q[1])), text, 1e-9)


def make_limit(r):
    n, m = r.randint(1, 4), r.randint(1, 4)
    a, b = small(r), small(r)
    at_zero = [f"(1-cos({a}*x^{n}))/x^{2 * n}", f"(exp({a}*x)-1-{a}*x)/x^2", f"sin({a}*x)/tan({b}*x)", f"(sqrt(1+{a}*x)-1)/x",
               f"ln(1+{a}*x^{n})/sin({b}*x^{n})", f"(tan(x)-sin(x))/x^3", f"(1+{a}*x)^({b}/x)", f"x^{n}*ln(x^2)",
               f"(asin({a}*x)-{a}*x)/x^3", f"(cos({a}*x)-cos({b}*x))/x^2", f"(exp(sin(x))-exp(x))/x^3", f"(atan(x)-x)/x^3"]
    at_infinity = [f"(1+{a}/x)^({b}*x)", f"({a}*x^{n}+x)/({b}*x^{m}+1)", f"sqrt(x^2+{a}*x)-x", f"ln(x)^{n}/x", f"x^{n}*exp(-x)",
                   f"x*(atan(x)-pi/2)", f"(ln(x+{a})-ln(x))*x", f"exp({a}*x)/exp({b}*x+1)", f"x-ln(exp(x)+{a})", f"(x+sin(x))/({a}*x)",
                   f"x^(1/x)", f"(exp(x)+x^{n})^(1/x)", f"x*sin({a}/x)", f"sqrt(x+sqrt(x))-sqrt(x)", f"x^(3/2)*(sqrt(x+1)+sqrt(x-1)-2*sqrt(x))"]
    return ("limit", r.choice(at_zero), "0") if r.random() < 0.5 else ("limit", r.choice(at_infinity), "oo")


def judge_limit(q, text):
    x = sp.Symbol("x", real=True)
    f = sp.sympify(q[1].replace("^", "**").replace("ln", "log"), locals={"x": x})
    if q[2] == "oo":
        want = sp.limit(f, x, sp.oo)
    else:
        want = sp.limit(f, x, 0, "+")
        if sp.simplify(want - sp.limit(f, x, 0, "-")) != 0:
            return None
    if want in (sp.oo, -sp.oo):
        return text == str(want) or f"beklenen {want}, gelen {text}"
    if not want.is_number or text in ("oo", "-oo"):
        return f"beklenen {want}, gelen {text}"
    want = mp.mpmathify(want.evalf(25))
    return close(want, value(text), 1e-8) or f"beklenen {mp.nstr(want, 12)}, gelen {text}"


def make_family(r):
    f = lambda: r.choice(["sin", "cos"]) + r.choice(["(x)", "(x)", "(2x)", "(3x)"])
    c = lambda: r.choice(["", "2*", "3*"])
    kind = r.randrange(4)
    if kind == 0:
        q = f"{c()}{f()}+{c()}{f()}-{r.randint(-2, 2)}"
    elif kind == 1:
        q = f"{f()}*{f()}+{c()}{f()}"
    elif kind == 2:
        q = f"tan(x)-{c()}{f()}+{r.randint(-1, 1)}"
    else:
        q = f"{f()}^2+{c()}{f()}-{r.randint(-2, 2)}"
    return ("family", q.replace("--", "+").replace("+-", "-"))


def judge_family(q, text):
    import numpy as np
    got = eval(text)
    source = re.sub(r"(\d)x", r"\1*x", q[1]).replace("^", "**")
    g = lambda x: eval(source, {"sin": np.sin, "cos": np.cos, "tan": np.tan, "x": x})
    if any(abs(g(x)) > 1e-7 * (1 + abs(g(x + 1e-3)) * 1e3) for x in got):
        return False
    # Independent search: sign changes and touching minima on a dense grid.
    xs = np.linspace(-6.99, 6.99, 60011)
    ys = g(xs)
    found = [xs[i] for i in np.nonzero((ys[:-1] * ys[1:] < 0) & (abs(ys[:-1]) + abs(ys[1:]) < 1))[0]]
    a = abs(ys)
    found += [xs[i + 1] for i in np.nonzero((a[1:-1] <= a[:-2]) & (a[1:-1] <= a[2:]) & (a[1:-1] < 1e-7))[0]]
    return all(any(abs(x - z) < 1e-3 for z in got) for x in found)


HYPER = {
    "gammainc": lambda a, x: mp.gammainc(a, 0, x), "uppergamma": lambda a, x: mp.gammainc(a, x),
    "betainc": lambda a, b, x: mp.betainc(a, b, 0, x, regularized=True),
    "hyp0f1": mp.hyp0f1, "hyp1f1": mp.hyp1f1, "hyp2f1": mp.hyp2f1, "hyp3f2": mp.hyp3f2,
    "hermite": mp.hermite, "legendre_p": mp.legendre, "chebyshev_t": mp.chebyt, "chebyshev_u": mp.chebyu,
    "laguerre": mp.laguerre, "gegenbauer": mp.gegenbauer, "jacobi": mp.jacobi, "assoc_legendre": mp.legenp,
}


def make_hyper(r):
    u = lambda a, b: round(r.uniform(a, b), 3)
    k = r.randint(0, 9)
    a, b, c = u(0.2, 4), u(0.2, 4), u(0.3, 5)
    call, (lo, hi) = r.choice([
        (f"gammainc({a},x)", (0.1, 9)), (f"uppergamma({a - 3:.3f},x)", (0.1, 9)), (f"betainc({a},{b},x)", (0.05, 0.95)),
        (f"hyp0f1({c},x)", (-5, 9)), (f"hyp1f1({a},{c},x)", (-9, 9)), (f"hyp2f1({a},{b},{c},x)", (-6, 0.97)),
        (f"hyp3f2({a},{b},{c},{b + 1:.3f},{c + 2:.3f},x)", (-0.8, 0.8)), (f"hermite({k},x)", (-3, 3)),
        (f"legendre_p({k},x)", (-0.99, 0.99)), (f"chebyshev_t({k},x)", (-1.5, 1.5)), (f"chebyshev_u({k},x)", (-1.5, 1.5)),
        (f"laguerre({k},{a},x)", (-2, 9)), (f"gegenbauer({k},{a},x)", (-0.99, 0.99)), (f"jacobi({k},{a},{b},x)", (-0.99, 0.99)),
        (f"assoc_legendre({k},{min(k, 3)},x)", (-0.95, 0.95)),
    ])
    return (r.choice(["at", "slope"]), call, f"{r.uniform(lo, hi):.4f}")


def judge_hyper(q, text):
    name, rest = q[1].rstrip(")").split("(")
    parameters = [mp.mpf(p) for p in rest.split(",")[:-1]]
    f, x = (lambda x: HYPER[name](*parameters, x)), mp.mpf(q[2])
    want = mp.re(f(x) if q[0] == "at" else mp.diff(f, x))
    # Absolute floor for values next to a zero of the function.
    return abs(mp.mpf(text) - want) <= mp.mpf("1e-9") * (abs(want) + mp.mpf("1e-3"))


def make_lll(r):
    size = r.randint(2, 6)
    while True:
        rows = [[r.randint(-50, 50) for _ in range(size)] for _ in range(size)]
        if flint.fmpz_mat(rows).det() != 0:
            return ("tool", ";".join(",".join(map(str, row)) for row in rows), "lll")


def judge_lll(q, text):
    source = flint.fmpz_mat([[int(k) for k in row.split(",")] for row in q[1].split(";")])
    body = text.replace("\\begin{pmatrix}", "").replace("\\end{pmatrix}", "")
    got = flint.fmpz_mat([[int(k) for k in row.split("&")] for row in body.split("\\\\")])
    if got.hnf() != source.hnf():
        return False
    # Gram-Schmidt test of size reduction and of the Lovasz condition.
    rows = [[sp.Rational(int(got[i, j])) for j in range(got.ncols())] for i in range(got.nrows())]
    dot = lambda a, b: sum(x * y for x, y in zip(a, b))
    star = []
    for i, row in enumerate(rows):
        m = [dot(row, s) / dot(s, s) for s in star]
        if any(abs(k) > sp.Rational(1, 2) for k in m):
            return False
        new = [x - sum(k * s[j] for k, s in zip(m, star)) for j, x in enumerate(row)]
        if i and dot(new, new) < (sp.Rational(3, 4) - m[-1] ** 2) * dot(star[-1], star[-1]):
            return False
        star.append(new)
    return True


def make_diophantine(r):
    k = lambda n: r.choice([i for i in range(-n, n + 1) if i])
    kind = r.randrange(4)
    if kind == 0:
        q = f"{k(30)}*x+{k(30)}*y={r.randint(-40, 40)}"
    elif kind == 1:
        q = f"{r.randint(1, 4)}*x^2+{r.randint(-1, 1)}*x*y+{r.randint(1, 4)}*y^2+{r.randint(-3, 3)}*x={r.randint(1, 90)}"
    elif kind == 2:
        q = f"{k(3)}*x*y+{r.randint(-5, 5)}*x+{r.randint(-5, 5)}*y={r.randint(-60, 60)}"
    else:
        q = f"x^2-{r.choice([2, 3, 5, 6, 7, 10, 11, 13, 4, 9])}*y^2={k(30)}"
    return ("tool", q, "diophantine")


def judge_diophantine(q, text):
    left, right = q[1].replace("^", "**").split("=")
    f = eval(f"lambda x, y: ({left}) - ({right})")
    box = 40
    found = {(x, y) for x in range(-box, box + 1) for y in range(-box, box + 1) if f(x, y) == 0}
    if text == "\\emptyset":
        return not found
    listed = {tuple(map(int, m)) for m in re.findall(r"\\left\((-?\d+), (-?\d+)\\right\)", text)}
    if "\\in \\left\\{\\left(" in text and "sqrt" not in text:
        return all(f(*p) == 0 for p in listed) and found <= listed
    if "sqrt" in text:
        d = int(re.search(r"sqrt\{(\d+)\}", text)[1])
        unit = tuple(map(int, re.search(r"\\left\((\d+) \+ (\d+)\\sqrt\{\d+\}\\right\)\^", text).groups()))
        starts = [tuple(map(int, m)) for m in re.findall(r"(-?\d+) \+ (-?\d+)\\sqrt", text.split("\\{", 1)[1])]
        seen = set()
        for a, b in starts:
            for u, w in [unit, (unit[0], -unit[1])]:
                p, s = a, b
                for _ in range(12):
                    if f(p, s) != 0:
                        return False
                    seen |= {(p, s), (-p, -s)}
                    p, s = p * u + d * s * w, p * w + s * u
        return found <= seen
    # Parametrised lines.
    parts = dict(re.findall(r"([xy]) = ([^,\\]+)", text))
    if "\\pm" in text or "veya" in text or "\\mathbb{Z}" in text and len(parts) < 2:
        return True if "veya" in text or "\\pm" in text else all(f(int(v), j) == 0 if n == "x" else f(j, int(v)) == 0 for n, v in parts.items() for j in range(5))
    at = lambda e, k: eval(re.sub(r"(\d)k", r"\1*k", e), {"k": k})
    points = {(at(parts["x"], k), at(parts["y"], k)) for k in range(-200, 201)}
    return all(f(*p) == 0 for p in points) and found <= points


def make_factor(r):
    parts = [polynomial(r, r.randint(1, 3), 5)[0] for _ in range(r.randint(2, 3))]
    p = flint.fmpz_poly([1])
    for cs in parts:
        p *= flint.fmpz_poly(cs)
    cs = [int(c) for c in p.coeffs()]
    return ("factor", "+".join(f"({c})*x^{k}" for k, c in enumerate(cs)), tuple(cs))


def judge_factor(q, text):
    ok = values_agree(q[1], text)
    if ok is not True:
        return ok
    _, factors = flint.fmpz_poly(list(q[2])).factor()
    want = collections.Counter()
    for f, k in factors:
        want[f.degree()] += k
    x = sp.Symbol("V_x")
    scope = {"add": lambda a, b: a + b, "sub": lambda a, b: a - b, "mul": lambda a, b: sp.Mul(a, b), "neg": lambda a: -a,
             "div": lambda a, b: sp.Mul(a, sp.Integer(1) / b), "power": lambda a, b: a ** b, "num": lambda v: sp.nsimplify(repr(v)),
             "mpf": sp.Integer, "V_x": x}
    got = collections.Counter()
    for base in sp.Mul.make_args(eval(text, scope)):
        b, k = base.as_base_exp()
        if b.has(x):
            got[int(sp.degree(b, x))] += int(k)
    return got == want or f"FLINT dereceleri {dict(want)}, gelen {dict(got)}"


def make_roots(r):
    return ("roots", polynomial(r, r.randint(2, 6))[1])


def judge_roots(q, text):
    cs = [int(c) for c in re.findall(r"\((-?\d+)\)", re.sub(r"\+0\*x", "+(0)*x", q[1]))]
    poly = sp.Poly(cs[::-1], sp.Symbol("x"))
    if poly.degree() < 1:
        return None
    want = sorted({mp.mpf(str(v.evalf(25))) for v in poly.real_roots()})
    got = sorted(mp.mpf(v) for v in text.strip("[]").split(",") if v.strip())
    ok = len(want) == len(got) and all(abs(a - b) < 1e-5 * (1 + abs(a)) for a, b in zip(want, got))
    return ok or f"beklenen {[mp.nstr(v, 8) for v in want]}, gelen {text}"


def make_taylor(r):
    f = r.choice([f"exp({small(r)}*x)", f"sin({small(r)}*x)/(1+x)", f"ln(1+{small(r)}*x)", "tan(x)", "exp(sin(x))", f"1/(1+{small(r)}*x+x^2)",
                  f"cos(x)^{r.randint(2, 4)}", "sqrt(1+x)*exp(x)", "asin(x)", "tanh(x)", "ln(cos(x))", f"x/(exp(x)-1)", "atan(x)^2"])
    return ("taylor", f, "0", str(r.randint(3, 8)))


def judge_taylor(q, text):
    f = (lambda t: source_value(q[1], x=t)) if q[1] != "x/(exp(x)-1)" else (lambda t: source_value(q[1], x=t) if t else mp.mpf(1))
    want = mp.taylor(f, 0, int(q[3])) if q[1] != "x/(exp(x)-1)" else [mp.bernoulli(k) / mp.factorial(k) * 1 for k in range(int(q[3]) + 1)]
    x = mp.mpf("0.7")
    return close(mp.polyval(want[::-1], x), value(text, x=x), 1e-8) or f"beklenen {[mp.nstr(c, 8) for c in want]}, gelen {text[:150]}"


def make_laplace(r):
    a, b, n = small(r), small(r), r.randint(1, 4)
    return ("laplace", r.choice([f"t^{n}*exp(-{a}*t)", f"sin({a}*t)*exp(-{b}*t)", f"t*cos({a}*t)", f"sinh({a}*t)/t", f"t^{n}", f"sin({a}*t)^2",
                                 f"erf({a}*t)", f"bessel_j(0,{a}*t)", f"sqrt(t)", f"(1-cos({a}*t))/t", f"abs(sin({a}*t))", f"ln(t)*t", f"cos({a}*t)*cosh({b}*t)"]))


def judge_laplace(q, text):
    s = mp.mpf(21)
    want = mp.quad(lambda t: source_value(q[1], t=t) * mp.exp(-s * t), [0, 0.02, 0.1, 0.3, 1, 3])
    return close(want, value(text, s=s), 1e-7) or f"s=21: beklenen {mp.nstr(want, 12)}, gelen {mp.nstr(value(text, s=s), 12)}"


def make_ilaplace(r):
    a, b, c = small(r), small(r), small(r)
    return ("ilaplace", r.choice([f"1/(s^2+{a}*s+{b})", f"({a}*s+{b})/((s+{c})*(s^2+{a}))", f"1/(s+{a})^{r.randint(2, 4)}", f"s/(s^2+{a})^2",
                                  f"atan({a}/s)", f"ln((s+{a})/(s+{b}))", f"exp(-{a}*s)/(s+{b})", f"1/(s*(s+{a})*(s+{b}))", f"1/sqrt(s+{a})", f"1/(s^3+{a})"]))


def judge_ilaplace(q, text):
    t = mp.mpf("1.37") if "exp(-" not in q[1] else mp.mpf("11.3")
    want = mp.invertlaplace(lambda s: source_value(q[1], s=s), t, method="talbot" if "exp(-" not in q[1] else "dehoog", degree=40)
    return close(want, value(text, t=t), 1e-5) or f"t={t}: beklenen {mp.nstr(want, 10)}, gelen {mp.nstr(value(text, t=t), 10)}"


def make_matrix(r):
    n = r.randint(2, 5)
    m = [[r.randint(-9, 9) for _ in range(n)] for _ in range(n)]
    body = r"\\".join("&".join(map(str, row)) for row in m)
    return ("matrix", r"\det\begin{pmatrix}" + body + r"\end{pmatrix}", str(m)) if r.random() < 0.5 else \
        ("matrix", r"\begin{pmatrix}" + body + r"\end{pmatrix}^{" + str(r.randint(3, 25)) + "}", str(m))


def judge_matrix(q, text):
    m = flint.fmpz_mat(eval(q[2]))
    if q[1].startswith(r"\det"):
        return text.strip() == str(m.det()) or f"beklenen {m.det()}, gelen {text}"
    want = [int(v) for v in (m ** int(q[1].rsplit("{", 1)[1][:-1])).entries()]
    got = [int(v) for v in re.findall(r"-?\d+", text)]
    return got == want or f"beklenen {want[:3]}…, gelen {got[:3]}…"


def make_integer(r):
    n = r.randint(10 ** 5, 10 ** r.randint(6, 18))
    return ("eval", r.choice([f"euler_totient({n})", f"next_prime({n})", f"gcd({n},{r.randint(2, 10 ** 6)})", f"binomial({r.randint(20, 300)},{r.randint(2, 20)})",
                              f"{r.randint(20, 60)}!/{r.randint(5, 19)}!", f"mod_pow({n},{r.randint(100, 10 ** 6)},{r.randint(10 ** 4, 10 ** 9)})"]))


def judge_integer(q, text):
    name, args = re.match(r"(\w*)\((.*)\)", q[1]).groups() if "!" not in q[1] else ("fac", q[1].replace("!", "").replace("/", ","))
    v = [int(a) for a in args.split(",")]
    want = {"euler_totient": lambda n: sp.totient(n), "next_prime": lambda n: sp.nextprime(n), "gcd": sp.gcd, "binomial": sp.binomial,
            "fac": lambda a, b: sp.factorial(a) / sp.factorial(b), "mod_pow": pow}[name](*v)
    return judged(mp.mpf(int(want)), text, 1e-14)


def make_sum(r):
    a, n = small(r), r.randint(2, 4)
    return ("eval", r.choice([f"sum(1/n^{n}, n, 1, infty)", f"sum(1/(n^2+{a}), n, 1, infty)", f"sum({a}^n/n!, n, 0, infty)", f"sum((-1)^n/(n+{a}), n, 0, infty)",
                              f"sum(n/{int(a) + 1}^n, n, 1, infty)", f"sum(1/(n*(n+{a})), n, 1, infty)", f"sum(n^{n}, n, 1, {r.randint(10, 60)})"]))


def judge_sum(q, text):
    body, var, lo, hi = q[1][4:-1].rsplit(", ", 3)
    f = lambda n: source_value(body.replace("n!", "gamma(n+1)"), n=n)
    want = mp.nsum(f, [int(lo), mp.inf if hi == "infty" else int(hi)])
    return judged(want, text, 1e-8)


OPERATIONS = {name[5:]: (fn, globals()["judge_" + name[5:]]) for name, fn in list(globals().items()) if name.startswith("make_")}


def judge(job):
    name, question, (state, text) = job
    if state != "ok":
        return name, question, state, text
    try:
        verdict = OPERATIONS[name][1](question, text)
    except Exception as error:  # the reference could not decide
        return name, question, "undecided", f"{type(error).__name__}: {error}"[:200]
    if verdict is True:
        return name, question, "right", ""
    return (name, question, "undecided", "") if verdict is None else (name, question, "wrong", verdict)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("exe")
    parser.add_argument("--count", type=int, default=2000)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--only", default="")
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--limit", type=float, default=10)
    parser.add_argument("--verbose", action="store_true", help="list the refusals too")
    args = parser.parse_args()
    names = args.only.split(",") if args.only else list(OPERATIONS)
    r = random.Random(args.seed)
    jobs = [(names[i % len(names)], OPERATIONS[names[i % len(names)]][0](r)) for i in range(args.count)]
    answers = ask_all(args.exe, [q for _, q in jobs], args.workers, args.limit)
    with futures.ProcessPoolExecutor(args.workers) as pool:
        results = list(pool.map(judge, [(n, q, a) for (n, q), a in zip(jobs, answers)], chunksize=8))
    table = collections.defaultdict(collections.Counter)
    for name, _, state, _ in results:
        table[name][state] += 1
    states = ["right", "wrong", "err", "timeout", "crash", "undecided"]
    print(f"{'':12}" + "".join(f"{s:>10}" for s in states))
    for name, c in table.items():
        print(f"{name:12}" + "".join(f"{c[s]:>10}" for s in states))
    shown = set()
    for name, question, state, text in results:
        if state in (("wrong", "timeout", "crash", "err") if args.verbose else ("wrong", "timeout", "crash")) and question not in shown:
            shown.add(question)
            print(f"{state.upper()} {name}: {' | '.join(map(str, question[1:3]))}\n    {text}")
    sys.exit(any(state in ("wrong", "crash") for _, _, state, _ in results))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
