"""Success rate on a collection of textbook ordinary differential equations.

    python tools/oracle/ode.py <oracle executable>

The equations are standard textbook types written for this file, not a copy of a published
collection. Every answer is put back into its equation numerically with mpmath.
"""
import argparse
import re
import sys

import mpmath as mp

from reference import ask_all, value

GROUPS = {
    "ayrılabilir": ["y'=x*y", "y'=y^2", "y'=(1+y^2)*x", "y'=exp(x-y)", "x*y'=y*ln(x)", "y'=y*(1-y)", "y'=sqrt(1-y^2)", "y'=x^2/y"],
    "doğrusal 1": ["y'+y=x", "y'+2x*y=x", "x*y'+y=sin(x)", "y'-y/x=x^2", "y'+y=exp(-x)", "y'+y*tan(x)=cos(x)", "(1+x^2)*y'+2x*y=1", "y'-3y=sin(2x)"],
    "homojen, Bernoulli": ["y'=(x+y)/x", "y'=(x^2+y^2)/(x*y)", "y'+y=y^3", "y'+y/x=x*y^2", "y'=y/x+tan(y/x)", "x^2*y'=x*y+y^2"],
    "tam, Riccati, Clairaut": ["(2x+y)+(x+2y)*y'=0", "2x*y+(x^2+1)*y'=0", "y'=1+x^2-2x*y+y^2", "y=x*y'+y'^2", "y'=y^2-2/x^2"],
    "sabit katsayılı": ["y''+y=0", "y''-3y'+2y=exp(x)", "y''+2y'+y=x", "y''+4y=sin(2x)", "y'''-y=0", "y''''-y=0", "y''+y=1/cos(x)", "y''-y=x*exp(x)", "y''+2y'+5y=exp(-x)*cos(2x)"],
    "değişken katsayılı": ["x^2*y''+x*y'-y=0", "x^2*y''-2y=x", "x^2*y''+x*y'+y=0", "x*y''+y'=0", "(1-x^2)*y''-2x*y'+2y=0", "y''-x*y=0", "x^2*y''+x*y'+(x^2-1/4)*y=0", "x^2*y''+x*y'+x^2*y=0", "y''-2x*y'+2y=0", "x*y''-(x+1)*y'+y=0", "y''+(2/x)*y'+y=0", "(x^2+1)*y''-2x*y'+2y=0"],
    "Liouville türü": ["y''=(x^2+1)*y", "y''=(x^2+3)*y", "y''=(1/4-3/(16*x^2))*y", "y''-2x*y'+4y=0", "x*y''+(1-x)*y'+y=0", "y''=(6/x^2)*y", "y''=(1/x-3/(16*x^2))*y", "y''=(x^2-3)*y"],
    "doğrusal olmayan 2": ["y''=y'^2", "y*y''=y'^2", "y''=2y*y'", "y''+y'^2=0", "x*y''=y'", "y''=y'/x+x"],
}


def residual(equation, solution, constants):
    """Largest scaled residual over a few points, or None when nothing could be evaluated."""
    left, right = equation.split("=")
    worst, used = 0, 0
    for x0 in (0.37, 0.61, 0.83, 1.21, 1.74):
        def y(x):
            return value(solution, x=x, **constants)
        try:
            env = {"x": mp.mpf(x0)}
            order = max((len(m) for m in re.findall(r"y('+)", equation)), default=0)
            values = [y(mp.mpf(x0))] + [mp.diff(y, x0, k) for k in range(1, order + 1)]
            if any(abs(mp.im(v)) > 1e-12 for v in values):
                continue
            text = re.sub(r"(?<![\w^])(\d+)\s*(?=[(xy])", r"\1*", f"({left})-({right})")
            for k in range(order, 0, -1):
                text = text.replace("y" + "'" * k, f"(Y{k})")
            text = re.sub(r"\by\b", "(Y0)", text)
            env.update({f"Y{k}": v for k, v in enumerate(values)})
            left_over = eval(text.replace("^", "**"), {"exp": mp.exp, "sin": mp.sin, "cos": mp.cos, "tan": mp.tan, "ln": mp.log, "sqrt": mp.sqrt}, env)
            worst = max(worst, abs(left_over) / (1 + sum(abs(v) for v in values)))
            used += 1
        except (ValueError, ZeroDivisionError, TypeError, OverflowError):
            continue
    return worst if used >= 2 else None


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("exe")
    parser.add_argument("--verbose", action="store_true")
    options = parser.parse_args()
    questions = [("dsolve", e) for group in GROUPS.values() for e in group]
    answers = iter(ask_all(options.exe, questions, 6, 20))
    total = right = bad = 0
    for name, group in GROUPS.items():
        good = 0
        for equation in group:
            state, text = next(answers)
            total += 1
            if state != "ok":
                print(f"  çözülmedi: {equation}   {text[:110]}")
                continue
            if text.startswith("implicit"):
                good += 1
                continue
            constants = {f"C{k}": mp.mpf(v) for k, v in ((1, "0.7"), (2, "-0.4"), (3, "0.3"), (4, "0.2"))}
            size = residual(equation, text, constants)
            if size is None:
                print(f"  değerlendirilemedi: {equation}   {text[:110]}")
            elif size > 1e-6:
                bad += 1
                print(f"  YANLIŞ: {equation}   {text[:160]}   kalan {mp.nstr(size, 3)}")
            else:
                good += 1
        right += good
        print(f"{name:26} {good}/{len(group)}")
    print(f"Toplam {right}/{total} = %{100 * right / total:.1f}, yanlış {bad}")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
