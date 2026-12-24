"""Success rate on the public Rubi integration problems (MIT licence, not vendored).

    git clone --depth 1 https://github.com/RuleBasedIntegration/MathematicaSyntaxTestSuite rubi
    python tools/oracle/rubi.py <oracle executable> rubi [--count 1500] [--seed 1]

Parameters are replaced by fixed positive numbers, because the check is numerical: the derivative
of the answer has to reproduce the integrand at real sample points. A sample of `--count`
problems is drawn with a fixed seed. Problems whose reference answer contains an unevaluated
integral or a function outside the notation bridge are left out of the sample.
"""
import argparse
import collections
import concurrent.futures as futures
import pathlib
import random
import re
import sys

import mpmath as mp

from reference import ask_all, close, source_value, value

VALUES = {"a": "2", "b": "3", "c": "5", "d": "7", "e": "11", "f": "13", "g": "17", "h": "19", "A": "4", "B": "9", "C": "6", "D": "8",
          "m": "2", "n": "3", "p": "2", "q": "3", "r": "2", "k": "3", "i": "2", "j": "3", "s": "2", "t": "3", "u": "2", "v": "3", "w": "2", "z": "3"}
NAMES = {"Sqrt": "sqrt", "Log": "ln", "Exp": "exp", "Sin": "sin", "Cos": "cos", "Tan": "tan", "Cot": "cot", "Sec": "sec", "Csc": "csc",
         "ArcSin": "asin", "ArcCos": "acos", "ArcTan": "atan", "ArcCot": "arccot", "Sinh": "sinh", "Cosh": "cosh", "Tanh": "tanh",
         "Coth": "coth", "Sech": "sech", "Csch": "csch", "ArcSinh": "asinh", "ArcCosh": "acosh", "ArcTanh": "atanh", "Erf": "erf",
         "Erfc": "erfc", "Erfi": "erfi"}


def fields(line):
    """Top-level elements of one `{integrand, x, steps, answer}` line."""
    parts, depth, start = [], 0, 1
    for i, ch in enumerate(line):
        depth += ch in "{[(" 
        depth -= ch in "}])"
        if (ch == "," and depth == 1) or (ch == "}" and depth == 0):
            parts.append(line[start:i].strip())
            start = i + 1
            if depth == 0:
                break
    return parts


def translate(text):
    """Integrand in the engine's input notation, or None."""
    for name in set(re.findall(r"([A-Za-z]+)\[", text)):
        if name not in NAMES:
            return None
    text = re.sub(r"([A-Za-z]+)\[", lambda m: f"{NAMES[m[1]]}(", text).replace("]", ")")
    words = set(re.findall(r"[A-Za-z]+", text)) - set(NAMES.values()) - {"x"}
    if any(w not in VALUES and w not in ("E", "Pi") for w in words):
        return None
    text = re.sub(r"\b[A-Za-z]+\b", lambda m: f"({VALUES[m[0]]})" if m[0] in VALUES else {"E": "e", "Pi": "pi"}.get(m[0], m[0]), text)
    return re.sub(r"(?<=[\w)]) +(?=[\w(])", "*", text)


def problems(folder):
    for path in sorted(pathlib.Path(folder).rglob("*.m")):
        section = path.relative_to(folder).parts[0]
        for line in path.read_text(encoding="utf-8", errors="replace").splitlines():
            if not line.startswith("{") or len(parts := fields(line)) < 4 or parts[1] != "x":
                continue
            if re.search(r"Unintegrable|CannotIntegrate|Integral|Int\[", parts[3]):
                continue
            if (integrand := translate(parts[0])) and len(integrand) < 300:
                yield section, integrand


def judge(job):
    # hyperbolic answers cancel terms like cosh(64)^2, far beyond 15 digits
    with mp.workdps(60):
        return compare(job)


def compare(job):
    question, (state, text) = job
    if state != "ok":
        return state, text
    seen = 0
    for p in ("0.37", "0.62", "1.21", "2.3", "4.1", "-0.45", "-1.7", "-3.1"):
        x = mp.mpf(p)
        try:
            want = source_value(question, x=x)
            # primitives are promised on the real domain only: a complex type means that some
            # intermediate value left it, as in sqrt(-2)*sqrt(-3)
            if isinstance(want, mp.mpc) or not mp.isfinite(want) or abs(want) > 1e15:
                continue
            got = mp.diff(lambda t: value(text, x=t), x)
        except (ValueError, ZeroDivisionError, OverflowError):
            continue
        except Exception as error:
            return "undecided", f"{type(error).__name__}: {error}"[:120]
        seen += 1
        if not close(want, got, 1e-6):
            return "wrong", f"x={p}: beklenen {mp.nstr(want, 10)}, gelen {mp.nstr(got, 10)}"
    return ("right", "") if seen else ("undecided", "gerçel örnek noktası yok")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("exe")
    parser.add_argument("folder")
    parser.add_argument("--count", type=int, default=1500)
    parser.add_argument("--seed", type=int, default=1)
    parser.add_argument("--workers", type=int, default=8)
    parser.add_argument("--limit", type=float, default=5)
    args = parser.parse_args()
    pool_of = sorted(set(problems(args.folder)))
    chosen = random.Random(args.seed).sample(pool_of, min(args.count, len(pool_of)))
    answers = ask_all(args.exe, [("integrate", q) for _, q in chosen], args.workers, args.limit)
    with futures.ProcessPoolExecutor(args.workers) as pool:
        results = list(pool.map(judge, [(q, a) for (_, q), a in zip(chosen, answers)], chunksize=8))
    table = collections.defaultdict(collections.Counter)
    for (section, _), (state, _) in zip(chosen, results):
        table[section][state] += 1
        table["Toplam"][state] += 1
    states = ["right", "wrong", "err", "timeout", "crash", "undecided"]
    print(f"{len(pool_of)} uygun problemden {len(chosen)} örnek")
    print(f"{'':32}" + "".join(f"{s:>10}" for s in states) + f"{'başarı':>10}")
    for name in sorted(table, key=lambda n: (n == "Toplam", n)):
        c = table[name]
        print(f"{name:32}" + "".join(f"{c[s]:>10}" for s in states) + f"{100 * c['right'] / sum(c.values()):>9.1f}%")
    for (_, q), (state, text) in zip(chosen, results):
        if state in ("wrong", "crash"):
            print(f"{state.upper()} {q}\n    {text}")
    sys.exit(table["Toplam"]["wrong"] > 0)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main()
