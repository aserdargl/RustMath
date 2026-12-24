"""Shared part of the independent checks: worker pool, notation bridge, numeric comparison.

Nothing here uses RustMath to judge RustMath. Results arrive as nested calls (`add(V_x,num(1))`)
and are evaluated with mpmath at 40 digits.
"""
import queue
import subprocess
import threading

import mpmath as mp

mp.mp.dps = 40


class Worker:
    def __init__(self, exe):
        self.exe = exe
        self.start()

    def start(self):
        self.process = subprocess.Popen([self.exe], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                        stderr=subprocess.DEVNULL, text=True, encoding="utf-8", bufsize=1)
        self.lines = queue.Queue()
        threading.Thread(target=self.pump, args=(self.process, self.lines), daemon=True).start()

    @staticmethod
    def pump(process, lines):
        for line in process.stdout:
            lines.put(line)
        lines.put(None)

    def ask(self, fields, limit):
        try:
            self.process.stdin.write("0\t" + "\t".join(fields) + "\n")
            self.process.stdin.flush()
            line = self.lines.get(timeout=limit)
        except (queue.Empty, OSError):
            line = ""
        if not line:
            state = "timeout" if self.process.poll() is None else "crash"
            self.process.kill()
            self.start()
            return state, ""
        _, state, text = line.rstrip("\n").split("\t", 2)
        return state, text


def ask_all(exe, questions, workers, limit):
    """Answers in the order of `questions`; every question is a tuple of protocol fields."""
    answers = [None] * len(questions)
    todo = queue.Queue()
    for item in enumerate(questions):
        todo.put(item)

    def serve():
        worker = Worker(exe)
        while True:
            try:
                i, fields = todo.get_nowait()
            except queue.Empty:
                break
            answers[i] = worker.ask([str(f) for f in fields], limit)
        worker.process.kill()

    threads = [threading.Thread(target=serve) for _ in range(workers)]
    for t in threads:
        t.start()
    for t in threads:
        t.join()
    return answers


def number(v):
    return mp.mpf(int(v)) if v == int(v) else mp.mpf(repr(v))


def real_power(a, b):
    a, b = mp.mpmathify(a), mp.mpmathify(b)
    return a ** b


def log_base(*args):
    return mp.log(args[1]) / mp.log(args[0]) if len(args) == 2 else mp.log10(args[0])


def cube_root(x):
    return mp.sign(x) * abs(x) ** (mp.mpf(1) / 3) if mp.im(x) == 0 else x ** (mp.mpf(1) / 3)


FUNCTIONS = {
    "sin": mp.sin, "cos": mp.cos, "tan": mp.tan, "cot": mp.cot, "sec": mp.sec, "csc": mp.csc,
    "asin": mp.asin, "arcsin": mp.asin, "acos": mp.acos, "arccos": mp.acos, "atan": mp.atan, "arctan": mp.atan, "arccot": mp.acot,
    "sinh": mp.sinh, "cosh": mp.cosh, "tanh": mp.tanh, "coth": mp.coth, "sech": mp.sech, "csch": mp.csch,
    "asinh": mp.asinh, "arsinh": mp.asinh, "arcsinh": mp.asinh, "acosh": mp.acosh, "arcosh": mp.acosh,
    "arccosh": mp.acosh, "atanh": mp.atanh, "artanh": mp.atanh, "arctanh": mp.atanh,
    "exp": mp.exp, "ln": mp.log, "log": log_base, "log10": mp.log10, "log2": lambda x: mp.log(x, 2), "sqrt": mp.sqrt,
    "cbrt": cube_root, "abs": abs, "sign": mp.sign, "sgn": mp.sign, "floor": mp.floor, "ceil": mp.ceil,
    "gamma": mp.gamma, "Gamma": mp.gamma, "lgamma": mp.loggamma, "digamma": mp.digamma, "psi": mp.digamma,
    "polygamma": lambda n, x: mp.polygamma(int(n), x), "zeta": mp.zeta, "factorial": mp.factorial, "erf": mp.erf,
    "erfc": mp.erfc, "erfi": mp.erfi, "Si": mp.si, "Ci": mp.ci, "Ei": mp.ei, "li": mp.li, "E1": mp.e1,
    "S": mp.fresnels, "C": mp.fresnelc, "fresnel_s": mp.fresnels, "fresnel_c": mp.fresnelc,
    "W": lambda *a: mp.lambertw(a[-1], int(a[0]) if len(a) > 1 else 0),
    "lambertw": lambda *a: mp.lambertw(a[-1], int(a[0]) if len(a) > 1 else 0),
    "polylog": lambda s, x: mp.polylog(s, x), "Li": lambda s, x: mp.polylog(s, x),
    "bessel_j": mp.besselj, "bessel_y": mp.bessely, "bessel_i": mp.besseli, "bessel_k": mp.besselk,
    "Ai": mp.airyai, "Bi": mp.airybi, "airy_ai": mp.airyai, "airy_bi": mp.airybi,
    "airy_ai_prime": lambda x: mp.airyai(x, derivative=1), "airy_bi_prime": lambda x: mp.airybi(x, derivative=1),
    "beta": mp.beta, "binomial": mp.binomial, "atan2": mp.atan2, "Cl2": lambda x: mp.clsin(2, x),
    "Ti2": lambda x: mp.im(mp.polylog(2, 1j * x)), "ellipticF": mp.ellipf, "EllipticF": mp.ellipf,
    "EllipticE": mp.ellipe, "ellipticE": mp.ellipe, "EllipticPi": mp.ellippi, "ellipticPi": mp.ellippi,
    "elliptic_k": mp.ellipk, "elliptic_e": mp.ellipe, "legendre_p": mp.legendre, "legendre_q": lambda n, x: mp.legenq(n, 0, x, type=3),
    "heaviside": lambda x: mp.mpf(x >= 0), "sinc": mp.sinc, "max": max, "min": min, "gammainc_lower": lambda a, x: mp.gammainc(a, 0, x),
    "gammainc": lambda a, x: mp.gammainc(a, x), "Gammainc": lambda a, x: mp.gammainc(a, x),
}
SCOPE = {f"F_{k}": v for k, v in FUNCTIONS.items()} | {
    "num": number, "mpf": mp.mpf, "neg": lambda a: -a, "add": lambda a, b: a + b, "sub": lambda a, b: a - b,
    "mul": lambda a, b: a * b, "div": lambda a, b: mp.mpmathify(a) / b, "power": real_power, "V_pi": mp.pi, "V_e": mp.e,
    "V_euler": mp.euler, "V_i": mp.mpc(0, 1), "oo": mp.inf, "V_infty": mp.inf, "equation": lambda a, b: a - b,
    "integral": lambda f, a, b: mp.quad(f, [a, b]), "summation": lambda f, a, b: mp.nsum(f, [a, b]),
    "product": lambda f, a, b: mp.nprod(f, [a, b]),
}


def value(text, **variables):
    """Value of a result of the worker, or of a question written in Python syntax."""
    return mp.mpmathify(eval(text, SCOPE | {f"V_{k}": v for k, v in variables.items()}))


SOURCE = {k: v for k, v in FUNCTIONS.items()} | {"pi": mp.pi, "e": mp.e, "Rational": mp.fraction}


def source_value(text, **variables):
    """Value of a question exactly as it was written for the engine."""
    import re
    text = re.sub(r"(?<![\w.])(\d+)(?![\w.])", r"M(\1)", text.replace("^", "**"))
    return mp.mpmathify(eval(text, SOURCE | {"M": mp.mpf} | variables))


def close(a, b, tolerance=1e-9):
    if mp.isnan(a) or mp.isnan(b):
        return False
    return abs(a - b) <= tolerance * (1 + abs(a) + abs(b))
