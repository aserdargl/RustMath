"""Independent high-precision regression checks for certified decimal output."""
import json
import subprocess
import sys

from mpmath import mp


def check(source, reference, digits):
    output = subprocess.check_output(
        [sys.argv[1], "--to", "universal", source], timeout=30
    )
    answer = json.loads(output)
    if answer.get("evidence") != "Certified":
        raise ValueError(f"Missing certificate for {source}: {answer}")
    error = abs(mp.mpf(answer["result"]) - reference)
    if not error <= mp.mpf("0.5") / 10**digits:
        raise ValueError(f"{source} returned {answer['result']}, expected {reference}")


def main():
    mp.dps = 80
    for k in (1, 5, 11, 39, 100, 421, 1379, 20001):
        for j in range(4):
            # Integral of x^(2j+1) exp(i k x²) via the lower incomplete gamma.
            z = -mp.j * k
            value = mp.gammainc(j + 1, 0, z) / (2 * z ** (j + 1))
            for name, ref in (("cos", value.real), ("sin", value.imag)):
                check(f"integrate(x^{2*j+1}*{name}({k}*x^2),x,0,1)", ref, 16)
    for k in range(1, 10):
        x = mp.mpf(k) / 10
        for name, ref in (
            ("softplus", mp.log1p(mp.exp(x))),
            ("logit", mp.log(x / (1 - x))),
            ("erfcx", mp.erfc(x) * mp.exp(x*x)),
            ("normalpdf", mp.exp(-x*x/2) / mp.sqrt(2*mp.pi)),
        ):
            check(rf"certified(\operatorname{{{name}}}({k}/10),24)", ref, 24)
    print("64 oscillatory integrals and 36 special function values passed")


if __name__ == "__main__":
    main()
