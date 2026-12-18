"""Optional independent check. Run with Python, mpmath and the CLI path."""
import subprocess
import sys

import mpmath as mp


def main(cli):
    mp.mp.dps = 650
    cases = {
        "pi": mp.pi,
        "1e50*pi": mp.mpf("1e50") * mp.pi,
        "exp(100)": mp.exp(100),
        "sqrt(2)": mp.sqrt(2),
        "exp(1)": mp.e,
        "ln(2)": mp.log(2),
        "sin(1)": mp.sin(1),
        "cos(1)": mp.cos(1),
        "2^0.5": mp.sqrt(2),
        "sin(1e60)": mp.sin(mp.mpf("1e60")),
    }
    for n in (50, 100, 500):
        for source, reference in cases.items():
            result = subprocess.check_output(
                [cli, "--to", "decimal", "--digits", str(n), source],
                text=True, timeout=60,
            ).strip()
            error = abs(mp.mpf(result) - reference) * 10**n
            if not error <= mp.mpf("0.5"):
                raise AssertionError((n, source, error))
            print(n, source, mp.nstr(error, 5))


if __name__ == "__main__":
    main(sys.argv[1])
