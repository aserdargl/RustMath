"""Offline contract tests. Live checks require an activated local kernel."""
from fractions import Fraction
import unittest
from unittest.mock import patch
import subprocess
import sys

from tools.oracle import maturity


class WolframProtocol(unittest.TestCase):
    roots = [(2, 1, -3, []), (2, 1, 4, [Fraction(-5, 3), Fraction(3)])]
    areas = [(2, 1, 3, Fraction(1, 4), Fraction(4, 5), -0.003)]
    response = "RM-READY\nRM-R0:\nRM-R1:3,-5/3\nRM-I0:-3.*^-3\n"

    def test_empty_sets_rationals_and_scientific_notation(self):
        maturity.check_wolfram(self.response, self.roots, self.areas)

    def test_missing_duplicate_and_unexpected_rows(self):
        for output in (self.response.replace("RM-R0:", ""), self.response + "RM-R0:",
                       self.response + "RM-I2:0"):
            with self.assertRaises(ValueError):
                maturity.check_wolfram(output, self.roots, self.areas)

    def test_wrong_values(self):
        for output in (self.response.replace("-5/3", "-5/4"), self.response.replace("-3.", "3.")):
            with self.assertRaises(AssertionError):
                maturity.check_wolfram(output, self.roots, self.areas)

    @patch("tools.oracle.maturity.subprocess.run")
    def test_no_license_cannot_pass(self, run):
        run.return_value = subprocess.CompletedProcess([], 69, "", "")
        with self.assertRaisesRegex(RuntimeError, "exit 69.*activation"):
            maturity.wolfram(self.roots, self.areas, sys.executable)
        self.assertEqual(run.call_args.kwargs["stdin"], subprocess.DEVNULL)

    @patch("tools.oracle.maturity.subprocess.run")
    def test_failed_process_cannot_pass_with_complete_output(self, run):
        run.return_value = subprocess.CompletedProcess([], 1, self.response, "")
        with self.assertRaises(subprocess.CalledProcessError):
            maturity.wolfram(self.roots, self.areas, sys.executable)


if __name__ == "__main__":
    unittest.main()
