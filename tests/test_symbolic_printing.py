"""Regression tests for Python 3 symbolic output ordering."""
import contextlib
import io
import unittest

import sympy

from ahkab import printing


class SymbolicPrintingTest(unittest.TestCase):
    def test_results_are_sorted_by_printed_name(self):
        z, a = sympy.symbols("VZ VA")
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            printing.print_symbolic_results({z: 2, a: 1})
        self.assertEqual(output.getvalue(), "VA\t = 1\nVZ\t = 2\n")

    def test_transfer_functions_are_sorted_by_printed_name(self):
        z, a = sympy.symbols("VZ VA")
        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            printing.print_symbolic_transfer_functions({
                z: {"gain": 2, "gain0": 2, "poles": [], "zeros": []},
                a: {"gain": 1, "gain0": 1, "poles": [-1], "zeros": [0]},
            })
        self.assertEqual(output.getvalue(),
                         "VA = 1\n\tDC: 1\n\tP0: -1\n\tZ0: 0\n"
                         "VZ = 2\n\tDC: 2\n")


if __name__ == "__main__":
    unittest.main()
