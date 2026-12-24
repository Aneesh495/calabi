import io
import unittest
from contextlib import redirect_stdout

from calabi_verify import compute_instantons


class InstantonVerification(unittest.TestCase):
    def test_empty_or_invalid_order_cannot_claim_verified_invariants(self):
        for order in (0, -1, True, 1.5):
            with self.subTest(order=order), redirect_stdout(io.StringIO()) as output:
                with self.assertRaisesRegex(ValueError, "positive integer"):
                    compute_instantons(order)
                self.assertNotIn("[OK]", output.getvalue())

    def test_series_multiplication_keeps_large_integer_low_bits(self):
        from calabi_verify import multiply_series, invert_series
        from fractions import Fraction
        self.assertEqual(multiply_series([2**60 + 1], [1], 0), [2**60 + 1])
        self.assertEqual(invert_series([3, -1], 3),
                         [Fraction(1, 3), Fraction(1, 9), Fraction(1, 27), Fraction(1, 81)])

    def test_higher_degree_uses_exact_integral_invariants(self):
        with redirect_stdout(io.StringIO()) as output:
            compute_instantons(6)
        self.assertIn("n_6 = 248249742118022000", output.getvalue())
        # Divisor sum reconstructed independently from the printed invariants.
        exact_a6 = 2875 + 8 * 609250 + 27 * 317206375 + 216 * 248249742118022000
        self.assertIn(f"A_6 = {exact_a6}\n", output.getvalue())

    def test_lower_requested_orders_use_only_computed_degrees(self):
        for order in (1, 2, 3, 4):
            with self.subTest(order=order), redirect_stdout(io.StringIO()) as output:
                compute_instantons(order)
                report = output.getvalue()
                for degree, value in enumerate((2875, 609250, 317206375, 242467530000), 1):
                    if degree <= order:
                        self.assertRegex(report, rf"n_{degree} .* = {value} \(Expected: {value}\)")
                    else:
                        self.assertNotIn(f"n_{degree} ", report)
                self.assertIn("[OK]", report)


class TruncatedSeries(unittest.TestCase):
    def test_short_polynomials_are_zero_padded(self):
        from calabi_verify import multiply_series, invert_series
        self.assertEqual(multiply_series([1, 2], [3, 4], 4), [3, 10, 8, 0, 0])
        self.assertEqual(invert_series([1, -1], 4), [1, 1, 1, 1, 1])

    def test_composition_includes_all_outer_terms_when_inner_has_constant(self):
        from calabi_verify import substitute_series
        self.assertEqual(substitute_series([0, 0, 0, 1], [2, 1], 2), [8, 12, 6])
        self.assertEqual(substitute_series([3, 2], [0, 1], 4), [3, 2, 0, 0, 0])

class OptimizedVerification(unittest.TestCase):
    def test_invalid_coefficient_fails_even_when_assertions_are_disabled(self):
        import subprocess
        import sys
        from pathlib import Path

        result = subprocess.run(
            [sys.executable, "-O", "-c",
             "import calabi_verify as c; c.c_n = lambda n: 0; c.verify_coefficients()"],
            cwd=Path(__file__).resolve().parent, capture_output=True, text=True, timeout=10,
        )
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("c_0: expected 1, got 0", result.stderr)
        self.assertNotIn("[OK]", result.stdout)

    def test_invalid_instanton_fails_even_when_assertions_are_disabled(self):
        import subprocess
        import sys
        from pathlib import Path

        result = subprocess.run(
            [sys.executable, "-O", "-c",
             "import calabi_verify as c; c.round = lambda n: 0; c.compute_instantons(1)"],
            cwd=Path(__file__).resolve().parent, capture_output=True, text=True, timeout=10,
        )
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn("n_1: expected 2875, got 0", result.stderr)
        self.assertNotIn("[OK]", result.stdout)
