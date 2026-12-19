import io
import unittest
from contextlib import redirect_stdout

from calabi_verify import compute_instantons


class InstantonVerification(unittest.TestCase):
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
