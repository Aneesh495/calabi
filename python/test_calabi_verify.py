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
