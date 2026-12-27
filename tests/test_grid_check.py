"""Run with python3 tests/test_grid_check.py. No solver or GPU needed."""
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "app"))
from boltzmannapp.grid_check import compare, fraction_percent


def fixture(n, N):
    x = np.zeros((3, 9))
    x[:, 1] = [0.5, .9, .99]
    x[:, 6] = [10., 10., 1.]
    return {"settings": dict(n=n, N=N, U=1), "heat_flux_pct": {"direct": {"last": .9}}}, x


def load(n, nv, h, mesh, model="HS"):
    return (dict(cells=n, nodes=nv, spacing=h, loads=dict(drag=1., heat=2.)),
            (model, "boundary", "wedge"), mesh, ([0, 1], [1., 1.], [1., 1.]))


class GridTests(unittest.TestCase):
    def test_row_can_fail_with_good_mean(self):
        a, b = fixture(24, 48), fixture(36, 48)
        a[1][2, 7] = 0.01
        result = compare("d1", a, b, .5)
        self.assertLess(result["change_pct"]["whole"], .5)
        self.assertAlmostEqual(result["change_pct"]["last_row"], 1.)
        self.assertFalse(result["within_limit"])

    def test_ambiguous_changes(self):
        a = fixture(24, 48)
        for b in [fixture(36, 60), fixture(24, 48), fixture(12, 48)]:
            with self.assertRaises(ValueError):
                compare("d1", a, b, .5)

    def test_positions(self):
        a, b = fixture(24, 48), fixture(24, 60)
        b[1][1, 0] = 1.
        with self.assertRaises(ValueError):
            compare("d1", a, b, .5)

    def test_no_zero_norm_or_nan(self):
        for x in [0., np.nan, np.inf]:
            with self.assertRaises(ValueError):
                fraction_percent(1., x)

    def test_loads(self):
        a = load(100, 10, 1., "a")
        b = load(200, 10, 1., "b")
        c = load(100, 20, .7, "a")
        self.assertEqual(compare("wedge", a, b, .5)["refined"], "space")
        self.assertEqual(compare("x38", a, c, .5)["refined"], "velocity")
        for bad in [load(200, 20, .7, "b"), load(100, 20, .7, "b"),
                    load(200, 10, 1., "b", "VHS")]:
            with self.assertRaises(ValueError):
                compare("wedge", a, bad, .5)

    def test_limit(self):
        with self.assertRaises(ValueError):
            compare("d1", fixture(24, 48), fixture(24, 60), float("nan"))

    def test_local_error_overrides_integrated_pass(self):
        a, b = load(100, 10, 1., "a"), load(200, 10, 1., "b")
        a[3][1][0] = 1.02
        check = compare("wedge", a, b, .5)
        self.assertTrue(check["integrated_within_limit"])
        self.assertFalse(check["within_limit"])
        self.assertAlmostEqual(check["profile"]["peaks"]["slant_heat_L2"]["max_scaled_pct"], 2.)

    def test_small_grid_change_can_miss_reference(self):
        result = compare("d1", fixture(24, 48), fixture(36, 48), .5)
        self.assertTrue(result["within_limit"])
        self.assertFalse(result["fine_direct_reference_within_limit"])


if __name__ == "__main__":
    unittest.main()
