"""NumPy-only tests for D1 input, scoring, failure paths and OpenFOAM export."""
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

import numpy as np

APP = Path(__file__).resolve().parents[1] / "app"
sys.path.insert(0, str(APP))
from boltzmannapp.cavity_d1 import results as r


class TestD1(unittest.TestCase):
    def test_fixed_points(self):
        ref = r._table(r.DATA/"reference.csv.gz", 4, 6400)
        x = (np.arange(80)+0.5)/80
        np.testing.assert_allclose(ref[:, :2], np.stack(np.meshgrid(x, x), axis=-1).reshape(-1, 2))
        self.assertEqual(r._scores(ref[:, 2:], ref)["lid"], 0.)
        # A uniform one percent perturbation must be detected on every region.
        for err in r._scores(1.01*ref[:, 2:], ref).values():
            self.assertAlmostEqual(err, 1., places=11)

    def test_cell_mapping(self):
        start = r._table(r.DATA/"start.csv.gz", 7, 16384)
        x, y = start[:, :2].T
        self.assertAlmostEqual(start[:, 2].sum(), 1.)
        # Interpolation is exact for bilinear polynomials in either component.
        cells = np.c_[start[:, :2], start[:, 3:7], x*y+3*x-y, 2*y-x, np.zeros_like(x)]
        self.assertEqual(cells.shape, (16384, len(r.FIELDS)))
        points = np.array([[.02, .98], [.41, .57], [.75, .11]])
        a, b = points.T
        np.testing.assert_allclose(r._interpolate(cells, points), np.c_[a*b+3*a-b, 2*b-a])
        with tempfile.TemporaryDirectory() as d:
            case = Path(d)
            np.savetxt(case/"cells.csv", cells, delimiter=",", header=",".join(r.FIELDS))
            r.export_case(case)
            self.assertTrue((case/"foam"/"D1.foam").is_file())
            with self.assertRaises(FileExistsError):
                r.export_case(case)

    def test_missing_or_reused_case(self):
        with tempfile.TemporaryDirectory() as d:
            case = Path(d)
            for flags in ([], ["--verify"], ["--verify", "--checkpoint"]):
                test = subprocess.run([sys.executable, str(APP/"boltzmannRun"), "cavity-d1",
                                       "--case", d, *flags], capture_output=True, text=True)
                self.assertNotEqual(test.returncode, 0)
                self.assertIn("error:", test.stderr)
                self.assertEqual(list(case.iterdir()), [])


if __name__ == "__main__":
    unittest.main()
