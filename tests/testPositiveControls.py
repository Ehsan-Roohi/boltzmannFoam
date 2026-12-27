"""Small input and initialization controls for the DP OpenFOAM build."""
import csv
from pathlib import Path
import tempfile
import unittest

from positiveTimeStep import make, result, solve


class Controls(unittest.TestCase):
    def setUp(self):
        self.path = tempfile.TemporaryDirectory(dir='.')
        self.addCleanup(self.path.cleanup)
        self.gas = [(1e23, 0., 5000. if i == 5 else 300.) for i in range(12)]

    def case(self, name, options):
        case = Path(self.path.name).resolve() / name
        # Construct valid initial fields before testing rejection by the solver.
        make(str(case), self.gas, 'Shakhov', 1.e-7, 2)
        config = case / 'constant/boltzmannProperties'
        config.write_text(config.read_text().replace(
            'steady no;', 'steady no; positiveTimeStep yes; ' + options))
        return case

    def test_bad_controls(self):
        for i, (option, message) in enumerate((
            ('maxTimeStepPasses 0;', 'maxTimeStepPasses'),
            ('timeScheme CrankNicolson;', 'timeScheme Euler'),
            ('timeScheme typo;', 'timeScheme Euler'),
            ('scheme limitedLinear;', 'limitedLinear'),
        )):
            with self.subTest(option=option):
                case = self.case('bad-' + str(i), option)
                self.assertNotEqual(solve(str(case)), 0)
                log = (case / 'log.boltzmannFoam').read_text()
                self.assertIn(message, ' '.join(log.split()))
                self.assertFalse(list(case.glob('*/lagrangian/boltzmann/f')))

    def test_t0_and_first_step(self):
        for mode in ('audit', 'match'):
            with self.subTest(mode=mode):
                case = self.case(mode, 'initialMoments { mode ' + mode + '; }')
                self.assertEqual(solve(str(case)), 0)
                n, neg, drift, passes, change = result(str(case), self.gas)
                self.assertEqual((n, len(passes)), (2,2))
                self.assertLessEqual(neg, 1.e-15)
                self.assertLess(change, 1.e-9)
                with (case / 'totals.csv').open() as stream:
                    data, = csv.DictReader(stream)
                bias = float(data['initial_vs_input'])
                if mode == 'match':
                    self.assertLess(bias, 1.e-11)
                else:
                    self.assertGreater(bias, 1.e-5)
                self.assertLess(float(data['step1_vs_initial']), 1.e-9)


if __name__ == '__main__':
    unittest.main()
