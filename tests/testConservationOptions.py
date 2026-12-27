"""Check dictionary generation and the steady convergence gate without running a simulation."""
import sys
import tempfile
import unittest
from pathlib import Path
from types import SimpleNamespace

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'app'))
from boltzmannapp import cli, run


class Options(unittest.TestCase):
    def make(self, *args):
        obj = cli.problem(vars(cli.parser().parse_args(['cylinder', *args])))
        with tempfile.TemporaryDirectory() as d:
            obj.write(d)
            props = (Path(d) / 'constant' / 'boltzmannProperties').read_text()
        return obj, props

    def test_unchanged(self):
        _, text = self.make()
        for option in ('initialMoments', 'oneSidedFluxes', 'keepFluxes', 'positiveTimeStep'):
            self.assertNotIn(option, text)

    def test_limits(self):
        p, text = self.make('--method', 'Shakhov', '--limited-fluxes', '--initial-moments', 'audit',
                            '--keep-fluxes', '--conservative')
        for option in ('initialMoments { mode audit; }', 'oneSidedFluxes limited;', 'keepFluxes      yes;',
                       'steadyFluxTolerance 1e-4;'):
            self.assertEqual(text.count(option), 1)
        p.input['conservative'] = False
        self.assertFalse(run.Solver.settled(SimpleNamespace(problem=p, steps=[{}] * 22)))

    def test_lattice(self):
        _, text = self.make('--method', 'CarlemanHardSphere', '--limited-fluxes', '--initial-moments', 'match')
        self.assertIn('initialMoments { mode match; }', text)
        self.assertIn('velocityGrid { oneSidedFluxes limited; type lattice;', text)

    def test_invalid(self):
        with self.assertRaisesRegex(ValueError, 'requires'):
            self.make('--method', 'HardSphere', '--keep-fluxes')


if __name__ == '__main__':
    unittest.main()
