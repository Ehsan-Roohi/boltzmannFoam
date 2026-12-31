"""Check the launcher paths down to the solver dictionary, without OpenFOAM."""
import contextlib
import io
import re
import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'app'))
from boltzmannapp import cli, post, server, setup


class TransportScheme(unittest.TestCase):
    def properties(self, problem, expected):
        with tempfile.TemporaryDirectory() as folder:
            problem.write(folder)
            path = Path(folder) / 'constant' / 'boltzmannProperties'
            props = path.read_text()
        solution = props.split('\nsolution\n', 1)[1]
        self.assertEqual(re.findall(r'^\s*scheme\s+(\w+);', solution, re.M), [expected])
        self.assertEqual(problem.input['scheme'], expected)
        return props

    def command(self, *args):
        return cli.problem(vars(cli.parser().parse_args(['cylinder', *args])))

    def test_default_and_legacy_inputs(self):
        self.properties(self.command(), 'vanAlbada')
        self.properties(cli.problem(server.entries({'shape': 'cylinder'}, '.')), 'vanAlbada')

    def test_cli_and_studio_write_the_same_case(self):
        self.assertEqual(len(setup.SCHEMES), 21)
        self.assertEqual(set(setup.SCHEMES)-set(setup.EXTENDED), {'upwind', 'vanAlbada', 'vanLeer', 'linearUpwind', 'limitedLinear'})
        for name in setup.SCHEMES:
            with self.subTest(scheme=name):
                args = dict(shape='cylinder', quality='normal', scheme=name, method='Shakhov')
                studio = cli.problem(server.entries(args, '.'))
                cli_case = self.command('--method', 'Shakhov', '--quality', 'normal', '--scheme', name)
                self.assertEqual(self.properties(studio, name), self.properties(cli_case, name))
                loads = dict.fromkeys(('drag', 'lift', 'heat', 'CD', 'CL', 'CH'), 0.)
                self.assertRegex(post.summary(studio, {}, loads), r'spatial transport\s+' + name)

    def test_only_the_scheme_changes(self):
        for quality in setup.QUALITY:
            with self.subTest(quality=quality):
                args = ['--quality', quality, '--limited-fluxes']
                first = self.properties(self.command(*args, '--transport-scheme', 'upwind'), 'upwind')
                second = self.properties(self.command(*args, '--scheme', 'vanAlbada'), 'vanAlbada')
                self.assertEqual(first.replace('upwind;', 'vanAlbada;'), second)
                self.assertIn('oneSidedFluxes limited;', second)

    def test_extended(self):
        for key, canonical in [('teno7','TENO7'), ('weno5-z','WENO5Z'), ('WENO7-JS','WENO7JS')]:
            self.properties(self.command('--scheme', key), canonical)
        with self.assertRaisesRegex(ValueError, 'one-sided'):
            self.command('--scheme','TENO7','--limited-fluxes')

    def test_hard_sphere_modes(self):
        for mode in setup.HS_MODES:
            p = self.command('--method', 'HardSphere', '--hs-mode', mode,
                             '--tolerance', '1e-5', '--velocity-refinement', '1.25')
            text = self.properties(p, 'vanAlbada')
            self.assertEqual(p.input['velocities'], 1.25)
            self.assertEqual(p.input['tolerance'], 1.e-5)
            self.assertEqual(p.steady_tolerance, 1.e-5)
            self.assertEqual(bool(re.search(r'beamLimit\s+0;', text)), mode.endswith('-unsplit'))
            self.assertEqual(bool(re.search(r'surrogate\s+none;', text)), mode.startswith('direct'))
        with self.assertRaisesRegex(ValueError, 'requires HardSphere'):
            self.command('--method','Shakhov','--hs-mode','direct')
        for key, value in [('--tolerance','0'),('--tolerance','1'),('--tolerance','nan'),
                           ('--velocity-refinement','-1'),('--velocity-refinement','inf')]:
            with self.assertRaises(ValueError):
                self.command(key,value)

    def test_invalid(self):
        with contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
            self.command('--scheme', 'bad')
        for value in ('bad', 'upwind; steady no', ['upwind']):
            with self.assertRaisesRegex(ValueError, 'scheme'):
                cli.problem(server.entries({'scheme': value}, '.'))


if __name__ == '__main__':
    unittest.main()
