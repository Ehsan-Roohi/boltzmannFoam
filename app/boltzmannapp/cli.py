"""boltzmannRun: a shape and a few numbers, and the loads come out."""
import argparse
import os
import shutil
import sys
import time

from . import __version__, run, setup, shapes


def parser():
    names = 'solid bodies:\n' + '\n'.join('  %-10s %s' % (n, t) for n, (_, t) in shapes.SOLID.items())
    names += '\nplane bodies:\n' + '\n'.join('  %-10s %s' % (n, t) for n, (_, t) in shapes.PLANE.items())
    names += '\n  any other naca#### too\n\nmethods:\n' + '\n'.join('  %-18s %s' % (n, t) for n, t in setup.METHODS.items())
    names += '\n\nexamples:\n  boltzmannRun sphere --mach 5 --kn 0.2\n  boltzmannRun naca2412 --mach 2 --kn 0.05 --alpha 10 --method Shakhov\n  boltzmannRun mybody.stl --unit mm --mach 8 --density 1e-5 --wall 400 --quality normal\n'
    p = argparse.ArgumentParser(prog='boltzmannRun', formatter_class=argparse.RawDescriptionHelpFormatter,
                                description='Rarefied gas flow around a body, by the Boltzmann equation. The flow goes in the direction of x.', epilog=names)
    p.epilog += '\nexperimental CUDA benchmark:\n  boltzmannRun cavity-d1 --help\n'
    D = setup.DEFAULTS
    p.epilog += '\n1D discontinuous Galerkin experiments:\n  boltzmannRun dg --help\n'
    p.add_argument('shape', help='a name from the list below, an STL file, or a text file with the x y points of a plane body')
    p.add_argument('--mach', type=float, help='Mach number of the free stream [%g]' % D['mach'])
    p.add_argument('--speed', type=float, help='or its speed in m/s')
    p.add_argument('--kn', type=float, help='Knudsen number: mean free path / length of the body [%g]' % D['kn'])
    p.add_argument('--density', type=float, help='or the density in kg/m3')
    p.add_argument('--alpha', type=float, help='angle of attack in degrees [0]')
    p.add_argument('--method', choices=list(setup.METHODS), help='[%s]' % D['method'])
    p.add_argument('--hs-mode', choices=setup.HS_MODES, help='HardSphere evaluation. Direct disables the surrogate and near-equilibrium shortcut. Unsplit disables beam detection for diagnostics.')
    p.add_argument('--tolerance', type=float, help='steady change, mass and audit tolerance. Disables the early stop on steady loads.')
    p.add_argument('--velocity-refinement', dest='velocities', type=float, help='velocity grid refinement factor [1]')
    p.add_argument('--quality', choices=list(setup.QUALITY), help='[%s]' % D['quality'])
    p.add_argument('--scheme', '--transport-scheme', type=setup.scheme_name, choices=setup.SCHEMES,
                   help='spatial transport on the selected grid. Default is second order (%s). Use upwind for first order.' % D['scheme'])
    p.add_argument('--gas', choices=list(setup.GAS), help='[Ar]')
    p.add_argument('--scattering-alpha', type=float, help='soft-sphere scattering exponent in [1,2], VSS default 1.4 and GSS default 1.5')
    p.add_argument('--epsilon-over-k', type=float, help='pair energy scale in kelvin, GSS or LennardJones [Ar 119.8]')
    p.add_argument('--b-max-sigma', type=float, help='LennardJones impact parameter cutoff in sigma [3.5]')
    p.add_argument('--omega', type=float, help='exponent of the viscosity, mu ~ T^omega, for VHS or VSS [that of the gas, 0.81 for argon] and the relaxation models [0.5, hard spheres]')
    p.add_argument('--diameter', type=float, help='diameter in m (GSS/LJ sigma, Ar 3.405e-10), at the temperature --tref if omega is not 0.5 [that of the gas]')
    p.add_argument('--tref', type=float, help='temperature in K that the diameter belongs to [273]')
    p.add_argument('--temperature', type=float, help='of the free stream in K [%g]' % D['temperature'])
    p.add_argument('--wall', type=float, help='temperature of the wall in K [%g]' % D['wall'])
    p.add_argument('--accommodation', type=float, help='share of the molecules that the wall reflects diffusely [1]')
    p.add_argument('--length', type=float, help='largest extent of the body in m [1 for the named shapes, the file as it is otherwise]')
    p.add_argument('--unit', choices=('m', 'cm', 'mm', 'in'), help='unit of the file, if --length is not given [m]')
    p.add_argument('--lref', type=float, help='length of the Knudsen number in m [largest extent]')
    p.add_argument('--symmetry', choices=('auto', 'none', 'y', 'z', 'yz'), help='planes of symmetry to use [auto]')
    p.add_argument('--start', help='folder of an earlier run of this body, on a coarser mesh or in a similar flow, to start from')
    p.add_argument('--accuracy', type=float, metavar='PERCENT', help='repeat the run on finer and finer meshes until the numerical error of drag, lift and heat is below so many per cent, and print the loads with that error')
    p.add_argument('--steps', type=int, help='steps at most [%d]' % D['steps'])
    p.add_argument('--cores', type=int, help='processor cores [all, here %d]' % run.cores())
    p.add_argument('--case', help='folder of the run [./<shape>_<method>]')
    p.add_argument('--mesh-only', action='store_true', help='stop after the mesh')
    p.add_argument('--conservative', action='store_true', help='end only when the sums of mass, momentum and energy over all boundaries are closed to 1e-4, never because the loads stand still. Collisions keep all three in any case')
    p.add_argument('--positive', action='store_true', help='keep the distribution function from falling below zero at every velocity node')
    p.add_argument('--initial-moments', choices=['off', 'audit', 'match'],
                   help='compare the sampled start with the input fields, or fit it in double precision [off]')
    p.add_argument('--limited-fluxes', action='store_true',
                   help='limit internal jump fluxes for the steady solver and require equation convergence')
    p.add_argument('--keep-fluxes', action='store_true',
                   help='preserve additional flux moments in the Shakhov model')
    p.add_argument('--refresh-stalled', action='store_true', help='for the full integral: evaluate it in every step, and take shorter steps, in cells that do not come to rest')
    p.add_argument('--yes', action='store_true', help='overwrite the folder of an earlier run')
    p.add_argument('--version', action='version', version=__version__)
    return p


UNIT = dict(m=1., cm=.01, mm=.001)
UNIT['in'] = .0254


def problem(a):
    """Problem of the arguments; a dictionary of entries, None where nothing is given"""
    return setup.Problem(**arguments(a))


def arguments(a):
    k = {n: a.get(n) for n in setup.DEFAULTS}
    if k['length'] is None and os.path.isfile(str(k['shape'])):
        dim, b = shapes.get(k['shape'])
        import numpy as np
        x = b if dim == 2 else shapes.triangles(b).reshape(-1, 3)
        k['length'] = float(np.ptp(x, axis=0).max()*UNIT[a.get('unit') or 'm'])
    return k


def prepare(p, case, say=print):
    if p.open:
        say('warning: the surface has %d open edges. A body with holes may be filled with gas; close it if the loads look wrong.' % p.open)
    os.makedirs(case)
    p.write(case)
    return run.mesh(p, case, say)


def main(argv=None):
    a = vars(parser().parse_args(argv))
    say = lambda s: print(s, flush=True)
    try:
        p = problem(a)
        case = a['case'] or '%s_%s' % (p.name, p.input['method'])
        if os.path.exists(case):
            if not a['yes'] or not os.path.exists(os.path.join(case, 'constant/boltzmannProperties')):
                sys.exit('The folder %s exists. Give another one with --case, or --yes to overwrite a run.' % case)
            shutil.rmtree(case)
        if p.input['method'] in setup.PAIR:
            say('Pair potential. Kn and the quoted mean free path use the nominal area pi*sigma^2. Use --density to match gas density.')
        say('%s: Mach %.3g (%.0f m/s), mean free path %.3g m, Knudsen number %.3g, %s' % (p.name, p.M, p.U, p.lam, p.kn, p.input['method']))
        say('Spatial transport: ' + setup.SCHEMES[p.input['scheme']])
        if p.input['hs_mode'] != 'standard':
            say('HardSphere evaluation: ' + p.input['hs_mode'] + '. Check velocity resolution before interpreting loads.')
        if p.input['scheme'] in setup.EXTENDED:
            say('Experimental steady transport. Nearly uniform interior lines use the selected scheme. Other faces use van Albada. See log.boltzmannFoam for coverage.')
        if p.cut:
            say('symmetric about %s: %s of the flow is computed' % (' and '.join('xyz'[c] + ' = 0' for c in p.cut), {1: 'one half', 2: 'a quarter'}[len(p.cut)]))
        if a['accuracy']:
            from . import accuracy
            t, last = accuracy.study({**arguments(a), 'cores': a['cores']}, case, a['accuracy']/100, prepare, follow, say)
            say('\n' + t)
            say('pictures and tables of the last run: %s' % os.path.join(last, 'results'))
            return 0
        n = prepare(p, case, say)
        k = max(1, min(a['cores'] or run.cores(), n//300 + 1))
        s, g = p.cost(n, k)
        say('%d cells x %d velocity nodes: %.1f GB of memory, very roughly %s on %d core%s' % (n, p.nodes, g, '%.0f min' % max(s/60, 1) if s < 5400 else '%.1f h' % (s/3600), k, '' if k == 1 else 's'))
        if g > run.memory():
            sys.exit('That does not fit into the free memory (%.1f GB). Take a lower quality, a lower Mach number, a higher Knudsen number or a warmer wall.' % run.memory())
        if a['mesh_only']:
            say('the case is in %s; boltzmannInitialise and boltzmannFoam run it' % case)
            return 0
        run.tool(case, 'boltzmannInitialise')
        if a['start']:
            run.start(case, a['start'], say)
        r = run.Solver(case, k, p)
        try:
            follow(p, r, say)
        except KeyboardInterrupt:
            r.stop()
            sys.exit('\nstopped')
        r.finish()
        from . import post
        say('')
        say(post.report(case, p, r)[0])
        say('pictures and tables: %s' % os.path.join(case, 'results'))
        if not r.converged and not r.steady:
            if p.input.get('limited_fluxes'):
                say('The limited-flux run reached its step limit before equation convergence. Inspect iterations.csv.')
                return 2
            say('The run stopped at the largest number of steps, and its loads were not steady yet; --steps gives it more.')
        return 0
    except (ValueError, run.Failed) as e:
        sys.exit('boltzmannRun: %s' % e)


def follow(p, r, say):
    say('%6s %10s %12s %12s %9s   %s' % ('step', 'change', 'C_D', 'C_H', 'time', 'collisions'))
    q = .5*p.rho*p.U**2*p.area*p.part*(1 if p.dim == 3 else p.h0)
    last = 0
    while True:
        alive = r.alive()
        for s in r.poll():
            if s['step'] <= 3 or time.time() - last > 5 or r.converged:
                F = [sum(v[i] for v in s['loads'].values()) for i in range(4)]
                say('%6d %10.3g %12.5f %12.5f %8.0fs   %s' % (s['step'], s['change'], sum(F[i]*p.dirn[i] for i in range(3))/q, F[3]/q/p.U, s['time'], s.get('term', '')))
                last = time.time()
        if not alive:
            break
        time.sleep(.5)
    if r.converged:
        say('converged')
    elif r.steady:
        say('drag, lift and heat have stood still within %g %% for 20 steps' % (100*p.Q['steady']))
