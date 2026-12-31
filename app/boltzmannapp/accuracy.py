"""Loads with an estimate of their error: the same flow on finer and finer meshes.

The first mesh is that of the chosen quality. Every further one has cells that are smaller by a fixed
ratio in all directions and starts from the solution before it. The changes from mesh to mesh, of three
meshes at least, give the order at which the loads approach their limit, that limit (Richardson
extrapolation), and the error of the last run: its distance from the limit with the safety factor
1.25 of P. J. Roache, J. Fluids Eng. 116 (1994) 405. A run with closer velocity nodes over a larger range
on the first mesh gives the share of the velocity grid; if that is too large, all further runs have the
closer nodes.

For power-law collision kernels the meshes are compared with the Shakhov model of the same viscosity,
which is much cheaper and has nearly the same discretisation error. The full integral is then computed
once, on the coarsest mesh but the first that will do, and gets the distance of the model from its limit
on that mesh. For a cylinder at Mach 3 and Kn 0.5 this gave the same drag within 0.02 % and the same heat
within 0.01 % from the second and the third mesh, and values 0.2 % higher from the first.

What this cannot tell is the error of the equation itself: of a relaxation model in the place of the
Boltzmann equation, or of the molecules in the place of the real gas.
"""
import csv
import math
import os

from . import post, run, setup

LOADS = (('C_D', 'CD', 'drag'), ('C_L', 'CL', 'lift'), ('C_H', 'CH', 'heat'))


def limit(F, r):
    """value on an infinitely fine mesh, error of the last value, order of convergence"""
    if len(F) < 2:
        return F[-1], None, None
    d = F[-1] - F[-2]
    order, safety = 1.5, 3.                     # two meshes: the order is assumed
    if len(F) > 2:
        b = F[-2] - F[-3]
        order = math.log(max(abs(b), 1e-300)/max(abs(d), 1e-300))/math.log(r)
        order, safety = min(max(order, 1.), 2.), 1.25
        if b*d < 0:                             # to and fro: no order to speak of
            order = 1.
    d /= r**order - 1
    return F[-1] + d, safety*abs(d), order


def large(tot, n):
    """what the error of a load is measured by: drag or lift, whichever is larger, and the heat"""
    size = max(abs(tot['CD']), abs(tot['CL']))
    return size if n != 'CH' else max(abs(tot[n]), .05*size)


def study(arguments, case, target, prepare, follow, say=print, most=None):
    """runs in <case>/mesh1, mesh2, ...; table accuracy.csv and text accuracy.txt; returns the text"""
    k = dict(arguments)
    cores = k.pop('cores', None) or run.cores()
    first = setup.Problem(**k)
    full = first.input['method'] in setup.FULL and first.input['method'] not in setup.PAIR
    k['method'] = 'Shakhov' if full else first.input['method']
    if full:
        k.update(omega=first.omega, tref=first.Tref, diameter=first.d, scattering_alpha=first.input['scattering_alpha'])
    k['still'] = min(first.Q['steady'], target/10)
    r, most = (1.5, most or 5) if first.dim == 2 else (1.35, most or 4)
    rows, cases, last, short = [], [], None, ''
    F, V = {n: [] for _, n, _ in LOADS}, {n: None for _, n, _ in LOADS}

    def one(name, start=None, **more):
        """one run; None if it does not fit into the memory"""
        o = {**k, **more}
        if o['method'] == 'Shakhov':
            o.update(conservative=False)        # the meshes in between: loads that stand still will do
        p = setup.Problem(**o)
        c = os.path.join(case, name)
        say('')
        say('== %s: %s' % (name, p.input['method']))
        n = prepare(p, c, say)
        m = max(1, min(cores, n//300 + 1))
        s, g = p.cost(n, m)
        say('%d cells x %d velocity nodes: %.1f GB of memory, very roughly %s' % (n, p.nodes, g, '%.0f min' % max(s/60, 1) if s < 5400 else '%.1f h' % (s/3600)))
        if g > run.memory():
            return None
        run.tool(c, 'boltzmannInitialise')
        if start:
            run.start(c, start, say)
        q = run.Solver(c, m, p)
        try:
            follow(p, q, say)
        except KeyboardInterrupt:
            q.stop()
            raise
        q.finish()
        text, _, _, _, _, tot = post.report(c, p, q)
        rows.append(dict(run=name, method=p.input['method'], cells=n, nodes=q.nodes or p.nodes, wall_cell_m=p.h, steps=q.steps[-1]['step'], minutes=q.steps[-1]['time']/60, **{a: tot[b] for a, b, _ in LOADS}))
        say('   '.join('%s %.5f' % (a, tot[b]) for a, b, _ in LOADS))
        return c, tot, text

    os.makedirs(case)
    for i in range(most):
        got = one('mesh%d' % (i + 1), last and last[0], refine=r**i)
        if got is None:
            short = 'The next mesh does not fit into the free memory (%.1f GB).' % run.memory()
            break
        last = got
        if i == 0:
            # closer velocity nodes until they no longer matter
            for j in range(3):
                dense = 1.4*(k['velocities'] or 1)
                v = one('velocities%d' % (j + 1), last[0], velocities=dense)
                if v is None:
                    break
                V = {n: abs(v[1][n] - last[1][n]) for _, n, _ in LOADS}
                e = {n: V[n]/large(v[1], n) for n in V}
                say('change with closer velocity nodes: ' + ', '.join('%s %.2f %%' % (t, 100*e[n]) for _, n, t in LOADS))
                if max(e.values()) < target/2:
                    break
                k['velocities'], last = dense, v
        cases.append(last[0])
        for _, n, _ in LOADS:
            F[n].append(last[1][n])
        if i == 0:
            continue
        e = {n: limit(F[n], r)[1]/large(last[1], n) for _, n, _ in LOADS}
        say('estimated error of the mesh: ' + ', '.join('%s %.2f %%' % (t, 100*e[n]) for _, n, t in LOADS))
        if i > 1 and max(e.values()) < target:
            break
        if i == most - 1:
            short = 'The error is still above %g %% after %d meshes.' % (100*target, most)
    if last is None:
        raise run.Failed('that does not fit into the free memory (%.1f GB)' % run.memory())

    # limit and error of every load; the full integral takes over the distance from the limit that the
    # model has on the same mesh, and half of it as an error of its own
    to, wrong, order = ({n: limit(F[n], r)[a] for _, n, _ in LOADS} for a in range(3))
    end, off = last, {n: to[n] - F[n][-1] for n in to}
    if full:
        m = len(cases)
        for j in range(min(1, m - 1), m):
            off = {n: to[n] - F[n][j] for n in to}
            e = {n: (wrong[n] or 0) + .5*abs(off[n]) for n in to}
            if max(e[n]/large(last[1], n) for n in to) < target:
                break
        end = one('full', cases[j], refine=r**j, method=first.input['method'])
        if end is None:
            raise run.Failed('the full collision integral does not fit into the free memory (%.1f GB)' % run.memory())
        if m > 1:
            wrong = e
    out = ['boltzmannFoam: %s, %s, loads with their numerical error' % (first.name, first.input['method']),
           'Spatial transport: ' + first.input['scheme'], '',
           '%-12s %-18s %8s %8s %7s %11s %11s %11s' % ('run', 'method', 'cells', 'nodes', 'steps', 'C_D', 'C_L', 'C_H')]
    out += ['%-12s %-18s %8d %8d %7d %11.5f %11.5f %11.5f' % tuple(w[c] for c in ('run', 'method', 'cells', 'nodes', 'steps', 'C_D', 'C_L', 'C_H')) for w in rows]
    out += ['', '%-6s %12s %12s %10s %10s %10s' % ('', 'last run', 'result', 'mesh', 'velocities', 'order')]
    for a, n, _ in LOADS:
        x = end[1][n]
        share = lambda v: '-' if v is None else '%.2f%%' % (100*v/large(end[1], n))
        out.append('%-6s %12.5f %12.5f %10s %10s %10s' % (a, x, x + off[n], share(wrong[n]), share(V[n]), '-' if order[n] is None else '%.1f%s' % (order[n], '' if len(F[n]) > 2 else ' (*)')))
    out += ['', 'result: the last run, carried on to infinitely fine cells with the order shown; mesh: estimated error',
            'of the result, with a safety factor of %s%s; velocities: change' % ('1.25' if len(F['CD']) > 2 else '3', ' and half of the step from the run to the result' if full else ''),
            'with nodes 1.4 times as close over a larger range, on the first mesh. For the lift in per cent of the',
            'larger of drag and lift. The error of the %s is not in these numbers.' % ('molecules' if full else 'collision model')]
    if len(F['CD']) == 2:
        out += ['(*) assumed; it takes three meshes to see it.']
    if short:
        out += ['', short]
    with open(os.path.join(case, 'accuracy.csv'), 'w') as o:
        w = csv.DictWriter(o, rows[0].keys())
        w.writeheader()
        w.writerows(rows)
    text = '\n'.join(out) + '\n'
    open(os.path.join(case, 'accuracy.txt'), 'w').write(text)
    return text, end[0]
