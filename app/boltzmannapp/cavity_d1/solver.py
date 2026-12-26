"""Low-memory steady D1 solver. Only the initial density, velocity and temperature enter the iteration.

Each station carries a spherical speed rule, with angular panels split at the
four corner rays. Gain and frequency are interpolated along characteristics.
The wall system closes the diffuse mass flux at each wall node.
"""

import json
import math
import os
from pathlib import Path
import time
from types import SimpleNamespace

import numpy as np
import torch as t
from . import spectral as cb
from .sweep import sweep


def solve(out, save=False, restart=None):
    """Run in the command's dedicated CUDA process. Reference fields are external to this solver."""
    if not t.cuda.is_available():
        raise RuntimeError("D1 requires an NVIDIA GPU visible to PyTorch")
    t.set_default_dtype(t.float64)
    t.set_grad_enabled(False)
    start = time.monotonic()
    D = "cuda"
    device = t.cuda.get_device_properties(0)
    print("GPU", device.name, "torch", t.__version__, flush=True)
    t.cuda.memory.set_per_process_memory_fraction(min(1.0, 10_800_000_000 / device.total_memory))
    a = SimpleNamespace(
        n=36,
        N=48,
        order=16,
        cr=8,
        zr=10,
        ng=144,
        J=44,
        nw=64,
        depth=2,
        steps=55,
        batch=2,
        mt=4,
        mp=8,
        check=1,
        radius=6.0,
        tol=4.0e-8,
    )
    pi = math.pi
    U = 0.05 * math.sqrt(2.0)
    cs = cb.case(1.0, U, "sine")
    pref = cb.C_HS / cs["Kn"]
    print(vars(a), cs)
    (out / "settings.json").write_text(json.dumps(dict(**vars(a), **cs), indent=2))

    def tt(x):
        return t.as_tensor(x, dtype=t.float64, device=D)

    def info(*msg):
        t.cuda.synchronize()
        print(
            "t %.1f s  peak %.2f GB reserved %.2f GB"
            % (
                time.monotonic() - start,
                t.cuda.max_memory_allocated() * 1.0e-9,
                t.cuda.max_memory_reserved() * 1.0e-9,
            ),
            *msg,
            flush=True,
        )

    def gauss(n, knots):
        q, w = np.polynomial.legendre.leggauss(n)
        half = np.diff(knots)[:, None] / 2
        return tt((np.array(knots[:-1])[:, None] + half * (1 + q)).ravel()), tt((half * w).ravel())

    n, N, ng = a.n, a.N, a.ng
    grid = cb.Grid(N, 4.5, device=D)
    hs = cb.HardSpheres(grid, a.mt, a.mp)
    fft = lambda h: t.fft.fftn(h, dim=(-3, -2, -1))
    ift = lambda h: t.fft.ifftn(h, dim=(-3, -2, -1)).real
    xyzc = t.meshgrid(grid.v1, grid.v1, grid.v1, indexing="ij")

    def gauss3(x, y, z, r=1.0, u=0.0, v=0.0, T=1.0):
        return (r / (2 * pi * T) ** 1.5) * t.exp(-((x - u) ** 2 + (y - v) ** 2 + z * z) / (2 * T))

    bg = fft(gauss3(*xyzc))
    factors = t.stack([t.stack(hs.phi), t.stack(hs.psi)], dim=1)
    wt = tt(hs.wq)
    k = t.fft.fftfreq(N, 1.0 / N, device=D)

    def ph(x):
        return t.exp((-2j * pi / N) * (((x[..., None] + grid.Lv) / grid.dv) - 0.5) * k)

    def xyphase(x, y):
        return (ph(x)[..., None] * ph(y)[..., None, :]).flatten(-2)

    def direction(m):
        # Each wall sector has 2m Gauss directions graded towards both corner rays.
        s, w = gauss(m, [0.0, 0.5, 1.0])
        return 0.5 * (1 - t.cos(pi * s)), 0.5 * pi * t.sin(pi * s) * w

    tf, wf = direction(a.order)
    co = tt(cb.CORNERS)

    def angles(P, rule=None):
        r, w = rule if rule is not None else (tf, wf)
        d = co[None] - P[:, None]
        th = t.atan2(d[..., 1], d[..., 0]).sort(-1).values
        lo = th[:, :, None]
        span = t.diff(t.cat([th, th[:, :1] + 2 * pi], 1))[:, :, None]
        return (lo + r * span + pi).flatten(1), (span * w).flatten(1)

    c, wc = gauss(a.cr, [0.0, 0.055, 0.16, 0.41, 0.9, 1.65, 2.7, 4.1, a.radius])
    u, wu = gauss(a.zr, [0.0, 0.32, 1.0])
    zm = t.sqrt(a.radius * a.radius - c * c)[:, None]
    z = zm * u
    W = 2.0 * (wc * c)[:, None] * zm * wu
    ic = (1 / c[:, None]).expand_as(z).contiguous()
    v2 = c[:, None] ** 2 + z * z
    M0 = t.exp(-0.5 * v2) / (2 * pi) ** 1.5
    # The sphere removes a thin tail. Restore the first four isotropic equilibrium moments by positive quadrature.
    B = t.stack(
        [t.ones_like(z), 0.5 * c[:, None] ** 2 + t.zeros_like(z), z * z, v2 * v2 / 15.0]
    ).flatten(1)
    for _ in range(3):
        wm = (2 * pi * W * M0).flatten()
        d = t.linalg.solve((B * wm) @ B.T, 1.0 - B @ wm)
        W *= t.exp((d @ B).view_as(W))
    print("rest rho, px, pz, fourth/15", B @ (2 * pi * W * M0).flatten())
    C, Z = z.shape
    A = 4 * len(tf)
    ez = (ph(z) + ph(-z)) * 0.5
    gamma = t.arange(ng, device=D) * (2 * pi / ng)
    xg = t.cos(gamma)[:, None] * c
    yg = t.sin(gamma)[:, None] * c
    E = xyphase(xg, yg).view(ng * C, N * N).conj().contiguous()

    def vec(th):
        return t.cos(th)[:, :, None, None] * c[:, None], t.sin(th)[:, :, None, None] * c[:, None]

    def stats(f, x, y, w):
        wf = f * w
        r = wf.sum((1, 2, 3))

        def avg(g):
            return (wf * g).sum((1, 2, 3))

        u = avg(x) / r
        v = avg(y) / r
        dx = x - u[:, None, None, None]
        dy = y - v[:, None, None, None]
        en = dx * dx + dy * dy + z * z
        return t.stack(
            (r, u, v, avg(en) / (3 * r), 0.5 * avg(dx * en), 0.5 * avg(dy * en), avg(dx * dy)), 1
        )

    # Attenuate unresolved Fourier modes of the departure of gain from local equilibrium.
    # A flat response through order 11 leaves all low, continuous derivatives at zero unchanged.
    window1 = t.exp(-36 * (k.abs() / (N / 2)) ** 12)
    window = window1[:, None, None] * window1[None, :, None] * window1[None, None, :]

    def collide(f, P):
        b = len(P)
        th, w = angles(P)
        x, y = vec(th)
        w = w[:, :, None, None] * W
        m = stats(f, x, y, w)
        pars = [e[:, None, None, None] for e in m[:, :4].T]
        fz = t.einsum("bacz,czk->back", ((f - M0) * w / grid.dv**3).to(ez.dtype), ez)
        g = xyphase(x[..., 0], y[..., 0]).reshape(b, -1, N * N)
        coeff = (g.transpose(1, 2) @ fz.reshape(b, -1, N)).view(b, N, N, N) + bg
        del fz, g
        cc = t.cat([coeff, fft(gauss3(*xyzc, *pars))])
        gain = t.zeros_like(cc.real)
        for j in range(0, len(wt), 4):
            h = ift(cc[None, None] * factors[j : j + 4, :, None])
            gain.add_((wt[j : j + 4, None, None, None, None] * h[:, 0] * h[:, 1]).sum(0))
            del h
        v = fft(t.cat([gain[:b] - gain[b:], ift(cc * hs.K)])).view(3 * b, N * N, N) / N**3
        v[:b] *= window.view(1, N * N, N)
        val = t.einsum("bgck,czk->bgcz", (E @ v).view(3 * b, ng, C, N), ez.conj()).real
        G = pref * (val[:b] + val[2 * b :] * gauss3(xg[..., None], yg[..., None], z, *pars))
        nu = pref * val[b : 2 * b]
        G, nu, err = conserve(G, nu, x, y, th, w, f)
        return t.stack((G, nu), 2), m, err

    # Geometric data, with no interpolation across a corner.
    u = t.linspace(0, 1, n + 1, device=D)
    knots = 0.5 * (u + cb.cluster(u))
    X, Y = t.meshgrid(knots, knots, indexing="ij")
    P = t.stack((X.ravel(), Y.ravel()), 1)
    is_corner = ((P == 0) | (P == 1)).all(1)
    idx = t.where(~is_corner)[0]
    Pts = P[idx]
    NS = len(Pts)
    nw = a.nw
    wallknots = 0.5 * (1.0 - t.cos(pi * (t.arange(nw, device=D) + 0.5) / nw))
    wp, wi = cb.wall_stations(wallknots)
    normal = tt(cb.INWARD)
    dh = t.diff(knots) / 2
    aw = t.zeros_like(knots)
    aw[1:] += dh
    aw[:-1] += dh
    area = (aw[:, None] * aw[None]).ravel()
    nb = {
        0: (1, n + 1),
        n: (n - 1, 2 * n + 1),
        n * (n + 1): (n * (n + 1) + 1, (n - 1) * (n + 1)),
        len(P) - 1: (len(P) - 2, len(P) - n - 2),
    }
    for i, (j, k0) in nb.items():
        area[j] += area[i] / 2
        area[k0] += area[i] / 2
    area = area[idx]

    def lookup(q, axis):
        u = t.searchsorted(axis, q.contiguous()).clamp(1, len(axis) - 1)
        return u - 1, ((q - axis[u - 1]) / (axis[u] - axis[u - 1])).clamp(0.0, 1.0)

    Ttab = t.empty(len(P), ng, 2, C, Z, device=D)

    def trace(X, rule=None, J=None):
        th, wa = angles(X, rule)
        d = t.stack((-t.cos(th), -t.sin(th)), -1)
        s2 = t.where(d >= 0, 1.0 - X[:, None], X[:, None]) / d.abs().clamp_min(1.0e-30)
        s, j = s2.min(2)
        hit = (X[:, None] + s[..., None] * d).clamp(0.0, 1.0)
        wall = 2 * j + (t.gather(d, 2, j[..., None]).squeeze(-1) > 0).long()
        foot = t.where(j == 0, hit[..., 1], hit[..., 0])
        # Exponential midpoint integration, clipped to each exact wall intersection.
        edge = 0.5 * (1.0 - t.cos(pi * t.linspace(0.0, 1.0, (J or a.J) + 1, device=D)))
        mid = (edge[:-1] + edge[1:]) * 0.5
        loc = X[:, None, None] + (s[..., None] * mid)[..., None] * d[:, :, None, :]
        ix, tx = lookup(loc[..., 0], knots)
        iy, ty = lookup(loc[..., 1], knots)
        u = t.remainder(th / (2 * pi) * ng, ng)
        h = u.floor().long()
        ta = (u - h)[..., None]
        ids = []
        ww = []
        for dx, l in [(0, 1.0 - tx), (1, tx)]:
            for dy, r in [(0, 1.0 - ty), (1, ty)]:
                base = ((ix + dx) * (n + 1) + iy + dy) * ng
                for da, m in [(0, 1.0 - ta), (1, ta)]:
                    ids.append(base + ((h + da) % ng)[..., None])
                    ww.append(l * r * m)
        E, S = sweep(Ttab, t.stack(ids, -1), t.stack(ww, -1), s[..., None] * t.diff(edge), ic)
        i, fr = lookup(foot, wallknots)
        x, y = vec(th)
        ulid = (U * (wall == 3) * t.sin(pi * foot) ** 2)[:, :, None, None]
        emitted = E * M0 * t.exp(ulid * (x - 0.5 * ulid))
        return S, emitted, wall * nw + i, fr, x, y, wa[:, :, None, None] * W

    def blk(p, m):
        for i in range(0, len(p), m):
            yield slice(i, min(i + m, len(p)))

    def walls():
        K = t.zeros((4 * nw, 4 * nw), device=D)
        rhs = t.empty(4 * nw, device=D)
        for s in blk(wp, 12):
            src, ef, i, fr, x, y, w = trace(wp[s])
            vn = x * normal[wi[s], 0, None, None, None] + y * normal[wi[s], 1, None, None, None]
            wc0 = w * (-vn).clamp_min(0.0)
            rhs[s] = (wc0 * src).sum((1, 2, 3))
            k = (wc0 * ef).sum((2, 3))
            K[s].scatter_add_(1, i, k * (1.0 - fr))
            K[s].scatter_add_(1, i + 1, k * fr)
            # For outgoing velocities the traced length is zero.
            K.diagonal()[s] -= (w * vn.clamp_min(0.0) * ef).sum((1, 2, 3))
        r = t.linalg.solve(-K, rhs)
        return r, (K @ r + rhs).abs().max()

    def flow(R, r, rule=None, J=None):
        src, ef, i, fr, x, y, w = trace(R, rule, J)
        f = src + ef * t.lerp(r[i], r[i + 1], fr)[:, :, None, None]
        return f, stats(f, x, y, w), x, y, w

    # Match the angular interpolation used by the transport kernel in the collision invariants.
    # In z the two signs have the same weight so normal-to-plane momentum vanishes identically.
    phiE = (v2 - 3.0) / math.sqrt(6.0)
    gBasis = t.stack(t.broadcast_tensors(t.ones_like(z), xg[..., None], yg[..., None], phiE), 0)
    diagnostics = t.empty(NS, 5, device=D)

    def conserve(G, nu, x, y, th, w, f):
        b = len(f)
        ang = t.remainder(th / (2 * pi) * ng, ng)
        ia = ang.floor().long()
        i0 = ia % ng
        i1 = (ia + 1) % ng
        a0 = (ang - ia)[..., None, None]
        row = t.arange(b, device=D)[:, None]

        def at(tab):
            return t.lerp(tab[row, i0], tab[row, i1], a0)

        basis = t.stack(t.broadcast_tensors(t.ones_like(f), x, y, phiE), 1)
        proj = (basis * w[:, None]).flatten(2)

        def M(v):
            return (proj @ v.reshape(b, -1, 1)).squeeze(-1)

        nu = nu.clamp_min(1.0e-12)
        loss = at(nu) * f
        raw = M(at(G) - loss)
        positive = t.maximum(G, 1.0e-10 * M0)
        defect = M(at(positive) - loss)
        jac = t.stack([M(at(positive * col)) for col in gBasis], -1)
        alpha = t.linalg.solve_ex(jac, -defect.unsqueeze(-1))[0].squeeze(-1)
        mult = 1.0 + t.einsum("bi,igcz->bgcz", alpha, gBasis)
        fixed = positive * mult
        post = M(at(fixed) - loss)
        err = t.stack(
            (
                raw.abs().amax(1),
                defect.abs().amax(1),
                post.abs().amax(1),
                mult.amin((1, 2, 3)),
                fixed.amin((1, 2, 3)),
            ),
            1,
        )
        return fixed, nu, err

    def fill(f):
        m = t.empty(NS, 7, device=D)
        for s in blk(Pts, a.batch):
            tab, ms, err = collide(f[s], Pts[s])
            diagnostics[s] = err
            Ttab[idx[s]] = tab
            if s.start and s.start % 400 == 0:
                info("collision stations", s.start, "of", NS)
            m[s] = ms
        for i, (j, k0) in nb.items():
            Ttab[i] = 0.5 * (Ttab[j] + Ttab[k0])
        measures = t.cat((diagnostics[:, :3].amax(0), diagnostics[:, 3:].amin(0))).tolist()
        with (out / "collisions.csv").open("a") as file:
            print(*measures, sep=",", file=file)
        if not (
            np.isfinite(measures).all()
            and measures[2] < 1.0e-11
            and measures[3] > 0
            and measures[4] >= 0
        ):
            raise FloatingPointError(f"collision projection failed: {measures}")
        return m

    def initial():
        A0 = np.loadtxt(Path(__file__).with_name("data") / "start.csv.gz", delimiter=",", skiprows=1)
        if A0.shape != (16384, 7) or not np.isfinite(A0).all() or np.any(A0[:, [3, 6]] <= 0):
            raise ValueError("invalid D1 initial fields")
        width = 128
        h = tt(A0[:, 0][:width])
        vals = tt(A0[:, 3:7].reshape(width, width, 4))
        ix, l = lookup(Pts[:, 0], h)
        iy, r = lookup(Pts[:, 1], h)
        m = t.lerp(
            t.lerp(vals[iy, ix], vals[iy, ix + 1], l[:, None]),
            t.lerp(vals[iy + 1, ix], vals[iy + 1, ix + 1], l[:, None]),
            r[:, None],
        )
        f = t.empty(NS, A, C, Z, device=D)
        for s in blk(Pts, 12):
            x, y = vec(angles(Pts[s])[0])
            f[s] = gauss3(x, y, z, *[b[:, None, None, None] for b in m[s].T])
        return f, A0[:, :2]

    def evaluate(xy, name, r, scale, rule=None, J=None):
        vals = []
        xy = tt(xy)
        for s in blk(xy, 12):
            _, m, *_ = flow(xy[s], r, rule, J)
            vals.append(m)
        m = t.cat(vals)
        m[:, [0, 4, 5, 6]] /= scale
        result = t.cat([xy, m], 1).cpu().numpy()
        np.savetxt(
            out / (name + ".csv"),
            result,
            delimiter=",",
            header="x,y,rho,ux,uy,T,qx,qy,sxy",
            comments="",
        )
        info(name, "range qx", result[:, 6].min(), result[:, 6].max())

    def wall_check(r, scale):
        # Independently reintegrate the energy flux in the lab frame, and mass flux.
        vals = []
        for s in blk(wp, 12):
            f, m, x, y, w = flow(wp[s], r)
            vn = x * normal[wi[s], 0, None, None, None] + y * normal[wi[s], 1, None, None, None]
            wf = w * f * vn / scale
            vwall = U * (wi[s] == 3) * t.sin(pi * wp[s, 0]) ** 2
            en = (wf * (0.5 * v2)).sum((1, 2, 3))
            work = vwall * (wf * x).sum((1, 2, 3))
            vals.append(t.stack((wf.sum((1, 2, 3)), en, en - work, work), 1))
        b = t.cat(vals)
        mat = t.cat([wi[:, None], wp, b], 1).cpu().numpy()
        np.savetxt(
            out / "wall.csv", mat, header="side,x,y,mass,energy,heat,work", delimiter=",", comments=""
        )
        info("wall max mass", float(b[:, 0].abs().max()))

    def iterate():
        (out / "collisions.csv").write_text("raw,positive,corrected,min_factor,min_gain\n")
        f, native = initial()
        info("start", f.shape, Ttab.shape)
        old = t.empty_like(f)
        prev = None
        checkpoint = out / "checkpoint.npy"
        if restart is not None:
            zc = np.load(restart, mmap_mode="r", allow_pickle=False)
            if not isinstance(zc, np.ndarray) or zc.shape != tuple(f.shape) or zc.dtype != np.float64:
                raise ValueError("D1 restart requires the fixed 36-interval float64 checkpoint")
            for b in blk(Pts, 8):
                f[b].copy_(t.as_tensor(zc[b].copy()))
            del zc
            info("resumed distribution, reset Anderson history")
        conv = 0
        with (out / "iteration.csv").open("w") as fp:
            print(
                "step,residualU,qresidualU,max_f_delta,mass_pre,mass_post,wall_mass,max_negative_mass,min_f,sec",
                file=fp,
            )
            for step in range(1, a.steps + 1):
                m = fill(f)
                if step == 1:
                    info("tables set")
                r, werr = walls()
                if step == 1:
                    info("wall solution", r.min().item(), r.max().item())
                # First pass computes only the moments and global mass normalisation.
                g = t.empty_like(m)
                neg = t.zeros(NS, device=D)
                for s in blk(Pts, 12):
                    h, u, x, y, w = flow(Pts[s], r)

                    g[s] = u
                    neg[s] = (w * (-h).clamp_min(0.0)).sum((1, 2, 3))
                scale = g[:, 0] @ area
                del h, u, x, y, w
                g[:, [0, 4, 5, 6]] /= scale
                delta = g - m
                res = float(delta.abs().max() / U)
                qres = float(delta[:, 4:6].abs().max() / U)
                # Stream the raw fixed-point image again; keep exactly two distributions.
                current = delta.flatten()
                weights = [0.0, 1.0]
                if prev is not None:
                    H = t.stack([prev, current])
                    H = H @ H.T
                    v = t.linalg.solve(
                        H + t.eye(2, device=D) * (1.0e-12 * H.trace() + 1.0e-35), t.ones(2, device=D)
                    )
                    pair = (v / v.sum()).tolist()
                    if max(map(abs, pair)) < 15.0:
                        weights = pair
                prev = current
                fds = []
                mins = []
                for s in blk(Pts, 12):
                    h = flow(Pts[s], r)[0]
                    h.div_(scale)
                    fds.append((h - f[s]).abs().max())
                    mins.append(h.min())
                    if weights[0] == 0.0:
                        f[s].copy_(h)
                    else:
                        f[s].copy_(old[s]).mul_(weights[0])
                        f[s].add_(h, alpha=weights[1])
                    old[s].copy_(h)
                del h
                fd = t.stack(fds).max()
                min_raw = t.stack(mins).min()
                values = [
                    step,
                    res,
                    qres,
                    float(fd),
                    float(scale),
                    float(g[:, 0] @ area),
                    float(werr),
                    float(neg.max()),
                    float(min_raw),
                    time.monotonic() - start,
                ]
                print(*values, sep=",", file=fp, flush=True)
                info(
                    "step %d all %.3g q %.3g df %.3g mass %.11g norm %.11g wall %.2g negMass %.2g min %.2g"
                    % tuple(values[:-1])
                )
                if not (
                    np.isfinite(values).all()
                    and float(r.min()) > 0.7
                    and float(neg.max()) < 1.0e-24
                    and scale > 0
                ):
                    raise FloatingPointError(f"invalid iteration {step}")
                conv = conv + 1 if res < a.tol and float(fd) < 1.0e-8 else 0
                if conv >= 2:
                    break
                if save and step in (6, 12, 24, 40):
                    # Atomic restart file, written in small contiguous blocks, with no growing history on disk.
                    tmp = out / "next-checkpoint.npy"
                    with tmp.open("wb") as cp:
                        np.lib.format.write_array_header_2_0(
                            cp, dict(descr="<f8", fortran_order=False, shape=tuple(f.shape))
                        )
                        for q in blk(Pts, 8):
                            f[q].cpu().numpy().tofile(cp)
                        cp.flush()
                        os.fsync(cp.fileno())
                        if hasattr(os, "posix_fadvise"):
                            os.posix_fadvise(cp.fileno(), 0, 0, os.POSIX_FADV_DONTNEED)
                    tmp.replace(checkpoint)
                    info("checkpoint", step)
            else:
                raise RuntimeError("unmixed residual did not converge")
        del f, old
        t.cuda.empty_cache()
        np.savetxt(
            out / "collision-stations.csv",
            t.cat((Pts, diagnostics), 1).cpu().numpy(),
            delimiter=",",
            header="x,y,raw,positive,corrected,min_factor,min_gain",
            comments="",
        )
        wall_check(r, scale)
        v = (np.arange(80) + 0.5) / 80.0
        xy = np.stack(np.meshgrid(v, v), -1).reshape(-1, 2)
        evaluate(xy, "direct", r, scale)
        evaluate(xy, "more_angles", r, scale, direction(a.order + 6))
        evaluate(xy, "more_segments", r, scale, J=a.J * 2)
        evaluate(native, "cells", r, scale)
        info("done")
        (out / "runtime.json").write_text(
            json.dumps(
                dict(
                    seconds=time.monotonic() - start,
                    peak_allocated=t.cuda.max_memory_allocated(),
                    peak_reserved=t.cuda.max_memory_reserved(),
                    gpu=device.name,
                    torch=str(t.__version__),
                    restarted=restart is not None,
                ),
                indent=2,
            )
        )
        (out / "complete").write_text(str(step))

    iterate()
