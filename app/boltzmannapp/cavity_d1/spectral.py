"""Hard-sphere fast spectral weights and D1 geometry in thermal units."""

import math

import numpy as np
import torch

MU_HS = 1.016034 * 5 * math.pi / 32 * math.sqrt(8 / math.pi)
C_HS = 1.0 / (math.pi * math.sqrt(2.0))
SQ2 = math.sqrt(2.0)


def case(delta=1.0, U=0.05 * SQ2, lid="uniform"):
    return dict(delta=delta, U=U, tau=1.0 / (delta * SQ2), Kn=1.0 / (SQ2 * MU_HS * delta), lid=lid)


CORNERS = ((0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0))
INWARD = ((1.0, 0.0), (-1.0, 0.0), (0.0, 1.0), (0.0, -1.0))


def cluster(t):
    return 3 * t * t - 2 * t**3


def wall_stations(s):
    z, o = torch.zeros_like(s), torch.ones_like(s)
    P = torch.cat(
        (
            torch.stack((z, s), -1),
            torch.stack((o, s), -1),
            torch.stack((s, z), -1),
            torch.stack((s, o), -1),
        )
    )
    wall = torch.arange(4, device=s.device).repeat_interleave(len(s))
    return P, wall


class Grid:
    """Cell-centred spectral cube with a relative-speed cutoff of 2S."""

    def __init__(self, N, S, device):
        self.N, self.R, self.device = N, 2.0 * S, device
        self.Lv = 0.5 * (3 + SQ2) * S
        self.dv = 2 * self.Lv / N
        self.v1 = -self.Lv + (torch.arange(N, device=device) + 0.5) * self.dv


class HardSpheres:
    """Mouhot–Pareschi product rule for the gain and loss convolutions."""

    def __init__(self, grid, mtheta=4, mphi=8):
        N, R, dev = grid.N, grid.R, grid.device
        xi = math.pi * torch.fft.fftfreq(N, d=1.0 / N).to(dev) / grid.Lv
        X, Y, Z = torch.meshgrid(xi, xi, xi, indexing="ij")
        ct, wt = np.polynomial.legendre.leggauss(mtheta)
        ct, wt = 0.5 * (ct + 1), 0.5 * wt
        self.phi, self.psi, self.wq = [], [], []
        K = torch.zeros_like(X)
        for c, wc in zip(ct, wt):
            st = math.sqrt(1 - c * c)
            for a in (np.arange(mphi) + 0.5) * 2 * math.pi / mphi:
                s = X * st * math.cos(a) + Y * st * math.sin(a) + Z * c
                q = torch.sqrt(torch.clamp(X * X + Y * Y + Z * Z - s * s, min=0.0))
                ss = torch.where(s.abs() < 1e-12, torch.ones_like(s), s)
                phi = torch.where(
                    s.abs() < 1e-12,
                    torch.full_like(s, R * R),
                    2 * (R * torch.sin(R * ss) / ss + (torch.cos(R * ss) - 1) / ss**2),
                )
                qq = torch.where(q < 1e-12, torch.ones_like(q), q)
                psi = torch.where(
                    q < 1e-12,
                    torch.full_like(q, math.pi * R * R),
                    2 * math.pi * R * torch.special.bessel_j1(R * qq) / qq,
                )
                wgt = wc * 2 * math.pi / mphi
                self.phi.append(phi), self.psi.append(psi), self.wq.append(wgt)
                K = K + wgt * phi * psi
        self.K = K
