"""Batched characteristic integrations. Table dimensions station, angle, gain/nu, velocity."""

import triton
import triton.language as tl
import torch


@triton.jit
def transport(
    Tab, Ids, W, Ds, InvC, Att, Src, nv: tl.constexpr, nseg: tl.constexpr, block: tl.constexpr
):
    ray = tl.program_id(0)
    v = block * tl.program_id(1) + tl.arange(0, block)
    ok = v < nv
    iv = tl.load(InvC + v, ok, 0.0)
    trans = tl.full((block,), 1.0, tl.float64)
    src = tl.full((block,), 0.0, tl.float64)
    for seg in range(nseg):
        loc = ray * nseg + seg
        H = tl.full((block,), 0.0, tl.float64)
        nu = tl.full((block,), 0.0, tl.float64)
        for j in tl.static_range(8):
            row = tl.load(Ids + 8 * loc + j).to(tl.int64)
            w = tl.load(W + 8 * loc + j)
            idx = row * (2 * nv) + v
            H += w * tl.load(Tab + idx, ok, 0.0)
            nu += w * tl.load(Tab + idx + nv, ok, 0.0)
        nu = tl.maximum(nu, 1.0e-14)
        tau = tl.load(Ds + loc) * iv * nu
        et = tl.exp(-tau)
        src += trans * (1.0 - et) * (H / nu)
        trans *= et
    tl.store(Att + ray * nv + v, trans, ok)
    tl.store(Src + ray * nv + v, src, ok)


def sweep(T, I, W, ds, ic):
    b, a, j = ds.shape
    nv = ic.numel()
    e = torch.empty((b, a, *ic.shape), device=ic.device, dtype=ic.dtype)
    c = torch.empty_like(e)
    transport[(b * a, triton.cdiv(nv, 256))](
        T, I.contiguous(), W.contiguous(), ds.contiguous(), ic.contiguous(), e, c, nv, j, 256
    )
    return e, c
