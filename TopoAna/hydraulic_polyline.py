"""
hydraulic_polyline.py -- fit the N^2 profile with a continuous polyline (a piecewise-
linear curve) between a bottom and a top, with a few free interior nodes.

One step up from hydraulic_twolayer: instead of two constant values with a jump
between them, the profile is approximated by straight segments that join at nodes.
With n_nodes = 2 there are three segments, e.g. a strongly stable layer, a
transition, and a weakly stable layer above -- so the fit can say where a gradual
change in stability starts and where it ends, not just where its middle is.

    nodes:   zbot  <  z1  <  z2  < ... <  ztop
    N^2 is linear between neighbouring nodes; the values at ALL nodes (the two
    end nodes included) are free.

How the fit is done
-------------------
For fixed node heights, the best values at the nodes come from ordinary weighted
least squares (each level weighted by its thickness inside the range), so the
only search is over node heights. Interior nodes are tried on a regular grid of
heights (knot_step, default 250 m) and every combination is tried; consecutive
nodes, the end nodes included, must be at least min_seg apart. The combination
with the smallest weighted squared misfit wins. Each column's nodes are then refined
on a finer grid (knot_step/refine) within one knot_step of where they landed.

The range is the same as in hydraulic_twolayer: from zbot to
min(zcap, tropopause - trop_margin) in each column, in metres above ground.

What is returned
----------------
The nodes (height and N^2 value, end nodes included), R^2 (fraction of the N^2
variation in the range the polyline explains), and, as first summaries, the
segment across which N^2 FALLS the most and the one across which it RISES the most:
    Z_DROP_BOT, Z_DROP_TOP, DROP   bottom, top and N^2 decrease across the falling
                                   segment with the largest decrease (NaN if none falls)
    Z_RISE_BOT, Z_RISE_TOP, RISE   the same for the largest rise
"Largest" is by the change in N^2 across the segment, not by its slope: a slope
criterion favours short segments, which near the ground are often boundary-layer
wiggles rather than the main change in stability.

    from hydraulic_polyline import polyline_fit, plot_polyline
    PL = polyline_fit(P, n_nodes=2)            # P from hydraulic_lids.hydraulic_profiles
    plot_polyline(P, PL, icol)                 # optionally T2=two_layer_lid(P) to overlay the step

Cost: one small (n_nodes+2)-unknown least-squares solve (tridiagonal) per node combination per column,
all columns at once. The sums each solve needs come from running sums over the
levels, computed once, so a combination costs about the same whatever the number of
levels. With the defaults (n_nodes=2: 325 grid combinations + 80 refinements) one
time step of ne30pg3 takes a few seconds; n_nodes=3 is roughly ten times more.
"""
from __future__ import annotations

from itertools import combinations, product

import numpy as np
import xarray as xr

from hydraulic_twolayer import tropopause_height, _slabs

__all__ = ["polyline_fit", "plot_polyline"]


def polyline_fit(P, n_nodes=2, zbot=300.0, zcap=8000.0, trop_margin=1000.0, use_tropopause=True,
                 knot_step=250.0, min_seg=500.0, refine=4, max_combos=20000):
    """
    Continuous piecewise-linear fit of N^2 with n_nodes free interior nodes.

    n_nodes     : number of interior nodes (1, 2, 3, ...); segments = n_nodes + 1
    zbot, zcap, trop_margin, use_tropopause : the fit range, as in two_layer_lid
    knot_step   : spacing of the candidate heights for interior nodes, m
    min_seg     : minimum distance between consecutive nodes, end nodes included, m
    refine      : after the grid search, each column's interior nodes are moved by
                  multiples of knot_step/refine within +-knot_step of their best grid
                  position, all combinations tried ((2*refine+1)^n_nodes - 1 more fits).
                  0 = no refinement.
    max_combos  : refuse to run if the exhaustive search would try more combinations

    Returns an xarray Dataset:
        NODE_Z, NODE_N2   (time, node, ncol)   node heights (m above ground) and N^2 values,
                                              node 0 = zbot, node n_nodes+1 = top of the range
        R2                (time, ncol)
        Z_DROP_BOT, Z_DROP_TOP, DROP, Z_RISE_BOT, Z_RISE_TOP, RISE   (time, ncol), see module notes
        ZBOT, ZTOP, ZTROP (time, ncol)
    """
    Z = np.asarray(P["ZM"].values, float)
    N2 = np.asarray(P["N2"].values, float)
    Tk = np.asarray(P["T"].values, float)

    ztrop = tropopause_height(Tk, Z) if use_tropopause else np.full(Z[..., 0, :].shape, np.nan)
    ztop = np.full(ztrop.shape, float(zcap))
    if use_tropopause:
        ztop = np.where(np.isfinite(ztrop), np.minimum(zcap, ztrop - trop_margin), zcap)

    # keep only levels that can be inside the range anywhere (saves memory and time)
    zb, zt = _slabs(Z)
    w = np.clip(np.minimum(zt, ztop[..., None, :]) - np.maximum(zb, zbot), 0.0, None)
    w = np.where(np.isfinite(N2), w, 0.0)
    keep = (w > 0).any(axis=tuple(i for i in range(w.ndim) if i != w.ndim - 2))
    Z, w = Z[..., keep, :], w[..., keep, :]
    f = np.where(w > 0, N2[..., keep, :], 0.0)
    # levels are points of the polyline: clamp their heights into the range so the
    # end hats cover the partial slabs at the bottom and top
    Zc = np.clip(Z, zbot, ztop[..., None, :])

    cand = np.arange(zbot + min_seg, zcap - min_seg + 1e-6, knot_step)
    combos = [c for c in combinations(cand, n_nodes) if np.all(np.diff(c) >= min_seg)]
    if len(combos) > max_combos:
        raise ValueError(f"{len(combos)} node combinations; raise knot_step or max_combos")
    if not combos:
        raise ValueError("no node combination fits between zbot and zcap; lower min_seg or knot_step")

    m = n_nodes + 2
    sw = np.sum(w, axis=-2)
    swf2 = np.sum(w * f * f, axis=-2)
    sst = swf2 - np.sum(w * f, axis=-2) ** 2 / np.where(sw > 0, sw, np.nan)

    # Running sums of the five moments needed by the normal equations, with a
    # leading zero: M[..., i, :] = sum over the lowest i levels. Heights in km to
    # keep the numbers modest. Any segment's sums are then differences of two rows.
    zk = Zc / 1000.0
    mom = np.stack([w, w * zk, w * zk * zk, w * f, w * zk * f], axis=0)   # S0, S1, S2, F0, F1
    M = np.concatenate([np.zeros_like(mom[:, ..., :1, :]), np.cumsum(mom, axis=-2)], axis=-2)
    nlv = Zc.shape[-2]

    def nbelow(h):
        """Number of levels strictly below height h (m), per column."""
        return np.sum(Zc < np.asarray(h, float)[..., None, :], axis=-2)

    # index arrays to pick row idx of M for every (time, column) at once
    grid = np.indices(sw.shape)

    def at(idx):
        """The five running sums at row idx (..., ncol) -> (5, ..., ncol)."""
        return M[(slice(None),) + tuple(grid[:-1]) + (idx, grid[-1])]

    def tridiag_solve(d, e, r):
        """Solve the symmetric tridiagonal systems (diagonal d, off-diagonal e) for r, elementwise."""
        n = d.shape[-1]
        c = np.zeros_like(e)
        y = np.zeros_like(r)
        den = d[..., 0]
        c[..., 0] = e[..., 0] / den
        y[..., 0] = r[..., 0] / den
        for i in range(1, n):
            den = d[..., i] - e[..., i - 1] * c[..., i - 1]
            if i < n - 1:
                c[..., i] = e[..., i] / den
            y[..., i] = (r[..., i] - e[..., i - 1] * y[..., i - 1]) / den
        x = np.zeros_like(r)
        x[..., -1] = y[..., -1]
        for i in range(n - 2, -1, -1):
            x[..., i] = y[..., i] - c[..., i] * x[..., i + 1]
        return x

    G_bot = at(np.zeros(sw.shape, int))                  # levels clamped to zbot sit at zbot
    G_top = at(np.full(sw.shape, nlv))                   # levels above the top carry no weight

    def evaluate(interior, G_interior=None):
        """
        interior: list of n_nodes node heights (scalars or (..., ncol) arrays), m.
        G_interior: their running sums, if already known.
        Fits the node values for every column at once from the running sums.
        Returns cost, values (..., ncol, m) and node heights (..., ncol, m).
        """
        nodes = [np.full(sw.shape, zbot)] + [np.broadcast_to(np.asarray(c, float), sw.shape) for c in interior] + [ztop]
        Zn = np.stack(nodes, axis=-1)
        ok = np.all(np.diff(Zn, axis=-1) >= min_seg - 1e-6, axis=-1) & (sw > 0)
        if G_interior is None:
            G_interior = [at(nbelow(c)) for c in nodes[1:-1]]
        G = [G_bot] + list(G_interior) + [G_top]
        d = np.zeros(sw.shape + (m,))
        e = np.zeros(sw.shape + (m - 1,))
        bv = np.zeros(sw.shape + (m,))
        for j in range(m - 1):                           # segment between node j and node j+1
            S0, S1, S2, F0, F1 = G[j + 1] - G[j]
            a_, b_ = nodes[j] / 1000.0, nodes[j + 1] / 1000.0
            L2 = np.where(ok, (b_ - a_) ** 2, 1.0)
            L = np.sqrt(L2)
            d[..., j] += (b_ * b_ * S0 - 2 * b_ * S1 + S2) / L2
            d[..., j + 1] += (S2 - 2 * a_ * S1 + a_ * a_ * S0) / L2
            e[..., j] = (-S2 + (a_ + b_) * S1 - a_ * b_ * S0) / L2
            bv[..., j] += (b_ * F0 - F1) / L
            bv[..., j + 1] += (F1 - a_ * F0) / L
        d = d + (1e-12 * d.sum(axis=-1) + 1e-30)[..., None]
        with np.errstate(invalid="ignore", divide="ignore"):
            x = tridiag_solve(d, e, bv)                  # values at the nodes
        cost = np.where(ok & np.all(np.isfinite(x), axis=-1), swf2 - np.sum(bv * x, axis=-1), np.inf)
        return cost, x, Zn

    best = np.full(sw.shape, np.inf)
    bestx = np.full(sw.shape + (m,), np.nan)
    bestz = np.full(sw.shape + (m,), np.nan)

    def keep_better(cost, x, Zn):
        nonlocal best, bestx, bestz
        better = cost < best
        best = np.where(better, cost, best)
        bestx = np.where(better[..., None], x, bestx)
        bestz = np.where(better[..., None], Zn, bestz)

    # pass 1: the same candidate grid for every column
    gc = {ci: at(nbelow(np.full(sw.shape, ci))) for ci in cand}
    for c in combos:
        if not (c[-1] <= ztop - min_seg).any():
            continue
        keep_better(*evaluate(list(c), [gc[ci] for ci in c]))

    # pass 2: refine each column's nodes on a finer grid around its own best
    if refine > 0:
        start = bestz[..., 1:-1].copy()
        offs = np.linspace(-knot_step, knot_step, 2 * refine + 1)
        for o in product(offs, repeat=n_nodes):
            if not any(o):
                continue
            keep_better(*evaluate([start[..., j] + o[j] for j in range(n_nodes)]))

    found = np.isfinite(best)
    with np.errstate(invalid="ignore", divide="ignore"):
        R2 = np.where(found, 1.0 - best / sst, np.nan)
        slope = np.diff(bestx, axis=-1) / np.diff(bestz, axis=-1)   # (..., ncol, m-1)

    def steepest(sign):
        dn = sign * np.diff(bestx, axis=-1)
        s = np.where(np.isfinite(slope) & (dn > 0), dn, -np.inf)
        k = np.argmax(s, axis=-1)
        has = np.isfinite(np.max(s, axis=-1)) & found
        g = lambda a, off: np.take_along_axis(a, (k + off)[..., None], axis=-1)[..., 0]
        zb_, zt_ = g(bestz, 0), g(bestz, 1)
        d = sign * (g(bestx, 1) - g(bestx, 0))
        return (np.where(has, zb_, np.nan), np.where(has, zt_, np.nan), np.where(has, d, np.nan))

    dzb, dzt, drop = steepest(-1.0)
    rzb, rzt, rise = steepest(+1.0)

    nd = ("time", "node", "ncol")
    d2 = ("time", "ncol")
    mv = lambda a: np.moveaxis(a, -1, -2)                 # (..., ncol, node) -> (..., node, ncol)
    PL = xr.Dataset(
        {"NODE_Z": (nd, mv(np.where(found[..., None], bestz, np.nan))),
         "NODE_N2": (nd, mv(np.where(found[..., None], bestx, np.nan))),
         "R2": (d2, R2),
         "Z_DROP_BOT": (d2, dzb), "Z_DROP_TOP": (d2, dzt), "DROP": (d2, drop),
         "Z_RISE_BOT": (d2, rzb), "Z_RISE_TOP": (d2, rzt), "RISE": (d2, rise),
         "ZBOT": (d2, np.full(R2.shape, float(zbot))), "ZTOP": (d2, ztop), "ZTROP": (d2, ztrop)},
        attrs=dict(n_nodes=n_nodes, zbot=zbot, zcap=zcap, trop_margin=trop_margin,
                   use_tropopause=int(use_tropopause), knot_step=knot_step, min_seg=min_seg,
                   n_combos=len(combos)))
    for v, u in dict(NODE_Z="m above ground", NODE_N2="s-2", DROP="s-2", RISE="s-2",
                     Z_DROP_BOT="m above ground", Z_DROP_TOP="m above ground",
                     Z_RISE_BOT="m above ground", Z_RISE_TOP="m above ground",
                     ZTOP="m above ground", ZTROP="m above ground").items():
        PL[v].attrs["units"] = u
    if "time" in P.coords:
        PL = PL.assign_coords(time=P["time"].values)
    for v in ("lat", "lon"):
        if v in P:
            PL[v] = P[v]
    return PL


def plot_polyline(P, PL, icol, itime=0, T2=None, ztop_plot=12000.0, ax=None):
    """
    N^2 profile of one column with the fitted polyline (nodes marked), the
    largest-drop segment highlighted, the fit range shaded, and the tropopause. Pass T2
    (from hydraulic_twolayer.two_layer_lid) to overlay the two-layer step for comparison.
    """
    import matplotlib.pyplot as plt
    z = P["ZM"].values[itime, :, icol] / 1e3
    n2 = P["N2"].values[itime, :, icol] * 1e4
    s = PL.isel(time=itime, ncol=icol)
    nz, nv = s["NODE_Z"].values / 1e3, s["NODE_N2"].values * 1e4
    zb, zt, ztr = (float(s[v]) / 1e3 for v in ("ZBOT", "ZTOP", "ZTROP"))
    if ax is None:
        _, ax = plt.subplots(figsize=(4.2, 6))
    ax.axhspan(0, zb, color="0.92", zorder=0)
    ax.axhspan(zt, ztop_plot / 1e3, color="0.92", zorder=0)
    ax.plot(n2, z, "k.-", ms=3, lw=1, label="N$^2$")
    if np.all(np.isfinite(nz)):
        ax.plot(nv, nz, "-o", color="tab:purple", lw=2.2, ms=5, label=f"polyline ({PL.attrs['n_nodes']} nodes)")
        if np.isfinite(float(s["Z_DROP_BOT"])):
            k = int(np.argmin(np.abs(nz - float(s["Z_DROP_BOT"]) / 1e3)))
            ax.plot(nv[k:k + 2], nz[k:k + 2], color="tab:red", lw=3.5, alpha=0.6,
                    label=f"largest drop {float(s['Z_DROP_BOT']):,.0f}–{float(s['Z_DROP_TOP']):,.0f} m")
    if T2 is not None:
        t = T2.isel(time=itime, ncol=icol)
        H = float(t["H"]) / 1e3
        if np.isfinite(H):
            ax.plot([float(t["N2L"]) * 1e4] * 2, [zb, H], color="tab:orange", lw=1.5, ls="--")
            ax.plot([float(t["N2U"]) * 1e4] * 2, [H, float(t["ZTOP"]) / 1e3], color="tab:orange",
                    lw=1.5, ls="--", label=f"two-layer step, H = {H * 1e3:,.0f} m")
    if np.isfinite(ztr):
        ax.axhline(ztr, color="tab:blue", lw=0.8, ls="--", label=f"tropopause {ztr * 1e3:,.0f} m")
    ax.set_ylim(0, ztop_plot / 1e3)
    ax.set_xlabel("N$^2$ (10$^{-4}$ s$^{-2}$)")
    ax.set_ylabel("height above ground (km)")
    ax.set_title(f"col {icol}: R$^2$ = {float(s['R2']):.2f}", fontsize=9)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7, loc="upper left")
    return ax