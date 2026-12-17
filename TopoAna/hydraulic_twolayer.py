"""
hydraulic_twolayer.py -- find a hydraulic "lid" by fitting the N^2 profile with
two constant layers: strongly stable below, less stable above.

Meant for a smooth stratification structure, where the derivative-based JUMP
searches in hydraulic_lids either never reach their threshold or trip on a single
noisy level. The fit uses the whole profile between a bottom and a top:

    N^2(z) ~ N2L   for zbot <= z < H
             N2U   for H <= z <= ztop

For a trial H the best N2L and N2U are the thickness-weighted means of N^2 below
and above it, so the only real unknown is H. Every level boundary is tried, and
the H with the smallest weighted squared misfit wins, subject to:
    - sense='down' (default): N2L > N2U, stable below and less stable above
      sense='up'              : N2L < N2U, weakly stable below and more stable above,
                                e.g. a mixed layer under a capping inversion
    - each layer at least min_layer metres deep and min_levels levels thick
A step function always finds a best H, even in a uniform profile, so whether
there IS a lid is decided afterwards by the contrast (the larger of NL, NU over the
smaller) >= min_ratio. The two senses are separate fits, since they mean different
things and can both be present in one column.

The search range, in metres above ground:
    bottom  zbot (default 300 m), to keep boundary-layer values out of the lower mean
    top     min(zcap, tropopause - trop_margin), per column. The tropopause is the
            biggest step in N^2 in the profile; if the range reached it, it would
            dominate the fit. It is found with the WMO lapse-rate rule.

For sense='down', two wave speeds are returned, for two candidate reduced gravities:
    C_L = NL * H                   g' = N2L * H          (all of the lower layer's
                                                           stratification; as now)
    C_X = sqrt(N2L - N2U) * H      g' = (N2L - N2U) * H  (only its EXCESS over the
                                                           air above; heuristic)
For sense='up' they are NaN: the free surface is then made by the inversion ABOVE H,
and its reduced gravity needs the inversion's thickness (g' = g * dtheta / theta across
it), which a two-piece fit cannot give. A three-piece fit (below / inversion / above)
would.

Usage, with the profiles from hydraulic_lids.hydraulic_profiles (levels bottom -> top):

    from hydraulic_twolayer import two_layer_lid, plot_two_layer
    T2 = two_layer_lid(P)                       # sense='down'; zbot=300, zcap=8000, ...
    T2u = two_layer_lid(P, sense='up')          # the opposite sense, separately
    T2['H_LID']                                 # (time, ncol), NaN where no lid
    lidH = T2['H_LID'].values                   # can be passed to hydraulic_froude(..., lid=lidH)
    plot_two_layer(P, T2, icol=32212)

Only P['ZM'], P['T'] and P['N2'] are used (dims time, level, ncol).
"""
from __future__ import annotations

import numpy as np
import xarray as xr

__all__ = ["tropopause_height", "two_layer_lid", "plot_two_layer"]


def _slabs(z):
    """Bottom and top of the slab each mid-level stands for (half-way to its neighbours; ground at 0)."""
    zh = 0.5 * (z[..., 1:, :] + z[..., :-1, :])
    zb = np.concatenate([np.zeros_like(z[..., :1, :]), zh], axis=-2)
    zt = np.concatenate([zh, z[..., -1:, :] + (z[..., -1:, :] - zh[..., -1:, :])], axis=-2)
    return zb, zt


def tropopause_height(T, z, zstart=3000.0, lapse=2.0e-3, depth=2000.0):
    """
    WMO lapse-rate tropopause: the lowest level, at or above zstart (m above
    ground), where the lapse rate is <= 2 K/km and the average lapse rate from
    there to every level within the next 2 km also stays <= 2 K/km.

    T, z : (..., level, ncol), levels bottom -> top.
    Returns the height (m above ground), NaN where none is found.
    """
    T = np.asarray(T, float); z = np.asarray(z, float)
    nlev = T.shape[-2]
    found = np.zeros(T.shape[:-2] + T.shape[-1:], bool)
    ztrop = np.full(found.shape, np.nan)
    for k in range(nlev - 1):
        zk, Tk = z[..., k, :], T[..., k, :]
        ok = (zk >= zstart) & ~found
        if not ok.any():
            continue
        # lapse rate of the layer just above level k
        ok &= (Tk - T[..., k + 1, :]) / (z[..., k + 1, :] - zk) <= lapse
        # average lapse rate to every level within the next `depth` metres
        for j in range(k + 1, nlev):
            dz = z[..., j, :] - zk
            within = dz <= depth
            if not within.any():
                break
            ok &= ~within | ((Tk - T[..., j, :]) / dz <= lapse)
        ztrop = np.where(ok, zk, ztrop)
        found |= ok
    return ztrop


def two_layer_lid(P, sense="down", zbot=300.0, zcap=8000.0, trop_margin=1000.0, use_tropopause=True,
                  min_layer=500.0, min_levels=3, min_ratio=1.3, nu_floor=1.0e-3):
    """
    Two-layer fit of N^2 for every column and time in P.

    sense       : 'down' = stable below, less stable above (N2L > N2U)
                  'up'   = less stable below, more stable above (N2L < N2U)
    zbot        : bottom of the fit, m above ground
    zcap        : the top is never above this, m above ground
    trop_margin : the top is at least this far below the tropopause, m
    use_tropopause : False = top is simply zcap
    min_layer   : each layer at least this deep, m
    min_levels  : each layer at least this many model levels
    min_ratio   : a lid needs the contrast >= this: NL/NU for 'down', NU/NL for 'up'
                  (the denominator floored at nu_floor, s^-1)

    Returns an xarray Dataset, every field (time, ncol):
        H       best interface height, m above ground (NaN if no valid split)
        H_LID   H where the contrast test passes, else NaN
        N2L,N2U mean N^2 below / above H, s^-2;  NL, NU their square roots (s^-1)
        RATIO   NL / max(NU, nu_floor) for 'down';  NU / max(NL, nu_floor) for 'up'
        R2      fraction of the N^2 variance in the range explained by the step (0..1)
        C_L     NL * H                 m/s   ('down' only; NaN for 'up')
        C_X     sqrt(N2L - N2U) * H    m/s   ('down' only; NaN for 'up')
        ZBOT, ZTOP, ZTROP   the range used and the tropopause found (m above ground)
    """
    if sense not in ("down", "up"):
        raise ValueError("sense must be 'down' or 'up'")
    Z = np.asarray(P["ZM"].values, float)
    N2 = np.asarray(P["N2"].values, float)
    Tk = np.asarray(P["T"].values, float)

    ztrop = tropopause_height(Tk, Z) if use_tropopause else np.full(Z[..., 0, :].shape, np.nan)
    ztop = np.full(ztrop.shape, float(zcap))
    if use_tropopause:
        ztop = np.where(np.isfinite(ztrop), np.minimum(zcap, ztrop - trop_margin), zcap)

    # thickness of each level's slab that lies inside [zbot, ztop]
    zb, zt = _slabs(Z)
    w = np.clip(np.minimum(zt, ztop[..., None, :]) - np.maximum(zb, zbot), 0.0, None)
    w = np.where(np.isfinite(N2), w, 0.0)
    f = np.where(w > 0, N2, 0.0)
    inr = (w > 0).astype(float)

    # running sums from the bottom: everything at or below level i
    c0, c1, c2, cn = (np.cumsum(a, axis=-2) for a in (w, w * f, w * f * f, inr))
    t0, t1, t2, tn = (a[..., -1:, :] for a in (c0, c1, c2, cn))
    a0, a1, a2, an = t0 - c0, t1 - c1, t2 - c2, tn - cn          # everything above level i

    with np.errstate(invalid="ignore", divide="ignore"):
        mL, mU = c1 / c0, a1 / a0
        cost = (c2 - c1 * mL) + (a2 - a1 * mU)                  # weighted squared misfit
    valid = ((c0 >= min_layer) & (a0 >= min_layer) & (cn >= min_levels) & (an >= min_levels)
             & (w > 0) & ((mL > mU) if sense == "down" else (mL < mU)))
    cost = np.where(valid, cost, np.inf)

    k = np.argmin(cost, axis=-2)
    take = lambda a: np.take_along_axis(a, k[..., None, :], axis=-2)[..., 0, :]
    any_ok = np.isfinite(take(cost))

    H = np.where(any_ok, zbot + take(c0), np.nan)
    N2L = np.where(any_ok, take(mL), np.nan)
    N2U = np.where(any_ok, take(mU), np.nan)
    NL = np.sqrt(np.clip(N2L, 0, None))
    NU = np.sqrt(np.clip(N2U, 0, None))
    RATIO = NL / np.maximum(NU, nu_floor) if sense == "down" else NU / np.maximum(NL, nu_floor)
    with np.errstate(invalid="ignore", divide="ignore"):
        sst = t2[..., 0, :] - t1[..., 0, :] ** 2 / t0[..., 0, :]
        R2 = np.where(any_ok, 1.0 - take(cost) / sst, np.nan)
    if sense == "down":
        C_L = NL * H
        C_X = np.sqrt(np.clip(N2L - N2U, 0, None)) * H
    else:
        C_L = C_X = np.full(H.shape, np.nan)
    lid = any_ok & (RATIO >= min_ratio)

    d = ("time", "ncol")
    T2 = xr.Dataset(
        {"H": (d, H), "H_LID": (d, np.where(lid, H, np.nan)),
         "N2L": (d, N2L), "N2U": (d, N2U), "NL": (d, NL), "NU": (d, NU),
         "RATIO": (d, RATIO), "R2": (d, R2), "C_L": (d, C_L), "C_X": (d, C_X),
         "ZBOT": (d, np.full(H.shape, float(zbot))), "ZTOP": (d, ztop), "ZTROP": (d, ztrop)},
        attrs=dict(sense=sense, zbot=zbot, zcap=zcap, trop_margin=trop_margin, use_tropopause=int(use_tropopause),
                   min_layer=min_layer, min_levels=min_levels, min_ratio=min_ratio))
    for v, u in dict(H="m above ground", H_LID="m above ground", N2L="s-2", N2U="s-2", NL="s-1",
                     NU="s-1", C_L="m s-1", C_X="m s-1", ZTOP="m above ground",
                     ZTROP="m above ground").items():
        T2[v].attrs["units"] = u
    if "time" in P.coords:
        T2 = T2.assign_coords(time=P["time"].values)
    for v in ("lat", "lon"):
        if v in P:
            T2[v] = P[v]
    return T2


def plot_two_layer(P, T2, icol, itime=0, ztop_plot=12000.0, ax=None):
    """N^2 profile of one column with the fitted step, the fit range and the tropopause."""
    import matplotlib.pyplot as plt
    z = P["ZM"].values[itime, :, icol] / 1e3
    n2 = P["N2"].values[itime, :, icol] * 1e4
    s = T2.isel(time=itime, ncol=icol)
    H, zb, zt, ztr = (float(s[v]) / 1e3 for v in ("H", "ZBOT", "ZTOP", "ZTROP"))
    if ax is None:
        _, ax = plt.subplots(figsize=(4.2, 6))
    ax.axhspan(0, zb, color="0.92", zorder=0)
    ax.axhspan(zt, ztop_plot / 1e3, color="0.92", zorder=0)
    ax.plot(n2, z, "k.-", ms=3, lw=1, label="N$^2$")
    if np.isfinite(H):
        lid = np.isfinite(float(s["H_LID"]))
        col = "tab:red" if lid else "0.5"
        ax.plot([float(s["N2L"]) * 1e4] * 2, [zb, H], color=col, lw=2.5)
        ax.plot([float(s["N2U"]) * 1e4] * 2, [H, zt], color=col, lw=2.5)
        ax.plot([float(s["N2L"]) * 1e4, float(s["N2U"]) * 1e4], [H, H], color=col, lw=1, ls=":")
        ax.axhline(H, color=col, lw=0.8, label=f"H = {H * 1e3:,.0f} m" + ("" if lid else " (no lid)"))
    if np.isfinite(ztr):
        ax.axhline(ztr, color="tab:blue", lw=0.8, ls="--", label=f"tropopause {ztr * 1e3:,.0f} m")
    ax.set_ylim(0, ztop_plot / 1e3)
    ax.set_xlabel("N$^2$ (10$^{-4}$ s$^{-2}$)")
    ax.set_ylabel("height above ground (km)")
    ax.set_title(f"col {icol} ({T2.attrs['sense']}): contrast = {float(s['RATIO']):.2f}, R$^2$ = {float(s['R2']):.2f}", fontsize=9)
    ax.grid(alpha=0.3)
    ax.legend(fontsize=7.5, loc="upper left")
    return ax