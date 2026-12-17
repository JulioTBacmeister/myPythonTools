"""
frx_revised.py -- recompute the ridge inverse-Froude number FRX from a layer
centred on the RIDGE TOP, instead of the ground-to-ridge-top "source layer"
that gw_rdg.F90 uses.

Background. In gw_rdg.F90 (lines ~495-580) the source layer runs from the
ground up to the model level holding hdsp = MXDIS, and

    nsrc   = dp-weighted mean of N  over that layer
    ubmsrc = dp-weighted mean of UBM_RDG over the same layer, then abs(), then
             floored at 0.01 m/s
    FRX    = MXDIS * nsrc / ubmsrc / Fr_c                     (line 642)

That layer is a deep low-level slab: it blends the boundary layer into the mean
and so reports an N and a U that the crest does not actually feel. Where the
shear is strong the two differ a lot -- in the Sangre de Cristo at 2021-12-30
18Z the source-layer wind is ~10 m/s while the mean up to 2.5 km is ~18 m/s.

This module forms the same ratio over an arbitrary window

    [ z_anchor - range_down , z_anchor + range_up ]       (metres above ground)

with z_anchor = anchor_frac * MXDIS + anchor_offset by default, so that

    range_down = 'ground', range_up = 0      reproduces the original definition
    range_up = range_down = 0                gives the point value at ridge top
    range_up = range_down = 500              averages +/- 500 m about ridge top

Weights are the part of each model layer that falls inside the window, times
either its thickness (weight='dz') or its pressure depth (weight='dp', which is
what the Fortran uses). Layer bounds come from ZI when it is supplied, else from
the half-way points between mid-levels.

Usage, from HydraulicAnalog.ipynb:

    import frx_revised as fx
    R = fx.revised_frx(P, mxdis, range_up=500., range_down=500.,
                       zi=ZI, pint=PINT, weight='dp')
    FRX_NEW = R['FRX_NEW'].values[0]            # (nrdg, ncol)

P is the Dataset from hydraulic_lids.hydraulic_profiles: it must carry ZM, N2
and U (= UBM_RDG), levels ordered bottom -> top.
"""
from __future__ import annotations

import numpy as np
import xarray as xr

__all__ = ["revised_frx", "layer_bounds", "window_weights"]


def layer_bounds(zm, zi=None):
    """
    Bottom and top of each model layer, (..., level, ncol), levels bottom -> top.

    zi : interface heights (..., level+1, ncol), bottom -> top, if available --
         then the bounds are exact. Otherwise the half-way points between
         mid-levels are used, with the ground at 0 for the lowest layer.
    """
    zm = np.asarray(zm, float)
    if zi is not None:
        zi = np.asarray(zi, float)
        if zi.shape[-2] != zm.shape[-2] + 1:
            raise ValueError(f"zi must have level+1 = {zm.shape[-2]+1} levels, got {zi.shape[-2]}")
        return zi[..., :-1, :], zi[..., 1:, :]
    zh = 0.5 * (zm[..., 1:, :] + zm[..., :-1, :])
    zb = np.concatenate([np.zeros_like(zm[..., :1, :]), zh], axis=-2)
    zt = np.concatenate([zh, zm[..., -1:, :] + (zm[..., -1:, :] - zh[..., -1:, :])], axis=-2)
    return zb, zt


def window_weights(zb, zt, zlo, zhi, depth=None, partial=True):
    """
    Weight of each layer inside the window [zlo, zhi].

    zb, zt : layer bottoms and tops,  (..., level, ncol)
    zlo,zhi: window bounds,           (..., ncol), broadcast over levels
    depth  : what a FULL layer is worth -- its dz (default) or its dp.
    partial: True  -- a layer cut by the window counts in proportion to the
                      part inside it (weight = overlap/dz * depth).
             False -- any layer the window touches counts in FULL. This is what
                      gw_rdg.F90 does: its source layer sums whole levels from
                      the ground up to and including the level holding MXDIS.
    """
    lo = np.asarray(zlo, float)[..., None, :]
    hi = np.asarray(zhi, float)[..., None, :]
    dz = zt - zb
    overlap = np.clip(np.minimum(zt, hi) - np.maximum(zb, lo), 0.0, None)
    if not partial:
        return (overlap > 0.0) * (dz if depth is None else depth)
    with np.errstate(invalid="ignore", divide="ignore"):
        frac = np.where(dz > 0, overlap / dz, 0.0)
    return frac * (dz if depth is None else depth)


def _as_ridge_field(a, nt, nr, nc, name):
    """Broadcast a scalar / (nrdg,ncol) / (ncol,nrdg) / (time,nrdg,ncol) input to (time,nrdg,ncol)."""
    if a is None:
        return None
    if np.isscalar(a):
        return np.full((nt, nr, nc), float(a))
    a = np.asarray(a, float)
    if a.shape == (nt, nr, nc):
        return a
    if a.shape == (nr, nc):
        return np.broadcast_to(a, (nt, nr, nc))
    if a.shape == (nc, nr):                       # (ncol, nrdg) as written in the request
        return np.broadcast_to(a.T, (nt, nr, nc))
    raise ValueError(f"{name}: expected scalar, (nrdg,ncol), (ncol,nrdg) or (time,nrdg,ncol); got {a.shape}")


def revised_frx(P, mxdis, range_up=0.0, range_down=0.0,
                anchor=None, anchor_frac=1.0, anchor_offset=0.0,
                zi=None, pint=None, weight="dz",
                n_average="N", clip_ground=True, clip_top=True,
                ubm_floor=0.01, fr_c=1.0, min_weight=1.0e-6, partial_layers=True):
    """
    Recompute FRX from a window centred on the ridge top.

    P           : profiles from hydraulic_lids.hydraulic_profiles, needing
                  ZM (time,level,ncol), N2 (time,level,ncol) and
                  U = UBM_RDG (time,nrdg,level,ncol), levels bottom -> top.
    mxdis       : ridge heights, m. (nrdg,ncol), (ncol,nrdg) or (time,nrdg,ncol).
    range_up    : how far ABOVE the anchor to average, m. Scalar or per-ridge
    range_down  : how far BELOW the anchor to average, m. Same shapes, or the
                  string 'ground' to run the window down to z = 0, which with
                  range_up = 0 reproduces the gw_rdg source layer.

    anchor      : window centre, m above ground. Default None = use MXDIS.
                  Give an array to anchor somewhere else (a lid height, say).
    anchor_frac : anchor is multiplied by this (0.5 = half ridge height).
    anchor_offset : ... and then this is added, m.

    zi          : interface heights (time,level+1,ncol) for exact layer bounds.
    pint        : interface pressures (time,level+1,ncol), needed for weight='dp'.
    weight      : 'dz' (thickness) or 'dp' (pressure depth, as in gw_rdg).
    n_average   : 'N'  -> mean of N          (what gw_rdg does)
                  'N2' -> sqrt(mean of N^2)  (energetically weighted)
    clip_ground : clip the window bottom at z = 0.
    clip_top    : clip the window top at the top of the column.
    ubm_floor   : |ubm| floored at this, m/s, as gw_rdg does with 0.01.
    partial_layers : True (default) weights a layer cut by the window by the
                  fraction inside it. False counts any touched layer in full,
                  which is what gw_rdg does; with range_down='ground',
                  range_up=0, weight='dp' that reproduces NSRC_RDG / UBMSRC_RDG.
    fr_c        : FRX = MXDIS * N / |ubm| / fr_c. gw_rdg runs with Fr_c = 1.

    A window of zero thickness (range_up = range_down = 0) is not averaged at
    all: N and ubm are interpolated linearly in z to the anchor height.

    Returns an xarray Dataset, every field (time, nrdg, ncol):
        FRX_NEW, NSRC_NEW, UBMSRC_NEW (signed mean before abs/floor: UBM_MEAN),
        ZANCHOR, ZLO, ZHI, WSUM (total weight used), NLEV (levels touched)
    """
    if weight not in ("dz", "dp"):
        raise ValueError("weight must be 'dz' or 'dp'")
    if n_average not in ("N", "N2"):
        raise ValueError("n_average must be 'N' or 'N2'")
    if weight == "dp" and pint is None:
        raise ValueError("weight='dp' needs pint (interface pressures)")

    Z = np.asarray(P["ZM"].values, float)                 # (t, lev, ncol)
    N2 = np.asarray(P["N2"].values, float)
    U = P["U"]                                            # (t, nrdg, lev, ncol)
    nt, nr, nlev, nc = U.shape

    mx = _as_ridge_field(mxdis, nt, nr, nc, "mxdis")
    anc = mx if anchor is None else _as_ridge_field(anchor, nt, nr, nc, "anchor")
    zanc = anchor_frac * anc + anchor_offset

    to_ground = isinstance(range_down, str) and range_down.lower() == "ground"
    rup = _as_ridge_field(range_up, nt, nr, nc, "range_up")
    rdn = None if to_ground else _as_ridge_field(range_down, nt, nr, nc, "range_down")

    zb, zt = layer_bounds(Z, zi)                          # (t, lev, ncol)
    dep = None
    if weight == "dp":
        pi = np.asarray(pint, float)
        # ZI and PINT must run the same way; P is bottom -> top, so |dp| is used
        dep = np.abs(pi[:, 1:, :] - pi[:, :-1, :])
    ztop_col = zt[:, -1, :]

    Nprof = np.sqrt(np.clip(N2, 0.0, None))               # (t, lev, ncol)
    shp = (nt, nr, nc)
    NB = np.full(shp, np.nan); UB = np.full(shp, np.nan)
    WS = np.zeros(shp); NL = np.zeros(shp)
    ZLO = np.full(shp, np.nan); ZHI = np.full(shp, np.nan)

    point = (not to_ground) and np.all(rup == 0.0) and np.all(rdn == 0.0)

    for j in range(nr):                                   # loop keeps memory to (t, lev, ncol)
        Uj = np.asarray(U[:, j].values, float)
        za = zanc[:, j]
        zlo = np.zeros_like(za) if to_ground else za - rdn[:, j]
        zhi = za + rup[:, j]
        if clip_ground:
            zlo = np.maximum(zlo, 0.0)
        if clip_top:
            zhi = np.minimum(zhi, ztop_col)
        zhi = np.maximum(zhi, zlo)
        ZLO[:, j], ZHI[:, j] = zlo, zhi

        if point:
            # linear interpolation in z to the anchor, column by column
            nb = np.full((nt, nc), np.nan); ub = np.full((nt, nc), np.nan)
            for t in range(nt):
                for i in range(nc):
                    if not np.isfinite(za[t, i]):
                        continue
                    nb[t, i] = np.interp(za[t, i], Z[t, :, i], Nprof[t, :, i])
                    ub[t, i] = np.interp(za[t, i], Z[t, :, i], Uj[t, :, i])
            NB[:, j], UB[:, j] = nb, ub
            WS[:, j] = 1.0; NL[:, j] = 1.0
        else:
            w = window_weights(zb, zt, zlo, zhi, depth=dep, partial=partial_layers)
            w = np.where(np.isfinite(Uj) & np.isfinite(Nprof), w, 0.0)
            wsum = w.sum(axis=-2)
            with np.errstate(invalid="ignore", divide="ignore"):
                if n_average == "N":
                    nb = (w * Nprof).sum(axis=-2) / wsum
                else:
                    nb = np.sqrt(np.clip((w * N2).sum(axis=-2) / wsum, 0.0, None))
                ub = (w * Uj).sum(axis=-2) / wsum
            ok = wsum > min_weight
            NB[:, j] = np.where(ok, nb, np.nan)
            UB[:, j] = np.where(ok, ub, np.nan)
            WS[:, j] = wsum
            NL[:, j] = (w > 0).sum(axis=-2)

    ubm = np.maximum(np.abs(UB), ubm_floor)
    ubm = np.where(np.isfinite(UB), ubm, np.nan)
    with np.errstate(invalid="ignore", divide="ignore"):
        frx = mx * NB / ubm / fr_c
    frx = np.where(mx > 0, frx, np.nan)

    d = ("time", "nrdg", "ncol")
    R = xr.Dataset(
        {"FRX_NEW": (d, frx.astype(np.float32)),
         "NSRC_NEW": (d, NB.astype(np.float32)),
         "UBMSRC_NEW": (d, ubm.astype(np.float32)),
         "UBM_MEAN": (d, UB.astype(np.float32)),
         "MXDIS": (d, np.asarray(mx, np.float32)),
         "ZANCHOR": (d, zanc.astype(np.float32)),
         "ZLO": (d, ZLO.astype(np.float32)), "ZHI": (d, ZHI.astype(np.float32)),
         "WSUM": (d, WS.astype(np.float32)), "NLEV": (d, NL.astype(np.float32))},
        attrs=dict(range_up=str(range_up), range_down=str(range_down),
                   anchor_frac=anchor_frac, anchor_offset=anchor_offset,
                   weight=weight, n_average=n_average, fr_c=fr_c,
                   partial_layers=int(partial_layers),
                   ubm_floor=ubm_floor, point_value=int(point),
                   note="FRX_NEW = MXDIS * NSRC_NEW / UBMSRC_NEW / fr_c"))
    for v, u in dict(FRX_NEW="1", NSRC_NEW="s-1", UBMSRC_NEW="m s-1", UBM_MEAN="m s-1",
                     MXDIS="m", ZANCHOR="m above ground", ZLO="m above ground",
                     ZHI="m above ground").items():
        R[v].attrs["units"] = u
    if "time" in P.coords:
        R = R.assign_coords(time=P["time"].values)
    for v in ("lat", "lon"):
        if v in P:
            R[v] = P[v]
    return R


def dsw_enhancement(frx, fr_c=1.0, x0=1.0, x1=3.0, beta_max=1.0, anixy=None,
                    exponent=2.0, floor=1.0):
    """
    Quadratic DSW enhancement factor on the SURFACE STRESS, as a function of

        x = frx / fr_c

    The shape is the normalised parabola that is 0 at both ends of the window
    and 1 at its midpoint:

        amp(x) = [ (x - x0) * (x1 - x) / (0.25 * (x1 - x0)**2) ] ** (exponent/2)
        E(x)   = floor + beta_max * anixy * amp(x)      for x0 < x < x1
        E(x)   = floor                                  otherwise

    exponent = 2 gives the plain parabola (the same shape gw_rdg's divstream
    branch uses for `dswamp`); raise it to sharpen the peak, lower it to
    broaden. anixy=None means 1 (no anisotropy weighting).

    Returns E, the factor multiplying taudsw. For the WIND use
    dsw_wind_factor(), since uprm ~ sqrt(taudsw).
    """
    x = np.asarray(frx, float) / fr_c
    span = 0.25 * (x1 - x0) ** 2
    with np.errstate(invalid="ignore"):
        q = (x - x0) * (x1 - x) / span
    q = np.where(np.isfinite(q), np.clip(q, 0.0, None), 0.0)
    amp = q ** (exponent / 2.0)
    amp = np.where((x > x0) & (x < x1), amp, 0.0)
    a = 1.0 if anixy is None else np.asarray(anixy, float)
    E = floor + beta_max * a * amp
    return np.where(np.isfinite(x), E, np.nan)


def dsw_wind_factor(frx, **kw):
    """sqrt of dsw_enhancement -- the factor on uprm, since uprm ~ sqrt(taudsw)."""
    return np.sqrt(dsw_enhancement(frx, **kw))
