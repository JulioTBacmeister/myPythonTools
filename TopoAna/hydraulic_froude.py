"""
hydraulic_froude.py -- per-ridge hydraulic criticality, using one of the "lids"
found by hydraulic_lids.find_lids as the top of a single shallow-water layer.

For each column, ridge and time:

    H     = height of the chosen lid above ground                       (m)
    Nbar  = depth-weighted mean of N over 0..H,  N = sqrt(max(N^2, 0))   (s-1)
    g'    = Nbar^2 * H        reduced gravity of a layer whose stratification
                              is spread evenly through it                (m s-2)
    c     = c_fac * sqrt(g' H) = c_fac * Nbar * H     long-wave speed    (m s-1)
    U0    = depth-weighted mean of UBM_RDG over 0..H                     (m s-1)
    F0    = U0 / c                                    upstream Froude number
    M     = h / H,   h = MXDIS_RDG                    obstacle height / layer depth

Shallow-water theory (Houghton & Kasahara 1968; Baines 1995) says the crest
becomes critical -- the flow goes from subcritical upstream to supercritical in
the lee, with a hydraulic jump further down -- when

    M >= Mc(F0) = 1 + F0^2/2 - 1.5 F0^(2/3)

Mc is zero at F0 = 1 and grows on either side. HCRIT = H * Mc(F0) is the lowest
ridge height that makes the transition, and CRIT = h / HCRIT says how far above
(> 1) or below (< 1) that the actual ridge is.

c_fac chooses how the layer's wave speed is defined (default 1, as asked):
    1        c = Nbar H         all of the layer's stratification treated as one
                                sharp step at its top ("inversion" definition)
    1/sqrt2  c = Nbar H / 1.41  close to the layer-mean definition used in the
                                Laramie notes, g' = g (theta_top - theta_mean)/theta_mean,
                                which for uniform N is Nbar^2 H / 2
    1/pi     c = Nbar H / 3.14  first internal mode under a rigid lid

REGIME (int8):
    0  no lid found, or no ridge
    1  subcritical, no transition      F0 < 1 and M < Mc
    2  supercritical, no transition    F0 > 1 and M < Mc  (layer thickens over the crest)
    3  transition                      M >= Mc and M < 1  (critical crest, lee jet, jump)
    4  ridge reaches the lid           M >= 1  (the single-layer picture breaks down)

    from hydraulic_lids import hydraulic_profiles, find_lids
    from hydraulic_froude import hydraulic_froude
    P = hydraulic_profiles(hfile, itime=0)
    L = find_lids(P, ...)
    Fr = hydraulic_froude(P, L, hfile, lid='JUMP_DOWN')     # or 'UCRIT', 'SCORER', ...
    Fr['F0'], Fr['M'], Fr['HCRIT'], Fr['REGIME']             # (time, nrdg, ncol)

The lid can also be given directly as an array of heights, (time, ncol) or
(time, nrdg, ncol), e.g. a combination of lids you have made yourself:
    lid = np.fmin(L['Z_JUMP_DOWN'].values[:, None], L['Z_UCRIT'].values)
"""
from __future__ import annotations

import numpy as np
import xarray as xr

__all__ = ["hydraulic_froude", "layer_mean", "crit_M"]


def crit_M(F):
    """Critical obstacle height over layer depth, Mc(F) = 1 + F^2/2 - 1.5 F^(2/3)."""
    F = np.abs(np.asarray(F, float))
    return 1.0 + 0.5 * F**2 - 1.5 * F**(2.0 / 3.0)


def layer_mean(f, z, H):
    """
    Depth-weighted mean of f over 0 <= z <= H.

    f : (..., level, ncol), levels ordered bottom -> top (as in hydraulic_profiles)
    z : mid-level heights above ground, broadcastable to f
    H : layer depth, broadcastable to f without the level axis, i.e. (..., ncol)

    Each mid-level stands for the slab between the half-way points to its
    neighbours (the lowest slab starts at the ground). A slab cut by H counts
    for the part below H. NaN where H is NaN or <= 0, or any value used is NaN.
    """
    f = np.asarray(f, float)
    z = np.broadcast_to(np.asarray(z, float), f.shape)
    H = np.asarray(H, float)[..., None, :]
    zh = 0.5 * (z[..., 1:, :] + z[..., :-1, :])                          # half-way heights
    zb = np.concatenate([np.zeros_like(z[..., :1, :]), zh], axis=-2)      # slab bottoms
    zt = np.concatenate([zh, z[..., -1:, :] + (z[..., -1:, :] - zh[..., -1:, :])], axis=-2)
    w = np.clip(np.minimum(zt, H) - zb, 0.0, None)                       # slab part below H
    used = w > 0
    bad = (used & ~np.isfinite(f)).any(axis=-2)
    with np.errstate(invalid="ignore", divide="ignore"):
        m = np.sum(np.where(used, f, 0.0) * w, axis=-2) / np.sum(w, axis=-2)
    return np.where(bad | ~(H[..., 0, :] > 0), np.nan, m)


def _mxdis(src, P):
    """MXDIS_RDG (time, nrdg, ncol) from the history file, at the times in P."""
    ds = xr.open_dataset(src) if isinstance(src, (str, bytes)) or hasattr(src, "__fspath__") else src
    if "MXDIS_RDG" not in ds:
        raise KeyError("MXDIS_RDG not in the history file (needs lrdg_diag_2d = .true.); "
                       "pass the ridge heights with mxdis= instead")
    mx = ds["MXDIS_RDG"]
    if "time" in mx.dims:
        if "time" in P.coords and "time" in ds.coords:
            mx = mx.sel(time=P["time"].values)
        elif mx.sizes["time"] != P.sizes["time"]:
            raise ValueError("cannot match the times in P to the history file; pass mxdis=")
    else:
        mx = mx.expand_dims(time=P.sizes["time"])
    return mx.transpose("time", "nrdg", "ncol").values.astype(float)


def hydraulic_froude(P, L, src=None, lid="JUMP_DOWN", c_fac=1.0, mxdis=None):
    """
    P     : profiles from hydraulic_lids.hydraulic_profiles (levels bottom -> top)
    L     : lids from hydraulic_lids.find_lids
    src   : the gw_driver.x history file (path or Dataset), to read MXDIS_RDG
    lid   : name of a lid in L ('JUMP_DOWN' uses L['Z_JUMP_DOWN']), or an array of
            heights above ground, (time, ncol) or (time, nrdg, ncol)
    c_fac : c = c_fac * Nbar * H (see the module notes); 1 by default
    mxdis : ridge heights (time, nrdg, ncol) in m, instead of reading them from src

    Returns an xarray Dataset, every field (time, nrdg, ncol):
        H, NBAR, GP, C, U0, F0, MXDIS, M, MC, HCRIT, CRIT, REGIME
    """
    Z = P["ZM"].values                                     # (time, level, ncol)
    N = np.sqrt(np.clip(P["N2"].values, 0.0, None))
    U = P["U"].values                                      # (time, nrdg, level, ncol)
    nt, nr, _, nc = U.shape

    if isinstance(lid, str):
        name = lid if lid.startswith("Z_") else f"Z_{lid}"
        if name not in L:
            have = [v[2:] for v in L.data_vars if v.startswith("Z_")]
            raise KeyError(f"{name} not in L; lids available: {have}")
        Hl, lidname = L[name].values, name[2:]
    else:
        Hl, lidname = np.asarray(lid, float), "user"
    Hl = Hl.astype(float)
    H = np.broadcast_to(Hl[:, None, :] if Hl.ndim == 2 else Hl, (nt, nr, nc))

    if mxdis is None:
        if src is None:
            raise ValueError("give src (the history file) or mxdis")
        mxdis = _mxdis(src, P)
    h = np.where(np.asarray(mxdis, float) > 0, mxdis, np.nan)

    # N is a column property: average it once per ridge's own H
    Nbar = layer_mean(np.broadcast_to(N[:, None], U.shape), Z[:, None], H)
    U0 = layer_mean(U, Z[:, None], H)

    GP = Nbar**2 * H
    C = c_fac * np.sqrt(GP * H)
    with np.errstate(invalid="ignore", divide="ignore"):
        F0 = U0 / C
        M = h / H
    MC = crit_M(F0)
    HCRIT = H * MC
    with np.errstate(invalid="ignore", divide="ignore"):
        CRIT = h / HCRIT

    ok = np.isfinite(F0) & np.isfinite(M) & (C > 0)
    REG = np.zeros(F0.shape, np.int8)
    REG[ok & (M < MC) & (F0 < 1)] = 1
    REG[ok & (M < MC) & (F0 >= 1)] = 2
    REG[ok & (M >= MC) & (M < 1)] = 3
    REG[ok & (M >= 1)] = 4

    d = ("time", "nrdg", "ncol")
    Fr = xr.Dataset(
        {"H": (d, H.astype(np.float32)), "NBAR": (d, Nbar.astype(np.float32)),
         "GP": (d, GP.astype(np.float32)), "C": (d, C.astype(np.float32)),
         "U0": (d, U0.astype(np.float32)), "F0": (d, F0.astype(np.float32)),
         "MXDIS": (d, h.astype(np.float32)), "M": (d, M.astype(np.float32)),
         "MC": (d, MC.astype(np.float32)), "HCRIT": (d, HCRIT.astype(np.float32)),
         "CRIT": (d, CRIT.astype(np.float32)), "REGIME": (d, REG)},
        attrs={"lid": lidname, "c_fac": c_fac,
               "regimes": "0 none, 1 subcritical, 2 supercritical, 3 transition, 4 ridge reaches lid"})
    units = {"H": "m", "NBAR": "s-1", "GP": "m s-2", "C": "m s-1", "U0": "m s-1",
             "F0": "1", "MXDIS": "m", "M": "1", "MC": "1", "HCRIT": "m", "CRIT": "1"}
    for k, u in units.items():
        Fr[k].attrs["units"] = u
    if "time" in P.coords:
        Fr = Fr.assign_coords(time=P["time"].values)
    for v in ("lat", "lon"):
        if v in P:
            Fr[v] = P[v]
    return Fr