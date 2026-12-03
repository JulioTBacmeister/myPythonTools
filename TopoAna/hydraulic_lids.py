"""
hydraulic_lids.py -- search GW_UnitTest output for structures that can act as the
"lid" of a hydraulic-analog layer over a ridge.

Four searches, each starting at the ground and moving up, each returning the
LOWEST height at which its condition is first met:

  1. UCRIT  : the on-ridge wind UBM_RDG falls below a threshold
              (a critical or near-critical level).            u_thresh, m/s
  2. JUMP_UP  : +d(N^2)/dz exceeds a threshold, i.e. N^2 RISES going up --
                a capping inversion above the layer.        jump_thresh_up, s^-2 per m
  3. JUMP_DOWN: -d(N^2)/dz exceeds a threshold, i.e. N^2 DROPS going up
                (stable air below, less stable above) -- the lee-wave trapping
                sense, consistent with the l^2 test.      jump_thresh_down, s^-2 per m
  4. SCORER : the Scorer parameter l^2 = N^2/U^2 - U''/U falls below zero
              (Boussinesq, k^2 ignored).                       threshold fixed at 0

Both jump senses are searched and reported; neither is privileged, because which
one matters is a physical question about the case rather than a setting. They can
be far apart: at Boulder col 31949 ridge 0 (thresh 2e-7, zmin 100 m) JUMP_DOWN is
131 m and JUMP_UP is 1208 m.

Two steps, so thresholds can be changed interactively without recomputing:

    from hydraulic_lids import hydraulic_profiles, find_lids, plot_column

    P = hydraulic_profiles('case.h.2021-12-30-64800.nc', itime=0)   # slow-ish, once
    L = find_lids(P, u_thresh=5.0, jump_thresh=2e-7,                # fast, repeat freely
                  zmin=100., zmax=8000., min_depth=200.)
    L['Z_UCRIT'], L['Z_JUMP_UP'], L['Z_JUMP_DOWN'], L['Z_SCORER']    # heights above ground, m
    plot_column(P, L, icol=32212, ir=0)                              # look at one column

What it reads from the gw_driver.x history file
------------------------------------------------
    T        (time, level, ncol)        temperature, K
    ZM       (time, level, ncol)        height above ground at mid-levels, m
    UBM_RDG  (time, nrdg, level, ncol)  on-ridge wind, m/s  (needs lrdg_diag_3d = .true.)
    MXDIS_RDG(time, nrdg, ncol)         optional; ridges with MXDIS <= 0 are set to NaN

UBM_RDG is the wind projected onto each ridge's cross-ridge direction, with its
sign chosen so it is POSITIVE in the source layer (gw_rdg_src). So "UBM_RDG below
a threshold" means the cross-ridge wind has weakened, or reversed, going up.

How the profiles are computed (all on the model mid-levels)
-----------------------------------------------------------
    N^2   = g/T * ( dT/dz + g/cp )                 [= g/T * (dry lapse rate - lapse rate)]
    dN2dz = d(N^2)/dz
    L2    = N^2/U^2 - (d^2U/dz^2)/U                with U = UBM_RDG, per ridge
Derivatives use three-point formulas that allow uneven level spacing (one-sided
at the bottom and top). L2 is set to NaN where |U| < u_floor, because it blows up
there; the UCRIT search is what catches those levels.

Where a condition is met between two levels, the height is interpolated linearly
between them. If the lowest level searched already meets it, that level's height
is returned and the AT_BOTTOM flag is set.

N^2 is a property of the column; UBM_RDG and L2 belong to each ridge. So Z_JUMP_UP
and Z_JUMP_DOWN are (time, ncol) and Z_UCRIT, Z_SCORER are (time, nrdg, ncol).
Z_JUMP is retained as a deprecated alias for whichever sense jump_sign selects.
"""
from __future__ import annotations

import numpy as np
import xarray as xr

__all__ = ["hydraulic_profiles", "find_lids", "first_crossing", "plot_column",
           "ddz", "d2dz2", "GRAV", "CPAIR"]

GRAV = 9.80616      # CAM gravit, m s-2
CPAIR = 1004.64     # CAM cpair, J kg-1 K-1


# ---------------------------------------------------------------------------
# derivatives on uneven levels; the level axis is axis=-2, ordered bottom -> top
# ---------------------------------------------------------------------------
def ddz(f, z):
    """d f / d z along axis -2. Three-point (uneven spacing) inside, one-sided at the ends."""
    f = np.asarray(f, float); z = np.asarray(z, float)
    z = np.broadcast_to(z, f.shape)
    out = np.empty_like(f)
    hm = z[..., 1:-1, :] - z[..., :-2, :]          # spacing to the level below
    hp = z[..., 2:, :] - z[..., 1:-1, :]           # spacing to the level above
    fm, f0, fp = f[..., :-2, :], f[..., 1:-1, :], f[..., 2:, :]
    out[..., 1:-1, :] = (hm**2 * fp - hp**2 * fm + (hp**2 - hm**2) * f0) / (hm * hp * (hm + hp))
    out[..., 0, :] = (f[..., 1, :] - f[..., 0, :]) / (z[..., 1, :] - z[..., 0, :])
    out[..., -1, :] = (f[..., -1, :] - f[..., -2, :]) / (z[..., -1, :] - z[..., -2, :])
    return out


def d2dz2(f, z):
    """d2 f / d z2 along axis -2, three-point (uneven spacing). The end levels copy their neighbour."""
    f = np.asarray(f, float); z = np.asarray(z, float)
    z = np.broadcast_to(z, f.shape)
    out = np.empty_like(f)
    hm = z[..., 1:-1, :] - z[..., :-2, :]
    hp = z[..., 2:, :] - z[..., 1:-1, :]
    fm, f0, fp = f[..., :-2, :], f[..., 1:-1, :], f[..., 2:, :]
    out[..., 1:-1, :] = 2.0 * ((fp - f0) / hp - (f0 - fm) / hm) / (hm + hp)
    out[..., 0, :] = out[..., 1, :]
    out[..., -1, :] = out[..., -2, :]
    return out


# ---------------------------------------------------------------------------
# step 1: profiles
# ---------------------------------------------------------------------------
def hydraulic_profiles(src, itime=None, u_floor=0.5, smooth_levels=0.0):
    """
    Read a gw_driver.x history file (path or open xarray Dataset) and compute
    N^2, d(N^2)/dz and the Scorer parameter on the mid-levels.

    itime   : int, list of ints, or None (all times). Each time costs roughly
              ncol*nrdg*nlev*8 bytes per 3-D ridge field (~0.4 GB at ne30pg3 with
              16 ridges and 58 levels), so pick the times you need.
    u_floor : |UBM_RDG| below this (m/s) gives L2 = NaN.
    smooth_levels : Gaussian smoothing applied to U before forming L2, in units
              of MODEL LEVELS (sigma). 0 (default) is the raw definition. It is
              applied only to L2 -- the UCRIT search always sees the raw U, and
              'U' in the returned dataset is raw. Caveat: the smoothing is in
              level-INDEX space, and level spacing here runs 68-468 m, so the
              physical scale is not uniform in height.

    Returns an xarray Dataset with levels ordered BOTTOM -> TOP (level 0 is
    the lowest model level), plus 'k_file' giving each level's index in the file.
    """
    ds = xr.open_dataset(src) if isinstance(src, (str, bytes)) or hasattr(src, "__fspath__") else src
    for v in ("T", "ZM", "UBM_RDG"):
        if v not in ds:
            hint = " (set lrdg_diag_3d = .true. in the gw_driver namelist)" if v == "UBM_RDG" else ""
            raise KeyError(f"{v} not found in the file{hint}")

    sel = {}
    if "time" in ds.dims and itime is not None:
        sel["time"] = np.atleast_1d(itime)
    pick = lambda v: ds[v].isel(sel) if sel else ds[v]

    T = pick("T").transpose("time", "level", "ncol").values.astype(float)
    Z = pick("ZM").transpose("time", "level", "ncol").values.astype(float)
    U = pick("UBM_RDG").transpose("time", "nrdg", "level", "ncol").values.astype(float)
    nlev = T.shape[1]

    # order levels bottom -> top (CAM files are top -> bottom)
    top_down = np.nanmean(Z[:, 0, :]) > np.nanmean(Z[:, -1, :])
    k_file = np.arange(nlev)
    if top_down:
        T, Z, U, k_file = T[:, ::-1], Z[:, ::-1], U[:, :, ::-1], k_file[::-1]

    mxv = None
    if "MXDIS_RDG" in ds:
        mxv = pick("MXDIS_RDG").transpose("time", "nrdg", "ncol").values
        U = np.where((mxv > 0)[:, :, None, :], U, np.nan)

    N2 = GRAV / T * (ddz(T, Z) + GRAV / CPAIR)
    dN2dz = ddz(N2, Z)
    Zr = Z[:, None]                                          # broadcast over ridges
    Us = U
    if smooth_levels and smooth_levels > 0:
        from scipy.ndimage import gaussian_filter1d
        Us = gaussian_filter1d(np.nan_to_num(U, nan=0.0), smooth_levels,
                               axis=-2, mode="nearest")
        Us = np.where(np.isfinite(U), Us, np.nan)
    with np.errstate(divide="ignore", invalid="ignore"):
        L2 = N2[:, None] / Us**2 - d2dz2(Us, Zr) / Us
    L2 = np.where(np.abs(Us) >= u_floor, L2, np.nan)

    dims3, dimsR = ("time", "level", "ncol"), ("time", "nrdg", "level", "ncol")
    P = xr.Dataset(
        {"ZM": (dims3, Z), "T": (dims3, T), "N2": (dims3, N2), "DN2DZ": (dims3, dN2dz),
         "U": (dimsR, U), "L2": (dimsR, L2), "k_file": ("level", k_file)},
        attrs={"levels": "bottom -> top", "u_floor": u_floor,
               "smooth_levels": smooth_levels},
    )
    if mxv is not None:
        P["MXDIS"] = (("time", "nrdg", "ncol"), mxv)
        P["MXDIS"].attrs.update(units="m", long_name="MXDIS_RDG, obstacle height")
    if "time" in ds.coords:
        P = P.assign_coords(time=pick("T")["time"].values)
    for v in ("lat", "lon"):
        if v in ds:
            P[v] = ds[v]
    P["N2"].attrs.update(units="s-2", long_name="g/T (dT/dz + g/cp)")
    P["DN2DZ"].attrs.update(units="s-2 m-1", long_name="d(N^2)/dz")
    P["U"].attrs.update(units="m s-1", long_name="UBM_RDG, on-ridge wind")
    P["L2"].attrs.update(units="m-2", long_name="Scorer parameter N^2/U^2 - U''/U")
    return P


# ---------------------------------------------------------------------------
# step 2: the search
# ---------------------------------------------------------------------------
def first_crossing(z, f, thresh, below=True, zmin=0.0, zmax=None, min_depth=0.0):
    """
    Lowest height at which f first goes below (below=True) or above thresh,
    searching up from the ground. Level axis = -2, ordered bottom -> top.

    Only levels with zmin <= z <= zmax take part. NaN values never count as a hit.
    zmin may be an array broadcasting against z (e.g. per-ridge MXDIS).

    min_depth : m. If > 0, a level only counts when the condition holds
        CONTINUOUSLY from there up through at least this depth. A single-level
        crossing is usually noise -- l^2 < 0 holds on roughly a third of levels
        below 8 km -- so a sustained layer is the meaningful signal. The run is
        measured inside the zmin/zmax window, so a layer clipped by the window
        top will not qualify.

    Returns (zhit, khit, at_bottom): interpolated height (NaN if never met),
    index of the first level meeting the condition (-1 if none), and True where
    that level is the lowest one searched (so no interpolation was possible).
    """
    z = np.broadcast_to(np.asarray(z, float), np.shape(f))
    f = np.asarray(f, float)
    inrange = z >= zmin
    if zmax is not None:
        inrange &= z <= zmax
    hit = (f < thresh) if below else (f > thresh)
    hit &= inrange & np.isfinite(f)

    if min_depth and min_depth > 0.0:
        # top of the contiguous run of hits that each level belongs to, found by
        # one sweep downward; a level survives if its run spans >= min_depth
        ztop = np.where(hit, z, -np.inf)
        for k in range(z.shape[-2] - 2, -1, -1):
            carry = hit[..., k, :] & hit[..., k + 1, :]
            ztop[..., k, :] = np.where(carry, ztop[..., k + 1, :], ztop[..., k, :])
        hit = hit & ((ztop - z) >= min_depth)

    found = hit.any(axis=-2)
    k = np.argmax(hit, axis=-2)                              # first True from the bottom
    kb = np.argmax(inrange, axis=-2)                         # lowest level searched
    at_bottom = found & (k == kb)

    take = lambda a, kk: np.take_along_axis(a, kk[..., None, :], axis=-2)[..., 0, :]
    km = np.maximum(k - 1, 0)
    z1, f1 = take(z, k), take(f, k)
    z0, f0 = take(z, km), take(f, km)
    with np.errstate(divide="ignore", invalid="ignore"):
        w = (thresh - f0) / (f1 - f0)
    ok = found & ~at_bottom & np.isfinite(w)
    zhit = np.where(ok, z0 + np.clip(w, 0, 1) * (z1 - z0), z1)
    zhit = np.where(found, zhit, np.nan)
    return zhit, np.where(found, k, -1), at_bottom


def _resolve_zmin(P, zmin, per_ridge):
    """zmin as given, or each ridge's own obstacle top when zmin == 'mxdis'.

    Returns something that broadcasts against a (time, nrdg, level, ncol) field
    when per_ridge, else against (time, level, ncol). For the column-wide JUMP
    test 'mxdis' means the TALLEST obstacle in the column, since N^2 belongs to
    the column rather than to any one ridge.
    """
    if not isinstance(zmin, str):
        return zmin
    if zmin != "mxdis":
        raise ValueError("zmin must be a number or 'mxdis', got %r" % (zmin,))
    if "MXDIS" not in P:
        raise KeyError("zmin='mxdis' needs MXDIS_RDG in the history file")
    mx = P["MXDIS"].values                                   # (time, nrdg, ncol)
    if per_ridge:
        return mx[:, :, None, :]                             # (time, nrdg, 1, ncol)
    return np.nanmax(mx, axis=1)[:, None, :]                 # (time, 1, ncol)


def find_lids(P, u_thresh=5.0, jump_thresh=2.0e-7, zmin=100.0, zmax=8000.0,
              min_depth=0.0, jump_sign=-1, jump_thresh_up=None,
              jump_thresh_down=None, zmin_scorer=None, zmin_ucrit=None):
    """
    Run the three searches on the profiles from hydraulic_profiles.

    u_thresh    : m/s. UCRIT is where UBM_RDG first drops below this.
    jump_thresh : s^-2 per m, used for BOTH jump senses unless overridden by
                  jump_thresh_up / jump_thresh_down.

                  The stratification jump is searched in both directions, since
                  which one matters is a physical question rather than a setting:
                    JUMP_UP   : +d(N^2)/dz > thresh, N^2 RISING with height
                                (a capping inversion above the layer)
                    JUMP_DOWN : -d(N^2)/dz > thresh, N^2 FALLING with height
                                (stable below, less stable above; the lee-wave
                                trapping sense, consistent with the l^2 < 0 test)
                  They can be far apart -- at Boulder col 31949 ridge 0 with
                  thresh 2e-7 and zmin 100 m, JUMP_DOWN is 131 m and JUMP_UP is
                  1208 m -- so both are reported and neither is privileged.
    jump_sign   : which sense the DEPRECATED Z_JUMP/K_JUMP/BOT_JUMP alias mirrors,
                  -1 (default) = JUMP_DOWN, +1 = JUMP_UP. Kept only so existing
                  code and saved results stay valid; use JUMP_UP/JUMP_DOWN.
    zmin, zmax  : height range searched (m above ground). zmin defaults to 100 m
                  because the lowest one or two model levels are surface layer,
                  where weak wind and large curvature give l^2 ~ -1e-5 in nearly
                  every column and all three tests trip at ~20 m. zmin='mxdis'
                  starts each ridge at its own obstacle top. zmax defaults to
                  8 km; pass None to search the whole column, but note that then
                  UCRIT will happily report a stratospheric critical level
                  (~66 km over Boulder) when there is no low-level one.
    min_depth   : m. Require each condition to hold continuously over at least
                  this depth (see first_crossing). Recommended for SCORER.
    zmin_ucrit  : m, or 'mxdis'. Floor for the UCRIT search only, defaulting to
                  zmin. A critical line BELOW the obstacle top cannot cap flow
                  going over it, so 'mxdis' is the physical choice. Note that
                  with 'mxdis' every ridge gets a different floor, so a
                  "lowest over ridges" reduction then favours the ridge with the
                  SMALLEST obstacle -- restrict the ridge set before reducing.
    zmin_scorer : m, or 'mxdis'. Floor for the SCORER search only, defaulting to
                  zmin. l^2 carries a second derivative of U and is the noisiest
                  of the four, and its near-surface values are dominated by the
                  shear layer rather than by anything that traps waves, so a
                  higher floor (500-1000 m) is often wanted for it alone.

    Returns an xarray Dataset of heights above ground (m, NaN if not found):
        Z_UCRIT   (time, nrdg, ncol)       Z_SCORER  (time, nrdg, ncol)
        Z_JUMP_UP (time, ncol)             Z_JUMP_DOWN (time, ncol)
        Z_JUMP    (time, ncol)  -- deprecated alias, see jump_sign
    with matching K_* (first level meeting the condition, as an index into the
    FILE's level dimension; -1 if none) and BOT_* (met already at the lowest level
    searched).
    """
    Z, ZR = P["ZM"].values, P["ZM"].values[:, None]
    kf = P["k_file"].values
    if jump_sign not in (-1, 1):
        raise ValueError("jump_sign must be -1 or +1, got %r" % (jump_sign,))
    thr_up = jump_thresh if jump_thresh_up is None else jump_thresh_up
    thr_dn = jump_thresh if jump_thresh_down is None else jump_thresh_down
    dn2 = P["DN2DZ"].values
    out = {}
    for name, z, f, thr, below, per_ridge in (
            ("UCRIT", ZR, P["U"].values, u_thresh, True, True),
            ("JUMP_UP", Z, dn2, thr_up, False, False),
            ("JUMP_DOWN", Z, -dn2, thr_dn, False, False),
            ("SCORER", ZR, P["L2"].values, 0.0, True, True)):
        zm = {"SCORER": zmin_scorer, "UCRIT": zmin_ucrit}.get(name)
        z0 = _resolve_zmin(P, zmin if zm is None else zm, per_ridge)
        zh, k, bot = first_crossing(z, f, thr, below=below, zmin=z0, zmax=zmax,
                                    min_depth=min_depth)
        out[name] = (zh, np.where(k >= 0, kf[np.maximum(k, 0)], -1), bot)
    # deprecated single-sense alias, so older calls keep working unchanged
    out["JUMP"] = out["JUMP_DOWN"] if jump_sign < 0 else out["JUMP_UP"]

    _zs_eff = zmin if zmin_scorer is None else zmin_scorer
    _zu_eff = zmin if zmin_ucrit is None else zmin_ucrit
    dR, dC = ("time", "nrdg", "ncol"), ("time", "ncol")
    L = xr.Dataset(attrs={"u_thresh": u_thresh, "jump_thresh": jump_thresh,
                          "jump_thresh_up": thr_up, "jump_thresh_down": thr_dn,
                          "jump_sign": jump_sign, "min_depth": min_depth,
                          "zmin": -1.0 if isinstance(zmin, str) else zmin,
                          "zmin_mode": zmin if isinstance(zmin, str) else "fixed",
                          "zmin_scorer": (-1.0 if isinstance(_zs_eff, str)
                                          else _zs_eff),
                          "zmin_scorer_mode": (_zs_eff if isinstance(_zs_eff, str)
                                               else "fixed"),
                          "zmin_ucrit": (-1.0 if isinstance(_zu_eff, str)
                                         else _zu_eff),
                          "zmin_ucrit_mode": (_zu_eff if isinstance(_zu_eff, str)
                                              else "fixed"),
                          "zmax": -1.0 if zmax is None else zmax})
    for name, (zh, k, bot) in out.items():
        d = dC if name.startswith("JUMP") else dR
        L[f"Z_{name}"] = (d, zh.astype(np.float32))
        L[f"K_{name}"] = (d, k.astype(np.int16))
        L[f"BOT_{name}"] = (d, bot)
        L[f"Z_{name}"].attrs["units"] = "m above ground"
    # ridges that do not exist (all-NaN UBM_RDG) get NaN everywhere
    noridge = ~np.isfinite(P["U"].values).any(axis=-2)
    for name in ("UCRIT", "SCORER"):
        L[f"Z_{name}"] = L[f"Z_{name}"].where(~noridge)
    if "time" in P.coords:
        L = L.assign_coords(time=P["time"].values)
    for v in ("lat", "lon"):
        if v in P:
            L[v] = P[v]
    return L


# ---------------------------------------------------------------------------
# look at one column
# ---------------------------------------------------------------------------
def plot_column(P, L, icol, ir=0, itime=0, ztop=10000.0, ax=None):
    """
    Four panels for column icol (0-based), ridge ir, time index itime (into P and L):
    UBM_RDG, N^2, d(N^2)/dz and the Scorer parameter. The d(N^2)/dz panel is drawn
    SIGNED, with threshold lines at +jump_thresh_up and -jump_thresh_down, so both
    jump senses are visible at once. All four heights found are drawn on every
    panel, solid where that panel owns the test and faint elsewhere.
    """
    import matplotlib.pyplot as plt
    z = P["ZM"].values[itime, :, icol] / 1000.0
    u = P["U"].values[itime, ir, :, icol]
    n2 = P["N2"].values[itime, :, icol]
    jn = P["DN2DZ"].values[itime, :, icol]          # signed; both senses shown
    l2 = P["L2"].values[itime, ir, :, icol]
    # the search floor actually used for this ridge
    def _floor(mode_key, val_key):
        if L.attrs.get(mode_key, "fixed") == "mxdis":
            return float(P["MXDIS"].values[itime, ir, icol])
        return float(L.attrs[val_key])
    zfloor = _floor("zmin_mode", "zmin")
    zfloor_sc = _floor("zmin_scorer_mode", "zmin_scorer") \
        if "zmin_scorer" in L.attrs else zfloor
    zfloor_uc = _floor("zmin_ucrit_mode", "zmin_ucrit") \
        if "zmin_ucrit" in L.attrs else zfloor
    keys = ("UCRIT", "JUMP_UP", "JUMP_DOWN", "SCORER")
    zs = {k: float(L[f"Z_{k}"].values[(itime, icol) if k.startswith("JUMP")
                                      else (itime, ir, icol)]) for k in keys}
    col = {"UCRIT": "tab:red", "JUMP_UP": "tab:blue",
           "JUMP_DOWN": "tab:purple", "SCORER": "tab:green"}

    if ax is None:
        fig, ax = plt.subplots(1, 4, figsize=(13, 5), sharey=True)
    # robust=True clips the x-window to percentiles: l^2 can spike to ~30x the
    # structure being tuned just above zmin, where U is small. The smooth panels
    # keep full min/max so their peaks are not cut.
    panels = [(u, "UBM_RDG (m s$^{-1}$)", [(L.attrs["u_thresh"], "UCRIT")], False),
              (n2 * 1e4, "N$^2$ (10$^{-4}$ s$^{-2}$)", [], False),
              (jn * 1e7, "dN$^2$/dz (10$^{-7}$ s$^{-2}$ m$^{-1}$)",
               [(L.attrs["jump_thresh_up"] * 1e7, "JUMP_UP"),
                (-L.attrs["jump_thresh_down"] * 1e7, "JUMP_DOWN")], True),
              (l2 * 1e6, "Scorer $l^2$ (10$^{-6}$ m$^{-2}$)", [(0.0, "SCORER")], True)]
    floors = [zfloor_uc, zfloor, zfloor, zfloor_sc]   # UCRIT/SCORER may differ
    # x-limits from the part of the profile that was searched and is shown,
    # so near-surface spikes below zmin do not squash everything else
    shown = (z >= min(zfloor, zfloor_sc, zfloor_uc) / 1000.0) & (z <= ztop / 1000.0)
    for a, (f, lab, marks, robust), zf in zip(ax, panels, floors):
        a.plot(f, z, "k.-", ms=3, lw=1)
        fv = f[(z >= zf / 1000.0) & (z <= ztop / 1000.0) & np.isfinite(f)]
        thrs = [t for t, _ in marks if t is not None]
        if fv.size:
            if robust and fv.size >= 8:
                q0, q1 = np.nanpercentile(fv, [5, 95])
            else:
                q0, q1 = fv.min(), fv.max()
            lo, hi = min([q0] + thrs), max([q1] + thrs)
            pad = 0.08 * (hi - lo if hi > lo else 1.0)
            a.set_xlim(lo - pad, hi + pad)
        if zf > 0:
            a.axhspan(0, zf / 1000.0, color="0.9", zorder=0)
        own = {k for _, k in marks}
        for t, k in marks:
            if t is not None:
                a.axvline(t, color=col[k], ls=":", lw=1)
        for k, zz in zs.items():
            if np.isfinite(zz):
                a.axhline(zz / 1000.0, color=col[k], lw=1.2 if k in own else 0.6,
                          alpha=1.0 if k in own else 0.4)
        a.set_xlabel(lab)
        a.grid(alpha=0.3)
    ax[0].set_ylim(0, ztop / 1000.0)
    ax[0].set_ylabel("height above ground (km)")
    txt = "   ".join(f"{k}: {'none' if not np.isfinite(v) else f'{v:,.0f} m'}" for k, v in zs.items())
    sub = (f"zmin {L.attrs.get('zmin_mode','fixed')}={zfloor:,.0f} m"
           + (f" (scorer {L.attrs.get('zmin_scorer_mode','fixed')}={zfloor_sc:,.0f} m)"
              if abs(zfloor_sc - zfloor) > 1e-6 else "")
           + f"   zmax={L.attrs.get('zmax',-1):,.0f} m"
           + f"   min_depth={L.attrs.get('min_depth',0.0):,.0f} m"
           + f"   smooth={P.attrs.get('smooth_levels',0.0):g} lev")
    ax[0].figure.suptitle(f"column {icol}, ridge {ir}   |   {txt}\n{sub}", fontsize=10)
    return ax