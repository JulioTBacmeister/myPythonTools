"""
Search GW_UnitTest profiles for structure that can support hydraulic-analogue
(downslope-windstorm) flow in the lee of a ridge.

For each (column, ridge) this builds three profiles and finds the LOWEST height
above ground at which each of three conditions is first met, searching upward
from the ground:

  1. ubm_rdg  <  ubm_crit            weak / reversed cross-ridge flow
  2. d(N^2)/dz  >  dn2dz_crit        a stratification jump (inversion / lid)
  3. l^2  <  0                       Scorer parameter goes negative

Definitions used
----------------
    N^2 = (g/T) (dT/dz + Gamma_d),      Gamma_d = g/cp
    l^2 = N^2/U^2 - (1/U) d2U/dz2       (Boussinesq, k^2 neglected)

with U = UBM_RDG, the on-ridge (ridge-perpendicular) wind from the GW driver,
which is already sign-oriented so that the source-layer value is positive.

Typical use -- load once, then tune thresholds interactively:

    import hydraulic_search as hs
    P = hs.HydraulicProfiles(case='ERA5-era5-2021-12-Rw050-Aw50-v311-MarshallFire',
                             time='2021-12-30-64800',
                             box=(-107., -103.5, 38.8, 42.2), ridges=range(6))
    P.search(ubm_crit=5., dn2dz_crit=2.e-8, zmin=100., min_depth=200.)
    P.plot(col=31949, ridge=0)                     # -> look, then re-tune

Notes
-----
* Profiles are stored BOTTOM-UP (index 0 = lowest model level), so "searching
  from the ground" is just increasing index.
* l^2 involves a second derivative and is noisy. `smooth_levels` applies a
  Gaussian smoothing to U (in level-index space) before differentiating;
  set it to 0 for the raw definition. The l^2 < 0 result is sensitive to this --
  always check with `plot()` before trusting a threshold.
* l^2 is undefined where U -> 0. Points with |U| < u_floor are masked to NaN
  and never satisfy condition 3; condition 1 catches them instead.
"""
import numpy as np, pandas as pd, xarray as xr

G, CP = 9.80616, 1004.64
GAMMA_D = G/CP                       # 9.76e-3 K/m
ARCHIVE = '/glade/derecho/scratch/juliob/archive/GW_UnitTest'


# ---------------------------------------------------------------- physics
def brunt_vaisala(T, z):
    """N^2 = (g/T)(dT/dz + Gamma_d).  T, z bottom-up, same shape, z in m."""
    dTdz = np.gradient(T, axis=0)/np.gradient(z, axis=0)
    return (G/T)*(dTdz + GAMMA_D)


def scorer(N2, U, z, u_floor=1.0, smooth_levels=1.0):
    """l^2 = N^2/U^2 - (1/U) d2U/dz2.  Returns (l2, d2Udz2), bottom-up."""
    Us = U
    if smooth_levels and smooth_levels > 0:
        try:
            from scipy.ndimage import gaussian_filter1d
            Us = gaussian_filter1d(U, smooth_levels, axis=0, mode='nearest')
        except ImportError:
            pass
    d2U = np.gradient(np.gradient(Us, axis=0)/np.gradient(z, axis=0),
                      axis=0)/np.gradient(z, axis=0)
    Um = np.where(np.abs(Us) >= u_floor, Us, np.nan)
    with np.errstate(divide='ignore', invalid='ignore'):
        l2 = N2/Um**2 - d2U/Um
    return l2, d2U


def first_true(cond, z, zmin=0., zmax=np.inf, min_depth=0.):
    """Lowest index (and height) where cond is first met, bottom-up.

    cond, z   : (nlev, ...) bottom-up.
    zmin,zmax : restrict to this window (m AGL).  zmin may be an array
                broadcasting over the trailing dims (e.g. per-ridge MXDIS).
    min_depth : if > 0, require cond to hold CONTINUOUSLY from that level up
                through z + min_depth.  A single-level crossing is usually
                noise -- l^2 < 0 occurs on ~1/3 of levels in practice -- so a
                sustained layer is the meaningful signal.

    Returns (k, zk), with -1 / NaN where the condition is never met.
    """
    zmin = np.asarray(zmin, float)
    ok = cond & np.isfinite(z) & (z >= zmin[None] if zmin.ndim else z >= zmin) \
         & (z <= zmax)
    if min_depth and min_depth > 0:
        sust = np.zeros_like(ok)
        for k in range(z.shape[0]):
            band = (z >= z[k][None]) & (z <= (z[k] + min_depth)[None])
            sust[k] = ok[k] & np.all(~band | ok, axis=0)
        ok = sust
    any_ = ok.any(axis=0)
    k = np.where(any_, ok.argmax(axis=0), -1)
    zk = np.where(any_, np.take_along_axis(z, np.maximum(k, 0)[None], 0)[0], np.nan)
    return k, zk


# ---------------------------------------------------------------- loader
class HydraulicProfiles:
    """Profiles of UBM_RDG, N^2, dN^2/dz and l^2 for selected columns/ridges."""

    def __init__(self, case, time='2021-12-30-64800', file=None,
                 cols=None, box=None, ridges=range(6), mxdis_min=200.,
                 u_floor=1.0, smooth_levels=1.0, verbose=True):
        self.file = file or f'{ARCHIVE}/{case}/{case}.h.{time}.nc'
        X = xr.open_dataset(self.file)
        self.X, self.case, self.time = X, case, time

        lon = X.lon.values.copy(); lon = np.where(lon > 180, lon - 360, lon)
        lat = X.lat.values
        mx0 = X.MXDIS_RDG.isel(time=0, nrdg=0).values
        if cols is None:
            if box is None:
                raise ValueError('give cols=[...] or box=(lon0,lon1,lat0,lat1)')
            lo0, lo1, la0, la1 = box
            cols = np.where((lon >= lo0) & (lon <= lo1) & (lat >= la0) &
                            (lat <= la1) & (mx0 > mxdis_min))[0]
        self.cols = np.asarray(cols, int)
        self.ridges = np.asarray(list(ridges), int)
        if self.cols.size == 0:
            raise ValueError('no columns selected')
        if verbose:
            print(f'{self.cols.size} columns x {self.ridges.size} ridges '
                  f'from {self.file.split("/")[-1]}')

        r0, r1 = int(self.ridges.min()), int(self.ridges.max()) + 1
        sub = dict(time=0, ncol=self.cols)
        # (lev, col) column fields -> flip to bottom-up
        self.z = X.ZM.isel(**sub).values[::-1, :]
        self.T = X.T.isel(**sub).values[::-1, :]
        self.p = X.PMID.isel(**sub).values[::-1, :]
        # (ridge, lev, col); nrdg slices cheaply, ncol does not
        ubm = X.UBM_RDG.isel(time=0, nrdg=slice(r0, r1), ncol=self.cols).values
        self.ubm = ubm[self.ridges - r0][:, ::-1, :]
        self.mxdis = X.MXDIS_RDG.isel(time=0, nrdg=slice(r0, r1),
                                      ncol=self.cols).values[self.ridges - r0]
        self.lon, self.lat = lon[self.cols], lat[self.cols]
        self.nlev = self.z.shape[0]

        # N^2 and its vertical gradient are ridge-independent
        self.N2 = brunt_vaisala(self.T, self.z)
        self.dN2dz = np.gradient(self.N2, axis=0)/np.gradient(self.z, axis=0)
        # l^2 is per ridge, since U is
        self.u_floor, self.smooth_levels = u_floor, smooth_levels
        self.l2 = np.empty_like(self.ubm)
        for j in range(self.ubm.shape[0]):
            self.l2[j], _ = scorer(self.N2, self.ubm[j], self.z,
                                   u_floor=u_floor, smooth_levels=smooth_levels)

    # ------------------------------------------------------------ search
    def search(self, ubm_crit=5.0, dn2dz_crit=2.0e-8, zmin=100., zmax=8000.,
               min_depth=0., as_frame=True):
        """Lowest height AGL at which each condition is first met.

        ubm_crit    : m/s   -- condition 1 is ubm_rdg < ubm_crit
        dn2dz_crit  : s-2/m -- condition 2 is dN2/dz > dn2dz_crit
        zmin, zmax  : m AGL -- search window.  zmin defaults to 100 m because
                      the lowest 1-2 model levels are surface layer, where weak
                      wind and large curvature make l^2 ~ -1e-5 in every column
                      and every condition trips at ~20 m.  zmin='mxdis' starts
                      each ridge's search at its own obstacle top.
        min_depth   : m     -- require each condition to hold over at least this
                      depth continuously (see first_true).  Recommended for the
                      l^2 test.
        """
        rows = []
        for j, r in enumerate(self.ridges):
            u, l2 = self.ubm[j], self.l2[j]
            z0 = self.mxdis[j] if isinstance(zmin, str) and zmin == 'mxdis' else zmin
            k1, z1 = first_true(u < ubm_crit, self.z, z0, zmax, min_depth)
            k2, z2 = first_true(self.dN2dz > dn2dz_crit, self.z, z0, zmax, min_depth)
            k3, z3 = first_true(l2 < 0., self.z, z0, zmax, min_depth)
            for i in range(self.cols.size):
                rows.append(dict(
                    col=int(self.cols[i]), ridge=int(r),
                    lon=round(float(self.lon[i]), 3), lat=round(float(self.lat[i]), 3),
                    mxdis=float(self.mxdis[j, i]),
                    z_ubm=float(z1[i]),    k_ubm=int(k1[i]),
                    ubm_sfc=float(u[0, i]),
                    z_jump=float(z2[i]),   k_jump=int(k2[i]),
                    dn2dz_max=float(np.nanmax(self.dN2dz[:, i])),
                    z_scorer=float(z3[i]), k_scorer=int(k3[i]),
                    z_lowest=float(np.nanmin([z1[i], z2[i], z3[i]])),
                ))
        df = pd.DataFrame(rows)
        return df if as_frame else rows

    # ------------------------------------------------------------ look
    def profile(self, col, ridge):
        """DataFrame of the profile for one (col, ridge), bottom-up."""
        i = int(np.where(self.cols == col)[0][0])
        j = int(np.where(self.ridges == ridge)[0][0])
        return pd.DataFrame(dict(
            k=np.arange(self.nlev), z_agl=self.z[:, i], T=self.T[:, i],
            p=self.p[:, i], ubm=self.ubm[j, :, i], N2=self.N2[:, i],
            dN2dz=self.dN2dz[:, i], l2=self.l2[j, :, i]))

    def plot(self, col, ridge, ztop=8000., ubm_crit=5.0, dn2dz_crit=2.0e-8,
             out=None):
        """Four-panel look at one (col, ridge) with the thresholds drawn."""
        import matplotlib; matplotlib.use('Agg')
        import matplotlib.pyplot as plt
        d = self.profile(col, ridge)
        m = d.z_agl <= ztop
        fig, axs = plt.subplots(1, 4, figsize=(15, 6.4), sharey=True)
        for ax, (q, lab, crit) in zip(axs, [
                ('ubm', 'UBM_RDG (m s$^{-1}$)', ubm_crit),
                ('N2', '$N^2$ (s$^{-2}$)', None),
                ('dN2dz', 'd$N^2$/dz (s$^{-2}$ m$^{-1}$)', dn2dz_crit),
                ('l2', '$l^2$ (m$^{-2}$)', 0.0)]):
            ax.plot(d[q][m], d.z_agl[m], 'k', lw=1.8)
            if crit is not None:
                ax.axvline(crit, color='r', lw=1.2, ls='--')
            ax.axvline(0, color='0.6', lw=0.8)
            ax.set_xlabel(lab); ax.grid(alpha=.3)
        axs[3].set_xlim(-2e-6, 2e-6)
        axs[0].set_ylabel('height above ground (m)'); axs[0].set_ylim(0, ztop)
        s = self.search(ubm_crit, dn2dz_crit, zmax=ztop)
        s = s[(s.col == col) & (s.ridge == ridge)].iloc[0]
        for ax, zz, c in zip(axs, [s.z_ubm, np.nan, s.z_jump, s.z_scorer],
                             ['r', 'k', 'r', 'r']):
            if np.isfinite(zz):
                ax.axhline(zz, color=c, lw=1.0, ls=':')
        fig.suptitle(f'{self.case}  {self.time}   col {col} '
                     f'({s.lon:.2f}, {s.lat:.2f})  ridge {ridge}  '
                     f'MXDIS {s.mxdis:.0f} m\n'
                     f'first:  ubm<{ubm_crit:g} at {s.z_ubm:.0f} m   '
                     f'dN2/dz>{dn2dz_crit:g} at {s.z_jump:.0f} m   '
                     f'$l^2$<0 at {s.z_scorer:.0f} m', fontsize=11)
        fig.tight_layout(rect=[0, 0, 1, 0.93])
        if out:
            fig.savefig(out, dpi=140, bbox_inches='tight'); print('wrote', out)
        return fig, axs
