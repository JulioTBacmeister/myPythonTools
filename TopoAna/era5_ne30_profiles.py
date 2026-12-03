"""
ERA5 large-scale profiles on the ne30pg3 grid, across/upstream of the Laramie Range.

Reads the GW_UnitTest history file (ERA5 interpolated to ne30pg3 L93 -- the state
the offline GW driver actually sees) and plots, for the columns nearest a given
latitude over a longitude range:

    U  (zonal = cross-ridge for a N-S ridge),  V,
    N  (Brunt-Vaisala),  Scorer parameter l^2 = N^2/U^2 - U''/U

Ridge-top height (max MXDIS_RDG in the easternmost column) is marked, since that
is the level the gw_rdg source calculation keys on.  A WRF CONUS404 profile from
far upstream can be overlaid as a resolution reference.

    python era5_ne30_profiles.py
"""
import argparse
import numpy as np, xarray as xr
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

p = argparse.ArgumentParser()
p.add_argument('--case', default='ERA5-era5-2021-12-Rw050-Aw50-v311-MarshallFire')
p.add_argument('--file', default=None)
p.add_argument('--lat',  type=float, default=41.3)
p.add_argument('--lon0', type=float, default=-110.0)
p.add_argument('--lon1', type=float, default=-105.0)
p.add_argument('--ztop', type=float, default=14000.)
p.add_argument('--wrf',  default='/glade/campaign/collections/rda/data/d559000/wy2022/202112/wrf3d_d01_2021-12-30_18:00:00.nc')
p.add_argument('--wrflon', type=float, default=-107.6)
p.add_argument('--out',  default='era5_ne30_profiles_laramie.png')
p.add_argument('--name', default='Laramie Range', help='label for the figure title')
a = p.parse_args()

f = a.file or (f'/glade/derecho/scratch/juliob/archive/GW_UnitTest/{a.case}/'
               f'{a.case}.h.2021-12-30-64800.nc')
X = xr.open_dataset(f)
def g(n):
    d = X[n]
    return (d.isel(time=0) if 'time' in d.dims else d).values

U, V, T, ZM, PM = g('U'), g('V'), g('T'), g('ZM'), g('PMID')
mxd = g('MXDIS_RDG')
lon = X.lon.values.copy(); lat = X.lat.values
lon = np.where(lon > 180, lon - 360, lon)

# the ne30pg3 columns nearest this latitude, one per distinct longitude
sel = np.where((lon >= a.lon0) & (lon <= a.lon1) & (np.abs(lat - a.lat) < 1.2))[0]
# ne30pg3 rows are not at constant latitude: keep ONE column per longitude,
# the one closest to the requested latitude.
best = {}
for i in sel:
    key = round(float(lon[i]), 1)
    if key not in best or abs(lat[i] - a.lat) < abs(lat[best[key]] - a.lat):
        best[key] = i
cols = sorted(best.values(), key=lambda i: lon[i])
print('columns used (lon, lat, max MXDIS):')
for i in cols:
    print('   %8.2f %7.2f   %5.0f m' % (lon[i], lat[i], mxd[:, i].max()))
htop = mxd[:, cols[-1]].max()

def derived(u, v, t, pm, z):
    th = t*(1e5/pm)**0.286
    N2 = np.full_like(z, np.nan); l2 = np.full_like(z, np.nan)
    N2[1:-1] = 9.8/th[1:-1]*(th[2:] - th[:-2])/(z[2:] - z[:-2])
    d2u = np.gradient(np.gradient(u, z), z)
    with np.errstate(divide='ignore', invalid='ignore'):
        l2 = N2/np.maximum(u**2, 1.0) - d2u/np.where(np.abs(u) > 1, u, np.nan)
    return np.sqrt(np.maximum(N2, 0)), l2

fig, axs = plt.subplots(1, 4, figsize=(17, 8.2), sharey=True)
cmap = plt.get_cmap('plasma')
# shade the decelerated / low-stability layer identified from the profiles
for ax in axs:
    ax.axhspan(3500, 6000, color='0.88', zorder=0)
for k, i in enumerate(cols):
    z = ZM[::-1, i]; u = U[::-1, i]; v = V[::-1, i]
    N, l2 = derived(u, v, T[::-1, i], PM[::-1, i], z)
    c = 'k' if i == cols[-1] else cmap(0.10 + 0.62*k/max(len(cols) - 1, 1))
    lab = f'{lon[i]:.1f}$^\\circ$, {lat[i]:.1f}$^\\circ$N'
    if i == cols[-1]:
        lab += '  (over range)'
    for ax, q in zip(axs, (u, v, N, l2*1e6)):
        ax.plot(q, z, color=c, lw=2.6 if i == cols[-1] else 1.5,
                label=lab if ax is axs[0] else None)

if a.wrf:
    D = xr.open_dataset(a.wrf)
    W2 = xr.open_dataset(a.wrf.replace('wrf3d', 'wrf2d'))
    xl = W2.XLONG.values; xa = W2.XLAT.values
    if xl.ndim == 3: xl, xa = xl[0], xa[0]
    j, i = np.unravel_index(np.argmin((xl - a.wrflon)**2 + (xa - a.lat)**2), xl.shape)
    uw = 0.5*(D.U.isel(Time=0)[:, j, :].values[:, i] + D.U.isel(Time=0)[:, j, :].values[:, i+1])
    vw = 0.5*(D.V.isel(Time=0)[:, :, i].values[:, j] + D.V.isel(Time=0)[:, :, i].values[:, j+1])
    zw = D.Z.isel(Time=0)[:, j, i].values; zw = 0.5*(zw[:-1] + zw[1:]); zw = zw - zw[0]
    Nw, l2w = derived(uw, vw, D.TK.isel(Time=0)[:, j, i].values,
                      D.P.isel(Time=0)[:, j, i].values, zw)
    for ax, q in zip(axs, (uw, vw, Nw, l2w*1e6)):
        ax.plot(q, zw, color='crimson', lw=1.3, ls='--',
                label=f'WRF 4 km {a.wrflon:.1f}$^\\circ$ (upstream ref)' if ax is axs[0] else None)

for ax, ttl, xl_ in zip(axs,
        ['U  (cross-ridge)', 'V', 'N', "Scorer  $l^2 = N^2/U^2 - U''/U$"],
        ['m s$^{-1}$', 'm s$^{-1}$', 's$^{-1}$', '$10^{-6}$ m$^{-2}$']):
    ax.set_title(ttl, fontsize=12); ax.set_xlabel(xl_)
    ax.grid(alpha=.3)
    ax.axhline(htop, color='0.4', lw=1.0, ls=':')
axs[0].axvline(0, color='k', lw=0.8)
axs[1].axvline(0, color='k', lw=0.8)
axs[3].axvline(0, color='k', lw=0.8)
axs[0].set_xlim(-10, 55)
axs[1].set_xlim(-20, 25)
axs[3].set_xlim(-1.5, 2.5)
axs[2].text(0.0075, 4750, 'decelerated,\nlow-N layer', fontsize=8.5, color='0.35', ha='center')
axs[0].set_ylim(0, a.ztop); axs[0].set_ylabel('Height above ground (m)')
axs[0].text(-8.5, htop + 260, f'ridge top (MXDIS {htop:.0f} m)', fontsize=8, color='0.3')
axs[0].legend(fontsize=8.5, loc='upper right')
fig.suptitle('ERA5 on ne30pg3 L93 (the state the GW driver reads)   '
             f'2021-12-30 18Z   row near {a.lat}$^\\circ$N, {a.name}', fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.96])
fig.savefig(a.out, dpi=150, bbox_inches='tight')
print('wrote', a.out)
