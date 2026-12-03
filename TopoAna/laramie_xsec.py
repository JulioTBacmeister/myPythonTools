"""
E-W cross-section across the Laramie Range from CONUS404 (WRF 4 km).

    2021-12-30 18Z (Marshall Fire day), 41.3 N, 107 W -> 104.5 W.
    Shading : zonal wind U (the cross-barrier component for a N-S ridge)
    Contours: potential temperature, every 2 K
    Magenta : U = 0 (critical line), if present

Note on the WRF files: wrf3d 'Z' carries the attribute m2 s-2 but the values
are geopotential HEIGHT in metres (model top comes out at 20.1 km and the
surface field matches real terrain), so it is used as height directly.

    python laramie_xsec.py
"""
import xarray as xr, numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

LAT0, LON0, LON1, ZTOP = 41.3, -107.0, -104.5, 12000.
TAG = '2021-12-30_18:00:00'
root = '/glade/campaign/collections/rda/data/d559000/wy2022/202112'
OUT  = 'laramie_xsec_20211230_18Z.png'

D = xr.open_dataset(f'{root}/wrf3d_d01_{TAG}.nc')
W = xr.open_dataset(f'{root}/wrf2d_d01_{TAG}.nc')
xl = W.XLONG.values; xa = W.XLAT.values
if xl.ndim == 3:
    xl, xa = xl[0], xa[0]

# nearest grid column to each point along the constant-latitude line
lons = np.linspace(LON0, LON1, 260)
jj, ii = [], []
for lo in lons:
    j, i = np.unravel_index(np.argmin((xl - lo)**2 + (xa - LAT0)**2), xl.shape)
    jj.append(j); ii.append(i)
jj = np.array(jj); ii = np.array(ii)

U3 = D.U.isel(Time=0).values
u  = 0.5*(U3[:, jj, ii] + U3[:, jj, ii + 1])        # destagger in x
tk = D.TK.isel(Time=0).values[:, jj, ii]
p  = D.P.isel(Time=0).values[:, jj, ii]
zs = D.Z.isel(Time=0).values[:, jj, ii]
z  = 0.5*(zs[:-1] + zs[1:])                         # staggered -> mass levels
th = tk*(1e5/p)**0.286
terr = zs[0]
LON2 = np.tile(lons, (z.shape[0], 1))

fig, ax = plt.subplots(figsize=(13.5, 7.2))
cf = ax.contourf(LON2, z, u, levels=np.arange(-4, 52, 2), cmap='RdYlBu_r', extend='both')
ct = ax.contour(LON2, z, th, levels=np.arange(270, 400, 2), colors='k', linewidths=0.6)
ax.clabel(ct, levels=np.arange(270, 400, 8), fmt='%d', fontsize=8)
ax.contour(LON2, z, u, levels=[0],  colors='magenta', linewidths=2.0)
ax.contour(LON2, z, u, levels=[15], colors='white',   linewidths=1.4, linestyles='--')
ax.fill_between(lons, 0, terr, color='0.25', zorder=5)
ax.plot(lons, terr, color='k', lw=1.2, zorder=6)

ax.set_xlim(LON0, LON1); ax.set_ylim(1400, ZTOP)
ax.set_xlabel('Longitude'); ax.set_ylabel('Height (m ASL)')
ax.set_title(f'CONUS404 (WRF 4 km)  2021-12-30 18Z   E-W section at {LAT0}N\n'
             'shading: zonal wind U (m s$^{-1}$);  contours: $\\theta$ every 2 K;  '
             'dashed white: U = 15 m s$^{-1}$;  magenta: U = 0', fontsize=12)
cb = fig.colorbar(cf, ax=ax, pad=0.015); cb.set_label('U (m s$^{-1}$)')

ax.annotate('Medicine Bow Mts\n(3090 m)', xy=(-106.37, 3150), xytext=(-106.60, 5400),
            ha='center', fontsize=9, arrowprops=dict(arrowstyle='->', lw=1.0))
ax.annotate('Laramie Range\n(2420 m in 4-km terrain)', xy=(-105.45, 2470),
            xytext=(-105.75, 4300), ha='center', fontsize=9,
            arrowprops=dict(arrowstyle='->', lw=1.0))
ax.annotate('wave-breaking / stagnant layer\nU $\\approx$ 8 m s$^{-1}$,  '
            'd$\\theta$/dz less than half ambient',
            xy=(-105.18, 6475), xytext=(-106.05, 8900), ha='center', fontsize=9,
            color='navy', arrowprops=dict(arrowstyle='->', lw=1.2, color='navy'))
ax.annotate('downslope jet\n46 m s$^{-1}$', xy=(-105.13, 2560), xytext=(-104.72, 4100),
            ha='center', fontsize=9, color='darkred',
            arrowprops=dict(arrowstyle='->', lw=1.2, color='darkred'))
ax.text(-104.80, 1620, 'High Plains', fontsize=9, style='italic')

fig.tight_layout(); fig.savefig(OUT, dpi=150, bbox_inches='tight')
print('wrote', OUT)
print('terrain max %.0f m at lon %.2f' % (terr.max(), lons[terr.argmax()]))
print('U on section: %.1f to %.1f m/s' % (u.min(), u.max()))
