"""
E-W cross-section from CONUS404 (WRF 4 km): zonal wind + potential temperature.

Shading : zonal wind U (the cross-barrier component for a N-S ridge)
Contours: potential temperature, every 2 K
Magenta : U = 0 (critical line), where present

The jet core and the decelerated layer above the lee slope are located
automatically and annotated; extra named features are passed with --annot.

Note on the WRF files: wrf3d 'Z' carries the attribute m2 s-2 but the values
are geopotential HEIGHT in metres (model top comes out at 20.1 km and the
surface field matches real terrain), so it is used as height directly.

    python wrf_xsec.py --lat 41.3 --out laramie_xsec_20211230_18Z.png
    python wrf_xsec.py --lat 40.0 --out boulder_xsec_20211230_18Z.png
"""
import argparse
import numpy as np, xarray as xr
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

p = argparse.ArgumentParser()
p.add_argument('--lat',  type=float, default=41.3)
p.add_argument('--lon0', type=float, default=-107.0)
p.add_argument('--lon1', type=float, default=-104.5)
p.add_argument('--time', default='2021-12-30_18:00:00')
p.add_argument('--wy',   default='wy2022')
p.add_argument('--ztop', type=float, default=12000.)
p.add_argument('--zbot', type=float, default=None, help='default: 200 m below lowest terrain')
p.add_argument('--out',  default=None)
p.add_argument('--annot', default='', help='"lon,z,text;lon,z,text" terrain labels')
p.add_argument('--vline', default='', help='"lon,label" dotted vertical marker')
a = p.parse_args()

root = f'/glade/campaign/collections/rda/data/d559000/{a.wy}/{a.time[:4]}{a.time[5:7]}'
D = xr.open_dataset(f'{root}/wrf3d_d01_{a.time}.nc')
W = xr.open_dataset(f'{root}/wrf2d_d01_{a.time}.nc')
xl = W.XLONG.values; xa = W.XLAT.values
if xl.ndim == 3:
    xl, xa = xl[0], xa[0]

lons = np.linspace(a.lon0, a.lon1, 260)
jj, ii = [], []
for lo in lons:
    j, i = np.unravel_index(np.argmin((xl - lo)**2 + (xa - a.lat)**2), xl.shape)
    jj.append(j); ii.append(i)
jj = np.array(jj); ii = np.array(ii)

U3 = D.U.isel(Time=0).values
u  = 0.5*(U3[:, jj, ii] + U3[:, jj, ii + 1])        # destagger in x
tk = D.TK.isel(Time=0).values[:, jj, ii]
pr = D.P.isel(Time=0).values[:, jj, ii]
zs = D.Z.isel(Time=0).values[:, jj, ii]
z  = 0.5*(zs[:-1] + zs[1:])                         # staggered -> mass levels
th = tk*(1e5/pr)**0.286
terr = zs[0]
LON2 = np.tile(lons, (z.shape[0], 1))
zbot = a.zbot if a.zbot is not None else terr.min() - 200.
out  = a.out or f'xsec_{a.lat}N_{a.time[:10]}.png'

# ---- locate the low-level jet and the decelerated layer above its lee slope
agl  = z - terr[None, :]
jet  = np.unravel_index(np.argmax(np.where(agl < 2500, u, -1e9)), u.shape)
jlon, jz, jU = lons[jet[1]], z[jet], u[jet]
m    = (z > jz + 2000) & (z < 9500) & (np.abs(LON2 - jlon) < 0.6)
stag = np.unravel_index(np.nanargmin(np.where(m, u, np.nan)), u.shape)
slon, sz, sU = lons[stag[1]], z[stag], u[stag]
dthdz = np.gradient(th, axis=0)/np.gradient(z, axis=0)
amb   = np.nanmean(dthdz[(z > sz - 1500) & (z < sz + 1500) & (LON2 < a.lon0 + 0.4)])

fig, ax = plt.subplots(figsize=(13.5, 7.2))
cf = ax.contourf(LON2, z, u, levels=np.arange(-4, 52, 2), cmap='RdYlBu_r', extend='both')
ct = ax.contour(LON2, z, th, levels=np.arange(260, 400, 2), colors='k', linewidths=0.6)
ax.clabel(ct, levels=np.arange(260, 400, 8), fmt='%d', fontsize=8)
ax.contour(LON2, z, u, levels=[0],  colors='magenta', linewidths=2.0)
ax.contour(LON2, z, u, levels=[15], colors='white',   linewidths=1.4, linestyles='--')
ax.fill_between(lons, 0, terr, color='0.25', zorder=5)
ax.plot(lons, terr, color='k', lw=1.2, zorder=6)

ax.set_xlim(a.lon0, a.lon1); ax.set_ylim(zbot, a.ztop)
ax.set_xlabel('Longitude'); ax.set_ylabel('Height (m ASL)')
ax.set_title(f'CONUS404 (WRF 4 km)  {a.time[:10]} {a.time[11:13]}Z   '
             f'E-W section at {a.lat}N\n'
             'shading: zonal wind U (m s$^{-1}$);  contours: $\\theta$ every 2 K;  '
             'dashed white: U = 15 m s$^{-1}$;  magenta: U = 0', fontsize=12)
cb = fig.colorbar(cf, ax=ax, pad=0.015); cb.set_label('U (m s$^{-1}$)')

ax.annotate(f'decelerated / breaking layer\nU $\\approx$ {sU:.0f} m s$^{{-1}}$,  '
            f'd$\\theta$/dz = {dthdz[stag]:.4f} vs {amb:.4f} K m$^{{-1}}$ upstream',
            xy=(slon, sz), xytext=(slon - 0.85, min(sz + 2400, a.ztop - 700)),
            ha='center', fontsize=9, color='navy',
            arrowprops=dict(arrowstyle='->', lw=1.2, color='navy'))
ax.annotate(f'downslope jet\n{jU:.0f} m s$^{{-1}}$', xy=(jlon, jz),
            xytext=(min(jlon + 0.42, a.lon1 - 0.18), jz + 1500), ha='center',
            fontsize=9, color='darkred',
            arrowprops=dict(arrowstyle='->', lw=1.2, color='darkred'))
for s in [q for q in a.annot.split(';') if q.strip()]:
    lo, zz, txt = s.split(',', 2)
    lo, zz = float(lo), float(zz)
    ax.annotate(txt, xy=(lo, zz), xytext=(lo, zz + 1900), ha='center', fontsize=9,
                arrowprops=dict(arrowstyle='->', lw=1.0))

if a.vline:
    lo, txt = a.vline.split(',', 1)
    ax.axvline(float(lo), color='k', lw=1.1, ls=':', zorder=7)
    ax.text(float(lo) - 0.015, a.ztop - 250, txt, rotation=90, va='top', ha='right',
            fontsize=8.5, zorder=7)

fig.tight_layout(); fig.savefig(out, dpi=150, bbox_inches='tight')
print('wrote', out)
print('terrain along %.2fN: max %.0f m at %.2f   min %.0f m at %.2f'
      % (a.lat, terr.max(), lons[terr.argmax()], terr.min(), lons[terr.argmin()]))
print('  profile:', '  '.join('%.2f:%.0f' % (lons[k], terr[k]) for k in range(0, len(lons), 20)))
print('low-level jet : U=%.1f at lon %.2f, z=%.0f m ASL (%.0f m AGL)'
      % (jU, jlon, jz, jz - terr[jet[1]]))
print('decel layer   : U=%.1f at lon %.2f, z=%.0f m ASL (%.0f m above jet)'
      % (sU, slon, sz, sz - jz))
print('  dtheta/dz there %.4f K/m vs %.4f upstream' % (dthdz[stag], amb))
print('U on section: %.1f to %.1f m/s   any U<0: %s' % (u.min(), u.max(), bool((u < 0).any())))
