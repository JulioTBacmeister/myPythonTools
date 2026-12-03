"""
Cross-section of CONUS404 (WRF 4 km) along ANY straight line on the sphere.

Generalises wrf_xsec.py (which was locked to constant-latitude E-W sections).
You give a centre point, a half-length in km and an azimuth, and the section
runs that many km in BOTH directions from the centre along that azimuth.

    --azim  degrees clockwise from north, pointing toward the +x end of the plot
              0 = section runs S -> N      90 = W -> E (the old behaviour)
            135 = NW -> SE                180 = N -> S

Shading (--shade):
    along  component of the horizontal wind ALONG the section, positive toward
           the +x end.  For a section drawn across a ridge this is the
           cross-barrier wind -- the thing that matters for mountain waves.
           With --azim 90 it is identical to U, so old figures reproduce.
    cross  component 90 deg to the LEFT of the section direction (= V when
           --azim 90); the along-ridge / barrier-parallel wind
    speed  total horizontal wind speed
    w      vertical velocity

Contours are potential temperature every 2 K.  Magenta marks the zero line of
the shaded field (the critical line, where present); dashed white marks 15 m/s.

The low-level jet and the decelerated layer above it are located automatically
and annotated; turn that off with --no-auto-annot.

Note on the WRF files: wrf3d 'Z' carries the attribute m2 s-2 but the values
are geopotential HEIGHT in metres (model top comes out at 20.1 km and the
surface field matches real terrain), so it is used as height directly.

Examples
--------
# reproduce yesterday's Laramie E-W section
python wrf_xsec_gen.py --lon -105.75 --lat 41.3 --azim 90 --halflen 105 \
       --out laramie_EW.png

# true cross-barrier section through the Front Range, ridge runs NNW-SSE
python wrf_xsec_gen.py --lon -105.4 --lat 39.95 --azim 110 --halflen 150 \
       --out frontrange_cross.png

# across the Sierra crest
python wrf_xsec_gen.py --lon -118.5 --lat 37.0 --azim 60 --halflen 200 \
       --time 2021-12-30_18:00:00 --out sierra_cross.png
"""
import argparse
import numpy as np, xarray as xr
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

try:
    from WRF_utils import uv_to_mass
except ImportError:                                  # keep the file standalone
    def uv_to_mass(U, V):
        return 0.5*(U[..., :, :-1] + U[..., :, 1:]), 0.5*(V[..., :-1, :] + V[..., 1:, :])

R_EARTH = 6371.0                                     # km

p = argparse.ArgumentParser(description=__doc__,
                            formatter_class=argparse.RawDescriptionHelpFormatter)
p.add_argument('--lon',     type=float, required=True, help='centre longitude (deg E, -180..180)')
p.add_argument('--lat',     type=float, required=True, help='centre latitude (deg N)')
p.add_argument('--azim',    type=float, default=90.,  help='deg CW from north toward the +x end')
p.add_argument('--halflen', type=float, default=150., help='km each side of the centre')
p.add_argument('--npts',    type=int,   default=301,  help='points along the section')
p.add_argument('--shade',   default='along', choices=('along', 'cross', 'speed', 'w'))
p.add_argument('--time',    default='2021-12-30_18:00:00')
p.add_argument('--wy',      default=None, help='water year dir, e.g. wy2022 (default: from --time)')
p.add_argument('--root',    default='/glade/campaign/collections/rda/data/d559000')
p.add_argument('--ztop',    type=float, default=12000.)
p.add_argument('--zbot',    type=float, default=None, help='default: 200 m below lowest terrain')
p.add_argument('--out',     default=None)
p.add_argument('--annot',   default='', help='"km,z,text;km,z,text" labels')
p.add_argument('--vline',   default='', help='"km,label" dotted vertical marker')
p.add_argument('--no-auto-annot', action='store_true')
a = p.parse_args()

# ---------------------------------------------------------------- the section
# great-circle destination, signed distance so negative d runs the other way
az  = np.radians(a.azim)
d   = np.linspace(-a.halflen, a.halflen, a.npts)     # km from centre
dlt = d/R_EARTH                                      # angular distance
la1, lo1 = np.radians(a.lat), np.radians(a.lon)
lat_s = np.arcsin(np.sin(la1)*np.cos(dlt) + np.cos(la1)*np.sin(dlt)*np.cos(az))
lon_s = lo1 + np.arctan2(np.sin(az)*np.sin(dlt)*np.cos(la1),
                         np.cos(dlt) - np.sin(la1)*np.sin(lat_s))
lat_s, lon_s = np.degrees(lat_s), np.degrees(lon_s)

# ------------------------------------------------------------------- the data
tt   = a.time
wy   = a.wy or f'wy{int(tt[:4]) + (1 if int(tt[5:7]) >= 10 else 0)}'
root = f'{a.root}/{wy}/{tt[:4]}{tt[5:7]}'
D = xr.open_dataset(f'{root}/wrf3d_d01_{tt}.nc')
G = xr.open_dataset(f'{root}/wrf2d_d01_{tt}.nc')
xl = G.XLONG.values; xa = G.XLAT.values
if xl.ndim == 3:
    xl, xa = xl[0], xa[0]

# nearest grid column to each section point, on the unit sphere
try:
    from scipy.spatial import cKDTree
    def _xyz(lo, la):
        lo, la = np.radians(lo), np.radians(la)
        return np.stack([np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)], -1)
    tree = cKDTree(_xyz(xl.ravel(), xa.ravel()))
    flat = tree.query(_xyz(lon_s, lat_s))[1]
    jj, ii = np.unravel_index(flat, xl.shape)
except ImportError:                                  # same answer, slower
    jj, ii = [], []
    for lo, la in zip(lon_s, lat_s):
        j, i = np.unravel_index(np.argmin((xl - lo)**2 + (xa - la)**2), xl.shape)
        jj.append(j); ii.append(i)
    jj, ii = np.array(jj), np.array(ii)

if jj.min() < 1 or ii.min() < 1 or jj.max() > xl.shape[0]-2 or ii.max() > xl.shape[1]-2:
    raise SystemExit('section runs off the CONUS404 domain -- move the centre '
                     'or shorten --halflen')

# load only the bounding slab the section needs (+1 for the staggered edges)
j0, j1 = int(jj.min()), int(jj.max()) + 1
i0, i1 = int(ii.min()), int(ii.max()) + 1
sl  = dict(Time=0, south_north=slice(j0, j1+1), west_east=slice(i0, i1+1))
slu = dict(Time=0, south_north=slice(j0, j1+1), west_east_stag=slice(i0, i1+2))
slv = dict(Time=0, south_north_stag=slice(j0, j1+2), west_east=slice(i0, i1+1))
um, vm = uv_to_mass(D.U.isel(**slu).values, D.V.isel(**slv).values)
jr, ir = jj - j0, ii - i0

u  = um[:, jr, ir]
v  = vm[:, jr, ir]
tk = D.TK.isel(**sl).values[:, jr, ir]
pr = D.P.isel(**sl).values[:, jr, ir]
zs = D.Z.isel(**sl, bottom_top_stag=slice(None)).values[:, jr, ir]
z  = 0.5*(zs[:-1] + zs[1:])                          # staggered -> mass levels
th = tk*(1e5/pr)**0.286
terr = zs[0]

# wind projected on the section: +x is the --azim direction, cross is 90 deg left
along =  u*np.sin(az) + v*np.cos(az)
cross = -u*np.cos(az) + v*np.sin(az)
if a.shade == 'along':
    fld, flab = along, f'wind along section, {a.azim:.0f}$^\\circ$ (m s$^{{-1}}$)'
elif a.shade == 'cross':
    fld, flab = cross, f'wind across section (m s$^{{-1}}$)'
elif a.shade == 'speed':
    fld, flab = np.sqrt(u**2 + v**2), 'wind speed (m s$^{-1}$)'
else:
    ws = D.W.isel(**sl).values[:, jr, ir]
    fld, flab = 0.5*(ws[:-1] + ws[1:]), 'w (m s$^{-1}$)'

D2   = np.tile(d, (z.shape[0], 1))
zbot = a.zbot if a.zbot is not None else terr.min() - 200.
out  = a.out or f'xsec_{a.lat:.2f}N{abs(a.lon):.2f}W_az{a.azim:.0f}_{tt[:10]}.png'

# --------------------------------------------------------------------- figure
if a.shade == 'w':
    vmax = max(np.abs(fld).max(), 0.5)
    lv, cmap = np.linspace(-vmax, vmax, 41), 'RdBu_r'
else:
    lv, cmap = np.arange(-4, 52, 2), 'RdYlBu_r'

fig, ax = plt.subplots(figsize=(13.5, 7.2))
cf = ax.contourf(D2, z, fld, levels=lv, cmap=cmap, extend='both')
ct = ax.contour(D2, z, th, levels=np.arange(200, 500, 2), colors='k', linewidths=0.6)
ax.clabel(ct, levels=np.arange(200, 500, 8), fmt='%d', fontsize=8)
ax.contour(D2, z, fld, levels=[0], colors='magenta', linewidths=2.0)
if a.shade != 'w':
    ax.contour(D2, z, fld, levels=[15], colors='white', linewidths=1.4, linestyles='--')
ax.fill_between(d, zbot, terr, color='0.25', zorder=5)
ax.plot(d, terr, color='k', lw=1.2, zorder=6)
ax.axvline(0, color='0.3', lw=0.8, ls=':', zorder=7)

# ---- locate the low-level jet and the decelerated layer above its lee slope
if not a.no_auto_annot and a.shade in ('along', 'speed'):
    agl = z - terr[None, :]
    jet = np.unravel_index(np.argmax(np.where(agl < 2500, fld, -1e9)), fld.shape)
    jd, jz, jU = d[jet[1]], z[jet], fld[jet]
    m = (z > jz + 2000) & (z < 9500) & (np.abs(D2 - jd) < 0.6*a.halflen/2.5)
    if m.any():
        stg = np.unravel_index(np.nanargmin(np.where(m, fld, np.nan)), fld.shape)
        sd, sz, sU = d[stg[1]], z[stg], fld[stg]
        dthdz = np.gradient(th, axis=0)/np.gradient(z, axis=0)
        up    = (z > sz - 1500) & (z < sz + 1500) & (D2 < d[0] + 0.15*2*a.halflen)
        amb   = np.nanmean(dthdz[up]) if up.any() else np.nan
        ax.annotate(f'decelerated / breaking layer\n{sU:.0f} m s$^{{-1}}$,  '
                    f'd$\\theta$/dz = {dthdz[stg]:.4f} vs {amb:.4f} K m$^{{-1}}$ upstream',
                    xy=(sd, sz), xytext=(sd - 0.30*a.halflen, min(sz + 2400, a.ztop - 700)),
                    ha='center', fontsize=9, color='navy',
                    arrowprops=dict(arrowstyle='->', lw=1.2, color='navy'))
        print('decel layer   : %.1f m/s at %+.0f km, z=%.0f m ASL (%.0f m above jet)'
              % (sU, sd, sz, sz - jz))
        print('  dtheta/dz there %.4f K/m vs %.4f upstream' % (dthdz[stg], amb))
    ax.annotate(f'low-level jet\n{jU:.0f} m s$^{{-1}}$', xy=(jd, jz),
                xytext=(min(jd + 0.15*a.halflen, d[-1] - 0.06*a.halflen), jz + 1500),
                ha='center', fontsize=9, color='darkred',
                arrowprops=dict(arrowstyle='->', lw=1.2, color='darkred'))
    print('low-level jet : %.1f m/s at %+.0f km, z=%.0f m ASL (%.0f m AGL)'
          % (jU, jd, jz, jz - terr[jet[1]]))

for s in [q for q in a.annot.split(';') if q.strip()]:
    kk, zz, txt = s.split(',', 2)
    kk, zz = float(kk), float(zz)
    ax.annotate(txt, xy=(kk, zz), xytext=(kk, zz + 1900), ha='center', fontsize=9,
                arrowprops=dict(arrowstyle='->', lw=1.0))
if a.vline:
    kk, txt = a.vline.split(',', 1)
    ax.axvline(float(kk), color='k', lw=1.1, ls=':', zorder=7)
    ax.text(float(kk) - 0.01*a.halflen, a.ztop - 250, txt, rotation=90, va='top',
            ha='right', fontsize=8.5, zorder=7)

ax.set_xlim(d[0], d[-1]); ax.set_ylim(zbot, a.ztop)
ax.set_xlabel(f'Distance from {abs(a.lat):.2f}$^\\circ${"N" if a.lat>=0 else "S"}, '
              f'{abs(a.lon):.2f}$^\\circ${"W" if a.lon<0 else "E"} along '
              f'{a.azim:.0f}$^\\circ$ (km)')
ax.set_ylabel('Height (m ASL)')
ax.set_title(f'CONUS404 (WRF 4 km)  {tt[:10]} {tt[11:13]}Z   '
             f'section {2*a.halflen:.0f} km, azimuth {a.azim:.0f}$^\\circ$\n'
             f'shading: {flab};  contours: $\\theta$ every 2 K'
             + ('' if a.shade == 'w' else ';  dashed white: 15 m s$^{-1}$')
             + ';  magenta: 0', fontsize=12)
cb = fig.colorbar(cf, ax=ax, pad=0.015); cb.set_label(flab)
fig.tight_layout(); fig.savefig(out, dpi=150, bbox_inches='tight')

print('wrote', out)
print('ends: %.3f,%.3f  ->  %.3f,%.3f  (%.0f km, azim %.0f deg, %d pts, ~%.1f km spacing)'
      % (lon_s[0], lat_s[0], lon_s[-1], lat_s[-1], 2*a.halflen, a.azim, a.npts,
         2*a.halflen/(a.npts-1)))
print('terrain: max %.0f m at %+.0f km   min %.0f m at %+.0f km'
      % (terr.max(), d[terr.argmax()], terr.min(), d[terr.argmin()]))
print('shaded field (%s): %.1f to %.1f m/s   any < 0: %s'
      % (a.shade, fld.min(), fld.max(), bool((fld < 0).any())))
