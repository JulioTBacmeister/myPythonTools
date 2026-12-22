"""
Cross-section of SAAG (South America Affinity Group, WRF 4 km) 3-D output along
any straight line on the sphere.  The South-American sibling of wrf_xsec_gen.py
(CONUS404): same picture, same conventions.

You give a date+time, a centre point, an azimuth and a half-length in km; the
section runs that many km in BOTH directions from the centre.

    azim   degrees clockwise from north, pointing toward the +x end of the plot
             0 = S -> N     90 = W -> E     135 = NW -> SE     180 = N -> S

Shading (shade=):
    along  horizontal wind ALONG the section, positive toward the +x end
           (the cross-barrier wind when the section is drawn across a ridge)
    cross  component 90 deg to the LEFT of the section direction
    speed  total horizontal wind speed
    w      vertical velocity
Contours are potential temperature every 2 K.  Magenta = zero line of the
shaded field; dashed white = 15 m/s.

From a notebook
---------------
    from saag_xsec import saag_xsec, saag_inspect
    saag_inspect('2016-08-20 18')                  # what is in the file?
    fig, ax, X = saag_xsec('2016-08-20 18', lon=-69.5, lat=-32.8,
                           azim=90, halflen=250)
    # X is a dict with the section arrays (d, z, along, cross, th, terr, ...)

From a terminal
---------------
    python saag_xsec.py 2016-08-20_18 --lon -69.5 --lat -32.8 --azim 90 --halflen 250
    python saag_xsec.py 2016-08-20_18 --inspect

Where the data are (NCAR GDEX dataset d616000, historical run 2000-2021):
    <root>/hist3D/YYYYMM/wrf3d_d01_YYYY-MM-DD_HHMMSS.nc     3-hourly, 60 levels
    <root>/INVARIANT/wrfconstants_SAAG.nc                   XLAT, XLONG, HGT
The 3-D files are 3-hourly (00, 03, ... 21Z); other hours snap to the nearest.

Two things this does that wrf_xsec_gen.py does not:
  * U and V in WRF files are relative to the model GRID, not to east/north.
    Here they are rotated to true east/north before projecting on the section.
    The rotation angle is measured from the lat/lon of neighbouring grid points,
    so no projection formula (and no sign convention) is involved.
  * Variable names and staggering are detected from the file, because the 3-D
    variable list could not be checked in advance.  saag_inspect() prints it.
"""
import os
import glob
import datetime as _dt
import numpy as np
import xarray as xr

R_EARTH = 6371.0                                     # km
G0 = 9.81

# first one that exists is used; override with root=
ROOTS = ('/glade/campaign/collections/gdex/data/d616000',
         '/glade/campaign/collections/rda/data/d616000',
         '/gdex/data/d616000')


# --------------------------------------------------------------------- files
def _parse_when(when):
    """Accept a datetime or 'YYYY-MM-DD HH', 'YYYY-MM-DD_HH', 'YYYY-MM-DDTHH[:MM[:SS]]'."""
    if isinstance(when, _dt.datetime):
        t = when
    else:
        s = str(when).strip().replace('T', ' ').replace('_', ' ')
        for fmt in ('%Y-%m-%d %H:%M:%S', '%Y-%m-%d %H:%M', '%Y-%m-%d %H', '%Y-%m-%d'):
            try:
                t = _dt.datetime.strptime(s, fmt)
                break
            except ValueError:
                pass
        else:
            raise ValueError(f'cannot read date/time "{when}" -- use e.g. "2016-08-20 18"')
    return t


def _snap3(t):
    """Nearest 3-hourly time (the 3-D files are 00, 03, ... 21Z)."""
    h = (t - _dt.datetime(t.year, t.month, t.day)).total_seconds()/3600.
    return _dt.datetime(t.year, t.month, t.day) + _dt.timedelta(hours=3*round(h/3.))


def _find_root(root=None):
    for r in ([root] if root else ROOTS):
        if os.path.isdir(r):
            return r
    raise FileNotFoundError('SAAG directory not found. Tried:\n  '
                            + '\n  '.join([root] if root else ROOTS)
                            + '\nPass root="/path/to/d616000".')


def _find_file(root, names, subdirs):
    """Look in the expected places first, then up to 3 directory levels down."""
    for sub in subdirs:
        for n in names:
            f = os.path.join(root, sub, n)
            if os.path.isfile(f):
                return f
    for depth in range(4):
        for n in names:
            hits = glob.glob(os.path.join(root, *(['*']*depth), n))
            if hits:
                return sorted(hits)[0]
    raise FileNotFoundError(f'none of {names} found under {root}')


def saag_paths(when, root=None):
    """Return (file3d, constants_file, time_actually_used)."""
    t = _snap3(_parse_when(when))
    root = _find_root(root)
    day, ym = t.strftime('%Y-%m-%d'), t.strftime('%Y%m')
    names = [f'wrf3d_d01_{day}_{t:%H%M%S}.nc', f'wrf3d_d01_{day}_{t:%H:%M:%S}.nc']
    f3 = _find_file(root, names, [f'hist3D/{ym}', f'hist3D/{t.year}', f'wrf3d/{ym}', ym])
    fc = _find_file(root, ['wrfconstants_SAAG.nc', 'wrfconstants*.nc'], ['INVARIANT'])
    return f3, fc, t


def saag_inspect(when, root=None):
    """Print the paths and every variable in the 3-D file (name, dims, units)."""
    f3, fc, t = saag_paths(when, root)
    print('3-D file :', f3)
    print('constants:', fc)
    D = xr.open_dataset(f3)
    print('dimensions:', dict(D.sizes))
    for k, v in D.variables.items():
        print(f'  {k:10s} {str(v.dims):55s} {v.attrs.get("units", ""):10s} '
              f'{v.attrs.get("description", v.attrs.get("long_name", ""))}')
    D.close()


# ---------------------------------------------------------- reading a slab
def _first(D, names):
    for n in names:
        if n in D.variables:
            return n
    return None


def _slab(D, name, j0, j1, i0, i1):
    """
    Read D[name] over mass-point rows j0..j1 and columns i0..i1 (inclusive) and
    return it on mass points in the horizontal: (nz, ny, nx), or (ny, nx).
    Horizontal staggering is detected from the dimension names and removed.
    The vertical is returned as it is in the file.
    """
    v = D[name]
    sel = {}
    xd = yd = zd = None
    for dim in v.dims:
        if dim.lower() == 'time':
            sel[dim] = 0
        elif dim.startswith('west_east'):
            xd = dim
            sel[dim] = slice(i0, i1 + (2 if dim.endswith('_stag') else 1))
        elif dim.startswith('south_north'):
            yd = dim
            sel[dim] = slice(j0, j1 + (2 if dim.endswith('_stag') else 1))
        elif dim.startswith('bottom_top'):
            zd = dim
    v = v.isel(**sel)
    v = v.transpose(*([zd] if zd else []), yd, xd)
    A = np.asarray(v.values, dtype='f8')
    if xd.endswith('_stag'):
        A = 0.5*(A[..., :, :-1] + A[..., :, 1:])
    if yd.endswith('_stag'):
        A = 0.5*(A[..., :-1, :] + A[..., 1:, :])
    return A


def _to_mass_levels(A, nz):
    """Average a field on nz+1 interface levels to the nz mass levels."""
    return 0.5*(A[:-1] + A[1:]) if A.shape[0] == nz + 1 else A


def _xyz(lo, la):
    lo, la = np.radians(lo), np.radians(la)
    return np.stack([np.cos(la)*np.cos(lo), np.cos(la)*np.sin(lo), np.sin(la)], -1)


# ------------------------------------------------------------ the section
def saag_section(when, lon, lat, azim=90., halflen=150., npts=None, root=None,
                 need_w=False, verbose=True):
    """
    Extract the section.  Returns a dict:
        d (km, npts)            distance from the centre, + toward azim
        lon, lat (npts)         the section points
        z (nz, npts)            height of mass levels, m ASL
        terr (npts)             terrain height, m
        u, v (nz, npts)         TRUE eastward / northward wind
        along, cross            wind along the section / 90 deg to its left
        th, tk, p               potential temperature, temperature, pressure
        w                       vertical velocity (only if need_w)
        time, file              what was actually read
    """
    f3, fc, t = saag_paths(when, root)
    if verbose:
        t_req = _parse_when(when)
        if t != t_req:
            print(f'3-D files are 3-hourly: using {t:%Y-%m-%d %HZ} for the requested {t_req:%Y-%m-%d %H:%MZ}')
        print('reading', f3)

    # great-circle destination; negative distance runs the other way
    if npts is None:
        npts = max(101, int(round(2*halflen/2.)) + 1)          # ~2 km spacing
    az = np.radians(azim)
    d = np.linspace(-halflen, halflen, npts)
    dl = d/R_EARTH
    la1, lo1 = np.radians(lat), np.radians(lon)
    lat_s = np.arcsin(np.sin(la1)*np.cos(dl) + np.cos(la1)*np.sin(dl)*np.cos(az))
    lon_s = lo1 + np.arctan2(np.sin(az)*np.sin(dl)*np.cos(la1),
                             np.cos(dl) - np.sin(la1)*np.sin(lat_s))
    lat_s, lon_s = np.degrees(lat_s), (np.degrees(lon_s) + 180.) % 360. - 180.

    # grid geometry from the constants file
    C = xr.open_dataset(fc)
    xl = np.squeeze(C.XLONG.values).astype('f8')
    xa = np.squeeze(C.XLAT.values).astype('f8')
    ny, nx = xl.shape

    from scipy.spatial import cKDTree
    dist, flat = cKDTree(_xyz(xl.ravel(), xa.ravel())).query(_xyz(lon_s, lat_s))
    jj, ii = np.unravel_index(flat, xl.shape)
    off = (dist*R_EARTH > 6.) | (jj < 1) | (ii < 1) | (jj > ny - 2) | (ii > nx - 2)
    if off.any():
        raise ValueError('section runs off the SAAG domain (%d of %d points) -- '
                         'move the centre or shorten halflen' % (off.sum(), npts))

    # angle of the grid x-axis, counter-clockwise from true east, at each column
    dlo = (xl[jj, ii + 1] - xl[jj, ii - 1] + 180.) % 360. - 180.
    dla = xa[jj, ii + 1] - xa[jj, ii - 1]
    rot = np.arctan2(dla, dlo*np.cos(np.radians(xa[jj, ii])))

    # the bounding slab the section needs
    j0, j1, i0, i1 = int(jj.min()), int(jj.max()), int(ii.min()), int(ii.max())
    jr, ir = jj - j0, ii - i0
    D = xr.open_dataset(f3)

    def col(name):
        return _slab(D, name, j0, j1, i0, i1)[..., jr, ir]

    nU, nV = _first(D, ('U', 'UA')), _first(D, ('V', 'VA'))
    if nU is None or nV is None:
        raise KeyError('no U/V in the 3-D file -- run saag_inspect() to see what is there')
    ug, vg = col(nU), col(nV)                          # grid-relative
    nz = ug.shape[0]
    u = ug*np.cos(rot) - vg*np.sin(rot)                # true eastward
    v = ug*np.sin(rot) + vg*np.cos(rot)                # true northward

    # height of the levels (m).  wrf3d 'Z' is labelled m2 s-2 in CONUS404 but
    # holds metres; a model top above 60 km can only be a geopotential.
    nZ = _first(D, ('Z', 'GEOHGT', 'GHT', 'Z_AGL'))
    if nZ:
        zs = col(nZ)
    elif 'PH' in D.variables:
        zs = col('PH')
        zs = zs + (col('PHB') if 'PHB' in D.variables
                   else _slab(C, 'PHB', j0, j1, i0, i1)[..., jr, ir])
    else:
        raise KeyError('no height field (Z or PH) in the 3-D file -- run saag_inspect()')
    if np.nanmax(zs) > 6.e4:
        zs = zs/G0
    if zs.shape[0] == nz + 1:
        terr = zs[0].copy()
    else:
        terr = _slab(C, 'HGT', j0, j1, i0, i1)[jr, ir]
    z = _to_mass_levels(zs, nz)

    # pressure (Pa): full pressure, or perturbation + base state
    nP = _first(D, ('P', 'PRES', 'PRESSURE'))
    p = col(nP) if nP else None
    if p is not None and 'PB' in D.variables:
        p = p + col('PB')
    if p is not None and np.nanmax(p) < 2000.:         # hPa -> Pa
        p = p*100.

    # temperature: TK is temperature (K).  A bare 'T' in WRF is potential
    # temperature minus 300 K; told apart by its description and its size.
    nT = _first(D, ('TK', 'TEMP', 'T', 'TH', 'THETA'))
    if nT is None:
        raise KeyError('no temperature field in the 3-D file -- run saag_inspect()')
    tt = col(nT)
    desc = str(D[nT].attrs.get('description', '')).lower()
    if nT in ('TH', 'THETA') or 'potential' in desc or np.nanmin(tt) < 150.:
        th = tt + (300. if np.nanmin(tt) < 150. else 0.)
        tk = th*(p/1.e5)**0.286 if p is not None else None
    else:
        if p is None:
            raise KeyError('temperature found but no pressure, so no theta -- run saag_inspect()')
        tk = tt
        th = tk*(1.e5/p)**0.286

    X = dict(d=d, lon=lon_s, lat=lat_s, z=z, terr=terr, u=u, v=v, th=th, tk=tk, p=p,
             along=u*np.sin(az) + v*np.cos(az),
             cross=-u*np.cos(az) + v*np.sin(az),
             azim=azim, halflen=halflen, lon0=lon, lat0=lat, time=t, file=f3,
             rot_deg=np.degrees(rot))
    if need_w:
        nW = _first(D, ('W', 'WA'))
        if nW is None:
            raise KeyError('no W in the 3-D file -- run saag_inspect()')
        X['w'] = _to_mass_levels(col(nW), nz)
    D.close(); C.close()
    return X


# ------------------------------------------------------------- the figure
def saag_xsec(when, lon, lat, azim=90., halflen=150., shade='along',
              ztop=12000., zbot=None, out=None, auto_annot=True,
              npts=None, root=None, levels=None, verbose=False):
    """
    Plot the section.  Returns (fig, ax, X) with X the dict from saag_section().

    when     'YYYY-MM-DD HH' (or a datetime); snapped to the nearest 3-hourly file
    lon,lat  centre of the section (deg E, deg N; both negative for most of S. America)
    azim     deg clockwise from north toward the +x end (90 = west to east)
    halflen  km on each side of the centre
    shade    'along' | 'cross' | 'speed' | 'w'
    out      file name for a PNG; None = do not save
    """
    import matplotlib.pyplot as plt

    X = saag_section(when, lon, lat, azim, halflen, npts, root,
                     need_w=(shade == 'w'), verbose=verbose)
    d, z, th, terr, t = X['d'], X['z'], X['th'], X['terr'], X['time']
    if shade == 'along':
        fld, flab = X['along'], f'wind along section, {azim:.0f}$^\\circ$ (m s$^{{-1}}$)'
    elif shade == 'cross':
        fld, flab = X['cross'], 'wind across section (m s$^{-1}$)'
    elif shade == 'speed':
        fld, flab = np.hypot(X['u'], X['v']), 'wind speed (m s$^{-1}$)'
    elif shade == 'w':
        fld, flab = X['w'], 'w (m s$^{-1}$)'
    else:
        raise ValueError("shade must be 'along', 'cross', 'speed' or 'w'")

    D2 = np.tile(d, (z.shape[0], 1))
    if zbot is None:
        zbot = terr.min() - 200.
    if levels is not None:
        lv, cmap = levels, ('RdBu_r' if shade == 'w' else 'RdYlBu_r')
    elif shade == 'w':
        vmax = max(np.abs(fld).max(), 0.5)
        lv, cmap = np.linspace(-vmax, vmax, 41), 'RdBu_r'
    else:
        lv, cmap = np.arange(-4, 52, 2), 'RdYlBu_r'

    fig, ax = plt.subplots(figsize=(13.5, 7.2))
    cf = ax.contourf(D2, z, fld, levels=lv, cmap=cmap, extend='both')
    ct = ax.contour(D2, z, th, levels=np.arange(200, 500, 2), colors='k', linewidths=0.6)
    ax.clabel(ct, levels=np.arange(200, 500, 8), fmt='%d', fontsize=8)
    if fld.min() < 0 < fld.max():
        ax.contour(D2, z, fld, levels=[0], colors='magenta', linewidths=2.0)
    if shade != 'w' and fld.min() < 15 < fld.max():
        ax.contour(D2, z, fld, levels=[15], colors='white', linewidths=1.4, linestyles='--')
    ax.fill_between(d, zbot, terr, color='0.25', zorder=5)
    ax.plot(d, terr, color='k', lw=1.2, zorder=6)
    ax.axvline(0, color='0.3', lw=0.8, ls=':', zorder=7)

    # low-level jet and the decelerated layer above its lee slope (as for CONUS404)
    if auto_annot and shade in ('along', 'speed'):
        agl = z - terr[None, :]
        jet = np.unravel_index(np.argmax(np.where(agl < 2500, fld, -1e9)), fld.shape)
        jd, jz, jU = d[jet[1]], z[jet], fld[jet]
        m = (z > jz + 2000) & (z < 9500) & (np.abs(D2 - jd) < 0.6*halflen/2.5)
        if m.any():
            stg = np.unravel_index(np.nanargmin(np.where(m, fld, np.nan)), fld.shape)
            sd, sz, sU = d[stg[1]], z[stg], fld[stg]
            dthdz = np.gradient(th, axis=0)/np.gradient(z, axis=0)
            up = (z > sz - 1500) & (z < sz + 1500) & (D2 < d[0] + 0.15*2*halflen)
            amb = np.nanmean(dthdz[up]) if up.any() else np.nan
            ax.annotate(f'decelerated / breaking layer\n{sU:.0f} m s$^{{-1}}$,  '
                        f'd$\\theta$/dz = {dthdz[stg]:.4f} vs {amb:.4f} K m$^{{-1}}$ upstream',
                        xy=(sd, sz), xytext=(sd - 0.30*halflen, min(sz + 2400, ztop - 700)),
                        ha='center', fontsize=9, color='navy',
                        arrowprops=dict(arrowstyle='->', lw=1.2, color='navy'))
            if verbose:
                print('decel layer   : %.1f m/s at %+.0f km, z=%.0f m ASL (%.0f m above jet)'
                      % (sU, sd, sz, sz - jz))
        ax.annotate(f'low-level jet\n{jU:.0f} m s$^{{-1}}$', xy=(jd, jz),
                    xytext=(min(jd + 0.15*halflen, d[-1] - 0.06*halflen), jz + 1500),
                    ha='center', fontsize=9, color='darkred',
                    arrowprops=dict(arrowstyle='->', lw=1.2, color='darkred'))
        if verbose:
            print('low-level jet : %.1f m/s at %+.0f km, z=%.0f m ASL (%.0f m AGL)'
                  % (jU, jd, jz, jz - terr[jet[1]]))

    ax.set_xlim(d[0], d[-1]); ax.set_ylim(zbot, ztop)
    ax.set_xlabel(f'Distance from {abs(lat):.2f}$^\\circ${"N" if lat >= 0 else "S"}, '
                  f'{abs(lon):.2f}$^\\circ${"W" if lon < 0 else "E"} along {azim:.0f}$^\\circ$ (km)')
    ax.set_ylabel('Height (m ASL)')
    ax.set_title(f'SAAG (WRF 4 km)  {t:%Y-%m-%d %H}Z   '
                 f'section {2*halflen:.0f} km, azimuth {azim:.0f}$^\\circ$\n'
                 f'shading: {flab};  contours: $\\theta$ every 2 K'
                 + ('' if shade == 'w' else ';  dashed white: 15 m s$^{-1}$')
                 + ';  magenta: 0', fontsize=12)
    cb = fig.colorbar(cf, ax=ax, pad=0.015); cb.set_label(flab)
    fig.tight_layout()
    if out:
        fig.savefig(out, dpi=150, bbox_inches='tight')

    if verbose:
        if out:
            print('wrote', out)
        print('ends: %.3f,%.3f  ->  %.3f,%.3f  (%.0f km, azim %.0f deg, %d pts)'
              % (X['lon'][0], X['lat'][0], X['lon'][-1], X['lat'][-1], 2*halflen, azim, len(d)))
        print('terrain: max %.0f m at %+.0f km   min %.0f m at %+.0f km'
              % (terr.max(), d[terr.argmax()], terr.min(), d[terr.argmin()]))
        print('grid-to-earth wind rotation along the section: %.1f to %.1f deg'
              % (X['rot_deg'].min(), X['rot_deg'].max()))
        print('shaded field (%s): %.1f to %.1f' % (shade, fld.min(), fld.max()))
    return fig, ax, X


if __name__ == '__main__':
    import argparse
    import matplotlib
    matplotlib.use('Agg')                 # only when run as a script, never on import
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('when', help='YYYY-MM-DD_HH')
    p.add_argument('--lon', type=float, help='centre longitude (deg E; -70 = 70W)')
    p.add_argument('--lat', type=float, help='centre latitude (deg N; -33 = 33S)')
    p.add_argument('--azim', type=float, default=90., help='deg CW from north toward +x')
    p.add_argument('--halflen', type=float, default=150., help='km each side of the centre')
    p.add_argument('--shade', default='along', choices=('along', 'cross', 'speed', 'w'))
    p.add_argument('--ztop', type=float, default=12000.)
    p.add_argument('--zbot', type=float, default=None)
    p.add_argument('--out', default=None)
    p.add_argument('--root', default=None, help='path to d616000 if not in a standard place')
    p.add_argument('--inspect', action='store_true', help='list the 3-D file contents and stop')
    a = p.parse_args()
    if a.inspect:
        saag_inspect(a.when, a.root)
    else:
        if a.lon is None or a.lat is None:
            p.error('--lon and --lat are required')
        t = _snap3(_parse_when(a.when))
        out = a.out or (f'saag_xsec_{abs(a.lat):.2f}{"N" if a.lat >= 0 else "S"}'
                        f'{abs(a.lon):.2f}{"W" if a.lon < 0 else "E"}_az{a.azim:.0f}_{t:%Y%m%d_%H}Z.png')
        saag_xsec(a.when, a.lon, a.lat, a.azim, a.halflen, a.shade, a.ztop, a.zbot,
                  out=out, root=a.root)