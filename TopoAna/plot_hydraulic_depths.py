# %% Hydraulic lid depths, 2021-12-30 18Z  -- paste as one notebook cell
#
# Four lid types from hydraulic_lids.py. UCRIT and SCORER are (nrdg, ncol), so
# each column is reduced to its LOWEST lid over ridges; JUMP_UP / JUMP_DOWN are
# already per column. Re-running the cell reuses P unless FILE/SMOOTH change.
#
# Two things to know when reading the maps:
#   * UCRIT tends to sit just above whatever zmin you choose, because UBM_RDG is
#     weak in the boundary layer in most columns at this hour. Raising zmin moves
#     the whole field up with it; the real information is WHERE no lid is found
#     (grey x, e.g. the windy Front Range) rather than the height itself.
#   * zmin='mxdis' gives each ridge its own floor, and "lowest over ridges" then
#     favours the ridge with the SMALLEST obstacle. NRIDGE restricts the reduction
#     to the leading slots, which is what makes a per-ridge 'mxdis' floor usable.
#   * ridge slots are ORDERED BY MXDIS*CLNGT, descending (verified exactly, in all
#     15749 ridge columns). So slots 0..NRIDGE-1 ARE the NRIDGE most significant
#     ridges -- do NOT select on MXDIS alone: 40.7% of entries with MXDIS>0 have
#     CLNGT=0 and hence EFFGW_RDG=0, and in 58.4% of columns the single tallest
#     ridge is one of those degenerate zero-crest-length entries.
import numpy as np, matplotlib.pyplot as plt
import cartopy.crs as ccrs, cartopy.feature as cfeature
import hydraulic_lids as hl

CASE   = 'ERA5-era5-2021-12-Rw050-Aw50-v311-MarshallFire'
FILE   = f'/glade/derecho/scratch/juliob/archive/GW_UnitTest/{CASE}/{CASE}.h.2021-12-30-64800.nc'
SMOOTH = 1.0                      # Gaussian sigma on U, in model levels, for l^2
BOX    = (-125., -100., 31., 49.) # lon0, lon1, lat0, lat1
MXMIN  = 200.                     # only columns with a real ridge
SHARED_CB = False                 # True: one 0..ZMAX_CB scale for all four panels
ZMAX_CB   = 5000.
NRIDGE = 4                        # reduce over the leading NRIDGE slots only
                                  # (slots are sorted by MXDIS*CLNGT, descending)

# u_thresh = 0.0 is a TRUE critical line (UBM_RDG is sign-oriented positive in the
# source layer, so < 0 is genuine reversal). 5.0 is a near-critical proxy and is
# what every number quoted so far used. zmin_ucrit/'mxdis' starts each ridge above
# its own obstacle, since a critical line below the crest cannot cap flow over it.
KW = dict(u_thresh=5.0, jump_thresh=2.0e-7, zmin=100., zmax=8000.,
          min_depth=200., zmin_scorer=800., zmin_ucrit='mxdis')

if 'P' not in globals() or P.attrs.get('_src') != (FILE, SMOOTH):
    P = hl.hydraulic_profiles(FILE, itime=0, smooth_levels=SMOOTH)
    P.attrs['_src'] = (FILE, SMOOTH)
L = hl.find_lids(P, **KW)

lon = np.where(P.lon.values > 180, P.lon.values - 360, P.lon.values)
lat = P.lat.values
mx  = P['MXDIS'].values[0]                                   # (nrdg, ncol)
sel = np.where((np.nanmax(mx, axis=0) > MXMIN) &
               (lon >= BOX[0]) & (lon <= BOX[1]) &
               (lat >= BOX[2]) & (lat <= BOX[3]))[0]

import xarray as _xr
_cl = _xr.open_dataset(FILE)['CLNGT_RDG'].isel(time=0).values   # == tiles CLNGT
keep = np.zeros(mx.shape, bool)
keep[:NRIDGE] = True
keep &= (mx > 0) & (_cl > 0)       # drop zero-crest-length (EFFGW_RDG = 0) slots

def lowest(name):
    """Lid height per column: lowest over the kept ridges, where per-ridge."""
    v = L[f'Z_{name}'].values[0]
    if v.ndim == 2:                                          # (nrdg, ncol)
        v = np.nanmin(np.where(keep & np.isfinite(v), v, np.inf), axis=0)
        v = np.where(np.isfinite(v), v, np.nan)
    return v

NAMES = [('UCRIT',     r'UBM_RDG < %g m s$^{-1}$' % KW['u_thresh']),
         ('JUMP_UP',   r'+d$N^2$/dz > %.0e   (inversion)' % KW['jump_thresh']),
         ('JUMP_DOWN', r'$-$d$N^2$/dz > %.0e   (trapping)' % KW['jump_thresh']),
         ('SCORER',    r'$l^2 < 0$   (above %g m)' % KW['zmin_scorer'])]

fig, axs = plt.subplots(2, 2, figsize=(14, 9.8),
                        subplot_kw={'projection': ccrs.PlateCarree()},
                        constrained_layout=True)
for ax, (name, sub) in zip(axs.ravel(), NAMES):
    z, = [lowest(name)[sel]]
    ok = np.isfinite(z)
    ax.add_feature(cfeature.STATES, lw=0.35, edgecolor='0.55')
    ax.coastlines(resolution='50m', lw=0.6)
    ax.plot(lon[sel][~ok], lat[sel][~ok], 'x', ms=3.5, color='0.72',
            transform=ccrs.PlateCarree())        # ridge column, no lid found
    if SHARED_CB:
        vmin, vmax = 0., ZMAX_CB
    elif ok.sum():
        vmin, vmax = np.nanpercentile(z[ok], [2, 98])
        if vmax <= vmin:
            vmin, vmax = vmin - 1, vmax + 1
    else:
        vmin, vmax = 0., 1.
    sc = ax.scatter(lon[sel][ok], lat[sel][ok], c=z[ok], s=26, marker='s',
                    cmap='viridis', vmin=vmin, vmax=vmax,
                    transform=ccrs.PlateCarree())
    ax.set_extent(BOX, crs=ccrs.PlateCarree())
    ax.gridlines(draw_labels=False, lw=0.3, color='0.7')
    ax.set_title(f'{name}    {sub}\n'
                 f'found in {ok.sum()} of {sel.size} ridge columns'
                 + ('' if ok.sum() == 0 else
                    f'   median {np.nanmedian(z):,.0f} m'), fontsize=10)
    if not SHARED_CB:
        cb = fig.colorbar(sc, ax=ax, shrink=0.80, pad=0.02, extend='both')
        cb.set_label('m above ground', fontsize=8)
        cb.ax.tick_params(labelsize=8)
if SHARED_CB:
    cb = fig.colorbar(sc, ax=axs, orientation='horizontal', shrink=0.45,
                      pad=0.02, extend='max')
    cb.set_label('lowest lid height above ground (m)')
fig.suptitle(f'Hydraulic lid depths (lowest over ridges)   {CASE}   2021-12-30 18Z\n'
             f'smooth={SMOOTH:g} lev   min_depth={KW["min_depth"]:g} m   '
             f'zmin={KW["zmin"]:g} m  (ucrit {KW["zmin_ucrit"]}, '
             f'scorer {KW["zmin_scorer"]:g} m)   zmax={KW["zmax"]:g} m   '
             f'leading {NRIDGE} ridge slots (CLNGT>0)\n'
             f'grey x = ridge column, no lid found',
             fontsize=12)
