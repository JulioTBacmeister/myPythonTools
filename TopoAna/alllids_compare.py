"""Compare all FOUR lids separately, end to end on the Marshall case."""
import json, warnings, numpy as np, time, sys, os
sys.path.insert(0,'/glade/work/juliob/myPythonTools/TopoAna')
os.chdir('/glade/work/juliob/myPythonTools/TopoAna')
warnings.filterwarnings('ignore')
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
import hydraulic_froude as hf, paint_tiles_nc as Pti
_OUT = open('/glade/work/juliob/myPythonTools/TopoAna/alllids_results.txt','w')
def _log(*a):
    t=' '.join(str(x) for x in a).replace('@@@','').strip()
    print('@@@', t); _OUT.write(t+chr(10)); _OUT.flush()
from scipy.ndimage import gaussian_filter

nb = json.load(open('HydraulicAnalog.ipynb'))
G = {'__name__': '__main__'}
for i in range(8):                      # setup .. Cell 5.3 (defines UBM_MIN, MXDIS_MIN, HYD_BOOST)
    exec(''.join(nb['cells'][i]['source']), G)

P, L = G['P'], G['L']
real, mxd, ubsrc = G['real'], G['mxd'], G['ubsrc']
hwdth, nsrc, rho, Tsrc = G['hwdth'], G['nsrc'], G['rho'], G['Tsrc']
taudsw, nrdg = G['taudsw'], G['nrdg']
ncol = real.shape[1]

# ---- build MIN of the four lids, broadcasting the two column-wide ones -----
col = lambda n: np.broadcast_to(L[n].values[:, None, :], (1, nrdg, ncol))
stack = np.stack([L['Z_UCRIT'].values, L['Z_SCORER'].values,
                  col('Z_JUMP_UP'), col('Z_JUMP_DOWN')])
MIN4 = np.nanmin(np.where(np.isfinite(stack), stack, np.inf), axis=0)
MIN4 = np.where(np.isfinite(MIN4), MIN4, np.nan)

def hydraulics(lid):
    """Repeat Cell 5.1's masking for an arbitrary lid, then 5.2 and 5.3."""
    Fr = hf.hydraulic_froude(P, L, G['fileN'], lid=lid, c_fac=G['C_FAC'])
    g = lambda n: np.array(Fr[n].values[0], dtype=float)
    H, U0, C, F0, M, MC = g('H'), g('U0'), g('C'), g('F0'), g('M'), g('MC')
    REG = np.array(Fr['REGIME'].values[0])
    for a in (H, U0, C, F0, M, MC):
        a[~real] = np.nan
    REG = np.where(real, REG, 0)
    rev = np.isfinite(U0) & (U0 < 0.)
    for a in (H, U0, C, F0, M, MC):
        a[rev] = np.nan
    REG = np.where(rev, 0, REG)
    qual = (REG == 3) & (ubsrc > G['UBM_MIN']) & (mxd > G['MXDIS_MIN']) & real
    fac  = np.where(qual, G['HYD_BOOST'], 1.)
    dl   = np.sqrt(hwdth*(fac*taudsw)/(rho*nsrc*ubsrc))
    return dict(H=H, F0=F0, M=M, MC=MC, REG=REG, qual=qual, uprm=nsrc*dl)

LIDS = ('UCRIT', 'JUMP_UP', 'JUMP_DOWN', 'SCORER')
runs = {k: hydraulics(k) for k in LIDS}

lon = np.where(G['lonc'] > 180, G['lonc']-360, G['lonc']); lat = G['latc']
BOX = {'WY': (-108.5,-105.5,40.8,44.0), 'CO': (-107.0,-104.5,38.5,40.8)}
_log('@@@ %-8s %8s %8s %8s %8s | %7s %7s | %s' % ('lid','H_med','F0_med','M_med','MC_med','ridges','cells','WY/CO cells'))
for nm, r in runs.items():
    k = np.isfinite(r['H'])
    wy, co = [np.where((lon>=b[0])&(lon<=b[1])&(lat>=b[2])&(lat<=b[3]))[0] for b in BOX.values()]
    _log('@@@ %-8s %8.0f %8.3f %8.3f %8.3f | %7d %7d | %d / %d' % (
        nm, np.nanmedian(r['H'][k]), np.nanmedian(r['F0'][k]), np.nanmedian(r['M'][k]),
        np.nanmedian(r['MC'][k]), r['qual'].sum(), r['qual'].any(axis=0).sum(),
        r['qual'][:, wy].any(axis=0).sum(), r['qual'][:, co].any(axis=0).sum()))

# ---- paint, map, score -----------------------------------------------------
for i in (8, 9, 10):                     # Cell 6 (paint), Cell 7 (cube topo), Cell 8 (mappers)
    exec(''.join(nb['cells'][i]['source']), G)
tg = Pti.load_tiles_nc(G['X'].bnd_topo, ncube=3000, grid_length_scale=3.3)
pk = dict(shape='rectangle', width_scale=2.0, verbose=False, ir_range=(0, nrdg),
          side='downwind', usrc=G['usrc'], vsrc=G['vsrc'], modulation='ramp_downwind')
mc = G['mapper_cs']
for nm, r in runs.items():
    r['wrf'] = np.nan_to_num(mc.cs_to_wrf(np.nan_to_num(Pti.paint_tiles_nc(r['uprm'], tg, **pk))), nan=0.0)

sig = 5
cw = gaussian_filter(G['cwsp_wrf'], sigma=sig); yw = gaussian_filter(G['wsp_c404'], sigma=sig)
dt = gaussian_filter(G['devtopo_wrf'], sigma=sig)
up = gaussian_filter(G['uprm_wrf'], sigma=sig)
lon0,lon1,lat0,lat1 = G['BOX_REGION']
inbox = (G['xlong']>=lon0)&(G['xlong']<=lon1)&(G['xlat']>=lat0)&(G['xlat']<=lat1)
m = (np.abs(dt) > 300.) & inbox
def stats(x, y):
    sl, ic = np.polyfit(x, y, 1)
    return dict(r=round(float(np.corrcoef(x,y)[0,1]),3), bias=round(float(np.mean(x-y)),2),
                rmse=round(float(np.sqrt(np.mean((x-y)**2))),2), slope=round(float(sl),3))
ENH = G['ENH']; y = yw[m]
_log('@@@')
_log('@@@ Front Range, |dev topo| > 300 m, %d points, vs CONUS404:' % m.sum())
_log('@@@   %-26s %s' % ('CAM-SE only', stats(cw[m], y)))
_log('@@@   %-26s %s' % ('+ %.1f uprm (standard)' % ENH, stats((cw+ENH*up)[m], y)))
for nm, r in runs.items():
    s = gaussian_filter(r['wrf'], sigma=sig)
    _log('@@@   %-26s %s' % ('+ %.1f uprm_hyd [%s]' % (ENH, nm), stats((cw+ENH*s)[m], y)))

# ---- six-panel wind figure: baseline, the four lids, WRF ------------------
import cartopy.crs as ccrs, cartopy.feature as cfeature
lv = np.linspace(0, 30, 41)
for bx, tag in ((G['BOX_REGION'], 'FrontRange'), ((-111.,-103.,37.,45.), 'WY_CO')):
    fig, axs = plt.subplots(2, 3, figsize=(19, 11),
                            subplot_kw={'projection': ccrs.PlateCarree()},
                            constrained_layout=True)
    flds = [G['cwsp_wrf']] + [G['cwsp_wrf'] + ENH*runs[k]['wrf'] for k in LIDS] + [G['wsp_c404']]
    tits = ['Mapped CAM-SE wind speed'] + [f'+ {ENH} x uprm_hyd  [{k} lid]' for k in LIDS] \
           + ['WRF CONUS404 wind speed']
    for ax, f, t in zip(axs.ravel(), flds, tits):
        cf = ax.contourf(G['xlong'], G['xlat'], np.ma.masked_invalid(f), levels=lv,
                         cmap='OrRd', extend='max', transform=ccrs.PlateCarree())
        ax.coastlines(resolution='50m', linewidth=0.7)
        ax.add_feature(cfeature.STATES.with_scale('50m'), linewidth=0.35, edgecolor='0.5')
        ax.set_extent(bx, crs=ccrs.PlateCarree()); ax.set_title(t, fontsize=12)
    cb = fig.colorbar(cf, ax=axs, orientation='horizontal', shrink=0.30, pad=0.03)
    cb.set_label(r'Wind speed (m s$^{-1}$)')
    fig.suptitle(f"Marshall Fire {G['EVENT']:%Y-%m-%d %H}Z   each lid separately   ({tag})",
                 fontsize=15)
    fig.savefig(f'/glade/work/juliob/myPythonTools/TopoAna/alllids_{tag}.png', dpi=130,
                bbox_inches='tight')
    plt.close(fig)

# ---- where each lid fires: qualifying cells, one panel per lid ------------
fig, axs = plt.subplots(2, 2, figsize=(16, 10),
                        subplot_kw={'projection': ccrs.PlateCarree()},
                        constrained_layout=True)
anyridge = real.any(axis=0)
for ax, k in zip(axs.ravel(), LIDS):
    r = runs[k]; cell = r['qual'].any(axis=0)
    u = np.where(r['qual'], ubsrc, np.nan)
    umax = np.where(np.isfinite(u).any(axis=0), np.nanmax(u, axis=0), np.nan)
    ax.coastlines(resolution='50m', linewidth=0.6)
    ax.add_feature(cfeature.STATES.with_scale('50m'), linewidth=0.3, edgecolor='0.65')
    ax.plot(lon[anyridge & ~cell], lat[anyridge & ~cell], '.', ms=1.2, color='0.80',
            transform=ccrs.PlateCarree())
    if cell.sum():
        sc = ax.scatter(lon[cell], lat[cell], c=umax[cell], s=30, marker='s', cmap='plasma',
                        vmin=5, vmax=22, transform=ccrs.PlateCarree())
        fig.colorbar(sc, ax=ax, shrink=0.75, pad=0.02).set_label('max UBMSRC_RDG (m s$^{-1}$)',
                                                                 fontsize=8)
    ax.set_extent((-125., -100., 31., 49.), crs=ccrs.PlateCarree())
    ax.set_title(f'{k}:  {int(cell.sum())} cells, {int(r["qual"].sum())} ridges', fontsize=12)
fig.suptitle(f"Cells with a ridge going supercritical, by lid   "
             f"{G['EVENT']:%Y-%m-%d %H}Z   (grey = ridge-bearing cell, no transition)",
             fontsize=14)
fig.savefig('/glade/work/juliob/myPythonTools/TopoAna/alllids_cells.png', dpi=130,
            bbox_inches='tight')
plt.close(fig)
_log('@@@ figures: alllids_FrontRange.png, alllids_WY_CO.png, alllids_cells.png in TopoAna')
