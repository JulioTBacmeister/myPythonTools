"""
Extract Laramie-Range profile and ridge CSVs for the Marshall Fire case.
Read-only: opens history + bnd_topo files, writes two CSVs. Changes nothing else.
"""
import numpy as np, xarray as xr, pandas as pd, os

CASE = 'ERA5-era5-2021-12-Rw050-MarshallFire'
ADIR = f'/glade/derecho/scratch/juliob/archive/GW_UnitTest/{CASE}'
TOPO = ('/glade/work/juliob/Topo/NCARTopoJTB-fire/cases/'
        'ne30pg3_Sco100_Rw050_v202_rch1p0_e01/output/'
        'ne30pg3_gmted2010_modis_bedmachine_nc3000_Laplace0100_noleak_Rw050_'
        'greenlndantarcsgh30fac2.50_20260907_tiles.nc')
OUT = '/glade/work/juliob/myPythonTools/TopoAna'
G = 9.80616

# requested times 15/18/21Z do not exist (6-hourly output); nearest available bracket
TIMES = [('2021-12-30 12:00', f'{ADIR}/{CASE}.h.2021-12-30-43200.nc'),
         ('2021-12-30 18:00', f'{ADIR}/{CASE}.h.2021-12-30-64800.nc'),
         ('2021-12-31 00:00', f'{ADIR}/{CASE}.h.2021-12-31-00000.nc')]

TARGETS = [(-109.5, 40.8), (-108.5, 41.0), (-107.5, 41.2),
           (-106.5, 41.3), (-105.5, 41.4)]

X0 = xr.open_dataset(TIMES[1][1])
lon = X0.lon.values.copy(); lat = X0.lat.values
lon = np.where(lon > 180., lon - 360., lon)

# nearest ne30pg3 column to each requested (lon,lat), cos(lat)-weighted
cols = []
for tlon, tlat in TARGETS:
    d = ((lon - tlon)*np.cos(np.deg2rad(tlat)))**2 + (lat - tlat)**2
    i = int(np.argmin(d))
    cols.append(i)
    print(f'  target {tlon:7.1f},{tlat:5.1f} -> ncol {i:6d} at '
          f'{lon[i]:8.3f},{lat[i]:6.3f}  (dist {np.sqrt(d[i])*111:.1f} km)')
assert len(set(cols)) == len(cols), 'duplicate columns selected'

T = xr.open_dataset(TOPO)
tlon = T.lon.values.copy(); tlon = np.where(tlon > 180., tlon - 360., tlon)
assert T.sizes['ncol'] == X0.sizes['ncol'], 'bnd_topo ncol mismatch'
assert np.allclose(tlon[cols], lon[cols], atol=1e-4) and \
       np.allclose(T.lat.values[cols], lat[cols], atol=1e-4), 'grid ordering mismatch'
zsfc = T.PHIS.values[cols]/G
nlev = X0.sizes['level']

# ---------------- profiles ----------------
rows = []
for tlab, fn in TIMES:
    X = xr.open_dataset(fn)
    v = {n: X[n].isel(time=0).values[:, cols] for n in ('ZM', 'PMID', 'T', 'U', 'V')}
    for k in range(nlev):                       # k index 1..nlev, 1 = model top
        for c, i in enumerate(cols):
            p = float(v['PMID'][k, c])
            rows.append(dict(col=i, lon=round(float(lon[i]), 4),
                             lat=round(float(lat[i]), 4), time=tlab, lev=k + 1,
                             z_agl_m=float(v['ZM'][k, c]), z_sfc_m=float(zsfc[c]),
                             p_Pa=p, T_K=float(v['T'][k, c]),
                             theta_K=float(v['T'][k, c])*(1e5/p)**0.286,
                             U=float(v['U'][k, c]), V=float(v['V'][k, c])))
    X.close()
prof = pd.DataFrame(rows).sort_values(['time', 'lon', 'lev'])
prof.to_csv(f'{OUT}/laramie_profiles.csv', index=False, float_format='%.6g')
print('wrote laramie_profiles.csv', prof.shape)

# ---------------- ridges ----------------
NR = 10
base = {n: T[n].values[:NR, :][:, cols] for n in ('MXDIS', 'HWDTH', 'CLNGT', 'ANGLL')}
tv = {}
for tlab, fn in TIMES:
    X = xr.open_dataset(fn)
    for n in ('NSRC_RDG', 'UBMSRC_RDG', 'TAUDSW'):
        tv[(n, tlab)] = X[n].isel(time=0).values[:NR, :][:, cols]
    # sanity: static ridge fields in history should match bnd_topo
    for hn, bn in (('MXDIS_RDG', 'MXDIS'), ('HWDTH_RDG', 'HWDTH')):
        h = X[hn].isel(time=0).values[:NR, :][:, cols]
        if not np.allclose(h, base[bn], rtol=1e-3, atol=1e-3):
            print(f'  NOTE {hn} differs from bnd_topo {bn}: max |d| = '
                  f'{np.nanmax(np.abs(h - base[bn])):.4g}')
    X.close()

rows = []
for c, i in enumerate(cols):
    for r in range(NR):
        d = dict(col=i, ridge_index=r + 1,
                 MXDIS=float(base['MXDIS'][r, c]), HWDTH=float(base['HWDTH'][r, c]),
                 CLNGT=float(base['CLNGT'][r, c]), ANGLL=float(base['ANGLL'][r, c]))
        for n in ('NSRC_RDG', 'UBMSRC_RDG', 'TAUDSW'):
            for tlab, _ in TIMES:
                d[f'{n}_{tlab[5:10]}_{tlab[11:13]}Z'] = float(tv[(n, tlab)][r, c])
        rows.append(d)
rdg = pd.DataFrame(rows)
rdg.to_csv(f'{OUT}/laramie_ridges.csv', index=False, float_format='%.6g')
print('wrote laramie_ridges.csv', rdg.shape)
