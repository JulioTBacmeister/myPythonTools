import numpy as np, xarray as xr
C='ERA5-era5-2021-12-Rw050-Aw50-v311-MarshallFire'
F=f'/glade/derecho/scratch/juliob/archive/GW_UnitTest/{C}/{C}.h.2021-12-30-64800.nc'
X=xr.open_dataset(F)
def a(n): 
    d=X[n]; return (d.isel(time=0) if 'time' in d.dims else d).values
lon=X.lon.values.copy(); lon=np.where(lon>180,lon-360,lon); lat=X.lat.values
taudsw=a('TAUDSW'); tauoro=a('TAUORO'); nsrc=a('NSRC_RDG'); ubsrc=a('UBMSRC_RDG')
hwdth=1000.*a('HWDTH_RDG'); mxd=a('MXDIS_RDG'); eff=a('EFFGW_RDG'); anixy=a('ANIXY_RDG')
usrc=a('USRC_RDG'); vsrc=a('VSRC_RDG')
print('long_names:', {n:X[n].attrs.get('long_name') for n in
      ('TAUDSW','TAUORO','NSRC_RDG','UBMSRC_RDG','EFFGW_RDG')})
nrdg=taudsw.shape[0]; print('nrdg',nrdg)

with np.errstate(all='ignore'):
    uprm=np.sqrt(nsrc*hwdth*taudsw/(1.0*ubsrc))

def region(name, box):
    lo0,lo1,la0,la1=box
    m=(lon>=lo0)&(lon<=lo1)&(lat>=la0)&(lat<=la1)
    # ridge-bearing columns only
    m &= (mxd[0,:]>200.)
    idx=np.where(m)[0]
    print(f'\n=== {name}  {box}   {idx.size} ridge columns (MXDIS_rdg1>200m) ===')
    if idx.size==0: return
    for lbl,f in (('MXDIS r1',mxd[0,idx]),('HWDTH_km r1',hwdth[0,idx]/1000),
                  ('NSRC r1',nsrc[0,idx]),('UBMSRC r1',ubsrc[0,idx]),
                  ('TAUORO r1',tauoro[0,idx]),('TAUDSW r1',taudsw[0,idx]),
                  ('uprm r1',uprm[0,idx]),('EFFGW r1',eff[0,idx]),
                  ('ANIXY r1',anixy[0,idx])):
        v=f[np.isfinite(f)]
        print(f'  {lbl:14s} min {np.min(v):10.4g}  med {np.median(v):10.4g}  '
              f'max {np.max(v):10.4g}   zero-frac {np.mean(np.abs(v)<1e-12):.2f}')
    # all ridges
    tz=taudsw[:,idx]; uz=uprm[:,idx]
    print(f'  ALL RIDGES: TAUDSW max {np.nanmax(tz):.4g}  frac==0 {np.mean(tz==0):.3f}')
    print(f'              uprm   max {np.nanmax(uz):.4g}  median(nonzero) '
          f'{np.median(uz[uz>0]) if (uz>0).any() else 0:.4g}')
    print(f'              TAUORO max {np.nanmax(tauoro[:,idx]):.4g}')
    # source wind direction
    u0,v0=usrc[0,idx],vsrc[0,idx]
    print(f'              |Usrc| med {np.median(np.sqrt(u0**2+v0**2)):.3g}  '
          f'UBMSRC med {np.median(ubsrc[0,idx]):.3g}')

region('SIERRA  (BOX_REGION)', (-123.,-116.,34.5,39.))
region('FRONT RANGE',          (-107.,-103.5,38.8,42.2))
