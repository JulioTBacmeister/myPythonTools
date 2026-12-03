import numpy as np, xarray as xr
C='ERA5-era5-2021-12-Rw050-Aw50-v311-MarshallFire'
F=f'/glade/derecho/scratch/juliob/archive/GW_UnitTest/{C}/{C}.h.2021-12-30-64800.nc'
X=xr.open_dataset(F)
def a(n):
    d=X[n]; return (d.isel(time=0) if 'time' in d.dims else d).values
lon=X.lon.values.copy(); lon=np.where(lon>180,lon-360,lon); lat=X.lat.values
mxd=a('MXDIS_RDG'); ubsrc=a('UBMSRC_RDG'); usrc=a('USRC_RDG'); vsrc=a('VSRC_RDG')
U=a('U'); V=a('V'); ZM=a('ZM'); nsrc=a('NSRC_RDG')
wsp=np.sqrt(U**2+V**2)

def look(name, b):
    lo0,lo1,la0,la1=b
    m=(lon>=lo0)&(lon<=lo1)&(lat>=la0)&(lat<=la1)&(mxd[0,:]>200.)
    idx=np.where(m)[0]
    print(f'\n=== {name}: {idx.size} ridge columns ===')
    print(f'  MXDIS(r1) med {np.median(mxd[0,idx]):6.0f} m')
    # large-scale wind speed at several heights AGL
    for ztgt in (500.,1000.,2000.,3000.,5000.):
        vals=[]
        for i in idx:
            k=np.argmin(np.abs(ZM[:,i]-ztgt))
            vals.append(wsp[k,i])
        print(f'  |V| at {ztgt:5.0f} m AGL : med {np.median(vals):6.2f}  max {np.max(vals):6.2f} m/s')
    print(f'  --> UBMSRC_RDG(r1)   med {np.median(ubsrc[0,idx]):6.2f}  max {np.max(ubsrc[0,idx]):6.2f} m/s')
    sp=np.sqrt(usrc[0,idx]**2+vsrc[0,idx]**2)
    print(f'  --> |USRC,VSRC|(r1)  med {np.median(sp):6.2f}  max {np.max(sp):6.2f} m/s')
    print(f'      on-ridge fraction UBMSRC/|Usrc| med {np.median(ubsrc[0,idx]/np.maximum(sp,1e-6)):.3f}')
    print(f'  --> NSRC med {np.median(nsrc[0,idx]):.5f} s-1')

look('SIERRA',      (-123.,-116.,34.5,39.))
look('FRONT RANGE', (-107.,-103.5,38.8,42.2))

# WRF for reference
W=xr.open_dataset('/glade/campaign/collections/rda/data/d559000/wy2022/202112/wrf2d_d01_2021-12-30_18:00:00.nc')
import sys; sys.path.append('/glade/work/juliob')
xl=W.XLONG.values; xa=W.XLAT.values
if xl.ndim==3: xl,xa=xl[0],xa[0]
u10=W.U10.values; v10=W.V10.values
if u10.ndim==3: u10,v10=u10[0],v10[0]
sp10=np.sqrt(u10**2+v10**2)
hgt=W.HGT.values; hgt=hgt[0] if hgt.ndim==3 else hgt
for nm,b in (('SIERRA',(-123.,-116.,34.5,39.)),('FRONT RANGE',(-107.,-103.5,38.8,42.2))):
    lo0,lo1,la0,la1=b
    m=(xl>=lo0)&(xl<=lo1)&(xa>=la0)&(xa<=la1)
    crest=m&(hgt>2000.)
    print(f'\nWRF {nm}: |V10| in box med {np.median(sp10[m]):5.2f} p99 {np.percentile(sp10[m],99):5.2f}'
          f' | over terrain>2000m med {np.median(sp10[crest]):5.2f} p99 {np.percentile(sp10[crest],99):5.2f} m/s')
