import sys, numpy as np, xarray as xr, glob
sys.path.append('/glade/work/juliob')
sys.path.append('/glade/work/juliob/myPythonTools/TopoAna')
import paint_tiles_nc as Pti
from pathlib import Path

C='ERA5-era5-2021-12-Rw050-Aw50-v311-MarshallFire'
F=f'/glade/derecho/scratch/juliob/archive/GW_UnitTest/{C}/{C}.h.2021-12-30-64800.nc'
X=xr.open_dataset(F)
def a(n):
    d=X[n]; return (d.isel(time=0) if 'time' in d.dims else d).values
taudsw=a('TAUDSW'); nsrc=a('NSRC_RDG'); ubsrc=a('UBMSRC_RDG')
hwdth=1000.*a('HWDTH_RDG'); usrc=a('USRC_RDG'); vsrc=a('VSRC_RDG')
with np.errstate(all='ignore'):
    uprm=np.sqrt(nsrc*hwdth*taudsw/(1.0*ubsrc))
uprm=np.nan_to_num(uprm)
nrdg=taudsw.shape[0]

tg=Pti.load_tiles_nc(X.bnd_topo, ncube=3000, grid_length_scale=3.3)
td=str(Path(X.bnd_topo).parent); tf=sorted(glob.glob(f'{td}/topo*.nc'))[-1]
T=xr.open_dataset(tf); nc=int(np.sqrt(T.lat.size/6))
tlon=np.reshape(T.lon.values,(6,nc,nc)); tlon=np.where(tlon>180,tlon-360,tlon)
tlat=np.reshape(T.lat.values,(6,nc,nc))
raw=np.reshape((T['terr_dev']+T['terr_sm']).values,(6,nc,nc))

def box(b):
    lo0,lo1,la0,la1=b
    return (tlon>=lo0)&(tlon<=lo1)&(tlat>=la0)&(tlat<=la1)
SIERRA=box((-123.,-116.,34.5,39.)); FRONT=box((-107.,-103.5,38.8,42.2))
print('cube cells in Sierra box:',SIERRA.sum(),' Front Range box:',FRONT.sum())
print('max raw topo  Sierra %.0f m   Front Range %.0f m'%(raw[SIERRA].max(),raw[FRONT].max()))

def stat(f,m,lab):
    v=np.nan_to_num(f[m])
    nz=v[v>0]
    print(f'  {lab:34s} max {v.max():7.3f}  p99 {np.percentile(v,99):7.3f}  '
          f'mean {v.mean():7.3f}  frac>0 {(v>0).mean():.3f}  '
          f'med(>0) {np.median(nz) if nz.size else 0:7.3f}')

cases=[('ramp_downwind, width_scale=2.0  (notebook)','ramp_downwind',2.0),
       ('ramp_downwind, width_scale=1.0','ramp_downwind',1.0),
       ('cosine,        width_scale=1.0','cosine',1.0),
       ('uniform,       width_scale=1.0','uniform',1.0)]
for lab,mod,ws in cases:
    f=Pti.paint_tiles_nc(uprm,tg,shape='rectangle',width_scale=ws,verbose=False,
                         ir_range=(0,nrdg),side='downwind',usrc=usrc,vsrc=vsrc,
                         modulation=mod)
    print(lab)
    stat(f,SIERRA,'SIERRA'); stat(f,FRONT,'FRONT RANGE')
    del f
