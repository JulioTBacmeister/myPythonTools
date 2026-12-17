"""Plot the coarse-graining scale sweep from coarse_composite.py."""
# paths: source lives in TopoAna, generated output in untracked_output/
DATA = '/glade/work/juliob/myPythonTools/TopoAna/untracked_output'          # .npz / .txt inputs
FIGS = '/glade/work/juliob/myPythonTools/TopoAna/untracked_output/misc_png' # figures
import numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
B=DATA
z=np.load(f'{DATA}/coarse_composite.npz')
SC=[('BOU_010',10),('BOU_025',25),('BOU_050',50),('BOU_100',100),('BOU_150',150)]
cols=plt.cm.viridis(np.linspace(0,.85,len(SC)))

def prof(nm):
    zr=np.nanmean(z['cl_'+nm+'_Z'],axis=0); zu=np.r_[zr,zr[-1]+(zr[-1]-zr[-2])]
    Ne=np.sqrt(np.clip(np.nanmean(z['ev_'+nm+'_N2'],axis=0),0,None))
    Nc=np.sqrt(np.clip(np.nanmean(z['cl_'+nm+'_N2'],axis=0),0,None))
    return zr/1000.,zu/1000.,Ne,Nc,np.nanmean(z['ev_'+nm+'_U'],axis=0),np.nanmean(z['cl_'+nm+'_U'],axis=0)

fig,axs=plt.subplots(1,4,figsize=(19,7.6),sharey=True)
for (nm,Lk),c in zip(SC,cols):
    zr,zu,Ne,Nc,Ue,Uc=prof(nm)
    axs[0].plot(Ne,zr,color=c,lw=2.2,label=f'{Lk} km')
    axs[0].plot(Nc,zr,color=c,lw=1.0,ls='--',alpha=.6)
    axs[1].plot(Ne/Nc,zr,color=c,lw=2.2)
    axs[2].plot(Ue,zu,color=c,lw=2.2); axs[2].plot(Uc,zu,color=c,lw=1.0,ls='--',alpha=.6)
    axs[3].plot(Ue-Uc,zu,color=c,lw=2.2)
zr,zu,Ne,Nc,Ue,Uc=prof('UPS_100')
axs[2].plot(Ue,zu,color='tab:red',lw=1.8,ls=':',label='upstream 100 km')
axs[3].plot(Ue-Uc,zu,color='tab:red',lw=1.8,ls=':')
axs[0].set_xlabel('N  (s$^{-1}$)'); axs[0].set_title('N\nsolid = events, dashed = climatology')
axs[1].set_xlabel('N event / N climatology'); axs[1].set_title('stability ratio\n(removes the terrain-mixing bias)')
axs[1].axvline(1,color='0.5',lw=.8)
axs[2].set_xlabel('U  (m s$^{-1}$)'); axs[2].set_title('zonal wind'); axs[2].legend(fontsize=9)
axs[3].set_xlabel(r'$\Delta$U  (m s$^{-1}$)'); axs[3].set_title('event $-$ climatology')
for a in (axs[2],axs[3]): a.axvline(0,color='0.5',lw=.8)
for a in axs: a.grid(alpha=.3); a.set_ylim(1.4,9)
axs[0].legend(fontsize=9,title='box size'); axs[0].set_ylabel('height (km ASL)')
fig.suptitle('CONUS404 coarse-grained toward GCM column scale: Boulder January windstorm composite\n'
             '637 events vs 500 January hours, averaged at constant model level',fontsize=13)
fig.tight_layout(rect=[0,0,1,0.92]); fig.savefig(f'{FIGS}/coarse_composite.png',dpi=140,bbox_inches='tight')

L=[s[1] for s in SC]
Um=[];dU=[];zU=[];Nr=[]
for nm,_ in SC:
    zr,zu,Ne,Nc,Ue,Uc=prof(nm); w=(zu<6); wN=(zr<6)
    k=int(np.nanargmax(np.where(w,Ue,-9e9))); kn=int(np.nanargmax(np.where(wN,Ne,-9e9)))
    Um.append(Ue[k]); dU.append((Ue-Uc)[k]); zU.append(zu[k]); Nr.append((Ne/Nc)[kn])
fig2,ax=plt.subplots(1,4,figsize=(16,4.2))
for a,(y,t,yl) in zip(ax,[(Um,'peak event U','m s$^{-1}$'),(dU,r'peak $\Delta$U','m s$^{-1}$'),
                          (zU,'height of U max','km ASL'),(Nr,'N event / N climo at its max','ratio')]):
    a.plot(L,y,'o-',color='tab:blue',lw=2); a.set_xscale('log'); a.set_xticks(L)
    a.set_xticklabels([str(x) for x in L]); a.set_xlabel('box size (km)')
    a.set_title(t,fontsize=11); a.set_ylabel(yl); a.grid(alpha=.3)
fig2.suptitle('How the windstorm signature degrades with averaging scale',fontsize=12)
fig2.tight_layout(rect=[0,0,1,0.90]); fig2.savefig(f'{FIGS}/coarse_scaling.png',dpi=140,bbox_inches='tight')
print('wrote coarse_composite.png and coarse_scaling.png')
