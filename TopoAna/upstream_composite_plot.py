"""Plot Boulder vs upstream composites from upstream_composite.py."""
# paths: source lives in TopoAna, generated output in untracked_output/
DATA = '/glade/work/juliob/myPythonTools/TopoAna/untracked_output'          # .npz / .txt inputs
FIGS = '/glade/work/juliob/myPythonTools/TopoAna/untracked_output/misc_png' # figures
import numpy as np, matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
B=DATA
z=np.load(f'{DATA}/upstream_composite.npz')
SITES=[('BOU_Boulder','Boulder (lee)','tab:red'),
       ('DIV_W_Divide','W of Divide','tab:purple'),
       ('UP40_upstream','upstream 107W/40N','tab:green'),
       ('YAM_Yampa','Yampa','tab:olive'),
       ('GJT_GrandJct','Grand Junction','tab:blue')]
fig,axs=plt.subplots(1,3,figsize=(15.5,7.6),sharey=True)
for key,lab,c in SITES:
    ze=np.nanmean(z['cl_'+key+'_Z'],axis=0)/1000.
    zu=np.r_[ze,ze[-1]+(ze[-1]-ze[-2])]
    Ne=np.sqrt(np.clip(np.nanmean(z['ev_'+key+'_N2'],axis=0),0,None))
    Nc=np.sqrt(np.clip(np.nanmean(z['cl_'+key+'_N2'],axis=0),0,None))
    Ue=np.nanmean(z['ev_'+key+'_U'],axis=0); Uc=np.nanmean(z['cl_'+key+'_U'],axis=0)
    axs[0].plot(Ne,ze,color=c,lw=2.2,label=lab)
    axs[0].plot(Nc,ze,color=c,lw=1.0,ls='--',alpha=.6)
    axs[1].plot(Ue,zu,color=c,lw=2.2,label=lab)
    axs[1].plot(Uc,zu,color=c,lw=1.0,ls='--',alpha=.6)
    axs[2].plot(Ue-Uc,zu,color=c,lw=2.2,label=lab)
axs[0].set_xlabel('N  (s$^{-1}$)'); axs[0].set_title('Brunt-Vaisala frequency\nsolid = events, dashed = January mean')
axs[1].set_xlabel('U  (m s$^{-1}$)'); axs[1].set_title('Zonal wind')
axs[2].set_xlabel(r'$\Delta$U  (m s$^{-1}$)'); axs[2].set_title('event $-$ climatology')
axs[1].axvline(0,color='0.5',lw=.8); axs[2].axvline(0,color='0.5',lw=.8)
for a in axs: a.grid(alpha=.3); a.set_ylim(1.4,12)
axs[0].set_xlim(0.004,0.030); axs[0].set_ylabel('height (km ASL)'); axs[0].legend(fontsize=9)
fig.suptitle('CONUS404: Boulder January windstorm composite (>20 m/s, n=637) vs upstream sites\n'
             'same event hours at every site; climatology n=500',fontsize=13)
fig.tight_layout(rect=[0,0,1,0.92])
fig.savefig(f'{FIGS}/upstream_composite.png',dpi=140,bbox_inches='tight')
print('wrote upstream_composite.png')
