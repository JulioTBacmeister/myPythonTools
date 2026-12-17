"""Plot the Boulder January composites written by boulder_composite.py."""
# paths: source lives in TopoAna, generated output in untracked_output/
DATA = '/glade/work/juliob/myPythonTools/TopoAna/untracked_output'          # .npz / .txt inputs
FIGS = '/glade/work/juliob/myPythonTools/TopoAna/untracked_output/misc_png' # figures
import numpy as np, matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

NPZ = DATA + '/boulder_composite.npz'
OUT = FIGS + '/boulder_composite.png'
ZTOP = 12.0                                    # km ASL

z = np.load(NPZ)
N2e, Ue, Ze = z['N2e'], z['Ue'], z['Ze']
N2c, Uc, Zc = z['N2c'], z['Uc'], z['Zc']
Ne, Nc = np.sqrt(np.clip(N2e, 0, None)), np.sqrt(np.clip(N2c, 0, None))
zr = np.nanmean(Zc, axis=0)/1000.              # common vertical coordinate, km ASL
zu = zr                                        # U is on 50 levels, N on 49
zU = np.nanmean(Zc, axis=0); zU = np.r_[zU, zU[-1]+(zU[-1]-zU[-2])]/1000.

def band(ax, x, zz, c, lab):
    m = np.nanmean(x, axis=0)
    lo, hi = np.nanpercentile(x, [25, 75], axis=0)
    ax.fill_betweenx(zz, lo, hi, color=c, alpha=0.18, lw=0)
    ax.plot(m, zz, color=c, lw=2.2, label=lab)
    return m

fig, axs = plt.subplots(1, 4, figsize=(17, 7.4), sharey=True)
mNe = band(axs[0], Ne, zr, 'tab:red',  f'>20 m/s events (n={len(Ne)})')
mNc = band(axs[0], Nc, zr, 'tab:blue', f'January mean (n={len(Nc)})')
axs[0].set_xlabel('N  (s$^{-1}$)'); axs[0].set_title('Brunt-Vaisala frequency')
axs[0].legend(fontsize=9, loc='upper right')

mUe = band(axs[1], Ue, zU, 'tab:red',  'events')
mUc = band(axs[1], Uc, zU, 'tab:blue', 'January mean')
axs[1].set_xlabel('U  (m s$^{-1}$)'); axs[1].set_title('Zonal wind')
axs[1].axvline(0, color='0.5', lw=0.8)

axs[2].plot(mNe-mNc, zr, 'k', lw=2.2); axs[2].axvline(0, color='0.5', lw=0.8)
axs[2].set_xlabel(r'$\Delta$N  (s$^{-1}$)'); axs[2].set_title('event $-$ climatology')

axs[3].plot(mUe-mUc, zU, 'k', lw=2.2); axs[3].axvline(0, color='0.5', lw=0.8)
axs[3].set_xlabel(r'$\Delta$U  (m s$^{-1}$)'); axs[3].set_title('event $-$ climatology')

for ax in axs:
    ax.grid(alpha=.3); ax.set_ylim(np.nanmin(zr), ZTOP)
axs[0].set_ylabel('height (km ASL)')
fig.suptitle('CONUS404 near Boulder CO (18 cells within 10 km), all January 1980-2022\n'
             'composite for westerly surface wind > 20 m/s vs the January mean; '
             'shading = interquartile range', fontsize=13)
fig.tight_layout(rect=[0, 0, 1, 0.93])
fig.savefig(OUT, dpi=140, bbox_inches='tight')
print('wrote', OUT)

# a second figure: N^2 on a log axis, where lid structure shows up better
fig2, ax = plt.subplots(figsize=(6.4, 7.2))
ax.fill_betweenx(zr, *np.nanpercentile(N2e, [25, 75], axis=0), color='tab:red',  alpha=.18, lw=0)
ax.fill_betweenx(zr, *np.nanpercentile(N2c, [25, 75], axis=0), color='tab:blue', alpha=.18, lw=0)
ax.plot(np.nanmean(N2e, axis=0), zr, 'tab:red',  lw=2.2, label='>20 m/s events')
ax.plot(np.nanmean(N2c, axis=0), zr, 'tab:blue', lw=2.2, label='January mean')
ax.set_xscale('log'); ax.set_xlabel('$N^2$  (s$^{-2}$)'); ax.set_ylabel('height (km ASL)')
ax.set_ylim(np.nanmin(zr), ZTOP); ax.grid(alpha=.3); ax.legend(fontsize=9)
ax.set_title('$N^2$, log axis')
fig2.savefig(OUT.replace('.png', '_N2.png'), dpi=140, bbox_inches='tight')
print('wrote', OUT.replace('.png', '_N2.png'))
