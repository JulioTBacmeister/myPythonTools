# Layer Froude number / critical-crest / lee-jet analysis for the Laramie Range, 30 Dec 2021.
# Usage: python laramie_hydraulic.py laramie_profiles.csv laramie_ridges.csv
import sys, numpy as np, pandas as pd
d = pd.read_csv(sys.argv[1]); r = pd.read_csv(sys.argv[2])
g = 9.81
r1 = r[r.ridge_index==1].set_index('col')
NTHR = 0.0100          # top of the stable layer: first level above the N maximum where N < NTHR

def crit_M(F):          # shallow-water: minimum obstacle/depth ratio for critical flow at the crest
    return 1 + 0.5*F**2 - 1.5*F**(2/3)

def lee_jet(q, gp, h):  # crest-critical flow descending a drop h: supercritical depth, speed, Froude, conjugate ratio
    hc = (q*q/gp)**(1/3); E = 1.5*hc + h
    lo, hi = 1e-3, hc                      # supercritical root of d + q^2/(2 g' d^2) = E lies below hc
    for _ in range(200):
        m = 0.5*(lo+hi)
        if m + q*q/(2*gp*m*m) > E: lo = m
        else: hi = m
    d1 = 0.5*(lo+hi); U1 = q/d1; F1 = U1/np.sqrt(gp*d1)
    return d1, U1, F1, 0.5*(np.sqrt(1+8*F1**2)-1)

rows = []
for (col, t), p in d.groupby(['col','time']):
    p = p.sort_values('z_agl_m'); p = p[p.z_agl_m < 9000]
    z = p.z_agl_m.values; th = p.theta_K.values; pr = p.p_Pa.values
    a = np.radians(r1.loc[col,'ANGLL'] - 90.)
    uc = p.U.values*np.sin(a) + p.V.values*np.cos(a)
    zm = 0.5*(z[1:]+z[:-1]); N2 = g/(0.5*(th[1:]+th[:-1]))*np.diff(th)/np.diff(z); N = np.sqrt(np.maximum(N2,0))
    sel = zm < 4000; imax = np.argmax(np.where(sel, N, -1))
    itop = imax + np.argmax(N[imax:] < NTHR)
    zi = zm[itop]
    low = z <= zi
    w = np.abs(np.gradient(pr))[low]                       # mass weights
    thbar = np.sum(th[low]*w)/w.sum(); Ubar = np.sum(uc[low]*w)/w.sum()
    thi = np.interp(zi, z, th); th0 = th[0]
    Nbar = np.sqrt(g/thbar*(thi-th0)/zi)
    gA = g*(thi-thbar)/thbar                               # layer-mean contrast (free upper surface)
    cA, cB, cC = np.sqrt(gA*zi), Nbar*zi, Nbar*zi/np.pi     # A: layer-mean, B: full jump (inversion), C: rigid lid
    # Scorer parameter (smoothed U) and evanescent layer above zi
    us = np.convolve(uc, np.ones(3)/3, mode='same'); us[0], us[-1] = uc[0], uc[-1]
    upp = np.gradient(np.gradient(us, z), z)
    N2z = np.interp(z, zm, N2)
    l2 = N2z/us**2 - upp/us
    above = (z > zi) & (z < 7000)
    l2min = l2[above].min(); zl2 = z[above][np.argmin(l2[above])]
    umin = uc[(z > zi) & (z < 7000)].min(); zumin = z[(z > zi) & (z < 7000)][np.argmin(uc[(z > zi) & (z < 7000)])]
    rows.append(dict(col=col, lon=p.lon.iloc[0], time=t[5:], zi=zi, dth=thi-th0, thi_minus_bar=thi-thbar, Nbar=Nbar,
                     Ubar=Ubar, FA=Ubar/cA, FB=Ubar/cB, FC=Ubar/cC, phase=Nbar*zi/Ubar,
                     umin=umin, zumin=zumin, l2min=l2min*1e6, zl2=zl2, gA=gA))
T = pd.DataFrame(rows)
pd.set_option('display.width', 200); pd.set_option('display.precision', 3)
print("Layer analysis (zi = top of stable layer, m AGL; Froude numbers with three wave-speed definitions):")
print(T[['col','lon','time','zi','dth','Nbar','Ubar','FA','FB','FC','phase','umin','zumin','l2min','zl2']].to_string(index=False))

print("\nCritical-crest test for the LARAMIE crossing (upstream state = column 32212, -106.5), ridge heights from the ridge file and the figure:")
for t in sorted(T.time.unique()):
    u = T[(T.col==32212)&(T.time==t)].iloc[0]
    for lab, F in (('A layer-mean', u.FA), ('B inversion', u.FB), ('C rigid lid', u.FC)):
        print(f"  {t}  {lab:13s} F0 {F:4.2f}  Mc {crit_M(F):5.3f}   M for h=413/600/784 m: "
              + " ".join(f"{h/u.zi:4.2f}{'*' if h/u.zi>crit_M(F) else ' '}" for h in (413,600,784)))
    q = u.Ubar*u.zi
    for h in (413, 600, 784):
        d1,U1,F1,rat = lee_jet(q, u.gA, h)
        print(f"        lee jet (model A, flux fixed, h={h}): depth {d1:5.0f} m, speed {U1:4.1f} m/s, Froude {F1:4.2f}, jump depth ratio {rat:4.2f}")