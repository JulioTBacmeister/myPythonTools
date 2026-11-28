"""
scale1d.py  --  1-D Lindeberg ridge-scale selection on a single ridge profile.

The 1-D version of what --gauss_scales does in 2-D (smooth_topo_cube.F90):

  1. Smooth the profile with Gaussians of many widths sigma.
  2. At each width take the second derivative (curvature) of the smoothed profile.
     A ridge is where the curvature is negative (the profile bends downward).
  3. Multiply the curvature by sigma**(2*gamma), the "normalisation", and at every
     point pick the sigma where that normalised strength is largest.

With gamma = 0.75 a Gaussian-shaped ridge  h*exp(-x**2/(2*s0**2))  picks
sigma = s0 exactly at its crest (same as the 2-D code, where across the ridge
the problem is 1-D). The reported strength uses gamma = 1, as in the F90:
    strength = sigma**2 * (-curvature)  ~  0.354 * h   at the crest of that ridge.

Everything is in grid cells unless you pass dx (km per cell); then sigmas are
given and returned in km.

    from scale1d import scale_select_1d, ridge_profile
    prof = ridge_profile(List, ipk, extended=True)          # valid part only
    S = scale_select_1d(prof, dx=3.3356)
    S['sigma'], S['strength'], S['at_end'], S['R']          # per point / scale-space

Requires numpy and scipy.
"""
import numpy as np
from scipy.ndimage import gaussian_filter1d

__all__ = ["scale_select_1d", "scale_peaks", "ridge_profile", "default_sigmas"]


def default_sigmas(n_points, smin=1.0, n=30):
    """Geometric ladder of sigmas in CELLS, from smin to a quarter of the profile length."""
    smax = max(smin * 1.5, n_points / 4.0)
    return np.geomspace(smin, smax, n)


def scale_select_1d(prof, sigmas=None, dx=None, gamma=0.75, mode="nearest", refine=True):
    """
    Lindeberg scale selection along a 1-D profile.

    prof   : 1-D profile (only the valid points; see ridge_profile)
    sigmas : widths to try, in km if dx is given, else in cells (default: default_sigmas)
    dx     : km per cell (3.3356 at ncube=3000). None = work in cells.
    gamma  : normalisation power for SELECTING the scale (0.75 = Lindeberg ridge value)
    mode   : how the smoothing treats the profile ends ('nearest' repeats the end value)
    refine : interpolate between ladder values (parabola in log sigma) for a smooth answer

    Returns a dict:
      sigma    : selected scale at every point (0 where the profile never bends downward)
      strength : sigma**2 * (-curvature) at that scale, metres (gamma = 1 strength)
      at_end   : True where the pick is the smallest or largest sigma tried, i.e. the
                 normalised strength was still rising: the true scale lies outside the
                 ladder and the number is only a bound
      edge     : True where the selected 2*sigma reaches past either end of the profile,
                 so the smoothing there partly sees invented (repeated) values
      sigmas   : the ladder used (km or cells, as given)
      R        : (n_sigma, n_points) gamma-normalised strength, 0 where not ridge-like;
                 plot it with imshow to see the whole scale-space
    """
    prof = np.asarray(prof, dtype=float)
    npts = prof.size
    unit = 1.0 if dx is None else float(dx)
    sig_c = default_sigmas(npts) if sigmas is None else np.asarray(sigmas, float) / unit
    nsig = sig_c.size

    # curvature of the smoothed profile at every width: order=2 differentiates the
    # Gaussian itself, so smoothing and second derivative come in one step
    curv = np.stack([gaussian_filter1d(prof, s, order=2, mode=mode) for s in sig_c])
    ridge_like = curv < 0.0
    R = np.where(ridge_like, (sig_c[:, None] ** (2 * gamma)) * (-curv), 0.0)

    k = np.argmax(R, axis=0)                       # best ladder index per point
    cols = np.arange(npts)
    found = R[k, cols] > 0.0

    logs = np.log(sig_c)
    lsel = logs[k].copy()
    if refine and nsig >= 3:
        inner = found & (k > 0) & (k < nsig - 1)
        kk, cc = k[inner], cols[inner]
        y0, y1, y2 = R[kk - 1, cc], R[kk, cc], R[kk + 1, cc]
        den = y0 - 2 * y1 + y2
        step = np.where(den < 0, 0.5 * (y0 - y2) / np.where(den < 0, den, -1.0), 0.0)
        step = np.clip(step, -0.5, 0.5)
        h = np.diff(logs).mean()                   # ladder is geometric -> even in log
        lsel[inner] = logs[kk] + step * h
    sig_sel = np.where(found, np.exp(lsel), 0.0)   # cells

    # gamma = 1 strength at the selected width (recompute exactly at that width)
    strength = np.zeros(npts)
    for s in np.unique(np.round(sig_sel[found], 3)):
        pts = found & (np.round(sig_sel, 3) == s)
        c = gaussian_filter1d(prof, s, order=2, mode=mode)
        strength[pts] = (s ** 2) * (-c[pts])

    at_end = found & ((k == 0) | (k == nsig - 1))
    edge = found & ((cols - 2 * sig_sel < 0) | (cols + 2 * sig_sel > npts - 1))

    return {
        "sigma": sig_sel * unit,
        "strength": strength,
        "at_end": at_end,
        "edge": edge,
        "sigmas": sig_c * unit,
        "R": R,
    }


def scale_peaks(S, k):
    """
    Every sigma at which point k's normalised strength has a local maximum, largest
    strength first. More than one means competing scales at that point (e.g. a
    narrow crest on a broad massif); scale_select_1d reports only the strongest.
    Returns a list of (sigma, normalised strength).
    """
    R, s = S["R"][:, k], S["sigmas"]
    out = [(float(s[i]), float(R[i])) for i in range(1, len(s) - 1)
           if R[i] > 0 and R[i] >= R[i - 1] and R[i] > R[i + 1]]
    return sorted(out, key=lambda t: -t[1])


def ridge_profile(L, ipk, extended=False, profile_extend=2.0):
    """
    The VALID part of one ridgelet's profile from a Ridge_list (rdridgelist with
    profiles=True). ipk is 0-based.

    extended=False : rdg_profiles, the nswx+1 points the wedge is fitted to
    extended=True  : rdg_profiles_x as written by ANISO_ANA_3, half-width
                     min(PSW, max(nswx, round(profile_extend*nswx))) about index PSW,
                     so point k of the result sits k - half-width cells from the centre.
    (A face-edge ridgelet whose reach was shortened to fit the halo will show a
    few zeros at the ends; rare, and never with ynudge=0.)
    """
    n = int(L.NSWx_diag[ipk])
    if not extended:
        return np.asarray(L.rdg_profiles[ipk, :n + 1], dtype=float)
    m3 = min(L.PSW, max(n, int(np.floor(profile_extend * n + 0.5))))
    return np.asarray(L.rdg_profiles_x[ipk, L.PSW - m3:L.PSW + m3 + 1], dtype=float)