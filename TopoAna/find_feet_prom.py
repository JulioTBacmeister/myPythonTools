"""
find_feet.py -- candidate ridge feet, walking outward from the central peak node.

Works on any node list: the rnodes nodes (xnodes_list[:nnode], hnodes_list[:nnode])
or the refined list from refine_nodes.refine_profile (out['x'], out['h']).

A node is a candidate foot when, moving OUT from the central peak,
  'min'  : it is a local minimum (lower than both neighbouring nodes), or
  'flat' : the slope of the segment just beyond it (further out) has magnitude
           below  frac * (largest slope magnitude anywhere in the profile),
           and the slope magnitude has been at or above that level somewhere
           between the peak and this node -- i.e. the slope has FALLEN below it.
           (A crest that starts flat does not trigger at once.)
If neither happens before the last node, the last node is returned as 'end'
(the profile ran out: a truncated ridge).

    from find_feet import find_feet
    F = find_feet(x, h, xcen=None, frac=0.05, prune=True)
    F['peak']                     # index of the central peak node
    F['left'], F['right']         # all candidates, in outward order:
                                  #   list of (node index, x, h, reason), pruned so
                                  #   each foot is no higher than those nearer the peak
    F['left_all'], F['right_all']   # the same before pruning
    F['foot_left'], F['foot_right']   # the first candidate on each side
    F['threshold']                # frac * max |slope|
"""
import numpy as np

__all__ = ["find_feet"]


def _central_peak(x, h, xcen):
    """Local-maximum node closest to xcen (ties -> higher). Falls back to the highest node."""
    n = len(x)
    peaks = [k for k in range(1, n - 1) if h[k] > h[k - 1] and h[k] > h[k + 1]]
    if not peaks:
        return int(np.argmax(h))
    d = [abs(x[k] - xcen) for k in peaks]
    dmin = min(d)
    near = [k for k, dk in zip(peaks, d) if dk == dmin]
    return max(near, key=lambda k: h[k])


def find_feet(x, h, xcen=None, frac=0.05, prune=True):
    """
    x, h  : node positions and heights (only real nodes, no padding)
    xcen  : position the central peak should be nearest to; default is halfway
            between the first and last node (the window centre)
    frac  : flatness threshold as a fraction of the largest slope magnitude (0.05 = 5%)
    prune : drop any foot that is higher than the lowest foot between it and the
            peak, so each side's list steps downward going out. The unpruned
            lists are always returned as 'left_all' / 'right_all'.
    """
    x = np.asarray(x, dtype=float)
    h = np.asarray(h, dtype=float)
    n = len(x)
    if xcen is None:
        xcen = 0.5 * (x[0] + x[-1])

    dxs = np.diff(x)
    slope = np.where(dxs != 0, np.diff(h) / np.where(dxs != 0, dxs, 1.0), np.nan)
    mag = np.abs(slope)                      # segment k joins node k and node k+1
    thr = frac * np.nanmax(mag) if np.any(np.isfinite(mag)) else 0.0

    c = _central_peak(x, h, xcen)

    def walk(step):
        out = []
        seen_steep = False
        j = c
        while True:
            seg_in = j - 1 if step > 0 else j       # segment between j and the node inward
            if j != c and np.isfinite(mag[seg_in]) and mag[seg_in] >= thr:
                seen_steep = True
            nxt = j + step
            if nxt < 0 or nxt > n - 1:              # j is the last node on this side
                if j != c and not out:
                    out.append((j, x[j], h[j], "end"))
                break
            if j != c:
                seg_out = j if step > 0 else j - 1  # segment between j and the node outward
                prv = j - step
                if h[j] < h[prv] and h[j] < h[nxt]:
                    out.append((j, x[j], h[j], "min"))
                elif seen_steep and np.isfinite(mag[seg_out]) and mag[seg_out] < thr:
                    out.append((j, x[j], h[j], "flat"))
                    seen_steep = False              # a new 'flat' needs the slope to steepen first
            j = nxt
        return out

    def descending(cands):
        """Drop any foot higher than the lowest foot kept between it and the peak."""
        kept, lowest = [], np.inf
        for cand in cands:                          # cands are in outward order
            if cand[2] <= lowest:
                kept.append(cand)
                lowest = cand[2]
        return kept

    left_all, right_all = walk(-1), walk(+1)
    left, right = (descending(left_all), descending(right_all)) if prune else (left_all, right_all)
    return {
        "peak": c,
        "left": left,
        "right": right,
        "left_all": left_all,
        "right_all": right_all,
        "foot_left": left[0] if left else None,
        "foot_right": right[0] if right else None,
        "threshold": thr,
        "slope": slope,
        "xmidpt": 0.5 * (x[:-1] + x[1:]),
    }
