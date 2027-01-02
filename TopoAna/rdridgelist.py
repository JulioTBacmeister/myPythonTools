#!/usr/bin/env python3
"""
rdridgelist.py
==============

Reader for the ``Ridge_list_*.dat`` files written by ``find_ridges`` in
``ridge_ana.F90``.

Replaces the hand-unrolled sequence of ``f.read_record(...)`` calls with a
single record table generated from the Fortran write block, so that adding or
reordering a record upstream means editing one line here rather than
re-counting forty-nine calls.

Fortran writer (ridge_ana.F90, find_ridges, unit 31)::

    OPEN (unit = 31, file=ofile, form="UNFORMATTED")
    write(31) npeaks, NSW, PSW
    write(31) xs, ys, MyPanel, NSWx_diag
    write(31) mxvrx
    ... 49 records total ...
    write(31) hnodes_o
    CLOSE(31)

Shapes and orientation
----------------------
Per-ridge vectors are ``(npeaks,)``. The 2-D arrays are declared in Fortran as
``(n, npeaks)`` -- profile index first -- and are returned here transposed to
``(npeaks, n)``, so ``r.rdg_profiles[ipk]`` is one ridge's profile. That
matches how the arrays are normally used from Python and is what the previous
hand-written reader produced.

``n`` is ``PSW+1`` for the node/profile arrays, ``2*PSW+1`` for the extended
ones, and 3 for the wedge arrays.

Usage
-----
::

    from rdridgelist import rdridgelist, latest_ridge_list

    r = rdridgelist(latest_ridge_list(case_dir), verbose=True)
    print(r.npeaks, r.NSW, r.PSW)
    plt.plot(r.mxdis)
    plt.plot(r.rdg_profiles[1234])

By default only the small per-ridge vectors are read; the large profile arrays
are skipped. Pass ``profiles=True`` to load them -- they are several hundred MB
at ncube=3000.
"""

from __future__ import annotations

import glob
import os
import struct
from dataclasses import dataclass, field
from typing import BinaryIO

import numpy as np

__all__ = ["RidgeList", "rdridgelist", "latest_ridge_list", "F77SequentialReader"]


# ---------------------------------------------------------------------------
# Record table -- mirrors the write(31) block in find_ridges, in order.
#
# Each entry is (record_contents, load_by_default) where record_contents is a
# list of (name, dtype_code, shape_key). shape_key is:
#     'v'  -> (npeaks,)
#     'p'  -> (PSW+1,   npeaks)  transposed on return
#     'x'  -> (2*PSW+1, npeaks)  transposed on return
#     'w'  -> (3,       npeaks)  transposed on return
#     'q'  -> (5,       npeaks)  transposed on return
#     'h'  -> per-pass trajectory: (niter, npeaks), transposed on return, so
#             r.xspk_hist[ipk, pass]. niter is NOT in the header, so it is
#             inferred from the record length. Written only when ridge_iter>1.
#             Passes a ridgelet never reached hold -9999.
#     'n'  -> node list: (PSW+1, npeaks) in files written before Dec 21 2026,
#             (2*PSW+1, npeaks) after, when the list carries ANISO_ANA_3's
#             refined nodes. Resolved from the record length, so this module
#             reads both. NOTE the node POSITIONS also changed meaning then:
#             ridgescales' 1..nswx+1 basis before, CELL OFFSETS FROM CENTRE
#             after (same convention as xwedge3_list). Check the array width
#             (r.xnodes_list.shape[1]) to tell which you have.
# A record may hold several arrays, e.g. write(31) xs,ys,MyPanel,NSWx_diag.
# ---------------------------------------------------------------------------
RECORDS = [
    ([("xs", "f8", "v"), ("ys", "f8", "v"),
      ("MyPanel", "i4", "v"), ("NSWx_diag", "i4", "v")], True),
    ([("mxvrx", "f8", "v")], True),
    ([("bsvar", "f8", "v")], True),
    ([("mxdis", "f8", "v")], True),
    ([("anglx", "f8", "v")], True),
    ([("aniso", "f8", "v")], True),
    ([("mnslp", "f8", "v")], True),
    ([("angll", "f8", "v")], True),
    ([("xspk", "f8", "v"), ("xs01", "f8", "v")], True),
    ([("yspk", "f8", "v"), ("ys01", "f8", "v")], True),
    ([("mxds0", "f8", "v")], True),
    ([("mxds1", "f8", "v")], True),
    ([("sft0", "f8", "v")], True),
    ([("sft1", "f8", "v")], True),
    ([("hwdth", "f8", "v")], True),
    ([("npks", "f8", "v")], True),     # count of peaks in profile; REAL in Fortran
    ([("mxvry", "f8", "v")], True),
    ([("nvls", "f8", "v")], True),
    ([("pkhts", "f8", "v")], True),
    ([("vldps", "f8", "v")], True),
    ([("rwpks", "f8", "v")], True),
    ([("rwvls", "f8", "v")], True),
    ([("lon0", "f8", "v")], True),
    ([("lon1", "f8", "v")], True),
    ([("lat0", "f8", "v")], True),
    ([("lat1", "f8", "v")], True),
    ([("uniqid", "f8", "v")], True),
    ([("riseq", "f8", "v")], True),
    ([("fallq", "f8", "v")], True),
    ([("clngth", "f8", "v")], True),
    ([("mxds2", "f8", "v")], True),
    ([("rdg_profiles", "f8", "p")], True),
    ([("crst_profiles", "f8", "p")], True),
    ([("crst_silhous", "f8", "p")], True),
    ([("isoht", "f8", "v")], True),
    ([("isowd", "f8", "v")], True),
    ([("isobs", "f8", "v")], True),
    ([("RefFac", "f8", "v")], True),
    ([("rdg_profiles_x", "f8", "x")], True),
    ([("xnodes_list", "i4", "n")], True),
    ([("hnodes_list", "f8", "n")], True),
    ([("dcenter_list", "i4", "v")], True),
    ([("xwedge_list", "i4", "w"), ("hwedge_list", "f8", "w")], True),
    ([("nnodes_list", "i4", "v")], True),
    ([("hwedge_x", "f8", "x")], True),
    ([("hnodes_x", "f8", "x")], True),
    ([("hwedge_o", "f8", "x")], True),
    ([("hnodes_o", "f8", "x")], True),
]
OPTIONAL_RECORDS = [
    ([("lonc", "f8", "v")], True),
    ([("latc", "f8", "v")], True),
    # Written by find_ridges only when ridge_iter > 1 OR --adaptive_window is on (Nov 2026):
    #   niter_rdg : passes done per peak
    #   istop_rdg : 1 converged, 2 cap reached (still moving), 3 stopped at panel edge,
    #               4 stopped in a 2-cycle (hopping between two neighbouring centres)
    #   xseed/yseed : original seed cell; xs/ys are then the LAST pass's centre
    ([("niter_rdg", "i4", "v"), ("istop_rdg", "i4", "v")], True),
    ([("xseed", "f8", "v"), ("yseed", "f8", "v")], True),
    # Written only with --adaptive_window (Nov 2026):
    #   sigwin_rdg : Gaussian ridge scale (km) that set the final window;
    #                0 = seed excluded (no ridge scale); window itself is NSWx_diag
    ([("sigwin_rdg", "f8", "v")], True),
    # ++jtb Nov 22 2026: the across-crest shift the FINAL rdg_profiles implies
    # but that the ridge_iter loop never applied -- the residual of shift A, in
    # cells along the across-ridge profile. 0 (or +/-0.5 for odd nswx) means
    # the window is centred on the profile's own maximum. |pshift| = nswx/2
    # means the maximum is on the profile edge (sloping terrain, no interior
    # peak). Move implied in cube coords: pshift*cos(anglx), -pshift*sin(anglx).
    ([("pshift_rdg", "f8", "v")], True),
    # Written only when ANISO_ANA_3 runs (profile_extend > 1; Nov 21 2026):
    #   the LOWEST-FOOT wedge on the extended profile rdg_profiles_x
    #   xwedge3_list (npeaks,3) : left foot, peak, right foot, cell OFFSETS from
    #                             the profile centre (negative = left)
    #   hwedge3_list (npeaks,3) : their heights (m)
    #   feet3_info   (npeaks,5) : m3 (profile half-width), reason left, reason
    #                             right (1 min, 2 flat, 3 end, 0 none), blocked
    #                             left, blocked right (1 = stopped by higher terrain)
    ([("xwedge3_list", "i4", "w"), ("hwedge3_list", "f8", "w"),
      ("feet3_info", "i4", "q")], True),
    # Appended by remapridge2cube after layer_profi, only with layered
    # painting (layer_wedges; Nov 22 2026). Two separate trailing records:
    #   ncrest_vis : visible crest cells per ridgelet -- cells where the
    #                ridgelet still owns the surface on its own crest line
    #                (owner == k, mxdisC >= 1). 0 = fully buried.
    #   mxdis_eff  : largest rise at those cells above MAX(surface beneath,
    #                own lower foot), m. This is what remapridge2tiles writes
    #                as MXDIS; 0 when no crest cell is visible.
    # ++jtb Dec 22 2026: per-pass trajectories, written in find_ridges right
    # after the wedge3 record and BEFORE the post-painting appends below.
    ([("xspk_hist",  "f8", "h")], True),
    ([("yspk_hist",  "f8", "h")], True),
    ([("anglx_hist", "f8", "h")], True),
    ([("nswx_hist",  "i4", "h")], True),
    ([("mxdis_hist", "f8", "h")], True),
    ([("anglx_range", "f8", "v")], True),
    # ++jtb Dec 31 2026: --invscale_window diagnostics. sigwin_hist is the
    # scale (km) behind each pass's window; NSWx_a3 is the window ANISO_ANA_3
    # actually used, which differs from NSWx_diag when the flag is on.
    ([("sigwin_hist", "f8", "h")], True),
    # ++jtb Dec 30 2026: inverse-scale diagnostic, invscale_ref/gauss_scale_km
    # rotated to anglx and Y-averaged like rdg_profiles. LAST record, written
    # only when the Gaussian scale analysis ran, so older files simply end
    # before it. 1.0 means "largest scale, or none found".
    ([("invscale_profiles", "f8", "p")], True),
    # NSWx_a3 follows invscale_profiles and is written whenever
    # --invscale_window is on, regardless of ridge_iter. f8 (not i4) so it
    # cannot be confused with ncrest_vis in files that lack it.
    ([("NSWx_a3", "f8", "v")], True),
    ([("ncrest_vis", "i4", "v")], True),
    ([("mxdis_eff", "f8", "v")], True),
    # ++jtb Nov 22 2026: the two flanks of the VISIBLE wedge, measured at
    # paint time -- drop from the crest to the lowest still-visible pixel on
    # each side. Both POSITIVE; mxdis_eff = max(riseq_eff, fallq_eff). Note
    # riseq/fallq above keep the old signed convention (fallq <= 0) and come
    # from the ANISO_ANA_2 wedge, so they are NOT comparable to these.
    ([("riseq_eff", "f8", "v")], True),
    ([("fallq_eff", "f8", "v")], True),
    # ++jtb Nov 22 2026: VISIBLE wedge width from the layered painting, in cube
    # cells (HWDTH_EFF in the tiles file is this * grid_length_scale, km).
    # Visible footprint pixels each side of the crest, the crest column split
    # evenly, divided by the true visible crest length
    # ncrest_vis_paint * length_in_square(anglx). One flank buried -> about
    # half the geometric width, by design. hwdth_eff = rise + fall.
    ([("hwdth_eff", "f8", "v")], True),
    ([("hwdth_eff_rise", "f8", "v")], True),
    ([("hwdth_eff_fall", "f8", "v")], True),
    # ++jtb Dec 21 2026: crest cells WON in the competition, before the layered
    # painting buries any of them. ncrest_vis == 0 with ncrest_won > 0 means
    # "won cells but buried"; ncrest_won == 0 means "lost the competition".
    # Written last, so files from before Dec 21 2026 simply stop short here.
    ([("ncrest_won", "i4", "v")], True),
]

# ++jtb Jan 2 2027: THE HISTORY BLOCK IS ALL-OR-NOTHING.
#
# find_ridges writes these seven records inside a single
#     if ( ridge_iter > 1 ) then ... end if
# so they are either all present or all absent. Matching them individually by
# size has now gone wrong twice: a record of the right byte count that belongs
# to something else gets swallowed, and every later record shifts by one. The
# symptom is subtle -- the read succeeds and returns plausible arrays under the
# wrong names.
#
# So the group is matched as a unit: if its FIRST member does not match, the
# rest are skipped without even peeking. Order must match the Fortran.
HIST_GROUP = ("xspk_hist", "yspk_hist", "anglx_hist", "nswx_hist",
              "mxdis_hist", "anglx_range", "sigwin_hist")


class F77SequentialReader:
    """Fortran ``form="UNFORMATTED"`` sequential reader with byte-order sniffing.

    Handles gfortran's negative-marker subrecords, which ``scipy.io.FortranFile``
    does not. Records here stay under 2 GiB at ncube=3000, but that depends on
    npeaks and is not guaranteed.
    """

    def __init__(self, path: str, endian: str = "auto"):
        self.path = path
        self._fh: BinaryIO = open(path, "rb")
        self.endian = self._detect_endian() if endian == "auto" else endian

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    def close(self):
        if not self._fh.closed:
            self._fh.close()

    def _detect_endian(self) -> str:
        head = self._fh.read(4)
        if len(head) < 4:
            raise IOError(f"{self.path}: too short to be a Fortran unformatted file")
        for e in ("<", ">"):
            (n,) = struct.unpack(e + "i", head)
            if n <= 0 or n > 1 << 34:
                continue
            self._fh.seek(4 + n)
            tail = self._fh.read(4)
            if len(tail) == 4 and struct.unpack(e + "i", tail)[0] == n:
                self._fh.seek(0)
                return e
        self._fh.seek(0)
        raise IOError(f"{self.path}: record markers not self-consistent in either byte order")

    def _marker(self) -> int:
        raw = self._fh.read(4)
        if len(raw) < 4:
            raise EOFError("end of file while reading a record marker")
        return struct.unpack(self.endian + "i", raw)[0]

    def peek_size(self) -> int:
        """Payload length of the next record, without consuming it."""
        here = self._fh.tell()
        total = 0
        try:
            while True:
                head = self._marker()
                total += abs(head)
                self._fh.seek(abs(head), 1)
                self._marker()
                if head >= 0:
                    return total
        finally:
            self._fh.seek(here)

    def skip_record(self) -> int:
        n = self.peek_size()
        while True:
            head = self._marker()
            self._fh.seek(abs(head), 1)
            self._marker()
            if head >= 0:
                return n

    def read_record(self) -> bytes:
        chunks = []
        while True:
            head = self._marker()
            payload = self._fh.read(abs(head))
            if len(payload) != abs(head):
                raise EOFError("end of file inside a record payload")
            chunks.append(payload)
            tail = self._marker()
            if tail != head:
                raise IOError(f"record markers disagree ({head} vs {tail}) in {self.path}")
            if head >= 0:
                return b"".join(chunks)


@dataclass
class RidgeList:
    """Contents of a Ridge_list_*.dat file. Fields are attached dynamically."""
    file: str
    npeaks: int
    NSW: int
    PSW: int
    loaded: list = field(default_factory=list)
    skipped: list = field(default_factory=list)

    def __repr__(self):
        return (f"RidgeList(file={os.path.basename(self.file)!r}, npeaks={self.npeaks}, "
                f"NSW={self.NSW}, PSW={self.PSW}, loaded={len(self.loaded)} arrays)")

    def __getitem__(self, name):
        return getattr(self, name)

    def __contains__(self, name):
        return hasattr(self, name)

    def keys(self):
        return [k for k in vars(self) if not k.startswith("_")]

    def valid(self):
        """Mask of ridges that survived thinout (mxdis is set to a negative
        flag for rejected peaks: -999, -222, -333, -444)."""
        return self.mxdis > 0.0


def latest_ridge_list(case_dir: str) -> str:
    """Most recently modified Ridge_list_*.dat under ``case_dir/output``.

    The original code used ``glob.glob(...)[-1]``, but glob does not sort --
    it returns directory order, so the 'last' entry was arbitrary. This picks
    by modification time.
    """
    pat = os.path.join(case_dir, "output", "Ridge_list*dat")
    hits = glob.glob(pat)
    if not hits:
        raise FileNotFoundError(f"no files matching {pat}")
    return max(hits, key=os.path.getmtime)


def rdridgelist(path: str, profiles: bool = False, endian: str = "auto",
                verbose: bool = False) -> RidgeList:
    """Read a Ridge_list_*.dat file.

    Parameters
    ----------
    path
        File to read.
    profiles
        Load the large 2-D profile/node arrays as well. Off by default: they
        are several hundred MB at ncube=3000.
    endian
        "auto" (default), "<" or ">".
    verbose
        Print a short summary.
    """
    with F77SequentialReader(path, endian=endian) as f:
        hdr = np.frombuffer(f.read_record(), dtype=np.dtype("i4").newbyteorder(f.endian), count=3)
        npeaks, NSW, PSW = (int(v) for v in hdr)

        shapes = {"v": (npeaks,),
                  "p": (PSW + 1, npeaks),
                  "x": (2 * PSW + 1, npeaks),
                  "w": (3, npeaks),
                  "q": (5, npeaks)}

        r = RidgeList(file=path, npeaks=npeaks, NSW=NSW, PSW=PSW)

        hist_ok = None          # None until the group's first member is tried
        for entries, default, optional in ([(e, d, False) for e, d in RECORDS] +
                                           [(e, d, True) for e, d in OPTIONAL_RECORDS]):
            want = default or profiles
            _nm0 = entries[0][0]
            # the history block is written as a unit; treat it as one
            if _nm0 in HIST_GROUP and _nm0 != HIST_GROUP[0] and not hist_ok:
                continue
            try:
                got = f.peek_size()
            except EOFError:
                if optional:
                    break                       # older file without the trailing records
                raise
            # 'h' records carry a runtime first dimension (ridge_iter); infer it.
            if any(sk == "h" for _, _, sk in entries):
                nm, dt, _ = entries[0]
                per = npeaks * np.dtype(dt).itemsize
                # niter >= 2: the Fortran writes these only when ridge_iter > 1,
                # so a plain (npeaks,) f8 array -- mxdis_eff, say -- must NOT
                # be mistaken for an 'h' record with niter == 1.
                # ++jtb Jan 2 2027: ... and a 'p' or 'x' record must not be
                # mistaken for one either. Compare BYTES, not counts: the
                # earlier count-based guard compared got//per against the 'p'
                # width, which works only when the dtypes match. nswx_hist is
                # i4 while invscale_profiles is f8, so the same byte count
                # reads as niter = 2*(PSW+1) and sailed past the guard --
                # nswx_hist swallowed invscale_profiles and every later
                # record shifted by one.
                _pb = int(np.prod(shapes["p"])) * 8
                _xb = int(np.prod(shapes["x"])) * 8
                if (per > 0 and got % per == 0 and got // per >= 2
                        and got not in (_pb, _xb)):
                    shapes["h"] = (got // per, npeaks)
                    if _nm0 == HIST_GROUP[0]:
                        hist_ok = True
                else:
                    if _nm0 == HIST_GROUP[0]:
                        hist_ok = False         # -> the whole block is absent
                    continue                    # not this record; skip it
            # 'n' records changed width on Dec 21 2026; pick whichever matches.
            if any(sk == "n" for _, _, sk in entries):
                entries = [(nm, dt, sk) for nm, dt, sk in entries]
                for cand in ("p", "x"):
                    trial = sum(int(np.prod(shapes[cand])) * np.dtype(dt).itemsize
                                for _, dt, sk in entries)
                    if trial == got:
                        entries = [(nm, dt, cand if sk == "n" else sk)
                                   for nm, dt, sk in entries]
                        break
                else:
                    entries = [(nm, dt, "p" if sk == "n" else sk)
                               for nm, dt, sk in entries]
            expected = sum(int(np.prod(shapes[sk])) * np.dtype(dt).itemsize
                           for _, dt, sk in entries)
            if got != expected and optional:
                continue                        # this optional record was not written; try the next
            if got != expected:
                names = ", ".join(n for n, _, _ in entries)
                raise IOError(
                    f"{path}: record for [{names}] is {got} bytes, expected {expected}. "
                    "The write order in find_ridges has probably changed; "
                    "update RECORDS in this module to match."
                )
            if not want:
                f.skip_record()
                r.skipped.extend(n for n, _, _ in entries)
                continue

            buf, off = f.read_record(), 0
            for name, dt, sk in entries:
                d = np.dtype(dt).newbyteorder(f.endian)
                shp = shapes[sk]
                cnt = int(np.prod(shp))
                a = np.frombuffer(buf, dtype=d, count=cnt, offset=off)
                a = np.reshape(a, shp, order="F").astype(d.newbyteorder("="), copy=True)
                if a.ndim == 2:
                    a = np.ascontiguousarray(a.T)     # -> (npeaks, n)
                setattr(r, name, a)
                r.loaded.append(name)
                off += cnt * d.itemsize

        trailing = 0
        try:
            while True:
                f.skip_record()
                trailing += 1
        except EOFError:
            pass
        if trailing:
            raise IOError(f"{path}: {trailing} unexpected record(s) after the last "
                          "known one -- find_ridges has written something new.")

    if verbose:
        print(f"read {path}")
        print(f"  npeaks={npeaks}  NSW={NSW}  PSW={PSW}")
        print(f"  loaded {len(r.loaded)} arrays, skipped {len(r.skipped)}"
              f"{' (pass profiles=True to load)' if not profiles else ''}")
        v = r.valid()
        print(f"  ridges surviving thinout: {int(v.sum())} of {npeaks} "
              f"({100*v.mean():.1f}%)")
        print(f"  mxdis  (valid): min={r.mxdis[v].min():.1f} max={r.mxdis[v].max():.1f} "
              f"mean={r.mxdis[v].mean():.1f}")
        print(f"  clngth (valid): min={r.clngth[v].min():.1f} max={r.clngth[v].max():.1f} "
              f"mean={r.clngth[v].mean():.1f}  [cube cells]")

    return r


if __name__ == "__main__":
    import argparse
    p = argparse.ArgumentParser(description="Summarise a Ridge_list_*.dat file")
    p.add_argument("path", help="file, or a case directory to search")
    p.add_argument("--profiles", action="store_true", help="also load the big 2-D arrays")
    a = p.parse_args()
    target = a.path if os.path.isfile(a.path) else latest_ridge_list(a.path)
    rdridgelist(target, profiles=a.profiles, verbose=True)
