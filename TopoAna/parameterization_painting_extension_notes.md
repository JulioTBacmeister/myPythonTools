# Parameterization / painting extension

Session notes, 2026-12-01/02. Case `ERA5-era5-2021-12-Rw050-Aw50-v311-MarshallFire`,
2021-12-30 18Z. Notebook: `myPythonTools/TopoAna/Plot_Marshall_v2.ipynb`, the cell with
`execution_count: 5` (`# %% Cell 8`-`Cell 15`), three-panel figures.
`BOX_REGION` currently set to the Sierra / Owens Valley box (-123,-116,34.5,39).

## The question

In the Sierra three-panel figure the WRF CONUS404 panel (right) lights up along the
crest; the tile-based panel (middle, `cwsp_wrf + ENH*uprm_wrf`, ENH=1.5) is very muted.
Is `ramp_downwind` to blame for the low `uprm` amplitude?

## Answer: no. Two separate things, one of them structural.

`uprm = sqrt(nsrc*hwdth*taudsw/(rho*ubsrc))`, and
`tauoro = kwvrdg*HDSPWV**2*rsrc*nsrc*ubsrcx` (gw_rdg.F90:865).

Measured medians over ridge-bearing columns (MXDIS_rdg1 > 200 m) at 18Z:

| | Sierra (n=31) | Front Range (n=12) |
|---|---|---|
| MXDIS | 1087 m | 520 m |
| HDSPWV | 220 m | 520 m |
| HDSPWV/MXDIS | 0.20 | 1.00 |
| FRX | 5.99 | 0.71 |
| TLB (top of blocking layer) | 780 m | 0 m |
| UBMSRC | 2.92 m/s | 8.19 m/s |
| TAUORO | 0.0199 N/m2 | 0.4712 N/m2 |
| TAUDSW | 0.0458 | 0.4712 |

1. **Blocking, not painting.** Sierra FRX ~ 6: the lowest 780 m of the obstacle is a
   blocking layer, only 220 m of 1087 m launches waves. (220/520)^2 ~ 5.6x in HDSPWV^2
   times 2.8x in UBMSRC ~ 16x, most of the observed 24x deficit in TAUORO.
   Weak UBMSRC is real flow, not a source-layer bug: ERA5 on ne30pg3 over the Sierras is
   3.9 m/s at 500 m AGL, 7.1 at 2 km, vs 15.7 and 25.4 over the Front Range.

2. **DSW is working; the Front Range is the odd one.** TAUDSW/TAUORO = 2.30 over the
   Sierras (FRX ~ 6 sits near the peak of the divstream `dswamp` window), but exactly
   1.00 over the Front Range, where FRX = 0.71 < 1 is below threshold. So the Marshall
   Fire columns get NO DSW enhancement at 18Z. **Worth a separate look.**

3. **Painting costs placement, not amplitude.** Re-painted `uprm` in the Sierra box:
   - `ramp_downwind, width_scale=2.0` (notebook): p99 7.96, mean 0.81, med(>0) 1.36, 38.5% cover
   - `ramp_downwind, width_scale=1.0`: p99 6.39, mean 0.42, 21.9% cover
   - `uniform, width_scale=1.0`: p99 10.35, med(>0) 3.07
   `width_scale=2.0` *helps* (wider footprint). The ramp costs ~2.3x in typical amplitude
   but barely touches the peak (painted Sierra max 18.7 m/s, above Front Range 14.4).
   Its real cost is placement: `clip(|t|/W,0,1)` is exactly 0 at the crest, 1 at |t| = W.

4. **The structural gap (agreed as the key reason the middle panel looks bad).**
   WRF's Sierra box is mostly calm (|V10| median 2.48 m/s, matching ERA5). The bright
   line is confined to z > 2500 m cells (882 of ~36000): |V10| median 5.87, p99 20.0,
   max 23.6 m/s, over terrain reaching 3827 m. That is **resolved peaks reaching faster
   air**, plus local acceleration over a resolved crest - not wave drag.
   `mapper_se.se_to_wrf(cwsp[klev,:])` stamps ONE lowest-level wind across the whole
   column footprint, so a Central Valley cell and a 3800 m crest cell get the same value.
   This belongs in the **mapping/painting step, not the GW scheme**.
   Proportionality check: Sierra `uprm/ubsrc` ~ 1.0 vs Front Range ~ 0.49 - relative to
   the background it is given, the scheme responds *more* strongly over the Sierras.
   The background is just 3 m/s.

## Next steps (not yet prototyped - user said hold)

- Sample the column at each cube cell's own resolved elevation above the smoothed
  envelope, instead of at `klev`. Cube already has `terr_dev + terr_sm`; column already
  has U(z), V(z), ZM. For Sierra columns that moves the background from ~3.9 m/s at
  500 m AGL to 8.0 at 3 km and 13.8 at 5 km - right order to meet WRF's crest median 5.9
  and p99 20.
- Keeps the two signals separate: terrain-sampling correction peaking ON the crest,
  `uprm` as the lee-side DSW perturbation that `ramp_downwind` is already shaped for.
- **User's further ideas, to be developed: hydraulic analogies based on stratification.**
- Revisit why FRX < 1 in the Front Range at 18Z, i.e. no DSW for the Marshall Fire event.

## Scripts

Written to the session scratchpad (ephemeral - recreate if needed):
`diag_uprm.py` (uprm ingredients by region), `paint_test.py` (modulation/width_scale
sweep), `src_wind.py` (profiles vs UBMSRC, WRF comparison).

## Also from this session

`laramie_profiles.csv` and `laramie_ridges.csv` in this directory, for case
`ERA5-era5-2021-12-Rw050-MarshallFire`. NB history output is 6-hourly, so the requested
15Z/21Z do not exist; times used are 12-30 12Z, 12-30 18Z, 12-31 00Z.
