# Decisions

Method choices, data versions and why. Newest first. Format: `YYYY-MM-DD: decision. Why.`

## Open questions

- **Which HST Hα data exist for each sSCALES galaxy?** Narrow-band filter (F656N / F657N / F658N), camera, and
  which broad-bands are available for the continuum. None is on local disk yet.
- **Which MUSE data?** Cubes are needed to build synthetic HST-filter images. NGC 253: cube and line maps are
  on the server (2026-12-15). Is MUSE coverage full or partial for each galaxy? If partial, the anchor
  and [NII] factor come from the overlap only and are extrapolated over the rest of the HST footprint.
- **Rewrite design** (to plan later): module layout, what to keep from PyHSTHAContSub, how to handle mosaics and
  partial MUSE coverage, and how to check the rewrite against the PHANGS outputs (e.g. `ngc628c/hst_contsub/`).
- **[NII] correction**: one global factor (as in PHANGS) or spatially varying (e.g. from a smoothed MUSE
  [NII]/Hα map)? The sSCALES galaxies are close and large on the sky, so radial [NII]/Hα gradients matter more.
- **Filter edge / velocity**: all four have low systemic velocities, but NGC 253 and M83 have large rotation
  amplitudes. Check the narrow-band throughput at Hα and [NII]6583 across each velocity field.
  First numbers (2026-12-16, T/T_max at Hα for v = 143 / 243 / 343 km/s; NGC 253 v_sys ≈ 243 km/s, to be
  referenced): WFC3 F656N 0.94 / 0.67 / 0.15; WFC3 F658N 0.02 / 0.16 / 0.58 (and [NII]6583 at 0.99);
  ACS F658N 0.99 at all three; WFC3 F657N 0.97–0.98. So for NGC 253 a WFC3 F656N or F658N image would have a
  strongly velocity-dependent Hα response across the disk, which one global [NII] factor cannot fix. ACS
  F658N or WFC3 F657N would not. Which one exists decides the method.
- **θ_HST**: 0.07″ (code) or 0.1″ (paper)?
- **Proprietary data**: are the sSCALES HST/MUSE data proprietary? Treat them as such until confirmed.

## Log

- 2026-12-16: fill the MUSE AO laser notch in the synthetic images by a straight line (`GapFill`, on by default:
  `--fill-gap 5750 6060`, 100 Å side windows; `--no-fill-gap` to switch off). Why: the NGC 253 mosaic has a
  central pointing (~121 k spaxels) taken with AO, so its spectra are NaN at 5756–6045 Å (checked on spaxel
  3152, 819). That leaves WFC3 F555W at 0.874 coverage and both F555W and ACS F550M below the 0.9 cut, so they
  were NaN in the middle of the galaxy. Renormalising over the gap instead (lower `--min-cov`) would be off by
  1–4% for f_λ ∝ λ^β with |β| ≤ 2–3 (ACS F555W up to 5%), enough to leave a step at the pointing edge. A linear
  fill is off by <0.1% for the same spectra. It is done in the same pass: only NaN channels inside the gap are
  filled, real data are never replaced, and NaNs elsewhere are still renormalised. A `FILLED` extension records
  the filter weight filled per pixel; `FILLGAP`/`FILLWIN` go in the header. Missing NaD absorption in the gap
  biases F555W by <0.3% (5 Å EW).
- 2026-12-16: MUSE synthetic HST images (`halpha_contsub.synthphot`, `scripts/01_muse_synth_hst_images.py`).
  - One sequential pass over the cube's DATA extension in slabs of whole wavelength slices, all filters
    summed at once. Why: the NGC 253 cube is 340 GB, so the PHANGS scripts (full load, column loop, one pass per
    filter) don't scale.
  - Output is the photon-weighted mean f_λ (HST PHOTFLAM definition) in 1e-20 erg/s/cm²/Å/arcsec², not Jy per
    pixel as in PHANGS. Why: surface brightness compares directly with HST after smoothing/reprojecting, and
    matches the downstream units. `TOJYPIX` in the header converts back for the PHANGS comparison.
  - NaN voxels are left out and the filter weights renormalised per spaxel, with the coverage saved as a
    `COVER` extension. Spaxels below 90% coverage are NaN. Why: PHANGS turned NaN into 0, which biases
    spectra with gaps low.
  - Weights are normalised over the part of each curve inside the cube (flat-spectrum assumption beyond it, as
    PHANGS). `COVFRAC` records the fraction; curves below 0.5 are skipped (F438W). `PHOTPLAM` is the pivot of
    the full curve, as on HST images, so downstream steps use the same pivot for HST and MUSE. `PIVCOV` is the
    pivot of the covered part (~70 Å bluer for WFC3 F555W) and is what `TOJYPIX` uses.
  - Truncated broad bands are not extrapolated. The synthetic/HST ratio is 0.96–1.01 for WFC3 F555W and
    0.99–1.02 for F814W (f_λ ∝ λ^β, β = −3…+1); ACS F555W is unaffected. Why: the anchor applies only the
    offset, so a scale mismatch goes into the discarded slope, and the red edge (telluric bands, sky residuals)
    is too poor to extrapolate from. Revisit if NGC 253's continuum is WFC3 F555W.
  - The air-wavelength cube grid is converted to vacuum before applying the curves. Why: about 1.8 Å at Hα,
    about 10% of the F656N width. The curves are in vacuum: SVO derives them with stsynphot from the STScI
    throughput files (VOTable comment for WFC3/UVIS: Oct 2020 calibration, Bajaj+20, Calamida+21). The WFC3
    handbook (IHB §6.5, App. A.2.1) says the lab scans were done in air and converted to vacuum. It also says
    stsynphot and the ETC assume vacuum for UVIS and IR. The ACS handbook says nothing explicit. ACS curves come
    from the same stsynphot system, so they are taken as vacuum too (less certain). `--no-vacuum` reproduces
    PHANGS.
  - Residual: lab scans were at 20°C, filters run at 0°C on orbit; WFC3 IHB §6.5 gives shifts of ≤1.4 Å
    (worst case), not corrected here.
  - No error maps from STAT for now (user's choice); adding them would double the data read.

- 2026-12-16: one folder per galaxy, `data/ngcNNNN/`, holds the README (tracked), `hst/` and `muse/` inputs and
  `products/` outputs (git-ignored); `galaxies/` and `products/` are gone. `data_root` defaults to the repo's
  `data/`. MUSE files keep their ESO `ADP.*` names and are mapped in `config/paths.yaml`. HST filter curves
  are tracked in `data/hst_filters/`. Why: the server run keeps all inputs and outputs per galaxy in one place.
- 2026-12-15: the pipeline will be rewritten in this repo, not called from `reduction_phangs_hst`. The PHANGS
  pipeline stays as the reference for the method and for regression checks. Why: user's choice. Design to be
  planned separately.
- 2026-12-15: project started. Recipe = Chandar+25 (PHANGS-HST-Hα), see `docs/method.md`. Core continuum maths
  (Eqs. 2–5 + error) re-implemented in `halpha_contsub.contsub` with unit tests, so the sSCALES version can be
  checked against the PHANGS pipeline.
