# Method: MUSE-anchored HST Halpha continuum subtraction

Reference recipe: Chandar, Barnes, Thilker et al. 2025, AJ 169, 150, "The PHANGS-HST-Halpha Survey"
(arXiv:2503.18791, Sec. IV). Code: PyHSTHAContSub, Zenodo 10.5281/zenodo.14610187; local copy in
`reduction_phangs_hst/hstha_pipeline/modules/` (class `PyHSTHAContSub` in `contsub_pipeline.py`).

Summary written 2026-12-15 from the arXiv HTML (Sec. I–IV.7, verbatim). Sec. IV.8 (post-processing) was
read only second-hand: marked *(verify)*.

## Inputs

| Input | Use |
|---|---|
| HST narrow band (F658N or F657N; ACS/WFC or WFC3/UVIS) + `wht` (inverse variance) | line + continuum |
| HST F555W and F814W (F550M/F547M can replace F555W, App. A.3) + `wht` | continuum |
| MUSE synthetic images through the same HST filter curves (same camera) | background anchor, [NII] |
| MUSE DAP `HA6562_FLUX` map | [NII] / flux-scale anchor |
| MUSE star mask (MUSE/Gaia, Ca-triplet checks) and nebula mask | masking in fits / QA |
| Filter curves (synphot): PHOTFLAM, PHOTPLAM (pivot), PHOTBW | units, weights |
| MW E(B-V), Schlafly & Finkbeiner 2011; Cardelli (CCM89), R_V = 3.1 | foreground extinction (~10%) |

## Steps (in pipeline order)

1. **Units.** e-/s → erg/s/cm²/Å with PHOTFLAM. Errors: σ = 1/√wht.
2. **Coverage mask** common to the three HST bands.
3. **Smooth + regrid HST to MUSE.** Gaussian kernel θ_k = √(θ_MUSE² − θ_HST²) (Eq. 1); θ_MUSE per galaxy
   (0.56–1.25″ in PHANGS), θ_HST = 0.1″ in the paper. Reproject onto the MUSE synthetic-image grid (0.2″).
4. **Background anchor (per filter).** Pixel pairs y = HST(smoothed), x = MUSE synthetic. Mask MUSE stars,
   keep 0.01–99 percentile, 25 bins, OLS y = a·x + b. Apply only the offset, at full resolution:
   F_HST ← F_HST − b. Slope not applied (fixing a = 1 changes b only slightly, App. A.1).
5. **Foreground extinction** on all HST and MUSE synthetic images.
6. **Continuum (Eqs. 2–4).** Weights from pivots,
   w_814 = (λ_NB − λ_555)/(λ_814 − λ_555), w_555 = (λ_814 − λ_NB)/(λ_814 − λ_555);
   log F_cont = w_555 log F_555 + w_814 log F_814.
7. **Subtract (Eq. 5).** F_line = F_NB − F_cont, then × PHOTBW → erg/s/cm² (per pixel, then per arcsec²).
8. **Errors.** σ_cont = F_cont √[(w_555 σ_555/F_555)² + (w_814 σ_814/F_814)²]; σ_line = √(σ_cont² + σ_NB²).
   Excludes zero-point and [NII] uncertainty.
9. **[NII] / flux-scale correction.** Run steps 5–7 on the MUSE synthetic images → "MUSE contsub" map (Hα+[NII]
   through the filter at the right velocity). Fit y = MUSE contsub vs x = DAP Hα (1–99 pct, 20 bins, OLS).
   Divide full-resolution HST by the slope a (offset not applied). One number per galaxy: PHANGS range
   0.94–1.38. Values < 1 are unphysical (seen in NGC 4303, NGC 4254).
10. **Post-processing** *(verify, Sec. IV.8)*: star masks filled with matched noise; cosmic rays with deepCR
    (ACS-WFC-F606W model; threshold 0.9 for GO-17126, 0.25 archival); over-subtracted pixels (< −5σ seed grown
    to < −1σ) interpolated.

All in `src/halpha_contsub/contsub.py` so far: steps 6–8 maths (tested). Everything else still lives in the
PHANGS modules.

## Validation used in the paper

- Per-nebula HST/MUSE Hα flux ratio (MUSE nebula catalogue): ~70% of bright pixels (MUSE Hα > 1e-15 erg/s/cm²)
  within ~15%; Gaussian σ ≈ 30% overall, ≈ 15% for bright regions.
- Trends of the ratio with flux, line-of-sight velocity, galactocentric radius (Fig. 11).

## Known failure modes

- Line emission shifted towards the narrow-band filter edge by rotation (velocity-dependent HST/MUSE ratio).
- Global [NII] factor ignores [NII]/Hα gradients → radial bias.
- Continuum residuals around compact clusters and in bright bulges; [OIII] inside F555W near centres.
- MUSE covers 4800–9300 Å, so synthetic F555W and F814W are truncated (paper argues the effect is small).

## How the PHANGS pipeline is run

From `run_pipeline/run_pipeline_contsub_withmuse.ipynb`, one cell per galaxy:

```python
pipeline = PyHSTHAContSub(galaxy, rootdir, filters=['f658n', 'f555w', 'f814w'],
                          instruments=['acs', 'uvis', 'acs'], galaxy_muse='ngc0628')
pipeline.initial_pipeline()                         # load HST, MUSE synth + stars + nebulae + DAP, bandpasses, E(B-V)
pipeline.continuum_subtraction_pipeline_withMUSE()  # the steps above
pipeline.save_hdu_files(save_ha_only=True)          # or save_all=True
```

- Per-galaxy inputs are just: galaxy name (HST), MUSE name if different (e.g. `ngc628c` → `ngc0628`), the three
  filters, and the camera for each (mixed ACS/UVIS is allowed, e.g. NGC 1672, NGC 628-E).
- `continuum_subtraction_pipeline_withMUSE` order: clean paths → errors from wht → NaN/zero handling → coverage
  mask → e-/s to flux density → smooth+regrid → MUSE background offsets → MW extinction → continuum subtraction
  (MUSE synthetic, HST, HST+err, HST bg-corrected+err) → × PHOTBW → [NII] slope from MUSE → plots → headers →
  per arcsec² → fit tables. There is also a no-MUSE path (no anchoring, no [NII]).
- Files are found by glob patterns: `hst/<gal>*_<inst>_*<filt>*_exp_drc_sci.fits` (+ `_err_drc_wht`),
  `muse/<GAL>*_<INST>_*<FILT>.fits`, `muse/<GAL>*_MAPS.fits`, `muse/<GAL>_starmask.fits`, `_nebmask.fits`.

## PHANGS pipeline quirks (avoid in the rewrite)

- `PyHSTHAContSub.get_resolution` hard-codes θ_HST = 0.07″; the paper quotes 0.1″.
- Default filter-curve and sample-table paths are hard-coded to `~/Dropbox/work/Smallprojects/...`; pass
  `rootdir_bp` and `sampletable_path` explicitly.
- E(B-V) comes from the PHANGS sample table (`mwext_sf11`); sSCALES galaxies need their own values.
- MUSE resolution is parsed from the synthetic-image filename (`<GAL>-<res>asec_...`).
