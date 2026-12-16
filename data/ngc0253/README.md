# NGC0253

## Data
- HST narrow band: ?
- HST continuum: ?
- MUSE (`muse/`, ESO archive, as downloaded 2026-12-15 on the server):
  - `ADP.2025-07-06T07:52:11.871.fits`: datacube (340 GB). WFM-NOAO-E, 412 exposures. DATA is float32
    6080 × 1733 × 3841 (162 GB), plus STAT (162 GB) and DQ (40 GB). Air wavelengths 4600–9400 Å in 1.25 Å steps,
    1e-20 erg/s/cm²/Å per 0.2″ spaxel, rotated WCS.
  - `ADP.2025-07-06T07:52:11.876.fits`: line maps, multi-extension (9.5 GB)
  - `ADP.2025-07-06T07:52:11.872`–`.875.fits`: ? (81–91 MB each; check the archive readme)

## Fits
| Date | Filter | Offset b | [NII] slope a | Notes |
|---|---|---|---|---|

## Run log

- 2026-12-16: MUSE synthetic HST images, `scripts/01_muse_synth_hst_images.py ngc0253 --readers 4` on scicomp2
  (OMP_NUM_THREADS=8). Cube `.871` DATA, 161.9 GB read in 3.0 min (0.94 GB/s; `00_inspect` gave 1.30 GB/s for
  4 readers alone), 30 slabs of 129 slices, peak ~30 GB. 16 filters written to
  `products/muse_synth/ngc0253_muse_<CAMERA>_<FILTER>.fits` (1e-20 erg/s/cm²/Å/arcsec², COVER extension),
  air→vacuum on, min coverage 0.9; F438W skipped (COVFRAC 0.09). Checks: `scripts/02_check_muse_synth.py`.
- 2026-12-16: the first run left F555W (ACS and WFC3) and ACS F550M NaN over the central AO pointing: its spectra
  are NaN at 5756–6045 Å (laser notch), WFC3 F555W coverage 0.874 < 0.9. Fixed by the linear gap fill
  (see `docs/decisions.md`); **rerun needed** (same command, gap fill is on by default).
- How to rerun: from the repo root on scicomp2 (env `sscales`, `pip install -r requirements.txt` and
  `pip install -e . --no-deps`), in tmux: `00_inspect_muse_cube.py ngc0253`, then
  `01_muse_synth_hst_images.py ngc0253 --readers 4 --dry-run`, then without `--dry-run` (`--resume` after an
  interruption), with `OMP_NUM_THREADS=8`.
