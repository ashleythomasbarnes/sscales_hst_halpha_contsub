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

- MUSE synthetic HST images (not run yet). On scicomp2, from the repo root (after `pip install -e .`, or with
  `PYTHONPATH=src`), in tmux or with nohup:
  `python scripts/00_inspect_muse_cube.py ngc0253` (header check + read speed), then
  `python scripts/01_muse_synth_hst_images.py ngc0253 --dry-run`, then the same without `--dry-run`
  (`--readers N` if step 00 shows more readers help; `--resume` after an interruption). On the shared box set
  `OMP_NUM_THREADS=8` (or similar) so the matrix products do not grab every core. Outputs:
  `products/muse_synth/ngc0253_muse_<CAMERA>_<FILTER>.fits` in 1e-20 erg/s/cm²/Å/arcsec², with a log.
