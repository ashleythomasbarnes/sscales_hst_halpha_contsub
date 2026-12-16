# CLAUDE.md: sSCALES HST Hα continuum subtraction

See README.md for the goal and docs/method.md for the recipe. This file covers how to work here.

## Project in one line

MUSE-anchored continuum subtraction of HST Hα narrow-band imaging for NGC 253, NGC 300, M83 (NGC 5236) and
NGC 7793, following Chandar et al. 2025 (PHANGS-HST-Hα).

## Conventions

- Python ≥3.10. Library code in `src/halpha_contsub/` (import name `halpha_contsub`; repo and distribution are
  `sscales_hst_halpha_contsub`); scripts in `scripts/` stay thin and call it.
- The pipeline is being **rewritten here** (design still to be planned). The PHANGS pipeline
  (`~/Library/CloudStorage/Dropbox/GitHub/PHANGS/reduction_phangs_hst/hstha_pipeline`, driver
  `modules/contsub_pipeline.py`, example run `run_pipeline/run_pipeline_contsub_withmuse.ipynb`) is context and
  the regression reference only: read it, don't edit it, don't build on it. For each rewritten step, keep a test
  that compares against the PHANGS function or its saved outputs on the same input.
- Use astropy for units, FITS and WCS. State the unit of every map in its header (BUNIT) and say whether it is
  per pixel or per arcsec².
- Never hard-code data paths: read `config/paths.yaml` (git-ignored). Galaxy parameters live only in
  `config/galaxies.yaml`, each with a reference.
- Every fit (background offsets, [NII] slope) is saved as a table and logged in the galaxy's README with the
  date and inputs, so numbers can be compared with Chandar+25 Table 4.
- Outputs go to `data/<galaxy>/products/` (git-ignored), named `<galaxy>_hst_ha_v<N>.fits` (+ `_err`). Bump
  the version when the method changes, and log why in `docs/decisions.md`.
- Figures go to `figures/` (git-ignored); paper figures come from scripts, not notebooks.

## Environment

- No dedicated conda env yet. The tests run in `sscales-bubbles`:
  `PYTHONPATH=src /opt/homebrew/Caskroom/miniforge/base/envs/sscales-bubbles/bin/python -m pytest -q`.
  The PHANGS pipeline runs in the `astro` env (needs synphot, extinction, radio_beam, deepCR).
- Galaxy directories are `data/ngcNNNN/` (zero-padded, as in PHANGS and `../bubbles`): `README.md` (tracked),
  `hst/` and `muse/` inputs, `products/` outputs (all git-ignored). Use `config.galaxy_dir` / `products_dir`.

## Data

- Not in git, except the galaxy READMEs and `data/hst_filters/`. Each machine keeps the data under the repo's
  `data/` (the default `data_root`) or points `data_root` in `config/paths.yaml` elsewhere. Main runs are on
  the server (`/nfs/home/abarnes/SSCALES/sscales_hst_halpha_contsub/data/`).
- Keep archive file names as downloaded (MUSE `ADP.*`) and map them in `config/paths.yaml`; note what each
  file is in the galaxy README.
- The PHANGS run's layout (`~/Library/CloudStorage/Dropbox/Data/Extragalactic/<gal>/`, outputs in
  `hst_contsub/`, e.g. `ngc628c`) is a worked example for the regression tests.
- Treat sSCALES data as proprietary: nothing goes to external services.

## Working with me

- Method choices go in `docs/decisions.md` with date and reason.
- Sibling project `../bubbles` will use these maps for Hα cavities; keep the output format stable.
- Don't commit unless asked.
