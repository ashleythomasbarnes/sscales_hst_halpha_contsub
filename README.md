# sSCALES HST Hα continuum subtraction

Continuum-subtracted, flux-calibrated HST Hα maps for the four sSCALES galaxies (NGC 253, NGC 300, M83/NGC 5236,
NGC 7793), anchored to MUSE in the same way as PHANGS-HST-Hα (Chandar et al. 2025, AJ 169, 150;
[arXiv:2503.18791](https://arxiv.org/abs/2503.18791)).

## Approach

1. Convert the HST narrow band and two broad bands to flux density.
2. Fix each band's background by fitting the HST image, smoothed to MUSE resolution, against a MUSE synthetic
   image through the same HST filter (offset only).
3. Correct for Milky Way extinction.
4. Estimate the continuum at the narrow-band pivot by log-linear interpolation between the broad bands, and
   subtract it.
5. Scale by the slope between the MUSE synthetic continuum-subtracted map and the MUSE DAP Hα map. This removes
   [NII] and ties the flux scale to MUSE.
6. Post-process: stars, cosmic rays, over-subtraction, error maps.

Full recipe with equations: [docs/method.md](docs/method.md). Open choices: [docs/decisions.md](docs/decisions.md).
The pipeline will be rewritten here; the PHANGS pipeline (`reduction_phangs_hst`, PyHSTHAContSub) is the reference
for the method and for regression checks.

## Layout

```
sscales_hst_halpha_contsub/
├── CLAUDE.md               working conventions
├── config/
│   ├── paths.example.yaml  copy to paths.yaml (git-ignored)
│   └── galaxies.yaml       per-galaxy filters, vsys, E(B-V), MUSE resolution (with refs)
├── src/halpha_contsub/     library (contsub.py: Eqs. 2–5 + errors; config.py)
├── tests/                  pytest
├── scripts/                pipeline steps, numbered in run order
├── docs/                   method.md, decisions.md
├── notebooks/              exploration only
├── data/
│   ├── hst_filters/        HST total-throughput curves from SVO (tracked; see its README)
│   └── <ngcNNNN>/          README.md (tracked: data, run log, fit results);
│                           hst/, muse/ inputs and products/ outputs (git-ignored)
└── figures/                generated (git-ignored)
```

## Setup

```bash
pip install -r requirements.txt                  # or: pip install -e ".[dev]"
cp config/paths.example.yaml config/paths.yaml   # then edit
python -m pytest -q
```

## Status

Started 2026-12-15. Core maths in place and tested; no data run yet. Next: find out which HST Hα and MUSE data
exist for each galaxy.
