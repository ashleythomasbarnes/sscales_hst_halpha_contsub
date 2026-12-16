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
- **θ_HST**: 0.07″ (code) or 0.1″ (paper)?
- **Proprietary data**: are the sSCALES HST/MUSE data proprietary? Treat them as such until confirmed.

## Log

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
