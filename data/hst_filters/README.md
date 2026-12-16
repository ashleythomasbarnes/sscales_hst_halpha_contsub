# HST filter throughput curves

Total system throughput curves for the HST filters used (or likely to be used) in the continuum subtraction.
They are used to build MUSE synthetic images through the same HST bandpasses, and for bandpass quantities
(pivot wavelength, widths, unit response) when converting between count rates and fluxes.

## Source

All curves come from the SVO Filter Profile Service, which serves the STScI (synphot) throughputs, e.g.
<https://svo2.cab.inta-csic.es/theory/fps/index.php?id=HST/WFC3_UVIS1.F656N>. Replace the `id=` with the
file name minus `HST_` and `.dat` (`HST/ACS_WFC.F658N`, `HST/WFC3_UVIS2.F814W`, ...) to get any other one.
SVO derives the curves with stsynphot from the STScI throughput files; for WFC3/UVIS its VOTable cites the
Oct 2020 photometric calibration (Bajaj et al. 2020, Calamida et al. 2021). The retrieval dates are not
recorded (file dates range from late 2023 to 2026); re-download if the STScI calibration is updated.

## Format

- One file per camera/chip and filter: `HST_<camera>.<filter>.dat`, where camera is `ACS_WFC`,
  `WFC3_UVIS1` or `WFC3_UVIS2`.
- Plain ASCII, two whitespace-separated columns, no header:
  1. wavelength in Å, **vacuum**. WFC3 IHB §6.5 and App. A.2.1: lab scans in air, converted to vacuum; stsynphot
     and the ETC assume vacuum. The ACS handbook doesn't say, but the curves are from the same stsynphot
     system. MUSE cubes are in air (`CTYPE3='AWAV'`), so convert before applying a curve.
  2. total system throughput, dimensionless (filter × OTA × detector QE; not the filter transmission alone).
- Readable with `synphot.SpectralElement.from_file(path)` (as the PHANGS pipeline does) or
  `numpy.loadtxt(path, unpack=True)`.

## Contents

Pivot wavelength, FWHM and rectangular width (∫T dλ / T_max) computed from these files with a trapezoidal
integral. The narrow-band pivots match the WFC3 and ACS instrument handbook values.

| File | Range (Å) | Pivot (Å) | FWHM (Å) | Rect. width (Å) | Peak T | Role |
|---|---|---|---|---|---|---|
| `HST_ACS_WFC.F550M.dat` | 5145–6075 | 5581.4 | 545.0 | 532.8 | 0.366 | continuum |
| `HST_ACS_WFC.F555W.dat` | 4466–6400 | 5361.0 | 1239.0 | 1124.6 | 0.366 | continuum |
| `HST_ACS_WFC.F658N.dat` | 6435–6734 | 6584.0 | 71.0 | 74.9 | 0.444 | Hα+[NII] |
| `HST_ACS_WFC.F814W.dat` | 6738–9778 | 8045.5 | 1858.0 | 1741.5 | 0.439 | continuum |
| `HST_WFC3_UVIS1.F438W.dat` | 3779–4777 | 4326.2 | 673.0 | 614.6 | 0.244 | continuum (blue) |
| `HST_WFC3_UVIS1.F555W.dat` | 4323–7674 | 5308.4 | 1580.0 | 1565.4 | 0.288 | continuum |
| `HST_WFC3_UVIS1.F656N.dat` | 6543–6578 | 6561.5 | 17.5 | 17.6 | 0.227 | Hα |
| `HST_WFC3_UVIS1.F657N.dat` | 6435–6724 | 6566.6 | 124.2 | 121.0 | 0.253 | Hα+[NII] |
| `HST_WFC3_UVIS1.F658N.dat` | 6559–6612 | 6585.6 | 27.5 | 27.5 | 0.248 | Hα+[NII] |
| `HST_WFC3_UVIS1.F814W.dat` | 6894–9831 | 8039.0 | 1565.1 | 1565.2 | 0.232 | continuum |
| `HST_WFC3_UVIS2.F547M.dat` | 4977–5997 | 5447.2 | 712.6 | 649.4 | 0.271 | continuum |
| `HST_WFC3_UVIS2.F555W.dat` | 4323–7673 | 5307.9 | 1577.0 | 1562.5 | 0.285 | continuum |
| `HST_WFC3_UVIS2.F656N.dat` | 6543–6578 | 6561.5 | 17.5 | 17.6 | 0.229 | Hα |
| `HST_WFC3_UVIS2.F657N.dat` | 6435–6724 | 6566.6 | 124.2 | 121.0 | 0.252 | Hα+[NII] |
| `HST_WFC3_UVIS2.F658N.dat` | 6559–6612 | 6585.6 | 27.5 | 27.5 | 0.251 | Hα+[NII] |
| `HST_WFC3_UVIS2.F673N.dat` | 6550–6918 | 6766.0 | 119.1 | 117.7 | 0.246 | [SII] / red continuum |
| `HST_WFC3_UVIS2.F814W.dat` | 6894–9829 | 8029.3 | 1523.1 | 1548.9 | 0.231 | continuum |

F547M and F673N exist only for UVIS2, F438W only for UVIS1; add the other chip from SVO if a galaxy needs it.

## Notes

- **UVIS1 vs UVIS2.** The two WFC3/UVIS chips have slightly different QE curves, so the curves differ at the
  per-cent level in throughput and by up to ~10 Å in pivot for F814W. Use the chip the data were taken on (or
  the one covering the galaxy) rather than treating them as interchangeable.
- **PHANGS pipeline behaviour.** `get_bandpassinfo` in the PHANGS pipeline (`modules/tools_contsub_misc.py`)
  maps both `UVIS1` and `UVIS2` to the same key `UVIS_<filter>` and reads files in sorted order, so where both
  chips exist the UVIS2 curve silently wins. It also hard-codes this directory's old location
  (`~/Dropbox/work/Smallprojects/galaxies/data_misc/hst_filters/`). Keep the chip explicit in the rewrite.
- **Narrow bands and velocity.** F656N is only ~17.5 Å wide (FWHM), so the systemic velocity and rotation of
  each galaxy shift Hα noticeably across the bandpass. F657N passes both [NII]λλ6548,6583 lines, F658N mainly
  [NII]λ6583, and F656N little [NII].
  See `docs/method.md` for how this enters the [NII] correction.
