"""Sanity checks on the MUSE synthetic HST images written by 01_muse_synth_hst_images.py.

    python scripts/02_check_muse_synth.py ngc0253 [--ha-ext NAME] [--no-maps]

Prints, and writes a quick-look figure to figures/<galaxy>_muse_synth_check.png:
  1. per image: finite fraction, coverage, 1/50/99 percentiles (1e-20 erg/s/cm2/A/arcsec2);
  2. UVIS1 vs UVIS2 versions of the same filter: median ratio and scatter (expect ~1, sub-per-cent);
  3. narrow-band line excess (NB - log-interpolated continuum from F547M and F814W, Eq. 4) x rectangular
     width, compared with the Halpha map from the MUSE line-map file: Spearman r and median ratio.
     The ratio is not expected to be 1: F657N/F658N include [NII], and for F656N the galaxy's velocity moves
     Halpha onto the filter edge. The point is a tight, spatially coherent relation of the right order.
"""
import argparse

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from halpha_contsub.config import ROOT, data_path, hst_filters_dir, products_dir
from halpha_contsub.contsub import continuum_log_interp, continuum_weights
from halpha_contsub.filters import read_curve


def load(folder, galaxy, name):
    path = folder / f"{galaxy}_muse_{name}.fits"
    if not path.exists():
        return None
    with fits.open(path) as h:
        return h[0].data.astype(np.float64), h[0].header, h["COVER"].data


def rect_width(header):
    """∫T dλ / T_max of the filter curve (Angstrom)."""
    c = read_curve(hst_filters_dir() / header["CURVE"])
    return np.trapezoid(c.thru, c.wave) / c.thru.max()


def find_ha_ext(hdul, name=None):
    if name:
        return hdul[name]
    names = [h.name for h in hdul]
    for want in ("HA6562_FLUX", "FLUX_HA", "HALPHA", "HA_FLUX", "HA"):
        for n in names:
            if want in n.upper().replace(" ", "") and "ERR" not in n.upper():
                return hdul[n]
    return None


def spearman(x, y):
    rx, ry = np.argsort(np.argsort(x)), np.argsort(np.argsort(y))
    return float(np.corrcoef(rx, ry)[0, 1])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("galaxy")
    ap.add_argument("--ha-ext", help="EXTNAME of the Halpha flux map in the line-map file (default: guess)")
    ap.add_argument("--no-maps", action="store_true", help="skip the comparison with the MUSE line maps")
    a = ap.parse_args()
    g = a.galaxy
    folder = products_dir(g) / "muse_synth"
    files = sorted(folder.glob(f"{g}_muse_*.fits"))
    names = [f.name.removeprefix(f"{g}_muse_").removesuffix(".fits") for f in files]

    print(f"== 1. images in {folder}")
    print(f"{'filter':18s} {'finite':>7s} {'cover50':>7s} {'p1':>9s} {'p50':>9s} {'p99':>9s}  BUNIT")
    imgs = {}
    for n in names:
        img, hdr, cov = load(folder, g, n)
        imgs[n] = (img, hdr)
        fin = np.isfinite(img)
        p = np.nanpercentile(img, [1, 50, 99]) if fin.any() else [np.nan] * 3
        print(f"{n:18s} {fin.mean():7.3f} {np.median(cov[fin]) if fin.any() else np.nan:7.3f} "
              f"{p[0]:9.3g} {p[1]:9.3g} {p[2]:9.3g}  {hdr['BUNIT']}")

    print("\n== 2. UVIS1 vs UVIS2 (median ratio, robust scatter) on pixels above the median")
    for n in names:
        if n.startswith("WFC3_UVIS1_") and (m := n.replace("UVIS1", "UVIS2")) in imgs:
            x, y = imgs[n][0], imgs[m][0]
            ok = np.isfinite(x) & np.isfinite(y) & (x > np.nanmedian(x))
            r = y[ok] / x[ok]
            mad = 1.4826 * np.median(abs(r - np.median(r)))
            print(f"{m:18s} / UVIS1: {np.median(r):.4f} +- {mad:.4f}")

    blue, red = "WFC3_UVIS2_F547M", "WFC3_UVIS2_F814W"
    excess = {}
    if blue in imgs and red in imgs:
        fb, hb = imgs[blue]
        fr, hr = imgs[red]
        print(f"\n== 3. line excess: NB - continuum({blue}, {red}) x rect width [1e-20 erg/s/cm2/arcsec2]")
        for n in ("WFC3_UVIS2_F656N", "WFC3_UVIS2_F657N", "WFC3_UVIS2_F658N", "ACS_WFC_F658N"):
            if n not in imgs:
                continue
            fn, hn = imgs[n]
            wb, wr = continuum_weights(hn["PHOTPLAM"], hb["PHOTPLAM"], hr["PHOTPLAM"])
            cont = continuum_log_interp(fb, fr, wb, wr)
            excess[n] = (fn - cont) * rect_width(hn)
            print(f"{n:18s} weights blue/red {wb:.3f}/{wr:.3f}, rect width {rect_width(hn):6.1f} A, "
                  f"median excess {np.nanmedian(excess[n]):.3g}, p99 {np.nanpercentile(excess[n], 99):.3g}")

    ha = None
    if not a.no_maps and excess:
        mpath = data_path(g, "muse", "maps")
        with fits.open(mpath, memmap=True) as hdul:
            print(f"\nline-map file {mpath.name}: extensions {[h.name for h in hdul]}")
            ext = find_ha_ext(hdul, a.ha_ext)
            if ext is None:
                print("no Halpha extension found: rerun with --ha-ext NAME")
            else:
                ha = ext.data.astype(np.float64)
                print(f"Halpha map: {ext.name}, shape {ha.shape}, BUNIT {ext.header.get('BUNIT')!r}")
                ref = next(iter(imgs.values()))[1]
                if ha.shape != (ref["NAXIS2"], ref["NAXIS1"]):
                    from reproject import reproject_interp
                    print("  different grid: reprojecting onto the synthetic-image grid")
                    ha, _ = reproject_interp((ha, WCS(ext.header).celestial), WCS(ref).celestial,
                                             shape_out=(ref["NAXIS2"], ref["NAXIS1"]))
                pixarea = ref["PIXAREA"]
                if "arcsec" not in str(ext.header.get("BUNIT", "")).lower():
                    ha = ha / pixarea
                    print(f"  assumed per pixel: divided by {pixarea:.4f} arcsec2 (check BUNIT above)")
        if ha is not None:
            bright = np.isfinite(ha) & (ha > np.nanpercentile(ha, 90))
            for n, e in excess.items():
                ok = bright & np.isfinite(e)
                r = e[ok] / ha[ok]
                print(f"{n:18s} vs MUSE Halpha (top 10% Halpha pixels): Spearman r {spearman(e[ok], ha[ok]):.3f}, "
                      f"median ratio {np.median(r):.3f}, 16-84% {np.percentile(r, 16):.3f}-{np.percentile(r, 84):.3f}")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    panels = [(n, imgs[n][0]) for n in ("WFC3_UVIS2_F555W", "WFC3_UVIS2_F814W", "WFC3_UVIS2_F658N") if n in imgs]
    panels += [(f"{n} excess", e) for n, e in excess.items()][:2]
    if ha is not None:
        panels.append(("MUSE Halpha", ha))
    fig, axes = plt.subplots(len(panels), 1, figsize=(12, 2.6 * len(panels)))
    for ax, (title, im) in zip(np.atleast_1d(axes), panels):
        lo, hi = np.nanpercentile(im, [1, 99.5])
        ax.imshow(np.arcsinh(im / max(hi, 1e-30) * 10), origin="lower", cmap="gray_r",
                  vmin=np.arcsinh(lo / max(hi, 1e-30) * 10), vmax=np.arcsinh(10), interpolation="nearest")
        ax.set_title(title, fontsize=9)
        ax.set_xticks([]), ax.set_yticks([])
    out = ROOT / "figures" / f"{g}_muse_synth_check.png"
    out.parent.mkdir(exist_ok=True)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    print(f"\nfigure: {out}")


if __name__ == "__main__":
    main()
