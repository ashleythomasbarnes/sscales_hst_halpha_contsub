"""Synthetic HST filter images from a MUSE cube, streamed in one pass.

Each filter image is a weighted sum of wavelength slices,

    img_f = Σ_k w_f,k · F_λ,k,    w_f,k = T_f(λ_k) λ_k Δλ_k / Σ_k T_f(λ_k) λ_k Δλ_k,

i.e. the photon-weighted mean f_λ through the filter (the HST PHOTFLAM definition, = <f_ν> c / λ_pivot²).
The weights are normalised over the part of the curve the cube covers, which treats the spectrum as flat
beyond the cube's ends (as PHANGS did).

Because wavelength is the slowest FITS axis, a block of consecutive slices is one contiguous run on disk.
The cube is read slab by slab straight from the file (no memmap, no full load), every filter is accumulated
in the same pass, and NaN voxels are handled by tracking the weight of finite data per spaxel, so spectra with
gaps are renormalised rather than biased low.
"""
from __future__ import annotations

import json
import logging
import os
import time
from collections import deque
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
from astropy import constants as const
from astropy import units as u
from astropy.io import fits
from astropy.wcs import WCS

from .filters import Curve, air_to_vacuum, coverage_fraction, on_grid, pivot, trapezoid_widths

log = logging.getLogger(__name__)

BUNIT = "1e-20 erg / (s cm2 Angstrom arcsec2)"
C_AA = const.c.to(u.AA / u.s).value


# --------------------------------------------------------------------------------------------- cube metadata

@dataclass
class CubeInfo:
    path: Path
    ext: int                 # HDU index of the data extension
    offset: int              # byte offset of the data in the file
    shape: tuple             # (nz, ny, nx), numpy order
    dtype: np.dtype          # on-disk dtype, e.g. >f4
    header: fits.Header      # data-extension header
    primary: fits.Header

    @property
    def npix(self) -> int:
        return self.shape[1] * self.shape[2]

    @property
    def slice_bytes(self) -> int:
        return self.npix * self.dtype.itemsize


def open_cube_info(path, ext="DATA") -> CubeInfo:
    """Header, shape and data offset of a cube extension, without reading the data."""
    path = Path(path)
    with fits.open(path, memmap=False, lazy_load_hdus=True) as hdul:
        idx = hdul.index_of(ext)
        hdr = hdul[idx].header.copy()
        primary = hdul[0].header.copy()
        offset = hdul.fileinfo(idx)["datLoc"]
    if hdr.get("NAXIS") != 3:
        raise ValueError(f"{path}[{ext}] is not a 3-D cube (NAXIS={hdr.get('NAXIS')})")
    if hdr.get("BSCALE", 1) != 1 or hdr.get("BZERO", 0) != 0:
        raise ValueError("scaled data (BSCALE/BZERO) not supported: read would need rescaling")
    dtype = {-32: np.dtype(">f4"), -64: np.dtype(">f8")}.get(hdr["BITPIX"])
    if dtype is None:
        raise ValueError(f"BITPIX={hdr['BITPIX']} not supported")
    shape = (hdr["NAXIS3"], hdr["NAXIS2"], hdr["NAXIS1"])
    return CubeInfo(path, idx, offset, shape, dtype, hdr, primary)


def cube_wavelengths(hdr) -> np.ndarray:
    """Wavelength of each slice in Angstrom, as given by the header (air if CTYPE3='AWAV')."""
    n = hdr["NAXIS3"]
    step = hdr.get("CD3_3", hdr.get("CDELT3"))
    if step is None:
        raise ValueError("no CD3_3 or CDELT3 in header")
    wave = hdr["CRVAL3"] + (np.arange(n) + 1 - hdr.get("CRPIX3", 1.0)) * step
    unit = u.Unit(hdr.get("CUNIT3", "Angstrom"))
    return (wave * unit).to(u.AA).value


def is_air(hdr) -> bool:
    return hdr.get("CTYPE3", "").strip().upper().startswith("AWAV")


def celestial_wcs(hdr) -> WCS:
    return WCS(hdr, naxis=2)


def pixel_area_arcsec2(hdr) -> float:
    from astropy.wcs.utils import proj_plane_pixel_area
    return float((proj_plane_pixel_area(celestial_wcs(hdr)) * u.deg**2).to(u.arcsec**2).value)


# --------------------------------------------------------------------------------------------- weights

@dataclass
class FilterWeights:
    curves: list[Curve]
    W: np.ndarray            # (n_filters, n_wave), each row sums to 1
    covfrac: np.ndarray      # fraction of ∫T dλ inside the cube's range
    pivot: np.ndarray        # pivot wavelength over the covered part, Angstrom (vacuum if converted)
    vacuum: bool             # True if the cube grid was converted to vacuum before applying the curves
    skipped: list = field(default_factory=list)   # (name, covfrac) of curves below min_covfrac

    @property
    def names(self) -> list[str]:
        return [c.name for c in self.curves]

    @property
    def k_range(self) -> tuple[int, int]:
        """First and last+1 slice with non-zero weight in any filter."""
        nz = np.flatnonzero(self.W.any(axis=0))
        return int(nz[0]), int(nz[-1]) + 1


def filter_weights(curves, wave_cube, air=True, to_vacuum=True, min_covfrac=0.5) -> FilterWeights:
    """Weights matrix for all curves on the cube's wavelength grid.

    If the cube is in air and to_vacuum is set, the grid is converted to vacuum first (the HST curves are
    in vacuum). Curves covering less than min_covfrac of their ∫T dλ are skipped.
    """
    wave = air_to_vacuum(wave_cube) if (air and to_vacuum) else np.asarray(wave_cube, float)
    dl = trapezoid_widths(wave)
    keep, rows, cov, piv, skipped = [], [], [], [], []
    for c in curves:
        f = coverage_fraction(c, wave[0], wave[-1])
        if f < min_covfrac:
            skipped.append((c.name, f))
            continue
        t = on_grid(c, wave)
        raw = t * wave * dl
        keep.append(c)
        rows.append(raw / raw.sum())
        cov.append(f)
        piv.append(np.sqrt(raw.sum() / np.sum(t / wave * dl)))
    if not keep:
        raise ValueError("no filter curve overlaps the cube")
    return FilterWeights(keep, np.array(rows), np.array(cov), np.array(piv), bool(air and to_vacuum), skipped)


# --------------------------------------------------------------------------------------------- streaming

def read_slab(info: CubeInfo, k0: int, k1: int) -> np.ndarray:
    """Slices k0..k1-1 as a native-endian (k1-k0, npix) array, read in one sequential run."""
    n = (k1 - k0) * info.npix
    buf = np.empty(n, dtype=info.dtype)
    mv = memoryview(buf).cast("B")
    with open(info.path, "rb", buffering=0) as f:
        f.seek(info.offset + k0 * info.slice_bytes)
        got = 0
        while got < mv.nbytes:
            r = f.readinto(mv[got:])
            if not r:
                raise EOFError(f"short read at slice {k0}: {got} of {mv.nbytes} bytes")
            got += r
    buf.byteswap(inplace=True)
    return buf.view(info.dtype.newbyteorder("=")).reshape(k1 - k0, info.npix)


class GapFill:
    """Fill NaN channels inside a fixed wavelength gap with a straight line between two side windows.

    Meant for the MUSE AO laser notch (NaD, ~5760-6050 A), which blanks a block of channels in AO pointings.
    Everything stays linear in the data, so it is accumulated in the same pass:
      - per spaxel: sum, count and mean wavelength of finite data in a window below and above the gap;
      - per filter touching the gap: the filter weight of NaN gap channels, and that weight times λ.
    At the end the missing part of each filter integral is Σ_missing w_k (a + b λ_k), with the line (a, b)
    through the two window means. Only NaN channels inside the gap are filled; real data are never replaced,
    and NaNs elsewhere are still handled by renormalisation.
    """

    ARRAYS = ("wmiss", "wlmiss", "sL", "nL", "lL", "sR", "nR", "lR")

    def __init__(self, wave, W, gap=(5750.0, 6060.0), window=100.0, min_window_frac=0.5):
        self.wave = np.asarray(wave, float)        # cube grid as in the header (air for MUSE)
        self.gap, self.window = (float(gap[0]), float(gap[1])), float(window)
        lo, hi = self.gap
        self.lam_c = 0.5 * (lo + hi)               # centre λ, keeps float32 products well conditioned
        self.kg = np.flatnonzero((self.wave >= lo) & (self.wave <= hi))
        self.kL = np.flatnonzero((self.wave >= lo - window) & (self.wave < lo))
        self.kR = np.flatnonzero((self.wave > hi) & (self.wave <= hi + window))
        if not (len(self.kg) and len(self.kL) and len(self.kR)):
            raise ValueError(f"gap {gap} +- {window} A not inside the cube's wavelength range")
        self.filters = np.flatnonzero(W[:, self.kg].sum(axis=1) > 0)
        self.Wg = W[np.ix_(self.filters, self.kg)]
        self.min_n = (min_window_frac * len(self.kL), min_window_frac * len(self.kR))

    def describe(self) -> dict:
        return {"gap": self.gap, "window": self.window}

    def allocate(self, npix):
        ng = len(self.filters)
        self.wmiss, self.wlmiss = np.zeros((ng, npix)), np.zeros((ng, npix))
        for k in ("sL", "nL", "lL", "sR", "nR", "lR"):
            setattr(self, k, np.zeros(npix))

    def state(self) -> dict:
        return {f"gap_{k}": getattr(self, k) for k in self.ARRAYS}

    def load(self, ck):
        for k in self.ARRAYS:
            getattr(self, k)[:] = ck[f"gap_{k}"]

    def accumulate(self, sub, fin, k0, p0, p1):
        """sub: NaN-zeroed slab chunk (slices k0.., pixels p0:p1); fin: its isfinite mask."""
        k1 = k0 + sub.shape[0]
        for kk, s_, n_, l_ in ((self.kL, self.sL, self.nL, self.lL), (self.kR, self.sR, self.nR, self.lR)):
            k = kk[(kk >= k0) & (kk < k1)]
            if len(k):
                f = fin[k - k0].astype(np.float32)
                s_[p0:p1] += sub[k - k0].sum(axis=0, dtype=np.float64)
                n_[p0:p1] += f.sum(axis=0, dtype=np.float64)
                l_[p0:p1] += (self.wave[k] - self.lam_c).astype(np.float32) @ f
        sel = (self.kg >= k0) & (self.kg < k1)
        if sel.any():
            k = self.kg[sel]
            miss = (~fin[k - k0]).astype(np.float32)
            wg = self.Wg[:, sel]
            self.wmiss[:, p0:p1] += wg.astype(np.float32) @ miss
            self.wlmiss[:, p0:p1] += (wg * (self.wave[k] - self.lam_c)).astype(np.float32) @ miss

    def apply(self, acc, wfin):
        """Add the filled flux and weight to acc/wfin (n_filters, npix) in place; returns the filled weight."""
        filled = np.zeros_like(wfin)
        ok = (self.nL >= self.min_n[0]) & (self.nR >= self.min_n[1])
        with np.errstate(invalid="ignore", divide="ignore"):
            fl, fr = self.sL / self.nL, self.sR / self.nR
            ll, lr = self.lL / self.nL, self.lR / self.nR
            slope = (fr - fl) / (lr - ll)
        ok &= np.isfinite(slope)
        for j, f in enumerate(self.filters):
            wm, wl = self.wmiss[j], self.wlmiss[j]
            add = fl * wm + slope * (wl - ll * wm)
            acc[f, ok] += add[ok]
            wfin[f, ok] += wm[ok]
            filled[f, ok] = wm[ok]
        return filled


def accumulate_slab(slab, Wb, acc, wfin, pix_chunk=1 << 20, gapfill=None, k0=0):
    """acc += Wb @ slab (NaN → 0), wfin += Wb @ isfinite(slab), in spatial chunks to bound memory.

    slab is modified in place (NaNs zeroed). gapfill (GapFill) collects its sums from the same chunks.
    """
    Wb32 = Wb.astype(np.float32)
    npix = slab.shape[1]
    for p0 in range(0, npix, pix_chunk):
        p1 = min(p0 + pix_chunk, npix)
        sub = slab[:, p0:p1]
        fin = np.isfinite(sub)
        sub[~fin] = 0.0
        acc[:, p0:p1] += Wb32 @ sub
        wfin[:, p0:p1] += Wb32 @ fin.astype(np.float32)
        if gapfill is not None:
            gapfill.accumulate(sub, fin, k0, p0, p1)


def _fingerprint(info: CubeInfo, fw: FilterWeights, gapfill=None) -> str:
    return json.dumps({"cube": info.path.name, "size": info.path.stat().st_size, "shape": list(info.shape),
                       "filters": fw.names, "vacuum": fw.vacuum,
                       "gapfill": gapfill.describe() if gapfill else None})


def stream_filter_images(info: CubeInfo, fw: FilterWeights, block=256, readers=1, checkpoint=None,
                         checkpoint_every=4, resume=False, pix_chunk=1 << 20, stop_after=None, gapfill=None):
    """One pass over the cube. Returns (acc, wfin, filled), each (n_filters, ny, nx) float64.

    filled is the filter weight added by gapfill (zeros if gapfill is None); acc and wfin include it.

    block      slices per slab (one sequential read each).
    readers    concurrent reader threads; up to readers slabs are prefetched while one is being summed.
    checkpoint path of an .npz written every checkpoint_every slabs (atomic replace) and on stop.
    resume     continue from checkpoint if it matches this cube and filter set.
    stop_after stop after this many slabs (for tests); returns None.
    gapfill    GapFill to interpolate across a fixed gap (e.g. the AO notch), or None.
    """
    nf, (nz, ny, nx), npix = len(fw.curves), info.shape, info.npix
    kmin, kmax = fw.k_range
    acc = np.zeros((nf, npix))
    wfin = np.zeros((nf, npix))
    if gapfill is not None:
        gapfill.allocate(npix)
    fp = _fingerprint(info, fw, gapfill)
    k_start = kmin
    if checkpoint is not None:
        checkpoint = Path(checkpoint)
    if resume and checkpoint is not None and checkpoint.exists():
        with np.load(checkpoint) as ck:
            if str(ck["fingerprint"]) != fp:
                raise ValueError(f"checkpoint {checkpoint} is for a different cube or filter set")
            acc[:], wfin[:] = ck["acc"], ck["wfin"]
            if gapfill is not None:
                gapfill.load(ck)
            k_start = int(ck["next_k"])
        log.info("resuming from slice %d (checkpoint %s)", k_start, checkpoint)

    slabs = [(k, min(k + block, kmax)) for k in range(k_start, kmax, block)]
    total_gb = sum(k1 - k0 for k0, k1 in slabs) * info.slice_bytes / 1e9
    log.info("%d slabs of up to %d slices, %.1f GB to read, %d filter(s), %d reader(s)",
             len(slabs), block, total_gb, nf, readers)

    def save(next_k):
        if checkpoint is None:
            return
        tmp = checkpoint.with_name(checkpoint.stem + ".tmp.npz")
        np.savez(tmp, acc=acc, wfin=wfin, next_k=next_k, fingerprint=fp,
                 **(gapfill.state() if gapfill is not None else {}))
        os.replace(tmp, checkpoint)

    t0, done_gb = time.time(), 0.0
    with ThreadPoolExecutor(max_workers=max(1, readers)) as pool:
        queue = deque()
        it = iter(slabs)
        for s in it:
            queue.append((s, pool.submit(read_slab, info, *s)))
            if len(queue) >= max(1, readers):
                break
        n_done = 0
        while queue:
            (k0, k1), fut = queue.popleft()
            slab = fut.result()
            nxt = next(it, None)          # keep the pipeline full while this slab is summed
            if nxt is not None:
                queue.append((nxt, pool.submit(read_slab, info, *nxt)))
            accumulate_slab(slab, fw.W[:, k0:k1], acc, wfin, pix_chunk, gapfill, k0)
            del slab
            n_done += 1
            done_gb += (k1 - k0) * info.slice_bytes / 1e9
            dt = time.time() - t0
            rate = done_gb / dt if dt > 0 else float("nan")
            log.info("slab %d/%d slices %d-%d: %.1f/%.1f GB, %.2f GB/s, ETA %.1f min",
                     n_done, len(slabs), k0, k1 - 1, done_gb, total_gb, rate,
                     (total_gb - done_gb) / rate / 60 if rate > 0 else float("nan"))
            if stop_after is not None and n_done >= stop_after:
                for _, f in queue:
                    f.cancel()
                save(k1)
                return None
            if n_done % checkpoint_every == 0 and queue:
                save(k1)
    save(kmax)
    filled = gapfill.apply(acc, wfin) if gapfill is not None else np.zeros_like(wfin)
    if gapfill is not None:
        log.info("gap fill %s A: filled weight > 0 in %d spaxel-filter pairs", gapfill.gap, (filled > 0).sum())
    return acc.reshape(nf, ny, nx), wfin.reshape(nf, ny, nx), filled.reshape(nf, ny, nx)


# --------------------------------------------------------------------------------------------- output

def finalize(acc_f, wfin_f, pixarea, min_cov=0.9):
    """Surface-brightness image and coverage map for one filter (float32)."""
    with np.errstate(invalid="ignore", divide="ignore"):
        img = acc_f / wfin_f / pixarea
    img[~(wfin_f >= min_cov)] = np.nan
    return img.astype(np.float32), wfin_f.astype(np.float32)


def to_jy_per_pixel(pixarea, pivot_aa) -> float:
    """Factor from 1e-20 erg/s/cm²/Å/arcsec² to Jy per pixel at the given pivot."""
    return 1e-20 * pixarea * pivot_aa**2 / C_AA * 1e23


def write_filter_image(path, image, cover, info: CubeInfo, fw: FilterWeights, i: int, pixarea, min_cov,
                       target=None, extra=None, filled=None, gapfill=None):
    c = fw.curves[i]
    hdr = celestial_wcs(info.header).to_header()
    hdr["BUNIT"] = (BUNIT, "per arcsec2")
    hdr["TARGNAME"] = target or info.primary.get("OBJECT", "")
    hdr["CAMERA"] = c.camera
    hdr["FILTER"] = c.filter
    hdr["PHOTPLAM"] = (pivot(c.wave, c.thru), "[A] pivot, full curve (as HST)")
    hdr["PIVCOV"] = (float(fw.pivot[i]), "[A] pivot, part inside cube")
    hdr["COVFRAC"] = (float(fw.covfrac[i]), "frac of int T dlam in cube")
    hdr["PIXAREA"] = (pixarea, "[arcsec2] pixel area")
    hdr["TOJYPIX"] = (to_jy_per_pixel(pixarea, fw.pivot[i]), "x image = Jy/pix (at PIVCOV)")
    hdr["AIRVAC"] = ("vacuum" if fw.vacuum else ("air" if is_air(info.header) else "vacuum"),
                     "frame curves applied in")
    hdr["MINCOV"] = (min_cov, "NaN below this coverage")
    hdr["CUBEFILE"] = info.path.name
    hdr["CURVE"] = c.path.name
    hdr["DATE"] = time.strftime("%Y-%m-%dT%H:%M:%S")
    hdr["HISTORY"] = "MUSE synthetic HST image (halpha_contsub.synthphot):"
    hdr["HISTORY"] = "photon-weighted mean f_lambda through the filter curve;"
    hdr["HISTORY"] = "NaN voxels excluded, weights renormalised per spaxel."
    if gapfill is not None:
        hdr["FILLGAP"] = (f"{gapfill.gap[0]:.0f}-{gapfill.gap[1]:.0f}", "[A, cube frame] NaN gap filled linearly")
        hdr["FILLWIN"] = (gapfill.window, "[A] side windows for the gap fill")
    for k, v in (extra or {}).items():
        hdr[k] = v
    hcov = celestial_wcs(info.header).to_header()
    hcov["BUNIT"] = ("", "filter weight with data (incl. filled)")
    hdus = [fits.PrimaryHDU(image, hdr), fits.ImageHDU(cover, hcov, name="COVER")]
    if filled is not None:
        hfil = hcov.copy()
        hfil["BUNIT"] = ("", "filter weight filled across the gap")
        hdus.append(fits.ImageHDU(np.asarray(filled, np.float32), hfil, name="FILLED"))
    hdul = fits.HDUList(hdus)
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    hdul.writeto(path, overwrite=True)
