"""HST filter throughput curves (data/hst_filters) and resampling onto a spectral grid.

Curves are total system throughput vs wavelength in Angstrom (SVO Filter Profile Service, STScI synphot).
The camera/chip stays explicit (e.g. WFC3_UVIS1 vs WFC3_UVIS2); unlike the PHANGS pipeline, the two UVIS chips
are never collapsed onto one key.
"""
from dataclasses import dataclass
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class Curve:
    camera: str          # e.g. "WFC3_UVIS2", "ACS_WFC"
    filter: str          # e.g. "F658N"
    wave: np.ndarray     # Angstrom (vacuum, as served by SVO/synphot; see docs/decisions.md)
    thru: np.ndarray     # total system throughput, dimensionless
    path: Path

    @property
    def name(self) -> str:
        return f"{self.camera}_{self.filter}"


def curve_name(path) -> tuple[str, str]:
    """('WFC3_UVIS2', 'F658N') from 'HST_WFC3_UVIS2.F658N.dat'."""
    stem = Path(path).name.removesuffix(".dat").removeprefix("HST_")
    camera, filt = stem.split(".")
    return camera, filt


def read_curve(path) -> Curve:
    wave, thru = np.loadtxt(path, unpack=True)
    order = np.argsort(wave)
    camera, filt = curve_name(path)
    return Curve(camera, filt, wave[order], thru[order], Path(path))


def read_curves(directory, names=None) -> list[Curve]:
    """All HST_*.dat curves in a directory, optionally only those whose name (CAMERA_FILTER) is in names."""
    curves = [read_curve(p) for p in sorted(Path(directory).glob("HST_*.dat"))]
    if names is not None:
        wanted = {n.upper() for n in names}
        curves = [c for c in curves if c.name.upper() in wanted or c.filter.upper() in wanted]
    return curves


def pivot(wave, thru) -> float:
    """Pivot wavelength sqrt(∫T λ dλ / ∫T/λ dλ), in the units of wave."""
    return float(np.sqrt(np.trapezoid(thru * wave, wave) / np.trapezoid(thru / wave, wave)))


def air_to_vacuum(wave_air):
    """Air → vacuum wavelength in Angstrom (Ciddor 1996 as given by Piskunov/VALD; IAU standard)."""
    w = np.asarray(wave_air, dtype=float)
    s2 = (1e4 / w) ** 2
    n = 1 + 0.00008336624212083 + 0.02408926869968 / (130.1065924522 - s2) + 0.0001599740894897 / (38.92568793293 - s2)
    return w * n


def trapezoid_widths(wave) -> np.ndarray:
    """Δλ_k such that Σ f_k Δλ_k is the trapezoid integral of f on the grid wave."""
    w = np.asarray(wave, dtype=float)
    d = np.zeros_like(w)
    d[1:] += 0.5 * np.diff(w)
    d[:-1] += 0.5 * np.diff(w)
    return d


def on_grid(curve: Curve, wave) -> np.ndarray:
    """Throughput interpolated onto wave (zero outside the curve)."""
    return np.interp(wave, curve.wave, curve.thru, left=0.0, right=0.0)


def coverage_fraction(curve: Curve, wmin: float, wmax: float) -> float:
    """Fraction of ∫T dλ that lies inside [wmin, wmax]."""
    total = np.trapezoid(curve.thru, curve.wave)
    if wmax <= curve.wave[0] or wmin >= curve.wave[-1]:
        return 0.0
    # sample the curve finely inside the window so the edges are integrated properly
    w = np.linspace(max(wmin, curve.wave[0]), min(wmax, curve.wave[-1]), 20001)
    return float(np.trapezoid(np.interp(w, curve.wave, curve.thru), w) / total)
