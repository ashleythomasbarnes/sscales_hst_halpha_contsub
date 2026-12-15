"""Core continuum-subtraction maths (Chandar et al. 2025, Eqs. 2-5).

Kept independent of FITS I/O so it can be unit-tested. The PHANGS pipeline
(`tools_contsub_main.get_contsub`) is the reference implementation.
"""
import numpy as np


def continuum_weights(pivot_narrow, pivot_blue, pivot_red):
    """Weights for the blue and red broad-bands at the narrow-band pivot (Eqs. 2-3).

    Returns (w_blue, w_red); they sum to 1. Any consistent wavelength unit.
    """
    span = pivot_red - pivot_blue
    w_red = (pivot_narrow - pivot_blue) / span
    w_blue = (pivot_red - pivot_narrow) / span
    return w_blue, w_red


def continuum_log_interp(f_blue, f_red, w_blue, w_red):
    """Continuum at the narrow-band pivot, interpolated in log space (Eq. 4).

    Inputs are flux densities (e.g. erg/s/cm2/A). Non-positive pixels give NaN.
    """
    f_blue = np.asarray(f_blue, dtype=float)
    f_red = np.asarray(f_red, dtype=float)
    with np.errstate(invalid="ignore", divide="ignore"):
        logc = w_blue * np.log10(f_blue) + w_red * np.log10(f_red)
    return 10.0 ** logc


def continuum_log_interp_err(f_cont, f_blue, f_red, sig_blue, sig_red, w_blue, w_red):
    """1-sigma error on the log-interpolated continuum, propagated from Eq. 4."""
    a = (w_blue * sig_blue / f_blue) ** 2
    b = (w_red * sig_red / f_red) ** 2
    return f_cont * np.sqrt(a + b)


def subtract_continuum(f_narrow, f_blue, f_red, pivot_narrow, pivot_blue, pivot_red):
    """Continuum-subtracted narrow-band flux density (Eq. 5) and the continuum used."""
    w_blue, w_red = continuum_weights(pivot_narrow, pivot_blue, pivot_red)
    f_cont = continuum_log_interp(f_blue, f_red, w_blue, w_red)
    return np.asarray(f_narrow, dtype=float) - f_cont, f_cont
