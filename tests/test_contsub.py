import numpy as np

from halpha_contsub.contsub import (
    continuum_log_interp,
    continuum_log_interp_err,
    continuum_weights,
    subtract_continuum,
)

# WFC3/UVIS pivots from Chandar+25 Table 3 (Angstrom)
F555W, F658N, F814W = 5308.4, 6585.6, 8039.0


def test_weights_sum_to_one_and_match_paper_example():
    wb, wr = continuum_weights(F658N, F555W, F814W)
    assert np.isclose(wb + wr, 1.0)
    assert np.isclose(wb, 0.532, atol=1e-3)
    assert np.isclose(wr, 0.468, atol=1e-3)


def test_power_law_continuum_is_recovered_exactly():
    # f = A * lam^beta is linear in log-log, but Eq. 4 interpolates log f linearly in lam,
    # so test the form it is exact for: log f linear in lambda.
    lam0, slope = 6000.0, 2e-4
    f = lambda lam: 1e-17 * 10 ** (slope * (lam - lam0))
    wb, wr = continuum_weights(F658N, F555W, F814W)
    assert np.isclose(continuum_log_interp(f(F555W), f(F814W), wb, wr), f(F658N), rtol=1e-12)


def test_pure_continuum_subtracts_to_zero_and_line_survives():
    fb, fr = 2e-18, 1e-18
    wb, wr = continuum_weights(F658N, F555W, F814W)
    cont = continuum_log_interp(fb, fr, wb, wr)
    sub, _ = subtract_continuum(cont, fb, fr, F658N, F555W, F814W)
    assert np.isclose(sub, 0.0, atol=1e-30)
    sub, _ = subtract_continuum(cont + 5e-18, fb, fr, F658N, F555W, F814W)
    assert np.isclose(sub, 5e-18)


def test_error_matches_numerical_propagation():
    fb, fr, sb, sr = 2e-18, 1e-18, 1e-20, 2e-20
    wb, wr = continuum_weights(F658N, F555W, F814W)
    c = continuum_log_interp(fb, fr, wb, wr)
    eps = 1e-24
    dcdb = (continuum_log_interp(fb + eps, fr, wb, wr) - c) / eps
    dcdr = (continuum_log_interp(fb, fr + eps, wb, wr) - c) / eps
    num = np.hypot(dcdb * sb, dcdr * sr)
    assert np.isclose(continuum_log_interp_err(c, fb, fr, sb, sr, wb, wr), num, rtol=1e-4)


def test_nonpositive_pixels_give_nan():
    wb, wr = continuum_weights(F658N, F555W, F814W)
    assert np.isnan(continuum_log_interp(-1.0, 1.0, wb, wr))
