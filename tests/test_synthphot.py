import numpy as np
import pytest
from astropy.io import fits
from scipy.integrate import simpson

from halpha_contsub.config import hst_filters_dir
from halpha_contsub.filters import air_to_vacuum, read_curve, read_curves
from halpha_contsub.synthphot import (C_AA, GapFill, cube_wavelengths, filter_weights, finalize, open_cube_info,
                                      pixel_area_arcsec2, read_slab, stream_filter_images, write_filter_image)

FILT = hst_filters_dir()
NAMES = ["WFC3_UVIS2_F555W", "WFC3_UVIS2_F658N", "WFC3_UVIS2_F814W", "WFC3_UVIS1_F656N"]


def make_cube(path, data, crval=4600.0, step=1.25, ctype="AWAV"):
    """MUSE-like file: empty primary + DATA extension, rotated 0.2" pixels."""
    nz, ny, nx = data.shape
    h = fits.Header()
    h["CTYPE1"], h["CTYPE2"], h["CTYPE3"] = "RA---TAN", "DEC--TAN", ctype
    h["CRVAL1"], h["CRVAL2"], h["CRVAL3"] = 11.888, -25.288, crval
    h["CRPIX1"], h["CRPIX2"], h["CRPIX3"] = nx / 2, ny / 2, 1.0
    a, b = -4.3174775636498e-05, -3.4962243947213e-05     # NGC 253 cube CD matrix
    h["CD1_1"], h["CD1_2"], h["CD2_1"], h["CD2_2"] = a, b, b, -a
    h["CD3_3"], h["CUNIT3"] = step, "Angstrom"
    h["BUNIT"] = "10**(-20)angstrom**(-1).cm**(-2).erg.s**(-1)"
    fits.HDUList([fits.PrimaryHDU(header=fits.Header({"OBJECT": "TEST"})),
                  fits.ImageHDU(data.astype(np.float32), h, name="DATA")]).writeto(path)
    return path


@pytest.fixture
def cube(tmp_path):
    rng = np.random.default_rng(1)
    nz, ny, nx = 3841, 5, 4
    wave = 4600 + 1.25 * np.arange(nz)
    spec = 100 * (wave / 6000) ** -1.5                     # smooth continuum
    data = spec[:, None, None] * (1 + 0.2 * rng.random((1, ny, nx)))
    data = data + rng.normal(0, 1, (nz, ny, nx))
    data[:, 0, 0] = np.nan                                 # off the mosaic
    data[1000:1400, 1, 1] = np.nan                         # gap in one spectrum
    return make_cube(tmp_path / "cube.fits", data), data


def in_memory(data, fw):
    d = np.nan_to_num(data.astype(np.float64))
    fin = np.isfinite(data).astype(np.float64)
    return np.tensordot(fw.W, d, 1), np.tensordot(fw.W, fin, 1)


def test_header_reading(cube):
    info = open_cube_info(cube[0])
    assert info.shape == (3841, 5, 4)
    wave = cube_wavelengths(info.header)
    assert wave[0] == 4600 and np.isclose(wave[-1], 9400)
    assert np.isclose(pixel_area_arcsec2(info.header), 0.04, rtol=1e-6)
    np.testing.assert_array_equal(read_slab(info, 10, 13).reshape(3, 5, 4), cube[1][10:13].astype(np.float32))


def test_weights_sum_to_one_and_skip_out_of_range():
    wave = 4600 + 1.25 * np.arange(3841)
    fw = filter_weights(read_curves(FILT), wave)
    assert np.allclose(fw.W.sum(axis=1), 1)
    assert "WFC3_UVIS1_F438W" in [n for n, _ in fw.skipped]
    assert np.isclose(air_to_vacuum(6562.80), 6564.61, atol=0.01)


def test_flat_flambda_and_single_line():
    wave = 4600 + 1.25 * np.arange(3841)
    c = read_curve(FILT / "HST_WFC3_UVIS2.F658N.dat")
    fw = filter_weights([c], wave, air=False)
    assert np.isclose(fw.W[0] @ np.full(wave.size, 7.0), 7.0)
    # a line (one channel, flux F*1.25) at lam0: mean f_lambda = F*1.25 * T(lam0) lam0 / ∫T lam dlam
    k = np.argmin(abs(wave - 6585))
    spec = np.zeros(wave.size)
    spec[k] = 1000.0
    expected = 1000.0 * 1.25 * np.interp(wave[k], c.wave, c.thru) * wave[k] / np.trapezoid(c.thru * c.wave, c.wave)
    assert np.isclose(fw.W[0] @ spec, expected, rtol=1e-3)


@pytest.mark.parametrize("block,readers", [(1, 1), (7, 2), (500, 3), (4000, 1)])
def test_streaming_equals_in_memory(cube, block, readers):
    info = open_cube_info(cube[0])
    fw = filter_weights(read_curves(FILT, NAMES), cube_wavelengths(info.header))
    acc, wfin, _ = stream_filter_images(info, fw, block=block, readers=readers)
    acc0, wfin0 = in_memory(cube[1].astype(np.float32), fw)
    np.testing.assert_allclose(acc, acc0, rtol=1e-5)
    np.testing.assert_allclose(wfin, wfin0, rtol=1e-5, atol=1e-7)


def test_resume_after_interrupt(cube, tmp_path):
    info = open_cube_info(cube[0])
    fw = filter_weights(read_curves(FILT, NAMES), cube_wavelengths(info.header))
    ck = tmp_path / "ck.npz"
    assert stream_filter_images(info, fw, block=300, checkpoint=ck, stop_after=5) is None
    acc, wfin, _ = stream_filter_images(info, fw, block=211, checkpoint=ck, resume=True)
    acc0, wfin0, _ = stream_filter_images(info, fw, block=300)
    np.testing.assert_allclose(acc, acc0, rtol=1e-6)
    other = filter_weights(read_curves(FILT, NAMES[:2]), cube_wavelengths(info.header))
    with pytest.raises(ValueError):
        stream_filter_images(info, other, checkpoint=ck, resume=True)


def test_nan_handling_renormalises(tmp_path):
    # flat spectra (f_lambda = 50 * scale), so renormalising over a gap is exact
    nz, ny, nx = 3841, 3, 3
    data = np.full((nz, ny, nx), 50.0) * np.arange(1, ny * nx + 1).reshape(1, ny, nx)
    data[:, 0, 0] = np.nan                                 # off the mosaic
    data[1000:1400, 1, 1] = np.nan                         # gap inside F555W
    info = open_cube_info(make_cube(tmp_path / "flat.fits", data))
    fw = filter_weights(read_curves(FILT, NAMES), cube_wavelengths(info.header))
    acc, wfin, _ = stream_filter_images(info, fw, block=256)
    pixarea = pixel_area_arcsec2(info.header)
    i555 = fw.names.index("WFC3_UVIS2_F555W")
    img, cov = finalize(acc[i555], wfin[i555], pixarea, min_cov=0.5)
    assert np.isnan(img[0, 0]) and cov[0, 0] == 0
    assert 0.5 < cov[1, 1] < 1
    np.testing.assert_allclose(img[1:, :] * pixarea, data[0, 1:, :], rtol=1e-6)   # gap: not biased low
    img_strict, _ = finalize(acc[i555], wfin[i555], pixarea, min_cov=0.99)
    assert np.isnan(img_strict[1, 1]) and np.isfinite(img_strict[1, 2])


def phangs_filter_flux(spec, wave, filt_wave, filt):
    """PHANGS scratch/hst_filter_checks/convolve_filter.filter_flux (AB branch), with simpson for simps.

    spec in 1e-20 erg/s/cm2/A per pixel; returns <f_nu> in 1e-20 erg/s/cm2/Hz (MUSE_HST.py then x1000 -> Jy).
    """
    newfilt = np.interp(wave, filt_wave, filt, left=0.0, right=0.0)
    temp = np.nan_to_num(np.multiply(spec.T, newfilt * wave))
    return (simpson(temp, x=wave) / simpson(newfilt / wave, x=wave) / C_AA).T


def test_matches_phangs_formula(cube, tmp_path):
    info = open_cube_info(cube[0])
    wave = cube_wavelengths(info.header)
    names = ["WFC3_UVIS2_F555W", "WFC3_UVIS2_F658N", "WFC3_UVIS2_F814W"]
    fw = filter_weights(read_curves(FILT, names), wave, to_vacuum=False)   # PHANGS ignored air/vac
    acc, wfin, _ = stream_filter_images(info, fw, block=500)
    pixarea = pixel_area_arcsec2(info.header)
    for i, c in enumerate(fw.curves):
        img, _ = finalize(acc[i], wfin[i], pixarea, min_cov=0.0)
        path = tmp_path / f"{c.name}.fits"
        write_filter_image(path, img, wfin[i], info, fw, i, pixarea, 0.0)
        tojy = fits.getheader(path)["TOJYPIX"]
        ours_jy = fits.getdata(path)[2:, :] * tojy                       # skip rows with NaNs
        spec = cube[1][:, 2:, :].astype(np.float32).reshape(wave.size, -1)
        phangs_jy = (phangs_filter_flux(spec, wave, c.wave, c.thru) * 1000).reshape(ours_jy.shape)
        np.testing.assert_allclose(ours_jy, phangs_jy, rtol=2e-3)


def test_output_file(cube, tmp_path):
    info = open_cube_info(cube[0])
    fw = filter_weights(read_curves(FILT, ["WFC3_UVIS2_F658N"]), cube_wavelengths(info.header))
    acc, wfin, _ = stream_filter_images(info, fw)
    pixarea = pixel_area_arcsec2(info.header)
    img, cov = finalize(acc[0], wfin[0], pixarea)
    path = tmp_path / "out.fits"
    write_filter_image(path, img, cov, info, fw, 0, pixarea, 0.9)
    with fits.open(path) as h:
        assert h[0].header["BUNIT"].startswith("1e-20") and "arcsec2" in h[0].header["BUNIT"]
        assert h[0].header["NAXIS"] == 2 and h[0].header["FILTER"] == "F658N"
        assert h[0].header["CAMERA"] == "WFC3_UVIS2" and h[0].header["AIRVAC"] == "vacuum"
        assert h["COVER"].data.shape == img.shape


def test_pivot_keywords(cube, tmp_path):
    info = open_cube_info(cube[0])
    fw = filter_weights(read_curves(FILT, ["WFC3_UVIS2_F555W"]), cube_wavelengths(info.header))
    acc, wfin, _ = stream_filter_images(info, fw)
    pixarea = pixel_area_arcsec2(info.header)
    img, cov = finalize(acc[0], wfin[0], pixarea)
    path = tmp_path / "f555w.fits"
    write_filter_image(path, img, cov, info, fw, 0, pixarea, 0.9)
    h = fits.getheader(path)
    assert np.isclose(h["PHOTPLAM"], 5307.9, atol=0.5)       # full-curve pivot (WFC3 IHB: 5308.4 for UVIS1)
    assert h["PIVCOV"] > h["PHOTPLAM"] + 50                  # blue wing below 4600 A lost
    assert h["COVFRAC"] < 0.95


def ao_cube(tmp_path, spectra):
    """Cube whose spaxels (1, :) and (2, :) have the AO notch (NaN at 5756-6045 A); (0, :) has none."""
    nz = 3841
    wave = 4600 + 1.25 * np.arange(nz)
    data = np.stack([np.stack(spectra, axis=1)] * 3, axis=1).astype(np.float64)   # (nz, 3, n)
    full = data.copy()
    notch = (wave >= 5756) & (wave <= 6045)
    data[notch, 1:, :] = np.nan
    data[3000:3010, 2, :] = np.nan                       # an unrelated gap outside the notch
    return make_cube(tmp_path / "ao.fits", data), full, wave


def run(path, names, gap=True, **kw):
    info = open_cube_info(path)
    wave = cube_wavelengths(info.header)
    fw = filter_weights(read_curves(FILT, names), wave)
    gf = GapFill(wave, fw.W) if gap else None
    acc, wfin, filled = stream_filter_images(info, fw, gapfill=gf, **kw)
    with np.errstate(invalid="ignore"):
        return fw, acc / wfin, wfin, filled


GAPNAMES = ["WFC3_UVIS2_F555W", "ACS_WFC_F550M", "WFC3_UVIS2_F658N"]


def test_gapfill_exact_for_linear_spectra(tmp_path):
    wave = 4600 + 1.25 * np.arange(3841)
    spectra = [50 + 0.01 * (wave - 6000), 80 - 0.02 * (wave - 6000), np.full(wave.size, 30.0)]
    path, full, _ = ao_cube(tmp_path, spectra)
    fw, img, wfin, filled = run(path, GAPNAMES, block=97)
    _, ref, _, _ = run(make_cube(tmp_path / "full.fits", full), GAPNAMES, gap=False)
    np.testing.assert_allclose(img[:, :2], ref[:, :2], rtol=2e-5)   # rows 0, 1: no other gaps
    i555 = fw.names.index("WFC3_UVIS2_F555W")
    assert np.allclose(filled[i555, 0], 0) and np.all(filled[i555, 1] > 0.1)
    assert np.allclose(wfin[i555, 1], 1.0)                          # fully restored coverage
    assert np.allclose(filled[fw.names.index("WFC3_UVIS2_F658N")], 0)   # filter outside the gap


def test_gapfill_beats_renormalising_for_sloped_spectra(tmp_path):
    wave = 4600 + 1.25 * np.arange(3841)
    spectra = [100 * (wave / 6000) ** b for b in (-2.0, 1.0, 2.0)]
    path, full, _ = ao_cube(tmp_path, spectra)
    fw, img, _, _ = run(path, GAPNAMES)
    _, img_renorm, _, _ = run(path, GAPNAMES, gap=False)
    _, ref, _, _ = run(make_cube(tmp_path / "full.fits", full), GAPNAMES, gap=False)
    i = fw.names.index("WFC3_UVIS2_F555W")
    err_fill = abs(img[i, 1] / ref[i, 1] - 1)
    err_renorm = abs(img_renorm[i, 1] / ref[i, 1] - 1)
    assert np.all(err_fill < 2e-3)
    assert np.all(err_renorm > 5 * err_fill)


def test_gapfill_resume_and_nan_spaxels(tmp_path):
    wave = 4600 + 1.25 * np.arange(3841)
    spectra = [50 + 0.01 * (wave - 6000), np.full(wave.size, np.nan)]
    path, _, _ = ao_cube(tmp_path, spectra)
    ck = tmp_path / "ck.npz"
    info = open_cube_info(path)
    fw = filter_weights(read_curves(FILT, GAPNAMES), cube_wavelengths(info.header))
    gf = GapFill(cube_wavelengths(info.header), fw.W)
    assert stream_filter_images(info, fw, block=300, checkpoint=ck, stop_after=4, gapfill=gf) is None
    gf2 = GapFill(cube_wavelengths(info.header), fw.W)
    acc, wfin, filled = stream_filter_images(info, fw, block=211, checkpoint=ck, resume=True, gapfill=gf2)
    _, img0, _, filled0 = run(path, GAPNAMES, block=300)
    with np.errstate(invalid="ignore"):
        np.testing.assert_allclose(acc / wfin, img0, rtol=1e-6)
    np.testing.assert_allclose(filled, filled0)
    assert np.all(np.isnan(img0[:, :, 1]))                       # all-NaN spaxels stay NaN
    with pytest.raises(ValueError):                              # checkpoint without gap fill is refused
        stream_filter_images(info, fw, checkpoint=ck, resume=True)
