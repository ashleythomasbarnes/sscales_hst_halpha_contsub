"""Synthetic HST filter images from a MUSE cube, in one streamed pass over the cube.

Writes data/<galaxy>/products/muse_synth/<galaxy>_muse_<CAMERA>_<FILTER>.fits, in
1e-20 erg/s/cm2/A/arcsec2, with a COVER extension (spectral coverage fraction).

    python scripts/01_muse_synth_hst_images.py ngc0253 --dry-run
    nohup python scripts/01_muse_synth_hst_images.py ngc0253 --readers 2 > synth.log 2>&1 &
    python scripts/01_muse_synth_hst_images.py ngc0253 --resume      # after an interruption
"""
import argparse
import logging
import sys
import time

from halpha_contsub.config import data_path, hst_filters_dir, products_dir
from halpha_contsub.filters import pivot, read_curves
from halpha_contsub.synthphot import (cube_wavelengths, filter_weights, finalize, is_air, open_cube_info,
                                      pixel_area_arcsec2, stream_filter_images, write_filter_image)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("galaxy", help="e.g. ngc0253 (paths from config/paths.yaml)")
    ap.add_argument("--filters", nargs="+", help="CAMERA_FILTER or FILTER names (default: all overlapping)")
    ap.add_argument("--max-mem", type=float, default=32.0, help="GB budget for slabs + accumulators")
    ap.add_argument("--block", type=int, help="slices per slab (default: from --max-mem)")
    ap.add_argument("--readers", type=int, default=1, help="concurrent reader threads")
    ap.add_argument("--min-cov", type=float, default=0.9, help="NaN where spectral coverage is below this")
    ap.add_argument("--min-covfrac", type=float, default=0.5, help="skip filters with less of ∫T inside the cube")
    ap.add_argument("--no-vacuum", action="store_true", help="apply curves on the air grid (PHANGS behaviour)")
    ap.add_argument("--checkpoint-every", type=int, default=4, help="slabs between checkpoints")
    ap.add_argument("--resume", action="store_true", help="continue from the checkpoint")
    ap.add_argument("--dry-run", action="store_true", help="print the plan, read nothing")
    a = ap.parse_args()

    out = products_dir(a.galaxy) / "muse_synth"
    out.mkdir(parents=True, exist_ok=True)
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s",
                        handlers=[logging.StreamHandler(sys.stdout),
                                  logging.FileHandler(out / f"{a.galaxy}_muse_synth.log")])
    log = logging.getLogger("synth")

    info = open_cube_info(data_path(a.galaxy, "muse", "cube"))
    wave = cube_wavelengths(info.header)
    fw = filter_weights(read_curves(hst_filters_dir(), a.filters), wave, air=is_air(info.header),
                        to_vacuum=not a.no_vacuum, min_covfrac=a.min_covfrac)
    pixarea = pixel_area_arcsec2(info.header)
    nf = len(fw.curves)
    acc_gb = 2 * nf * info.npix * 8 / 1e9
    block = a.block or max(1, int((a.max_mem - acc_gb - 2) * 1e9 / ((a.readers + 1) * info.slice_bytes)))
    kmin, kmax = fw.k_range

    log.info("cube %s: shape %s, %s grid %.1f-%.1f A -> %s, pixel %.4f arcsec2", info.path.name, info.shape,
             "air" if is_air(info.header) else "vacuum", wave[0], wave[-1],
             "vacuum" if fw.vacuum else "as is", pixarea)
    for c, f, p in zip(fw.curves, fw.covfrac, fw.pivot):
        log.info("  %-18s COVFRAC %.3f  PHOTPLAM %.1f A  PIVCOV %.1f A", c.name, f, pivot(c.wave, c.thru), p)
    for name, f in fw.skipped:
        log.info("  %-18s skipped (COVFRAC %.3f < %.2f)", name, f, a.min_covfrac)
    log.info("slices %d-%d, %.1f GB to read; block %d slices (%.1f GB), %d reader(s), accumulators %.1f GB, "
             "peak ~%.1f GB", kmin, kmax - 1, (kmax - kmin) * info.slice_bytes / 1e9, block,
             block * info.slice_bytes / 1e9, a.readers, acc_gb,
             acc_gb + (a.readers + 1) * block * info.slice_bytes / 1e9)
    if a.dry_run:
        return

    t0 = time.time()
    ck = out / f"{a.galaxy}_muse_synth_checkpoint.npz"
    acc, wfin = stream_filter_images(info, fw, block=block, readers=a.readers, checkpoint=ck,
                                     checkpoint_every=a.checkpoint_every, resume=a.resume)
    for i, c in enumerate(fw.curves):
        img, cov = finalize(acc[i], wfin[i], pixarea, a.min_cov)
        path = out / f"{a.galaxy}_muse_{c.name}.fits"
        write_filter_image(path, img, cov, info, fw, i, pixarea, a.min_cov)
        log.info("wrote %s", path)
    ck.unlink(missing_ok=True)      # ~2.7 GB; only needed to resume an unfinished pass
    log.info("done in %.1f min", (time.time() - t0) / 60)


if __name__ == "__main__":
    main()
