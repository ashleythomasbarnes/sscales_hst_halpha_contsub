"""Summarise a MUSE cube's header and time sequential reads (run on the machine that will do the work).

    python scripts/00_inspect_muse_cube.py ngc0253 [--gb 2] [--readers 1 2 4]
"""
import argparse
import time
from concurrent.futures import ThreadPoolExecutor

from halpha_contsub.config import data_path
from halpha_contsub.synthphot import cube_wavelengths, is_air, open_cube_info, pixel_area_arcsec2, read_slab


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("galaxy")
    ap.add_argument("--gb", type=float, default=2.0, help="GB to read per reader for the timing test")
    ap.add_argument("--readers", type=int, nargs="+", default=[1, 2, 4], help="reader counts to time")
    a = ap.parse_args()

    info = open_cube_info(data_path(a.galaxy, "muse", "cube"))
    h, p = info.header, info.primary
    wave = cube_wavelengths(h)
    nz, ny, nx = info.shape
    print(f"file      {info.path}  ({info.path.stat().st_size / 1e9:.1f} GB)")
    print(f"object    {p.get('OBJECT')}  mode {p.get('HIERARCH ESO INS MODE')}  NCOMBINE {p.get('NCOMBINE')}")
    print(f"DATA      HDU {info.ext}, offset {info.offset} B, shape (nz, ny, nx) = {info.shape}, {info.dtype}, "
          f"{nz * info.slice_bytes / 1e9:.1f} GB, slice {info.slice_bytes / 1e6:.1f} MB")
    print(f"BUNIT     {h.get('BUNIT')}")
    print(f"wave      {wave[0]:.2f}-{wave[-1]:.2f} A, step {wave[1] - wave[0]:.3f} A, "
          f"CTYPE3={h.get('CTYPE3')} ({'air' if is_air(h) else 'vacuum'}), SPECSYS={p.get('SPECSYS')}")
    print(f"pixel     {pixel_area_arcsec2(h):.5f} arcsec2")

    # timing: each reader reads its own contiguous block, spread through the cube to avoid cache hits
    k_per = max(1, int(a.gb * 1e9 / info.slice_bytes))
    for n in a.readers:
        starts = [int((i + 0.5) * nz / (n + 1)) for i in range(n)]
        starts = [min(s, nz - k_per) for s in starts]
        t0 = time.time()
        with ThreadPoolExecutor(n) as pool:
            list(pool.map(lambda s: read_slab(info, s, s + k_per).shape, starts))
        dt = time.time() - t0
        gb = n * k_per * info.slice_bytes / 1e9
        print(f"read      {n} reader(s): {gb:.1f} GB in {dt:.1f} s = {gb / dt:.2f} GB/s "
              f"(full DATA pass ~{nz * info.slice_bytes / 1e9 / (gb / dt) / 60:.0f} min)")
    print("Note: repeat runs may hit the page cache; the first timing is the honest one.")


if __name__ == "__main__":
    main()
