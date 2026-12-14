"""Command line interface: ``gaia-assc-files``."""

from __future__ import annotations

import argparse
import sys

import numpy as np

from .core import SYSTEMS, find_files
from .zenodo import download, find_urls


def _read_positions(path: str, ra_col: str, dec_col: str):
    """Read RA/Dec from a CSV file with a header line."""
    data = np.genfromtxt(path, delimiter=",", names=True, dtype=float, encoding="utf-8")
    try:
        return np.atleast_1d(data[ra_col]), np.atleast_1d(data[dec_col])
    except ValueError:
        sys.exit(f"columns {ra_col!r} and {dec_col!r} not found in {path}")


def main(argv=None) -> int:
    p = argparse.ArgumentParser(
        prog="gaia-assc-files",
        description="List the Gaia DR4 ASSC files that contain the positions in a CSV file.",
    )
    p.add_argument("positions", help="CSV file with a header and RA/Dec columns in degrees")
    p.add_argument("--system", required=True, type=str.upper, choices=sorted(SYSTEMS),
                   help="photometric system")
    p.add_argument("--dir", help="search this local folder instead of Zenodo")
    p.add_argument("--download", metavar="OUTDIR",
                   help="download the selected Zenodo files into OUTDIR")
    p.add_argument("--ra-col", default="ra", help="RA column name (default: ra)")
    p.add_argument("--dec-col", default="dec", help="Dec column name (default: dec)")
    p.add_argument("--no-pad", action="store_true",
                   help="do not check neighbouring HEALPix pixels")
    args = p.parse_args(argv)

    ra, dec = _read_positions(args.positions, args.ra_col, args.dec_col)
    pad = not args.no_pad
    if args.dir:
        m = find_files(ra, dec, args.system, args.dir, pad)
    else:
        m = find_urls(ra, dec, args.system, pad)

    for f, idx in m.files.items():
        print(f"{f}\t{len(idx)}")
    if len(m.not_covered):
        print(f"# {len(m.not_covered)} position(s) not covered by any file", file=sys.stderr)

    if args.download and not args.dir:
        for path in download(m.files, args.download):
            print(f"# downloaded {path}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
