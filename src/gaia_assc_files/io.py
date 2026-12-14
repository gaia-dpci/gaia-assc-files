"""Read the GAIA_DR4_ASSC_*.fits.zip files."""

from __future__ import annotations

import io
import zipfile
from typing import Iterable, Optional, Sequence

import numpy as np
from astropy.io import fits
from astropy.table import Table, vstack


def _source_id_column(names: Sequence[str]) -> str:
    for n in names:
        if n.lower() == "source_id":
            return n
    raise KeyError("no source_id column found")


def read_file(path: str, columns: Optional[Sequence[str]] = None, hdu: int = 1) -> Table:
    """Read one ASSC file (``.fits.zip``, ``.fits.gz`` or ``.fits``) as a Table.

    Parameters
    ----------
    path : str
        Local file.
    columns : list of str, optional
        Read only these columns (case-insensitive). Default: all.
    hdu : int
        FITS extension with the table (default 1).
    """
    if str(path).lower().endswith(".zip"):
        with zipfile.ZipFile(path) as z:
            members = [m for m in z.namelist() if ".fits" in m.lower()]
            if len(members) != 1:
                raise ValueError(f"{path}: expected one FITS file inside, found {members}")
            buf = io.BytesIO(z.read(members[0]))
        hdul = fits.open(buf, memmap=False)
    else:
        hdul = fits.open(path, memmap=True)
    with hdul:
        data = hdul[hdu].data
        if columns is not None:
            lookup = {n.lower(): n for n in data.columns.names}
            try:
                cols = [lookup[c.lower()] for c in columns]
            except KeyError as e:
                raise KeyError(f"{path}: column {e} not found; available: {data.columns.names}")
            return Table([np.array(data[c]) for c in cols], names=cols)
        return Table(data)


def select_sources(paths: Iterable[str], source_ids: Sequence[int],
                   columns: Optional[Sequence[str]] = None) -> Table:
    """Rows of the given files whose source_id is in ``source_ids``.

    Parameters
    ----------
    paths : iterable of str
        Local ASSC files, e.g. ``list(download_files(...).files)``.
    source_ids : sequence of int
        Gaia DR4 source_ids to keep.
    columns : list of str, optional
        Columns to return (source_id is always included).

    Returns
    -------
    astropy.table.Table
        Matching rows from all files, with a ``file`` column naming the file.
    """
    wanted = np.unique(np.asarray(source_ids, dtype=np.int64))
    parts = []
    for p in paths:
        t = read_file(p)
        sid = _source_id_column(t.colnames)
        keep = np.isin(np.asarray(t[sid], dtype=np.int64), wanted)
        if not keep.any():
            continue
        t = t[keep]
        if columns is not None:
            lookup = {n.lower(): n for n in t.colnames}
            cols = [sid] + [lookup[c.lower()] for c in columns if c.lower() != "source_id"]
            t = t[cols]
        t["file"] = str(p)
        parts.append(t)
    if not parts:
        return Table()
    return vstack(parts, metadata_conflicts="silent")
