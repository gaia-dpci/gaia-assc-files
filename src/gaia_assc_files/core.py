"""Core logic: map sky positions to source_id-partitioned Gaia DR4 ASSC files.

File names follow the pattern::

    GAIA_DR4_ASSC_<SYSTEM>_<first_source_id>_<last_source_id>.fits.zip

A Gaia source_id stores the source's nested HEALPix level-12 pixel in its top
bits (``pixel = source_id >> 35``). Each file therefore covers a continuous
range of HEALPix pixels. To find the file that covers a position, compute the
position's pixel and look it up among those ranges.
"""

from __future__ import annotations

import os
import re
from typing import Dict, Iterable, List, NamedTuple, Optional, Sequence, Tuple

import numpy as np
import astropy.units as u
from astropy_healpix import HEALPix

#: HEALPix order encoded in a Gaia source_id (level 12, nested scheme).
HEALPIX_LEVEL = 12
#: Number of bits below the HEALPix index in a source_id.
SOURCE_ID_SHIFT = 35

#: Photometric systems available, with their Zenodo DOIs.
SYSTEMS: Dict[str, str] = {
    "PS1": "10.5281/zenodo.24836442",
    "JKC": "10.5281/zenodo.24836498",
    "DES_Y6": "10.5281/zenodo.24836577",
}

#: Other spellings accepted for a system label (in arguments and file names).
ALIASES: Dict[str, str] = {
    "DES": "DES_Y6",
    "DESY6": "DES_Y6",
    "DES-Y6": "DES_Y6",
}

_HP = HEALPix(nside=2 ** HEALPIX_LEVEL, order="nested")

# Captures the photometric system label (which may contain "_", as in DES_Y6)
# and the two source_ids at the end of the name.
_NAME_RE = re.compile(
    r"ASSC_(?P<system>[A-Za-z0-9][A-Za-z0-9_-]*?)_(?P<first>\d+)_(?P<last>\d+)\.fits(?:\.zip|\.gz)?$",
    re.IGNORECASE,
)


class Match(NamedTuple):
    """Result of a position-to-file match.

    Attributes
    ----------
    files : dict
        ``{file: indices}``. The keys are the names, paths or URLs that were
        passed in. Each value is a sorted array of the indices of the input
        positions that file may contain.
    not_covered : numpy.ndarray
        Indices of input positions whose HEALPix pixel is not covered by any
        file (for example, because a file is missing).
    """

    files: Dict[str, np.ndarray]
    not_covered: np.ndarray


def normalise_system(system: str) -> str:
    """Upper-case label with aliases resolved ("des" -> "DES_Y6"); not validated."""
    label = str(system).strip().upper()
    return ALIASES.get(label, label)


def check_system(system: str) -> str:
    """Return the normalised system label ("PS1", "JKC", "DES_Y6"), or raise ValueError.

    Case-insensitive; "DES" is accepted as an alias of "DES_Y6".
    """
    label = normalise_system(system)
    if label not in SYSTEMS:
        raise ValueError(
            f"unknown photometric system {system!r}; choose one of {sorted(SYSTEMS)}"
        )
    return label


def parse_file_name(name: str) -> Optional[Tuple[str, int, int]]:
    """Parse a file name, path or URL.

    Returns ``(system, first_source_id, last_source_id)``, or ``None`` if the
    name does not follow the ``..._ASSC_<SYSTEM>_<first>_<last>.fits.zip``
    pattern.
    """
    base = os.path.basename(str(name).split("?")[0])
    if base == "content":  # Zenodo ".../files/<key>/content" links
        base = str(name).split("/files/")[-1].split("/content")[0]
    m = _NAME_RE.search(base)
    if not m:
        return None
    return normalise_system(m.group("system")), int(m.group("first")), int(m.group("last"))


def source_id_to_healpix(source_id, level: int = HEALPIX_LEVEL):
    """Nested HEALPix index at ``level`` (0-12) stored in a Gaia source_id."""
    shift = SOURCE_ID_SHIFT + 2 * (HEALPIX_LEVEL - level)
    if np.isscalar(source_id):
        return int(source_id) >> shift
    return np.asarray(source_id, dtype=np.int64) >> shift


def build_index(names: Iterable[str], system: Optional[str] = None):
    """Sort file names by HEALPix range.

    Parameters
    ----------
    names : iterable of str
        File names, paths or URLs. Names not matching the pattern are skipped.
    system : str, optional
        Keep only files of this photometric system ("PS1", "JKC" or "DES_Y6").

    Returns
    -------
    names : list of str
    first_pixel, last_pixel : numpy.ndarray
        Level-12 HEALPix range of each file, sorted by ``first_pixel``.
    """
    label = check_system(system) if system is not None else None
    rows = []
    for n in names:
        parsed = parse_file_name(n)
        if parsed is None:
            continue
        sys_, first, last = parsed
        if label is not None and sys_ != label:
            continue
        rows.append((first >> SOURCE_ID_SHIFT, last >> SOURCE_ID_SHIFT, n))
    if not rows:
        what = f" for system {label}" if label else ""
        raise ValueError(
            f"no file names matched GAIA_DR4_ASSC_<SYSTEM>_<first>_<last>.fits.zip{what}"
        )
    rows.sort(key=lambda r: r[0])
    lo = np.fromiter((r[0] for r in rows), dtype=np.int64, count=len(rows))
    hi = np.fromiter((r[1] for r in rows), dtype=np.int64, count=len(rows))
    return [r[2] for r in rows], lo, hi


def positions_to_healpix(ra_deg, dec_deg, pad: bool = True) -> np.ndarray:
    """Level-12 nested HEALPix pixels for each position.

    Returns an array of shape ``(N, 9)`` when ``pad`` is True (the pixel itself
    followed by its 8 neighbours, with -1 where a neighbour does not exist), or
    ``(N, 1)`` otherwise.
    """
    ra = np.atleast_1d(np.asarray(ra_deg, dtype=float))
    dec = np.atleast_1d(np.asarray(dec_deg, dtype=float))
    if ra.shape != dec.shape or ra.ndim != 1:
        raise ValueError("ra and dec must be 1-D arrays of the same length")
    if np.any(~np.isfinite(ra)) or np.any(~np.isfinite(dec)):
        raise ValueError("ra and dec must be finite")
    if np.any(np.abs(dec) > 90):
        raise ValueError("dec must be within [-90, 90] degrees")
    pix = _HP.lonlat_to_healpix((ra % 360) * u.deg, dec * u.deg).astype(np.int64)
    if not pad:
        return pix[:, None]
    neighbours = _HP.neighbours(pix).T.astype(np.int64)
    return np.column_stack([pix, neighbours])


def _lookup(pixels: np.ndarray, lo: np.ndarray, hi: np.ndarray) -> np.ndarray:
    """Index of the file covering each pixel, or -1."""
    j = np.searchsorted(lo, pixels, side="right") - 1
    jc = np.clip(j, 0, None)
    ok = (j >= 0) & (pixels >= 0) & (pixels <= hi[jc])
    return np.where(ok, j, -1)


def match_positions(
    ra_deg: Sequence[float],
    dec_deg: Sequence[float],
    names: Iterable[str],
    system: Optional[str] = None,
    pad: bool = True,
) -> Match:
    """Find which files cover the given sky positions.

    Parameters
    ----------
    ra_deg, dec_deg : array-like
        ICRS coordinates in degrees.
    names : iterable of str
        File names, paths or URLs following the naming pattern.
    system : str, optional
        Photometric system ("PS1", "JKC" or "DES_Y6"); other files are ignored.
    pad : bool, default True
        Also check the 8 neighbouring level-12 pixels (about 0.86 arcmin).
        The pixel in a source_id is where the source was when first
        catalogued, which can be up to about one pixel from its catalogue
        position, so padding avoids missing sources near file boundaries.

    Returns
    -------
    Match
        ``(files, not_covered)``. See :class:`Match`.
    """
    fnames, lo, hi = build_index(names, system)
    pix = positions_to_healpix(ra_deg, dec_deg, pad)
    n, k = pix.shape

    j = _lookup(pix.ravel(), lo, hi)
    src = np.repeat(np.arange(n), k)
    keep = j >= 0
    j, src = j[keep], src[keep]

    files: Dict[str, np.ndarray] = {}
    if j.size:
        order = np.lexsort((src, j))
        j, src = j[order], src[order]
        bounds = np.flatnonzero(np.diff(j)) + 1
        for jj, ss in zip(np.split(j, bounds), np.split(src, bounds)):
            files[fnames[jj[0]]] = np.unique(ss)

    centre = _lookup(pix[:, 0], lo, hi)
    return Match(files, np.flatnonzero(centre < 0))


def find_files(
    ra_deg: Sequence[float],
    dec_deg: Sequence[float],
    system: str,
    directory: str,
    pad: bool = True,
) -> Match:
    """Find the local files that cover the given positions.

    Parameters
    ----------
    ra_deg, dec_deg : array-like
        ICRS coordinates in degrees.
    system : str
        Photometric system: "PS1", "JKC" or "DES_Y6".
    directory : str
        Folder to search (recursively) for ``*.fits.zip`` files.
    pad : bool, default True
        See :func:`match_positions`.

    Returns
    -------
    Match
        ``files`` keys are full paths.
    """
    paths: List[str] = []
    for root, _, fs in os.walk(directory):
        paths.extend(os.path.join(root, f) for f in fs if parse_file_name(f))
    return match_positions(ra_deg, dec_deg, paths, system, pad)
