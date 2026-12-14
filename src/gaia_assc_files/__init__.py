"""gaia_assc_files: find which Gaia DR4 ASSC files contain given sky positions.

Quick start::

    from gaia_assc_files import find_files, find_urls, download_files

    m = find_files(ra, dec, "PS1", "/data/assc_ps1")   # local folder
    m = find_urls(ra, dec, "PS1")                      # Zenodo URLs, nothing downloaded
    m = download_files(ra, dec, "PS1", "selected/")    # download only what is needed

    for file, idx in m.files.items():
        print(file, idx)          # idx: indices of the input positions in that file
    print(m.not_covered)          # positions not covered by any file

Records that are not public yet: set ZENODO_TOKEN (personal access token) or
ZENODO_SHARE_TOKEN (secret of a share link), or pass token= / share_token=.
"""

from .core import (
    HEALPIX_LEVEL,
    ALIASES,
    SYSTEMS,
    Match,
    build_index,
    find_files,
    match_positions,
    parse_file_name,
    positions_to_healpix,
    source_id_to_healpix,
)
from .io import read_file, select_sources
from .zenodo import (
    Credentials,
    download,
    download_files,
    find_urls,
    list_file_info,
    list_files,
    record_id,
)

__version__ = "0.2.0"

__all__ = [
    "Credentials",
    "list_file_info",
    "read_file",
    "select_sources",
    "HEALPIX_LEVEL",
    "ALIASES",
    "SYSTEMS",
    "Match",
    "build_index",
    "download",
    "download_files",
    "find_files",
    "find_urls",
    "list_files",
    "match_positions",
    "parse_file_name",
    "positions_to_healpix",
    "record_id",
    "source_id_to_healpix",
]
