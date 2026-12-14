"""Find and download only the needed files from the Zenodo records.

Only the record's file list (metadata) is read to select files. Nothing is
downloaded until :func:`download` or :func:`download_files` is called.
"""

from __future__ import annotations

import os
from typing import Dict, Iterable, List, Optional, Sequence

import requests

from .core import SYSTEMS, Match, check_system, match_positions

ZENODO = "https://zenodo.org"


def record_id(system: str) -> str:
    """Zenodo record id for a photometric system (from its DOI)."""
    return SYSTEMS[check_system(system)].rsplit("zenodo.", 1)[1]


def _get(url: str, token: Optional[str], timeout: float = 60):
    headers = {"Authorization": f"Bearer {token}"} if token else {}
    r = requests.get(url, headers=headers, timeout=timeout)
    r.raise_for_status()
    return r.json()


def list_files(system: str, token: Optional[str] = None, base: str = ZENODO) -> Dict[str, str]:
    """List the files of a system's Zenodo record.

    Parameters
    ----------
    system : str
        "PS1", "JKC" or "DES".
    token : str, optional
        Zenodo personal access token (only needed for restricted records).
    base : str
        Zenodo server, e.g. "https://sandbox.zenodo.org" for tests.

    Returns
    -------
    dict
        ``{file_name: download_url}``.
    """
    rec = record_id(system)
    try:
        data = _get(f"{base}/api/records/{rec}/files", token)
        entries = data.get("entries", [])
    except requests.HTTPError:
        data = _get(f"{base}/api/records/{rec}", token)
        files = data.get("files", [])
        entries = list(files.get("entries", {}).values()) if isinstance(files, dict) else files

    out: Dict[str, str] = {}
    for e in entries:
        key = e.get("key") or e.get("filename")
        if not key:
            continue
        links = e.get("links", {})
        out[key] = (
            links.get("content")
            or links.get("self")
            or f"{base}/records/{rec}/files/{key}?download=1"
        )
    return out


def find_urls(
    ra_deg: Sequence[float],
    dec_deg: Sequence[float],
    system: str,
    pad: bool = True,
    token: Optional[str] = None,
    base: str = ZENODO,
) -> Match:
    """Download URLs of the Zenodo files that cover the given positions.

    Parameters
    ----------
    ra_deg, dec_deg : array-like
        ICRS coordinates in degrees.
    system : str
        "PS1", "JKC" or "DES".
    pad, token, base
        See :func:`gaia_assc_files.match_positions` and :func:`list_files`.

    Returns
    -------
    Match
        ``files`` keys are download URLs, each with the indices of the input
        positions it may contain.
    """
    name_to_url = list_files(system, token, base)
    m = match_positions(ra_deg, dec_deg, list(name_to_url), system, pad)
    return Match({name_to_url[n]: idx for n, idx in m.files.items()}, m.not_covered)


def _file_name(url: str) -> str:
    if "/files/" in url:
        return url.split("/files/")[-1].split("/content")[0].split("?")[0]
    return os.path.basename(url.split("?")[0])


def download(
    urls: Iterable[str],
    outdir: str = ".",
    token: Optional[str] = None,
    chunk: int = 1 << 20,
) -> List[str]:
    """Download the given URLs into ``outdir``.

    Files already present are skipped. Each file is written to ``*.part`` first
    and renamed when complete, so an interrupted download is not mistaken for
    a finished one.

    Returns
    -------
    list of str
        Local paths, in the same order as ``urls``.
    """
    os.makedirs(outdir, exist_ok=True)
    headers = {"Authorization": f"Bearer {token}"} if token else {}
    paths = []
    for url in urls:
        path = os.path.join(outdir, _file_name(url))
        if not os.path.exists(path):
            with requests.get(url, headers=headers, stream=True, timeout=600) as r:
                r.raise_for_status()
                with open(path + ".part", "wb") as f:
                    for block in r.iter_content(chunk):
                        f.write(block)
            os.replace(path + ".part", path)
        paths.append(path)
    return paths


def download_files(
    ra_deg: Sequence[float],
    dec_deg: Sequence[float],
    system: str,
    outdir: str = ".",
    pad: bool = True,
    token: Optional[str] = None,
) -> Match:
    """Find and download only the files that cover the given positions.

    Returns
    -------
    Match
        ``files`` keys are local paths.
    """
    m = find_urls(ra_deg, dec_deg, system, pad, token)
    urls = list(m.files)
    paths = download(urls, outdir, token)
    return Match(dict(zip(paths, (m.files[u] for u in urls))), m.not_covered)
