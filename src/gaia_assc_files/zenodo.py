"""Find and download only the needed files from the Zenodo records.

Only the record's file list (metadata) is read to select files. Nothing is
downloaded until :func:`download` or :func:`download_files` is called.

Access to records that are not public yet
-----------------------------------------
Two kinds of credential are supported. They can be passed as arguments, or set
once in environment variables (recommended, so they do not end up in scripts or
in the shell history):

``token`` / ``ZENODO_TOKEN``
    A Zenodo *personal access token* (Zenodo > Account > Applications >
    Personal access tokens, scope ``deposit:read``). It gives the token's owner
    access to their own unpublished (draft) uploads and to restricted records
    they have been granted access to.

``share_token`` / ``ZENODO_SHARE_TOKEN``
    The secret from a Zenodo *share link* (the value after ``?token=`` in a
    link created with "Share" on the record page). It lets anyone holding the
    link read a restricted record without a Zenodo account.

When neither is given, only public records can be read.
"""

from __future__ import annotations

import os
import time
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence

import requests

from .core import SYSTEMS, Match, check_system, match_positions

ZENODO = "https://zenodo.org"
TOKEN_ENV = "ZENODO_TOKEN"
SHARE_TOKEN_ENV = "ZENODO_SHARE_TOKEN"


@dataclass
class Credentials:
    """Zenodo credentials. Empty values fall back to the environment variables."""

    token: Optional[str] = None
    share_token: Optional[str] = None
    _session: requests.Session = field(default=None, repr=False, compare=False)

    def __post_init__(self):
        self.token = self.token or os.environ.get(TOKEN_ENV) or None
        self.share_token = self.share_token or os.environ.get(SHARE_TOKEN_ENV) or None

    def __repr__(self):  # never print the secrets
        return (f"Credentials(token={'set' if self.token else None}, "
                f"share_token={'set' if self.share_token else None})")

    @property
    def headers(self) -> Dict[str, str]:
        return {"Authorization": f"Bearer {self.token}"} if self.token else {}

    @property
    def params(self) -> Dict[str, str]:
        return {"token": self.share_token} if self.share_token else {}

    def get(self, url: str, headers: Optional[Dict[str, str]] = None, **kw) -> requests.Response:
        if self._session is None:
            self._session = requests.Session()
        kw.setdefault("timeout", 60)
        return self._session.get(url, headers={**self.headers, **(headers or {})},
                                 params=self.params, **kw)


def _creds(token=None, share_token=None, credentials=None) -> Credentials:
    if credentials is not None:
        return credentials
    return Credentials(token, share_token)


def record_id(system: str) -> str:
    """Zenodo record id for a photometric system (from its DOI)."""
    return SYSTEMS[check_system(system)].rsplit("zenodo.", 1)[1]


def _entries(data) -> list:
    """File entries from a Zenodo files or record response (all known layouts)."""
    if isinstance(data, list):  # legacy deposition files API
        return data
    if "entries" in data:
        e = data["entries"]
        return list(e.values()) if isinstance(e, dict) else e
    files = data.get("files", [])
    if isinstance(files, dict):
        e = files.get("entries", {})
        return list(e.values()) if isinstance(e, dict) else e
    return files


def list_file_info(
    system: str,
    token: Optional[str] = None,
    share_token: Optional[str] = None,
    base: str = ZENODO,
    credentials: Optional[Credentials] = None,
) -> Dict[str, dict]:
    """List the files of a system's Zenodo record, with URL and size.

    The published record is tried first, then (with a personal access token)
    the unpublished draft of the same record.

    Returns
    -------
    dict
        ``{file_name: {"url": download_url, "size": bytes or None}}``.

    Raises
    ------
    PermissionError
        If the record is not readable with the credentials given.
    """
    cred = _creds(token, share_token, credentials)
    rec = record_id(system)
    tried = []
    candidates = [
        (f"{base}/api/records/{rec}/files", f"{base}/records/{rec}/files/{{key}}?download=1"),
        (f"{base}/api/records/{rec}", f"{base}/records/{rec}/files/{{key}}?download=1"),
    ]
    if cred.token:
        candidates += [
            (f"{base}/api/records/{rec}/draft/files",
             f"{base}/api/records/{rec}/draft/files/{{key}}/content"),
            (f"{base}/api/deposit/depositions/{rec}/files", None),
        ]
    for url, fallback in candidates:
        r = cred.get(url)
        tried.append(f"{url} -> HTTP {r.status_code}")
        if not r.ok:
            continue
        out: Dict[str, dict] = {}
        for e in _entries(r.json()):
            key = e.get("key") or e.get("filename")
            if not key:
                continue
            links = e.get("links", {})
            dl = (links.get("content") or links.get("download") or links.get("self")
                  or (fallback.format(key=key) if fallback else None))
            out[key] = {"url": dl, "size": e.get("size") or e.get("filesize")}
        if out:
            return out
    hint = ("" if (cred.token or cred.share_token) else
            f" The record may not be public yet: set {TOKEN_ENV} or {SHARE_TOKEN_ENV}.")
    raise PermissionError(
        f"cannot list the files of Zenodo record {rec} ({check_system(system)})."
        f"{hint} Tried: " + "; ".join(tried)
    )


def list_files(system: str, token: Optional[str] = None, share_token: Optional[str] = None,
               base: str = ZENODO, credentials: Optional[Credentials] = None) -> Dict[str, str]:
    """``{file_name: download_url}`` for a system's Zenodo record (metadata only)."""
    info = list_file_info(system, token, share_token, base, credentials)
    return {k: v["url"] for k, v in info.items()}


def find_urls(
    ra_deg: Sequence[float],
    dec_deg: Sequence[float],
    system: str,
    pad: bool = True,
    token: Optional[str] = None,
    share_token: Optional[str] = None,
    base: str = ZENODO,
    credentials: Optional[Credentials] = None,
) -> Match:
    """Download URLs of the Zenodo files that cover the given positions.

    Parameters
    ----------
    ra_deg, dec_deg : array-like
        ICRS coordinates in degrees.
    system : str
        "PS1", "JKC" or "DES_Y6".
    pad : bool
        See :func:`gaia_assc_files.match_positions`.
    token, share_token, credentials
        Optional Zenodo credentials for records that are not public yet
        (see the module documentation). Default: environment variables.
    base : str
        Zenodo server.

    Returns
    -------
    Match
        ``files`` keys are download URLs, each with the indices of the input
        positions it may contain.
    """
    name_to_url = list_files(system, token, share_token, base, credentials)
    m = match_positions(ra_deg, dec_deg, list(name_to_url), system, pad)
    return Match({name_to_url[n]: idx for n, idx in m.files.items()}, m.not_covered)


def _file_name(url: str) -> str:
    if "/files/" in url:
        return url.split("/files/")[-1].split("/content")[0].split("?")[0]
    return os.path.basename(url.split("?")[0])


#: HTTP statuses worth retrying: the server or a gateway was busy.
RETRY_STATUS = {429, 500, 502, 503, 504}


def download(
    urls: Iterable[str],
    outdir: str = ".",
    token: Optional[str] = None,
    share_token: Optional[str] = None,
    credentials: Optional[Credentials] = None,
    chunk: int = 1 << 20,
    retries: int = 4,
    backoff: float = 30.0,
    log=print,
) -> List[str]:
    """Download the given URLs into ``outdir``.

    Files already present are skipped. Each file is written to ``*.part`` first
    and renamed when complete, so an interrupted download is not mistaken for
    a finished one.

    Busy servers are common for large downloads. When Zenodo or a gateway
    answers 429/5xx, or the connection drops, the download is retried up to
    ``retries`` times, waiting ``backoff``, 2x``backoff``, ... seconds. It
    resumes from the end of the ``.part`` file (HTTP range request) when the
    server allows it, so a retry does not start again from zero. A ``.part``
    file left by an earlier interrupted run is resumed the same way.

    Parameters
    ----------
    retries : int
        Extra attempts per file after the first one (default 4).
    backoff : float
        Seconds to wait before the first retry (default 30); doubles each time.
    log : callable or None
        Receives progress messages about retries (default ``print``).

    Returns
    -------
    list of str
        Local paths, in the same order as ``urls``.
    """
    cred = _creds(token, share_token, credentials)
    os.makedirs(outdir, exist_ok=True)
    say = log or (lambda *a: None)
    paths = []
    for url in urls:
        path = os.path.join(outdir, _file_name(url))
        if not os.path.exists(path):
            _download_one(cred, url, path, chunk, retries, backoff, say)
        paths.append(path)
    return paths


def _download_one(cred, url, path, chunk, retries, backoff, say):
    part = path + ".part"
    name = os.path.basename(path)
    for attempt in range(retries + 1):
        have = os.path.getsize(part) if os.path.exists(part) else 0
        try:
            headers = {"Range": f"bytes={have}-"} if have else {}
            with cred.get(url, headers=headers, stream=True, timeout=600) as r:
                if r.status_code == 416 and have:  # nothing left to fetch: complete
                    break
                r.raise_for_status()
                mode = "ab" if (have and r.status_code == 206) else "wb"  # 200: restart
                with open(part, mode) as f:
                    for block in r.iter_content(chunk):
                        f.write(block)
            break
        except (requests.ConnectionError, requests.Timeout,
                requests.exceptions.ChunkedEncodingError, requests.HTTPError) as e:
            status = getattr(getattr(e, "response", None), "status_code", None)
            retryable = status is None or status in RETRY_STATUS
            if not retryable or attempt == retries:
                raise
            wait = backoff * 2 ** attempt
            got = os.path.getsize(part) if os.path.exists(part) else 0
            say(f"  {name}: {status or type(e).__name__} after {got / 1e6:.0f} MB; "
                f"retrying in {wait:.0f} s ({attempt + 1}/{retries})")
            time.sleep(wait)
    os.replace(part, path)


def download_files(
    ra_deg: Sequence[float],
    dec_deg: Sequence[float],
    system: str,
    outdir: str = ".",
    pad: bool = True,
    token: Optional[str] = None,
    share_token: Optional[str] = None,
    credentials: Optional[Credentials] = None,
) -> Match:
    """Find and download only the files that cover the given positions.

    Credentials are optional; see :func:`find_urls`.

    Returns
    -------
    Match
        ``files`` keys are local paths.
    """
    cred = _creds(token, share_token, credentials)
    m = find_urls(ra_deg, dec_deg, system, pad, credentials=cred)
    urls = list(m.files)
    paths = download(urls, outdir, credentials=cred)
    return Match(dict(zip(paths, (m.files[u] for u in urls))), m.not_covered)
