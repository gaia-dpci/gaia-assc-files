"""Sample random GSPC sources from the Gaia DR4 bulk-download repository (CDN).

Used by ``test_zenodo_gspc.py`` when ``GAIA_ASSC_SAMPLER=cdn``, so the test can
run while the Gaia archives (TAP services) are unavailable.

How it works
------------
The repository at https://cdn.gea.esac.esa.int/ is an object store. In it,
every DR4 table is split into the same sky *regions* (folders
``region=...``), each holding Parquet files sorted by source_id. The store
has no public listing service: like ESA's ``bulk_download.sh``, this module
finds files through the ``_MD5SUM.txt`` manifests (lines "<md5>  <path>").

1. Find the folders of ``gaia_source`` and ``synthetic_photometry_gspc``:
   the first of several likely spellings (``GaiaSource``, ``gaia_source``,
   with or without ``data/``) whose ``_MD5SUM.txt`` is a real manifest, and
   read it.
2. Pick random regions that exist in both tables. The regions hold similar
   numbers of sources, so a random region is close to a random source.
3. In each region, read the ``source_id`` and JKC magnitude columns of a GSPC
   file and draw random sources from it. Whether each source has a JKC
   magnitude in the GSPC is recorded (``has_jkc``), because only those
   sources are expected in the JKC catalogue on Zenodo.
4. Get ``ra`` and ``dec`` for those sources from the region's gaia_source
   files. Only the file footers, the ``source_id``/``ra``/``dec`` columns and
   the row groups that hold the sources are read, through HTTP range requests,
   so a few MB are transferred instead of whole files.

Settings (environment variables, all optional):

GAIA_CDN_URL            default https://cdn.gea.esac.esa.int
GAIA_CDN_RELEASE        default Gaia/gdr4/
GAIA_CDN_GSPC_PREFIX    folder of the GSPC table (default: try
                        Gaia/gdr4/Photometry/SyntheticPhotometryGspc/ and variants)
GAIA_CDN_SOURCE_PREFIX  folder of gaia_source (default: try Gaia/gdr4/GaiaSource/
                        and variants)
GAIA_CDN_MANIFEST       name of the manifest files (default _MD5SUM.txt)
GAIA_CDN_REGIONS        number of regions to sample from (default 10)
"""

from __future__ import annotations

import io
import os
import re
import xml.etree.ElementTree as ET
from typing import Dict, List, Optional, Tuple

import numpy as np
import requests

CDN_URL = os.environ.get("GAIA_CDN_URL", "https://cdn.gea.esac.esa.int").rstrip("/")
RELEASE = os.environ.get("GAIA_CDN_RELEASE", "Gaia/gdr4/")
N_REGIONS = int(os.environ.get("GAIA_CDN_REGIONS", "10"))
MANIFEST = os.environ.get("GAIA_CDN_MANIFEST", "_MD5SUM.txt")

def _candidates(env: str, folders: List[str]) -> List[str]:
    if os.environ.get(env):
        p = os.environ[env]
        return [p if p.endswith("/") else p + "/"]
    out = []
    for f in folders:
        out += [RELEASE + f, RELEASE + f + "data/"]
    return out


# DPAC staff use CamelCase folders in their DR4 examples (gdr4/GaiaSource,
# Photometry/EpochPhotometry/data/region=...); _catalogue_sizes.txt uses table names.
GSPC_CANDIDATES = _candidates("GAIA_CDN_GSPC_PREFIX", [
    "Photometry/SyntheticPhotometryGspc/", "Photometry/synthetic_photometry_gspc/",
    "Photometry/SyntheticPhotometryGSPC/", "SyntheticPhotometryGspc/"])
SOURCE_CANDIDATES = _candidates("GAIA_CDN_SOURCE_PREFIX", [
    "GaiaSource/", "gaia_source/", "Gaia_source/"])
_MD5_LINE = re.compile(r"^([0-9a-fA-F]{32})\s+\*?(\S.*?)\s*$")

_SESSION = requests.Session()


# ---------------------------------------------------------------------------
# File discovery through _MD5SUM.txt manifests (what ESA's bulk_download.sh uses)
# ---------------------------------------------------------------------------
def read_manifest(folder: str) -> Optional[List[str]]:
    """Paths (relative to ``folder``) listed in ``folder/_MD5SUM.txt``, or None.

    The store answers a missing file with an HTML "File Browser" page and
    HTTP 200, so the content is checked, not only the status.
    """
    r = _SESSION.get(f"{CDN_URL}/{folder}{MANIFEST}", timeout=120)
    if not r.ok:
        return None
    paths = []
    for line in r.text.splitlines():
        m = _MD5_LINE.match(line.strip())
        if m:
            paths.append(m.group(2).lstrip("./").lstrip("/"))
    return paths or None


def _region_of(path: str) -> Optional[str]:
    for part in path.split("/"):
        if part.startswith("region="):
            return part
    return None


def locate_table(candidates: List[str], log=print) -> Tuple[str, Dict[str, List[str]]]:
    """First candidate folder with a usable manifest, and its files by region."""
    tried = []
    for c in candidates:
        try:
            files = table_files(c)
            return c, files
        except RuntimeError:
            tried.append(c)
    raise RuntimeError(
        "found no table folder with a usable manifest; tried:\n    "
        + "\n    ".join(f"{CDN_URL}/{t}{MANIFEST}" for t in tried)
        + "\nSet GAIA_CDN_GSPC_PREFIX / GAIA_CDN_SOURCE_PREFIX to the right folders.")


def table_files(table_prefix: str) -> Dict[str, List[str]]:
    """``{region: [full file keys]}`` for a table, from its manifests.

    Reads ``<table>/_MD5SUM.txt``; if that lists region folders rather than
    files (or does not exist), reads the manifests one and two levels down.
    Falls back to an S3-style listing if no manifest is found.
    """
    out: Dict[str, List[str]] = {}

    def add(folder, paths):
        for p in paths:
            key = folder + p
            if key.endswith(".parquet"):
                reg = _region_of(key)
                if reg:
                    out.setdefault(reg, []).append(key)

    top = read_manifest(table_prefix)
    if top:
        add(table_prefix, top)
        if out:
            return out
    # no file list at the top: try the manifests inside region (and sector) folders
    try:
        regs = regions(table_prefix)
    except RuntimeError:
        regs = {}
    for reg, reg_prefix in regs.items():
        found = read_manifest(reg_prefix)
        if found:
            add(reg_prefix, found)
        else:
            for k in parquet_keys(reg_prefix):
                out.setdefault(reg, []).append(k)
    if not out:
        raise RuntimeError(
            f"no file list for {CDN_URL}/{table_prefix}: no usable {MANIFEST} at its top "
            f"and the store gives no listing. Check the folder with: "
            f"curl -s {CDN_URL}/{table_prefix}{MANIFEST} | head")
    return out


# ---------------------------------------------------------------------------
# Object-store listing (S3 ListBucket XML, v1 or v2): fallback only
# ---------------------------------------------------------------------------
def _strip_ns(root):
    for el in root.iter():
        if "}" in el.tag:
            el.tag = el.tag.split("}", 1)[1]
    return root


def list_prefix(prefix: str, delimiter: Optional[str] = "/") -> Tuple[List[str], List[str]]:
    """``(sub_folders, file_keys)`` directly under ``prefix`` in the store."""
    folders, keys = [], []
    params = {"prefix": prefix}
    if delimiter:
        params["delimiter"] = delimiter
    marker = None
    for _ in range(10_000):
        p = dict(params)
        if marker:
            p["marker"] = marker
        r = _SESSION.get(CDN_URL + "/", params=p, timeout=120)
        r.raise_for_status()
        if b"ListBucketResult" not in r.content[:2000]:
            raise RuntimeError(
                f"{CDN_URL} did not return an object-store listing for prefix={prefix!r} "
                f"(got {r.headers.get('content-type')}). Set GAIA_CDN_GSPC_PREFIX and "
                f"GAIA_CDN_SOURCE_PREFIX, or report the listing format.")
        root = _strip_ns(ET.fromstring(r.content))
        folders += [e.text for e in root.iter("Prefix") if e.text and e.text != prefix
                    and e.text.endswith("/")]
        keys += [e.findtext("Key") for e in root.iter("Contents") if e.findtext("Key")]
        if root.findtext("IsTruncated", "false").lower() != "true":
            break
        marker = root.findtext("NextMarker") or (keys[-1] if keys else None) or \
            (folders[-1] if folders else None)
        if not marker:
            break
    return sorted(set(folders)), sorted(set(keys))


def _norm(name: str) -> str:
    return re.sub(r"[^a-z0-9]", "", name.lower())


def regions(table_prefix: str) -> Dict[str, str]:
    """``{region_name: region_prefix}`` for a table (also looks inside ``data/``)."""
    folders, _ = list_prefix(table_prefix)
    out = {f.rstrip("/").rsplit("/", 1)[-1]: f for f in folders
           if f.rstrip("/").rsplit("/", 1)[-1].startswith("region=")}
    if not out:
        for f in folders:
            if f.rstrip("/").endswith("/data"):
                return regions(f)
    return out


def parquet_keys(region_prefix: str) -> List[str]:
    """All Parquet files of a region (any sector)."""
    _, keys = list_prefix(region_prefix, delimiter=None)
    return [k for k in keys if k.endswith(".parquet")]


# ---------------------------------------------------------------------------
# Read parts of a remote Parquet file with HTTP range requests
# ---------------------------------------------------------------------------
class HttpRangeFile(io.RawIOBase):
    """Seekable read-only file over HTTP, fetching only the bytes asked for."""

    def __init__(self, url: str):
        self.url, self.pos = url, 0
        r = _SESSION.head(url, timeout=60, allow_redirects=True)
        r.raise_for_status()
        self.size = int(r.headers["Content-Length"])
        self.bytes_read = 0

    def readable(self):
        return True

    def seekable(self):
        return True

    def tell(self):
        return self.pos

    def seek(self, offset, whence=io.SEEK_SET):
        self.pos = {io.SEEK_SET: 0, io.SEEK_CUR: self.pos, io.SEEK_END: self.size}[whence] + offset
        return self.pos

    def read(self, n=-1):
        if n is None or n < 0:
            n = self.size - self.pos
        n = min(n, self.size - self.pos)
        if n <= 0:
            return b""
        r = _SESSION.get(self.url, headers={"Range": f"bytes={self.pos}-{self.pos + n - 1}"},
                         timeout=300)
        r.raise_for_status()
        data = r.content
        if r.status_code == 200:  # server ignored the range: keep only what was asked for
            data = data[self.pos:self.pos + n]
        self.pos += len(data)
        self.bytes_read += len(data)
        return data

    def readinto(self, b):
        data = self.read(len(b))
        b[:len(data)] = data
        return len(data)


def _pq():
    import pytest
    return pytest.importorskip("pyarrow.parquet", reason="pip install pyarrow (or: pip install '.[test]')")


def _col(names, wanted):
    for n in names:
        if n.lower() == wanted:
            return n
    raise KeyError(f"no column {wanted!r} in {names}")


def read_source_ids(url: str) -> np.ndarray:
    pq = _pq()
    f = HttpRangeFile(url)
    pf = pq.ParquetFile(f)
    sid = _col(pf.schema_arrow.names, "source_id")
    return pf.read(columns=[sid]).column(0).to_numpy()


_JKC_COL = re.compile(r"^[ubvri]_jkc_mag$", re.IGNORECASE)


def read_gspc(url: str):
    """``(source_ids, has_jkc)`` of one GSPC file.

    ``has_jkc[i]`` is True when the source has at least one JKC magnitude
    (columns ``*_jkc_mag``). ``has_jkc`` is None if the file has no such columns.
    """
    pq = _pq()
    pf = pq.ParquetFile(HttpRangeFile(url))
    names = pf.schema_arrow.names
    sid = _col(names, "source_id")
    jkc = [n for n in names if _JKC_COL.match(n)]
    t = pf.read(columns=[sid] + jkc)
    ids = t.column(0).to_numpy()
    if not jkc:
        return ids, None
    has = np.zeros(len(ids), bool)
    for n in jkc:
        v = t.column(n).to_numpy(zero_copy_only=False).astype(float)
        has |= np.isfinite(v)
    return ids, has


def positions_for(url: str, source_ids: np.ndarray) -> Dict[int, Tuple[float, float]]:
    """``{source_id: (ra, dec)}`` for those of ``source_ids`` in one gaia_source file."""
    pq = _pq()
    f = HttpRangeFile(url)
    pf = pq.ParquetFile(f)
    names = pf.schema_arrow.names
    sid, ra, dec = (_col(names, c) for c in ("source_id", "ra", "dec"))
    isid = names.index(sid)
    wanted = np.sort(np.asarray(source_ids, dtype=np.int64))
    groups = []
    for g in range(pf.metadata.num_row_groups):
        st = pf.metadata.row_group(g).column(isid).statistics
        if st is None or not st.has_min_max:
            groups = list(range(pf.metadata.num_row_groups))
            break
        lo, hi = st.min, st.max
        i = np.searchsorted(wanted, lo)
        if i < len(wanted) and wanted[i] <= hi:
            groups.append(g)
    if not groups:
        return {}
    t = pf.read_row_groups(groups, columns=[sid, ra, dec])
    s, r, d = (t.column(i).to_numpy() for i in range(3))
    keep = np.isin(s, wanted)
    return {int(a): (float(b), float(c)) for a, b, c in zip(s[keep], r[keep], d[keep])}


# ---------------------------------------------------------------------------
# The sampler
# ---------------------------------------------------------------------------
def sample_gspc_cdn(n: int, seed: int, log=print) -> List[dict]:
    """``n`` random GSPC sources as dicts with source_id, ra, dec, from the CDN."""
    rng = np.random.default_rng(seed)
    gspc, files_g = locate_table(GSPC_CANDIDATES)
    src, files_s = locate_table(SOURCE_CANDIDATES)
    log(f"  CDN tables: {gspc} ({len(files_g)} regions) and {src} ({len(files_s)} regions)")
    common = sorted(set(files_g) & set(files_s))
    if not common:
        raise RuntimeError(f"no common region folders in {gspc} and {src}")
    k = min(N_REGIONS, len(common), n)
    chosen = [common[i] for i in rng.choice(len(common), k, replace=False)]
    per_region = np.full(k, n // k)
    per_region[: n % k] += 1
    log(f"  sampling {n} sources from {k} of {len(common)} regions")

    rows = []
    for region, m in zip(chosen, per_region):
        gkeys = sorted(files_g[region])
        if not gkeys:
            continue
        gfile = gkeys[int(rng.integers(len(gkeys)))]
        ids, has_jkc = read_gspc(f"{CDN_URL}/{gfile}")
        if len(ids) == 0:
            continue
        idx = rng.choice(len(ids), min(m, len(ids)), replace=False)
        order = np.argsort(ids[idx])
        pick = ids[idx][order]
        jkc_flag = {int(a): (bool(b) if has_jkc is not None else None)
                    for a, b in zip(pick, (has_jkc[idx][order] if has_jkc is not None
                                           else [None] * len(pick)))}
        found: Dict[int, Tuple[float, float]] = {}
        for skey in sorted(files_s[region]):
            found.update(positions_for(f"{CDN_URL}/{skey}", pick[~np.isin(pick, list(found))]))
            if len(found) == len(pick):
                break
        missing = set(pick.tolist()) - set(found)
        if missing:
            raise RuntimeError(f"{region}: {len(missing)} GSPC sources not found in gaia_source, "
                               f"e.g. {sorted(missing)[:3]}")
        rows += [{"source_id": s, "ra": found[s][0], "dec": found[s][1],
                  "has_jkc": jkc_flag[s]} for s in pick.tolist()]
        log(f"  {region}: {len(pick)} sources")
    if len(rows) < n:
        raise RuntimeError(f"only {len(rows)} sources sampled from the CDN (wanted {n})")
    return rows[:n]
