"""End-to-end test: random GSPC sources -> CSV -> Zenodo ASSC files -> photometry.

The test:

1. picks random sources from the Gaia DR4 GSPC table
   (``gaiadr4.synthetic_photometry_gspc``) and gets their ra, dec, either
   from a Gaia archive (TAP) or from the DR4 bulk-download repository (CDN);
2. writes them to a CSV file;
3. reads the CSV back and uses this package to find and download the ASSC
   files on Zenodo that contain them, and to read their photometry;
4. checks two things for each photometric system:

   * **the package is right**: every sampled source_id lies inside the
     source_id range (from the file name) of one of the files predicted for
     its position. If this fails, the package picked the wrong file.
   * **the expected sources are found**. A GSPC source is in a system's
     catalogue only if it has a valid standardised magnitude in that system
     (JKC magnitudes, for example, only exist for G <= 18.8, SDSS ones down to
     G = 20), so not every GSPC source is in every catalogue. When the sample
     records which sources have a JKC magnitude in the GSPC (column
     ``has_jkc``, written by the bulk-download sampler), the JKC check is
     exact: every source with a JKC magnitude must be in the JKC files. For
     PS1 and DES_Y6 the GSPC has no magnitudes to compare with, so missing
     sources are reported but do not fail the test. GAIA_ASSC_STRICT=1
     requires every sampled source in every system.

It needs network access, so it only runs when asked for::

    pytest -m integration -s

Environment variables (all optional):

==========================  ==================================================
ZENODO_TOKEN                Zenodo personal access token (records not public)
ZENODO_SHARE_TOKEN          secret of a Zenodo share link (alternative)
GAIA_ASSC_N                 number of sources (default 100)
GAIA_ASSC_SEED              random seed, to repeat a run (default: random)
GAIA_ASSC_SYSTEMS           systems to test, e.g. "JKC,PS1" (default: all)
GAIA_ASSC_SAMPLER           where the random sample comes from:
                              archive  a Gaia archive by TAP (default)
                              cdn      the DR4 bulk-download repository; works
                                       while the archives are down (needs
                                       pyarrow; see tests/cdn_sample.py)
                              auto     archive first, then cdn if it fails
GAIA_ASSC_STRICT            1: require every sampled source in every system
GAIA_ASSC_SAMPLE_CSV        CSV with source_id,ra,dec to use instead of
                            querying the archive (if the file does not
                            exist yet, the sample is written there)
GAIA_ASSC_WORKDIR           where the CSV and the downloads go
                            (default: a pytest temporary folder). Set it to
                            keep the downloads between runs.
GAIA_ASSC_MAX_GB            stop before downloading more than this (default 20)
GAIA_ARCHIVE                Gaia archive to query: esa (default), aip
                            (Gaia@AIP, Potsdam) or ari (Heidelberg)
GAIA_TAP_URL                any other TAP service (base URL; overrides
                            GAIA_ARCHIVE)
GAIA_TAP_TOKEN              Gaia@AIP API token (sign in, click your user
                            name, then "API Token"). Sent only to gaia.aip.de,
                            never to another archive.
GAIA_TAP_QUEUE              Gaia@AIP job queue: 30s, 5m (default here) or 2h
GAIA_GSPC_TABLE             default gaiadr4.synthetic_photometry_gspc
GAIA_SOURCE_TABLE           default gaiadr4.gaia_source
==========================  ==================================================
"""

import csv
import os
import warnings
import secrets
import time

import numpy as np
import pytest
import requests

from gaia_assc_files.core import normalise_system
from gaia_assc_files import (
    SYSTEMS,
    Credentials,
    download,
    list_file_info,
    match_positions,
    parse_file_name,
    select_sources,
)

pytestmark = pytest.mark.integration

#: TAP base URLs of the ESA archive and the partner data centres.
GAIA_ARCHIVES = {
    "esa": "https://gea.esac.esa.int/tap-server/tap",
    "aip": "https://gaia.aip.de/tap",
    "ari": "https://gaia.ari.uni-heidelberg.de/tap",
}
ARCHIVE = os.environ.get("GAIA_ARCHIVE", "esa").strip().lower()
if ARCHIVE not in GAIA_ARCHIVES and not os.environ.get("GAIA_TAP_URL"):
    raise ValueError(f"GAIA_ARCHIVE={ARCHIVE!r}: choose one of {sorted(GAIA_ARCHIVES)}")
TAP_URL = os.environ.get("GAIA_TAP_URL") or GAIA_ARCHIVES[ARCHIVE]
TAP_URL = TAP_URL.rstrip("/").removesuffix("/sync").removesuffix("/async")
TAP_TOKEN = os.environ.get("GAIA_TAP_TOKEN")
# Gaia@AIP runs asynchronous jobs in queues of 30s (its default), 5m or 2h.
IS_AIP = "gaia.aip.de" in TAP_URL
TAP_QUEUE = os.environ.get("GAIA_TAP_QUEUE", "5m" if IS_AIP else "")
GSPC_TABLE = os.environ.get("GAIA_GSPC_TABLE", "gaiadr4.synthetic_photometry_gspc")
SOURCE_TABLE = os.environ.get("GAIA_SOURCE_TABLE", "gaiadr4.gaia_source")
N = int(os.environ.get("GAIA_ASSC_N", "100"))
MAX_GB = float(os.environ.get("GAIA_ASSC_MAX_GB", "20"))
SAMPLER = os.environ.get("GAIA_ASSC_SAMPLER", "archive").strip().lower()
if SAMPLER not in ("archive", "cdn", "auto"):
    raise ValueError(f"GAIA_ASSC_SAMPLER={SAMPLER!r}: choose archive, cdn or auto")
STRICT = os.environ.get("GAIA_ASSC_STRICT", "") not in ("", "0")
SYSTEMS_TO_TEST = [normalise_system(s) for s in
                   os.environ.get("GAIA_ASSC_SYSTEMS", ",".join(SYSTEMS)).split(",") if s.strip()]

# Sampling: random HEALPix level-8 pixels, uniform on the sky. The sources of one
# pixel form one source_id range, so the query only reads a few index ranges of
# the GSPC table (fast on every archive) instead of scanning gaia_source.
SAMPLE_LEVEL = 8
PIXELS_PER_QUERY = 40          # ~0.05 deg^2 each; usually hundreds of GSPC sources
TAP_ATTEMPTS = 3               # per query, with growing pauses, before giving up


def _tap_service():
    pyvo = pytest.importorskip("pyvo", reason="pip install pyvo (or: pip install '.[test]')")
    session = requests.Session()
    if TAP_TOKEN and IS_AIP:  # the token belongs to Gaia@AIP: never send it elsewhere
        # Gaia@AIP expects "Token <token>"; pass a full header value to override
        session.headers["Authorization"] = (
            TAP_TOKEN if " " in TAP_TOKEN else f"Token {TAP_TOKEN}")
    return pyvo.dal.TAPService(TAP_URL, session=session)


def tap_query(adql: str) -> list:
    """Run a TAP query; rows as dicts.

    Tries an asynchronous job, then a synchronous query, and repeats with
    growing pauses (30 s, 60 s) when the archive is busy. Raises RuntimeError
    with every error seen if all attempts fail.
    """
    service = _tap_service()
    if TAP_TOKEN and not IS_AIP:
        print("  note: GAIA_TAP_TOKEN is set but only sent to Gaia@AIP; not used here")
    if IS_AIP and not TAP_TOKEN:
        print("  note: no GAIA_TAP_TOKEN set; Gaia@AIP's guide uses an API token")
    errors = []
    for attempt in range(TAP_ATTEMPTS):
        for mode in ("async", "sync"):
            try:
                if mode == "async":
                    extra = {"queue": TAP_QUEUE} if TAP_QUEUE else {}
                    result = service.run_async(adql, **extra)
                else:
                    result = service.run_sync(adql)
                table = result.to_table()
                return [{n.lower(): row[n] for n in table.colnames} for row in table]
            except Exception as e:  # pyvo raises several types; treat them alike
                errors.append(f"attempt {attempt + 1} {mode}: {str(e)[:200]}")
                print(f"  TAP {mode} query failed ({str(e)[:120]})")
        if attempt + 1 < TAP_ATTEMPTS:
            pause = 30 * (attempt + 1)
            print(f"  archive busy, retrying in {pause} s")
            time.sleep(pause)
    hint = ""
    if IS_AIP and not TAP_TOKEN:
        hint = ("\nGaia@AIP's scripted-access guide always uses an API token: sign in at "
                "https://gaia.aip.de, click your user name, choose 'API Token', and set "
                "GAIA_TAP_TOKEN.")
    raise RuntimeError(f"TAP queries on {TAP_URL} failed:\n  " + "\n  ".join(errors) + hint)


def sample_gspc(n: int, seed: int) -> list:
    """``n`` random GSPC sources as dicts with source_id, ra, dec.

    Picks random level-8 HEALPix pixels (uniform on the sky), reads the GSPC
    sources in them, and draws ``n`` of those at random.
    """
    rng = np.random.default_rng(seed)
    npix = 12 * 4 ** SAMPLE_LEVEL
    shift = 35 + 2 * (12 - SAMPLE_LEVEL)
    rows = {}
    for _ in range(5):
        pixels = rng.choice(npix, PIXELS_PER_QUERY, replace=False)
        ranges = " OR ".join(
            f"g.source_id BETWEEN {int(p) << shift} AND {((int(p) + 1) << shift) - 1}"
            for p in sorted(pixels))
        adql = (f"SELECT s.source_id, s.ra, s.dec "
                f"FROM {GSPC_TABLE} AS g JOIN {SOURCE_TABLE} AS s ON s.source_id = g.source_id "
                f"WHERE {ranges}")
        for row in tap_query(adql):
            rows[int(row["source_id"])] = row
        print(f"  {len(rows)} GSPC sources in the sampled pixels so far")
        if len(rows) >= 3 * n:
            break
    if len(rows) < n:
        raise RuntimeError(f"only {len(rows)} GSPC sources found; check {GSPC_TABLE}")
    keys = sorted(rows)
    pick = rng.choice(len(keys), n, replace=False)
    return [rows[keys[i]] for i in sorted(pick)]


@pytest.fixture(scope="module")
def workdir(tmp_path_factory):
    d = os.environ.get("GAIA_ASSC_WORKDIR")
    if d:
        os.makedirs(d, exist_ok=True)
        return d
    return str(tmp_path_factory.mktemp("gaia_assc"))


@pytest.fixture(scope="module")
def credentials():
    return Credentials()


@pytest.fixture(scope="module")
def sample_csv(workdir):
    """Write N random GSPC sources to a CSV file and return its path.

    If GAIA_ASSC_SAMPLE_CSV names an existing file, use it instead of the archive.
    """
    given = os.environ.get("GAIA_ASSC_SAMPLE_CSV")
    if given and os.path.exists(given):
        print(f"\nusing the sample in {given} (no archive query)")
        return given
    seed = int(os.environ.get("GAIA_ASSC_SEED") or secrets.randbits(32))
    errors = []
    rows = None
    if SAMPLER in ("archive", "auto"):
        print(f"\nsampling {N} GSPC sources (GAIA_ASSC_SEED={seed}) from {GSPC_TABLE} at {TAP_URL}")
        try:
            rows = sample_gspc(N, seed)
        except (requests.RequestException, RuntimeError) as e:
            errors.append(f"archive: {e}")
    if rows is None and SAMPLER in ("cdn", "auto"):
        from cdn_sample import CDN_URL, sample_gspc_cdn
        print(f"\nsampling {N} GSPC sources (GAIA_ASSC_SEED={seed}) from the bulk download at {CDN_URL}")
        try:
            rows = sample_gspc_cdn(N, seed)
        except (requests.RequestException, RuntimeError, OSError) as e:
            errors.append(f"cdn: {e}")
    if rows is None:
        pytest.fail("could not sample GSPC sources:\n" + "\n".join(errors) +
                    "\nTry GAIA_ASSC_SAMPLER=cdn, another archive (GAIA_ARCHIVE=esa|aip|ari), "
                    "or reuse a saved sample with GAIA_ASSC_SAMPLE_CSV.")
    path = given or os.path.join(workdir, f"gspc_sample_{N}_seed{seed}.csv")
    with open(path, "w", newline="") as f:
        w = csv.writer(f)
        with_jkc = any(r.get("has_jkc") is not None for r in rows)
        w.writerow(["source_id", "ra", "dec"] + (["has_jkc"] if with_jkc else []))
        for r in rows:
            extra = [] if not with_jkc else ["" if r.get("has_jkc") is None else int(r["has_jkc"])]
            w.writerow([r["source_id"], r["ra"], r["dec"]] + extra)
    print(f"wrote {path}")
    return path


def read_sample(path):
    """``(source_id, ra, dec, has_jkc)``; has_jkc is None if the CSV has no such column."""
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    sid = np.array([int(r["source_id"]) for r in rows], dtype=np.int64)
    ra = np.array([float(r["ra"]) for r in rows])
    dec = np.array([float(r["dec"]) for r in rows])
    has_jkc = None
    if rows and "has_jkc" in rows[0] and all(r["has_jkc"] in ("0", "1") for r in rows):
        has_jkc = np.array([r["has_jkc"] == "1" for r in rows])
    return sid, ra, dec, has_jkc


@pytest.mark.parametrize("system", SYSTEMS_TO_TEST)
def test_gspc_sources_found_on_zenodo(system, sample_csv, workdir, credentials):
    source_id, ra, dec, has_jkc = read_sample(sample_csv)
    n = len(source_id)
    assert n > 0, f"no sources in {sample_csv}"

    # 1. which files, from positions only (source_id is used only to check)
    try:
        info = list_file_info(system, credentials=credentials)
    except PermissionError as e:
        pytest.fail(str(e))
    m = match_positions(ra, dec, list(info), system)
    assert m.not_covered.size == 0, \
        f"{system}: positions not covered by any file: {m.not_covered.tolist()}"

    # 2. the package is right: each source_id lies in one of its predicted files' ranges
    predicted = {i: [] for i in range(n)}
    for name, idx in m.files.items():
        for i in idx:
            predicted[i].append(name)
    wrong = []
    for i, sid in enumerate(source_id):
        ranges = [parse_file_name(n)[1:] for n in predicted[i]]
        if not any(lo <= sid <= hi for lo, hi in ranges):
            wrong.append((int(sid), predicted[i]))
    assert not wrong, f"{system}: source_id outside the predicted files' ranges: {wrong[:10]}"

    # 3. download only those files (refuse unexpectedly large downloads)
    names = list(m.files)
    total = sum(info[n]["size"] or 0 for n in names) / 1e9
    print(f"\n{system}: {n} sources in {len(names)} of {len(info)} files, {total:.1f} GB")
    if total > MAX_GB:
        pytest.skip(f"{system}: download of {total:.1f} GB exceeds GAIA_ASSC_MAX_GB={MAX_GB}")
    outdir = os.path.join(workdir, system)
    paths = download([info[n]["url"] for n in names], outdir, credentials=credentials)

    # 4. read the photometry and check every source is there
    phot = select_sources(paths, source_id)
    sid_col = next(c for c in phot.colnames if c.lower() == "source_id") if len(phot) else None
    found = set(np.asarray(phot[sid_col], dtype=np.int64).tolist()) if sid_col else set()
    missing = sorted(set(source_id.tolist()) - found)
    out = os.path.join(workdir, f"photometry_{system}.ecsv")
    if len(phot):
        phot.write(out, overwrite=True)
    print(f"{system}: found {len(found)}/{n} sources; photometry written to {out}")
    if not missing:
        return
    if STRICT:
        pytest.fail(f"{system}: {len(missing)}/{n} sources not in the files predicted for "
                    f"them (GAIA_ASSC_STRICT=1): {missing[:20]}")
    if system == "JKC" and has_jkc is not None:
        expected = set(source_id[has_jkc].tolist())
        print(f"JKC: {len(expected)}/{n} sampled sources have a JKC magnitude in the GSPC; "
              f"{len(expected & found)} of them found, "
              f"{len(found - expected)} sources without one also found")
        lost = sorted(expected - found)
        assert not lost, (
            f"JKC: {len(lost)} sources have a JKC magnitude in the GSPC but are not in "
            f"the JKC files predicted for them: {lost[:20]}")
        return
    why = ("the sample has no has_jkc column (sample it with GAIA_ASSC_SAMPLER=cdn)"
           if system == "JKC" else "the GSPC has no magnitudes in this system to compare with")
    warnings.warn(
        f"{system}: {len(missing)}/{n} sources not found. The files were the right ones "
        f"(check 2), so these sources are simply not in the {system} catalogue; this is "
        f"expected for sources without a valid {system} magnitude, but cannot be checked "
        f"because {why}. Missing: {missing[:10]}")
