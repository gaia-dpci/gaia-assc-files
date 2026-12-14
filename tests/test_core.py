"""Tests that need no network access."""

import os

import numpy as np
import pytest

from gaia_assc_files import (
    find_files,
    match_positions,
    parse_file_name,
    positions_to_healpix,
    source_id_to_healpix,
)
from gaia_assc_files.zenodo import _file_name, record_id

NPIX = 12 * 4 ** 12
EXAMPLE = "GAIA_DR4_ASSC_PS1_1198654178936661376_1747776059948382848.fits.zip"


def make_names(system, n_files=500, seed=0, drop=0.0):
    """File names with continuous level-12 ranges covering the sky."""
    rng = np.random.default_rng(seed)
    edges = np.r_[0, np.sort(rng.choice(np.arange(1, NPIX), n_files - 1, replace=False)), NPIX]
    names = []
    for a, b in zip(edges[:-1], edges[1:]):
        if rng.random() < drop:
            continue
        first = (int(a) << 35) + int(rng.integers(1, 2 ** 30))
        last = ((int(b) - 1) << 35) + int(rng.integers(1, 2 ** 30))
        names.append(f"GAIA_DR4_ASSC_{system}_{first}_{last}.fits.zip")
    return names


def random_sky(n, seed=1):
    rng = np.random.default_rng(seed)
    return rng.uniform(0, 360, n), np.degrees(np.arcsin(rng.uniform(-1, 1, n)))


def test_parse_file_name():
    assert parse_file_name(EXAMPLE) == ("PS1", 1198654178936661376, 1747776059948382848)
    assert parse_file_name("/a/b/" + EXAMPLE) == parse_file_name(EXAMPLE)
    url = f"https://zenodo.org/api/records/24836442/files/{EXAMPLE}/content"
    assert parse_file_name(url) == parse_file_name(EXAMPLE)
    assert parse_file_name("README.md") is None


def test_parse_des_y6_names():
    # the system label may contain "_"; the old "DES" spelling maps to DES_Y6
    a = "GAIA_DR4_ASSC_DES_Y6_1198654178936661376_1747776059948382848.fits.zip"
    b = "GAIA_DR4_ASSC_DES_1198654178936661376_1747776059948382848.fits.zip"
    assert parse_file_name(a) == ("DES_Y6", 1198654178936661376, 1747776059948382848)
    assert parse_file_name(b) == parse_file_name(a)
    assert parse_file_name(EXAMPLE)[0] == "PS1"


def test_cli_accepts_alias():
    from gaia_assc_files.core import normalise_system
    assert normalise_system("des") == "DES_Y6"
    assert normalise_system("ps1") == "PS1"


def test_source_id_to_healpix():
    assert source_id_to_healpix(1198654178936661376) == 34885428
    assert source_id_to_healpix(1198654178936661376, level=8) == 1198654178936661376 >> 43
    assert source_id_to_healpix(1198654178936661376, level=0) == 2


def test_example_position():
    # centre of level-12 pixel 34885428
    m = match_positions([243.303223], [16.753137], [EXAMPLE], "PS1")
    assert list(m.files) == [EXAMPLE]
    assert m.not_covered.size == 0


def test_against_brute_force():
    names = make_names("JKC", drop=0.03)
    ra, dec = random_sky(3000)
    m = match_positions(ra, dec, names, "JKC", pad=False)
    pix = positions_to_healpix(ra, dec, pad=False)[:, 0]
    lo = np.array([parse_file_name(n)[1] >> 35 for n in names])
    hi = np.array([parse_file_name(n)[2] >> 35 for n in names])
    for i, p in enumerate(pix):
        expected = [names[k] for k in np.flatnonzero((lo <= p) & (p <= hi))]
        got = [f for f, idx in m.files.items() if i in idx]
        assert got == expected
    uncovered = [i for i, p in enumerate(pix) if not ((lo <= p) & (p <= hi)).any()]
    assert m.not_covered.tolist() == uncovered


def test_padding_is_superset():
    names = make_names("DES_Y6")
    ra, dec = random_sky(2000)
    a = match_positions(ra, dec, names, "DES_Y6", pad=False)
    b = match_positions(ra, dec, names, "DES_Y6", pad=True)
    for f, idx in a.files.items():
        assert set(idx) <= set(b.files[f])


def test_system_filter():
    names = make_names("PS1", 50) + make_names("DES_Y6", 50, seed=5)
    ra, dec = random_sky(200)
    m = match_positions(ra, dec, names, "des_y6")
    assert m.files and all("_ASSC_DES_Y6_" in f for f in m.files)
    assert set(match_positions(ra, dec, names, "DES").files) == set(m.files)  # alias
    with pytest.raises(ValueError):
        match_positions(ra, dec, names, "SDSS")
    with pytest.raises(ValueError):
        match_positions(ra, dec, make_names("PS1", 10), "JKC")


def test_find_files_directory(tmp_path):
    for n in make_names("PS1", 100):
        (tmp_path / n).touch()
    (tmp_path / "notes.txt").touch()
    ra, dec = random_sky(100)
    m = find_files(ra, dec, "PS1", str(tmp_path))
    assert m.files and all(os.path.isabs(f) or os.path.exists(f) for f in m.files)
    assert m.not_covered.size == 0


def test_bad_input():
    with pytest.raises(ValueError):
        positions_to_healpix([1, 2], [3])
    with pytest.raises(ValueError):
        positions_to_healpix([1], [95])


def test_zenodo_helpers():
    assert record_id("ps1") == "24836442"
    assert record_id("JKC") == "24836498"
    assert record_id("DES_Y6") == "24836577"
    assert record_id("des") == "24836577"  # alias
    url = f"https://zenodo.org/api/records/24836442/files/{EXAMPLE}/content"
    assert _file_name(url) == EXAMPLE
    assert _file_name(f"https://zenodo.org/records/1/files/{EXAMPLE}?download=1") == EXAMPLE
