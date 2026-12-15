"""download(): retries on busy servers and resumes partial files (no network)."""

import pytest
import requests

from gaia_assc_files import Credentials, download

DATA = bytes(range(256)) * 400          # 102,400 bytes
URL = "https://zenodo.org/api/records/1/files/GAIA_DR4_ASSC_PS1_1_2.fits.zip/content"


class Resp:
    def __init__(self, status, body=b"", cut=None):
        self.status_code, self.body, self.cut = status, body, cut

    def raise_for_status(self):
        if self.status_code >= 400:
            raise requests.HTTPError(f"{self.status_code}", response=self)

    def iter_content(self, n):
        for i in range(0, len(self.body), n):
            if self.cut is not None and i >= self.cut:
                raise requests.exceptions.ChunkedEncodingError("connection broken")
            yield self.body[i:i + n]

    def __enter__(self):
        return self

    def __exit__(self, *a):
        pass


class Session:
    """Plays back a script of answers; honours Range headers."""

    def __init__(self, script, ranges=True):
        self.script, self.ranges, self.calls = list(script), ranges, []

    def get(self, url, headers=None, params=None, **kw):
        rng = (headers or {}).get("Range")
        self.calls.append(rng)
        kind = self.script.pop(0)
        if isinstance(kind, int):
            return Resp(kind)
        start = int(rng.split("=")[1].rstrip("-")) if (rng and self.ranges) else 0
        body = DATA[start:]
        cut = 30_000 if kind == "cut" else None
        return Resp(206 if start else 200, body, cut)


def run(tmp_path, script, ranges=True, retries=3):
    c = Credentials()
    c._session = Session(script, ranges)
    paths = download([URL], str(tmp_path), credentials=c, chunk=10_000,
                     retries=retries, backoff=0, log=None)
    return paths, c._session.calls


def test_retries_after_gateway_timeout(tmp_path):
    paths, calls = run(tmp_path, [504, 503, "ok"])
    assert open(paths[0], "rb").read() == DATA
    assert len(calls) == 3


def test_resumes_after_broken_connection(tmp_path):
    paths, calls = run(tmp_path, ["cut", "ok"])
    assert open(paths[0], "rb").read() == DATA
    assert calls[0] is None and calls[1] == "bytes=30000-"


def test_restarts_when_server_ignores_ranges(tmp_path):
    paths, _ = run(tmp_path, ["cut", "ok"], ranges=False)
    assert open(paths[0], "rb").read() == DATA


def test_resumes_part_file_from_earlier_run(tmp_path):
    (tmp_path / "GAIA_DR4_ASSC_PS1_1_2.fits.zip.part").write_bytes(DATA[:50_000])
    paths, calls = run(tmp_path, ["ok"])
    assert open(paths[0], "rb").read() == DATA
    assert calls == ["bytes=50000-"]


def test_gives_up_after_retries(tmp_path):
    with pytest.raises(requests.HTTPError):
        run(tmp_path, [504, 504, 504], retries=2)
    assert not (tmp_path / "GAIA_DR4_ASSC_PS1_1_2.fits.zip").exists()


def test_no_retry_on_permission_error(tmp_path):
    with pytest.raises(requests.HTTPError):
        run(tmp_path, [403, "ok"])


def test_existing_file_is_not_downloaded(tmp_path):
    (tmp_path / "GAIA_DR4_ASSC_PS1_1_2.fits.zip").write_bytes(b"done")
    paths, calls = run(tmp_path, [])
    assert calls == [] and open(paths[0], "rb").read() == b"done"
