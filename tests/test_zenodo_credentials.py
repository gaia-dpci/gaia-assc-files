"""Credential handling and Zenodo file listing, with Zenodo faked (no network)."""

import pytest

from gaia_assc_files import Credentials, list_file_info, list_files
from gaia_assc_files.zenodo import SHARE_TOKEN_ENV, TOKEN_ENV

NAME = "GAIA_DR4_ASSC_PS1_1198654178936661376_1747776059948382848.fits.zip"
REC = "24836442"


class FakeResponse:
    def __init__(self, status, payload=None):
        self.status_code, self._payload = status, payload

    @property
    def ok(self):
        return self.status_code < 400

    def json(self):
        return self._payload


class FakeSession:
    """Answers like Zenodo for a record that is public, restricted or a draft."""

    def __init__(self, mode):
        self.mode, self.calls = mode, []

    def get(self, url, headers=None, params=None, **kw):
        self.calls.append((url, dict(headers or {}), dict(params or {})))
        authed = (headers or {}).get("Authorization") == "Bearer PAT"
        shared = (params or {}).get("token") == "LINK"
        entry = {"key": NAME, "size": 123,
                 "links": {"content": f"https://zenodo.org/api/records/{REC}/files/{NAME}/content"}}
        if url.endswith(f"/api/records/{REC}/files"):
            if self.mode == "public" or (self.mode == "restricted" and (authed or shared)):
                return FakeResponse(200, {"entries": [entry]})
            return FakeResponse(404 if self.mode == "draft" else 403)
        if url.endswith(f"/api/records/{REC}"):
            return FakeResponse(404 if self.mode == "draft" else 403)
        if url.endswith(f"/api/records/{REC}/draft/files") and self.mode == "draft" and authed:
            d = dict(entry, links={"content": f"https://zenodo.org/api/records/{REC}/draft/files/{NAME}/content"})
            return FakeResponse(200, {"entries": [d]})
        return FakeResponse(404)


def creds(mode, **kw):
    c = Credentials(**kw)
    c._session = FakeSession(mode)
    return c


@pytest.fixture(autouse=True)
def no_env(monkeypatch):
    monkeypatch.delenv(TOKEN_ENV, raising=False)
    monkeypatch.delenv(SHARE_TOKEN_ENV, raising=False)


def test_public_record_needs_no_credentials():
    c = creds("public")
    info = list_file_info("PS1", credentials=c)
    assert info[NAME]["size"] == 123
    url, headers, params = c._session.calls[0]
    assert headers == {} and params == {}


def test_restricted_record_without_credentials_fails():
    with pytest.raises(PermissionError, match=TOKEN_ENV):
        list_file_info("PS1", credentials=creds("restricted"))


def test_restricted_record_with_token():
    c = creds("restricted", token="PAT")
    assert NAME in list_files("PS1", credentials=c)
    assert c._session.calls[0][1] == {"Authorization": "Bearer PAT"}


def test_restricted_record_with_share_link():
    c = creds("restricted", share_token="LINK")
    assert NAME in list_files("PS1", credentials=c)
    assert c._session.calls[0][2] == {"token": "LINK"}


def test_draft_record_uses_draft_endpoint():
    c = creds("draft", token="PAT")
    url = list_files("PS1", credentials=c)[NAME]
    assert "/draft/files/" in url


def test_draft_record_needs_token():
    with pytest.raises(PermissionError):
        list_file_info("PS1", credentials=creds("draft", share_token="LINK"))


def test_credentials_from_environment(monkeypatch):
    monkeypatch.setenv(TOKEN_ENV, "PAT")
    monkeypatch.setenv(SHARE_TOKEN_ENV, "LINK")
    c = Credentials()
    assert c.headers == {"Authorization": "Bearer PAT"}
    assert c.params == {"token": "LINK"}
    assert "PAT" not in repr(c) and "LINK" not in repr(c)


def test_explicit_credentials_override_environment(monkeypatch):
    monkeypatch.setenv(TOKEN_ENV, "ENV")
    assert Credentials(token="ARG").token == "ARG"
