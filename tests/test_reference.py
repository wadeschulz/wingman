"""Offline tests for wingman.reference, using an httpx mock transport."""

import gzip
import hashlib
from pathlib import Path

import httpx
import pytest

from wingman import reference
from wingman.reference import ReferenceError, ReferenceMissing, ensure_reference, flybase_tables

ANNOT = gzip.compress(b"## annotation table\n")
SYN = gzip.compress(b"## synonym table\n")
ORTH = gzip.compress(b"# orthology\n")
OLD = gzip.compress(b"## older release\n")


def listing(*names):
    return "".join(f"<a download='{n}' href='{n}'>{n}</a>" for n in names)


def make_client(calls, *, annot=ANNOT, orth_md5=None):
    def handler(request: httpx.Request) -> httpx.Response:
        url = str(request.url)
        calls.append(url)
        assert request.headers["user-agent"].startswith("wingman/")
        if "/FB2026_02/" in url and url.endswith("/"):
            return httpx.Response(200, text=listing(
                "fbgn_annotation_ID_fb_2026_02.tsv.gz", "fb_synonym_fb_2026_02.tsv.gz"))
        if url.endswith("_fb_2026_02.tsv.gz"):
            return httpx.Response(200, content=OLD)
        if url.endswith("/genes/"):
            return httpx.Response(200, text=listing(
                "fbgn_annotation_ID.tsv.gz", "fbgn_annotation_ID_fb_2026_03.tsv.gz"))
        if url.endswith("/synonyms/"):
            return httpx.Response(200, text=listing("fb_synonym_fb_2026_03.tsv.gz"))
        if url.endswith("fbgn_annotation_ID_fb_2026_03.tsv.gz"):
            return httpx.Response(200, content=annot)
        if url.endswith("fb_synonym_fb_2026_03.tsv.gz"):
            return httpx.Response(200, content=SYN)
        if url == reference.ALLIANCE_FMS_URL:
            return httpx.Response(200, json=[{
                "s3Path": "9.0.0/ORTHOLOGY-ALLIANCE/COMBINED/ORTHOLOGY-ALLIANCE_COMBINED_13.tsv.gz",
                "s3Url": "https://download.example/ORTHOLOGY-ALLIANCE_COMBINED_13.tsv.gz",
                "md5Sum": orth_md5 or hashlib.md5(b"# orthology\n").hexdigest(),  # of the content
            }])
        if url.endswith("ORTHOLOGY-ALLIANCE_COMBINED_13.tsv.gz"):
            return httpx.Response(200, content=ORTH)
        return httpx.Response(404)

    return httpx.Client(transport=httpx.MockTransport(handler),
                        headers={"User-Agent": "wingman/test"})


def run(tmp_path, calls, **kw):
    client_kw = {k: kw.pop(k) for k in ("annot", "orth_md5") if k in kw}
    return ensure_reference(tmp_path, client=make_client(calls, **client_kw), min_interval=0, **kw)


def test_downloads_then_skips_without_requests(tmp_path):
    calls = []
    files = run(tmp_path, calls)
    assert [(f.name, f.release, f.downloaded) for f in files] == [
        ("fbgn_annotation", "fb_2026_03", True), ("fb_synonym", "fb_2026_03", True)]
    assert files[0].path.read_bytes() == ANNOT
    assert not list(tmp_path.glob("*.part"))

    calls.clear()
    files = run(tmp_path, calls)
    assert calls == []
    assert all(not f.downloaded for f in files)
    assert flybase_tables(tmp_path)["fb_synonym"].name == "fb_synonym_fb_2026_03.tsv.gz"


def test_update_fetches_newer_release_only(tmp_path):
    (tmp_path / "fbgn_annotation_ID_fb_2026_02.tsv.gz").write_bytes(ANNOT)
    (tmp_path / "fb_synonym_fb_2026_03.tsv.gz").write_bytes(SYN)
    files = run(tmp_path, [], update=True)
    assert [f.downloaded for f in files] == [True, False]
    assert flybase_tables(tmp_path)["fbgn_annotation"].name.endswith("fb_2026_03.tsv.gz")


def test_orthology_md5(tmp_path):
    files = run(tmp_path, [], orthology=True)
    assert files[-1].name == "orthology" and files[-1].release == "9.0.0"
    with pytest.raises(ReferenceError, match="md5"):
        run(tmp_path, [], orthology=True, force=True, orth_md5="0" * 32)


def test_non_gzip_body_is_rejected(tmp_path):
    with pytest.raises(ReferenceError, match="not a gzip"):
        run(tmp_path, [], annot=b"<html>Not Found</html>")
    assert list(tmp_path.iterdir()) == []


def test_missing_tables_message(tmp_path):
    with pytest.raises(ReferenceMissing, match="download_reference.py"):
        flybase_tables(tmp_path)


def test_release_pin(tmp_path):
    run(tmp_path, [])  # current release, fb_2026_03
    calls = []
    files = run(tmp_path, calls, release="fb_2026_02")
    assert [(f.release, f.downloaded) for f in files] == [("fb_2026_02", True)] * 2
    assert all("/releases/FB2026_02/" in u for u in calls)
    assert files[0].path.read_bytes() == OLD

    assert flybase_tables(tmp_path)["fb_synonym"].name == "fb_synonym_fb_2026_03.tsv.gz"
    assert flybase_tables(tmp_path, "fb_2026_02")["fb_synonym"].name == "fb_synonym_fb_2026_02.tsv.gz"
    with pytest.raises(ReferenceMissing, match="--release fb_2025_01"):
        flybase_tables(tmp_path, "fb_2025_01")
    with pytest.raises(ReferenceError, match="look like"):
        run(tmp_path, [], release="FB2026_02")


# ------------------------------------------------------------- the reference directory


def test_reference_dir_order(tmp_path, monkeypatch):
    """An explicit path, then WINGMAN_REFERENCE_DIR, then ./data, then the user directory."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("WINGMAN_REFERENCE_DIR", raising=False)
    monkeypatch.setattr(reference.platformdirs, "user_data_dir",
                        lambda name: str(tmp_path / "user" / name))
    assert reference.resolve_reference_dir() == tmp_path / "user" / "wingman"
    (tmp_path / "data").mkdir()
    assert reference.resolve_reference_dir() == Path("data")
    monkeypatch.setenv("WINGMAN_REFERENCE_DIR", str(tmp_path / "env"))
    assert reference.resolve_reference_dir() == tmp_path / "env"
    assert reference.resolve_reference_dir(tmp_path / "given") == tmp_path / "given"
    assert reference.resolve_reference_dir("given") == Path("given")
    monkeypatch.setenv("WINGMAN_REFERENCE_DIR", "  ")  # empty counts as unset
    assert reference.resolve_reference_dir() == Path("data")
    (tmp_path / "data").rmdir()
    (tmp_path / "data").write_text("a file, not a directory")
    assert reference.resolve_reference_dir() == tmp_path / "user" / "wingman"


def test_missing_message_names_the_directory_the_download_needs(tmp_path, monkeypatch):
    """The suggested command must put the files where they were looked for."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("WINGMAN_REFERENCE_DIR", raising=False)
    elsewhere = tmp_path / "elsewhere"
    with pytest.raises(ReferenceMissing) as explicit:
        flybase_tables(elsewhere, "fb_2026_03")
    assert str(explicit.value).endswith(
        f"not found in {elsewhere}. "
        f"Run: python scripts/download_reference.py --release fb_2026_03 --dir {elsewhere}")
    monkeypatch.setenv("WINGMAN_REFERENCE_DIR", str(elsewhere))
    with pytest.raises(ReferenceMissing) as default:  # the command finds it by itself
        flybase_tables(reference.resolve_reference_dir())
    assert str(default.value).endswith(
        f"not found in {elsewhere}. Run: python scripts/download_reference.py")
    with pytest.raises(ReferenceMissing, match=r"--orthology$"):
        reference.orthology_file(reference.resolve_reference_dir())


def test_download_command_uses_the_shared_default(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("WINGMAN_REFERENCE_DIR", str(tmp_path / "env"))
    seen = []

    def fake(directory, **kw):
        seen.append((directory, kw["orthology"], kw["release"]))
        return [reference.ReferenceFile("fb_synonym", directory / "x.tsv.gz", "fb_2026_03", False)]

    monkeypatch.setattr(reference, "ensure_reference", fake)
    assert reference.main([]) == 0
    assert reference.main(["--dir", str(tmp_path / "given"), "--orthology"]) == 0
    assert seen == [(tmp_path / "env", False, None), (tmp_path / "given", True, None)]
    assert f"reference directory: {tmp_path / 'env'}" in capsys.readouterr().out
    with pytest.raises(SystemExit):
        reference.main(["--release", "fb_2026_03", "--update"])
