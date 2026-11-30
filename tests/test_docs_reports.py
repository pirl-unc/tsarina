"""Tests for MkDocs report/bundle hooks and the release docs bundle fetcher."""

import importlib.util
import io
import json
import tarfile
from hashlib import sha256
from pathlib import Path

import pytest

from tsarina.docs_reports import on_page_markdown, on_post_build

REPO_ROOT = Path(__file__).resolve().parents[1]


def _load_fetch_docs_module():
    script = REPO_ROOT / "scripts/fetch_docs_data.py"
    spec = importlib.util.spec_from_file_location("fetch_docs_data", script)
    module = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(module)
    return module


def _make_tarball(archive_path: Path, entries: dict[str, bytes]) -> str:
    with tarfile.open(archive_path, mode="w:gz") as tar:
        for name, data in entries.items():
            info = tarfile.TarInfo(name=name)
            info.size = len(data)
            tar.addfile(info, io.BytesIO(data))
    return sha256(archive_path.read_bytes()).hexdigest()


def test_preserve_report_markdown_and_manifest(tmp_path):
    docs, site = tmp_path / "docs", tmp_path / "site"
    source = docs / "example"
    source.mkdir(parents=True)
    original = b"# Original report\n\nDLA-88*001:01\n"
    (source / "report.md").write_bytes(original)
    manifest = {"artifact_sha256": {"report.md": sha256(original).hexdigest()}}
    (source / "manifest.json").write_text(json.dumps(manifest))
    on_post_build({"docs_dir": str(docs), "site_dir": str(site)})
    assert (site / "example/report.md").read_bytes() == original
    assert (site / "example/manifest.json").read_bytes() == (source / "manifest.json").read_bytes()
    (source / "report.md").write_text("changed after hashing")
    with pytest.raises(ValueError, match="failed verification"):
        on_post_build({"docs_dir": str(docs), "site_dir": str(site)})


def test_report_artifact_cannot_escape_directory(tmp_path):
    docs = tmp_path / "docs"
    docs.mkdir()
    (docs / "manifest.json").write_text(json.dumps({"artifact_sha256": {"../other": "bad"}}))
    with pytest.raises(ValueError, match="escapes"):
        on_post_build({"docs_dir": str(docs), "site_dir": str(tmp_path / "site")})


def test_on_page_markdown_rewrites_only_missing_bundle_links(tmp_path):
    docs = tmp_path / "docs"
    docs.mkdir()
    config = {"docs_dir": str(docs), "site_url": "https://pirl-unc.github.io/tsarina/"}
    markdown = (
        "See [Atlas](vaccine-results/index.html) and "
        "![map](vaccine-example/strict/construct-map.svg).\n"
        "Keep [local](vaccine-tradeoffs/strict.json) and "
        "`docs/vaccine-results/downloads` untouched.\n"
    )

    offline = on_page_markdown(markdown, page=None, config=config)
    assert "[Atlas](https://pirl-unc.github.io/tsarina/vaccine-results/index.html)" in offline
    assert (
        "![map](https://pirl-unc.github.io/tsarina/vaccine-example/strict/construct-map.svg)"
        in offline
    )
    assert "[local](vaccine-tradeoffs/strict.json)" in offline
    assert "`docs/vaccine-results/downloads`" in offline

    (docs / "vaccine-results").mkdir()
    partial = on_page_markdown(markdown, page=None, config=config)
    assert "[Atlas](vaccine-results/index.html)" in partial
    assert (
        "![map](https://pirl-unc.github.io/tsarina/vaccine-example/strict/construct-map.svg)"
        in partial
    )

    (docs / "vaccine-example").mkdir()
    online = on_page_markdown(markdown, page=None, config=config)
    assert online == markdown


def test_fetch_docs_data_extract_and_verify(tmp_path):
    mod = _load_fetch_docs_module()
    archive = tmp_path / "bundle.tar.gz"
    digest = _make_tarball(
        archive,
        {
            "docs/vaccine-results/index.html": b"<html>atlas</html>",
            "docs/vaccine-example/source-snapshots.json": b"{}",
        },
    )
    dest = tmp_path / "repo"
    dest.mkdir()

    assert mod.main(["--dest", str(dest), "--check-only"]) == 1
    assert mod.extract_bundle(archive, dest, expected_sha256=digest) is True
    assert (dest / "docs/vaccine-results/index.html").read_bytes() == b"<html>atlas</html>"
    assert (dest / "docs/vaccine-example/source-snapshots.json").read_bytes() == b"{}"
    assert mod.main(["--dest", str(dest), "--check-only"]) == 0

    # Idempotent without --force
    assert mod.extract_bundle(archive, dest, expected_sha256=digest) is False
    # Re-extracts with --force
    assert mod.extract_bundle(archive, dest, expected_sha256=digest, force=True) is True


def test_fetch_docs_data_rejects_bad_sha256_and_unsafe_paths(tmp_path):
    mod = _load_fetch_docs_module()
    dest = tmp_path / "repo"
    dest.mkdir()

    archive = tmp_path / "good.tar.gz"
    _make_tarball(
        archive,
        {
            "docs/vaccine-results/index.html": b"ok",
            "docs/vaccine-example/source-snapshots.json": b"{}",
        },
    )
    with pytest.raises(ValueError, match="SHA-256 mismatch"):
        mod.extract_bundle(archive, dest, expected_sha256="0" * 64)
    assert not (dest / "docs/vaccine-results").exists()

    traversal = tmp_path / "traversal.tar.gz"
    bad_digest = _make_tarball(traversal, {"docs/vaccine-results/../../escape.txt": b"nope"})
    with pytest.raises(ValueError, match="unsafe tar entry path"):
        mod.extract_bundle(traversal, dest, expected_sha256=bad_digest)

    outside = tmp_path / "outside.tar.gz"
    outside_digest = _make_tarball(outside, {"docs/canine-example/overwrite.txt": b"nope"})
    with pytest.raises(ValueError, match="outside vaccine docs bundle"):
        mod.extract_bundle(outside, dest, expected_sha256=outside_digest)
