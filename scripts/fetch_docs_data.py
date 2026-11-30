#!/usr/bin/env python3
"""Download, SHA-256 verify, and extract Tsarina's vaccine docs release bundle.

The generated Vaccine Atlas (`docs/vaccine-results/`) and archived ten-protein
example outputs (`docs/vaccine-example/`) are hosted as a GitHub Release asset
rather than tracked in git. Run this script before local website checks,
tradeoff analysis, or full local MkDocs builds with the Vaccine Atlas included.
"""

from __future__ import annotations

import argparse
import hashlib
import shutil
import sys
import tarfile
import tempfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RELEASE_TAG = "docs-data-v1"
ARCHIVE_NAME = "tsarina-vaccine-docs-v1.tar.gz"
BUNDLE_URL = f"https://github.com/pirl-unc/tsarina/releases/download/{RELEASE_TAG}/{ARCHIVE_NAME}"
BUNDLE_SHA256 = "cfccb68c9f79cb1a2c48c4920da48124776078218194470ad7563c742fbe76f7"
BUNDLE_DIRS = ("docs/vaccine-results", "docs/vaccine-example")


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def bundle_present(dest: Path) -> bool:
    return all((dest / rel).is_dir() for rel in BUNDLE_DIRS)


def _validate_member(member: tarfile.TarInfo, dest: Path) -> None:
    if member.issym() or member.islnk() or member.isdev():
        raise ValueError(f"Refusing non-regular tar entry: {member.name}")
    member_path = Path(member.name)
    if member_path.is_absolute() or ".." in member_path.parts:
        raise ValueError(f"Refusing unsafe tar entry path: {member.name}")
    normalized = member_path.as_posix().rstrip("/")
    allowed = any(
        normalized == prefix or normalized.startswith(prefix + "/") for prefix in BUNDLE_DIRS
    )
    if not allowed:
        raise ValueError(f"Unexpected tar entry outside vaccine docs bundle: {member.name}")
    resolved = (dest / member_path).resolve()
    if not resolved.is_relative_to(dest.resolve()):
        raise ValueError(f"Tar entry escapes destination directory: {member.name}")


def extract_bundle(
    archive_path: Path,
    dest: Path,
    *,
    expected_sha256: str = BUNDLE_SHA256,
    force: bool = False,
) -> bool:
    """Verify SHA-256 and safely extract ``archive_path`` into ``dest``.

    Returns True if extraction occurred, False if the bundle was already present
    and ``force`` was False.
    """
    dest = dest.resolve()
    if bundle_present(dest) and not force:
        return False

    actual_sha256 = sha256_file(archive_path)
    if expected_sha256 and actual_sha256 != expected_sha256:
        raise ValueError(
            f"SHA-256 mismatch for {archive_path.name}: "
            f"expected {expected_sha256}, got {actual_sha256}"
        )

    with tarfile.open(archive_path, mode="r:gz") as tar:
        members = tar.getmembers()
        if not members:
            raise ValueError(f"Archive is empty: {archive_path}")
        for member in members:
            _validate_member(member, dest)

        if force:
            for rel in BUNDLE_DIRS:
                target = dest / rel
                if target.exists():
                    shutil.rmtree(target)

        if hasattr(tarfile, "data_filter"):
            tar.extractall(dest, members=members, filter="data")
        else:
            tar.extractall(dest, members=members)

    if not bundle_present(dest):
        raise ValueError(f"Archive {archive_path} did not populate expected dirs: {BUNDLE_DIRS}")
    return True


def fetch_bundle(
    dest: Path = ROOT,
    *,
    url: str = BUNDLE_URL,
    archive: Path | None = None,
    expected_sha256: str = BUNDLE_SHA256,
    force: bool = False,
) -> bool:
    """Ensure the vaccine docs bundle is extracted under ``dest``."""
    dest = dest.resolve()
    if bundle_present(dest) and not force:
        return False

    if archive is not None:
        return extract_bundle(archive, dest, expected_sha256=expected_sha256, force=force)

    with tempfile.TemporaryDirectory(prefix="tsarina-docs-bundle-") as tmpdir:
        downloaded = Path(tmpdir) / ARCHIVE_NAME
        request = urllib.request.Request(url, headers={"User-Agent": "tsarina-fetch-docs-data"})
        with urllib.request.urlopen(request) as response, downloaded.open("wb") as out:
            shutil.copyfileobj(response, out)
        return extract_bundle(downloaded, dest, expected_sha256=expected_sha256, force=force)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--dest",
        type=Path,
        default=ROOT,
        help="Repository root where docs/vaccine-results and docs/vaccine-example are extracted",
    )
    parser.add_argument("--url", default=BUNDLE_URL, help="Release archive URL")
    parser.add_argument(
        "--archive",
        type=Path,
        default=None,
        help="Use a local tarball instead of downloading from GitHub Releases",
    )
    parser.add_argument(
        "--sha256",
        default=BUNDLE_SHA256,
        help="Expected SHA-256 hex digest of the archive",
    )
    parser.add_argument(
        "--force",
        action="store_true",
        help="Re-extract even if docs/vaccine-results and docs/vaccine-example already exist",
    )
    parser.add_argument(
        "--check-only",
        action="store_true",
        help="Exit 0 if the bundle directories exist locally, 1 otherwise",
    )
    args = parser.parse_args(argv)

    if args.check_only:
        if bundle_present(args.dest):
            print(f"Vaccine docs bundle is present under {args.dest}")
            return 0
        print(
            f"Vaccine docs bundle is missing under {args.dest}. "
            "Run: python scripts/fetch_docs_data.py",
            file=sys.stderr,
        )
        return 1

    extracted = fetch_bundle(
        args.dest,
        url=args.url,
        archive=args.archive,
        expected_sha256=args.sha256,
        force=args.force,
    )
    if extracted:
        print(f"Extracted verified vaccine docs bundle into {args.dest}")
    else:
        print(f"Vaccine docs bundle already present under {args.dest} (use --force to refresh)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
