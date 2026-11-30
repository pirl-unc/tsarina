"""MkDocs hooks for saved report artifacts and optional release docs bundles."""

import json
import re
import shutil
from hashlib import sha256
from pathlib import Path

DEFAULT_SITE_URL = "https://pirl-unc.github.io/tsarina/"
EXTERNAL_DOCS_BUNDLES = ("vaccine-results", "vaccine-example")


def on_page_markdown(markdown, page, config, **kwargs):
    """Rewrite links to unfetched release docs bundles to published site URLs.

    When the optional release bundle (``docs/vaccine-results/`` and
    ``docs/vaccine-example/``) is extracted locally, relative links are left
    untouched so ``mkdocs build --strict`` validates every target locally.
    When absent (e.g., an offline checkout), links targeting missing bundle
    directories are rewritten to ``site_url`` so strict builds stay green
    without disabling link checks for the rest of the docs.
    """
    docs = Path(config["docs_dir"]).resolve()
    missing = [name for name in EXTERNAL_DOCS_BUNDLES if not (docs / name).is_dir()]
    if not missing:
        return markdown
    site_url = (config.get("site_url") or DEFAULT_SITE_URL).rstrip("/") + "/"
    prefixes = "|".join(re.escape(name) for name in missing)
    pattern = re.compile(rf"\]\(((?:{prefixes})/[^)\s]+)\)")
    return pattern.sub(lambda match: f"]({site_url}{match.group(1)})", markdown)


def on_post_build(config, **kwargs):
    """Keep original Markdown downloads alongside MkDocs' rendered pages."""
    docs = Path(config["docs_dir"]).resolve()
    site = Path(config["site_dir"]).resolve()
    for manifest in docs.rglob("manifest.json"):
        hashes = json.loads(manifest.read_text()).get("artifact_sha256")
        if hashes is None:
            continue
        source_dir = manifest.parent
        destination = site / source_dir.relative_to(docs)
        files = []
        for name, digest in hashes.items():
            source = (source_dir / name).resolve()
            target = (destination / name).resolve()
            if not source.is_relative_to(source_dir) or not target.is_relative_to(destination):
                raise ValueError(f"Saved report artifact escapes its directory: {name}")
            if not source.is_file() or sha256(source.read_bytes()).hexdigest() != digest:
                raise ValueError(f"Saved report artifact failed verification: {name}")
            files.append((source, target))
        files.append((manifest, destination / "manifest.json"))
        for source, target in files:
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)
