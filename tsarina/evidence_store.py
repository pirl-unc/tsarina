# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Verified Hitlist evidence package adapter for Tsarina MS queries.

Delegates manifest verification and native Parquet reads directly to Hitlist
2.49+'s unified ``load_observations(..., package=...)`` / ``load_binding`` /
``load_other_assays`` loaders (pirl-unc/hitlist#1013), eliminating local
column-renaming and row-group re-hydration shims.
"""

from __future__ import annotations

import hashlib
import json
import os
from functools import lru_cache
from pathlib import Path
from typing import TYPE_CHECKING

import pandas as pd
import pyarrow.parquet as pq

if TYPE_CHECKING:
    from hitlist.evidence_store import EvidenceStore

#: Environment variables that configure a default verified Hitlist 2.x package.
EVIDENCE_PACKAGE_ENV_VARS: tuple[str, ...] = (
    "TSARINA_EVIDENCE_PACKAGE",
    "HITLIST_EVIDENCE_PACKAGE",
)


def resolve_evidence_package(package_path: str | Path | None = None) -> Path | None:
    """Resolve an explicit or environment-configured Hitlist 2.x package path."""
    if package_path is not None:
        return Path(package_path)
    for var in EVIDENCE_PACKAGE_ENV_VARS:
        value = os.environ.get(var, "").strip()
        if value:
            return Path(value)
    return None


class _VerifiedNativePackage:
    """Lightweight handle returned by :func:`open_evidence_store` for standalone MHC packages."""

    def __init__(self, directory: Path, manifest: dict):
        self.directory = directory
        self.manifest = manifest
        native_dir = directory / "native"
        self.bindings: dict[str, Path] = {}
        if (native_dir / "observations.parquet").exists():
            self.bindings["mhc_positive_ms"] = native_dir / "observations.parquet"
        if (native_dir / "binding.parquet").exists():
            self.bindings["mhc_binding"] = native_dir / "binding.parquet"
        if (native_dir / "other_assays.parquet").exists():
            self.bindings["mhc_other"] = native_dir / "other_assays.parquet"

    def _manifest_hash(self) -> str:
        return hashlib.sha256((self.directory / "manifest.json").read_bytes()).hexdigest()

    def count(self, evidence_type: str) -> int:
        path = self.bindings[evidence_type]
        return int(pq.ParquetFile(path).metadata.num_rows)


@lru_cache(maxsize=4)
def _open_verified_store(path_str: str, mtime_ns: int, size: int):
    from hitlist.evidence_store import EvidenceStore
    from hitlist.mhc_evidence import verify_mhc_evidence_package

    directory = Path(path_str)
    envelope = json.loads((directory / "manifest.json").read_text())
    if envelope.get("schema_version") in (1, 2) and "native_field_disposition" in envelope:
        manifest = verify_mhc_evidence_package(directory)
        return _VerifiedNativePackage(directory, manifest)
    if envelope.get("schema_version") == 2 and "cohort_manifest_sha256" in envelope:
        from hitlist.context_evidence import verify_context_evidence_package

        manifest = verify_context_evidence_package(directory)
        return _VerifiedNativePackage(directory, manifest)
    return EvidenceStore.open(path_str)


def clear_evidence_store_cache() -> None:
    """Clear verified package caches in Tsarina and Hitlist (primarily for tests)."""
    from hitlist.observations import _verified_package

    _open_verified_store.cache_clear()
    _verified_package.cache_clear()


def open_evidence_store(package_path: str | Path) -> EvidenceStore:
    """Open and cryptographically verify a Hitlist 2.x evidence package.

    Cached by ``(resolved_path, manifest_mtime_ns, manifest_size)`` so repeated
    queries against the same verified package do not re-hash gigabyte files
    while any manifest change triggers re-verification.
    """
    resolved = Path(package_path).resolve()
    manifest_path = resolved / "manifest.json"
    if not manifest_path.exists():
        raise FileNotFoundError(
            f"Hitlist EvidenceStore package manifest not found: {manifest_path}"
        )
    stat = manifest_path.stat()
    return _open_verified_store(str(resolved), stat.st_mtime_ns, stat.st_size)


def evidence_store_provenance(package_path: str | Path) -> dict:
    """Return cryptographic provenance metadata for a verified Hitlist 2.x package."""
    import hitlist
    import mhcgnomes

    store = open_evidence_store(package_path)
    manifest_sha256 = store._manifest_hash()
    info: dict = {
        "evidence_backend": "hitlist_evidence_store",
        "evidence_package_path": str(store.directory),
        "evidence_package_manifest_sha256": manifest_sha256,
        "evidence_package_schema_version": store.manifest.get("schema_version"),
        "evidence_package_catalog_schema_version": store.manifest.get("catalog_schema_version"),
        "evidence_package_hitlist_version": store.manifest.get("hitlist_version"),
        "hitlist_version": hitlist.__version__,
        "mhcgnomes_version": mhcgnomes.__version__,
    }
    if "mhc_positive_ms" in store.bindings:
        info["mhc_positive_ms_rows"] = int(store.count("mhc_positive_ms"))
    if "mhc_binding" in store.bindings:
        info["mhc_binding_rows"] = int(store.count("mhc_binding"))
    return info


def load_evidence_store_ms_hits(
    package_path: str | Path,
    *,
    peptides: set[str] | list[str] | tuple[str, ...] | None = None,
    mhc_class: str | None = "I",
    mhc_species: str | None = "Homo sapiens",
    gene_name: str | list[str] | None = None,
    columns: list[str] | None = None,
    drop_binding_assays: bool = True,
    include_binding: bool = False,
    include_other: bool = False,
    exclude_non_peptide_ligand: bool = True,
    length_min: int | None = None,
    length_max: int | None = None,
) -> pd.DataFrame:
    """Query MHC MS evidence from a verified Hitlist 2.x package.

    Delegates verification, gene-mapping pushdown, and native Parquet reads
    directly to :func:`hitlist.observations.load_observations` (and
    :func:`hitlist.observations.load_binding` /
    :func:`hitlist.observations.load_other_assays` when requested) using
    Hitlist 2.49+'s unified ``package=`` parameter (#1013).
    """
    from hitlist.observations import load_binding, load_observations, load_other_assays

    resolved = Path(package_path).expanduser().resolve()
    provenance = evidence_store_provenance(resolved)

    load_kwargs: dict = {
        "mhc_class": mhc_class,
        "species": mhc_species,
        "gene_name": gene_name,
        "length_min": length_min,
        "length_max": length_max,
        "exclude_non_peptide_ligand": exclude_non_peptide_ligand,
        "columns": columns,
        "package": resolved,
    }
    if peptides is not None:
        peptide_list = sorted({str(p) for p in peptides})
        if not peptide_list:
            empty = pd.DataFrame(columns=columns or [])
            empty.attrs.update(provenance)
            return empty
        load_kwargs["peptide"] = peptide_list

    parts: list[pd.DataFrame] = []
    ms_df = load_observations(**load_kwargs)
    if not ms_df.empty:
        ms_df = ms_df.copy()
        if columns is None or "evidence_type" in columns:
            ms_df["evidence_type"] = "mhc_positive_ms"
        if columns is None or "evidence_kind" in columns:
            ms_df["evidence_kind"] = "ms"
        parts.append(ms_df)

    native_dir = resolved / "native"
    if include_binding and (native_dir / "binding.parquet").exists():
        bind_df = load_binding(**load_kwargs)
        if not bind_df.empty:
            bind_df = bind_df.copy()
            if columns is None or "evidence_type" in columns:
                bind_df["evidence_type"] = "mhc_binding"
            if columns is None or "evidence_kind" in columns:
                bind_df["evidence_kind"] = "binding"
            parts.append(bind_df)

    if include_other and (native_dir / "other_assays.parquet").exists():
        other_df = load_other_assays(**load_kwargs)
        if not other_df.empty:
            other_df = other_df.copy()
            if columns is None or "evidence_type" in columns:
                other_df["evidence_type"] = "mhc_other"
            if columns is None or "evidence_kind" in columns:
                other_df["evidence_kind"] = "other"
            parts.append(other_df)

    if not parts:
        empty = pd.DataFrame(columns=columns or [])
        empty.attrs.update(provenance)
        return empty

    df = pd.concat(parts, ignore_index=True) if len(parts) > 1 else parts[0].reset_index(drop=True)

    if drop_binding_assays and not include_binding and "is_binding_assay" in df.columns:
        df = df[~df["is_binding_assay"].fillna(False).astype(bool)].reset_index(drop=True)

    if (
        gene_name is not None
        and not df.empty
        and "gene_names" not in df.columns
        and (columns is None or "gene_names" in columns)
        and (native_dir / "peptide_mappings.parquet").exists()
    ):
        from hitlist.dataset import dataset_snapshot
        from hitlist.mappings import annotate_observations_with_genes, load_peptide_mappings

        with dataset_snapshot(directory=native_dir):
            mappings = load_peptide_mappings(
                peptide=df["peptide"].dropna().astype(str).unique().tolist(),
                columns=["peptide", "gene_name", "gene_id", "protein_id"],
            )
        df = annotate_observations_with_genes(df, mappings)

    if columns is not None:
        available = [c for c in columns if c in df.columns]
        df = df[available]

    df.attrs.update(provenance)
    return df.reset_index(drop=True)
