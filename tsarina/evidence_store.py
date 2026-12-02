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

Delegates manifest verification, provenance inspection, gene attachment, and
modality-filtered native Parquet reads directly to Hitlist 2.66+'s public
``verify_package()``, ``clear_package_cache()``, ``load_mhc_elution()``, and
``load_all_evidence(..., modalities=..., attach_genes=...)`` APIs
(pirl-unc/hitlist#1013, #1030, #1035).
"""

from __future__ import annotations

import json
import os
from functools import lru_cache
from pathlib import Path
from types import SimpleNamespace
from typing import TYPE_CHECKING

import pandas as pd

if TYPE_CHECKING:
    from hitlist.evidence_store import EvidenceStore

#: Environment variables that configure a default verified Hitlist 2.x package.
EVIDENCE_PACKAGE_ENV_VARS: tuple[str, ...] = (
    "TSARINA_EVIDENCE_PACKAGE",
    "HITLIST_EVIDENCE_PACKAGE",
)

_EVIDENCE_TYPE_BY_KIND: dict[str, str] = {
    "ms": "mhc_positive_ms",
    "binding": "mhc_binding",
    "other": "mhc_other",
}


def resolve_evidence_package(package_path: str | Path | None = None) -> Path | None:
    """Resolve an explicit or environment-configured Hitlist 2.x package path."""
    if package_path is not None:
        return Path(package_path)
    for var in EVIDENCE_PACKAGE_ENV_VARS:
        value = os.environ.get(var, "").strip()
        if value:
            return Path(value)
    return None


@lru_cache(maxsize=4)
def _open_verified_store(path_str: str, mtime_ns: int, size: int):
    from hitlist import verify_package
    from hitlist.evidence_store import EvidenceStore

    directory = Path(path_str)
    envelope = json.loads((directory / "manifest.json").read_text())
    if envelope.get("schema_version") in (1, 2) and (
        "native_field_disposition" in envelope or "cohort_manifest_sha256" in envelope
    ):
        meta = verify_package(directory)
        modality_rows = dict(meta.get("modality_rows") or {})
        return SimpleNamespace(
            directory=directory,
            manifest=envelope,
            modality_rows=modality_rows,
            bindings={
                ev_type: modality_rows[kind]
                for kind, ev_type in _EVIDENCE_TYPE_BY_KIND.items()
                if kind in modality_rows
            },
        )
    return EvidenceStore.open(path_str)


def clear_evidence_store_cache() -> None:
    """Clear verified package caches in Tsarina and Hitlist (primarily for tests)."""
    from hitlist.observations import clear_package_cache

    _open_verified_store.cache_clear()
    clear_package_cache()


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

    resolved = Path(package_path).expanduser().resolve()
    meta = hitlist.verify_package(resolved)
    modality_rows = dict(meta.get("modality_rows") or {})
    info: dict = {
        "evidence_backend": "hitlist_evidence_store",
        "evidence_package_path": str(meta["evidence_package_path"]),
        "evidence_package_manifest_sha256": str(meta["evidence_package_manifest_sha256"]),
        "evidence_package_schema_version": meta.get("evidence_package_schema_version"),
        "evidence_package_catalog_schema_version": meta.get(
            "evidence_package_catalog_schema_version"
        ),
        "evidence_package_hitlist_version": meta.get("hitlist_version"),
        "hitlist_version": hitlist.__version__,
        "mhcgnomes_version": mhcgnomes.__version__,
    }
    if "ms" in modality_rows:
        info["mhc_positive_ms_rows"] = int(modality_rows["ms"])
    if "binding" in modality_rows:
        info["mhc_binding_rows"] = int(modality_rows["binding"])
    if "other" in modality_rows:
        info["mhc_other_rows"] = int(modality_rows["other"])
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

    Delegates verification, gene attachment, modality selection, and native
    Parquet reads directly to :func:`hitlist.load_mhc_elution` /
    :func:`hitlist.load_all_evidence` using Hitlist 2.66+'s ``package=``,
    ``modalities=``, and ``attach_genes=`` parameters (#1013, #1030, #1035).
    """
    from hitlist import load_all_evidence, load_mhc_elution

    resolved = Path(package_path).expanduser().resolve()
    provenance = evidence_store_provenance(resolved)

    attach_genes = bool(gene_name is not None and (columns is None or "gene_names" in columns))
    load_kwargs: dict = {
        "mhc_class": mhc_class,
        "species": mhc_species,
        "gene_name": gene_name,
        "length_min": length_min,
        "length_max": length_max,
        "exclude_non_peptide_ligand": exclude_non_peptide_ligand,
        "columns": columns,
        "attach_genes": attach_genes,
        "package": resolved,
    }
    if peptides is not None:
        peptide_list = sorted({str(p) for p in peptides})
        if not peptide_list:
            empty = pd.DataFrame(columns=columns or [])
            empty.attrs.update(provenance)
            return empty
        load_kwargs["peptide"] = peptide_list

    if include_binding or include_other:
        modalities: list[str] = ["mhc_elution"]
        if include_binding:
            modalities.append("mhc_binding")
        if include_other:
            modalities.append("other_mhc")
        df = load_all_evidence(**load_kwargs, modalities=tuple(modalities))
    else:
        df = load_mhc_elution(**load_kwargs)
        if not df.empty and (columns is None or "evidence_kind" in columns):
            df = df.copy()
            df["evidence_kind"] = "ms"

    if df.empty:
        empty = pd.DataFrame(columns=columns or [])
        empty.attrs.update(provenance)
        return empty

    if "evidence_kind" in df.columns and (columns is None or "evidence_type" in columns):
        df = df.copy()
        df["evidence_type"] = (
            df["evidence_kind"].map(_EVIDENCE_TYPE_BY_KIND).fillna(df["evidence_kind"])
        )

    if drop_binding_assays and not include_binding and "is_binding_assay" in df.columns:
        df = df[~df["is_binding_assay"].fillna(False).astype(bool)].reset_index(drop=True)

    if columns is not None:
        available = [c for c in columns if c in df.columns]
        df = df[available]

    df.attrs.update(provenance)
    return df.reset_index(drop=True)
