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

"""Unified observations-index management, layered over hitlist.

The hitlist observations parquet is the canonical indexed MS evidence table.
First-time build takes a few minutes; afterwards queries are sub-second.
This module centralizes the "check-and-build" policy so every query path in
tsarina hits the same cache and emits the same progress message when a build
is actually triggered.

Freshness is delegated to hitlist, which fingerprints its own curation inputs
and artifact contracts.  tsarina keeps no parallel notion of what a current
index looks like.
"""

from __future__ import annotations

import io
import sys
from contextlib import redirect_stdout
from pathlib import Path

import pandas as pd


def _artifact_state(path: Path) -> tuple[int, int] | None:
    """Size and nanosecond mtime of an artifact, or ``None`` when absent."""
    try:
        stat = path.stat()
    except OSError:
        return None
    return (stat.st_size, stat.st_mtime_ns)


def _artifact_states() -> tuple[tuple[int, int] | None, ...]:
    from hitlist.mappings import mappings_path
    from hitlist.observations import observations_path

    return tuple(_artifact_state(p) for p in (observations_path(), mappings_path()))


def _sources_registered() -> bool:
    """Whether hitlist can validate its artifacts against the raw exports.

    ``build_mhc_bundle`` raises when no IEDB/CEDAR export is registered, so
    an index copied in without its sources can only be taken as it is found.
    """
    from .datasources import resolve_dataset_paths

    iedb_path, cedar_path = resolve_dataset_paths(require_iedb=False)
    return iedb_path is not None or cedar_path is not None


def ensure_index_built(
    force: bool = False, verbose: bool = True, report_current: bool = False
) -> Path:
    """Ensure the hitlist observations parquet and its mappings sidecar are current.

    Whether an artifact is stale is hitlist's judgement, not tsarina's:
    ``build_mhc_bundle`` compares the stored observations artifact version
    against the fingerprints of the curation YAMLs (hitlist#429) and validates
    the mapping contract for the sidecar (hitlist#404), rebuilding either one
    that no longer matches.  Existence alone is not freshness — gating on it is
    how a legacy artifact keeps answering queries with retired curation.

    hitlist reports on stdout, which for ``tsarina hits`` carries the data, so
    its output goes to stderr instead: streamed while a known build runs, and
    otherwise captured and replayed only if an artifact actually changed.

    Parameters
    ----------
    force
        Rebuild even when both artifacts are current.
    verbose
        Report on stderr when a build is actually performed.  Silent when the
        cached artifacts are reused unchanged.
    report_current
        Also replay hitlist's summary when nothing needed rebuilding.  For
        ``tsarina build mhc-bundle``, where describing the index is the point
        of the command.

    Returns
    -------
    Path
        Observations parquet in the active Hitlist generation.
    """
    from hitlist import build_mhc_bundle
    from hitlist.observations import is_built, observations_path

    building = force or not is_built()
    if not building and not _sources_registered():
        return observations_path()

    if building:
        if verbose:
            print(
                "Building hitlist observations index (cached afterwards)...",
                file=sys.stderr,
            )
        with redirect_stdout(sys.stderr):
            build_mhc_bundle(force=force)
        return observations_path()

    before = _artifact_states()
    report = io.StringIO()
    with redirect_stdout(report):
        build_mhc_bundle(force=False)
    rebuilt = _artifact_states() != before
    if verbose and (rebuilt or report_current):
        if rebuilt:
            print(
                "hitlist artifacts were stale (curation or artifact version "
                "changed) and have been rebuilt:",
                file=sys.stderr,
            )
        print(report.getvalue().rstrip(), file=sys.stderr)
    # Even a mappings-only refresh can publish a new generation after the
    # builder resolved the observations path.
    return observations_path()


def load_ms_evidence(
    peptides: set[str] | list[str] | None = None,
    mhc_class: str | None = "I",
    mhc_species: str | None = "Homo sapiens",
    gene_name: str | list[str] | None = None,
    columns: list[str] | None = None,
    auto_build: bool = True,
    drop_binding_assays: bool = True,
    include_binding: bool = False,
    evidence_package: str | Path | None = None,
) -> pd.DataFrame:
    """Load MS evidence rows from a Hitlist 2.x ``EvidenceStore`` or observations index.

    When *evidence_package* (or ``TSARINA_EVIDENCE_PACKAGE`` /
    ``HITLIST_EVIDENCE_PACKAGE``) is configured, reads from the verified
    Hitlist 2.x package via :func:`tsarina.evidence_store.load_evidence_store_ms_hits`.
    Otherwise checks the Hitlist observations parquet (building if needed)
    and runs a pushdown-filtered parquet read for ``mhc_class``,
    ``mhc_species``, ``gene_name``, and the peptide set.

    Parameters
    ----------
    peptides
        Peptide sequences to keep.  If None, the species+class filtered slice
        is returned unfiltered by peptide (profile mode).
    mhc_class
        ``"I"``, ``"II"``, or None.  Default ``"I"``.
    mhc_species
        Species filter (default ``"Homo sapiens"``; None disables).
    gene_name
        Filter to rows whose peptide maps to this gene (or list of genes).
        Resolved through hitlist's ``peptide_mappings`` sidecar, which is
        built alongside the observations index.
    columns
        Project the parquet read to these columns.
    auto_build
        If True (default), check freshness before the read. Peptide-only
        queries need no mappings when Hitlist confirms current observations.
    drop_binding_assays
        If True (default), drop rows flagged as binding-assay data.
    include_binding
        Also read the separate binding partition with identical pushdown
        filters. Use with ``drop_binding_assays=False`` and an explicit
        assay-method/result gate to recover legacy misclassified MS rows.
    evidence_package
        Optional path to a verified Hitlist 2.x ``EvidenceStore`` package
        directory. Overrides the observations parquet index when supplied (or
        when ``TSARINA_EVIDENCE_PACKAGE`` / ``HITLIST_EVIDENCE_PACKAGE`` is
        set).

    Returns
    -------
    pd.DataFrame
    """
    from .evidence_store import load_evidence_store_ms_hits, resolve_evidence_package

    resolved_package = resolve_evidence_package(evidence_package)
    if resolved_package is not None:
        return load_evidence_store_ms_hits(
            resolved_package,
            peptides=peptides,
            mhc_class=mhc_class,
            mhc_species=mhc_species,
            gene_name=gene_name,
            columns=columns,
            drop_binding_assays=drop_binding_assays,
            include_binding=include_binding,
        )

    from hitlist import load_mhc_binding, load_mhc_elution, mhc_bundle_is_current

    if auto_build:
        # Panel batches use native observation columns. Rebuilding an unrelated
        # mappings sidecar (e.g. for unavailable proteomes) can take minutes per
        # batch. Gene filters and explicit projections can require that sidecar.
        peptide_only = peptides is not None and gene_name is None and columns is None
        if not peptide_only or mhc_bundle_is_current() is not True:
            ensure_index_built()

    load_kwargs: dict = {
        "mhc_class": mhc_class,
        "species": mhc_species,
        "gene_name": gene_name,
        "columns": columns,
    }
    if peptides is not None:
        load_kwargs["peptide"] = (
            sorted(peptides) if isinstance(peptides, (set, frozenset)) else list(peptides)
        )

    df = load_mhc_elution(**load_kwargs)
    if include_binding:
        df = pd.concat([df, load_mhc_binding(**load_kwargs)], ignore_index=True)

    if drop_binding_assays and "is_binding_assay" in df.columns:
        df = df[~df["is_binding_assay"]]

    return df.reset_index(drop=True)
