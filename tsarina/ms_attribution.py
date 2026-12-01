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

"""Reusable restriction-aware MS evidence attribution across target families (#216).

Delegates tiering, MHC token parsing, positive-MS admission, canonical organ
classification, and antigen-expression provenance directly to Hitlist 2.49+'s
:func:`hitlist.aggregate.attribute_peptides` and
:func:`hitlist.aggregate.summarize_peptide_attribution` (pirl-unc/hitlist#1015,
#1016, #1019), adding Tsarina's multi-axis :class:`tsarina.species.SpeciesContext`
provenance and backward-compatible summary column aliases.
"""

from __future__ import annotations

from collections.abc import Iterable

import pandas as pd
from hitlist.aggregate import (
    ANY_MHC_PEPTIDE,
    ATTRIBUTION_TIER_ORDER,
    CLASS_OR_SEROTYPE_ONLY,
    DONOR_SET_AMBIGUOUS,
    EVIDENCE_UNAVAILABLE,
    EXACT_REQUESTED_MHC,
    NO_MS_MATCH,
    PREDICTED_RESTRICTION,
    VALID_EVIDENCE_SCOPES,
    attribute_peptides,
    parse_mhc_token,
    summarize_peptide_attribution,
)

from .species import SpeciesContext, resolve_species_context

__all__ = [
    "ANY_MHC_PEPTIDE",
    "ATTRIBUTION_TIER_ORDER",
    "CLASS_OR_SEROTYPE_ONLY",
    "DONOR_SET_AMBIGUOUS",
    "EVIDENCE_UNAVAILABLE",
    "EXACT_REQUESTED_MHC",
    "NO_MS_MATCH",
    "PREDICTED_RESTRICTION",
    "VALID_EVIDENCE_SCOPES",
    "attribute_ms_evidence",
    "parse_mhc_token",
    "summarize_ms_attribution",
]


def _fill_species_column(
    out: pd.DataFrame,
    observations: pd.DataFrame | None,
    col: str,
    default: str,
) -> None:
    if col in out.columns:
        series = out[col].fillna("").astype(str).str.strip()
        out[col] = series.where(series != "", default)
        return
    if observations is not None and not observations.empty and col in observations.columns:
        # Preserve observation-level species values when supplied by callers.
        obs_by_pep: dict[str, str] = {}
        if "peptide" in observations.columns:
            for pep, val in zip(observations["peptide"], observations[col]):
                p = str(pep or "").strip()
                v = str(val or "").strip()
                if p and v and p not in obs_by_pep:
                    obs_by_pep[p] = v
        if obs_by_pep and "peptide" in out.columns:
            matched = out["ms_evidence_status"].eq("matched")
            mapped = out["peptide"].astype(str).map(obs_by_pep).fillna(default)
            out[col] = mapped.where(matched, default)
            return
    out[col] = default


def attribute_ms_evidence(
    candidates: pd.DataFrame | Iterable[str],
    observations: pd.DataFrame | None = None,
    *,
    requested_alleles: Iterable[str] | None = None,
    predicted_assignments: pd.DataFrame | None = None,
    species_context: SpeciesContext | None = None,
    host_species: str = "human",
    mhc_species: str | None = None,
    antigen_source_species: str | None = None,
    evidence_scope: str = "all",
    evidence_loaded: bool = True,
    dataset_version: str | None = None,
) -> pd.DataFrame:
    """Attribute positive MS observations to candidate targets with explicit MHC tiers (#216).

    Delegates core exact-peptide matching, positive-MS admission, MHC tiering,
    organ/vital-organ tagging, and antigen-expression provenance to
    :func:`hitlist.aggregate.attribute_peptides` while preserving Tsarina's
    :class:`~tsarina.species.SpeciesContext` columns and ``df.attrs`` contract.
    """
    ctx = species_context or resolve_species_context(
        host_species,
        antigen_source_species=antigen_source_species,
        mhc_species=mhc_species,
    )

    # Tsarina treats observations=None as unloaded evidence rather than
    # implicitly hitting ~/.hitlist on disk.
    effective_loaded = bool(evidence_loaded and observations is not None)
    out = attribute_peptides(
        candidates,
        observations,
        requested_alleles=requested_alleles,
        predicted_assignments=predicted_assignments,
        evidence_scope=evidence_scope,
        evidence_loaded=effective_loaded,
        mhc_class=None,
        mhc_species=ctx.mhc_species,
        summarize=False,
        dataset_version=dataset_version,
    )

    _fill_species_column(out, observations, "host_species", ctx.host_species)
    _fill_species_column(out, observations, "antigen_source_species", ctx.antigen_source_species)
    _fill_species_column(out, observations, "mhc_species", ctx.mhc_species)

    out.attrs["species_context"] = ctx.to_provenance()
    return out


def summarize_ms_attribution(
    attributed: pd.DataFrame,
    *,
    group_cols: tuple[str, ...] = ("peptide",),
) -> pd.DataFrame:
    """Summarize observation-level attributed MS evidence to one row per target key (#216).

    Delegates to :func:`hitlist.aggregate.summarize_peptide_attribution` and
    retains Tsarina's legacy column names (``ms_hit_count``,
    ``ms_exact_mhc_hits``, ``ms_donor_set_hits``, ``ms_any_mhc_hits``,
    ``ms_allele_count``) alongside Hitlist 2.49+'s unit-suffixed observation,
    endogenous/engineered antigen, monoallelic, and vital-organ columns.
    """
    frame = attributed
    if not frame.empty and (
        "is_vital_organ" not in frame.columns or "canonical_organ" not in frame.columns
    ):
        frame = frame.copy()
        if "is_vital_organ" not in frame.columns:
            frame["is_vital_organ"] = False
        if "canonical_organ" not in frame.columns:
            frame["canonical_organ"] = "unspecified"

    summary = summarize_peptide_attribution(frame, group_cols=group_cols)

    # Preserve Tsarina's historical column names alongside Hitlist 2.49's
    # unit-suffixed observation counts.
    summary["ms_hit_count"] = summary["n_ms_observations"].astype(int)
    summary["ms_exact_mhc_hits"] = summary["n_exact_mhc_observations"].astype(int)
    summary["ms_donor_set_hits"] = summary["n_donor_set_observations"].astype(int)
    summary["ms_any_mhc_hits"] = summary["n_ms_observations"].astype(int)
    summary["ms_allele_count"] = summary["n_alleles"].astype(int)
    summary.attrs.update(attributed.attrs)
    return summary
