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

Delegates tiering, MHC token parsing, positive-MS admission, predicted-restriction
and cohort-pool gating, canonical organ classification, CEDAR mutation claims,
species axes, antigen-expression provenance, and observation-level arm
perturbation/control/profiling propagation directly to Hitlist >=2.155.0's
:func:`hitlist.aggregate.attribute_peptides` and
:func:`hitlist.aggregate.summarize_peptide_attribution`
(pirl-unc/hitlist#1015, #1016, #1019, #1031, #1062, #1064, #1294, #1570, #1605),
adding Tsarina's multi-axis :class:`tsarina.species.SpeciesContext` provenance,
``condition_scope`` gating, and backward-compatible summary column aliases.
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

from .ms_conditions import (
    ENGINEERED_ANTIGEN_EXPRESSION_MODES,
    VALID_CONDITION_SCOPES,
    annotate_condition_flags,
    filter_ms_conditions,
    is_perturbed_intervention,
    validate_condition_scope,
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
    "VALID_CONDITION_SCOPES",
    "VALID_EVIDENCE_SCOPES",
    "attribute_ms_evidence",
    "parse_mhc_token",
    "summarize_ms_attribution",
]


def _ensure_species_column(
    out: pd.DataFrame,
    col: str,
    default: str,
    *,
    source_col: str | None = None,
) -> None:
    if col in out.columns:
        series = out[col].fillna("").astype(str).str.strip()
        out[col] = series.where(series != "", default)
        return
    if source_col and source_col in out.columns:
        series = out[source_col].fillna("").astype(str).str.strip()
        out[col] = series.where(series != "", default)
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
    condition_scope: str = "all",
    evidence_loaded: bool = True,
    dataset_version: str | None = None,
) -> pd.DataFrame:
    """Attribute positive MS observations to candidate targets with explicit MHC tiers (#216).

    Applies Tsarina's *condition_scope* gating via
    :func:`tsarina.ms_conditions.filter_ms_conditions`, then delegates exact-peptide
    matching, positive-MS admission, MHC tiering, predicted-restriction and
    cohort-pool gating, organ/vital-organ tagging, CEDAR mutation claims,
    antigen-expression provenance, and arm-condition propagation natively to
    :func:`hitlist.aggregate.attribute_peptides` (Hitlist >=2.155.0).
    """
    norm_condition_scope = validate_condition_scope(condition_scope)
    ctx = species_context or resolve_species_context(
        host_species,
        antigen_source_species=antigen_source_species,
        mhc_species=mhc_species,
    )

    # Tsarina treats observations=None as unloaded evidence rather than
    # implicitly hitting ~/.hitlist on disk.
    effective_loaded = bool(evidence_loaded and observations is not None)
    conditioned_obs = observations
    perturbed_pmids: frozenset[str] = frozenset()
    if observations is not None and not observations.empty:
        conditioned_obs = filter_ms_conditions(
            observations,
            condition_scope=norm_condition_scope,
            exclude_unprofiled=True,
        )
        if (
            not conditioned_obs.empty
            and "study_has_perturbed_arms" in conditioned_obs.columns
            and "pmid" in conditioned_obs.columns
        ):
            pert_mask = conditioned_obs["study_has_perturbed_arms"].fillna(False).astype(bool)
            perturbed_pmids = frozenset(
                p
                for p in conditioned_obs.loc[pert_mask, "pmid"]
                .astype("string")
                .fillna("")
                .str.strip()
                if p
            )

    out = attribute_peptides(
        candidates,
        conditioned_obs,
        requested_alleles=requested_alleles,
        predicted_assignments=predicted_assignments,
        evidence_scope=evidence_scope,
        evidence_loaded=effective_loaded,
        mhc_class=None,
        mhc_species=ctx.mhc_species,
        summarize=False,
        dataset_version=dataset_version,
    )

    out = annotate_condition_flags(out, perturbed_pmids=perturbed_pmids)
    _ensure_species_column(out, "host_species", ctx.host_species, source_col="host_organism")
    _ensure_species_column(
        out,
        "antigen_source_species",
        ctx.antigen_source_species or ctx.host_species,
        source_col="source_species",
    )
    _ensure_species_column(out, "mhc_species", ctx.mhc_species or ctx.host_species)

    out.attrs["species_context"] = ctx.to_provenance()
    out.attrs["condition_scope"] = norm_condition_scope
    return out


def _join_unique_tokens(series: pd.Series) -> str:
    tokens = {tok.strip() for val in series.dropna() for tok in str(val).split(";") if tok.strip()}
    return ";".join(sorted(tokens))


def summarize_ms_attribution(
    attributed: pd.DataFrame,
    *,
    group_cols: tuple[str, ...] = ("peptide",),
) -> pd.DataFrame:
    """Summarize observation-level attributed MS evidence to one row per target key (#216).

    Delegates directly to :func:`hitlist.aggregate.summarize_peptide_attribution`
    (which summarizes organ safety, CEDAR mutation claims, predicted-restriction
    provenance, activated-APC / tumor-adjacent flags, antigen-expression counts,
    and arm perturbation/control counts natively in Hitlist >=2.155.0) and adds
    Tsarina's backward-compatible summary aliases and derived flags.
    """
    summary = summarize_peptide_attribution(attributed, group_cols=group_cols)

    summary["ms_restriction_evidence"] = (
        summary["restriction_evidence_values"].fillna("").astype(str)
        if "restriction_evidence_values" in summary.columns
        else (pd.Series(dtype=str) if summary.empty else "")
    )
    summary["ms_hit_count"] = summary["n_ms_observations"].astype(int)
    summary["ms_exact_mhc_hits"] = summary["n_exact_mhc_observations"].astype(int)
    summary["ms_donor_set_hits"] = summary["n_donor_set_observations"].astype(int)
    summary["ms_any_mhc_hits"] = summary["n_ms_observations"].astype(int)
    summary["ms_allele_count"] = summary["n_alleles"].astype(int)
    summary["ms_intervention_types"] = summary["intervention_types"].fillna("").astype(str)

    if summary.empty:
        summary["n_perturbed_arm_observations"] = pd.Series(dtype=int)
        summary["has_perturbed_arm_evidence"] = pd.Series(dtype=bool)
        summary["ms_antigen_expression_modes"] = pd.Series(dtype=str)
        summary["has_only_perturbed_or_engineered_ms"] = pd.Series(dtype=bool)
        summary.attrs.update(attributed.attrs)
        return summary

    matched = (
        attributed[attributed["ms_evidence_status"] == "matched"]
        if (not attributed.empty and "ms_evidence_status" in attributed.columns)
        else attributed
    )
    if not matched.empty and all(col in matched.columns for col in group_cols):
        work = matched[list(group_cols)].copy()
        work["_expr_tok"] = (
            matched["antigen_expression_mode"].astype("string").fillna("").str.strip().str.lower()
            if "antigen_expression_mode" in matched.columns
            else pd.Series("", index=matched.index, dtype="string")
        )
        if "is_perturbed_arm" in matched.columns:
            is_pert = matched["is_perturbed_arm"].fillna(False).astype(bool)
        else:
            it_col = (
                matched["intervention_type"].astype("string").fillna("").tolist()
                if "intervention_type" in matched.columns
                else [""] * len(matched)
            )
            its_col = (
                matched["intervention_types"].astype("string").fillna("").tolist()
                if "intervention_types" in matched.columns
                else [""] * len(matched)
            )
            is_pert = pd.Series(
                [is_perturbed_intervention(str(it), str(its)) for it, its in zip(it_col, its_col)],
                index=matched.index,
                dtype=bool,
            )
        is_eng = (
            matched["is_engineered_antigen"].fillna(False).astype(bool)
            if "is_engineered_antigen" in matched.columns
            else work["_expr_tok"].isin(ENGINEERED_ANTIGEN_EXPRESSION_MODES)
        )
        work["_is_pert"] = is_pert
        work["_pert_or_eng"] = is_pert | is_eng
        grouped = (
            work.groupby(list(group_cols), dropna=False, sort=False)
            .agg(
                _ms_expr=("_expr_tok", _join_unique_tokens),
                _n_pert=("_is_pert", "sum"),
                _all_pert_or_eng=("_pert_or_eng", "all"),
            )
            .reset_index()
        )
        merged = summary[list(group_cols)].merge(grouped, on=list(group_cols), how="left")
        has_obs = summary["n_ms_observations"].astype(int) > 0
        all_pe = merged["_all_pert_or_eng"].where(merged["_all_pert_or_eng"].notna(), False)
        # Count from Tsarina's is_perturbed_arm so all-perturbed shared_multi_arm rows
        # (e.g. intervention_type="", intervention_types="cytokine;maturation") are
        # counted accurately while pirl-unc/hitlist#1611 is open.
        n_pert_arm = merged["_n_pert"].fillna(0).astype(int)
        summary["n_perturbed_arm_observations"] = n_pert_arm.to_numpy()
        summary["has_perturbed_arm_evidence"] = (n_pert_arm > 0).to_numpy()
        summary["ms_antigen_expression_modes"] = merged["_ms_expr"].fillna("").astype(str)
        summary["has_only_perturbed_or_engineered_ms"] = (has_obs & all_pe.astype(bool)).to_numpy()
    else:
        n_pert_fallback = summary["n_perturbed_observations"].astype(int)
        summary["n_perturbed_arm_observations"] = n_pert_fallback
        summary["has_perturbed_arm_evidence"] = n_pert_fallback > 0
        summary["ms_antigen_expression_modes"] = ""
        summary["has_only_perturbed_or_engineered_ms"] = False

    summary.attrs.update(attributed.attrs)
    return summary
