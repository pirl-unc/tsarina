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
classification, CEDAR mutation claims, species axes, and antigen-expression
provenance directly to Hitlist's :func:`hitlist.aggregate.attribute_peptides`
and :func:`hitlist.aggregate.summarize_peptide_attribution`
(pirl-unc/hitlist#1015, #1016, #1019, #1031), adding Tsarina's multi-axis
:class:`tsarina.species.SpeciesContext` provenance, upstream predicted-restriction
and cohort-pool gating (pirl-unc/hitlist#1062, #1064), Hitlist 2.150.0 arm-level
perturbation/profiling enrichment and gating (pirl-unc/hitlist#1294, #1570), and
backward-compatible summary column aliases.
"""

from __future__ import annotations

from collections.abc import Iterable, Mapping
from typing import Any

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
    VALID_CONDITION_SCOPES,
    filter_ms_conditions,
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


def _clean_key_str(value: object) -> str:
    if value is None or pd.isna(value):
        return ""
    text = str(value).strip()
    if text.endswith(".0") and text[:-2].isdigit():
        text = text[:-2]
    return text


def _as_bool(value: object) -> bool:
    if isinstance(value, bool):
        return value
    if value is None or pd.isna(value):
        return False
    return str(value).strip().lower() in {"true", "1", "1.0", "yes"}


def _prepare_observations_for_attribution(
    observations: pd.DataFrame | None,
    *,
    condition_scope: str = "all",
) -> tuple[pd.DataFrame | None, pd.DataFrame | None]:
    """Enrich conditions, apply condition gating, and sanitize restrictions before attribution.

    - Enriches observations with Hitlist 2.150.0 arm-level perturbation,
      control-role, profiling, and antigen-expression provenance
      (:func:`tsarina.ms_conditions.filter_ms_conditions`, pirl-unc/hitlist#1294,
      #1570), always dropping explicitly unprofiled arms (``arm_profiled == "false"``)
      and applying *condition_scope*.
    - Until pirl-unc/hitlist#1062 lands natively in ``hitlist.aggregate``, ensures:
      ``is_predicted_restriction=True`` rows are never promoted to
      ``exact_requested_mhc``, and ``pooled_or_over_diploid`` cohort-pool
      ``mhc_allele_set`` values do not enter single-donor ``donor_set_ambiguous``.

    Returns ``(prepared_observations, provenance_lookup)`` where
    *provenance_lookup* carries per-observation restriction, condition, and
    source-flag provenance for re-attachment onto the attributed frame if
    Hitlist did not propagate them natively.
    """
    scope = validate_condition_scope(condition_scope)
    if observations is None or observations.empty:
        return observations, None

    from .spanning import (
        _NON_SAMPLE_GENOTYPE_COMPLETENESS,
        _is_predicted_restriction_row,
        _row_allele_set_completeness,
        _row_restriction_evidence,
        _row_restriction_evidence_code,
    )

    conditioned = filter_ms_conditions(
        observations,
        condition_scope=scope,
        exclude_unprofiled=True,
    )
    if conditioned.empty:
        return conditioned, None

    has_pred_cols = bool(
        {
            "is_predicted_restriction",
            "restriction_evidence",
            "mhc_restriction_evidence_code",
            "restriction_evidence_code",
        }
        & set(conditioned.columns)
    )
    has_comp_cols = bool(
        {"mhc_allele_set_completeness", "mhc_bag_completeness"} & set(conditioned.columns)
    )

    sanitized = conditioned.copy()
    prov_rows: list[dict[str, object]] = []
    modified = False

    for idx, row in zip(conditioned.index, conditioned.to_dict(orient="records")):
        is_pred = _is_predicted_restriction_row(row) if has_pred_cols else False
        ev_source = _row_restriction_evidence(row) if has_pred_cols else ""
        ev_code = _row_restriction_evidence_code(row) if has_pred_cols else ""
        comp = _row_allele_set_completeness(row) if has_comp_cols else ""
        is_pool = comp in _NON_SAMPLE_GENOTYPE_COMPLETENESS

        if is_pool and "mhc_allele_set" in sanitized.columns:
            sanitized.at[idx, "mhc_allele_set"] = ""
            modified = True

        effective_restriction = _clean_key_str(row.get("mhc_restriction"))
        if is_pred and "mhc_restriction" in sanitized.columns:
            mhc_cls = str(row.get("mhc_class", "") or "").strip().upper()
            class_label = "HLA class II" if mhc_cls == "II" else "HLA class I"
            sanitized.at[idx, "mhc_restriction"] = class_label
            effective_restriction = class_label
            modified = True

        prov_rows.append(
            {
                "peptide": _clean_key_str(row.get("peptide")).upper(),
                "pmid": _clean_key_str(row.get("pmid")),
                "assay_iri": _clean_key_str(row.get("assay_iri")),
                "provenance_id": _clean_key_str(row.get("provenance_id")),
                "source_tissue": _clean_key_str(row.get("source_tissue")),
                "mhc_restriction_raw": effective_restriction,
                "antigen_expression_mode": _clean_key_str(row.get("antigen_expression_mode")),
                "restriction_evidence": ev_source,
                "is_predicted_restriction": bool(is_pred),
                "mhc_restriction_evidence_code": ev_code,
                "arm_id": _clean_key_str(row.get("arm_id")),
                "arm_condition_linkage": _clean_key_str(row.get("arm_condition_linkage")),
                "intervention_type": _clean_key_str(row.get("intervention_type")),
                "intervention_types": _clean_key_str(row.get("intervention_types")),
                "is_multi_factor": (
                    pd.NA
                    if row.get("is_multi_factor") is None or pd.isna(row.get("is_multi_factor"))
                    else bool(row.get("is_multi_factor"))
                ),
                "is_control_arm": (
                    pd.NA
                    if row.get("is_control_arm") is None or pd.isna(row.get("is_control_arm"))
                    else bool(row.get("is_control_arm"))
                ),
                "control_role": _clean_key_str(row.get("control_role")),
                "condition_status": _clean_key_str(row.get("condition_status")),
                "arm_profiled": _clean_key_str(row.get("arm_profiled")),
                "study_has_perturbed_arms": _as_bool(row.get("study_has_perturbed_arms")),
                "is_engineered_antigen": _as_bool(row.get("is_engineered_antigen")),
                "is_perturbed_arm": _as_bool(row.get("is_perturbed_arm")),
                "is_unperturbed_control_arm": _as_bool(row.get("is_unperturbed_control_arm")),
                "is_unprofiled_arm": _as_bool(row.get("is_unprofiled_arm")),
                "src_activated_apc": _as_bool(row.get("src_activated_apc")),
                "src_adjacent_to_tumor": _as_bool(row.get("src_adjacent_to_tumor")),
            }
        )

    prov_df = pd.DataFrame(prov_rows) if prov_rows else None
    return (sanitized if modified else conditioned), prov_df


_PROV_STR_COLS: tuple[str, ...] = (
    "restriction_evidence",
    "mhc_restriction_evidence_code",
    "arm_id",
    "arm_condition_linkage",
    "intervention_type",
    "intervention_types",
    "control_role",
    "condition_status",
    "arm_profiled",
)
_PROV_NULLABLE_BOOL_COLS: tuple[str, ...] = (
    "is_multi_factor",
    "is_control_arm",
)
_PROV_BOOL_COLS: tuple[str, ...] = (
    "is_predicted_restriction",
    "study_has_perturbed_arms",
    "is_engineered_antigen",
    "is_perturbed_arm",
    "is_unperturbed_control_arm",
    "is_unprofiled_arm",
    "src_activated_apc",
    "src_adjacent_to_tumor",
)


def _attach_observation_provenance(
    attributed: pd.DataFrame,
    prov_df: pd.DataFrame | None,
) -> pd.DataFrame:
    """Attach restriction, condition, and source provenance columns onto attributed rows if absent."""
    if attributed.empty:
        for col in _PROV_STR_COLS:
            if col not in attributed.columns:
                attributed[col] = pd.Series(dtype=str)
        for col in _PROV_NULLABLE_BOOL_COLS:
            if col not in attributed.columns:
                attributed[col] = pd.Series(dtype="boolean")
        for col in _PROV_BOOL_COLS:
            if col not in attributed.columns:
                attributed[col] = pd.Series(dtype=bool)
        return attributed

    if prov_df is None or prov_df.empty:
        for col in _PROV_STR_COLS:
            if col not in attributed.columns:
                attributed[col] = ""
        for col in _PROV_NULLABLE_BOOL_COLS:
            if col not in attributed.columns:
                attributed[col] = pd.Series(
                    [pd.NA] * len(attributed), index=attributed.index, dtype="boolean"
                )
        for col in _PROV_BOOL_COLS:
            if col not in attributed.columns:
                attributed[col] = False
        return attributed

    all_prov_cols = (*_PROV_STR_COLS, *_PROV_NULLABLE_BOOL_COLS, *_PROV_BOOL_COLS)
    missing_cols = [col for col in all_prov_cols if col not in attributed.columns]
    if not missing_cols:
        return attributed

    # Index provenance by exact observation key (keeping an ordered list per key
    # so multi-arm observations sharing blank IRIs stay distinct in order).
    exact_map: dict[tuple[str, str, str, str, str, str, str], list[Mapping[Any, Any]]] = {}
    coarse_map: dict[tuple[str, str, str, str, str], list[Mapping[Any, Any]]] = {}
    pep_records: dict[str, list[Mapping[Any, Any]]] = {}
    for rec in prov_df.to_dict(orient="records"):
        pep = str(rec["peptide"])
        pmid = str(rec["pmid"])
        iri = str(rec["assay_iri"])
        pid = str(rec["provenance_id"])
        tissue = str(rec["source_tissue"])
        mhc_raw = str(rec["mhc_restriction_raw"])
        expr = str(rec["antigen_expression_mode"])
        exact_map.setdefault((pep, pmid, iri, pid, tissue, mhc_raw, expr), []).append(rec)
        coarse_map.setdefault((pep, pmid, iri, pid, tissue), []).append(rec)
        pep_records.setdefault(pep, []).append(rec)

    exact_seen: dict[tuple[str, str, str, str, str, str, str], int] = {}
    coarse_seen: dict[tuple[str, str, str, str, str], int] = {}
    pep_seen: dict[str, int] = {}

    col_values: dict[str, list[object]] = {col: [] for col in missing_cols}
    for row in attributed.to_dict(orient="records"):
        if str(row.get("ms_evidence_status", "")) != "matched":
            for col in missing_cols:
                if col in _PROV_STR_COLS:
                    col_values[col].append("")
                elif col in _PROV_NULLABLE_BOOL_COLS:
                    col_values[col].append(pd.NA)
                else:
                    col_values[col].append(False)
            continue

        pep = _clean_key_str(row.get("peptide")).upper()
        pmid = _clean_key_str(row.get("pmid"))
        iri = _clean_key_str(row.get("assay_iri"))
        pid = _clean_key_str(row.get("provenance_id"))
        tissue = _clean_key_str(row.get("source_tissue"))
        mhc_raw = _clean_key_str(row.get("mhc_restriction_raw"))
        expr = _clean_key_str(row.get("antigen_expression_mode"))

        ekey = (pep, pmid, iri, pid, tissue, mhc_raw, expr)
        ckey = (pep, pmid, iri, pid, tissue)
        matched_rec: Mapping[Any, Any] | None = None
        if ekey in exact_map:
            recs = exact_map[ekey]
            idx_pos = exact_seen.get(ekey, 0)
            matched_rec = recs[idx_pos % len(recs)]
            exact_seen[ekey] = idx_pos + 1
        elif ckey in coarse_map:
            recs = coarse_map[ckey]
            idx_pos = coarse_seen.get(ckey, 0)
            matched_rec = recs[idx_pos % len(recs)]
            coarse_seen[ckey] = idx_pos + 1
        elif pep in pep_records:
            recs = pep_records[pep]
            idx_pos = pep_seen.get(pep, 0)
            matched_rec = recs[idx_pos % len(recs)]
            pep_seen[pep] = idx_pos + 1

        for col in missing_cols:
            if matched_rec is not None:
                col_values[col].append(matched_rec[col])
            elif col in _PROV_STR_COLS:
                col_values[col].append("")
            elif col in _PROV_NULLABLE_BOOL_COLS:
                col_values[col].append(pd.NA)
            else:
                col_values[col].append(False)

    for col in missing_cols:
        if col in _PROV_NULLABLE_BOOL_COLS:
            attributed[col] = pd.Series(col_values[col], index=attributed.index, dtype="boolean")
        elif col in _PROV_BOOL_COLS:
            attributed[col] = pd.Series(col_values[col], index=attributed.index, dtype=bool)
        else:
            attributed[col] = pd.Series(col_values[col], index=attributed.index, dtype=object)
    return attributed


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

    Delegates core exact-peptide matching, positive-MS admission, MHC tiering,
    organ/vital-organ tagging, CEDAR mutation claims, and antigen-expression
    provenance to :func:`hitlist.aggregate.attribute_peptides` while gating
    upstream predicted restrictions, cohort pools (pirl-unc/hitlist#1062,
    #1064), and Hitlist 2.150.0 arm-level perturbation/profiling conditions
    (pirl-unc/hitlist#1294, #1570), and preserving Tsarina's
    :class:`~tsarina.species.SpeciesContext` columns and ``df.attrs`` contract.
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
    sanitized_obs, prov_df = _prepare_observations_for_attribution(
        observations,
        condition_scope=norm_condition_scope,
    )
    out = attribute_peptides(
        candidates,
        sanitized_obs,
        requested_alleles=requested_alleles,
        predicted_assignments=predicted_assignments,
        evidence_scope=evidence_scope,
        evidence_loaded=effective_loaded,
        mhc_class=None,
        mhc_species=ctx.mhc_species,
        summarize=False,
        dataset_version=dataset_version,
    )

    out = _attach_observation_provenance(out, prov_df)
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


def summarize_ms_attribution(
    attributed: pd.DataFrame,
    *,
    group_cols: tuple[str, ...] = ("peptide",),
) -> pd.DataFrame:
    """Summarize observation-level attributed MS evidence to one row per target key (#216).

    Delegates directly to :func:`hitlist.aggregate.summarize_peptide_attribution`
    (which guards optional organ columns and summarizes CEDAR mutation claims
    and vital-organ counts natively as of Hitlist 2.58+, #1031), attaches
    restriction-evidence provenance summaries (``n_predicted_restriction_observations``,
    ``ms_restriction_evidence``), and retains Tsarina's legacy column aliases
    (``ms_hit_count``, ``ms_exact_mhc_hits``, ``ms_donor_set_hits``,
    ``ms_any_mhc_hits``, ``ms_allele_count``).
    """
    summary = summarize_peptide_attribution(attributed, group_cols=group_cols)

    if "n_predicted_restriction_observations" not in summary.columns:
        if (
            not attributed.empty
            and not summary.empty
            and "is_predicted_restriction" in attributed.columns
            and all(col in attributed.columns for col in group_cols)
        ):
            matched = (
                attributed[attributed["ms_evidence_status"] == "matched"]
                if "ms_evidence_status" in attributed.columns
                else attributed
            )
            if not matched.empty:
                pred_counts = (
                    matched.assign(
                        _pred=matched["is_predicted_restriction"].fillna(False).astype(bool)
                    )
                    .groupby(list(group_cols), dropna=False, sort=False)["_pred"]
                    .sum()
                    .rename("n_predicted_restriction_observations")
                    .reset_index()
                )
                summary = summary.merge(pred_counts, on=list(group_cols), how="left")
                summary["n_predicted_restriction_observations"] = (
                    pd.to_numeric(summary["n_predicted_restriction_observations"], errors="coerce")
                    .fillna(0)
                    .astype(int)
                )
            else:
                summary["n_predicted_restriction_observations"] = 0
        else:
            summary["n_predicted_restriction_observations"] = (
                pd.Series(dtype=int) if summary.empty else 0
            )

    if "ms_restriction_evidence" not in summary.columns:
        if (
            not attributed.empty
            and not summary.empty
            and "restriction_evidence" in attributed.columns
            and all(col in attributed.columns for col in group_cols)
        ):
            matched = (
                attributed[attributed["ms_evidence_status"] == "matched"]
                if "ms_evidence_status" in attributed.columns
                else attributed
            )
            if not matched.empty:
                ev_summary = (
                    matched.groupby(list(group_cols), dropna=False, sort=False)[
                        "restriction_evidence"
                    ]
                    .apply(
                        lambda s: ";".join(
                            sorted(
                                {
                                    tok.strip()
                                    for val in s.dropna()
                                    for tok in str(val).split(";")
                                    if tok.strip()
                                }
                            )
                        )
                    )
                    .rename("ms_restriction_evidence")
                    .reset_index()
                )
                summary = summary.merge(ev_summary, on=list(group_cols), how="left")
                summary["ms_restriction_evidence"] = (
                    summary["ms_restriction_evidence"].fillna("").astype(str)
                )
            else:
                summary["ms_restriction_evidence"] = ""
        else:
            summary["ms_restriction_evidence"] = pd.Series(dtype=str) if summary.empty else ""

    summary["ms_hit_count"] = summary["n_ms_observations"].astype(int)
    summary["ms_exact_mhc_hits"] = summary["n_exact_mhc_observations"].astype(int)
    summary["ms_donor_set_hits"] = summary["n_donor_set_observations"].astype(int)
    summary["ms_any_mhc_hits"] = summary["n_ms_observations"].astype(int)
    summary["ms_allele_count"] = summary["n_alleles"].astype(int)
    summary = _attach_condition_summary_columns(summary, attributed, group_cols)
    summary.attrs.update(attributed.attrs)
    return summary


def _join_unique_tokens(series: pd.Series) -> str:
    tokens = {tok.strip() for val in series.dropna() for tok in str(val).split(";") if tok.strip()}
    return ";".join(sorted(tokens))


def _attach_condition_summary_columns(
    summary: pd.DataFrame,
    attributed: pd.DataFrame,
    group_cols: tuple[str, ...],
) -> pd.DataFrame:
    """Attach arm-level perturbation, antigen-expression, and source summaries."""
    int_defaults = (
        "n_endogenous_observations",
        "n_engineered_antigen_observations",
        "n_unperturbed_control_observations",
        "n_perturbed_arm_observations",
        "n_ambiguous_arm_observations",
    )
    str_defaults = (
        "ms_intervention_types",
        "ms_antigen_expression_modes",
    )
    bool_defaults = (
        "has_perturbed_arm_evidence",
        "has_only_perturbed_or_engineered_ms",
        "ms_in_activated_apc",
        "ms_in_adjacent_to_tumor",
    )

    if summary.empty:
        for col in int_defaults:
            if col not in summary.columns:
                summary[col] = pd.Series(dtype=int)
        for col in str_defaults:
            if col not in summary.columns:
                summary[col] = pd.Series(dtype=str)
        for col in bool_defaults:
            if col not in summary.columns:
                summary[col] = pd.Series(dtype=bool)
        return summary

    matched = (
        attributed[attributed["ms_evidence_status"] == "matched"]
        if (not attributed.empty and "ms_evidence_status" in attributed.columns)
        else attributed
    )
    can_group = not matched.empty and all(col in matched.columns for col in group_cols)

    if can_group:
        work = matched.copy()
        work["_is_unpert"] = (
            work["is_unperturbed_control_arm"].fillna(False).astype(bool)
            if "is_unperturbed_control_arm" in work.columns
            else False
        )
        work["_is_pert"] = (
            work["is_perturbed_arm"].fillna(False).astype(bool)
            if "is_perturbed_arm" in work.columns
            else False
        )
        work["_is_eng"] = (
            work["is_engineered_antigen"].fillna(False).astype(bool)
            if "is_engineered_antigen" in work.columns
            else False
        )
        linkage_s = (
            work["arm_condition_linkage"].astype("string").fillna("").str.strip().str.lower()
            if "arm_condition_linkage" in work.columns
            else pd.Series("", index=work.index, dtype="string")
        )
        it_s = (
            work["intervention_type"].astype("string").fillna("").str.strip().str.lower()
            if "intervention_type" in work.columns
            else pd.Series("", index=work.index, dtype="string")
        )
        work["_is_ambig"] = linkage_s.eq("multi_arm_ambiguous") | it_s.eq("unresolved")
        work["_pert_or_eng"] = work["_is_pert"] | work["_is_eng"]
        work["_it_tok"] = it_s
        work["_expr_tok"] = (
            work["antigen_expression_mode"].astype("string").fillna("").str.strip().str.lower()
            if "antigen_expression_mode" in work.columns
            else pd.Series("", index=work.index, dtype="string")
        )
        work["_act_apc"] = (
            work["src_activated_apc"].fillna(False).astype(bool)
            if "src_activated_apc" in work.columns
            else False
        )
        work["_adj_tum"] = (
            work["src_adjacent_to_tumor"].fillna(False).astype(bool)
            if "src_adjacent_to_tumor" in work.columns
            else False
        )

        grouped = (
            work.groupby(list(group_cols), dropna=False, sort=False)
            .agg(
                _n_unpert=("_is_unpert", "sum"),
                _n_pert=("_is_pert", "sum"),
                _n_eng=("_is_eng", "sum"),
                _n_ambig=("_is_ambig", "sum"),
                _all_pert_or_eng=("_pert_or_eng", "all"),
                _ms_it=("_it_tok", _join_unique_tokens),
                _ms_expr=("_expr_tok", _join_unique_tokens),
                _act_apc=("_act_apc", "any"),
                _adj_tum=("_adj_tum", "any"),
            )
            .reset_index()
        )
        merged = summary.merge(grouped, on=list(group_cols), how="left")

        if "n_engineered_antigen_observations" not in summary.columns:
            summary["n_engineered_antigen_observations"] = (
                pd.to_numeric(merged["_n_eng"], errors="coerce").fillna(0).astype(int)
            )
        if "n_endogenous_observations" not in summary.columns:
            eng = pd.to_numeric(
                summary["n_engineered_antigen_observations"], errors="coerce"
            ).fillna(0)
            tot = pd.to_numeric(summary["n_ms_observations"], errors="coerce").fillna(0)
            summary["n_endogenous_observations"] = (tot - eng).clip(lower=0).astype(int)
        if "n_unperturbed_control_observations" not in summary.columns:
            summary["n_unperturbed_control_observations"] = (
                pd.to_numeric(merged["_n_unpert"], errors="coerce").fillna(0).astype(int)
            )
        if "n_perturbed_arm_observations" not in summary.columns:
            summary["n_perturbed_arm_observations"] = (
                pd.to_numeric(merged["_n_pert"], errors="coerce").fillna(0).astype(int)
            )
        if "n_ambiguous_arm_observations" not in summary.columns:
            summary["n_ambiguous_arm_observations"] = (
                pd.to_numeric(merged["_n_ambig"], errors="coerce").fillna(0).astype(int)
            )
        if "ms_intervention_types" not in summary.columns:
            summary["ms_intervention_types"] = merged["_ms_it"].fillna("").astype(str)
        if "ms_antigen_expression_modes" not in summary.columns:
            summary["ms_antigen_expression_modes"] = merged["_ms_expr"].fillna("").astype(str)
        if "has_perturbed_arm_evidence" not in summary.columns:
            summary["has_perturbed_arm_evidence"] = (
                summary["n_perturbed_arm_observations"].astype(int) > 0
            )
        if "has_only_perturbed_or_engineered_ms" not in summary.columns:
            has_obs = summary["n_ms_observations"].astype(int) > 0
            all_pe = merged["_all_pert_or_eng"].where(merged["_all_pert_or_eng"].notna(), False)
            summary["has_only_perturbed_or_engineered_ms"] = has_obs & all_pe.astype(bool)
        if "ms_in_activated_apc" not in summary.columns:
            summary["ms_in_activated_apc"] = (
                merged["_act_apc"].where(merged["_act_apc"].notna(), False).astype(bool)
            )
        if "ms_in_adjacent_to_tumor" not in summary.columns:
            summary["ms_in_adjacent_to_tumor"] = (
                merged["_adj_tum"].where(merged["_adj_tum"].notna(), False).astype(bool)
            )
    else:
        for col in int_defaults:
            if col not in summary.columns:
                summary[col] = 0
        for col in str_defaults:
            if col not in summary.columns:
                summary[col] = ""
        for col in bool_defaults:
            if col not in summary.columns:
                summary[col] = False

    return summary
