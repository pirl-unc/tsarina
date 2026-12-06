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
and cohort-pool gating (pirl-unc/hitlist#1062, #1064), and backward-compatible
summary column aliases.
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


def _prepare_observations_for_attribution(
    observations: pd.DataFrame | None,
) -> tuple[pd.DataFrame | None, pd.DataFrame | None]:
    """Sanitize upstream predicted restrictions & cohort pools before attribution.

    Until pirl-unc/hitlist#1062 lands natively in ``hitlist.aggregate``, ensures:
    - ``is_predicted_restriction=True`` (or ``restriction_evidence == 'predicted'``)
      rows are never promoted to ``exact_requested_mhc`` (they fall back to
      a usable single-sample ``mhc_allele_set`` -> ``donor_set_ambiguous``, or
      ``class_or_serotype_only`` / ``predicted_restriction`` when re-scored by
      Tsarina's own predictor).
    - ``pooled_or_over_diploid`` cohort-pool ``mhc_allele_set`` values do not
      enter single-donor ``donor_set_ambiguous``.

    Returns ``(sanitized_observations, provenance_lookup)`` where
    *provenance_lookup* carries per-observation ``restriction_evidence``,
    ``is_predicted_restriction``, and ``mhc_restriction_evidence_code`` for
    re-attachment onto the attributed frame if Hitlist did not propagate them.
    """
    if observations is None or observations.empty:
        return observations, None

    from .spanning import (
        _NON_SAMPLE_GENOTYPE_COMPLETENESS,
        _is_predicted_restriction_row,
        _row_allele_set_completeness,
        _row_restriction_evidence,
        _row_restriction_evidence_code,
    )

    has_pred_cols = bool(
        {
            "is_predicted_restriction",
            "restriction_evidence",
            "mhc_restriction_evidence_code",
            "restriction_evidence_code",
        }
        & set(observations.columns)
    )
    has_comp_cols = bool(
        {"mhc_allele_set_completeness", "mhc_bag_completeness"} & set(observations.columns)
    )
    if not has_pred_cols and not has_comp_cols:
        return observations, None

    sanitized = observations.copy()
    prov_rows: list[dict[str, object]] = []
    modified = False

    for idx, row in zip(observations.index, observations.to_dict(orient="records")):
        is_pred = _is_predicted_restriction_row(row) if has_pred_cols else False
        ev_source = _row_restriction_evidence(row) if has_pred_cols else ""
        ev_code = _row_restriction_evidence_code(row) if has_pred_cols else ""
        comp = _row_allele_set_completeness(row) if has_comp_cols else ""
        is_pool = comp in _NON_SAMPLE_GENOTYPE_COMPLETENESS

        if is_pool and "mhc_allele_set" in sanitized.columns:
            sanitized.at[idx, "mhc_allele_set"] = ""
            modified = True

        if is_pred and "mhc_restriction" in sanitized.columns:
            mhc_cls = str(row.get("mhc_class", "") or "").strip().upper()
            class_label = "HLA class II" if mhc_cls == "II" else "HLA class I"
            sanitized.at[idx, "mhc_restriction"] = class_label
            modified = True

        if has_pred_cols:
            prov_rows.append(
                {
                    "peptide": str(row.get("peptide", "") or "").strip().upper(),
                    "pmid": str(row.get("pmid", "") or "").strip(),
                    "assay_iri": str(row.get("assay_iri", "") or "").strip(),
                    "provenance_id": str(row.get("provenance_id", "") or "").strip(),
                    "source_tissue": str(row.get("source_tissue", "") or "").strip(),
                    "restriction_evidence": ev_source,
                    "is_predicted_restriction": bool(is_pred),
                    "mhc_restriction_evidence_code": ev_code,
                }
            )

    prov_df = pd.DataFrame(prov_rows) if prov_rows else None
    return (sanitized if modified else observations), prov_df


def _attach_restriction_provenance(
    attributed: pd.DataFrame,
    prov_df: pd.DataFrame | None,
) -> pd.DataFrame:
    """Attach restriction provenance columns onto attributed rows if absent."""
    if attributed.empty:
        for col, dtype in (
            ("restriction_evidence", str),
            ("is_predicted_restriction", bool),
            ("mhc_restriction_evidence_code", str),
        ):
            if col not in attributed.columns:
                attributed[col] = pd.Series(dtype=dtype)
        return attributed

    if prov_df is None or prov_df.empty:
        if "restriction_evidence" not in attributed.columns:
            attributed["restriction_evidence"] = ""
        if "is_predicted_restriction" not in attributed.columns:
            attributed["is_predicted_restriction"] = False
        if "mhc_restriction_evidence_code" not in attributed.columns:
            attributed["mhc_restriction_evidence_code"] = ""
        return attributed

    if (
        "restriction_evidence" in attributed.columns
        and "is_predicted_restriction" in attributed.columns
        and "mhc_restriction_evidence_code" in attributed.columns
    ):
        return attributed

    # Index provenance by exact observation key (falling back to peptide-level
    # when unmatched or synthetic rows omit PMIDs/IRIs).
    exact_map: dict[tuple[str, str, str, str, str], tuple[str, bool, str]] = {}
    pep_ev: dict[str, set[str]] = {}
    pep_pred: dict[str, bool] = {}
    pep_codes: dict[str, set[str]] = {}
    for rec in prov_df.to_dict(orient="records"):
        pep = str(rec["peptide"])
        key = (
            pep,
            str(rec["pmid"]),
            str(rec["assay_iri"]),
            str(rec["provenance_id"]),
            str(rec["source_tissue"]),
        )
        ev = str(rec["restriction_evidence"])
        is_pred = bool(rec["is_predicted_restriction"])
        code = str(rec["mhc_restriction_evidence_code"])
        exact_map.setdefault(key, (ev, is_pred, code))
        if ev:
            pep_ev.setdefault(pep, set()).add(ev)
        pep_pred[pep] = pep_pred.get(pep, False) or is_pred
        if code:
            pep_codes.setdefault(pep, set()).add(code)

    ev_vals: list[str] = []
    pred_vals: list[bool] = []
    code_vals: list[str] = []
    for row in attributed.to_dict(orient="records"):
        if str(row.get("ms_evidence_status", "")) != "matched":
            ev_vals.append("")
            pred_vals.append(False)
            code_vals.append("")
            continue
        pep = str(row.get("peptide", "") or "").strip().upper()
        key = (
            pep,
            str(row.get("pmid", "") or "").strip(),
            str(row.get("assay_iri", "") or "").strip(),
            str(row.get("provenance_id", "") or "").strip(),
            str(row.get("source_tissue", "") or "").strip(),
        )
        if key in exact_map:
            ev, pred, code = exact_map[key]
        else:
            ev = ";".join(sorted(pep_ev.get(pep, ())))
            pred = bool(pep_pred.get(pep, False))
            code = ";".join(sorted(pep_codes.get(pep, ())))
        ev_vals.append(ev)
        pred_vals.append(pred)
        code_vals.append(code)

    if "restriction_evidence" not in attributed.columns:
        attributed["restriction_evidence"] = ev_vals
    if "is_predicted_restriction" not in attributed.columns:
        attributed["is_predicted_restriction"] = pred_vals
    if "mhc_restriction_evidence_code" not in attributed.columns:
        attributed["mhc_restriction_evidence_code"] = code_vals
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
    evidence_loaded: bool = True,
    dataset_version: str | None = None,
) -> pd.DataFrame:
    """Attribute positive MS observations to candidate targets with explicit MHC tiers (#216).

    Delegates core exact-peptide matching, positive-MS admission, MHC tiering,
    organ/vital-organ tagging, CEDAR mutation claims, and antigen-expression
    provenance to :func:`hitlist.aggregate.attribute_peptides` while gating
    upstream predicted restrictions and cohort pools (pirl-unc/hitlist#1062,
    #1064) and preserving Tsarina's :class:`~tsarina.species.SpeciesContext`
    columns and ``df.attrs`` contract.
    """
    ctx = species_context or resolve_species_context(
        host_species,
        antigen_source_species=antigen_source_species,
        mhc_species=mhc_species,
    )

    # Tsarina treats observations=None as unloaded evidence rather than
    # implicitly hitting ~/.hitlist on disk.
    effective_loaded = bool(evidence_loaded and observations is not None)
    sanitized_obs, prov_df = _prepare_observations_for_attribution(observations)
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

    out = _attach_restriction_provenance(out, prov_df)
    _ensure_species_column(out, "host_species", ctx.host_species, source_col="host_organism")
    _ensure_species_column(
        out,
        "antigen_source_species",
        ctx.antigen_source_species or ctx.host_species,
        source_col="source_species",
    )
    _ensure_species_column(out, "mhc_species", ctx.mhc_species or ctx.host_species)

    out.attrs["species_context"] = ctx.to_provenance()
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
    summary.attrs.update(attributed.attrs)
    return summary
