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

"""Arm-level perturbation, profiling, and antigen-expression condition provenance.

Provides Tsarina's ``condition_scope`` filtering and derived condition flags on
top of Hitlist's structured MS arm perturbation schema
(:func:`hitlist.perturbation_schema.extract_structured_perturbation_contrasts`,
pirl-unc/hitlist#1294) and native observation-level arm linkage
(``OBSERVATION_ARM_LINKAGE_COLUMNS`` in Hitlist >=2.155.0,
pirl-unc/hitlist#1570, #1605), with registry-backed enrichment for pre-v13
indexes and raw IEDB/CEDAR scans.

Design invariants:
- Never fabricate ``unperturbed_control`` for unlinked, role-free, unresolved,
  or multi-arm-ambiguous observations.
- Keep comparator role (``is_control_arm`` / ``control_role``) strictly
  orthogonal to baseline status (``intervention_type == "unperturbed_control"``),
  preserving cases such as Ilca PMID 30484775 where a comparator control also
  carries a ``rescue`` intervention.
- Never credit explicitly unprofiled arms (``arm_profiled == "false"``) as
  measured MS evidence; preserve missing profiling status (``""``) as distinct
  from ``"false"``.
- Prefer explicit native condition columns already present on ``observations``
  over registry inference so synthetic fixtures and future Hitlist releases
  take precedence seamlessly.
"""

from __future__ import annotations

from collections.abc import Mapping
from dataclasses import dataclass
from functools import lru_cache
from typing import Any, Literal, overload

import pandas as pd

#: Antigen-expression modes indicating exogenous pulsing or transgene/minigene
#: introduction rather than endogenous natural expression.
ENGINEERED_ANTIGEN_EXPRESSION_MODES: frozenset[str] = frozenset(
    {
        "exogenous_pulsed",
        "overexpressed_transgene",
        "minigene",
    }
)

#: Active or mixed intervention labels from Hitlist 2.150.0's
#: ``hitlist.perturbation_schema.INTERVENTION_TYPES`` (excluding
#: ``"unperturbed_control"`` and ``"unresolved"``).
PERTURBED_INTERVENTION_TYPES: frozenset[str] = frozenset(
    {
        "antigen_exposure",
        "cytokine",
        "infection",
        "knockdown",
        "knockout",
        "maturation",
        "mixed",
        "overexpression",
        "rescue",
        "small_molecule_drug",
        "stimulation",
        "transfection",
    }
)

#: Physiological / inflammatory perturbations that remain relevant as
#: immunotherapy safety caveats on healthy somatic tissues.
PHYSIOLOGICAL_SAFETY_INTERVENTION_TYPES: frozenset[str] = frozenset(
    {
        "cytokine",
        "infection",
        "maturation",
        "stimulation",
    }
)

#: Allowed values for ``condition_scope`` across Tsarina's MS evidence APIs.
VALID_CONDITION_SCOPES: tuple[str, ...] = (
    "all",
    "endogenous_only",
    "exclude_perturbed",
    "unperturbed_control_only",
)

#: Provenance vocabulary describing how an observation was linked to a curated
#: MS study arm (union of Tsarina registry-fallback labels and Hitlist 2.155.0+
#: ``OBSERVATION_ARM_LINKAGE_COLUMNS`` native linkage values).
ARM_CONDITION_LINKAGE_VALUES: tuple[str, ...] = (
    "native",
    "direct_sample_condition",
    "direct_label_match",
    "direct_arm",
    "single_arm_study",
    "single_arm_unlinked",
    "homogeneous_multi_arm",
    "homogeneous_multi_arm_study",
    "shared_multi_arm",
    "statement_excluded",
    "multi_arm_ambiguous",
    "unregistered_pmid",
    "unregistered_study",
    "missing_pmid",
)

#: Condition provenance columns attached by :func:`enrich_ms_conditions`.
#: Includes all Hitlist 2.155.0+ ``OBSERVATION_ARM_LINKAGE_COLUMNS``
#: (``arm_id``, ``condition_id``, ``supported_condition_ids``,
#: ``arm_condition_linkage``, ``intervention_type``, ``intervention_types``,
#: ``is_control_arm``, ``control_role``, ``condition_status``, ``profiled``)
#: alongside Tsarina's derived condition flags.
CONDITION_PROVENANCE_COLUMNS: tuple[str, ...] = (
    "arm_id",
    "condition_id",
    "supported_condition_ids",
    "arm_condition_linkage",
    "intervention_type",
    "intervention_types",
    "is_multi_factor",
    "is_control_arm",
    "control_role",
    "condition_status",
    "profiled",
    "arm_profiled",
    "study_has_perturbed_arms",
    "antigen_expression_mode",
    "is_engineered_antigen",
    "is_perturbed_arm",
    "is_unperturbed_control_arm",
    "is_unprofiled_arm",
)

_ENGINEERED_REJECTION_REASONS: dict[str, str] = {
    "exogenous_pulsed": "exogenous_pulsed_antigen",
    "overexpressed_transgene": "overexpressed_transgene_antigen",
    "minigene": "minigene_antigen",
}


@dataclass(frozen=True)
class _ArmRecord:
    arm_id: str
    intervention_type: str
    intervention_types: str
    is_multi_factor: bool | None
    is_control_arm: bool | None
    control_role: str
    condition_status: str
    arm_profiled: str
    antigen_expression_mode: str


@dataclass(frozen=True)
class _MultiArmStudySummary:
    has_perturbed_arms: bool
    homogeneous_record: _ArmRecord | None


@dataclass(frozen=True)
class _ArmConditionIndex:
    direct_by_label: dict[tuple[str, str], _ArmRecord | None]
    direct_by_arm_id: dict[tuple[str, str], _ArmRecord | None]
    single_arm_by_pmid: dict[str, _ArmRecord]
    multi_arm_by_pmid: dict[str, _MultiArmStudySummary]


def _clean_str(value: object) -> str:
    if value is None:
        return ""
    if isinstance(value, str):
        return value.strip()
    if pd.isna(value):
        return ""
    return str(value).strip()


def _normalize_pmid(value: object) -> str:
    text = _clean_str(value)
    if not text:
        return ""
    if text.lower().startswith("pmid:"):
        text = text[5:].strip()
    if text.endswith(".0") and text[:-2].isdigit():
        text = text[:-2]
    return text


def _normalize_optional_bool(value: object) -> bool | None:
    if value is None:
        return None
    if isinstance(value, bool):
        return value
    if pd.isna(value):
        return None
    text = str(value).strip().lower()
    if text in {"true", "1", "1.0", "yes"}:
        return True
    if text in {"false", "0", "0.0", "no"}:
        return False
    return None


def _normalize_profiled(value: object) -> str:
    if value is None:
        return ""
    if isinstance(value, bool):
        return "true" if value else "false"
    if pd.isna(value):
        return ""
    text = str(value).strip().lower()
    if text in {"true", "1", "yes"}:
        return "true"
    if text in {"false", "0", "no"}:
        return "false"
    return ""


def _normalize_expression_mode(value: object) -> str:
    text = _clean_str(value).lower()
    return text if text else "unknown"


def _intervention_tokens(intervention_types: str) -> tuple[str, ...]:
    if not intervention_types:
        return ()
    return tuple(tok.strip().lower() for tok in intervention_types.split(";") if tok.strip())


def is_perturbed_intervention(intervention_type: str, intervention_types: str = "") -> bool:
    """Whether an observation's intervention metadata is exclusively perturbed.

    When scalar ``intervention_type`` is non-empty, checks membership in
    :data:`PERTURBED_INTERVENTION_TYPES`. When ``intervention_type`` is empty
    (e.g. Hitlist 2.155.0+ ``shared_multi_arm`` rows spanning distinct
    intervention classes such as ``"cytokine;maturation"``), returns ``True``
    when every non-empty ``;``-delimited token in ``intervention_types`` is
    perturbed. Mixed control+perturbed shared rows such as
    ``"small_molecule_drug;unperturbed_control"`` return ``False``.
    """
    norm_type = intervention_type.strip().lower()
    if norm_type:
        return norm_type in PERTURBED_INTERVENTION_TYPES
    tokens = _intervention_tokens(intervention_types)
    return bool(tokens) and all(tok in PERTURBED_INTERVENTION_TYPES for tok in tokens)


def _has_any_perturbed_token(intervention_type: str, intervention_types: str = "") -> bool:
    """Whether any supporting intervention class on this row is perturbed."""
    if intervention_type.strip().lower() in PERTURBED_INTERVENTION_TYPES:
        return True
    return any(
        tok in PERTURBED_INTERVENTION_TYPES for tok in _intervention_tokens(intervention_types)
    )


def _records_agree(a: _ArmRecord, b: _ArmRecord) -> bool:
    return (
        a.intervention_type == b.intervention_type
        and a.intervention_types == b.intervention_types
        and a.is_multi_factor == b.is_multi_factor
        and a.is_control_arm == b.is_control_arm
        and a.control_role == b.control_role
        and a.condition_status == b.condition_status
        and a.arm_profiled == b.arm_profiled
        and a.antigen_expression_mode == b.antigen_expression_mode
    )


def _record_from_contrast_row(row: Mapping[Any, Any]) -> _ArmRecord:
    return _ArmRecord(
        arm_id=_clean_str(row.get("arm_id")),
        intervention_type=_clean_str(row.get("intervention_type")).lower(),
        intervention_types=_clean_str(row.get("intervention_types")).lower(),
        is_multi_factor=_normalize_optional_bool(row.get("is_multi_factor")),
        is_control_arm=_normalize_optional_bool(row.get("is_control_arm")),
        control_role=_clean_str(row.get("control_role")).lower(),
        condition_status=_clean_str(row.get("condition_status")).lower(),
        arm_profiled=_normalize_profiled(row.get("profiled")),
        antigen_expression_mode=_normalize_expression_mode(row.get("antigen_expression_mode")),
    )


@lru_cache(maxsize=1)
def _load_arm_condition_index() -> _ArmConditionIndex:
    """Load and index Hitlist 2.150.0's curated MS arm perturbation contrasts."""
    from hitlist.perturbation_schema import extract_structured_perturbation_contrasts

    contrasts = extract_structured_perturbation_contrasts(include_unprofiled=True)
    direct_by_label: dict[tuple[str, str], _ArmRecord | None] = {}
    direct_by_arm_id: dict[tuple[str, str], _ArmRecord | None] = {}
    by_pmid: dict[str, list[_ArmRecord]] = {}

    if contrasts is None or contrasts.empty:
        return _ArmConditionIndex(
            direct_by_label={},
            direct_by_arm_id={},
            single_arm_by_pmid={},
            multi_arm_by_pmid={},
        )

    for row in contrasts.to_dict(orient="records"):
        pmid = _normalize_pmid(row.get("pmid"))
        if not pmid:
            continue
        rec = _record_from_contrast_row(row)
        by_pmid.setdefault(pmid, []).append(rec)

        label = _clean_str(row.get("sample_label"))
        if label:
            key = (pmid, label)
            if key not in direct_by_label:
                direct_by_label[key] = rec
            else:
                prev = direct_by_label[key]
                if prev is not None and not _records_agree(prev, rec):
                    # Conflicting curated arms share the same label; never guess.
                    direct_by_label[key] = None

        if rec.arm_id:
            id_key = (pmid, rec.arm_id)
            if id_key not in direct_by_arm_id:
                direct_by_arm_id[id_key] = rec
            else:
                prev_id = direct_by_arm_id[id_key]
                if prev_id is not None and not _records_agree(prev_id, rec):
                    direct_by_arm_id[id_key] = None

    single_arm_by_pmid: dict[str, _ArmRecord] = {}
    multi_arm_by_pmid: dict[str, _MultiArmStudySummary] = {}

    for pmid, recs in by_pmid.items():
        if len(recs) == 1:
            single_arm_by_pmid[pmid] = recs[0]
            continue

        has_perturbed = any(
            _has_any_perturbed_token(r.intervention_type, r.intervention_types) for r in recs
        )
        has_unprofiled = any(r.arm_profiled == "false" for r in recs)
        first = recs[0]
        all_agree = (not has_unprofiled) and all(
            r.intervention_type == first.intervention_type
            and r.is_control_arm == first.is_control_arm
            and r.condition_status == first.condition_status
            and r.arm_profiled == first.arm_profiled
            for r in recs[1:]
        )
        homogeneous: _ArmRecord | None = None
        if all_agree and first.intervention_type:
            shared_types = (
                first.intervention_types
                if all(r.intervention_types == first.intervention_types for r in recs[1:])
                else ""
            )
            shared_multi = (
                first.is_multi_factor
                if all(r.is_multi_factor == first.is_multi_factor for r in recs[1:])
                else None
            )
            shared_role = (
                first.control_role
                if all(r.control_role == first.control_role for r in recs[1:])
                else ""
            )
            shared_expr = (
                first.antigen_expression_mode
                if all(r.antigen_expression_mode == first.antigen_expression_mode for r in recs[1:])
                else "unknown"
            )
            homogeneous = _ArmRecord(
                arm_id="",
                intervention_type=first.intervention_type,
                intervention_types=shared_types,
                is_multi_factor=shared_multi,
                is_control_arm=first.is_control_arm,
                control_role=shared_role,
                condition_status=first.condition_status,
                arm_profiled=first.arm_profiled,
                antigen_expression_mode=shared_expr,
            )
        multi_arm_by_pmid[pmid] = _MultiArmStudySummary(
            has_perturbed_arms=has_perturbed,
            homogeneous_record=homogeneous,
        )

    return _ArmConditionIndex(
        direct_by_label=direct_by_label,
        direct_by_arm_id=direct_by_arm_id,
        single_arm_by_pmid=single_arm_by_pmid,
        multi_arm_by_pmid=multi_arm_by_pmid,
    )


def clear_arm_condition_cache() -> None:
    """Clear the cached Hitlist arm-condition lookup (primarily for tests)."""
    _load_arm_condition_index.cache_clear()


def _empty_enriched_frame(observations: pd.DataFrame) -> pd.DataFrame:
    out = observations.copy()
    str_cols = (
        "arm_id",
        "condition_id",
        "supported_condition_ids",
        "arm_condition_linkage",
        "intervention_type",
        "intervention_types",
        "control_role",
        "condition_status",
        "profiled",
        "arm_profiled",
        "antigen_expression_mode",
    )
    nullable_bool_cols = ("is_multi_factor", "is_control_arm")
    bool_cols = (
        "study_has_perturbed_arms",
        "is_engineered_antigen",
        "is_perturbed_arm",
        "is_unperturbed_control_arm",
        "is_unprofiled_arm",
    )
    for col in str_cols:
        if col not in out.columns:
            out[col] = pd.Series(dtype=str)
    for col in nullable_bool_cols:
        if col not in out.columns:
            out[col] = pd.Series(dtype="boolean")
    for col in bool_cols:
        if col not in out.columns:
            out[col] = pd.Series(dtype=bool)
    out.attrs.update(observations.attrs)
    return out


def _needs_registry_lookup(observations: pd.DataFrame) -> bool:
    if "pmid" not in observations.columns:
        return False
    pmids = observations["pmid"]
    if pmids.isna().all():
        return False
    if not bool(pmids.astype("string").fillna("").str.strip().ne("").any()):
        return False
    # Native Hitlist 2.155.0+ observations populate arm_condition_linkage but do
    # not carry study_has_perturbed_arms; consult the cached contrast index so
    # multi_arm_ambiguous, shared_multi_arm, and control-arm rows in perturbed
    # studies retain study_has_perturbed_arms=True.
    if "study_has_perturbed_arms" not in observations.columns:
        return True
    if "arm_condition_linkage" in observations.columns:
        native_link = observations["arm_condition_linkage"].astype("string").fillna("").str.strip()
        if native_link.ne("").all():
            return False
    if "intervention_type" in observations.columns:
        native_it = observations["intervention_type"].astype("string").fillna("").str.strip()
        if native_it.ne("").all():
            return False
    return True


def enrich_ms_conditions(
    observations: pd.DataFrame,
    *,
    infer_study_level: bool = True,
) -> pd.DataFrame:
    """Attach arm-level perturbation, control, profiling, and expression provenance.

    Parameters
    ----------
    observations
        MS observation frame (from Hitlist parquet, ``EvidenceStore``, raw scan,
        or synthetic fixtures).
    infer_study_level
        When True (default), observations without a direct
        ``(pmid, attributed_sample_label)`` or ``(pmid, arm_id)`` match inherit
        arm metadata for unambiguous single-arm PMIDs and homogeneous multi-arm
        PMIDs. Heterogeneous multi-arm PMIDs always resolve to
        ``arm_condition_linkage="multi_arm_ambiguous"`` and never guess a
        condition label.

    Returns
    -------
    pd.DataFrame
        Copy of *observations* with :data:`CONDITION_PROVENANCE_COLUMNS` attached.
    """
    if observations.empty:
        return _empty_enriched_frame(observations)

    index = _load_arm_condition_index() if _needs_registry_lookup(observations) else None

    arm_ids: list[str] = []
    condition_ids: list[str] = []
    supported_condition_id_lists: list[str] = []
    linkages: list[str] = []
    int_types: list[str] = []
    int_type_lists: list[str] = []
    multi_factors: list[bool | None] = []
    control_arms: list[bool | None] = []
    control_roles: list[str] = []
    cond_statuses: list[str] = []
    profileds: list[str] = []
    study_perturbed_flags: list[bool] = []
    expr_modes: list[str] = []
    engineered_flags: list[bool] = []
    perturbed_flags: list[bool] = []
    unperturbed_ctrl_flags: list[bool] = []
    unprofiled_flags: list[bool] = []

    for row in observations.to_dict(orient="records"):
        native_arm_id = _clean_str(row.get("arm_id") or row.get("condition_id"))
        native_condition_id = _clean_str(row.get("condition_id") or row.get("arm_id"))
        native_supported_conds = _clean_str(row.get("supported_condition_ids"))
        native_linkage = _clean_str(row.get("arm_condition_linkage")).lower()
        native_it = _clean_str(row.get("intervention_type")).lower()
        native_its = _clean_str(row.get("intervention_types")).lower()
        native_multi = _normalize_optional_bool(row.get("is_multi_factor"))
        native_ctrl = _normalize_optional_bool(row.get("is_control_arm"))
        native_role = _clean_str(row.get("control_role")).lower()
        native_status = _clean_str(row.get("condition_status")).lower()
        native_prof = _normalize_profiled(
            row.get("arm_profiled") if "arm_profiled" in row else row.get("profiled")
        )
        obs_expr = _normalize_expression_mode(row.get("antigen_expression_mode"))

        arm_id = native_arm_id
        condition_id = native_condition_id
        supported_conds = native_supported_conds
        linkage = native_linkage
        it = native_it
        its = native_its
        multi = native_multi
        ctrl = native_ctrl
        role = native_role
        status = native_status
        prof = native_prof
        study_has_pert = bool(_normalize_optional_bool(row.get("study_has_perturbed_arms")))
        arm_expr = "unknown"

        if native_it or native_linkage:
            if not linkage:
                linkage = "native"
            if not its and it not in ("", "unperturbed_control", "unresolved", "mixed"):
                its = it
            if _has_any_perturbed_token(it, its):
                study_has_pert = True
            elif not study_has_pert and index is not None:
                pmid = _normalize_pmid(row.get("pmid"))
                if pmid in index.multi_arm_by_pmid:
                    study_has_pert = index.multi_arm_by_pmid[pmid].has_perturbed_arms
                elif pmid in index.single_arm_by_pmid:
                    srec = index.single_arm_by_pmid[pmid]
                    study_has_pert = _has_any_perturbed_token(
                        srec.intervention_type, srec.intervention_types
                    )
        else:
            pmid = _normalize_pmid(row.get("pmid"))
            if not pmid:
                if not linkage:
                    linkage = (
                        "native" if (native_ctrl is not None or native_prof) else "missing_pmid"
                    )
            elif index is not None:
                label = _clean_str(row.get("attributed_sample_label"))
                matched_rec: _ArmRecord | None = None
                direct_conflict = False

                if native_arm_id and (pmid, native_arm_id) in index.direct_by_arm_id:
                    matched_rec = index.direct_by_arm_id[(pmid, native_arm_id)]
                    direct_conflict = matched_rec is None
                elif label and (pmid, label) in index.direct_by_label:
                    matched_rec = index.direct_by_label[(pmid, label)]
                    direct_conflict = matched_rec is None

                if matched_rec is not None:
                    linkage = linkage or "direct_arm"
                    arm_id = arm_id or matched_rec.arm_id
                    it = matched_rec.intervention_type
                    its = its or matched_rec.intervention_types
                    if multi is None:
                        multi = matched_rec.is_multi_factor
                    if ctrl is None:
                        ctrl = matched_rec.is_control_arm
                    role = role or matched_rec.control_role
                    status = status or matched_rec.condition_status
                    prof = prof or matched_rec.arm_profiled
                    arm_expr = matched_rec.antigen_expression_mode
                    if pmid in index.multi_arm_by_pmid:
                        study_has_pert = (
                            study_has_pert or index.multi_arm_by_pmid[pmid].has_perturbed_arms
                        )
                    elif _has_any_perturbed_token(it, its):
                        study_has_pert = True
                elif direct_conflict:
                    linkage = linkage or "multi_arm_ambiguous"
                    if pmid in index.multi_arm_by_pmid:
                        study_has_pert = (
                            study_has_pert or index.multi_arm_by_pmid[pmid].has_perturbed_arms
                        )
                elif pmid in index.single_arm_by_pmid:
                    srec = index.single_arm_by_pmid[pmid]
                    study_has_pert = study_has_pert or _has_any_perturbed_token(
                        srec.intervention_type, srec.intervention_types
                    )
                    if infer_study_level:
                        linkage = linkage or "single_arm_study"
                        arm_id = arm_id or srec.arm_id
                        it = srec.intervention_type
                        its = its or srec.intervention_types
                        if multi is None:
                            multi = srec.is_multi_factor
                        if ctrl is None:
                            ctrl = srec.is_control_arm
                        role = role or srec.control_role
                        status = status or srec.condition_status
                        prof = prof or srec.arm_profiled
                        arm_expr = srec.antigen_expression_mode
                    else:
                        linkage = linkage or "single_arm_unlinked"
                elif pmid in index.multi_arm_by_pmid:
                    msum = index.multi_arm_by_pmid[pmid]
                    study_has_pert = study_has_pert or msum.has_perturbed_arms
                    if infer_study_level and msum.homogeneous_record is not None:
                        hrec = msum.homogeneous_record
                        linkage = linkage or "homogeneous_multi_arm_study"
                        it = hrec.intervention_type
                        its = its or hrec.intervention_types
                        if multi is None:
                            multi = hrec.is_multi_factor
                        if ctrl is None:
                            ctrl = hrec.is_control_arm
                        role = role or hrec.control_role
                        status = status or hrec.condition_status
                        prof = prof or hrec.arm_profiled
                        arm_expr = hrec.antigen_expression_mode
                    else:
                        linkage = linkage or "multi_arm_ambiguous"
                else:
                    linkage = linkage or "unregistered_study"
            else:
                linkage = linkage or "unregistered_study"

        resolved_condition_id = condition_id or arm_id
        resolved_supported_conds = supported_conds or resolved_condition_id
        resolved_expr = obs_expr if obs_expr != "unknown" else arm_expr
        is_eng = resolved_expr in ENGINEERED_ANTIGEN_EXPRESSION_MODES
        is_unprof = prof == "false"
        is_pert = is_perturbed_intervention(it, its)
        is_unpert_ctrl = (
            it == "unperturbed_control" and ctrl is True and not is_unprof and not is_eng
        )

        arm_ids.append(arm_id)
        condition_ids.append(resolved_condition_id)
        supported_condition_id_lists.append(resolved_supported_conds)
        linkages.append(linkage)
        int_types.append(it)
        int_type_lists.append(its)
        multi_factors.append(multi)
        control_arms.append(ctrl)
        control_roles.append(role)
        cond_statuses.append(status)
        profileds.append(prof)
        study_perturbed_flags.append(study_has_pert)
        expr_modes.append(resolved_expr)
        engineered_flags.append(is_eng)
        perturbed_flags.append(is_pert)
        unperturbed_ctrl_flags.append(is_unpert_ctrl)
        unprofiled_flags.append(is_unprof)

    out = observations.copy()
    out["arm_id"] = arm_ids
    out["condition_id"] = condition_ids
    out["supported_condition_ids"] = supported_condition_id_lists
    out["arm_condition_linkage"] = linkages
    out["intervention_type"] = int_types
    out["intervention_types"] = int_type_lists
    out["is_multi_factor"] = pd.Series(multi_factors, index=out.index, dtype="boolean")
    out["is_control_arm"] = pd.Series(control_arms, index=out.index, dtype="boolean")
    out["control_role"] = control_roles
    out["condition_status"] = cond_statuses
    out["profiled"] = profileds
    out["arm_profiled"] = profileds
    out["study_has_perturbed_arms"] = pd.Series(study_perturbed_flags, index=out.index, dtype=bool)
    out["antigen_expression_mode"] = expr_modes
    out["is_engineered_antigen"] = pd.Series(engineered_flags, index=out.index, dtype=bool)
    out["is_perturbed_arm"] = pd.Series(perturbed_flags, index=out.index, dtype=bool)
    out["is_unperturbed_control_arm"] = pd.Series(
        unperturbed_ctrl_flags, index=out.index, dtype=bool
    )
    out["is_unprofiled_arm"] = pd.Series(unprofiled_flags, index=out.index, dtype=bool)
    out.attrs.update(observations.attrs)
    return out


def validate_condition_scope(condition_scope: str) -> str:
    """Validate and normalize *condition_scope* against :data:`VALID_CONDITION_SCOPES`."""
    norm = str(condition_scope).strip().lower()
    if norm not in VALID_CONDITION_SCOPES:
        valid = ", ".join(VALID_CONDITION_SCOPES)
        raise ValueError(f"Invalid condition_scope {condition_scope!r}; expected one of: {valid}")
    return norm


@overload
def filter_ms_conditions(
    observations: pd.DataFrame,
    *,
    condition_scope: str = "all",
    exclude_unprofiled: bool = True,
    infer_study_level: bool = True,
    return_rejected: Literal[False] = False,
) -> pd.DataFrame: ...


@overload
def filter_ms_conditions(
    observations: pd.DataFrame,
    *,
    condition_scope: str = "all",
    exclude_unprofiled: bool = True,
    infer_study_level: bool = True,
    return_rejected: Literal[True],
) -> tuple[pd.DataFrame, pd.DataFrame]: ...


def filter_ms_conditions(
    observations: pd.DataFrame,
    *,
    condition_scope: str = "all",
    exclude_unprofiled: bool = True,
    infer_study_level: bool = True,
    return_rejected: bool = False,
) -> pd.DataFrame | tuple[pd.DataFrame, pd.DataFrame]:
    """Filter MS observations by arm profiling, antigen expression, and perturbation scope.

    Parameters
    ----------
    observations
        Raw or already-enriched MS observation frame.
    condition_scope
        One of :data:`VALID_CONDITION_SCOPES`:

        - ``"all"`` (default): attach condition provenance and drop only
          explicitly unprofiled arms (when *exclude_unprofiled* is True).
        - ``"endogenous_only"``: also exclude engineered antigen sources
          (``exogenous_pulsed``, ``overexpressed_transgene``, ``minigene``).
        - ``"exclude_perturbed"``: also exclude observations linked to active or
          mixed perturbation arms (e.g. ``cytokine``, ``small_molecule_drug``,
          ``infection``, ``knockout``, ``transfection``, ``overexpression``,
          ``stimulation``, ``rescue``, ``mixed``).
        - ``"unperturbed_control_only"``: retain only affirmative baseline
          unperturbed control arms (``intervention_type == "unperturbed_control"``
          and ``is_control_arm == True`` and non-engineered expression).
    exclude_unprofiled
        Exclude rows resolving to ``arm_profiled == "false"`` (default True).
    infer_study_level
        Forwarded to :func:`enrich_ms_conditions` when enrichment is needed.
    return_rejected
        When True, return ``(kept, rejected)`` where *rejected* carries a
        ``rejection_reason`` column for audit tables.
    """
    scope = validate_condition_scope(condition_scope)
    if set(CONDITION_PROVENANCE_COLUMNS) <= set(observations.columns):
        enriched = observations.copy()
        enriched.attrs.update(observations.attrs)
    else:
        enriched = enrich_ms_conditions(observations, infer_study_level=infer_study_level)

    if enriched.empty:
        kept = enriched.reset_index(drop=True)
        kept.attrs.update(observations.attrs)
        if not return_rejected:
            return kept
        rejected = enriched.copy().reset_index(drop=True)
        rejected["rejection_reason"] = pd.Series(dtype=str)
        rejected.attrs.update(observations.attrs)
        return kept, rejected

    reasons = pd.Series("", index=enriched.index, dtype=object)

    if scope == "unperturbed_control_only":
        not_unpert = ~enriched["is_unperturbed_control_arm"].fillna(False).astype(bool)
        reasons = reasons.mask(not_unpert, "not_verified_unperturbed_control")

    if scope == "exclude_perturbed":
        is_pert = enriched["is_perturbed_arm"].fillna(False).astype(bool)
        reasons = reasons.mask(is_pert, "perturbed_ms_arm")

    if scope in {"endogenous_only", "exclude_perturbed", "unperturbed_control_only"}:
        is_eng = enriched["is_engineered_antigen"].fillna(False).astype(bool)
        if bool(is_eng.any()):
            eng_reasons = (
                enriched["antigen_expression_mode"]
                .astype("string")
                .fillna("")
                .str.strip()
                .str.lower()
                .map(_ENGINEERED_REJECTION_REASONS)
                .fillna("engineered_antigen")
            )
            reasons = reasons.mask(is_eng, eng_reasons)

    if exclude_unprofiled:
        is_unprof = enriched["is_unprofiled_arm"].fillna(False).astype(bool)
        reasons = reasons.mask(is_unprof, "unprofiled_arm")

    keep_mask = reasons.eq("")
    kept = enriched.loc[keep_mask].reset_index(drop=True)
    kept.attrs.update(observations.attrs)
    kept.attrs["condition_scope"] = scope

    if not return_rejected:
        return kept

    rejected = enriched.loc[~keep_mask].copy()
    rejected["rejection_reason"] = reasons.loc[~keep_mask].astype(str)
    rejected = rejected.reset_index(drop=True)
    rejected.attrs.update(observations.attrs)
    rejected.attrs["condition_scope"] = scope
    return kept, rejected


def annotate_condition_flags(
    observations: pd.DataFrame,
    *,
    matched_mask: pd.Series | None = None,
    perturbed_pmids: frozenset[str] = frozenset(),
) -> pd.DataFrame:
    """Derive Tsarina's condition summary flags from canonical arm-condition columns.

    Computes ``arm_profiled``, ``is_multi_factor``, ``study_has_perturbed_arms``,
    ``is_engineered_antigen``, ``is_perturbed_arm``,
    ``is_unperturbed_control_arm``, and ``is_unprofiled_arm`` from Hitlist's
    native ``OBSERVATION_ARM_LINKAGE_COLUMNS`` and ``antigen_expression_mode``.
    """
    out = observations.copy()
    if out.empty:
        out["arm_profiled"] = pd.Series(dtype=str)
        out["is_multi_factor"] = pd.Series(dtype="boolean")
        for col in (
            "study_has_perturbed_arms",
            "is_engineered_antigen",
            "is_perturbed_arm",
            "is_unperturbed_control_arm",
            "is_unprofiled_arm",
        ):
            out[col] = pd.Series(dtype=bool)
        out.attrs.update(observations.attrs)
        return out

    if matched_mask is not None:
        matched = matched_mask.reindex(out.index).fillna(False).astype(bool)
    elif "ms_evidence_status" in out.columns:
        matched = out["ms_evidence_status"].astype("string").eq("matched")
    else:
        matched = pd.Series(True, index=out.index, dtype=bool)

    profiled = (
        out["profiled"].astype("string").fillna("").str.strip().str.lower()
        if "profiled" in out.columns
        else out["arm_profiled"].astype("string").fillna("").str.strip().str.lower()
        if "arm_profiled" in out.columns
        else pd.Series("", index=out.index, dtype="string")
    )
    itype = (
        out["intervention_type"].astype("string").fillna("").str.strip().str.lower()
        if "intervention_type" in out.columns
        else pd.Series("", index=out.index, dtype="string")
    )
    itypes = (
        out["intervention_types"].astype("string").fillna("").str.strip().str.lower()
        if "intervention_types" in out.columns
        else pd.Series("", index=out.index, dtype="string")
    )
    ctrl = (
        out["is_control_arm"].fillna(False).astype(bool)
        if "is_control_arm" in out.columns
        else pd.Series(False, index=out.index, dtype=bool)
    )
    modes = (
        out["antigen_expression_mode"].astype("string").fillna("").str.strip().str.lower()
        if "antigen_expression_mode" in out.columns
        else pd.Series("", index=out.index, dtype="string")
    )
    pmids = (
        out["pmid"].astype("string").fillna("").str.strip()
        if "pmid" in out.columns
        else pd.Series("", index=out.index, dtype="string")
    )

    itype_list = itype.tolist()
    itypes_list = itypes.tolist()
    is_pert_series = pd.Series(
        [is_perturbed_intervention(str(it), str(its)) for it, its in zip(itype_list, itypes_list)],
        index=out.index,
        dtype=bool,
    )
    has_any_pert_series = pd.Series(
        [_has_any_perturbed_token(str(it), str(its)) for it, its in zip(itype_list, itypes_list)],
        index=out.index,
        dtype=bool,
    )

    is_eng = matched & modes.isin(ENGINEERED_ANTIGEN_EXPRESSION_MODES)
    is_unprof = matched & profiled.eq("false")
    is_pert = matched & is_pert_series
    is_unpert_ctrl = matched & itype.eq("unperturbed_control") & ctrl & ~is_unprof & ~is_eng
    study_pert = matched & (has_any_pert_series | pmids.isin(perturbed_pmids))

    has_intervention = (matched & (itype.ne("") | itypes.ne(""))).to_numpy(dtype=bool)
    is_multi = (itypes.str.contains(";", regex=False) | itype.eq("mixed")).to_numpy(dtype=bool)
    multi_flags = pd.Series(
        [bool(m) if h else pd.NA for m, h in zip(is_multi, has_intervention)],
        index=out.index,
        dtype="boolean",
    )

    out["arm_profiled"] = profiled.astype(str)
    out["is_multi_factor"] = multi_flags
    out["study_has_perturbed_arms"] = study_pert.astype(bool)
    out["is_engineered_antigen"] = is_eng.astype(bool)
    out["is_perturbed_arm"] = is_pert.astype(bool)
    out["is_unperturbed_control_arm"] = is_unpert_ctrl.astype(bool)
    out["is_unprofiled_arm"] = is_unprof.astype(bool)
    out.attrs.update(observations.attrs)
    return out


__all__ = [
    "ARM_CONDITION_LINKAGE_VALUES",
    "CONDITION_PROVENANCE_COLUMNS",
    "ENGINEERED_ANTIGEN_EXPRESSION_MODES",
    "PERTURBED_INTERVENTION_TYPES",
    "PHYSIOLOGICAL_SAFETY_INTERVENTION_TYPES",
    "VALID_CONDITION_SCOPES",
    "annotate_condition_flags",
    "clear_arm_condition_cache",
    "enrich_ms_conditions",
    "filter_ms_conditions",
    "is_perturbed_intervention",
    "validate_condition_scope",
]
