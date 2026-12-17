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

"""CTA x HLA pMHC panel matrices for off-the-shelf vaccine / TCR programs.

A panel is a matrix of CTA source proteins crossed with a population HLA
allele panel. Each (CTA, HLA) cell is filled by the best peptide-HLA candidate
that satisfies the configured public-MS evidence tier and prediction cutoff.

The default is MS-evidence-first: mono-allelic MS evidence is allowed the
least stringent prediction cutoff, multi-allelic sample-genotype evidence is
stricter, unrestricted MS evidence is stricter still, and prediction-only
candidates are excluded unless explicitly requested.

The output is a wide pivot table — CTA rows, HLA columns, peptide at the
intersection — plus an optional long format that preserves evidence tier,
MS provenance, percentile, presentation score, and affinity for downstream
filtering.

Typical usage::

    from tsarina.spanning import spanning_pmhc_set

    table = spanning_pmhc_set(
        cta_count=25,
        panel="global54_abc",
        lengths=(8, 9, 10, 11),
    )
"""

from __future__ import annotations

import re
import sys
import time
from collections import defaultdict
from collections.abc import Callable, Iterable, Mapping, Sequence
from functools import lru_cache
from pathlib import Path
from typing import Any, NotRequired, SupportsFloat, SupportsIndex, TextIO, TypedDict

import pandas as pd


class _CtaGroup(TypedDict):
    cta: str
    members: list[str]
    source_ctas: NotRequired[list[str]]


class _RawEvidenceBucket(TypedDict):
    ms_hit_count: int
    ms_alleles: set[str]
    ms_pmids: set[str]
    ms_samples: set[str]
    ms_in_cancer: bool
    ms_in_healthy_tissue: bool
    ms_restriction_evidence: set[str]
    ms_predicted_restriction_hit_count: int
    ms_intervention_types: set[str]
    ms_antigen_expression_modes: set[str]
    ms_perturbed_hit_count: int
    ms_engineered_hit_count: int


class _FinalizedEvidenceBucket(TypedDict):
    ms_hit_count: int
    ms_source_count: int
    ms_alleles: str
    ms_pmids: str
    ms_samples: str
    ms_in_cancer: bool
    ms_in_healthy_tissue: bool
    ms_restriction_evidence: str
    ms_predicted_restriction_hit_count: int
    ms_intervention_types: str
    ms_antigen_expression_modes: str
    ms_perturbed_hit_count: int
    ms_engineered_hit_count: int


class _TcgaPanelSummary(TypedDict):
    tcga_pan_prevalence_tpm_ge_1: float
    tcga_pan_prevalence_tpm_ge_5: float
    tcga_max_ptpm: float
    tcga_top_cancer_type: str


_DEFAULT_RANK_COLUMN = "tumor_prevalence_panel_score"
_DEFAULT_PANEL = "global54_abc"
_DEFAULT_LENGTHS = (8, 9, 10, 11)
_DEFAULT_CANCER_RNA_THRESHOLD = 2.0
_DEFAULT_CANCER_TYPE_PREVALENCE_FLOOR = 0.05
_DEFAULT_MONOALLELIC_MS_MAX_PERCENTILE = 2.0
_DEFAULT_SAMPLE_ALLELE_MS_MAX_PERCENTILE = 1.0
_DEFAULT_UNRESTRICTED_MS_MAX_PERCENTILE = 0.5
_DEFAULT_UNRESTRICTED_MS_MAX_AFFINITY_PERCENTILE = 1.0
_DEFAULT_PREDICTED_ONLY_MAX_PERCENTILE = 0.1
_DEFAULT_PEPTIDES_PER_CELL = 3

#: ``mhc_allele_provenance`` values whose ``mhc_allele_set`` carries a
#: sample-narrowed candidate set (donor's typed alleles, possibly
#: per-peptide attributed via paper supplements).  Both shapes feed the
#: same downstream "sample_allele_ms" evidence path.
#:
#: - ``sample_allele_match``: bag = donor's typed alleles from IEDB
#:   ``Host | MHC Types Present``.
#: - ``peptide_attribution``: bag = donor's typed alleles narrowed via
#:   per-peptide attribution from a paper supplement (hitlist#45,
#:   e.g. Sarkizova 2020 patient tumor cohort).  Strictly more specific
#:   than ``sample_allele_match`` — same shape, narrower set.
#:
#: hitlist's ``MHC_ALLELE_PROVENANCE_VALUES`` is the authoritative vocabulary
#: (hitlist#419); the values it carries that are absent here are deliberately
#: not sample-narrowed — ``exact`` needs no candidate bag, and
#: ``pmid_class_pool`` / ``pmid_locus_pool`` / ``pmid_serotype_pool`` and
#: ``unmatched`` do not identify a donor. Locus/serotype matches and
#: ``haplotype_roster`` carry sample candidate sets, not observed restrictions.
#: ``tests/test_hitlist_vocabularies.py`` fails if that partition drifts, so a
#: new upstream provenance cannot be silently misclassified here.
#: See pirl-unc/tsarina#62.
_SAMPLE_NARROWED_PROVENANCES: frozenset[str] = frozenset(
    {
        "sample_allele_match",
        "peptide_attribution",
        "peptide_locus_match",
        "sample_locus_match",
        "peptide_serotype_match",
        "sample_serotype_match",
        "haplotype_roster",
        "curated_sample_typing",
        "reference_cell_line_genotype",
        "reference_strain_genotype",
    }
)

#: ``mhc_allele_set_completeness`` values (hitlist>=2.71, #1053/#1055/#37) that
#: denote multi-donor cohort pools or over-diploid typing dumps rather than an
#: individual sample's genotype. Includes the pre-2.71 alias
#: ``study_pool_over_diploid`` for legacy Parquet files.
_NON_SAMPLE_GENOTYPE_COMPLETENESS: frozenset[str] = frozenset(
    {
        "pooled_or_over_diploid",
        "study_pool_over_diploid",
        "untyped",
    }
)

#: Completeness values unsuitable for best-of-haplotype deconvolution in
#: ``spanning_pmhc_set``: cohort pools do not identify a donor, and
#: ``partial_subset`` samples (e.g. A2+-screened donors under pan-class IP) omit
#: co-expressed donor alleles that could actually have presented the peptide.
_INCOMPLETE_DECONVOLUTION_COMPLETENESS: frozenset[str] = (
    _NON_SAMPLE_GENOTYPE_COMPLETENESS | frozenset({"partial_subset"})
)


def _row_get(row: object, col: str, default: object = "") -> object:
    get_fn = getattr(row, "get", None)
    if callable(get_fn):
        return get_fn(col, default)
    return default


def _row_get_or_attr(row: object, col: str, default: object = "") -> object:
    get_fn = getattr(row, "get", None)
    if callable(get_fn):
        return get_fn(col, default)
    return getattr(row, col, default)


def _row_allele_set_completeness(row: object) -> str:
    """Return normalized ``mhc_allele_set_completeness`` (or legacy ``mhc_bag_completeness``)."""
    for col in ("mhc_allele_set_completeness", "mhc_bag_completeness"):
        raw = _row_get_or_attr(row, col, "")
        if raw is None or (not isinstance(raw, str) and bool(pd.isna(raw))):
            continue
        text = str(raw).strip().lower()
        if text and text != "nan":
            return text
    return ""


def _has_usable_sample_allele_set(row: object, *, allow_partial_subset: bool = False) -> bool:
    """Whether *row*'s ``mhc_allele_set`` represents a usable single-sample genotype.

    Checks both ``mhc_allele_provenance`` (must be sample-narrowed rather than a
    study pool) and ``mhc_allele_set_completeness`` (hitlist>=2.71):
    ``pooled_or_over_diploid`` cohort pools are always excluded; ``partial_subset``
    is excluded for best-of-haplotype deconvolution unless *allow_partial_subset*
    is True (used by affinity-threshold support without a best-of-haplotype gate).
    Missing/blank completeness values stay allowed for legacy or synthetic rows.
    """
    provenance = str(_row_get(row, "mhc_allele_provenance", "")).strip()
    if provenance not in _SAMPLE_NARROWED_PROVENANCES:
        return False
    completeness = _row_allele_set_completeness(row)
    if not completeness:
        return True
    blocked = (
        _NON_SAMPLE_GENOTYPE_COMPLETENESS
        if allow_partial_subset
        else _INCOMPLETE_DECONVOLUTION_COMPLETENESS
    )
    return completeness not in blocked


def _row_restriction_evidence_code(row: object) -> str:
    """Return stripped ``mhc_restriction_evidence_code`` (hitlist#1064) when present."""
    for col in ("mhc_restriction_evidence_code", "restriction_evidence_code"):
        raw = _row_get_or_attr(row, col, "")
        if raw is None or (not isinstance(raw, str) and bool(pd.isna(raw))):
            continue
        text = str(raw).strip()
        if text and text.lower() != "nan":
            return text
    return ""


def _row_restriction_evidence(row: object) -> str:
    """Return normalized ``restriction_evidence`` (``monoallelic``/``experimental``/``predicted``/``unknown``).

    Honors curated ``is_monoallelic=True`` first, then Hitlist's
    ``restriction_evidence`` column, and falls back to ``is_predicted_restriction``
    and IEDB's ``mhc_restriction_evidence_code`` (hitlist#1064) so upstream
    statistically-inferred restrictions are consistently recognized.
    """
    is_mono = _is_truthy(_row_get(row, "is_monoallelic", False))
    if is_mono:
        return "monoallelic"

    raw = _row_get(row, "restriction_evidence", "")
    ev = ""
    if raw is not None and (isinstance(raw, str) or not bool(pd.isna(raw))):
        text = str(raw).strip().lower()
        if text and text != "nan":
            ev = text
    if ev in {"monoallelic", "experimental", "predicted"}:
        return ev

    if _is_truthy(_row_get(row, "is_predicted_restriction", False)):
        return "predicted"

    code = _row_restriction_evidence_code(row).lower()
    if code:
        if code.startswith("statistically inferred") or "prediction" in code:
            return "predicted"
        if code == "single allele present":
            return "monoallelic"

    return ev


def _is_predicted_restriction_row(row: object) -> bool:
    """Whether *row*'s named ``mhc_restriction`` came from upstream computational prediction.

    Curated monoallelic observations (``is_monoallelic=True``) always take
    precedence and return ``False``.
    """
    if _is_truthy(_row_get(row, "is_monoallelic", False)):
        return False
    if _is_truthy(_row_get(row, "is_predicted_restriction", False)):
        return True
    return _row_restriction_evidence(row) == "predicted"


def _compact_cta_name(value: object) -> str:
    return "".join(ch for ch in str(value).upper() if ch.isalnum())


_CTAG1_GROUP_LABEL = "CTAG1A/CTAG1B"
_CTAG1_ALIASES = {
    "NYESO1",
    "NYESO",
    "CTAG1",
    "CTAG1A",
    "CTAG1B",
    "CTAG1AB",
    "CTAG1ACTAG1B",
    "CTAG1BCTAG1A",
}
#: XAGE1A and XAGE1B (ENSG00000204379 / ENSG00000204382) encode the *identical*
#: 81-aa XAGE-1 protein, so they are a single antigen at the pMHC level — group
#: them like CTAG1A/CTAG1B (NY-ESO-1).  XAGE1C/D/E are Ensembl synonyms of
#: XAGE1B; GAGED2 is the legacy symbol.
_XAGE1_GROUP_LABEL = "XAGE1A/XAGE1B"
_XAGE1_ALIASES = {
    "XAGE1",
    "XAGE1A",
    "XAGE1B",
    "XAGE1C",
    "XAGE1D",
    "XAGE1E",
    "XAGE1AB",
    "XAGE1AXAGE1B",
    "XAGE1BXAGE1A",
    "GAGED2",
}
#: SSX4 (ENSG00000268009) and SSX4B (ENSG00000269791) are two distinct chrX loci
#: that encode the *identical* 188-aa (and 153-aa) SSX4 protein — the same
#: situation as CTAG1A/CTAG1B (NY-ESO-1) and XAGE1A/XAGE1B.  They are one antigen
#: at the pMHC level, so group them to avoid double-counting identical peptides.
#: HGNC names the primary locus ``SSX4`` (not ``SSX4A``); ``SSX4A`` is accepted as
#: a non-standard alias since the symmetric A/B naming is a plausible expectation.
_SSX4_GROUP_LABEL = "SSX4/SSX4B"
_SSX4_ALIASES = {
    "SSX4",
    "SSX4A",
    "SSX4B",
    "SSX4AB",
    "SSX4SSX4B",
    "SSX4BSSX4",
}
#: MAGEA2 (ENSG00000268606) and MAGEA2B (ENSG00000183305) likewise encode the
#: identical 314-aa MAGE-A2 protein at distinct chrX loci.  ``MAGEA2A`` is an
#: HGNC-listed alias of MAGEA2.  Grouped for the same pMHC-dedup reason; note the
#: pair is subject to the non-MAGEA4 MAGE-family exclusion only when requested.
_MAGEA2_GROUP_LABEL = "MAGEA2/MAGEA2B"
_MAGEA2_ALIASES = {
    "MAGEA2",
    "MAGEA2A",
    "MAGEA2B",
    "MAGEA2AB",
    "MAGEA2MAGEA2B",
    "MAGEA2BMAGEA2",
}
_DEFAULT_SELECTION_ALLOWLIST = ("PRAME", _CTAG1_GROUP_LABEL, "MAGEA4")
_DEFAULT_VITAL_TISSUE_MAX_NTPM = None
_DEFAULT_EXCLUDE_NON_MAGEA4_MAGE_FAMILY = False
_DEFAULT_GROUP_IDENTICAL_CTA_PMHCS = True
_DEFAULT_GROUP_IDENTICAL_CTA_PEPTIDE_SETS = True
_DEFAULT_ANNOTATE_NETMHCPAN_AFFINITY = False

#: Curated non-symbol aliases for the anchor groups (NY-ESO-1, GAGED2, the
#: XAGE1C-E Ensembl synonyms, …) — preserved verbatim and overlaid last so anchor
#: resolution is byte-identical to the hand-maintained map.
_ANCHOR_ALIASES: dict[str, str] = {
    **dict.fromkeys(_CTAG1_ALIASES, _CTAG1_GROUP_LABEL),
    **dict.fromkeys(_XAGE1_ALIASES, _XAGE1_GROUP_LABEL),
    **dict.fromkeys(_SSX4_ALIASES, _SSX4_GROUP_LABEL),
    **dict.fromkeys(_MAGEA2_ALIASES, _MAGEA2_GROUP_LABEL),
}


def _load_proteoform_groups() -> dict[str, tuple[str, ...]]:
    """Identical-protein CGA groups (``{label: member symbols}``).

    Loaded from current OncoRef selected protein entities and their member genes.
    oncoref is a required dependency, so a local mirror/fallback would only
    create a second definition that can drift.
    """
    from .cta_selection import selection_proteoform_groups

    return selection_proteoform_groups()


@lru_cache(maxsize=1)
def _proteoform_display_symbols() -> dict[str, str]:
    """``{members label -> preferred display symbol}`` from oncoref.

    ``proteoform_symbol`` returns the curated alias where one exists
    (``CTAG1A/CTAG1B`` -> ``NY-ESO-1``) and the prefix-contracted members
    otherwise (``XAGE1A/XAGE1B`` -> ``XAGE1A/B``).  Only groups oncoref
    actually registers are in here: an ad-hoc runtime grouping must not
    be contracted (see :func:`_cta_group_label`).
    """
    from oncoref.proteoforms import proteoform_symbol

    return {label: proteoform_symbol(label) for label in _CTA_GROUPS}


def _build_group_alias_map(groups: dict[str, tuple[str, ...]]) -> dict[str, str]:
    """Compact alias -> group label. Auto-generates each group's label, its
    oncoref display symbol, and its member symbols, then overlays the curated
    anchor aliases so NY-ESO-1 / GAGED2 / etc. still resolve. Members are
    disjoint across identical-protein groups, so the auto-generated keys don't
    collide.

    Registering the display symbol is what lets panel's own output round-trip
    back in as ``--ctas``: 9 of the 17 groups print a symbol whose compact form
    (``CGB3/5/8`` -> ``CGB358``, ``GAGE12C/D/E`` -> ``GAGE12CDE``) matches
    neither the members label nor any member, and the 8 that do work only
    coincide with a curated anchor alias.
    """
    out: dict[str, str] = {}
    for label, members in groups.items():
        out[_compact_cta_name(label)] = label
        for member in members:
            out[_compact_cta_name(member)] = label
    for label, symbol in _proteoform_display_symbols().items():
        out.setdefault(_compact_cta_name(symbol), label)
    out.update(_ANCHOR_ALIASES)
    return out


_CTA_GROUPS: dict[str, tuple[str, ...]] = _load_proteoform_groups()

#: Compact (uppercase-alphanumeric) alias -> grouped CTA label.  Single source of
#: truth for resolving NY-ESO-1 / XAGE1 / SSX4 / CT47A / … names to their
#: identical-protein group.
_GROUP_ALIAS_TO_LABEL: dict[str, str] = _build_group_alias_map(_CTA_GROUPS)

_VITAL_TISSUE_RNA_COLUMNS: tuple[str, ...] = (
    "rna_brain_max_ntpm",
    "rna_heart_max_ntpm",
    "rna_lung_max_ntpm",
    "rna_liver_max_ntpm",
    "rna_pancreas_max_ntpm",
)
# Vital-organ MS tissue vocabulary now lives in tiers.py (public, shared with
# downstream consumers); keep the private alias for internal use here.
from .tiers import VITAL_TISSUE_MS_NAMES as _VITAL_TISSUE_MS_NAMES  # noqa: E402

_MS_SOURCE_FLAG_DEFAULTS: dict[str, bool] = {
    "src_cancer": False,
    "src_healthy_tissue": False,
    "src_healthy_reproductive": False,
    "src_healthy_thymus": False,
    "src_ebv_lcl": False,
}

_LIVE_MS_COUNT_COLUMNS: tuple[str, ...] = (
    "ms_peptide_count",
    "ms_cancer_peptide_count",
    "ms_ebv_lcl_peptide_count",
    "ms_healthy_somatic_peptide_count",
    "ms_healthy_reproductive_peptide_count",
    "ms_healthy_thymus_peptide_count",
    "ms_healthy_somatic_tissue_count",
    "ms_cta_exclusive_peptide_count",
    "ms_cta_exclusive_cancer_peptide_count",
    "ms_cta_exclusive_healthy_somatic_peptide_count",
    "ms_cta_exclusive_healthy_reproductive_peptide_count",
    "ms_cta_exclusive_healthy_thymus_peptide_count",
)

_EVIDENCE_TIER_RANKS: dict[str, int] = {
    "monoallelic_ms": 0,
    "sample_allele_ms": 1,
    "unrestricted_ms": 2,
    "predicted_only": 3,
}

_LONG_OUTPUT_COLUMNS: tuple[str, ...] = (
    "cta",
    "cta_members",
    "allele",
    "peptide",
    "length",
    "evidence_tier",
    "ms_hit_count",
    "ms_source_count",
    "ms_alleles",
    "ms_pmids",
    "ms_samples",
    "ms_in_cancer",
    "ms_in_healthy_tissue",
    "ms_restriction_evidence",
    "ms_predicted_restriction_hit_count",
    "ms_intervention_types",
    "ms_antigen_expression_modes",
    "ms_perturbed_hit_count",
    "ms_engineered_hit_count",
    "ms_detectability_note",
    "unsafe_near_self_1mm_pct",
    "clinical_cleared_epitope",
    "cta_safety_note",
    "presentation_percentile",
    "presentation_score",
    "affinity_nm",
    "affinity_percentile",
    "netmhcpan_affinity_nm",
    "netmhcpan_affinity_percentile",
)

_PMHC_SIGNATURE_COLUMNS: tuple[str, ...] = (
    "allele",
    "peptide",
    "length",
    "evidence_tier",
    "ms_hit_count",
    "ms_source_count",
    "ms_alleles",
    "ms_pmids",
    "ms_samples",
    "peptide_rank_in_cell",
)

_INTERNAL_SELECTED_COLUMNS: tuple[str, ...] = (
    "cta_peptide_set_label",
    "cta_peptide_set_members",
)


def spanning_pmhc_set(
    cta_count: int = 25,
    cta_rank_by: str = _DEFAULT_RANK_COLUMN,
    ctas: Iterable[str] | None = None,
    cancer_rna_threshold: float = _DEFAULT_CANCER_RNA_THRESHOLD,
    cancer_type_prevalence_floor: float = _DEFAULT_CANCER_TYPE_PREVALENCE_FLOOR,
    min_restriction_confidence: Iterable[str] | None = None,
    restriction_levels: Iterable[str] | None = None,
    selection_allowlist: Iterable[str] | None = _DEFAULT_SELECTION_ALLOWLIST,
    exclude_vital_tissue_expression: bool = True,
    vital_tissue_max_ntpm: float | None = _DEFAULT_VITAL_TISSUE_MAX_NTPM,
    exclude_non_magea4_mage_family: bool = _DEFAULT_EXCLUDE_NON_MAGEA4_MAGE_FAMILY,
    alleles: Iterable[str] | None = None,
    panel: str | None = _DEFAULT_PANEL,
    lengths: tuple[int, ...] = _DEFAULT_LENGTHS,
    ensembl_release: int = 112,
    require_cta_exclusive: bool = True,
    predictor: str = "mhcflurry",
    monoallelic_ms_max_percentile: float = _DEFAULT_MONOALLELIC_MS_MAX_PERCENTILE,
    sample_allele_ms_max_percentile: float = _DEFAULT_SAMPLE_ALLELE_MS_MAX_PERCENTILE,
    unrestricted_ms_max_percentile: float = _DEFAULT_UNRESTRICTED_MS_MAX_PERCENTILE,
    unrestricted_ms_max_affinity_percentile: float
    | None = _DEFAULT_UNRESTRICTED_MS_MAX_AFFINITY_PERCENTILE,
    include_predicted_only: bool = False,
    predicted_only_max_percentile: float = _DEFAULT_PREDICTED_ONLY_MAX_PERCENTILE,
    max_percentile: float | None = None,
    peptides_per_cell: int = _DEFAULT_PEPTIDES_PER_CELL,
    group_identical_cta_pmhcs: bool = _DEFAULT_GROUP_IDENTICAL_CTA_PMHCS,
    group_identical_cta_peptide_sets: bool = _DEFAULT_GROUP_IDENTICAL_CTA_PEPTIDE_SETS,
    annotate_netmhcpan_affinity: bool = _DEFAULT_ANNOTATE_NETMHCPAN_AFFINITY,
    iedb_path: str | Path | None = None,
    cedar_path: str | Path | None = None,
    evidence_package: str | Path | None = None,
    output_format: str = "wide",
    proteoform_labels: str = "symbol",
    include_empty_ctas: bool | None = None,
    on_progress: Callable[[str], None] | None = None,
    progress_bar: bool = False,
    score_chunk_size: int | None = None,
    progress_file: TextIO | None = None,
    screen_near_self_1mm: bool = False,
    max_near_self_1mm_matches: int | None = None,
    near_self_background: str = "Unsafe",
    near_self_background_proteins: pd.DataFrame | dict[str, str] | Iterable[str] | None = None,
    ms_condition_scope: str = "endogenous_only",
) -> pd.DataFrame:
    """Build a CTA x HLA pMHC panel matrix.

    Parameters
    ----------
    cta_count
        Number of downstream non-empty CTAs to include when ``ctas`` is not
        supplied. Automatic selection scans lower-ranked candidates as needed
        to backfill CTAs that produce no selected pMHCs. Passing
        ``include_empty_ctas=True`` restores the audit view of the top
        ``cta_count`` ranked candidates, including failures.
    cta_rank_by
        Column used to rank candidates. Default
        ``"tumor_prevalence_panel_score"`` combines bundled HPA cancer RNA
        sample prevalence and cancer-type breadth. Public-MS support is then
        recomputed from the current hitlist observations index for each
        candidate batch before scoring; packaged gene-level MS count snapshots
        are not used for automatic panel construction. Falls back to
        alphabetical ``Symbol`` order when a non-MS rank column is missing or all-NaN.
    ctas
        Explicit list of gene symbols.  Overrides ``cta_count`` /
        ``cta_rank_by``. Genes outside oncoref's canonical CTA set are
        silently dropped.  Note: ``min_restriction_confidence`` and
        ``restriction_levels`` gates do **not** apply on this path —
        the explicit list wins verbatim.
    cancer_rna_threshold
        HPA cancer RNA pTPM threshold used to compute the default tumor
        prevalence rank. Default 2.0.
    cancer_type_prevalence_floor
        Minimum fraction of samples in a cancer type above
        ``cancer_rna_threshold`` for that cancer type to count toward tumor
        breadth. Default 0.05 (5%).
    min_restriction_confidence
        Allowed ``restriction_confidence`` bins (e.g. ``("HIGH",
        "MODERATE")``). Default ``None`` leaves current admission unchanged.
        When requested, applied with live MS before final selection.
        CTAs in ``selection_allowlist`` bypass this gate.
    restriction_levels
        Optional set of ``restriction`` values to keep (e.g.
        ``("TESTIS", "PLACENTAL")``).  ``None`` (default) keeps all.
    selection_allowlist
        CTA names allowed through automatic safety/confidence gates. Defaults
        to clinically anchored CTAs ``("PRAME", "CTAG1A/CTAG1B",
        "MAGEA4")``. Aliases such as ``"NY-ESO-1"``, ``"MAGE-A4"``,
        and ``"CTAG1B"`` are normalized.
    exclude_vital_tissue_expression
        If True (default), automatic CTA selection excludes genes with RNA
        above ``vital_tissue_max_ntpm`` or unique public healthy-MS
        observations in brain/CNS/cerebellum, heart, lung, liver, or pancreas,
        unless the CTA is in ``selection_allowlist``.
    vital_tissue_max_ntpm
        Optional maximum RNA nTPM in vital tissues. Default ``None`` disables
        this historical HPA gate; the downstream healthy-MS screen remains.
    exclude_non_magea4_mage_family
        If True (default False), automatic CTA selection excludes MAGE-family targets
        other than ``MAGEA4`` unless the target is in ``selection_allowlist``.
        Explicit ``ctas`` always win and bypass this gate.
    alleles
        Explicit allele list.  Overrides ``panel``.
    panel
        Named panel from :mod:`tsarina.alleles`.  Default
        ``"global54_abc"`` (54 globally broad HLA-A/B/C alleles
        constrained to MHCflurry affinity percentile-rank calibrated alleles
        and augmented with CTA-MS supported alleles).
    lengths
        Peptide lengths (default 8-11-mers for MHC class I).
    ensembl_release
        Ensembl release for peptide enumeration (default 112).
    require_cta_exclusive
        If True (default), use :func:`tsarina.peptides.cta_exclusive_peptides`
        — peptides that do NOT appear in any non-CTA protein.  Set False
        to fall back to :func:`tsarina.peptides.cta_peptides` (all CTA
        k-mers, no exclusivity gate).
    predictor
        mhctools predictor key.  ``"mhcflurry"`` (default), ``"netmhcpan"``,
        or ``"netmhcpan_el"``.
    monoallelic_ms_max_percentile
        Maximum percentile for a peptide-HLA candidate with mono-allelic
        MS support for that allele. Default 2.0.
    sample_allele_ms_max_percentile
        Maximum percentile for a candidate observed in a multi-allelic sample
        whose genotype contains the HLA allele and whose predicted percentile
        is best among that sample's alleles. Default 1.0.
    unrestricted_ms_max_percentile
        Maximum percentile for a candidate whose peptide has MS evidence but
        no usable allele assignment. Default 0.5.
    include_predicted_only
        If True, allow prediction-only candidates. They are ranked below all
        MS-supported candidates and therefore only fill otherwise-empty cells.
        Default False.
    predicted_only_max_percentile
        Maximum percentile for prediction-only candidates when enabled.
        Default 0.1.
    max_percentile
        Deprecated compatibility shortcut. When supplied, sets all three
        MS-supported tier cutoffs to the same value. It does not enable or
        relax prediction-only candidates.
    peptides_per_cell
        Maximum number of ranked peptides to keep for each CTA x HLA cell.
        Default 3. Candidates are ranked by MS source count first, then
        MS hit count, then prediction percentile.
    group_identical_cta_pmhcs
        If True (default), non-empty CTAs with identical final selected pMHC
        rows are collapsed into one output target. The long output preserves
        semicolon-separated source labels in ``cta_members``.
    group_identical_cta_peptide_sets
        If True (default), non-empty CTAs whose enumerated peptide sets are
        identical are collapsed before final pMHC-signature grouping. This
        combines paralog targets such as XAGE/PAGE family members when they
        genuinely present the same CTA-exclusive peptide set.
    annotate_netmhcpan_affinity
        If True, run a NetMHCpan binding-affinity pass on selected pMHC rows
        and add ``netmhcpan_affinity_nm`` plus
        ``netmhcpan_affinity_percentile``. This is opt-in because NetMHCpan is
        an external dependency and slower than the default MHCflurry path.
    iedb_path, cedar_path
        Optional explicit raw public-MS files. Defaults use hitlist's cached
        observations path.
    output_format
        ``"wide"`` (default) — pivot with CTA rows, allele columns, and
        the chosen peptide as the cell value.
        ``"long"`` — one row per filled cell with peptide, length,
        percentile, score, and affinity columns.
    proteoform_labels
        How to label identical-protein CTA groups in the output.
        ``"symbol"`` (default) uses oncoref's preferred symbol -- a curated
        alias where one exists (``NY-ESO-1``), else the prefix-contracted
        members (``XAGE1A/B``) -- matching what
        :func:`tsarina.personalize.personalized_targets` reports.
        ``"members"`` keeps the full sorted members label
        (``CTAG1A/CTAG1B``) for callers with scripts keyed on it.
        Selection, filtering and grouping are unaffected either way, and
        both spellings remain valid ``ctas`` / ``selection_allowlist``
        input.
    include_empty_ctas
        Whether to keep CTA rows with no selected pMHCs after peptide,
        exclusivity, public-MS, and prediction gates. ``None`` (default)
        keeps explicit ``ctas`` requests verbatim but hides empty rows for
        automatic top-N selection.
    on_progress
        Optional callable invoked with a human-readable status string at
        each pipeline stage.  Used by the CLI handler to emit
        stderr progress lines on multi-minute runs; library callers
        leave it ``None`` (default) for silent operation.  The library
        itself never prints — it only formats messages and hands them
        to the callback.
    progress_bar
        If True, score alleles in chunks and render a tqdm progress bar for
        the scoring stage. Default False so library calls remain quiet.
    score_chunk_size
        Number of HLA alleles per scoring chunk when ``progress_bar`` is
        enabled. Defaults to one full allele batch for MHCflurry, since
        allele chunking repeats its allele-independent processing model pass,
        and one allele per chunk for other predictors.
    progress_file
        File handle for tqdm progress bars. Defaults to ``sys.stderr`` when
        ``progress_bar`` is True.

    Returns
    -------
    pd.DataFrame
        Wide pivot or long table per ``output_format``.

    Raises
    ------
    ValueError
        If neither ``alleles`` nor ``panel`` is supplied, or if
        ``output_format`` is unrecognized.
    ImportError
        If the scoring backend (topiary + mhctools + chosen predictor)
        is not installed.
    """
    if output_format not in ("wide", "long"):
        raise ValueError(f"output_format must be 'wide' or 'long', got {output_format!r}")
    if proteoform_labels not in ("symbol", "members"):
        raise ValueError(
            f"proteoform_labels must be 'symbol' or 'members', got {proteoform_labels!r}"
        )
    if cta_count < 1:
        raise ValueError(f"cta_count must be >= 1, got {cta_count!r}")
    if peptides_per_cell < 1:
        raise ValueError(f"peptides_per_cell must be >= 1, got {peptides_per_cell!r}")
    from .ms_conditions import validate_condition_scope

    norm_ms_condition_scope = validate_condition_scope(ms_condition_scope)
    keep_empty_ctas = ctas is not None if include_empty_ctas is None else include_empty_ctas

    if max_percentile is not None:
        monoallelic_ms_max_percentile = max_percentile
        sample_allele_ms_max_percentile = max_percentile
        unrestricted_ms_max_percentile = max_percentile

    from .version import __version__

    _report_progress(on_progress, f"tsarina v{__version__}")

    allele_list = _resolve_alleles(alleles, panel)
    frequency_audit = _frequency_audit_for_alleles(allele_list)
    allele_frequencies = _frequencies_from_audit(frequency_audit, allele_list)
    allele_frequency_sources = _frequency_sources_from_audit(frequency_audit, allele_list)
    if alleles is None:
        allele_list = _order_alleles_by_frequency(allele_list, allele_frequencies)
    automatic_backfill = ctas is None and not keep_empty_ctas
    cta_candidates = _resolve_ctas(
        ctas=ctas,
        cta_count=None if automatic_backfill else cta_count,
        cta_rank_by=cta_rank_by,
        cancer_rna_threshold=cancer_rna_threshold,
        cancer_type_prevalence_floor=cancer_type_prevalence_floor,
        min_restriction_confidence=min_restriction_confidence,
        restriction_levels=restriction_levels,
        selection_allowlist=selection_allowlist,
        exclude_vital_tissue_expression=exclude_vital_tissue_expression,
        vital_tissue_max_ntpm=vital_tissue_max_ntpm,
        exclude_non_magea4_mage_family=exclude_non_magea4_mage_family,
    )
    cta_rank_values = _cta_rank_values(
        cta_candidates,
        cta_rank_by,
        cancer_rna_threshold=cancer_rna_threshold,
        cancer_type_prevalence_floor=cancer_type_prevalence_floor,
    )

    cta_input_text = (
        f"up to {cta_count} non-empty CTAs from {len(cta_candidates)} ranked candidates"
        if automatic_backfill
        else f"{len(cta_candidates)} CTAs"
    )
    _report_progress(
        on_progress,
        f"Panel inputs: {cta_input_text} x {len(allele_list)} HLA alleles; "
        f"lengths {','.join(str(length) for length in lengths)}; "
        f"keeping up to {peptides_per_cell} peptides per CTA x HLA cell.",
    )

    if not cta_candidates or not allele_list:
        output_cta_list, empty_ctas = _output_cta_list(
            cta_candidates,
            _empty_selected_frame(),
            include_empty_ctas=keep_empty_ctas,
        )
        return _empty_output(
            output_cta_list,
            allele_list,
            output_format,
            allele_frequencies,
            cta_rank_values,
            allele_frequency_sources,
            frequency_audit,
            input_cta_list=cta_candidates,
            empty_ctas=empty_ctas,
            include_empty_ctas=keep_empty_ctas,
            ensembl_release=ensembl_release,
        )

    cutoffs = {
        "monoallelic_ms": monoallelic_ms_max_percentile,
        "sample_allele_ms": sample_allele_ms_max_percentile,
        "unrestricted_ms": unrestricted_ms_max_percentile,
        "predicted_only": predicted_only_max_percentile,
    }
    selected_frames: list[pd.DataFrame] = []
    processed_cta_list: list[str] = []
    batch_size = cta_count if automatic_backfill else len(cta_candidates)
    batch_size = max(1, batch_size)

    for start in range(0, len(cta_candidates), batch_size):
        batch_ctas = cta_candidates[start : start + batch_size]
        processed_cta_list.extend(batch_ctas)
        if automatic_backfill:
            _report_progress(
                on_progress,
                f"Evaluating CTA candidates {start + 1}-{start + len(batch_ctas)} "
                f"of {len(cta_candidates)} for downstream backfill...",
            )

        batch_selected = _select_cta_batch(
            cta_list=batch_ctas,
            allele_list=allele_list,
            lengths=lengths,
            ensembl_release=ensembl_release,
            require_cta_exclusive=require_cta_exclusive,
            iedb_path=iedb_path,
            cedar_path=cedar_path,
            evidence_package=evidence_package,
            predictor=predictor,
            cutoffs=cutoffs,
            unrestricted_ms_max_affinity_percentile=unrestricted_ms_max_affinity_percentile,
            include_predicted_only=include_predicted_only,
            peptides_per_cell=peptides_per_cell,
            enforce_live_ms_safety=ctas is None,
            min_restriction_confidence=min_restriction_confidence,
            selection_allowlist=selection_allowlist,
            exclude_vital_tissue_expression=exclude_vital_tissue_expression,
            group_identical_cta_peptide_sets=group_identical_cta_peptide_sets,
            on_progress=on_progress,
            progress_bar=progress_bar,
            score_chunk_size=score_chunk_size,
            progress_file=progress_file,
            ms_condition_scope=norm_ms_condition_scope,
        )
        if not batch_selected.empty:
            selected_frames.append(batch_selected)

        selected_so_far = (
            pd.concat(selected_frames, ignore_index=True)
            if selected_frames
            else _empty_selected_frame()
        )
        nonempty_ctas = _nonempty_ctas_in_order(processed_cta_list, selected_so_far)
        if automatic_backfill:
            nonempty_cta_groups, _ = _cta_group_order(
                nonempty_ctas,
                selected_so_far,
                group_identical_cta_pmhcs=group_identical_cta_pmhcs,
                group_identical_cta_peptide_sets=group_identical_cta_peptide_sets,
            )
            _report_progress(
                on_progress,
                f"Backfill status: {len(nonempty_cta_groups)}/{cta_count} non-empty CTA targets.",
            )
            if len(nonempty_cta_groups) >= cta_count:
                break

    selected = (
        pd.concat(selected_frames, ignore_index=True)
        if selected_frames
        else _empty_selected_frame()
    )
    if automatic_backfill:
        nonempty_ctas = _nonempty_ctas_in_order(processed_cta_list, selected)
        grouped_cta_list, cta_groups = _cta_group_order(
            nonempty_ctas,
            selected,
            group_identical_cta_pmhcs=group_identical_cta_pmhcs,
            group_identical_cta_peptide_sets=group_identical_cta_peptide_sets,
        )
        output_cta_list = grouped_cta_list[:cta_count]
        output_cta_set = _cta_group_source_set(cta_groups[:cta_count])
        nonempty_cta_set = set(nonempty_ctas)
        empty_ctas = [cta for cta in processed_cta_list if cta not in nonempty_cta_set]
        selected = selected[selected["cta"].isin(output_cta_set)].reset_index(drop=True)
        cta_groups = cta_groups[:cta_count]
    else:
        ungrouped_output_cta_list, empty_ctas = _output_cta_list(
            processed_cta_list,
            selected,
            include_empty_ctas=keep_empty_ctas,
        )
        output_cta_list, cta_groups = _cta_group_order(
            ungrouped_output_cta_list,
            selected,
            group_identical_cta_pmhcs=group_identical_cta_pmhcs,
            group_identical_cta_peptide_sets=group_identical_cta_peptide_sets,
        )
        selected = selected[selected["cta"].isin(_cta_group_source_set(cta_groups))].reset_index(
            drop=True
        )
    selected = _apply_cta_groups(selected, cta_groups)
    cta_rank_values = _cta_rank_values_with_groups(cta_rank_values, cta_groups)
    if proteoform_labels == "symbol":
        (
            selected,
            output_cta_list,
            cta_groups,
            cta_rank_values,
            empty_ctas,
            processed_cta_list,
        ) = _apply_display_labels(
            selected,
            output_cta_list,
            cta_groups,
            cta_rank_values,
            empty_ctas,
            processed_cta_list,
        )
    if annotate_netmhcpan_affinity:
        selected = _annotate_netmhcpan_affinity(
            selected=selected,
            predictor=predictor,
            on_progress=on_progress,
            progress_bar=progress_bar,
            score_chunk_size=score_chunk_size,
            progress_file=progress_file,
        )
    summary = panel_summary(
        selected=selected,
        cta_list=output_cta_list,
        allele_list=allele_list,
        allele_frequencies=allele_frequencies,
        allele_frequency_sources=allele_frequency_sources,
        tcga_features=_load_tcga_features_safely(),
    )
    summary["candidate_cta_count"] = len(cta_candidates)
    summary["cta_rank_by"] = cta_rank_by
    summary["cancer_rna_threshold"] = cancer_rna_threshold
    summary["cancer_type_prevalence_floor"] = cancer_type_prevalence_floor
    summary["input_cta_count"] = len(processed_cta_list)
    summary["empty_cta_count"] = len(empty_ctas)
    summary["empty_ctas"] = empty_ctas
    summary["include_empty_ctas"] = keep_empty_ctas
    summary["group_identical_cta_pmhcs"] = group_identical_cta_pmhcs
    summary["group_identical_cta_peptide_sets"] = group_identical_cta_peptide_sets
    summary["cta_groups"] = _public_cta_groups(cta_groups)
    summary["grouped_cta_member_count"] = sum(
        max(0, len(group["members"]) - 1) for group in cta_groups
    )
    summary["annotate_netmhcpan_affinity"] = annotate_netmhcpan_affinity

    _report_progress(
        on_progress,
        f"Panel selected {summary['selected_peptide_count']} unique peptides across "
        f"{summary['filled_cell_count']}/{summary['possible_cell_count']} CTA x HLA cells "
        f"using MS tier cutoffs {monoallelic_ms_max_percentile}/"
        f"{sample_allele_ms_max_percentile}/{unrestricted_ms_max_percentile}.",
    )
    if empty_ctas and not keep_empty_ctas:
        _report_progress(
            on_progress,
            f"Omitted {len(empty_ctas)} scanned CTA candidates with no selected pMHCs.",
        )
    grouped_member_count = int(summary.get("grouped_cta_member_count", 0))
    if grouped_member_count:
        _report_progress(
            on_progress,
            f"Grouped {grouped_member_count} redundant CTA member(s) with identical selected pMHCs.",
        )

    run_near_self_screen = bool(screen_near_self_1mm or max_near_self_1mm_matches is not None)
    if run_near_self_screen:
        from .near_self import VALID_NEAR_SELF_BACKGROUNDS, annotate_near_self_1mm

        if near_self_background not in VALID_NEAR_SELF_BACKGROUNDS:
            raise ValueError(
                f"near_self_background must be one of {VALID_NEAR_SELF_BACKGROUNDS}, "
                f"got {near_self_background!r}"
            )
        if max_near_self_1mm_matches is not None and max_near_self_1mm_matches < 0:
            raise ValueError(
                f"max_near_self_1mm_matches must be >= 0, got {max_near_self_1mm_matches!r}"
            )
        if not selected.empty:
            selected = annotate_near_self_1mm(
                selected,
                peptide_col="peptide",
                ensembl_release=ensembl_release,
                species="human",
                background=near_self_background,
                background_proteins=near_self_background_proteins,
                max_matches=max_near_self_1mm_matches,
            )

    if output_format == "wide":
        out = _to_wide(selected, output_cta_list, allele_list)
    else:
        out = _to_long(
            selected,
            output_cta_list,
            allele_list,
            include_near_self=run_near_self_screen,
        )
    out = _attach_panel_attrs(
        out,
        output_cta_list,
        allele_list,
        allele_frequencies,
        cta_rank_values,
        summary,
        allele_frequency_sources,
        frequency_audit,
        input_cta_list=processed_cta_list,
        empty_ctas=empty_ctas,
        cta_groups=cta_groups,
        ensembl_release=ensembl_release,
    )
    if run_near_self_screen:
        out.attrs["near_self_1mm_screened"] = True
        out.attrs["near_self_background"] = near_self_background
        out.attrs["near_self_max_matches"] = max_near_self_1mm_matches
    out.attrs["ms_condition_scope"] = norm_ms_condition_scope
    if isinstance(out.attrs.get("panel_summary"), dict):
        out.attrs["panel_summary"]["ms_condition_scope"] = norm_ms_condition_scope
    return out


# ── Helpers ────────────────────────────────────────────────────────────


def _report_progress(on_progress: Callable[[str], None] | None, message: str) -> None:
    if on_progress is not None:
        on_progress(message)


def _selected_columns() -> list[str]:
    return [*_LONG_OUTPUT_COLUMNS, *_INTERNAL_SELECTED_COLUMNS, "peptide_rank_in_cell"]


def _empty_selected_frame() -> pd.DataFrame:
    return pd.DataFrame(columns=_selected_columns())


def _nonempty_ctas_in_order(cta_list: list[str], selected: pd.DataFrame) -> list[str]:
    if selected.empty or "cta" not in selected.columns:
        return []
    nonempty = set(selected["cta"].dropna().astype(str))
    return [cta for cta in cta_list if cta in nonempty]


def _signature_value(value: object) -> str:
    if pd.isna(value):
        return ""
    if isinstance(value, float):
        return f"{value:.12g}"
    return str(value)


def _selected_pmhc_signature(selected: pd.DataFrame, cta: str) -> tuple[tuple[str, ...], ...]:
    if selected.empty or "cta" not in selected.columns:
        return ()
    cta_selected = selected[selected["cta"] == cta]
    if cta_selected.empty:
        return ()
    columns = [column for column in _PMHC_SIGNATURE_COLUMNS if column in cta_selected.columns]
    records = []
    for row in cta_selected[columns].itertuples(index=False, name=None):
        records.append(tuple(_signature_value(value) for value in row))
    return tuple(sorted(records))


def _split_member_text(value: object) -> list[str]:
    if not isinstance(value, str):
        return []
    return [part.strip() for part in value.split(";") if part.strip()]


def _selected_first_text(selected: pd.DataFrame, cta: str, column: str) -> str:
    if selected.empty or column not in selected.columns:
        return ""
    values = selected.loc[selected["cta"] == cta, column].dropna().astype(str)
    if values.empty:
        return ""
    return str(values.iloc[0])


def _selected_member_labels(selected: pd.DataFrame, cta: str) -> list[str]:
    members = _split_member_text(_selected_first_text(selected, cta, "cta_peptide_set_members"))
    return members or [cta]


def _cta_group_label(members: tuple[str, ...]) -> str:
    if len(members) == 1:
        return members[0]
    return "/".join(members)


def _display_label(label: str) -> str:
    """The name a group is *reported* under: oncoref's preferred symbol for
    a registered identical-protein group, else the label unchanged.

    Deliberately not ``proteoform_symbol(label)`` for everything. That call
    is safe on arbitrary strings, but panel also builds ad-hoc groups at
    runtime out of CTAs with identical selected pMHCs or peptide sets, and
    contracting one of those would invent a name like ``MAGEA1/4`` for two
    genes that merely share selected peptides -- claiming an identical
    protein sequence they don't have.
    """
    return _proteoform_display_symbols().get(label, label)


def _apply_display_labels(
    selected: pd.DataFrame,
    cta_list: list[str],
    cta_groups: list[_CtaGroup],
    cta_rank_values: dict[str, float | str],
    empty_ctas: list[str],
    input_cta_list: list[str],
) -> tuple[
    pd.DataFrame,
    list[str],
    list[_CtaGroup],
    dict[str, float | str],
    list[str],
    list[str],
]:
    """Rewrite every outward-facing CTA label to its display symbol, in one pass.

    Runs after selection, filtering, grouping and ranking have all finished on
    the members label (which stays the internal key: ``_cta_member_symbols``
    resolves a label back through ``_CTA_GROUPS`` and would quietly return
    ``("NY-ESO-1",)`` for a renamed one).  Nothing downstream of here --
    ``panel_summary``, ``_to_wide``, ``_to_long``, ``_attach_panel_attrs`` --
    reads a label as anything but an opaque value.

    All five carriers are rewritten together because they have to agree: the
    wide pivot reindexes ``selected["cta"]`` against ``cta_list``, so relabeling
    one and not the other silently yields an all-NaN matrix.
    """
    symbols = _proteoform_display_symbols()
    candidates = {*cta_list, *empty_ctas, *input_cta_list}
    candidates.update(group["cta"] for group in cta_groups)
    mapping = {label: symbols[label] for label in candidates if label in symbols}
    if not mapping:
        return selected, cta_list, cta_groups, cta_rank_values, empty_ctas, input_cta_list

    if not selected.empty and "cta" in selected.columns:
        selected = selected.copy()
        selected["cta"] = selected["cta"].map(lambda v: mapping.get(str(v), v))
    cta_list = [mapping.get(label, label) for label in cta_list]
    empty_ctas = [mapping.get(label, label) for label in empty_ctas]
    input_cta_list = [mapping.get(label, label) for label in input_cta_list]
    relabelled_groups: list[_CtaGroup] = []
    for group in cta_groups:
        updated: _CtaGroup = {
            "cta": mapping.get(group["cta"], group["cta"]),
            "members": group["members"],
        }
        if "source_ctas" in group:
            updated["source_ctas"] = group["source_ctas"]
        relabelled_groups.append(updated)
    cta_groups = relabelled_groups
    cta_rank_values = {mapping.get(label, label): value for label, value in cta_rank_values.items()}
    return selected, cta_list, cta_groups, cta_rank_values, empty_ctas, input_cta_list


def _cta_group_order(
    cta_list: list[str],
    selected: pd.DataFrame,
    group_identical_cta_pmhcs: bool,
    group_identical_cta_peptide_sets: bool,
) -> tuple[list[str], list[_CtaGroup]]:
    if not cta_list:
        return [], []

    groups: list[list[str]] = []
    signature_to_group_index: dict[tuple[str, object], int] = {}
    for cta in cta_list:
        peptide_set_label = _selected_first_text(selected, cta, "cta_peptide_set_label")
        peptide_set_members = _split_member_text(
            _selected_first_text(selected, cta, "cta_peptide_set_members")
        )
        if group_identical_cta_peptide_sets and peptide_set_label and len(peptide_set_members) > 1:
            signature = ("peptide_set", peptide_set_label)
        else:
            pmhc_signature = _selected_pmhc_signature(selected, cta)
            signature = ("pmhc", pmhc_signature) if group_identical_cta_pmhcs else ("cta", cta)
        if signature[1]:
            group_index = signature_to_group_index.get(signature)
            if group_index is not None:
                groups[group_index].append(cta)
                continue
            signature_to_group_index[signature] = len(groups)
        groups.append([cta])

    grouped: list[_CtaGroup] = []
    labels: list[str] = []
    for source_ctas in groups:
        source_tuple = tuple(source_ctas)
        peptide_set_label = _selected_first_text(selected, source_ctas[0], "cta_peptide_set_label")
        peptide_set_members = _split_member_text(
            _selected_first_text(selected, source_ctas[0], "cta_peptide_set_members")
        )
        if peptide_set_label and len(peptide_set_members) > 1:
            label = peptide_set_label
        else:
            label = _cta_group_label(source_tuple)
        if label in _CTA_GROUPS:
            # Explicit group (NY-ESO-1 / XAGE1): the source ``cta`` was already
            # collapsed to the group label upstream, so recover the underlying
            # member genes from the group definition rather than reporting the
            # collapsed label as its own member.
            members = list(_CTA_GROUPS[label])
        else:
            members = []
            seen_members: set[str] = set()
            for source_cta in source_ctas:
                for member in _selected_member_labels(selected, source_cta):
                    if member not in seen_members:
                        members.append(member)
                        seen_members.add(member)
        labels.append(label)
        grouped.append({"cta": label, "members": members, "source_ctas": list(source_tuple)})
    return labels, grouped


def _cta_group_source_set(cta_groups: Sequence[_CtaGroup]) -> set[str]:
    source_ctas: set[str] = set()
    for group in cta_groups:
        values = group.get("source_ctas", group["members"])
        for source_cta in values:
            source_ctas.add(str(source_cta))
    return source_ctas


def _apply_cta_groups(selected: pd.DataFrame, cta_groups: Sequence[_CtaGroup]) -> pd.DataFrame:
    out = selected.copy()
    for column in [*_LONG_OUTPUT_COLUMNS, *_INTERNAL_SELECTED_COLUMNS]:
        if column not in out.columns:
            out[column] = pd.NA
    if "peptide_rank_in_cell" not in out.columns:
        out["peptide_rank_in_cell"] = pd.NA
    if out.empty or "cta" not in out.columns:
        return out[[*_LONG_OUTPUT_COLUMNS, "peptide_rank_in_cell"]]

    source_to_label: dict[str, str] = {}
    source_to_members: dict[str, str] = {}
    for group in cta_groups:
        label = group["cta"]
        members = [str(member) for member in group["members"]]
        member_text = ";".join(members) if members else label
        for source_cta in group.get("source_ctas", members):
            source_to_label[str(source_cta)] = label
            source_to_members[str(source_cta)] = member_text

    out["cta_members"] = out["cta"].map(source_to_members).fillna(out["cta"])
    out["cta"] = out["cta"].map(source_to_label).fillna(out["cta"])
    dedupe_columns = [
        column
        for column in [*_LONG_OUTPUT_COLUMNS, "peptide_rank_in_cell"]
        if column in out.columns
    ]
    out = out.drop_duplicates(subset=dedupe_columns).reset_index(drop=True)
    return out[[*_LONG_OUTPUT_COLUMNS, "peptide_rank_in_cell"]]


def _cta_rank_values_with_groups(
    cta_rank_values: dict[str, float | str],
    cta_groups: Sequence[_CtaGroup],
) -> dict[str, float | str]:
    out = dict(cta_rank_values)
    for group in cta_groups:
        label = group["cta"]
        values = [
            cta_rank_values[source_cta]
            for source_cta in group.get("source_ctas", group["members"])
            if source_cta in cta_rank_values
        ]
        numeric_values = []
        for value in values:
            try:
                numeric_values.append(float(value))
            except (TypeError, ValueError):
                continue
        if numeric_values:
            out[label] = max(numeric_values)
        elif values:
            out[label] = values[0]
    return out


def _predictor_key(predictor: str) -> str:
    return predictor.lower().replace("-", "_")


def _ensure_score_columns(scores: pd.DataFrame) -> pd.DataFrame:
    out = scores.copy()
    for column in (
        "peptide",
        "allele",
        "presentation_score",
        "presentation_percentile",
        "affinity_nm",
        "affinity_percentile",
    ):
        if column not in out.columns:
            out[column] = pd.NA
    return out


def _annotate_netmhcpan_affinity(
    selected: pd.DataFrame,
    predictor: str,
    on_progress: Callable[[str], None] | None,
    progress_bar: bool,
    score_chunk_size: int | None,
    progress_file: TextIO | None,
) -> pd.DataFrame:
    out = selected.copy()
    for column in ("netmhcpan_affinity_nm", "netmhcpan_affinity_percentile"):
        if column not in out.columns:
            out[column] = pd.NA
    if out.empty:
        return out

    if _predictor_key(predictor) in {"netmhcpan", "netmhcpan_ba"}:
        out["netmhcpan_affinity_nm"] = out.get("affinity_nm", pd.NA)
        out["netmhcpan_affinity_percentile"] = out.get("affinity_percentile", pd.NA)
        return out

    peptide_list = out["peptide"].dropna().astype(str).drop_duplicates().tolist()
    allele_list = out["allele"].dropna().astype(str).drop_duplicates().tolist()
    n_predictions = len(peptide_list) * len(allele_list)
    _report_progress(
        on_progress,
        f"Annotating {len(out)} selected pMHC row(s) with NetMHCpan BA "
        f"({n_predictions} prediction grid entries)...",
    )
    scoring_start = time.perf_counter()
    scores = _ensure_score_columns(
        _score_presentations(
            peptides=peptide_list,
            alleles=allele_list,
            predictor="netmhcpan",
            progress_bar=progress_bar,
            score_chunk_size=score_chunk_size,
            progress_file=progress_file,
        )
    )
    scoring_elapsed = time.perf_counter() - scoring_start
    _report_progress(on_progress, f"NetMHCpan BA annotation finished in {scoring_elapsed:.1f}s.")

    annotation = (
        scores[["peptide", "allele", "affinity_nm", "affinity_percentile"]]
        .drop_duplicates(subset=["peptide", "allele"])
        .rename(
            columns={
                "affinity_nm": "netmhcpan_affinity_nm",
                "affinity_percentile": "netmhcpan_affinity_percentile",
            }
        )
    )
    out["_row_order"] = range(len(out))
    out = out.drop(columns=["netmhcpan_affinity_nm", "netmhcpan_affinity_percentile"]).merge(
        annotation,
        on=["peptide", "allele"],
        how="left",
    )
    out = out.sort_values("_row_order").drop(columns=["_row_order"]).reset_index(drop=True)
    return out


def _select_cta_batch(
    cta_list: list[str],
    allele_list: list[str],
    lengths: tuple[int, ...],
    ensembl_release: int,
    require_cta_exclusive: bool,
    iedb_path: str | Path | None,
    cedar_path: str | Path | None,
    predictor: str,
    cutoffs: dict[str, float],
    include_predicted_only: bool,
    peptides_per_cell: int,
    enforce_live_ms_safety: bool,
    min_restriction_confidence: Iterable[str] | None,
    selection_allowlist: Iterable[str] | None,
    exclude_vital_tissue_expression: bool,
    group_identical_cta_peptide_sets: bool,
    unrestricted_ms_max_affinity_percentile: float
    | None = _DEFAULT_UNRESTRICTED_MS_MAX_AFFINITY_PERCENTILE,
    on_progress: Callable[[str], None] | None = None,
    progress_bar: bool = False,
    score_chunk_size: int | None = None,
    progress_file: TextIO | None = None,
    evidence_package: str | Path | None = None,
    ms_condition_scope: str = "endogenous_only",
) -> pd.DataFrame:
    if not cta_list:
        return _empty_selected_frame()

    _report_progress(
        on_progress,
        "Enumerating CTA-exclusive peptides..."
        if require_cta_exclusive
        else "Enumerating CTA peptides without the exclusivity gate...",
    )
    pep_df = _resolve_peptides(
        cta_list=cta_list,
        lengths=lengths,
        ensembl_release=ensembl_release,
        require_cta_exclusive=require_cta_exclusive,
        on_progress=on_progress,
        progress_bar=progress_bar,
        progress_file=progress_file,
    )
    if pep_df.empty:
        _report_progress(on_progress, "No CTA peptides survived peptide enumeration.")
        return _empty_selected_frame()
    pep_df = _annotate_identical_cta_peptide_sets(
        pep_df,
        cta_list=cta_list,
        group_identical_cta_peptide_sets=group_identical_cta_peptide_sets,
        on_progress=on_progress,
    )

    from .ms_evidence import load_public_ms_hits

    unique_peptides = pep_df["peptide"].unique().tolist()
    _report_progress(
        on_progress,
        f"Enumerated {len(pep_df)} CTA peptide rows ({len(unique_peptides)} unique peptides).",
    )
    _report_progress(on_progress, "Loading public MS evidence for enumerated peptides...")
    try:
        if evidence_package is not None:
            hits = load_public_ms_hits(
                unique_peptides,
                iedb_path=iedb_path,
                cedar_path=cedar_path,
                mhc_class="I",
                mhc_species="Homo sapiens",
                evidence_package=evidence_package,
            )
        else:
            hits = load_public_ms_hits(
                unique_peptides,
                iedb_path=iedb_path,
                cedar_path=cedar_path,
                mhc_class="I",
                mhc_species="Homo sapiens",
            )
    except Exception as e:
        raise RuntimeError(
            "tsarina panel requires the hitlist observations index for public-MS "
            "evidence. Register IEDB/CEDAR data if needed, then run "
            "`tsarina build mhc-bundle --force`."
        ) from e
    _report_progress(on_progress, f"Loaded {len(hits)} public MS evidence rows.")
    if not hits.empty:
        from .ms_conditions import filter_ms_conditions

        hits = filter_ms_conditions(
            hits,
            condition_scope=ms_condition_scope,
            exclude_unprofiled=True,
        )

    if enforce_live_ms_safety:
        pep_df = _filter_peptides_by_live_ms_safety(
            pep_df=pep_df,
            hits=hits,
            require_cta_exclusive=require_cta_exclusive,
            include_predicted_only=include_predicted_only,
            min_restriction_confidence=min_restriction_confidence,
            selection_allowlist=selection_allowlist,
            exclude_vital_tissue_expression=exclude_vital_tissue_expression,
            on_progress=on_progress,
        )
        if pep_df.empty:
            _report_progress(
                on_progress,
                "No CTA candidates in this batch passed live hitlist MS support/safety gates.",
            )
            return _empty_selected_frame()
        unique_peptides = pep_df["peptide"].unique().tolist()
        if "peptide" in hits.columns:
            hits = hits[hits["peptide"].isin(unique_peptides)].reset_index(drop=True)

    score_alleles = _score_alleles_for_panel(allele_list, hits)
    n_predictions = len(unique_peptides) * len(score_alleles)
    _report_progress(
        on_progress,
        f"Scoring {len(unique_peptides)} peptides x {len(score_alleles)} alleles "
        f"({n_predictions} predictions) via {predictor}...",
    )

    scoring_start = time.perf_counter()
    scores = _ensure_score_columns(
        _score_presentations(
            peptides=unique_peptides,
            alleles=score_alleles,
            predictor=predictor,
            progress_bar=progress_bar,
            score_chunk_size=score_chunk_size,
            progress_file=progress_file,
        )
    )
    scoring_elapsed = time.perf_counter() - scoring_start

    _report_progress(on_progress, f"Scored {n_predictions} predictions in {scoring_elapsed:.1f}s.")

    evidence_stats = _build_evidence_stats(hits, allele_list, _score_lookup(scores))
    tier_counts = _evidence_tier_counts(evidence_stats)
    _report_progress(
        on_progress,
        "Built MS evidence tiers: "
        + ", ".join(f"{tier}={tier_counts.get(tier, 0)}" for tier in _EVIDENCE_TIER_RANKS),
    )
    candidates = _candidate_rows(
        scores=scores,
        pep_df=pep_df,
        allele_list=allele_list,
        evidence_stats=evidence_stats,
        cutoffs=cutoffs,
        include_predicted_only=include_predicted_only,
        unrestricted_ms_max_affinity_percentile=unrestricted_ms_max_affinity_percentile,
    )
    return _top_per_cell(candidates, peptides_per_cell=peptides_per_cell)


def _resolve_alleles(
    alleles: Iterable[str] | None,
    panel: str | None,
) -> list[str]:
    if alleles is not None:
        out = [a for a in alleles if a]
        if not out:
            raise ValueError("alleles is empty")
        return out
    if panel is None:
        raise ValueError("Specify either alleles or panel")
    from .alleles import get_panel

    return list(get_panel(panel))


def _weighted_allele_frequencies(allele_list: list[str]) -> dict[str, float]:
    """Return population-weighted allele frequencies for known panel alleles.

    The region table can contain multiple proxy populations per region. Use the
    maximum frequency per region and allele so an extra validation proxy does
    not overweight that region, then weight regions by population. If an allele
    has no numeric regional proxy, fall back to published global frequencies
    when available so known-frequency panel alleles do not report artificial
    zero coverage.
    """
    return _frequencies_from_audit(_frequency_audit_for_alleles(allele_list), allele_list)


def _frequency_audit_for_alleles(allele_list: list[str]) -> pd.DataFrame:
    try:
        from .regions import allele_frequency_audit
    except ImportError:
        return pd.DataFrame(
            {
                "allele": allele_list,
                "coverage_frequency": [0.0] * len(allele_list),
                "coverage_frequency_source": ["missing"] * len(allele_list),
            }
        )
    return allele_frequency_audit(allele_list)


def _frequencies_from_audit(audit: pd.DataFrame, allele_list: list[str]) -> dict[str, float]:
    frequencies: dict[str, float] = dict.fromkeys(allele_list, 0.0)
    if audit.empty or not {"allele", "coverage_frequency"} <= set(audit.columns):
        return frequencies
    for row in audit.itertuples(index=False):
        frequency = getattr(row, "coverage_frequency", 0.0)
        if pd.notna(frequency):
            frequencies[str(row.allele)] = float(frequency)
    return frequencies


def _frequency_sources_from_audit(audit: pd.DataFrame, allele_list: list[str]) -> dict[str, str]:
    sources: dict[str, str] = dict.fromkeys(allele_list, "missing")
    if audit.empty or not {"allele", "coverage_frequency_source"} <= set(audit.columns):
        return sources
    for row in audit.itertuples(index=False):
        sources[str(row.allele)] = str(getattr(row, "coverage_frequency_source", "missing"))
    return sources


def _order_alleles_by_frequency(
    allele_list: list[str],
    allele_frequencies: dict[str, float],
) -> list[str]:
    return sorted(allele_list, key=lambda allele: (-allele_frequencies.get(allele, 0.0), allele))


def _output_cta_list(
    cta_list: list[str],
    selected: pd.DataFrame,
    include_empty_ctas: bool,
) -> tuple[list[str], list[str]]:
    if include_empty_ctas:
        return list(cta_list), []
    if selected.empty or "cta" not in selected.columns:
        return [], list(cta_list)
    nonempty = set(selected["cta"].dropna().unique())
    output = [cta for cta in cta_list if cta in nonempty]
    empty = [cta for cta in cta_list if cta not in nonempty]
    return output, empty


def _cta_rank_dataframe(
    *,
    cta_rank_by: str,
    cancer_rna_threshold: float,
    cancer_type_prevalence_floor: float,
) -> pd.DataFrame:
    from .loader import cta_dataframe

    df = cta_dataframe().copy()
    if cta_rank_by == _DEFAULT_RANK_COLUMN or cta_rank_by.startswith("cancer_"):
        df = _add_cancer_expression_rank_columns(
            df,
            cancer_rna_threshold=cancer_rna_threshold,
            cancer_type_prevalence_floor=cancer_type_prevalence_floor,
        )
    return df


def _add_cancer_expression_rank_columns(
    df: pd.DataFrame,
    *,
    cancer_rna_threshold: float,
    cancer_type_prevalence_floor: float,
) -> pd.DataFrame:
    if "Ensembl_Gene_ID" not in df.columns:
        return df
    try:
        from oncoref.reference_data import ReferenceDataError

        from .cancer_expression import cta_cancer_expression_features

        features = cta_cancer_expression_features(
            rna_threshold=cancer_rna_threshold,
            cancer_type_prevalence_floor=cancer_type_prevalence_floor,
        )
    except (FileNotFoundError, ValueError, OSError, ReferenceDataError):
        return df
    if features.empty or "gene_id" not in features.columns:
        return df

    out = df.copy()
    out["_gene_id_for_cancer_expression"] = out["Ensembl_Gene_ID"].astype(str).str.split(".").str[0]
    feature_cols = [
        column
        for column in features.columns
        if column not in {"gene_id", "symbol"} and column not in out.columns
    ]
    if not feature_cols:
        out = out.drop(columns=["_gene_id_for_cancer_expression"])
        return out
    features = features[["gene_id", *feature_cols]].drop_duplicates(subset=["gene_id"])
    out = out.merge(
        features,
        left_on="_gene_id_for_cancer_expression",
        right_on="gene_id",
        how="left",
    )
    out = out.drop(columns=["_gene_id_for_cancer_expression", "gene_id"])
    return out


def _resolve_ctas(
    ctas: Iterable[str] | None,
    cta_count: int | None,
    cta_rank_by: str,
    cancer_rna_threshold: float = _DEFAULT_CANCER_RNA_THRESHOLD,
    cancer_type_prevalence_floor: float = _DEFAULT_CANCER_TYPE_PREVALENCE_FLOOR,
    min_restriction_confidence: Iterable[str] | None = None,
    restriction_levels: Iterable[str] | None = None,
    selection_allowlist: Iterable[str] | None = _DEFAULT_SELECTION_ALLOWLIST,
    exclude_vital_tissue_expression: bool = True,
    vital_tissue_max_ntpm: float | None = _DEFAULT_VITAL_TISSUE_MAX_NTPM,
    exclude_non_magea4_mage_family: bool = _DEFAULT_EXCLUDE_NON_MAGEA4_MAGE_FAMILY,
) -> list[str]:
    """Pick the CTA gene set per the resolution order: explicit override
    wins; else filter oncoref's CTA universe and take top-N by rank. If
    ``cta_count`` is ``None``, return all ranked automatic candidates."""
    from .gene_sets import CTA_gene_names

    valid = CTA_gene_names()
    allowlist = _normalize_cta_labels(selection_allowlist, valid)

    if ctas is not None:
        return _normalize_cta_labels(ctas, valid)

    df = _cta_rank_dataframe(
        cta_rank_by=cta_rank_by,
        cancer_rna_threshold=cancer_rna_threshold,
        cancer_type_prevalence_floor=cancer_type_prevalence_floor,
    )
    if "Symbol" not in df.columns:
        return []
    df["_cta_display"] = df["Symbol"].map(_cta_display_name)
    df["_is_selection_allowlisted"] = df["_cta_display"].isin(allowlist)
    df = df[df["Symbol"].isin(valid)]

    if restriction_levels is not None and "restriction" in df.columns:
        wanted_levels = set(restriction_levels)
        df = df[df["restriction"].isin(wanted_levels)]

    if exclude_non_magea4_mage_family:
        non_magea4_mage = df["_cta_display"].map(_is_non_magea4_mage_family)
        df = df[~non_magea4_mage | df["_is_selection_allowlisted"]]

    if exclude_vital_tissue_expression:
        vital_rna = df.apply(
            lambda row: _has_vital_tissue_rna_expression(row, vital_tissue_max_ntpm),
            axis=1,
        )
        df = df[~vital_rna | df["_is_selection_allowlisted"]]

    if _is_removed_packaged_ms_rank_column(cta_rank_by, df):
        raise ValueError(
            f"{cta_rank_by!r} is a runtime-derived public-MS column and is not bundled "
            "in the CTA evidence table. Automatic panel construction ranks initial "
            "candidates by non-MS columns, then recomputes MS support/safety from the "
            "current hitlist observations index before pMHC scoring."
        )

    if cta_rank_by in df.columns and df[cta_rank_by].notna().any():
        df = df.sort_values(cta_rank_by, ascending=False, na_position="last")
    else:
        df = df.sort_values("Symbol")

    df = df[df["Symbol"].isin(valid)]
    df = df.drop_duplicates(subset=["_cta_display"], keep="first")
    if allowlist:
        allowlisted = df[df["_cta_display"].isin(allowlist)]
        ranked = df[~df["_cta_display"].isin(allowlist)]
        df = pd.concat([allowlisted, ranked], ignore_index=True)
    if cta_count is None:
        return df["_cta_display"].tolist()
    return df["_cta_display"].head(cta_count).tolist()


def _is_removed_packaged_ms_rank_column(cta_rank_by: str, df: pd.DataFrame) -> bool:
    return (
        cta_rank_by.startswith("ms_") and "count" in cta_rank_by and cta_rank_by not in df.columns
    )


def _cta_display_name(symbol: object) -> str:
    token = str(symbol).strip()
    compact = _compact_cta_name(token)
    group = _GROUP_ALIAS_TO_LABEL.get(compact)
    if group:
        return group
    if compact.startswith("MAGEA") and compact[5:].isdigit():
        return compact
    return token


def _is_non_magea4_mage_family(label: object) -> bool:
    compact = _compact_cta_name(label)
    return compact.startswith("MAGE") and compact != "MAGEA4"


def _normalize_cta_labels(values: Iterable[str] | None, valid_symbols: set[str]) -> list[str]:
    if values is None:
        return []

    from .gene_sets import cta_symbol_for_alias

    valid_by_compact = {_compact_cta_name(symbol): symbol for symbol in valid_symbols}
    labels: list[str] = []
    seen: set[str] = set()
    for value in values:
        compact = _compact_cta_name(value)
        if not compact:
            continue
        if compact not in _GROUP_ALIAS_TO_LABEL and compact not in valid_by_compact:
            # Resolve a synonym / alias (NY-ESO-1, ESO1, CT12.2, ...) to its
            # official symbol, then fall through to group/symbol matching below.
            resolved = cta_symbol_for_alias(value)
            if resolved is not None:
                compact = _compact_cta_name(resolved)
        if compact in _GROUP_ALIAS_TO_LABEL:
            label = _GROUP_ALIAS_TO_LABEL[compact]
        elif compact in valid_by_compact:
            label = _cta_display_name(valid_by_compact[compact])
        else:
            continue
        if label in seen:
            continue
        if not any(symbol in valid_symbols for symbol in _cta_member_symbols(label)):
            continue
        labels.append(label)
        seen.add(label)
    return labels


def _cta_member_symbols(label: str) -> tuple[str, ...]:
    return _CTA_GROUPS.get(label, (label,))


def _expand_cta_symbols(labels: Iterable[str]) -> list[str]:
    expanded: list[str] = []
    seen: set[str] = set()
    for label in labels:
        for symbol in _cta_member_symbols(label):
            if symbol not in seen:
                expanded.append(symbol)
                seen.add(symbol)
    return expanded


def _has_vital_tissue_rna_expression(row: pd.Series, max_ntpm: float | None) -> bool:
    if max_ntpm is None:
        return False
    for column in _VITAL_TISSUE_RNA_COLUMNS:
        value = row.get(column)
        if not isinstance(value, (int, float, str, bytes, bytearray, SupportsFloat, SupportsIndex)):
            continue
        try:
            ntpm = float(value)
        except (TypeError, ValueError):
            continue
        if pd.notna(ntpm) and ntpm > max_ntpm:
            return True
    return False


def _cta_rank_values(
    cta_list: list[str],
    cta_rank_by: str,
    cancer_rna_threshold: float = _DEFAULT_CANCER_RNA_THRESHOLD,
    cancer_type_prevalence_floor: float = _DEFAULT_CANCER_TYPE_PREVALENCE_FLOOR,
) -> dict[str, float | str]:
    if not cta_list:
        return {}

    df = _cta_rank_dataframe(
        cta_rank_by=cta_rank_by,
        cancer_rna_threshold=cancer_rna_threshold,
        cancer_type_prevalence_floor=cancer_type_prevalence_floor,
    )
    if "Symbol" not in df.columns or cta_rank_by not in df.columns:
        return {}

    rank_values: dict[str, float | str] = {}
    for cta in cta_list:
        values = df[df["Symbol"].isin(_cta_member_symbols(cta))][cta_rank_by].dropna()
        if values.empty:
            continue
        numeric = pd.to_numeric(values, errors="coerce")
        if numeric.notna().any():
            rank_values[cta] = float(numeric.max())
        else:
            rank_values[cta] = str(values.iloc[0])
    return rank_values


def _resolve_peptides(
    cta_list: list[str],
    lengths: tuple[int, ...],
    ensembl_release: int,
    require_cta_exclusive: bool,
    on_progress: Callable[[str], None] | None = None,
    progress_bar: bool = False,
    progress_file: TextIO | None = None,
) -> pd.DataFrame:
    cta_symbols = _expand_cta_symbols(cta_list)
    if len(cta_symbols) != len(cta_list):
        _report_progress(
            on_progress,
            f"Peptide enumeration expands {len(cta_list)} CTA target labels to "
            f"{len(cta_symbols)} Ensembl genes after alias/group expansion.",
        )
    if require_cta_exclusive:
        from .peptides import cta_exclusive_peptides

        all_peps = cta_exclusive_peptides(
            ensembl_release=ensembl_release,
            lengths=tuple(lengths),
            gene_names=cta_symbols,
            on_progress=on_progress,
            progress_bar=progress_bar,
            progress_file=progress_file,
        )
    else:
        from .peptides import cta_peptides

        all_peps = cta_peptides(
            ensembl_release=ensembl_release,
            lengths=tuple(lengths),
            gene_names=cta_symbols,
            on_progress=on_progress,
            progress_bar=progress_bar,
            progress_file=progress_file,
        )
    if all_peps.empty:
        return all_peps
    out = all_peps[all_peps["gene_name"].isin(cta_symbols)].copy()
    out["gene_name"] = out["gene_name"].map(_cta_display_name)
    return out[out["gene_name"].isin(cta_list)].copy()


def _peptide_set_signature(pep_df: pd.DataFrame, cta: str) -> tuple[str, ...]:
    if pep_df.empty or "gene_name" not in pep_df.columns or "peptide" not in pep_df.columns:
        return ()
    peptides = pep_df.loc[pep_df["gene_name"] == cta, "peptide"].dropna().astype(str)
    return tuple(sorted(peptides.unique()))


def _annotate_identical_cta_peptide_sets(
    pep_df: pd.DataFrame,
    cta_list: list[str],
    group_identical_cta_peptide_sets: bool,
    on_progress: Callable[[str], None] | None = None,
) -> pd.DataFrame:
    out = pep_df.copy()
    if "gene_name" not in out.columns:
        out["cta_peptide_set_label"] = pd.NA
        out["cta_peptide_set_members"] = pd.NA
        return out

    label_by_cta = {cta: cta for cta in cta_list}
    members_by_cta = {cta: cta for cta in cta_list}
    if group_identical_cta_peptide_sets:
        signature_to_ctas: dict[tuple[str, ...], list[str]] = {}
        for cta in cta_list:
            signature = _peptide_set_signature(out, cta)
            if signature:
                signature_to_ctas.setdefault(signature, []).append(cta)

        grouped_labels = []
        for members in signature_to_ctas.values():
            if len(members) < 2:
                continue
            member_tuple = tuple(members)
            group_label = _cta_group_label(member_tuple)
            member_text = ";".join(members)
            grouped_labels.append(group_label)
            for member in members:
                label_by_cta[member] = group_label
                members_by_cta[member] = member_text

        if grouped_labels:
            _report_progress(
                on_progress,
                "Grouped CTA targets with identical peptide sets: "
                + ", ".join(sorted(grouped_labels)),
            )

    out["cta_peptide_set_label"] = out["gene_name"].map(label_by_cta).fillna(out["gene_name"])
    out["cta_peptide_set_members"] = out["gene_name"].map(members_by_cta).fillna(out["gene_name"])
    return out


def _hits_with_ms_source_defaults(hits: pd.DataFrame) -> pd.DataFrame:
    out = hits.copy()
    for column, default in _MS_SOURCE_FLAG_DEFAULTS.items():
        if column not in out.columns:
            out[column] = default
    if "source_tissue" not in out.columns:
        out["source_tissue"] = ""
    if "pmid" not in out.columns:
        out["pmid"] = pd.NA
    return out


def _live_ms_support_for_peptides(
    pep_df: pd.DataFrame,
    hits: pd.DataFrame,
) -> pd.DataFrame:
    """Aggregate current hitlist evidence for the already-enumerated peptides."""
    columns = ["gene_name", "ms_restriction", *_LIVE_MS_COUNT_COLUMNS, "ms_healthy_somatic_tissues"]
    if pep_df.empty or hits.empty or "peptide" not in pep_df.columns:
        return pd.DataFrame(columns=columns)

    from .tiers import aggregate_gene_ms_safety

    gene_map = pep_df[["peptide", "gene_name"]].drop_duplicates()
    classified_hits = _hits_with_ms_source_defaults(hits)
    return aggregate_gene_ms_safety(
        classified_hits=classified_hits,
        peptide_gene_map=gene_map,
        exclusive_peptide_gene_map=gene_map,
    )


def _cta_curation_rows_for_labels(labels: Iterable[str]) -> pd.DataFrame:
    from .loader import cta_dataframe

    wanted = list(dict.fromkeys(str(label) for label in labels))
    if not wanted:
        return pd.DataFrame()

    df = cta_dataframe().copy()
    if "Symbol" not in df.columns:
        return pd.DataFrame({"_cta_display": wanted})
    df["_cta_display"] = df["Symbol"].map(_cta_display_name)
    rows = df[df["_cta_display"].isin(wanted)].drop_duplicates(subset=["_cta_display"]).copy()
    missing = [label for label in wanted if label not in set(rows["_cta_display"])]
    if missing:
        rows = pd.concat(
            [rows, pd.DataFrame({"_cta_display": missing})],
            ignore_index=True,
            sort=False,
        )
    return rows


def _live_ms_restriction_confidence(
    labels: Iterable[str],
    live_ms: pd.DataFrame,
) -> dict[str, str]:
    labels = list(dict.fromkeys(str(label) for label in labels))
    if not labels:
        return {}

    rows = _cta_curation_rows_for_labels(labels)
    if rows.empty:
        return dict.fromkeys(labels, "NO_DATA")
    runtime_ms_columns = [
        "ms_restriction",
        "ms_healthy_somatic_tissues",
        "ms_pmids",
        *_LIVE_MS_COUNT_COLUMNS,
    ]
    rows = rows.drop(columns=[column for column in runtime_ms_columns if column in rows.columns])

    live = live_ms.copy()
    if "gene_name" not in live.columns:
        live["gene_name"] = pd.Series(dtype="object")
    merged = rows.merge(
        live,
        left_on="_cta_display",
        right_on="gene_name",
        how="left",
        suffixes=("", "_live"),
    )
    merged["ms_restriction"] = merged["ms_restriction"].fillna("NO_MS_DATA")
    for column in _LIVE_MS_COUNT_COLUMNS:
        if column in merged.columns:
            merged[column] = pd.to_numeric(merged[column], errors="coerce").fillna(0).astype(int)

    from .tiers import synthesize_restriction

    synth = merged.apply(synthesize_restriction, axis=1, result_type="expand")
    merged["_live_restriction_confidence"] = synth[1]
    return dict(zip(merged["_cta_display"], merged["_live_restriction_confidence"]))


def _live_vital_healthy_ms_labels(pep_df: pd.DataFrame, hits: pd.DataFrame) -> set[str]:
    if (
        pep_df.empty
        or hits.empty
        or "peptide" not in pep_df.columns
        or "peptide" not in hits.columns
    ):
        return set()

    peptide_targets = (
        pep_df[["peptide", "gene_name"]]
        .drop_duplicates()
        .groupby("peptide")["gene_name"]
        .agg(lambda values: sorted({str(value) for value in values}))
    )
    classified_hits = _hits_with_ms_source_defaults(hits)
    veto: set[str] = set()
    for row in classified_hits.to_dict(orient="records"):
        if not _is_truthy(row.get("src_healthy_tissue", False)):
            continue
        source_tissue = str(row.get("source_tissue", "")).strip().lower()
        if source_tissue not in _VITAL_TISSUE_MS_NAMES:
            continue
        targets = peptide_targets.get(row.get("peptide"), [])
        if len(targets) == 1:
            veto.add(targets[0])
    return veto


def _live_ms_int_value(live_by_label: pd.DataFrame, label: str, column: str) -> int:
    if (
        live_by_label.empty
        or label not in live_by_label.index
        or column not in live_by_label.columns
    ):
        return 0
    raw_value = live_by_label.loc[label, column]
    if isinstance(raw_value, pd.Series):
        value = pd.to_numeric(raw_value, errors="coerce").max()
    else:
        value = pd.to_numeric(pd.Series([raw_value]), errors="coerce").iloc[0]
    if pd.isna(value):
        return 0
    return int(value)


def _normalize_allowlist_for_cta_labels(
    selection_allowlist: Iterable[str] | None,
    cta_labels: Iterable[str],
) -> set[str]:
    """Normalize user allowlist values to the display labels in this CTA batch."""
    valid_symbols = set(_expand_cta_symbols(cta_labels))
    return set(_normalize_cta_labels(selection_allowlist, valid_symbols))


def _filter_peptides_by_live_ms_safety(
    *,
    pep_df: pd.DataFrame,
    hits: pd.DataFrame,
    require_cta_exclusive: bool,
    include_predicted_only: bool,
    min_restriction_confidence: Iterable[str] | None,
    selection_allowlist: Iterable[str] | None,
    exclude_vital_tissue_expression: bool,
    on_progress: Callable[[str], None] | None,
) -> pd.DataFrame:
    labels = list(dict.fromkeys(pep_df["gene_name"].dropna().astype(str)))
    allowlist = _normalize_allowlist_for_cta_labels(selection_allowlist, labels)
    live_ms = _live_ms_support_for_peptides(pep_df, hits)
    live_by_label = live_ms.set_index("gene_name") if "gene_name" in live_ms.columns else live_ms

    keep: set[str] = set(labels)
    dropped: dict[str, list[str]] = defaultdict(list)

    if not include_predicted_only:
        support_column = (
            "ms_cta_exclusive_peptide_count" if require_cta_exclusive else "ms_peptide_count"
        )
        for label in labels:
            if label in allowlist:
                continue
            support = _live_ms_int_value(live_by_label, label, support_column)
            if support <= 0:
                keep.discard(label)
                dropped["no live MS support"].append(label)

    if min_restriction_confidence is not None:
        wanted = {value.upper() for value in min_restriction_confidence}
        confidence_by_label = _live_ms_restriction_confidence(labels, live_ms)
        for label, confidence in confidence_by_label.items():
            if label in allowlist or label not in keep:
                continue
            if str(confidence).upper() not in wanted:
                keep.discard(label)
                dropped["live restriction_confidence"].append(label)

    if exclude_vital_tissue_expression:
        for label in sorted(_live_vital_healthy_ms_labels(pep_df, hits)):
            if label in allowlist or label not in keep:
                continue
            keep.discard(label)
            dropped["live vital healthy MS"].append(label)

    if dropped:
        reason_text = "; ".join(
            f"{reason}: {', '.join(values[:5])}{' ...' if len(values) > 5 else ''}"
            for reason, values in dropped.items()
        )
        _report_progress(
            on_progress,
            f"Live hitlist MS gates kept {len(keep)}/{len(labels)} CTA target(s) "
            f"for scoring; dropped {reason_text}.",
        )

    return pep_df[pep_df["gene_name"].isin(keep)].reset_index(drop=True)


def _exact_hla_alleles(value: object) -> set[str]:
    from .mhc import split_mhc_restrictions

    return {
        allele
        for allele in split_mhc_restrictions(value)
        if allele.startswith("HLA-") and "*" in allele
    }


def _score_alleles_for_panel(allele_list: list[str], hits: pd.DataFrame) -> list[str]:
    """Return panel alleles plus alleles needed for deconvolution checks."""
    out = list(dict.fromkeys(allele_list))
    seen = set(out)
    panel_alleles = set(allele_list)
    if hits.empty:
        return out

    def add_alleles(alleles: set[str]) -> None:
        for allele in sorted(alleles):
            if allele not in seen:
                out.append(allele)
                seen.add(allele)

    for row in hits.to_dict(orient="records"):
        if not _is_predicted_restriction_row(row):
            restriction_alleles = _exact_hla_alleles(row.get("mhc_restriction", ""))
            if len(restriction_alleles) > 1 and panel_alleles & restriction_alleles:
                add_alleles(restriction_alleles)

        if _has_usable_sample_allele_set(row, allow_partial_subset=False):
            add_alleles(_exact_hla_alleles(row.get("mhc_allele_set", "")))
    return out


def _score_presentations(
    peptides: list[str],
    alleles: list[str],
    predictor: str,
    progress_bar: bool,
    score_chunk_size: int | None,
    progress_file: TextIO | None,
) -> pd.DataFrame:
    from .scoring import score_presentation

    if not progress_bar:
        return score_presentation(peptides=peptides, alleles=alleles, predictor=predictor)

    is_mhcflurry = predictor.lower().replace("-", "_") == "mhcflurry"
    chunk_size = (
        score_chunk_size if score_chunk_size is not None else (len(alleles) if is_mhcflurry else 1)
    )
    if chunk_size < 1:
        raise ValueError(f"score_chunk_size must be >= 1, got {score_chunk_size!r}")

    chunks = [alleles[i : i + chunk_size] for i in range(0, len(alleles), chunk_size)]
    frames: list[pd.DataFrame] = []
    from tqdm import tqdm

    for allele_chunk in tqdm(
        chunks,
        desc="Scoring pMHCs",
        unit="allele-chunk",
        file=progress_file or sys.stderr,
        leave=False,
    ):
        frames.append(
            score_presentation(peptides=peptides, alleles=allele_chunk, predictor=predictor)
        )
    if not frames:
        return pd.DataFrame()
    return pd.concat(frames, ignore_index=True)


def _score_lookup(scores: pd.DataFrame) -> dict[tuple[str, str], float]:
    if scores.empty or "presentation_percentile" not in scores.columns:
        return {}
    return {
        (str(peptide), str(allele)): float(percentile)
        for peptide, allele, percentile in zip(
            scores["peptide"], scores["allele"], scores["presentation_percentile"]
        )
        if pd.notna(percentile)
    }


_UNRESTRICTED_CLASS_RE = re.compile(
    r"^(?:(?:hla|mhc)\s+)?class\s+(?:i|ii|1|2)$",
    re.IGNORECASE,
)


def _is_unrestricted_class_restriction(
    restriction: object,
    allele_resolution: object = None,
) -> bool:
    """Return True only for class-level/empty restrictions, never locus or serotype labels.

    Serological or locus-specific labels such as ``HLA-A2`` or ``HLA-B7`` do
    not parse as 4-digit alleles, so they must not fall into ``unrestricted_ms``
    where they could be credited to an incompatible locus (tsarina#238).
    """
    if allele_resolution is not None and not pd.isna(allele_resolution):
        res = str(allele_resolution).strip().lower()
        if res:
            return res == "class_only"
    if restriction is None or pd.isna(restriction):
        return True
    text = str(restriction).strip()
    if not text:
        return True
    return bool(_UNRESTRICTED_CLASS_RE.match(text))


def _new_evidence_bucket() -> _RawEvidenceBucket:
    return {
        "ms_hit_count": 0,
        "ms_alleles": set(),
        "ms_pmids": set(),
        "ms_samples": set(),
        "ms_in_cancer": False,
        "ms_in_healthy_tissue": False,
        "ms_restriction_evidence": set(),
        "ms_predicted_restriction_hit_count": 0,
        "ms_intervention_types": set(),
        "ms_antigen_expression_modes": set(),
        "ms_perturbed_hit_count": 0,
        "ms_engineered_hit_count": 0,
    }


def _add_evidence(
    stats: dict[tuple[str, str | None, str], _RawEvidenceBucket],
    key: tuple[str, str | None, str],
    row: Mapping[Any, Any] | pd.Series,
) -> None:
    bucket = stats.setdefault(key, _new_evidence_bucket())
    bucket["ms_hit_count"] = bucket["ms_hit_count"] + 1
    restriction = row.get("mhc_restriction")
    if isinstance(restriction, str):
        for token in restriction.split(";"):
            stripped = token.strip()
            if stripped:
                bucket["ms_alleles"].add(stripped)
    elif pd.notna(restriction):
        stripped = str(restriction).strip()
        if stripped:
            bucket["ms_alleles"].add(stripped)
    pmid = row.get("pmid")
    if isinstance(pmid, str):
        stripped = pmid.strip()
        if stripped:
            bucket["ms_pmids"].add(stripped)
    elif pd.notna(pmid):
        bucket["ms_pmids"].add(str(pmid))
    for source_col in ("cell_line_name", "cell_name", "source_tissue"):
        value = row.get(source_col)
        if isinstance(value, str):
            stripped = value.strip()
            if stripped:
                bucket["ms_samples"].add(stripped)
    bucket["ms_in_cancer"] = bucket["ms_in_cancer"] or _is_truthy(row.get("src_cancer", False))
    bucket["ms_in_healthy_tissue"] = bucket["ms_in_healthy_tissue"] or _is_truthy(
        row.get("src_healthy_tissue", False)
    )
    ev_source = _row_restriction_evidence(row)
    if ev_source:
        bucket["ms_restriction_evidence"].add(ev_source)
    if _is_predicted_restriction_row(row):
        bucket["ms_predicted_restriction_hit_count"] = (
            bucket["ms_predicted_restriction_hit_count"] + 1
        )
    it = row.get("intervention_type")
    if isinstance(it, str) and it.strip():
        bucket["ms_intervention_types"].add(it.strip().lower())
    expr = row.get("antigen_expression_mode")
    if isinstance(expr, str) and expr.strip():
        bucket["ms_antigen_expression_modes"].add(expr.strip().lower())
    if _is_truthy(row.get("is_perturbed_arm", False)):
        bucket["ms_perturbed_hit_count"] = bucket["ms_perturbed_hit_count"] + 1
    if _is_truthy(row.get("is_engineered_antigen", False)):
        bucket["ms_engineered_hit_count"] = bucket["ms_engineered_hit_count"] + 1


def _merge_raw_evidence_buckets(*buckets: _RawEvidenceBucket | None) -> _RawEvidenceBucket:
    merged = _new_evidence_bucket()
    for bucket in buckets:
        if bucket is None:
            continue
        merged["ms_hit_count"] = merged["ms_hit_count"] + bucket["ms_hit_count"]
        merged["ms_alleles"].update(bucket["ms_alleles"])
        merged["ms_pmids"].update(bucket["ms_pmids"])
        merged["ms_samples"].update(bucket["ms_samples"])
        merged["ms_in_cancer"] = merged["ms_in_cancer"] or bucket["ms_in_cancer"]
        merged["ms_in_healthy_tissue"] = (
            merged["ms_in_healthy_tissue"] or bucket["ms_in_healthy_tissue"]
        )
        merged["ms_restriction_evidence"].update(bucket["ms_restriction_evidence"])
        merged["ms_predicted_restriction_hit_count"] = (
            merged["ms_predicted_restriction_hit_count"]
            + bucket["ms_predicted_restriction_hit_count"]
        )
        merged["ms_intervention_types"].update(bucket["ms_intervention_types"])
        merged["ms_antigen_expression_modes"].update(bucket["ms_antigen_expression_modes"])
        merged["ms_perturbed_hit_count"] = (
            merged["ms_perturbed_hit_count"] + bucket["ms_perturbed_hit_count"]
        )
        merged["ms_engineered_hit_count"] = (
            merged["ms_engineered_hit_count"] + bucket["ms_engineered_hit_count"]
        )
    return merged


def _finalize_evidence_bucket(bucket: _RawEvidenceBucket) -> _FinalizedEvidenceBucket:
    ms_source_count = len(bucket["ms_pmids"])
    if ms_source_count == 0:
        ms_source_count = len(bucket["ms_samples"])
    if ms_source_count == 0 and bucket["ms_hit_count"] > 0:
        ms_source_count = 1
    return {
        "ms_hit_count": bucket["ms_hit_count"],
        "ms_source_count": ms_source_count,
        "ms_alleles": ";".join(sorted(bucket["ms_alleles"])),
        "ms_pmids": ";".join(sorted(bucket["ms_pmids"])),
        "ms_samples": ";".join(sorted(bucket["ms_samples"])),
        "ms_in_cancer": bucket["ms_in_cancer"],
        "ms_in_healthy_tissue": bucket["ms_in_healthy_tissue"],
        "ms_restriction_evidence": ";".join(sorted(bucket["ms_restriction_evidence"])),
        "ms_predicted_restriction_hit_count": bucket["ms_predicted_restriction_hit_count"],
        "ms_intervention_types": ";".join(sorted(bucket["ms_intervention_types"])),
        "ms_antigen_expression_modes": ";".join(sorted(bucket["ms_antigen_expression_modes"])),
        "ms_perturbed_hit_count": bucket["ms_perturbed_hit_count"],
        "ms_engineered_hit_count": bucket["ms_engineered_hit_count"],
    }


def _evidence_tier_counts(
    evidence_stats: dict[tuple[str, str | None, str], _FinalizedEvidenceBucket],
) -> dict[str, int]:
    counts = dict.fromkeys(_EVIDENCE_TIER_RANKS, 0)
    for _, _, tier in evidence_stats:
        counts[tier] = counts.get(tier, 0) + 1
    return counts


def _is_truthy(value: object) -> bool:
    if isinstance(value, bool):
        return value
    if pd.isna(value):
        return False
    return str(value).strip().lower() in {"true", "1", "yes"}


def _is_best_deconvolved_allele(
    peptide: str,
    allele: str,
    candidate_alleles: set[str],
    score_lookup: dict[tuple[str, str], float],
) -> bool:
    allele_score = score_lookup.get((peptide, allele))
    if allele_score is None:
        return False
    candidate_scores = [
        score_lookup[(peptide, candidate_allele)]
        for candidate_allele in candidate_alleles
        if (peptide, candidate_allele) in score_lookup
    ]
    if not candidate_scores:
        return False
    return allele_score <= min(candidate_scores) + 1e-12


def _build_evidence_stats(
    hits: pd.DataFrame,
    allele_list: list[str],
    score_lookup: dict[tuple[str, str], float],
) -> dict[tuple[str, str | None, str], _FinalizedEvidenceBucket]:
    """Build evidence buckets keyed by peptide, allele, and evidence tier.

    Design invariants:
    - Monoallelic confirmation strengthens rather than replaces sample-allele
      support: any ``(peptide, allele, "monoallelic_ms")`` bucket accumulates
      ``(peptide, allele, "sample_allele_ms")`` observations on the same allele
      so total source/hit/PMID counts never shrink (tsarina#237).
    - Serotype/locus-specific restrictions (e.g. ``HLA-A2``) never fall into
      ``unrestricted_ms``; peptides with allele-specific MS anywhere in ``hits``
      do not leak untyped class-level rows onto unrelated alleles; and
      genuinely untyped ``unrestricted_ms`` peptides attest to endogenous
      antigen processing and remain eligible for any requested panel allele that
      crosses ``unrestricted_ms_max_percentile`` in ``_candidate_rows``.
    """
    stats: dict[tuple[str, str | None, str], _RawEvidenceBucket] = {}
    if hits.empty or "peptide" not in hits.columns:
        return {}

    from .ms_conditions import CONDITION_PROVENANCE_COLUMNS, enrich_ms_conditions

    if not (set(CONDITION_PROVENANCE_COLUMNS) <= set(hits.columns)):
        hits = enrich_ms_conditions(hits)

    panel_alleles = set(allele_list)
    typed_ms_peptides: set[str] = set()
    for row in hits.to_dict(orient="records"):
        peptide_value = row.get("peptide")
        if not isinstance(peptide_value, str) or not peptide_value.strip():
            continue
        peptide = peptide_value.strip()
        restriction_alleles = _exact_hla_alleles(row.get("mhc_restriction", ""))
        is_monoallelic = _is_truthy(row.get("is_monoallelic", False))
        is_predicted_restriction = _is_predicted_restriction_row(row)
        trusted_restriction_alleles = set() if is_predicted_restriction else restriction_alleles
        exact_panel_alleles = trusted_restriction_alleles & panel_alleles
        sample_alleles = _exact_hla_alleles(row.get("mhc_allele_set", ""))
        usable_sample_set = bool(sample_alleles) and _has_usable_sample_allele_set(
            row, allow_partial_subset=False
        )
        matched = False

        if trusted_restriction_alleles or usable_sample_set:
            typed_ms_peptides.add(peptide)

        if (
            is_monoallelic
            and not is_predicted_restriction
            and len(restriction_alleles) == 1
            and exact_panel_alleles
        ):
            for allele in exact_panel_alleles:
                _add_evidence(stats, (peptide, allele, "monoallelic_ms"), row)
            matched = True
        elif usable_sample_set:
            for allele in sorted(panel_alleles & sample_alleles):
                if _is_best_deconvolved_allele(peptide, allele, sample_alleles, score_lookup):
                    _add_evidence(stats, (peptide, allele, "sample_allele_ms"), row)
                    matched = True
        elif exact_panel_alleles:
            for allele in exact_panel_alleles:
                if _is_best_deconvolved_allele(
                    peptide, allele, trusted_restriction_alleles, score_lookup
                ):
                    _add_evidence(stats, (peptide, allele, "sample_allele_ms"), row)
                    matched = True

        if not matched and (
            (is_predicted_restriction and not usable_sample_set)
            or (
                not restriction_alleles
                and _is_unrestricted_class_restriction(
                    row.get("mhc_restriction", ""),
                    row.get("allele_resolution"),
                )
            )
        ):
            _add_evidence(stats, (peptide, None, "unrestricted_ms"), row)

    # Suppress unrestricted_ms for peptides that already have allele-specific MS
    # anywhere in hits. Remaining untyped class-I MS peptides attest to
    # endogenous antigen processing and stay keyed as (peptide, None, "unrestricted_ms")
    # so _candidate_rows admits any requested panel allele crossing the
    # unrestricted_ms presentation-percentile threshold.
    unrestricted_keys = [key for key in stats if key[2] == "unrestricted_ms" and key[1] is None]
    for key in unrestricted_keys:
        if key[0] in typed_ms_peptides:
            stats.pop(key, None)

    # Accumulate allele-consistent sample_allele_ms observations onto monoallelic_ms
    # buckets so monoallelic confirmation never shrinks source/hit/PMID counts.
    merged_stats: dict[tuple[str, str | None, str], _FinalizedEvidenceBucket] = {}
    for key, bucket in stats.items():
        if bucket["ms_hit_count"] <= 0:
            continue
        peptide, allele, tier = key
        if tier == "monoallelic_ms" and allele is not None:
            sample_bucket = stats.get((peptide, allele, "sample_allele_ms"))
            merged_stats[key] = _finalize_evidence_bucket(
                _merge_raw_evidence_buckets(bucket, sample_bucket)
            )
        else:
            merged_stats[key] = _finalize_evidence_bucket(bucket)

    return merged_stats


def _candidate_rows(
    scores: pd.DataFrame,
    pep_df: pd.DataFrame,
    allele_list: list[str],
    evidence_stats: dict[tuple[str, str | None, str], _FinalizedEvidenceBucket],
    cutoffs: dict[str, float],
    include_predicted_only: bool,
    unrestricted_ms_max_affinity_percentile: float
    | None = _DEFAULT_UNRESTRICTED_MS_MAX_AFFINITY_PERCENTILE,
) -> pd.DataFrame:
    columns = [*_LONG_OUTPUT_COLUMNS, *_INTERNAL_SELECTED_COLUMNS, "_tier_rank"]
    if scores.empty or "presentation_percentile" not in scores.columns:
        return pd.DataFrame(columns=columns)

    pep_df = pep_df.copy()
    for column in _INTERNAL_SELECTED_COLUMNS:
        if column not in pep_df.columns:
            pep_df[column] = pep_df.get("gene_name", pd.NA)
    pep_meta = (
        pep_df[["peptide", "gene_name", "length", *_INTERNAL_SELECTED_COLUMNS]]
        .drop_duplicates(subset=["peptide", "gene_name", "length", *_INTERNAL_SELECTED_COLUMNS])
        .rename(columns={"gene_name": "cta"})
    )
    scored = scores[scores["allele"].isin(allele_list)].merge(pep_meta, on="peptide", how="inner")
    if scored.empty:
        return pd.DataFrame(columns=columns)

    rows = []
    for row in scored.to_dict(orient="records"):
        peptide = str(row["peptide"])
        allele = str(row["allele"])
        percentile = float(row["presentation_percentile"])
        affinity_percentile = row.get("affinity_percentile", pd.NA)
        chosen_tier: str | None = None
        evidence: _FinalizedEvidenceBucket | None = None
        for tier in ("monoallelic_ms", "sample_allele_ms", "unrestricted_ms"):
            key = (peptide, allele, tier)
            if tier == "unrestricted_ms" and key not in evidence_stats:
                key = (peptide, None, tier)
            tier_evidence = evidence_stats.get(key)
            # Inclusive: the docstrings call these the *maximum* percentile, and
            # personalize._assign_tiers uses an inclusive (<=) cutoff too.
            if tier_evidence is not None and percentile <= cutoffs[tier]:
                if (
                    tier == "unrestricted_ms"
                    and unrestricted_ms_max_affinity_percentile is not None
                    and pd.notna(affinity_percentile)
                    and float(affinity_percentile) > unrestricted_ms_max_affinity_percentile
                ):
                    continue
                chosen_tier = tier
                evidence = tier_evidence
                break

        if chosen_tier is None:
            # Inclusive maximum: reject only when strictly above the cutoff.
            # An unscored peptide (NaN percentile) is not a predicted binder and
            # must be rejected explicitly — `nan > cutoff` is False, so without
            # this guard it would slip through as `predicted_only` (matches the
            # pd.notna filter in _score_lookup).
            if (
                not include_predicted_only
                or pd.isna(percentile)
                or percentile > cutoffs["predicted_only"]
            ):
                continue
            chosen_tier = "predicted_only"
            evidence = {
                "ms_hit_count": 0,
                "ms_source_count": 0,
                "ms_alleles": "",
                "ms_pmids": "",
                "ms_samples": "",
                "ms_in_cancer": False,
                "ms_in_healthy_tissue": False,
                "ms_restriction_evidence": "",
                "ms_predicted_restriction_hit_count": 0,
                "ms_intervention_types": "",
                "ms_antigen_expression_modes": "",
                "ms_perturbed_hit_count": 0,
                "ms_engineered_hit_count": 0,
            }

        assert evidence is not None
        rows.append(
            {
                "cta": row["cta"],
                "cta_members": row["cta"],
                "allele": allele,
                "peptide": peptide,
                "length": row["length"],
                "evidence_tier": chosen_tier,
                "ms_hit_count": evidence["ms_hit_count"],
                "ms_source_count": evidence["ms_source_count"],
                "ms_alleles": evidence["ms_alleles"],
                "ms_pmids": evidence["ms_pmids"],
                "ms_samples": evidence["ms_samples"],
                "ms_in_cancer": evidence["ms_in_cancer"],
                "ms_in_healthy_tissue": evidence["ms_in_healthy_tissue"],
                "ms_restriction_evidence": evidence["ms_restriction_evidence"],
                "ms_predicted_restriction_hit_count": evidence[
                    "ms_predicted_restriction_hit_count"
                ],
                "ms_intervention_types": evidence["ms_intervention_types"],
                "ms_antigen_expression_modes": evidence["ms_antigen_expression_modes"],
                "ms_perturbed_hit_count": evidence["ms_perturbed_hit_count"],
                "ms_engineered_hit_count": evidence["ms_engineered_hit_count"],
                "ms_detectability_note": "",
                "unsafe_near_self_1mm_pct": pd.NA,
                "clinical_cleared_epitope": False,
                "cta_safety_note": "",
                "presentation_percentile": percentile,
                "presentation_score": row.get("presentation_score", pd.NA),
                "affinity_nm": row.get("affinity_nm", pd.NA),
                "affinity_percentile": row.get("affinity_percentile", pd.NA),
                "netmhcpan_affinity_nm": pd.NA,
                "netmhcpan_affinity_percentile": pd.NA,
                "cta_peptide_set_label": row.get("cta_peptide_set_label", row["cta"]),
                "cta_peptide_set_members": row.get("cta_peptide_set_members", row["cta"]),
                "_tier_rank": _EVIDENCE_TIER_RANKS[chosen_tier],
            }
        )

    return pd.DataFrame(rows, columns=columns)


def _top_per_cell(candidates: pd.DataFrame, peptides_per_cell: int) -> pd.DataFrame:
    """For each (cta, allele), keep the top-N peptides by evidence support."""
    if candidates.empty:
        return pd.DataFrame(columns=_selected_columns())

    ranked = candidates.copy()
    cell_has_ms = ranked.groupby(["cta", "allele"])["ms_hit_count"].transform("max") > 0
    ranked = ranked[(ranked["ms_hit_count"].astype(int) > 0) | ~cell_has_ms].copy()
    ranked["_source_rank"] = -ranked["ms_source_count"].astype(int)
    ranked["_hit_rank"] = -ranked["ms_hit_count"].astype(int)
    sort_cols = [
        "cta",
        "allele",
        "_source_rank",
        "_hit_rank",
        "_tier_rank",
        "presentation_percentile",
        "peptide",
    ]
    ranked = ranked.sort_values(sort_cols, kind="mergesort")
    ranked["peptide_rank_in_cell"] = ranked.groupby(["cta", "allele"]).cumcount() + 1
    selected = ranked[ranked["peptide_rank_in_cell"] <= peptides_per_cell].copy()
    columns = _selected_columns()
    return selected[columns].reset_index(drop=True)


def _to_wide(
    selected: pd.DataFrame,
    cta_list: list[str],
    allele_list: list[str],
) -> pd.DataFrame:
    if selected.empty:
        wide = pd.DataFrame(index=cta_list, columns=allele_list, dtype=object)
    else:
        cell_values = (
            selected.sort_values(["cta", "allele", "peptide_rank_in_cell"])
            .groupby(["cta", "allele"])["peptide"]
            .apply("; ".join)
            .reset_index()
        )
        wide = cell_values.pivot(index="cta", columns="allele", values="peptide")
        wide = wide.reindex(index=cta_list, columns=allele_list)
    wide.index.name = "cta"
    wide = wide.reset_index()
    return wide


def _to_long(
    selected: pd.DataFrame,
    cta_list: list[str],
    allele_list: list[str],
    *,
    include_near_self: bool = False,
) -> pd.DataFrame:
    from .ms_evidence import annotate_ms_detectability
    from .near_self import annotate_cta_safety_caveats

    near_self_cols = (
        ["near_self_1mm_count", "near_self_1mm_genes", "near_self_1mm_peptides"]
        if include_near_self
        else []
    )
    columns = [*_LONG_OUTPUT_COLUMNS, "peptide_rank_in_cell", *near_self_cols]
    if selected.empty:
        return pd.DataFrame(columns=columns)
    cta_order = {gene: i for i, gene in enumerate(cta_list)}
    allele_order = {a: i for i, a in enumerate(allele_list)}
    out = selected.copy()
    out["_cta_order"] = out["cta"].map(cta_order)
    out["_allele_order"] = out["allele"].map(allele_order)
    out = out.sort_values(["_cta_order", "_allele_order", "peptide_rank_in_cell"]).drop(
        columns=["_cta_order", "_allele_order"]
    )
    out = annotate_ms_detectability(out)
    out = annotate_cta_safety_caveats(
        out,
        source_col="cta",
        peptide_col="peptide",
        category_col=None,
        species="human",
    )
    if "ms_restriction_evidence" not in out.columns:
        out["ms_restriction_evidence"] = ""
    if "ms_predicted_restriction_hit_count" not in out.columns:
        out["ms_predicted_restriction_hit_count"] = 0
    if "ms_intervention_types" not in out.columns:
        out["ms_intervention_types"] = ""
    if "ms_antigen_expression_modes" not in out.columns:
        out["ms_antigen_expression_modes"] = ""
    if "ms_perturbed_hit_count" not in out.columns:
        out["ms_perturbed_hit_count"] = 0
    if "ms_engineered_hit_count" not in out.columns:
        out["ms_engineered_hit_count"] = 0
    for col in near_self_cols:
        if col not in out.columns:
            out[col] = 0 if col == "near_self_1mm_count" else ""
    return out[columns].reset_index(drop=True)


def _carrier_probability(allele_frequency: float) -> float:
    allele_frequency = max(0.0, min(float(allele_frequency), 1.0))
    return 1.0 - (1.0 - allele_frequency) ** 2


def _allele_locus(allele: object) -> str:
    from .mhc import strip_hla_prefix

    token = strip_hla_prefix(str(allele).strip()).upper()
    if "*" in token:
        locus = token.split("*", 1)[0]
    elif token and token[0] in {"A", "B", "C"}:
        locus = token[0]
    else:
        locus = token
    return locus or str(allele)


def _combined_carrier_probability(allele_frequencies: dict[str, float]) -> float:
    locus_frequencies: dict[str, float] = defaultdict(float)
    for allele, frequency in allele_frequencies.items():
        locus_frequencies[_allele_locus(allele)] += max(0.0, min(float(frequency), 1.0))

    miss_probability = 1.0
    for frequency in locus_frequencies.values():
        miss_probability *= 1.0 - _carrier_probability(float(frequency))
    return max(0.0, min(1.0, 1.0 - miss_probability))


def _selected_tier_row_counts(selected: pd.DataFrame) -> dict[str, int]:
    counts = dict.fromkeys(_EVIDENCE_TIER_RANKS, 0)
    if selected.empty or "evidence_tier" not in selected.columns:
        return counts
    counts.update(
        {
            str(tier): int(count)
            for tier, count in selected["evidence_tier"].value_counts(sort=False).items()
        }
    )
    return counts


_TCGA_PANEL_FIELDS = (
    "tcga_pan_prevalence_tpm_ge_1",
    "tcga_pan_prevalence_tpm_ge_5",
    "tcga_max_ptpm",
    "tcga_top_cancer_type",
)


def _load_tcga_features_safely() -> pd.DataFrame | None:
    """Best-effort load of bundled TCGA prevalence; ``None`` if unavailable.

    Wrapped so a malformed or missing bundled CSV cannot break panel
    construction — callers should still get a populated summary, just
    without the TCGA columns.
    """
    try:
        from oncoref.reference_data import ReferenceDataError

        from .cancer_expression import cta_tcga_expression_features

        return cta_tcga_expression_features()
    except (FileNotFoundError, ValueError, OSError, ReferenceDataError):
        return None


def _empty_tcga_panel_summary() -> _TcgaPanelSummary:
    return {
        "tcga_pan_prevalence_tpm_ge_1": 0.0,
        "tcga_pan_prevalence_tpm_ge_5": 0.0,
        "tcga_max_ptpm": 0.0,
        "tcga_top_cancer_type": "",
    }


def _tcga_features_by_symbol(
    tcga_features: pd.DataFrame | None,
) -> dict[str, _TcgaPanelSummary]:
    if tcga_features is None or tcga_features.empty or "symbol" not in tcga_features.columns:
        return {}
    return {
        str(row["symbol"]): {
            "tcga_pan_prevalence_tpm_ge_1": float(
                row.get("tcga_pan_prevalence_tpm_ge_1", 0.0) or 0.0
            ),
            "tcga_pan_prevalence_tpm_ge_5": float(
                row.get("tcga_pan_prevalence_tpm_ge_5", 0.0) or 0.0
            ),
            "tcga_max_ptpm": float(row.get("tcga_max_ptpm", 0.0) or 0.0),
            "tcga_top_cancer_type": str(row.get("tcga_top_cancer_type_tpm_ge_1", "") or ""),
        }
        for row in tcga_features.to_dict(orient="records")
    }


def _tcga_summary_for_cta(
    cta_members: str,
    tcga_lookup: dict[str, _TcgaPanelSummary],
) -> _TcgaPanelSummary:
    """Aggregate TCGA prevalence across the (possibly merged) CTA members.

    Resolves both semicolon- and slash-delimited member lists as well as
    curated proteoform display symbols (e.g. ``NY-ESO-1`` -> ``CTAG1A``,
    ``CTAG1B``; ``SSX2/B`` -> ``SSX2``, ``SSX2B``) so multi-gene CTAs never
    silently fall back to 0% (tsarina#239).
    """
    if not tcga_lookup or not cta_members:
        return _empty_tcga_panel_summary()
    raw = str(cta_members).strip()
    members: list[str] = []
    group_label = _GROUP_ALIAS_TO_LABEL.get(_compact_cta_name(raw))
    if group_label and group_label in _CTA_GROUPS:
        members.extend(_CTA_GROUPS[group_label])
    else:
        for token in re.split(r"[;/]", raw):
            token = token.strip()
            if not token:
                continue
            token_group = _GROUP_ALIAS_TO_LABEL.get(_compact_cta_name(token))
            if token_group and token_group in _CTA_GROUPS:
                members.extend(_CTA_GROUPS[token_group])
            else:
                members.append(token)
    rows = [tcga_lookup[m] for m in dict.fromkeys(members) if m in tcga_lookup]
    if not rows:
        return _empty_tcga_panel_summary()
    best = max(rows, key=lambda r: r["tcga_pan_prevalence_tpm_ge_1"])
    return {
        "tcga_pan_prevalence_tpm_ge_1": max(r["tcga_pan_prevalence_tpm_ge_1"] for r in rows),
        "tcga_pan_prevalence_tpm_ge_5": max(r["tcga_pan_prevalence_tpm_ge_5"] for r in rows),
        "tcga_max_ptpm": max(r["tcga_max_ptpm"] for r in rows),
        "tcga_top_cancer_type": best["tcga_top_cancer_type"],
    }


def panel_summary(
    selected: pd.DataFrame,
    cta_list: list[str],
    allele_list: list[str],
    allele_frequencies: dict[str, float] | None = None,
    allele_frequency_sources: dict[str, str] | None = None,
    tcga_features: pd.DataFrame | None = None,
) -> dict[str, Any]:
    """Summarize a selected panel table.

    Population coverage estimates use weighted regional allele frequencies,
    sum covered allele frequencies within each HLA locus, convert each locus
    sum to a carrier probability, then combine loci. The values are intended
    for ranking and sanity-checking panel breadth, not for clinical-grade
    population-genetics inference.

    ``tcga_features`` is the optional output of
    :func:`tsarina.cancer_expression.cta_tcga_expression_features`. When
    supplied, the per-CTA coverage rows gain ``tcga_pan_prevalence_tpm_ge_1``,
    ``tcga_pan_prevalence_tpm_ge_5``, ``tcga_max_ptpm`` and
    ``tcga_top_cancer_type`` columns (max across slash-joined CTA members).
    """
    allele_frequencies = allele_frequencies or dict.fromkeys(allele_list, 0.0)
    allele_frequency_sources = allele_frequency_sources or dict.fromkeys(allele_list, "missing")
    tcga_lookup = _tcga_features_by_symbol(tcga_features)
    possible_cell_count = len(cta_list) * len(allele_list)

    if selected.empty:
        filled_pairs = pd.DataFrame(columns=["cta", "allele"])
        selected_peptide_count = 0
    else:
        filled_pairs = selected[["cta", "allele"]].drop_duplicates()
        selected_peptide_count = int(selected["peptide"].nunique())

    filled_cell_count = len(filled_pairs)
    avg_peptides = 0.0 if filled_cell_count == 0 else float(len(selected) / filled_cell_count)

    cta_rows: list[dict[str, Any]] = []
    for cta in cta_list:
        covered_alleles = (
            filled_pairs.loc[filled_pairs["cta"] == cta, "allele"].drop_duplicates().tolist()
            if not filled_pairs.empty
            else []
        )
        cta_selected = selected[selected["cta"] == cta] if not selected.empty else selected
        if not cta_selected.empty and "cta_members" in cta_selected.columns:
            cta_members = str(cta_selected["cta_members"].dropna().astype(str).iloc[0])
        else:
            cta_members = cta
        tier_row_counts = _selected_tier_row_counts(cta_selected)
        coverage = _combined_carrier_probability(
            {allele: allele_frequencies.get(allele, 0.0) for allele in covered_alleles}
        )
        tcga_summary = _tcga_summary_for_cta(cta_members, tcga_lookup)
        cta_rows.append(
            {
                "cta": cta,
                "cta_members": cta_members,
                "covered_hla_count": len(covered_alleles),
                "selected_peptide_count": int(cta_selected["peptide"].nunique())
                if not cta_selected.empty
                else 0,
                "monoallelic_ms_pmhc_count": tier_row_counts.get("monoallelic_ms", 0),
                "sample_allele_ms_pmhc_count": tier_row_counts.get("sample_allele_ms", 0),
                "unrestricted_ms_pmhc_count": tier_row_counts.get("unrestricted_ms", 0),
                "predicted_only_pmhc_count": tier_row_counts.get("predicted_only", 0),
                "estimated_population_coverage": coverage,
                **tcga_summary,
            }
        )
    cta_rows = sorted(
        cta_rows,
        key=lambda row: (
            -float(row["estimated_population_coverage"]),
            -int(row["selected_peptide_count"]),
            -int(row["covered_hla_count"]),
            str(row["cta"]),
        ),
    )

    hla_rows = []
    total_ctas = len(cta_list)
    for allele in allele_list:
        covered_ctas = (
            filled_pairs.loc[filled_pairs["allele"] == allele, "cta"].drop_duplicates().tolist()
            if not filled_pairs.empty
            else []
        )
        allele_selected = selected[selected["allele"] == allele] if not selected.empty else selected
        hla_rows.append(
            {
                "allele": allele,
                "weighted_allele_frequency": allele_frequencies.get(allele, 0.0),
                "frequency_source": allele_frequency_sources.get(allele, "missing"),
                "covered_cta_count": len(covered_ctas),
                "covered_cta_fraction": 0.0
                if total_ctas == 0
                else float(len(covered_ctas) / total_ctas),
                "selected_peptide_count": int(allele_selected["peptide"].nunique())
                if not allele_selected.empty
                else 0,
            }
        )

    tier_counts = {
        tier: count for tier, count in _selected_tier_row_counts(selected).items() if count
    }

    return {
        "hla_allele_count": len(allele_list),
        "cta_count": len(cta_list),
        "selected_peptide_count": selected_peptide_count,
        "selected_row_count": len(selected),
        "filled_cell_count": filled_cell_count,
        "possible_cell_count": possible_cell_count,
        "filled_cell_fraction": 0.0
        if possible_cell_count == 0
        else float(filled_cell_count / possible_cell_count),
        "average_peptides_per_filled_cell": avg_peptides,
        "evidence_tier_counts": tier_counts,
        "cta_coverage": cta_rows,
        "hla_coverage": hla_rows,
        "coverage_note": (
            "Estimated from 0-1 HLA allele frequencies. Coverage uses population-weighted "
            "regional proxy frequencies when available and published global averages only "
            "for alleles with no numeric regional proxy. Covered allele frequencies are "
            "summed within each HLA locus, converted to carrier probability per locus, "
            "then combined across loci."
        ),
    }


def _attach_panel_attrs(
    out: pd.DataFrame,
    cta_list: list[str],
    allele_list: list[str],
    allele_frequencies: dict[str, float],
    cta_rank_values: dict[str, float | str],
    summary: dict[str, Any],
    allele_frequency_sources: dict[str, str] | None = None,
    frequency_audit: pd.DataFrame | None = None,
    input_cta_list: list[str] | None = None,
    empty_ctas: list[str] | None = None,
    cta_groups: Sequence[_CtaGroup] | None = None,
    ensembl_release: int = 112,
) -> pd.DataFrame:
    from .cta_selection import selection_provenance

    out.attrs.update(selection_provenance(ensembl_release=ensembl_release))
    out.attrs["cta_order"] = list(cta_list)
    out.attrs["input_cta_order"] = list(input_cta_list or cta_list)
    out.attrs["empty_ctas"] = list(empty_ctas or [])
    out.attrs["cta_groups"] = _public_cta_groups(cta_groups or [])
    out.attrs["allele_order"] = list(allele_list)
    out.attrs["allele_frequencies"] = dict(allele_frequencies)
    out.attrs["allele_frequency_sources"] = dict(allele_frequency_sources or {})
    out.attrs["allele_frequency_audit"] = (
        [] if frequency_audit is None else frequency_audit.to_dict("records")
    )
    out.attrs["cta_rank_values"] = dict(cta_rank_values)
    out.attrs["panel_summary"] = summary
    return out


def _public_cta_groups(cta_groups: Sequence[_CtaGroup]) -> list[_CtaGroup]:
    return [
        {"cta": group["cta"], "members": [str(member) for member in group["members"]]}
        for group in cta_groups
    ]


def _empty_output(
    cta_list: list[str],
    allele_list: list[str],
    output_format: str,
    allele_frequencies: dict[str, float] | None = None,
    cta_rank_values: dict[str, float | str] | None = None,
    allele_frequency_sources: dict[str, str] | None = None,
    frequency_audit: pd.DataFrame | None = None,
    input_cta_list: list[str] | None = None,
    empty_ctas: list[str] | None = None,
    include_empty_ctas: bool = True,
    ensembl_release: int = 112,
) -> pd.DataFrame:
    if output_format == "wide":
        wide = pd.DataFrame(index=cta_list, columns=allele_list, dtype=object)
        wide.index.name = "cta"
        out = wide.reset_index()
    else:
        out = pd.DataFrame(columns=[*_LONG_OUTPUT_COLUMNS, "peptide_rank_in_cell"])
    allele_frequencies = allele_frequencies or dict.fromkeys(allele_list, 0.0)
    summary = panel_summary(
        selected=pd.DataFrame(columns=[*_LONG_OUTPUT_COLUMNS, "peptide_rank_in_cell"]),
        cta_list=cta_list,
        allele_list=allele_list,
        allele_frequencies=allele_frequencies,
        allele_frequency_sources=allele_frequency_sources,
        tcga_features=_load_tcga_features_safely(),
    )
    input_cta_list = input_cta_list or cta_list
    empty_ctas = empty_ctas or []
    summary["input_cta_count"] = len(input_cta_list)
    summary["empty_cta_count"] = len(empty_ctas)
    summary["empty_ctas"] = empty_ctas
    summary["include_empty_ctas"] = include_empty_ctas
    cta_groups: list[_CtaGroup] = [{"cta": cta, "members": [cta]} for cta in cta_list]
    summary["group_identical_cta_pmhcs"] = False
    summary["group_identical_cta_peptide_sets"] = False
    summary["cta_groups"] = _public_cta_groups(cta_groups)
    summary["grouped_cta_member_count"] = 0
    summary["annotate_netmhcpan_affinity"] = False
    return _attach_panel_attrs(
        out,
        cta_list,
        allele_list,
        allele_frequencies,
        cta_rank_values or {},
        summary,
        allele_frequency_sources,
        frequency_audit,
        input_cta_list=input_cta_list,
        empty_ctas=empty_ctas,
        cta_groups=cta_groups,
        ensembl_release=ensembl_release,
    )
