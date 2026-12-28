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

"""Shared public-MS evidence loading and peptide-level aggregation."""

from __future__ import annotations

from pathlib import Path

import pandas as pd

SOURCE_FLAG_OUTPUTS: dict[str, str] = {
    "src_cancer": "ms_cancer",
    "src_healthy_tissue": "ms_healthy_tissue",
    "src_healthy_thymus": "ms_healthy_thymus",
    "src_healthy_reproductive": "ms_healthy_reproductive",
    "src_healthy_reproductive_female": "ms_healthy_reproductive_female",
    "src_healthy_reproductive_male": "ms_healthy_reproductive_male",
    "src_cell_line": "ms_cell_line",
    "src_ebv_lcl": "ms_ebv_lcl",
    "src_ex_vivo": "ms_ex_vivo",
}


def _peptide_set(peptides: set[str] | list[str] | tuple[str, ...]) -> set[str]:
    return set(peptides)


def _nonempty_strings(values) -> set[str]:
    strings = set()
    for value in values:
        if not isinstance(value, str):
            continue
        stripped = value.strip()
        if stripped:
            strings.add(stripped)
    return strings


#: Class-only / unresolved MHC labels that carry no allele information at
#: all, dropped entirely rather than counted as if they were a real (if
#: coarse) allele the way a serotype like "HLA-B7" is.
_UNINFORMATIVE_ALLELE_LABELS = frozenset(
    {"hla class i", "hla class ii", "class i", "class ii", "unknown"}
)


def _individual_alleles(values) -> set[str]:
    """Split each row's MHC restriction string into individual allele
    tokens and deduplicate across rows.

    A single row's ``mhc_restriction`` is sometimes itself a semicolon-
    joined multi-donor context (a pooled-sample study reporting its whole
    cohort's HLA typing) rather than one allele. Joining those raw strings
    across many rows without splitting them first (the previous behavior)
    pastes the same alleles together many times over -- a peptide observed
    across ten mostly-overlapping ten-allele donor panels reported "ten
    copies of nearly the same ten alleles" instead of the handful of truly
    distinct ones.
    """
    alleles: set[str] = set()
    for value in values:
        if not isinstance(value, str):
            continue
        for token in value.split(";"):
            token = token.strip()
            if token and token.lower() not in _UNINFORMATIVE_ALLELE_LABELS:
                alleles.add(token)
    return alleles


def filter_positive_ms_observations(
    hits: pd.DataFrame,
    *,
    include_binding: bool = False,
    include_other: bool = False,
) -> pd.DataFrame:
    """Filter raw or cached observations using Hitlist's positive-MS contract (#199, hitlist#1015).

    Delegates directly to :func:`hitlist.aggregate.filter_positive_ms`.
    """
    from hitlist.aggregate import filter_positive_ms

    return filter_positive_ms(
        hits,
        include_binding=include_binding,
        include_other=include_other,
    )


def load_public_ms_hits(
    peptides: set[str] | list[str] | tuple[str, ...],
    *,
    iedb_path: str | Path | None = None,
    cedar_path: str | Path | None = None,
    evidence_package: str | Path | None = None,
    mhc_class: str | None = "I",
    mhc_species: str | None = "Homo sapiens",
    classify_source: bool = True,
    min_allele_resolution: str | None = None,
    drop_binding_assays: bool = True,
    include_other_assays: bool = False,
    auto_build: bool = True,
    condition_scope: str = "all",
    enrich_conditions: bool = False,
) -> pd.DataFrame:
    """Load public MS evidence for peptides from the canonical tsarina path.

    The default path uses a configured Hitlist 2.x ``EvidenceStore`` package
    (via *evidence_package* or ``TSARINA_EVIDENCE_PACKAGE`` /
    ``HITLIST_EVIDENCE_PACKAGE``) or hitlist's cached observations parquet.
    Explicit ``iedb_path`` or ``cedar_path`` switches to the raw scanner for
    ad-hoc snapshots while enforcing Hitlist's positive-MS admission contract
    (excluding binding, structural, unknown, and negative-MS assays by default).

    When *condition_scope* is stricter than ``"all"`` or *enrich_conditions* is
    True, attaches Hitlist 2.150.0 arm-level perturbation/profiling provenance
    and applies :func:`tsarina.ms_conditions.filter_ms_conditions`.
    """
    from .ms_conditions import filter_ms_conditions, validate_condition_scope

    norm_condition_scope = validate_condition_scope(condition_scope)
    peptide_set = _peptide_set(peptides)
    if iedb_path is not None or cedar_path is not None:
        from .datasources import resolve_dataset_paths
        from .iedb import scan_public_ms

        resolved_iedb, resolved_cedar = resolve_dataset_paths(
            iedb_path,
            cedar_path,
            require_iedb=iedb_path is not None,
        )
        if not drop_binding_assays or include_other_assays:
            hits = scan_public_ms(
                peptides=peptide_set,
                iedb_path=resolved_iedb,
                cedar_path=resolved_cedar,
                mhc_species=mhc_species,
                mhc_class=mhc_class,
                classify_source=classify_source,
                min_allele_resolution=min_allele_resolution,
                positive_ms_only=False,
            )
        else:
            hits = scan_public_ms(
                peptides=peptide_set,
                iedb_path=resolved_iedb,
                cedar_path=resolved_cedar,
                mhc_species=mhc_species,
                mhc_class=mhc_class,
                classify_source=classify_source,
                min_allele_resolution=min_allele_resolution,
            )
    else:
        from .indexing import load_ms_evidence

        if evidence_package is not None:
            hits = load_ms_evidence(
                peptides=peptide_set,
                mhc_class=mhc_class,
                mhc_species=mhc_species,
                drop_binding_assays=drop_binding_assays,
                auto_build=auto_build,
                evidence_package=evidence_package,
            )
        else:
            hits = load_ms_evidence(
                peptides=peptide_set,
                mhc_class=mhc_class,
                mhc_species=mhc_species,
                drop_binding_assays=drop_binding_assays,
                auto_build=auto_build,
            )

    attrs = dict(hits.attrs)
    hits = filter_positive_ms_observations(
        hits,
        include_binding=not drop_binding_assays,
        include_other=include_other_assays,
    )
    if norm_condition_scope != "all" or enrich_conditions:
        hits = filter_ms_conditions(
            hits,
            condition_scope=norm_condition_scope,
            exclude_unprofiled=True,
        )
    elif not hits.empty and ({"profiled", "arm_profiled"} & set(hits.columns)):
        prof_col = "arm_profiled" if "arm_profiled" in hits.columns else "profiled"
        prof_vals = hits[prof_col].astype("string").fillna("").str.strip().str.lower()
        hits = hits[~prof_vals.isin({"false", "0", "no"})]
    out = hits.reset_index(drop=True)
    out.attrs.update(attrs)
    if norm_condition_scope != "all" or enrich_conditions:
        out.attrs["condition_scope"] = norm_condition_scope
    return out


def aggregate_ms_hits_by_peptide(
    hits: pd.DataFrame,
    *,
    source_flag_outputs: dict[str, str] | None = None,
    cell_line_output: str | None = "ms_cell_lines",
) -> pd.DataFrame:
    """Aggregate hitlist evidence rows to one row per peptide."""
    columns = ["peptide", "ms_hit_count", "ms_alleles", "ms_allele_count"]
    source_flag_outputs = (
        SOURCE_FLAG_OUTPUTS if source_flag_outputs is None else source_flag_outputs
    )
    columns.extend(source_flag_outputs.values())
    if cell_line_output is not None:
        columns.append(cell_line_output)
    if hits.empty or "peptide" not in hits.columns:
        return pd.DataFrame(columns=columns)

    agg: dict[str, tuple] = {
        "ms_hit_count": ("peptide", "size"),
        "ms_alleles": ("mhc_restriction", lambda x: ";".join(sorted(_individual_alleles(x)))),
        "ms_allele_count": ("mhc_restriction", lambda x: len(_individual_alleles(x))),
    }
    for source_col, output_col in source_flag_outputs.items():
        if source_col in hits.columns:
            agg[output_col] = (source_col, "any")
    if cell_line_output is not None and "cell_line_name" in hits.columns:
        agg[cell_line_output] = (
            "cell_line_name",
            lambda x: ";".join(sorted(_nonempty_strings(x))),
        )

    return hits.groupby("peptide", as_index=False).agg(**agg)


def aggregate_ms_hits_for_iedb_columns(hits: pd.DataFrame) -> pd.DataFrame:
    """Aggregate hits to the legacy ``iedb_*`` peptide columns."""
    aggregated = aggregate_ms_hits_by_peptide(
        hits,
        source_flag_outputs={},
        cell_line_output=None,
    )
    if aggregated.empty:
        return pd.DataFrame(columns=["peptide", "iedb_hit_count", "iedb_alleles"])
    return aggregated.rename(
        columns={
            "ms_hit_count": "iedb_hit_count",
            "ms_alleles": "iedb_alleles",
        }
    )[["peptide", "iedb_hit_count", "iedb_alleles"]]


def _is_vital_organ_tissue(tissue: str) -> bool:
    """Whether an MS source-tissue / cell name denotes a vital organ.

    Delegates to :func:`hitlist.curation.is_vital_organ` (backed by
    ``hitlist/data/tissue_categories.yaml``, pirl-unc/hitlist#1016) so Hitlist,
    Tsarina, and Vaxrank share one YAML-driven organ-safety taxonomy.
    """
    from hitlist.curation import is_vital_organ

    return bool(is_vital_organ(tissue))


def ms_tissue_and_vital_flags(hits: pd.DataFrame) -> tuple[pd.Series, pd.Series]:
    """Resolve MS tissue labels and Hitlist vital-organ flags for both healthy screens."""
    tissue = hits.get("source_tissue", pd.Series("", index=hits.index)).fillna("").astype(str)
    if "cell_name" in hits.columns:
        cell = hits["cell_name"].fillna("").astype(str)
        tissue = tissue.where(tissue.str.strip() != "", cell)
    return tissue, tissue.map(_is_vital_organ_tissue)


CTA_HEALTHY_TISSUE_MS_COLUMNS: list[str] = [
    "peptide",
    "tissue",
    "allele",
    "allele_set",
    "provenance",
    "pmid",
    "vital_organ",
    "antigen_expression_mode",
    "intervention_type",
    "is_control_arm",
    "arm_condition_linkage",
]


def cta_healthy_tissue_ms_hits(
    gene: str,
    *,
    mhc_class: str | None = "I",
    mhc_species: str | None = "Homo sapiens",
    evidence_package: str | Path | None = None,
    patient_sex: str | None = None,
    sex_eligibility: str = "all_adult",
    include_engineered: bool = False,
) -> pd.DataFrame:
    """Per-peptide healthy *somatic*-tissue MS hits for a CTA gene.

    The gene-level ``ms_restriction`` tier collapses detail that matters for
    safety; this surfaces the underlying immunopeptidome hits at
    peptide x tissue x allele granularity so consumers can do allele-aware,
    peptide-level screening (tsarina#76).

    Core CTA reproductive and thymic hits (``src_healthy_reproductive``:
    testis, placenta, embryo, epididymis) are excluded. When ``patient_sex`` is
    provided with ``sex_eligibility="all_adult"``, Hitlist's sex-specific
    normal reproductive tract flags (``src_healthy_reproductive_female`` for
    female patients; ``src_healthy_reproductive_male`` for male patients) are
    also included as same-sex normal-organ hits while opposite-sex reproductive
    hits remain excluded. Under ``sex_eligibility="sex_organ_only"``, only
    non-reproductive somatic hits (``src_healthy_tissue``) are returned.

    Explicitly unprofiled arms (``arm_profiled == "false"``) are always
    excluded. By default (``include_engineered=False``), engineered/exogenous
    antigen introductions (``exogenous_pulsed``, ``overexpressed_transgene``,
    ``minigene``) are excluded because pulsing or transfecting an antigen onto
    healthy cells does not demonstrate endogenous expression. Physiological
    perturbations (e.g. ``cytokine``, ``infection``, ``stimulation``) are
    retained as safety caveats with explicit condition provenance columns.

    Parameters
    ----------
    gene
        Gene symbol (or alias — resolved via the hitlist peptide mappings).
    mhc_class, mhc_species, evidence_package
        Passed through to :func:`tsarina.indexing.load_ms_evidence`.
    patient_sex
        Optional biological sex (``"female"`` or ``"male"``).
    sex_eligibility
        ``"all_adult"`` (default) or ``"sex_organ_only"``.
    include_engineered
        If True, retain ``exogenous_pulsed`` / ``overexpressed_transgene`` /
        ``minigene`` rows alongside endogenous hits (default False).

    Returns
    -------
    pd.DataFrame
        One row per healthy-somatic (plus same-sex adult reproductive when
        requested) MS observation, columns:
        ``peptide``, ``tissue``, ``allele`` (recorded ``mhc_restriction``),
        ``allele_set`` (candidate set for multiallelic samples),
        ``provenance``, ``pmid``, ``vital_organ`` (bool — tissue matches a
        ``SAFETY_TISSUE_GROUPS`` vital organ), ``antigen_expression_mode``,
        ``intervention_type``, ``is_control_arm``, and
        ``arm_condition_linkage``. Empty if no healthy MS hits match.
    """
    from .indexing import load_ms_evidence
    from .ms_conditions import filter_ms_conditions

    norm_sex: str | None = None
    norm_elig = "all_adult"
    if patient_sex is not None:
        from .cta_selection import normalize_patient_sex, normalize_sex_eligibility

        norm_sex = normalize_patient_sex(patient_sex)
        norm_elig = normalize_sex_eligibility(sex_eligibility)

    if evidence_package is not None:
        df = load_ms_evidence(
            gene_name=gene,
            mhc_class=mhc_class,
            mhc_species=mhc_species,
            evidence_package=evidence_package,
        )
    else:
        df = load_ms_evidence(
            gene_name=gene,
            mhc_class=mhc_class,
            mhc_species=mhc_species,
        )
    if df.empty or "src_healthy_tissue" not in df.columns:
        return pd.DataFrame(columns=CTA_HEALTHY_TISSUE_MS_COLUMNS)

    mask = df["src_healthy_tissue"].fillna(False).astype(bool)
    if norm_sex is not None and norm_elig == "all_adult":
        sex_col = (
            "src_healthy_reproductive_female"
            if norm_sex == "female"
            else "src_healthy_reproductive_male"
        )
        if sex_col in df.columns:
            mask = mask | df[sex_col].fillna(False).astype(bool)

    hits = df[mask].copy()
    if hits.empty:
        return pd.DataFrame(columns=CTA_HEALTHY_TISSUE_MS_COLUMNS)

    hits = filter_ms_conditions(
        hits,
        condition_scope="all" if include_engineered else "endogenous_only",
        exclude_unprofiled=True,
    )
    if hits.empty:
        return pd.DataFrame(columns=CTA_HEALTHY_TISSUE_MS_COLUMNS)

    tissue, vital = ms_tissue_and_vital_flags(hits)

    out = pd.DataFrame(
        {
            "peptide": hits["peptide"].astype(str).values,
            "tissue": tissue.values,
            "allele": hits.get("mhc_restriction", pd.Series("", index=hits.index)).values,
            "allele_set": hits.get("mhc_allele_set", pd.Series("", index=hits.index)).values,
            "provenance": hits.get("mhc_allele_provenance", pd.Series("", index=hits.index)).values,
            "pmid": hits.get("pmid", pd.Series("", index=hits.index)).values,
            "vital_organ": vital.values,
            "antigen_expression_mode": hits["antigen_expression_mode"].astype(str).values,
            "intervention_type": hits["intervention_type"].astype(str).values,
            "is_control_arm": hits["is_control_arm"].array,
            "arm_condition_linkage": hits["arm_condition_linkage"].astype(str).values,
        }
    )
    return out.reset_index(drop=True)


C_TERM_CYS_MS_NOTE = (
    "C-terminal Cys: unmodified elution MS frequently misses oxidized/cysteinylated "
    "C-term Cys ligands (e.g. NY-ESO-1 SLLMWITQC)"
)
INTERNAL_CYS_MS_NOTE = (
    "Contains Cys: unmodified elution MS systematically under-detects cysteine "
    "oxidation/disulfide peptidoforms"
)


def annotate_ms_detectability(
    df: pd.DataFrame,
    *,
    peptide_col: str = "peptide",
    ms_hit_col: str = "ms_hit_count",
) -> pd.DataFrame:
    """Annotate peptides with cysteine/PTM unmodified-MS detectability caveats.

    Standard HLA-I immunopeptidomics searches look for unmodified peptides and
    systematically under-detect cysteine-containing ligands — especially
    peptides ending in a C-terminal cysteine (e.g. the clinically validated
    HLA-A*02:01 NY-ESO-1 epitope ``SLLMWITQC``), which readily undergo
    cysteinylation, oxidation, or disulfide formation during elution.

    Adds three columns to a copy of ``df`` without changing row order, scores,
    or tiers:

    - ``has_cysteine`` (bool): peptide contains ``"C"``.
    - ``c_terminal_cysteine`` (bool): peptide ends with ``"C"``.
    - ``ms_detectability_note`` (str): populated only when a peptide contains
      cysteine and has no observed MS hits (``ms_hit_col`` absent, NaN, or 0);
      empty string otherwise.
    """
    out = df.copy()
    if out.empty or peptide_col not in out.columns:
        out["has_cysteine"] = pd.Series(dtype=bool)
        out["c_terminal_cysteine"] = pd.Series(dtype=bool)
        out["ms_detectability_note"] = pd.Series(dtype=str)
        return out

    peps = out[peptide_col].fillna("").astype(str).str.strip().str.upper()
    has_cys = peps.str.contains("C", regex=False)
    c_term_cys = peps.str.endswith("C")

    if ms_hit_col in out.columns:
        zero_ms = pd.to_numeric(out[ms_hit_col], errors="coerce").fillna(0).le(0)
    else:
        zero_ms = pd.Series(True, index=out.index)

    notes = pd.Series("", index=out.index, dtype=object)
    notes = notes.mask(has_cys & zero_ms, INTERNAL_CYS_MS_NOTE)
    notes = notes.mask(c_term_cys & zero_ms, C_TERM_CYS_MS_NOTE)

    out["has_cysteine"] = has_cys.to_numpy(dtype=bool)
    out["c_terminal_cysteine"] = c_term_cys.to_numpy(dtype=bool)
    out["ms_detectability_note"] = notes.astype(str).to_numpy()
    return out


def nonhuman_bulk_proteomics_catalog(
    host_species: str | None = None,
    *,
    granularity: str | None = None,
) -> list[dict]:
    """Return Hitlist 2.69+'s curated non-human bulk proteomics catalog (offline).

    Covers 7 non-human vertebrates (including mouse ``Mus musculus`` and dog
    ``Canis lupus familiaris``) from PeptideAtlas peptide compendia and PaxDb
    5.0 protein abundance tables. Bulk shotgun proteomics measures whole-protein
    detectability/abundance and is **not** MHC elution evidence; Tsarina never
    admits bulk proteomics into MHC presentation tiers.

    Parameters
    ----------
    host_species
        Optional species filter (e.g. ``"mouse"``, ``"dog"``, ``"Mus musculus"``).
        Common Tsarina host aliases are normalized to canonical binomials via
        :func:`tsarina.species.resolve_species_context`.
    granularity
        Optional granularity filter forwarded to Hitlist (e.g. ``"peptide"`` or
        ``"protein"``).
    """
    from hitlist.bulk_proteomics import load_nonhuman_bulk_catalog

    species_arg: str | None = None
    if host_species is not None:
        from .species import resolve_species_context

        try:
            species_arg = resolve_species_context(host_species).mhc_species
        except ValueError:
            species_arg = host_species
    return load_nonhuman_bulk_catalog(species=species_arg, granularity=granularity)


def load_species_bulk_proteomics(
    host_species: str = "human",
    *,
    gene_name: str | list[str] | None = None,
    source: str | list[str] | None = None,
    cell_line: str | list[str] | None = None,
    abundance_percentile_min: float | None = None,
    abundance_percentile_max: float | None = None,
) -> pd.DataFrame:
    """Load species-scoped whole-proteome bulk MS rows from Hitlist 2.69+.

    Delegates to :func:`hitlist.load_bulk_proteomics` with canonical species
    resolution for ``"human"``, ``"mouse"``, and ``"dog"`` (plus any binomial or
    NCBI TaxID supported by Hitlist) and stamps ``df.attrs["species_context"]``.

    Bulk shotgun proteomics is strictly separate from MHC ligand elution and is
    intended for protein-detectability or abundance cross-checks, never for MHC
    presentation tiering.
    """
    from hitlist import load_bulk_proteomics

    from .species import resolve_species_context

    ctx = resolve_species_context(host_species)
    df = load_bulk_proteomics(
        cell_line=cell_line,
        gene_name=gene_name,
        source=source,
        abundance_percentile_min=abundance_percentile_min,
        abundance_percentile_max=abundance_percentile_max,
        species=ctx.mhc_species,
    )
    df.attrs["species_context"] = ctx.to_provenance()
    return df
