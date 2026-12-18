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

"""CTA evidence table access with HPA tissue-restriction columns.

The row universe projects current OncoRef protein decisions onto member genes.
Historical HPA annotations and Tsarina's generic gene-level MS safety columns
are attached by gene ID; neither annotation source changes current admission.
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd


def CTA_evidence() -> pd.DataFrame:
    """Return the full CTA evidence DataFrame with HPA tissue-restriction columns.

    Current member identities supply Symbol and Ensembl_Gene_ID. ``selection_*``
    fields retain the protein decision, category, status, flags and receipts;
    ``is_current_cta`` is true only for category CTA. Unsafe, Other and null
    remain distinct. The other columns below are historical HPA annotations or
    downstream MS evidence. Missing HPA rows have null measurements, not zeros.
    ``CTA_hpa_evidence()`` exposes the original historical table separately.

    Columns
    -------
    Symbol, Aliases, Full_Name, Function, Ensembl_Gene_ID,
    source_databases, biotype, Canonical_Transcript_ID
        Gene identity fields.
    protein_reproductive : bool or "no data"
        True if all IHC-detected tissues (excluding thymus) are in
        {testis, ovary, placenta}.
    protein_thymus : bool or "no data"
        True if protein detected in thymus.
    rna_reproductive : bool
        True if every tissue with >=1 nTPM (excluding thymus) is in
        {testis, ovary, placenta}.
    rna_thymus : bool
        True if thymus nTPM >= 1.
    protein_reliability : str
        Best HPA antibody reliability for this gene: "Enhanced",
        "Supported", "Approved", "Uncertain", or "no data".
    protein_strict_expression : str
        Semicolon-separated list of tissues where protein is detected
        (excluding thymus), or "no data" / "not detected".
    rna_reproductive_frac : float
        Fraction of total nTPM (excluding thymus) in core reproductive
        tissues, computed from raw nTPM values.
    rna_reproductive_and_thymus_frac : float
        Same but with thymus nTPM added to numerator and denominator.
    rna_deflated_reproductive_frac : float
        (1 + repro_deflated) / (1 + total_deflated) where each tissue
        is deflated via max(0, nTPM - 1).  The +1 pseudocount prevents
        0/0 for very-low-expression genes.
    rna_deflated_reproductive_and_thymus_frac : float
        Same but with thymus deflated nTPM added to the reproductive
        numerator.
    rna_80_pct_filter, rna_90_pct_filter, rna_95_pct_filter,
    rna_98_pct_filter, rna_99_pct_filter : bool
        Whether deflated reproductive fraction >= 80/90/95/98/99%.
    passes_filters : bool
        Raw HPA reproductive-restriction filter flag with tiered RNA thresholds
        based on protein antibody reliability.
    filtered : bool
        Backward-compatible alias of ``passes_filters``; identical values.
        Retained for downstream consumers that still schema-check for the
        legacy column name (see tsarina#61).
    rna_max_ntpm : float
        Maximum nTPM across all tissues for this gene.
    never_expressed : bool
        True if no HPA protein data AND maximum RNA nTPM < 2.
    protein_restriction : str
        Protein-based tissue restriction: ``TESTIS``, ``PLACENTAL``,
        ``REPRODUCTIVE``, ``SOMATIC``, or ``NO_DATA`` (no protein data).
    protein_testis, protein_ovary, protein_placenta : str
        Per-tissue IHC detection: ``"True"`` / ``"False"`` if protein
        data exists, empty string if no protein data.
    rna_restriction : str
        RNA-based tissue restriction: ``TESTIS``, ``PLACENTAL``,
        ``REPRODUCTIVE``, ``SOMATIC``, or ``NO_DATA``.
    rna_restriction_level : str
        RNA restriction quality: ``STRICT`` / ``MODERATE`` / ``PERMISSIVE`` /
        ``LEAKY`` or ``NO_DATA``.
    rna_testis_ntpm, rna_ovary_ntpm, rna_placenta_ntpm : float
        Per-tissue RNA expression (nTPM) from HPA consensus.
    rna_max_somatic_tissue : str
        Highest-expressing non-reproductive tissue.
    rna_max_somatic_ntpm : float
        nTPM of that tissue.
    rna_somatic_detected_count : int
        Number of non-reproductive tissues with nTPM >= 1.
    ms_restriction : str
        Tsarina's gene-level MS safety classification. Missing overlay rows
        default to ``NO_MS_DATA``; live public MS data can replace it in
        :func:`CTA_detailed_evidence`.
    ms_cta_exclusive_*_peptide_count : int
        Runtime-only columns added by :func:`CTA_detailed_evidence`; the
        packaged CTA evidence table does not bundle MS count snapshots.
    restriction : str
        oncoref's HPA-derived synthesis of protein and RNA:
        ``TESTIS`` / ``PLACENTAL`` / ``REPRODUCTIVE`` / ``SOMATIC`` / ``NO_DATA``.
    restriction_confidence : str
        oncoref's HPA confidence: ``HIGH`` / ``MODERATE`` / ``LOW`` / empty.
    specificity_status, specificity_action : str
        Historical HPA specificity decision; does not govern current membership.
    """
    from .loader import cta_dataframe

    return cta_dataframe()


def CTA_detailed_evidence(
    hpa_bulk_path: str | Path | None = None,
    iedb_path: str | Path | None = None,
    cedar_path: str | Path | None = None,
    genes: set[str] | list[str] | None = None,
    evidence_package: str | Path | None = None,
) -> pd.DataFrame:
    """Return CTA evidence with full per-tissue breakdown and MS safety.

    Augments oncoref's CTA evidence frame with optional detail columns computed
    from raw data files. IEDB/CEDAR paths auto-resolve from the hitlist data
    registry when not provided.

    Parameters
    ----------
    hpa_bulk_path
        Path to HPA ``proteinatlas.tsv``.  If provided, adds per-tissue
        RNA nTPM columns: ``rna_testis_ntpm``, ``rna_ovary_ntpm``,
        ``rna_placenta_ntpm``, ``rna_max_somatic_tissue``,
        ``rna_max_somatic_ntpm``, ``rna_somatic_detected_count``.
    iedb_path
        Path to IEDB ``mhc_ligand_full.csv``.  If None, auto-resolves
        from hitlist data registry.
    cedar_path
        Path to CEDAR ``mhc-ligand-full.csv``.  If None, auto-resolves
        from hitlist data registry.
    genes
        Gene symbols to compute MS restriction for.  If None, uses all
        CTA genes (slower — enumerates peptides for every CTA gene).

    TCGA tumor RNA prevalence columns (always added):
    ``tcga_sample_count``, ``tcga_cancer_type_count``, ``tcga_max_ptpm``,
    ``tcga_expressed_samples_tpm_ge_1``, ``tcga_expressed_samples_tpm_ge_5``,
    ``tcga_pan_prevalence_tpm_ge_1``, ``tcga_pan_prevalence_tpm_ge_5``,
    ``tcga_top_cancer_type_tpm_ge_1``,
    ``tcga_top_cancer_type_prevalence_tpm_ge_1``. Sourced from the
    cohort=TCGA rows of the bundled HPA cancer RNA-seq prevalence table.

    Returns
    -------
    pd.DataFrame
        CTA evidence DataFrame with additional detail columns.
    """
    df = CTA_evidence().copy()
    df = _attach_tcga_prevalence(df)

    if hpa_bulk_path is not None:
        from .hpa import enrich_hpa_evidence, extract_per_tissue_detail, parse_ntpm_entries

        enriched = enrich_hpa_evidence(df, hpa_bulk_path=hpa_bulk_path)
        if "rna_tissue_ntpm_map" in enriched.columns:
            detail_rows = enriched["rna_tissue_ntpm_map"].map(extract_per_tissue_detail)
            detail_df = pd.DataFrame(detail_rows.tolist(), index=enriched.index)
            for col in detail_df.columns:
                df[col] = detail_df[col]
        elif "RNA tissue specific nTPM" in enriched.columns:
            maps = enriched["RNA tissue specific nTPM"].map(parse_ntpm_entries)
            detail_rows = maps.map(extract_per_tissue_detail)
            detail_df = pd.DataFrame(detail_rows.tolist(), index=enriched.index)
            for col in detail_df.columns:
                df[col] = detail_df[col]

    # MS restriction computation — queries public MHC-ligand MS evidence
    # through hitlist's observations index by default, or explicit raw
    # IEDB/CEDAR paths when supplied. Missing pyensembl / mhcflurry / an
    # unregistered IEDB / a missing index are all tolerated so callers
    # without full data still get the base evidence frame.
    import contextlib

    from .datasources import DatasetNotRegisteredError

    with contextlib.suppress(ImportError, DatasetNotRegisteredError, FileNotFoundError):
        df = _compute_ms_restriction(
            df,
            iedb_path,
            cedar_path,
            genes=genes,
            evidence_package=evidence_package,
        )

    return df


_TCGA_PREVALENCE_NUMERIC_DEFAULTS = {
    "tcga_sample_count": 0,
    "tcga_cancer_type_count": 0,
    "tcga_max_ptpm": 0.0,
    "tcga_expressed_samples_tpm_ge_1": 0,
    "tcga_expressed_samples_tpm_ge_5": 0,
    "tcga_pan_prevalence_tpm_ge_1": 0.0,
    "tcga_pan_prevalence_tpm_ge_5": 0.0,
    "tcga_top_cancer_type_prevalence_tpm_ge_1": 0.0,
}
_TCGA_PREVALENCE_STRING_DEFAULTS = {"tcga_top_cancer_type_tpm_ge_1": ""}


def _attach_tcga_prevalence(df: pd.DataFrame) -> pd.DataFrame:
    """Left-merge TCGA pan-cancer prevalence features onto the CTA evidence table.

    Joins on the stripped Ensembl gene id so transcript-versioned ids in the
    evidence frame still match. Genes without TCGA expression measurements get
    zero/empty defaults rather than NaN, so downstream filters and table
    rendering stay stable.
    """
    if "Ensembl_Gene_ID" not in df.columns:
        return df

    from oncoref.reference_data import ReferenceDataError

    from .cancer_expression import cta_tcga_expression_features

    try:
        features = cta_tcga_expression_features()
    except (FileNotFoundError, ValueError, OSError, ReferenceDataError):
        features = pd.DataFrame()
    if features.empty:
        for column, default in _TCGA_PREVALENCE_NUMERIC_DEFAULTS.items():
            df[column] = default
        for column, default in _TCGA_PREVALENCE_STRING_DEFAULTS.items():
            df[column] = default
        return df

    join_key = "_tcga_gene_id"
    df[join_key] = df["Ensembl_Gene_ID"].astype(str).str.split(".").str[0]
    features = features.rename(columns={"gene_id": join_key}).drop(columns=["symbol"])
    merged = df.merge(features, on=join_key, how="left").drop(columns=[join_key])
    for column, default in _TCGA_PREVALENCE_NUMERIC_DEFAULTS.items():
        merged[column] = pd.to_numeric(merged[column], errors="coerce").fillna(default)
    for column, default in _TCGA_PREVALENCE_STRING_DEFAULTS.items():
        merged[column] = merged[column].fillna(default).astype(str)
    return merged


def _compute_ms_restriction(
    df: pd.DataFrame,
    iedb_path: str | Path | None,
    cedar_path: str | Path | None,
    genes: set[str] | list[str] | None = None,
    evidence_package: str | Path | None = None,
) -> pd.DataFrame:
    """Compute per-gene MS restriction from public MHC-ligand MS evidence."""
    from .peptides import cta_exclusive_peptides, cta_peptides
    from .tiers import aggregate_gene_ms_safety

    pep_df = cta_peptides(gene_names=genes) if genes is not None else cta_peptides()
    if pep_df.empty:
        return df

    gene_set: set[str] | None = None
    if genes is not None:
        gene_set = set(genes)
        pep_df = pep_df[pep_df["gene_name"].isin(gene_set)]
        if pep_df.empty:
            return df

    peptide_set = set(pep_df["peptide"])

    from .ms_evidence import load_public_ms_hits

    if evidence_package is not None:
        hits = load_public_ms_hits(
            peptides=peptide_set,
            iedb_path=iedb_path,
            cedar_path=cedar_path,
            mhc_class="I",
            classify_source=True,
            drop_binding_assays=True,
            evidence_package=evidence_package,
        )
    else:
        hits = load_public_ms_hits(
            peptides=peptide_set,
            iedb_path=iedb_path,
            cedar_path=cedar_path,
            mhc_class="I",
            classify_source=True,
            drop_binding_assays=True,
        )

    if hits.empty:
        return df

    exclusive_pep_df = (
        cta_exclusive_peptides(gene_names=genes) if genes is not None else cta_exclusive_peptides()
    )
    if not exclusive_pep_df.empty and gene_set is not None:
        exclusive_pep_df = exclusive_pep_df[exclusive_pep_df["gene_name"].isin(gene_set)]

    gene_map = pep_df[["peptide", "gene_name"]].drop_duplicates()
    if {"peptide", "gene_name"} <= set(exclusive_pep_df.columns):
        exclusive_gene_map = exclusive_pep_df[["peptide", "gene_name"]].drop_duplicates()
    else:
        exclusive_gene_map = pd.DataFrame(columns=["peptide", "gene_name"])
    ms_df = aggregate_gene_ms_safety(
        hits,
        gene_map,
        exclusive_peptide_gene_map=exclusive_gene_map,
    )

    if not ms_df.empty:
        ms_merge = ms_df.set_index("gene_name")
        for col in ms_merge.columns:
            default = (
                "NO_MS_DATA"
                if col == "ms_restriction"
                else ("" if ms_merge[col].dtype == object else 0)
            )
            df[col] = df["Symbol"].map(ms_merge[col]).fillna(default)

    return df
