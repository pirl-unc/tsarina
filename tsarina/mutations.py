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

"""Recurrent cancer mutation-derived peptides.

Generates peptides spanning recurrent somatic hotspot mutations (KRAS G12,
BRAF V600E, TP53 hotspots, etc.), cross-references with IEDB/CEDAR mass spec
data, and exposes Hitlist 2.49+'s 1-aa host-reference recurrent mutant ligand
discovery (:func:`discover_mutant_ligands`).

The mutation list focuses on high-frequency driver mutations that produce
shared neoantigens -- the same mutant peptide across many patients --
making them attractive off-the-shelf immunotherapy targets.

Typical usage::

    from tsarina.mutations import (
        HOTSPOT_MUTATIONS,
        discover_mutant_ligands,
        mutant_peptides,
        mutant_iedb_overlap,
    )

    # Generate mutant-spanning peptides absent from reference-human proteins
    df = mutant_peptides()

    # Discover recurrent 1-aa mutant MS ligands from Hitlist (human/mouse/dog)
    discovered = discover_mutant_ligands(min_pmids=2, endogenous_only=True)

    # Query specific hotspot mutations with WT counterpart MS & CEDAR provenance
    kras_hits = discover_mutant_ligands(mutations=["KRAS G12D", "TP53 R175H"])
"""

from __future__ import annotations

from collections.abc import Iterable
from pathlib import Path

import pandas as pd

from .peptides import AA20

# ── Hotspot mutation definitions ────────────────────────────────────────────
#
# Each entry specifies:
#   gene: HGNC gene symbol
#   gene_id: Ensembl gene ID
#   transcript_id: Ensembl transcript ID (canonical)
#   protein_position: 1-based amino acid position in the canonical protein
#   ref_aa: wildtype amino acid (single letter)
#   alt_aa: mutant amino acid (single letter)
#   label: human-readable mutation name (e.g. "KRAS G12D")
#   cancer_types: list of cancer types where this mutation recurs
#   frequency_note: approximate frequency context

HOTSPOT_MUTATIONS: list[dict] = [
    # ── KRAS codon 12/13 ────────────────────────────────────────────────
    {
        "gene": "KRAS",
        "gene_id": "ENSG00000133703",
        "transcript_id": "ENST00000256078",
        "protein_position": 12,
        "ref_aa": "G",
        "alt_aa": "D",
        "label": "KRAS G12D",
        "cancer_types": ["pancreatic", "colorectal", "NSCLC"],
        "frequency_note": "Most common KRAS mutation overall (~30% of KRAS-mutant cancers)",
    },
    {
        "gene": "KRAS",
        "gene_id": "ENSG00000133703",
        "transcript_id": "ENST00000256078",
        "protein_position": 12,
        "ref_aa": "G",
        "alt_aa": "V",
        "label": "KRAS G12V",
        "cancer_types": ["pancreatic", "NSCLC"],
        "frequency_note": "~20% of KRAS-mutant cancers",
    },
    {
        "gene": "KRAS",
        "gene_id": "ENSG00000133703",
        "transcript_id": "ENST00000256078",
        "protein_position": 12,
        "ref_aa": "G",
        "alt_aa": "C",
        "label": "KRAS G12C",
        "cancer_types": ["NSCLC", "colorectal"],
        "frequency_note": "~13% of KRAS-mutant; sotorasib/adagrasib target",
    },
    {
        "gene": "KRAS",
        "gene_id": "ENSG00000133703",
        "transcript_id": "ENST00000256078",
        "protein_position": 12,
        "ref_aa": "G",
        "alt_aa": "R",
        "label": "KRAS G12R",
        "cancer_types": ["pancreatic"],
        "frequency_note": "~15% of pancreatic KRAS mutations",
    },
    {
        "gene": "KRAS",
        "gene_id": "ENSG00000133703",
        "transcript_id": "ENST00000256078",
        "protein_position": 13,
        "ref_aa": "G",
        "alt_aa": "D",
        "label": "KRAS G13D",
        "cancer_types": ["colorectal"],
        "frequency_note": "~13% of colorectal KRAS mutations",
    },
    # ── BRAF ─────────────────────────────────────────────────────────────
    {
        "gene": "BRAF",
        "gene_id": "ENSG00000157764",
        "transcript_id": "ENST00000646891",
        "protein_position": 600,
        "ref_aa": "V",
        "alt_aa": "E",
        "label": "BRAF V600E",
        "cancer_types": ["melanoma", "colorectal", "thyroid", "hairy cell leukemia"],
        "frequency_note": "~50% of melanomas, ~10% of colorectal",
    },
    {
        "gene": "BRAF",
        "gene_id": "ENSG00000157764",
        "transcript_id": "ENST00000646891",
        "protein_position": 600,
        "ref_aa": "V",
        "alt_aa": "K",
        "label": "BRAF V600K",
        "cancer_types": ["melanoma"],
        "frequency_note": "~5-6% of melanomas",
    },
    # ── TP53 hotspots ────────────────────────────────────────────────────
    {
        "gene": "TP53",
        "gene_id": "ENSG00000141510",
        "transcript_id": "ENST00000269305",
        "protein_position": 175,
        "ref_aa": "R",
        "alt_aa": "H",
        "label": "TP53 R175H",
        "cancer_types": ["breast", "colorectal", "ovarian", "many solid tumors"],
        "frequency_note": "Most common TP53 hotspot (~6% of TP53-mutant cancers)",
    },
    {
        "gene": "TP53",
        "gene_id": "ENSG00000141510",
        "transcript_id": "ENST00000269305",
        "protein_position": 248,
        "ref_aa": "R",
        "alt_aa": "W",
        "label": "TP53 R248W",
        "cancer_types": ["breast", "colorectal", "ovarian", "many solid tumors"],
        "frequency_note": "~4% of TP53-mutant cancers",
    },
    {
        "gene": "TP53",
        "gene_id": "ENSG00000141510",
        "transcript_id": "ENST00000269305",
        "protein_position": 273,
        "ref_aa": "R",
        "alt_aa": "H",
        "label": "TP53 R273H",
        "cancer_types": ["breast", "colorectal", "ovarian", "many solid tumors"],
        "frequency_note": "~4% of TP53-mutant cancers",
    },
    {
        "gene": "TP53",
        "gene_id": "ENSG00000141510",
        "transcript_id": "ENST00000269305",
        "protein_position": 245,
        "ref_aa": "G",
        "alt_aa": "S",
        "label": "TP53 G245S",
        "cancer_types": ["breast", "lung", "many solid tumors"],
        "frequency_note": "~3% of TP53-mutant cancers",
    },
    {
        "gene": "TP53",
        "gene_id": "ENSG00000141510",
        "transcript_id": "ENST00000269305",
        "protein_position": 249,
        "ref_aa": "R",
        "alt_aa": "S",
        "label": "TP53 R249S",
        "cancer_types": ["hepatocellular carcinoma"],
        "frequency_note": "Aflatoxin-associated HCC hotspot",
    },
    # ── PIK3CA ───────────────────────────────────────────────────────────
    {
        "gene": "PIK3CA",
        "gene_id": "ENSG00000121879",
        "transcript_id": "ENST00000263967",
        "protein_position": 1047,
        "ref_aa": "H",
        "alt_aa": "R",
        "label": "PIK3CA H1047R",
        "cancer_types": ["breast", "endometrial", "colorectal"],
        "frequency_note": "Most common PIK3CA hotspot",
    },
    {
        "gene": "PIK3CA",
        "gene_id": "ENSG00000121879",
        "transcript_id": "ENST00000263967",
        "protein_position": 545,
        "ref_aa": "E",
        "alt_aa": "K",
        "label": "PIK3CA E545K",
        "cancer_types": ["breast", "endometrial", "colorectal"],
        "frequency_note": "Second most common PIK3CA hotspot",
    },
    # ── IDH1 ─────────────────────────────────────────────────────────────
    {
        "gene": "IDH1",
        "gene_id": "ENSG00000138413",
        "transcript_id": "ENST00000415913",
        "protein_position": 132,
        "ref_aa": "R",
        "alt_aa": "H",
        "label": "IDH1 R132H",
        "cancer_types": ["glioma", "AML", "cholangiocarcinoma"],
        "frequency_note": "~90% of IDH1-mutant gliomas; peptidomics+ vaccine target (NOA-16)",
    },
    # ── NRAS ─────────────────────────────────────────────────────────────
    {
        "gene": "NRAS",
        "gene_id": "ENSG00000213281",
        "transcript_id": "ENST00000369535",
        "protein_position": 61,
        "ref_aa": "Q",
        "alt_aa": "R",
        "label": "NRAS Q61R",
        "cancer_types": ["melanoma", "AML"],
        "frequency_note": "Most common NRAS mutation in melanoma",
    },
    {
        "gene": "NRAS",
        "gene_id": "ENSG00000213281",
        "transcript_id": "ENST00000369535",
        "protein_position": 61,
        "ref_aa": "Q",
        "alt_aa": "K",
        "label": "NRAS Q61K",
        "cancer_types": ["melanoma", "thyroid"],
        "frequency_note": "Second most common NRAS Q61 mutation",
    },
    # ── EGFR ─────────────────────────────────────────────────────────────
    {
        "gene": "EGFR",
        "gene_id": "ENSG00000146648",
        "transcript_id": "ENST00000275493",
        "protein_position": 858,
        "ref_aa": "L",
        "alt_aa": "R",
        "label": "EGFR L858R",
        "cancer_types": ["NSCLC"],
        "frequency_note": "~40% of EGFR-mutant NSCLC",
    },
    {
        "gene": "EGFR",
        "gene_id": "ENSG00000146648",
        "transcript_id": "ENST00000275493",
        "protein_position": 790,
        "ref_aa": "T",
        "alt_aa": "M",
        "label": "EGFR T790M",
        "cancer_types": ["NSCLC"],
        "frequency_note": "Resistance mutation; osimertinib target",
    },
]


def mutant_peptides(
    mutations: list[dict] | None = None,
    lengths: tuple[int, ...] = (8, 9, 10, 11),
    ensembl_release: int = 112,
    flank_length: int = 15,
    require_human_exclusive: bool = True,
    *,
    host_species: str = "human",
    host_proteins: dict[str, str] | list[str] | None = None,
) -> pd.DataFrame:
    """Generate mutant-spanning peptides from recurrent cancer hotspot mutations.

    For each mutation, retrieves the wildtype protein sequence from Ensembl
    (or uses ``mut["wt_sequence"]`` when provided for offline/non-human
    references), introduces the point mutation, and generates all k-mer
    peptides that span the mutated position. By default, peptides appearing
    in any coding protein of *host_species* (or *host_proteins*) are removed.

    Refuses to silently apply human :data:`HOTSPOT_MUTATIONS` coordinates to a
    non-human host species (#217); pass explicit species-scoped *mutations*.
    """
    from .species import resolve_species_context

    ctx = resolve_species_context(host_species, ensembl_release=ensembl_release)

    if mutations is None:
        if not ctx.is_human_host:
            raise ValueError(
                f"Human HOTSPOT_MUTATIONS cannot be silently applied to host_species="
                f"{ctx.host_species!r}; pass explicit species-scoped mutations instead."
            )
        mutations = HOTSPOT_MUTATIONS

    ensembl = None
    needs_ensembl = any("wt_sequence" not in mut for mut in mutations)
    if needs_ensembl:
        from pyensembl import EnsemblRelease

        ensembl = (
            EnsemblRelease(ensembl_release)
            if ctx.is_human_host
            else EnsemblRelease(ensembl_release, species=ctx.pyensembl_species)
        )
    rows: list[dict] = []

    for mut in mutations:
        pos = mut["protein_position"]  # 1-based
        ref_aa = mut["ref_aa"]
        alt_aa = mut["alt_aa"]

        if mut.get("wt_sequence"):
            wt_protein = str(mut["wt_sequence"])
        else:
            transcript_id = mut["transcript_id"]
            try:
                assert ensembl is not None
                transcript = ensembl.transcript_by_id(transcript_id)
                wt_protein = transcript.protein_sequence
            except Exception:
                continue

        if not wt_protein:
            continue

        # Verify wildtype residue matches
        idx = pos - 1  # 0-based
        if idx >= len(wt_protein) or wt_protein[idx] != ref_aa:
            continue

        # Create mutant protein
        mut_protein = wt_protein[:idx] + alt_aa + wt_protein[idx + 1 :]

        for k in lengths:
            # Generate peptides spanning the mutation site
            start = max(0, idx - k + 1)
            end = min(len(mut_protein) - k + 1, idx + 1)
            for i in range(start, end):
                mut_pep = mut_protein[i : i + k]
                wt_pep = wt_protein[i : i + k]
                if not set(mut_pep).issubset(AA20):
                    continue
                if mut_pep == wt_pep:
                    continue  # should not happen, but safety check
                n_flank = mut_protein[max(0, i - flank_length) : i]
                c_flank = mut_protein[i + k : i + k + flank_length]
                rows.append(
                    {
                        "label": mut["label"],
                        "gene": mut["gene"],
                        "gene_id": mut.get("gene_id", ""),
                        "mutation": f"{ref_aa}{pos}{alt_aa}",
                        "ref_aa": ref_aa,
                        "alt_aa": alt_aa,
                        "protein_position": pos,
                        "peptide": mut_pep,
                        "wildtype_peptide": wt_pep,
                        "length": k,
                        "start": i + 1,
                        "end": i + k,
                        "n_flank": n_flank,
                        "c_flank": c_flank,
                        "mutation_offset": idx - i,
                    }
                )

    out = pd.DataFrame(rows)
    if require_human_exclusive and not out.empty:
        if host_proteins is not None:
            from .viral import _proteome_kmers_from_sequences

            host_peptides = _proteome_kmers_from_sequences(host_proteins, tuple(lengths))
            out = out[~out["peptide"].isin(host_peptides)].reset_index(drop=True)
        elif ctx.is_human_host:
            from .peptides import _reference_overlapping_peptides

            human_peptides = _reference_overlapping_peptides(
                set(out["peptide"]),
                ensembl_release=ensembl_release,
                lengths=lengths,
            )
            out = out[~out["peptide"].isin(human_peptides)].reset_index(drop=True)
        else:
            from hitlist.proteome import proteome_kmer_set

            host_peptides = proteome_kmer_set(
                release=ensembl_release,
                lengths=tuple(lengths),
                gene_ids=None,
                species=ctx.pyensembl_species,
            )
            out = out[~out["peptide"].isin(host_peptides)].reset_index(drop=True)
    out.attrs["species_context"] = ctx.to_provenance()
    return out


def _normalize_mutation_tokens(mutations: str | Iterable[str | dict]) -> list[str]:
    """Normalize mutation inputs into Hitlist ``GENE:R123H`` tokens.

    Accepts ``"KRAS:G12D"``, comma-separated ``"KRAS:G12D,TP53:R175H"``,
    space-separated Tsarina labels like ``"KRAS G12D"``, or hotspot dicts from
    :data:`HOTSPOT_MUTATIONS`.
    """
    items: list[str | dict]
    if isinstance(mutations, str):
        items = [part.strip() for part in mutations.split(",") if part.strip()]
    else:
        items = list(mutations)

    tokens: list[str] = []
    for item in items:
        if isinstance(item, dict):
            gene = str(item.get("gene", "")).strip()
            ref = str(item.get("ref_aa", "")).strip()
            pos = item.get("protein_position")
            alt = str(item.get("alt_aa", "")).strip()
            if not (gene and ref and pos and alt):
                raise ValueError(f"Incomplete mutation dictionary: {item!r}")
            tokens.append(f"{gene}:{ref}{int(pos)}{alt}")
            continue
        raw = str(item).strip()
        if not raw:
            continue
        if ":" in raw:
            tokens.append(raw)
        else:
            parts = raw.split()
            if len(parts) == 2:
                tokens.append(f"{parts[0]}:{parts[1]}")
            else:
                tokens.append(raw)
    return tokens


def discover_mutant_ligands(
    mutations: str | Iterable[str | dict] | None = None,
    *,
    min_pmids: int = 2,
    host_species: str = "human",
    mhc_species: str | None = None,
    proteome_id: str | None = None,
    mhc_class: str | None = "I",
    requested_alleles: Iterable[str] | None = None,
    exclude_healthy: bool | None = None,
    exclude_isobaric_il: bool | None = None,
    exclude_peptides: str | Iterable[str] = (),
    length_min: int = 8,
    length_max: int = 11,
    endogenous_only: bool = False,
    evidence_package: str | Path | None = None,
) -> pd.DataFrame:
    """Discover or look up 1-aa mutant MHC ligands via Hitlist 2.66+ (#1014, #1019, #1029, #1038).

    Wraps :func:`hitlist.find_mutant_ligands` with Tsarina's species and
    verified-package resolution, accepts either de novo discovery
    (``mutations=None``) or targeted mutations (``"KRAS G12D"``,
    ``"KRAS:G12D"``, or :data:`HOTSPOT_MUTATIONS` dicts), and surfaces:

    - MS-isobaric ``I <-> L`` flag (``is_isobaric_il``; excluded by default in
      discovery mode, retained and flagged in targeted mode),
    - wild-type counterpart MS & vital-organ safety stats (``wt_n_rows``,
      ``wt_n_healthy_observations``, ``wt_n_healthy_vital_organ_observations``,
      ``wt_ms_vital_organs``, ``wt_alleles``),
    - CEDAR mutation claims (``is_cedar_mutant``, ``cedar_mutation_raw``),
    - endogenous vs. engineered antigen expression provenance
      (``n_endogenous_observations``, ``n_engineered_antigen_observations``),
    - cross-species NGLY1 vs. chemical deamidation disposition
      (``deamidation_disposition`` via
      :func:`hitlist.ms_equivalence.classify_deamidation_disposition`).

    Parameters
    ----------
    mutations
        ``None`` for de novo discovery of recurrent 1-aa cancer ligands absent
        from the host reference proteome, or a mutation specification (string,
        iterable of ``"GENE:R123H"`` / ``"GENE R123H"`` strings, or hotspot
        dicts).
    min_pmids
        Minimum distinct studies required in discovery mode (default 2).
    host_species, mhc_species
        Host/MHC species resolved through :func:`tsarina.species.resolve_species_context`
        (supports human, mouse, and dog).
    proteome_id
        Optional explicit Hitlist reference ``proteome_id``.
    mhc_class
        Optional MHC class pushdown (``"I"``, ``"II"``, or ``None``; default ``"I"``).
    requested_alleles
        Optional patient/panel MHC alleles forwarded to Hitlist attribution.
    exclude_healthy
        Exclude peptides observed in healthy tissues. Defaults to Hitlist's
        policy (``True`` in discovery mode, ``False`` in targeted mode).
    exclude_isobaric_il
        Exclude MS-indistinguishable ``I <-> L`` matches. Defaults to Hitlist's
        policy (``True`` in discovery mode, ``False`` in targeted mode).
    exclude_peptides
        Optional peptide sequence(s) to exclude (e.g. known germline variants).
    length_min, length_max
        Inclusive peptide length bounds (default 8-11 for MHC class I).
    endogenous_only
        When ``True``, forwarded to Hitlist to retain only ligands with
        endogenous or unengineered ex vivo tumor observations.
    evidence_package
        Optional verified Hitlist evidence package directory (falls back to
        ``TSARINA_EVIDENCE_PACKAGE`` / ``HITLIST_EVIDENCE_PACKAGE``).
    """
    from hitlist import find_mutant_ligands
    from hitlist.ms_equivalence import classify_deamidation_disposition

    from .evidence_store import resolve_evidence_package
    from .species import resolve_species_context

    ctx = resolve_species_context(host_species, mhc_species=mhc_species)
    normalized_mutations = _normalize_mutation_tokens(mutations) if mutations is not None else None
    resolved_package = resolve_evidence_package(evidence_package)

    out = find_mutant_ligands(
        mutations=normalized_mutations,
        min_pmids=min_pmids,
        species=ctx.mhc_species,
        proteome_id=proteome_id,
        mhc_class=mhc_class,
        requested_alleles=requested_alleles,
        exclude_healthy=exclude_healthy,
        exclude_isobaric_il=exclude_isobaric_il,
        endogenous_only=endogenous_only,
        exclude_peptides=exclude_peptides,
        length_min=length_min,
        length_max=length_max,
        package=resolved_package,
    )

    if (
        not out.empty
        and "deamidation_disposition" not in out.columns
        and "wt_peptide" in out.columns
    ):
        out = out.copy()
        cls_label = str(mhc_class or "")
        out["deamidation_disposition"] = [
            str(
                classify_deamidation_disposition(
                    str(row.peptide),
                    mhc_class=cls_label,
                    c_flank=str(getattr(row, "c_flank", "") or ""),
                    wt_peptide=str(getattr(row, "wt_peptide", "") or ""),
                )["deamidation_disposition"]
            )
            for row in out.itertuples(index=False)
        ]
    elif out.empty and "deamidation_disposition" not in out.columns:
        out = out.copy()
        out["deamidation_disposition"] = pd.Series(dtype=str)

    out.attrs["species_context"] = ctx.to_provenance()
    return out


def _cedar_mutation_summary(hits: pd.DataFrame) -> pd.DataFrame | None:
    """Summarize CEDAR mutation claims per peptide when present on observations."""
    if hits.empty or "peptide" not in hits.columns or "epitope_mutation_raw" not in hits.columns:
        return None
    rows: list[dict[str, object]] = []
    for pep, grp in hits.groupby("peptide", sort=False):
        claims = sorted(
            {str(val).strip() for val in grp["epitope_mutation_raw"].dropna() if str(val).strip()}
        )
        raw = ";".join(claims)
        rows.append(
            {
                "peptide": str(pep),
                "is_cedar_mutant": bool(raw),
                "cedar_mutation_raw": raw,
            }
        )
    return pd.DataFrame(rows)


def mutant_iedb_overlap(
    mutations: list[dict] | None = None,
    lengths: tuple[int, ...] = (8, 9, 10, 11),
    ensembl_release: int = 112,
    iedb_path: str | Path | None = None,
    cedar_path: str | Path | None = None,
    mhc_class: str | None = "I",
    *,
    host_species: str = "human",
    mhc_species: str | None = None,
    requested_alleles: list[str] | tuple[str, ...] | None = None,
    evidence_scope: str = "all",
    condition_scope: str = "all",
    observations: pd.DataFrame | None = None,
    host_proteins: dict[str, str] | list[str] | None = None,
) -> pd.DataFrame:
    """Find mutant-spanning peptides with public IEDB/CEDAR mass spec support.

    Supports species-scoped references (#217) and multi-tier MS attribution
    (#216) when *requested_alleles* or *observations* are provided.
    """
    from .ms_evidence import aggregate_ms_hits_for_iedb_columns, load_public_ms_hits
    from .species import resolve_species_context

    ctx = resolve_species_context(
        host_species,
        mhc_species=mhc_species,
        ensembl_release=ensembl_release,
    )

    mdf = mutant_peptides(
        mutations=mutations,
        lengths=lengths,
        ensembl_release=ensembl_release,
        host_species=host_species,
        host_proteins=host_proteins,
    )
    if mdf.empty:
        mdf["has_iedb_hit"] = pd.Series(dtype=bool)
        mdf["iedb_alleles"] = pd.Series(dtype=str)
        mdf["iedb_hit_count"] = pd.Series(dtype=int)
        mdf.attrs["species_context"] = ctx.to_provenance()
        return mdf

    unique_peptides = set(mdf["peptide"].unique())
    if observations is not None:
        hits = observations.copy()
    else:
        hits = load_public_ms_hits(
            peptides=unique_peptides,
            iedb_path=iedb_path,
            cedar_path=cedar_path,
            mhc_class=mhc_class,
            mhc_species=ctx.mhc_species,
            classify_source=False,
            drop_binding_assays=True,
            condition_scope=condition_scope,
        )

    if requested_alleles is not None or evidence_scope != "all" or observations is not None:
        from .ms_attribution import attribute_ms_evidence, summarize_ms_attribution

        attributed = attribute_ms_evidence(
            mdf[["peptide"]].drop_duplicates(),
            hits,
            requested_alleles=requested_alleles,
            species_context=ctx,
            evidence_scope=evidence_scope,
            condition_scope=condition_scope,
            evidence_loaded=True,
        )
        summary = summarize_ms_attribution(attributed, group_cols=("peptide",))
        mdf = mdf.merge(summary, on="peptide", how="left")
        if "is_cedar_mutant" in mdf.columns:
            mdf["is_cedar_mutant"] = mdf["is_cedar_mutant"].fillna(False).astype(bool)
        if "cedar_mutation_raw" in mdf.columns:
            mdf["cedar_mutation_raw"] = mdf["cedar_mutation_raw"].fillna("").astype(str)
        mdf["iedb_hit_count"] = (
            pd.to_numeric(mdf["ms_hit_count"], errors="coerce").fillna(0).astype(int)
        )
        mdf["iedb_alleles"] = mdf["ms_alleles"].fillna("")
        mdf["has_iedb_hit"] = mdf["iedb_hit_count"] > 0
        if evidence_scope != "all":
            mdf = mdf[mdf["has_iedb_hit"]].reset_index(drop=True)
        mdf.attrs["species_context"] = ctx.to_provenance()
        return mdf

    if hits.empty:
        mdf["has_iedb_hit"] = False
        mdf["iedb_alleles"] = ""
        mdf["iedb_hit_count"] = 0
        mdf.attrs["species_context"] = ctx.to_provenance()
        return mdf

    hit_summary = aggregate_ms_hits_for_iedb_columns(hits)

    mdf = mdf.merge(hit_summary, on="peptide", how="left")
    cedar_summary = _cedar_mutation_summary(hits)
    if cedar_summary is not None:
        mdf = mdf.merge(cedar_summary, on="peptide", how="left")
        mdf["is_cedar_mutant"] = mdf["is_cedar_mutant"].fillna(False).astype(bool)
        mdf["cedar_mutation_raw"] = mdf["cedar_mutation_raw"].fillna("").astype(str)
    mdf["has_iedb_hit"] = mdf["iedb_hit_count"].notna() & (mdf["iedb_hit_count"] > 0)
    mdf["iedb_hit_count"] = mdf["iedb_hit_count"].fillna(0).astype(int)
    mdf["iedb_alleles"] = mdf["iedb_alleles"].fillna("")
    mdf.attrs["species_context"] = ctx.to_provenance()
    return mdf
