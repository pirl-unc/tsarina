"""Versioned scientific inputs for mortality-prioritized CTA vaccine design."""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from hashlib import sha256
from importlib.metadata import version

import pandas as pd

# Broad histology cohorts, following OncoRef's mortality coverage report. No
# narrow subtype is used to stand in for an entire mortality category.
DEFAULT_CANCER_COHORTS = {
    "lung": ["LUAD", "LUSC"],
    "colorectal": ["COAD", "READ"],
    "liver": ["LIHC"],
    "breast": ["BRCA"],
    "stomach": ["STAD"],
    "pancreas": ["PAAD"],
    "esophagus": ["ESCA"],
    "head_and_neck": ["HNSC"],
    "prostate": ["PRAD"],
    "cervix": ["CESC"],
    "bladder": ["BLCA"],
    "kidney": ["KICH", "KIRC", "KIRP"],
    "melanoma": ["SKCM"],
    "ovary": ["OV"],
    "uterus_endometrium": ["UCEC"],
    "thyroid": ["THCA"],
    "brain_cns": ["GBM", "LGG"],
    "non_hodgkin_lymphoma": ["DLBC"],
    "leukemia_AML": ["LAML"],
    "mesothelioma": ["MESO"],
    "testicular_germ_cell": ["TGCT"],
    "adrenal": ["ACC"],
}


@dataclass(frozen=True)
class Protein:
    """One translated occurrence; all isoforms participate in the background."""

    gene_id: str
    gene_name: str
    protein_id: str
    sequence: str
    transcript_id: str = ""
    canonical: bool = True
    contig: str = ""


@dataclass
class VaccineInputs:
    """Portable inputs; prevalence must already be summed/ranked as proteoforms.

    ``prevalence`` columns: proteoform_key, cancer_code, prevalence_p95,
    n_samples. ``gene_keys`` maps genes to those exact expression identities.
    Supplying these inputs permits offline runs without substituting gene-level
    prevalence arithmetic. MS observations may be supplied or read live.
    """

    proteins: list[Protein]
    cta_gene_ids: set[str]
    gene_keys: dict[str, str]
    prevalence: pd.DataFrame
    burden: pd.DataFrame
    cohorts: dict[str, list[str]]
    ms_hits: pd.DataFrame | None = None
    provenance: dict = field(default_factory=dict)
    source_tables: dict[str, pd.DataFrame] = field(default_factory=dict)
    canine_evidence: dict | None = None


MIN_HITLIST_VERSION = "2.155.0"


def require_current_hitlist():
    """Check imported code, not possibly shadowing distribution metadata."""
    from hitlist.version import __version__
    from packaging.version import Version

    if Version(__version__) < Version(MIN_HITLIST_VERSION):
        raise ImportError(
            f"Vaccine design requires Hitlist >={MIN_HITLIST_VERSION}; imported {__version__}. "
            "Install tsarina[vaccine] in a compatible environment."
        )


def resolve_background_cta_ids(proteins, cta_ids, *, inherit_alternate_haplotypes=True):
    """Resolve same-gene alternate haplotypes without admitting unrelated loci (#187).

    OncoRef curates primary gene IDs. Ensembl's HSCHR alternate haplotypes
    can annotate the same gene with another ID (for example PRAME and MAGEA6).
    Those are CTA gene occurrences, not independent somatic sources. Only an
    ``HSCHR*`` locus listed in OncoRef's ``alternate_ensembl_gene_ids`` for a
    curated CTA gene or matching a non-empty exact symbol of a curated
    non-HSCHR occurrence is inherited; ordinary non-CTA loci on primary
    chromosomes and unnamed genes (empty symbol) remain background. This
    resolution never changes expression keys or adds prevalence values.
    """
    from .partition import ALIAS_COLUMNS, resolve_cta_alternate_haplotype_ids

    if not inherit_alternate_haplotypes:
        return set(cta_ids), pd.DataFrame(columns=list(ALIAS_COLUMNS))
    alt_ids, table = resolve_cta_alternate_haplotype_ids(proteins, set(cta_ids))
    return set(cta_ids) | alt_ids, table


def load_vaccine_inputs(
    definition="current", ensembl_release=112, cohorts=None, auto_fetch=False, on_progress=None
):
    """Read OncoRef references and every translated Ensembl coding isoform.

    Ensembl assets must be installed/indexed (``pyensembl install --release``).
    Expression downloads are explicit via ``auto_fetch``. Never change the
    active Ensembl release or repair scientific reference data silently.
    """
    import oncoref
    from oncoref import expression, proteoforms, target_selection
    from pyensembl import EnsemblRelease

    from .cta_selection import CTA_selection

    require_current_hitlist()

    if definition not in {"current", "strict", "loose"}:
        raise ValueError("CTA definition must be current, strict or loose")
    selection = CTA_selection(species="human") if definition == "current" else None
    if selection is not None:
        selected = selection.loc[selection.category.eq("CTA")]
        ids = {gene for genes in selected.gene_ids for gene in genes}
        selection_meta = target_selection.metadata()
        cta_reference = selection
    else:
        from oncoref import cta

        ids = cta.cta_gene_ids() if definition == "strict" else cta.cta_extended_gene_ids()
        selection_meta = None
        cta_reference = cta.cta_df() if definition == "strict" else cta.cta_extended_df()
    cohorts = DEFAULT_CANCER_COHORTS if cohorts is None else cohorts
    _validate_cohorts(cohorts)
    # The genome registry includes identical proteins omitted by the focused
    # CTA registry (e.g. RBMY1F/J); expression is collapsed BEFORE percentiling.
    keys = {g: proteoforms.proteoform_key(g, scope="genome") for g in ids}
    frames = []
    for code in dict.fromkeys(c for cs in cohorts.values() for c in cs):
        if on_progress:
            on_progress(f"Reading OncoRef p95 proteoform prevalence: {code}")
        frame = expression.proteoform_within_sample_top_fraction(
            code, threshold=0.95, scope="genome", auto_fetch=auto_fetch
        ).copy()
        frame["cancer_code"] = code
        frame = frame.rename(columns={"frac_samples_top5pct": "prevalence_p95"})
        # Keep the full denominator and provenance frame, including non-CTAs.
        frames.append(frame)
    if on_progress:
        on_progress(f"Loading translated Ensembl r{ensembl_release} proteins")
    proteins = []
    from .gene_sets import is_coding_gene, is_coding_transcript
    from .peptides import canonical_transcript_rank

    # Only sequences are needed here, not Hitlist's large inverted k-mer index.
    # Keep every translated transcript and its source occurrence, including
    # repeated ENSPs, so shared IDs cannot hide a non-CTA source gene.
    # Canonical designation prefers MANE_Select > Ensembl_canonical > longest ORF.
    for gene in EnsemblRelease(ensembl_release).genes():
        if not is_coding_gene(gene):
            continue
        translated = [
            (t, t.protein_sequence)
            for t in gene.transcripts
            if is_coding_transcript(t) and t.protein_sequence
        ]
        if not translated:
            continue
        if len(translated) == 1:
            transcript, seq = translated[0]
            proteins.append(
                Protein(
                    gene.id,
                    gene.name,
                    transcript.protein_id or transcript.id,
                    seq,
                    transcript.id,
                    True,
                    getattr(gene, "contig", ""),
                )
            )
        else:
            ranks = [canonical_transcript_rank(t, seq) for t, seq in translated]
            best_rank = max(ranks)
            for (transcript, seq), rank in zip(translated, ranks):
                proteins.append(
                    Protein(
                        gene.id,
                        gene.name,
                        transcript.protein_id or transcript.id,
                        seq,
                        transcript.id,
                        rank == best_rank,
                        getattr(gene, "contig", ""),
                    )
                )
    burden = oncoref.cancer_burden_df()
    tables = {
        "cta_reference": cta_reference,
        "proteoform_reference": proteoforms.proteoform_groups(scope="genome"),
        "burden_reference": burden,
        "expression_availability": expression.cancer_reference_expression_availability(),
    }
    return VaccineInputs(
        proteins,
        ids,
        keys,
        pd.concat(frames, ignore_index=True),
        burden,
        cohorts,
        provenance={
            "definition": definition,
            "oncoref_version": version("oncoref"),
            "hitlist_version": version("hitlist"),
            "ensembl_release": ensembl_release,
            **(
                {
                    "cta_selection_policy_ids": sorted(selection.policy_id.dropna().unique()),
                    "cta_selection_reference_ids": sorted(selection.reference_id.dropna().unique()),
                    "cta_selection_source_snapshot_ids": sorted(
                        selection.source_snapshot_id.dropna().unique()
                    ),
                    "cta_selection_release_ready": bool(
                        (selection_meta or {}).get("release_ready", False)
                    ),
                    "background_policy": "tsarina.current-selection-alternate-haplotypes.v1",
                }
                if selection is not None
                else {}
            ),
            "expression_scope": "genome",
            "expression_threshold": 0.95,
            "protein_reference_sha256": sha256(
                "\n".join(
                    sorted(
                        f"{p.protein_id}:{p.transcript_id}:{p.gene_id}:{p.contig}:{p.sequence}"
                        for p in proteins
                    )
                ).encode()
            ).hexdigest(),
        },
        source_tables=tables,
    )


def _validate_cohorts(cohorts):
    if not cohorts or any(not cs or isinstance(cs, str) for cs in cohorts.values()):
        raise ValueError("Cancer cohort mapping must contain nonempty lists")
    flat = [c for cs in cohorts.values() for c in cs]
    if len(flat) != len(set(flat)):
        raise ValueError("A cohort cannot be counted twice across mortality categories")


def rank_proteoforms(inputs: VaccineInputs):
    """Collapse byte-identical canonical sequences; score each category once.

    Return ranking, complete per-cohort contributions, category summaries.
    Missing measurements yield an observed partial score with explicit
    missingness, rather than asserted zero expression. Registry disagreements fail.
    """
    _validate_cohorts(inputs.cohorts)
    if not inputs.cta_gene_ids:
        raise ValueError("CTA input set is empty")
    if set(inputs.cta_gene_ids) - set(inputs.gene_keys):
        raise ValueError("CTA genes are missing their proteoform expression keys")
    if inputs.burden["burden_category"].duplicated().any():
        dups = sorted(
            inputs.burden.loc[inputs.burden["burden_category"].duplicated(), "burden_category"]
            .astype(str)
            .unique()
        )
        raise ValueError(f"Duplicate burden_category entries: {dups}")
    burden = inputs.burden.set_index("burden_category")
    missing = set(inputs.cohorts) - set(burden.index)
    if missing:
        raise ValueError(f"Unknown mortality categories: {sorted(missing)}")
    weights = pd.to_numeric(burden.world_mortality_pct, errors="raise")
    # Published shares are rounded (OncoRef 1.8.207 sums to 100.2%). Preserve
    # their source values, without imposing spurious exact normalization.
    if weights.isna().any() or (weights < 0).any() or (weights > 100).any():
        raise ValueError("Invalid world mortality shares")
    best, occurrences = {}, {}
    for p in inputs.proteins:
        if p.gene_id not in inputs.cta_gene_ids:
            continue
        occurrences.setdefault(p.gene_id, []).append(p)
        previous = best.get(p.gene_id)
        if previous is None or (not p.canonical, -len(p.sequence), p.protein_id) < (
            not previous.canonical,
            -len(previous.sequence),
            previous.protein_id,
        ):
            best[p.gene_id] = p
    grouped = {}
    for gene in sorted(inputs.cta_gene_ids):
        p = best.get(gene, Protein(gene, gene, "", ""))
        grouped.setdefault(p.sequence or f"missing:{gene}", []).append(p)
    prevalence = inputs.prevalence.copy()
    if prevalence.duplicated(["proteoform_key", "cancer_code"]).any():
        raise ValueError("Duplicate proteoform/cohort prevalence measurements")
    values = pd.to_numeric(prevalence.prevalence_p95, errors="raise")
    ns = pd.to_numeric(prevalence.n_samples, errors="raise")
    if ((values.dropna() < 0) | (values.dropna() > 1)).any() or (
        ns.isna().any() or (ns <= 0).any() or (ns % 1 != 0).any()
    ):
        raise ValueError("Prevalence must be a fraction with positive integer sample denominators")
    totals = {}
    for code, sub in prevalence.groupby("cancer_code"):
        counts = sub.n_samples.unique()
        if len(counts) != 1:
            raise ValueError(f"Inconsistent sample denominators for {code}")
        totals[code] = int(counts[0])
    lookup_map: dict[tuple[object, object], float] = {
        (k, c): float(v) if pd.notna(v) else float("nan")
        for k, c, v in zip(prevalence["proteoform_key"], prevalence["cancer_code"], values)
    }
    ranked, detailed, summaries = [], [], []
    for members in grouped.values():
        keys = {inputs.gene_keys[p.gene_id] for p in members}
        if len(keys) != 1:
            raise ValueError(
                "Identical protein sequences disagree with OncoRef expression grouping: "
                + "/".join(p.gene_name for p in members)
                + ". Update the upstream proteoform registry; prevalences cannot be added."
            )
        key = keys.pop()
        seq = members[0].sequence
        sources = [
            occurrence
            for member in members
            for occurrence in occurrences.get(member.gene_id, [member])
            if occurrence.sequence == seq
        ]
        name = "/".join(sorted({p.gene_name for p in members}))
        score, complete = 0.0, True
        for category, codes in inputs.cohorts.items():
            reference = burden.loc[category].to_dict()
            total = sum(totals.get(c, 0) for c in codes)
            weighted, measured = 0.0, 0
            for code in codes:
                value = lookup_map.get((key, code), float("nan"))
                n = totals.get(code, 0)
                if pd.notna(value):
                    weighted += value * n
                    measured += n
                detailed.append(
                    {
                        "proteoform_key": key,
                        "name": name,
                        "burden_category": category,
                        "cancer_code": code,
                        "prevalence_p95": value,
                        "n_samples": n or None,
                        "measurement_status": "observed" if pd.notna(value) else "missing",
                        **reference,
                    }
                )
            fully_measured = measured == total and total > 0 and all(c in totals for c in codes)
            # No denominator for an absent cohort: observed score is not claimed
            # to be a category-wide lower bound. Its missingness remains explicit.
            fraction = weighted / total if total else float("nan")
            contribution = (
                float(reference["world_mortality_pct"])
                / 100
                * (fraction if pd.notna(fraction) else 0)
            )
            score += contribution
            complete &= fully_measured
            summaries.append(
                {
                    "proteoform_key": key,
                    "name": name,
                    "burden_category": category,
                    "cancer_codes": ";".join(codes),
                    "prevalence_p95": fraction,
                    "n_samples": total,
                    "n_measured_samples": measured,
                    "complete_measurement": fully_measured,
                    "score_contribution": contribution,
                    **reference,
                }
            )
        ranked.append(
            {
                "proteoform_key": key,
                "name": name,
                "gene_ids": ";".join(p.gene_id for p in members),
                "protein_ids": ";".join(sorted({p.protein_id for p in sources})),
                "transcript_ids": ";".join(sorted({p.transcript_id for p in sources})),
                "sequence": seq,
                "sequence_sha256": sha256(seq.encode()).hexdigest(),
                "length_aa": len(seq),
                "mortality_weighted_score": score,
                "complete_measurement": complete,
            }
        )
    ranking = (
        pd.DataFrame(ranked)
        .sort_values(["mortality_weighted_score", "name"], ascending=[False, True])
        .reset_index(drop=True)
    )
    if ranking.proteoform_key.duplicated().any():
        raise ValueError(
            "OncoRef groups non-identical reference sequences; reconcile Ensembl release"
        )
    ranking.insert(0, "rank", range(1, len(ranking) + 1))
    return ranking, pd.DataFrame(detailed), pd.DataFrame(summaries)


def filter_ms_modality(hits):
    """Require established positive MS modality, retaining rejected rows for audit (#209).

    Follows Hitlist's structured assay-modality and outcome-polarity contract
    (:func:`hitlist.assays.annotate_assays`):

    - An explicit mass-spectrometry assay method with a compatible ligand
      response requires an established positive qualitative outcome
      (``Positive``, ``Positive-High``, ``Positive-Intermediate``, or
      ``Positive-Low``). Blank, ``unknown``, or negative outcomes are rejected.
      Structured MS method + positive outcome still takes precedence over a
      legacy ``is_binding_assay`` flag.
    - Curated ``source="supplement"`` MS tables without an explicit method are
      accepted unless marked negative or non-positive/unknown.
    - Portable supplied rows with no ``assay_method`` / ``response_measured``
      that declare ``assay_modality`` as ``ms`` / ``mass_spectrometry`` still
      require an established positive qualitative measurement or explicit
      ``ms_outcome_status`` in ``{"positive_result", "curated_ligand_table"}``.
    - Conflicting method/response pairs, binding assays, structural/non-MS
      methods, unknown modalities, negative outcomes, and unestablished MS
      outcomes are rejected with distinct ``rejection_reason`` values.
    """
    from hitlist.assays import ASSAY_COLUMNS, annotate_assays

    from .mhc import is_truthy

    if hits.empty:
        rejected = hits.copy()
        rejected["rejection_reason"] = pd.Series(dtype=str)
        return hits.copy(), rejected

    annotated = annotate_assays(hits.reindex(columns=ASSAY_COLUMNS))
    method = hits.get("assay_method", pd.Series("", index=hits.index)).fillna("").astype(str)
    method = method.str.strip().str.lower()
    response = hits.get("response_measured", pd.Series("", index=hits.index)).fillna("").astype(str)
    response = response.str.strip().str.lower()
    declared_modality = (
        hits.get("assay_modality", pd.Series("", index=hits.index))
        .fillna("")
        .astype(str)
        .str.strip()
        .str.lower()
    )
    supplied_outcome = (
        hits.get("ms_outcome_status", pd.Series("", index=hits.index))
        .fillna("")
        .astype(str)
        .str.strip()
        .str.lower()
    )
    legacy_binding = (
        hits["is_binding_assay"].map(is_truthy)
        if "is_binding_assay" in hits.columns
        else pd.Series(False, index=hits.index)
    )

    ann_modality = annotated["assay_modality"].astype(str)
    ann_basis = annotated["assay_modality_source"].astype(str)
    ann_outcome = annotated["ms_outcome_status"].astype(str)

    # Structured positive MS (Hitlist contract): structured MS method + positive
    # qualitative result, or curated MS-only supplement with blank/positive result.
    accepted = annotated["is_ms_observation"].astype(bool).copy()

    # Portable supplied rows that omit assay_method/response_measured and declare
    # MS modality explicitly still require an established positive outcome.
    declared_ms_only = (
        method.eq("")
        & response.eq("")
        & declared_modality.isin({"ms", "mass_spectrometry"})
        & ~legacy_binding
    )
    established_positive = ann_outcome.eq("positive_result") | (
        ann_outcome.eq("unestablished")
        & supplied_outcome.isin({"positive_result", "curated_ligand_table"})
    )
    accepted |= declared_ms_only & established_positive

    rejected_mask = ~accepted
    rejected = hits[rejected_mask].copy()
    rej_mod = ann_modality[rejected_mask]
    rej_basis = ann_basis[rejected_mask]
    rej_outcome = ann_outcome[rejected_mask]
    rej_method = method[rejected_mask]
    rej_response = response[rejected_mask]
    rej_declared_ms = declared_ms_only[rejected_mask]
    rej_legacy_binding = legacy_binding[rejected_mask]

    reasons = pd.Series("unknown_assay_modality", index=rejected.index, dtype=object)
    reasons.loc[
        rej_method.ne("")
        | rej_response.ne("")
        | rej_mod.isin({"structural", "non_ms_ligand", "other"})
    ] = "explicit_non_ms_assay"
    reasons.loc[rej_mod.eq("binding") | rej_legacy_binding] = "binding_assay"
    reasons.loc[rej_mod.eq("ms") | rej_declared_ms] = "unestablished_ms_outcome"
    reasons.loc[rej_basis.eq("conflicting_fields")] = "conflicting_assay_fields"
    reasons.loc[(rej_mod.eq("ms") | rej_declared_ms) & rej_outcome.eq("negative")] = (
        "negative_assay_result"
    )
    rejected["rejection_reason"] = reasons
    return hits[accepted].copy(), rejected


def sample_affinity_support(hits, scores, alleles, cutoff, allow_untyped):
    """Every binding panel allele in a typed sample, or permitted untyped MS.

    No best-of-haplotype or presentation-percentile gate is applied. The exact
    observed peptide remains the evidence unit; nested peptide inference is not
    used. Study-wide allele pools are not individual sample genotypes.
    """
    from .mhc import (
        exact_hla_alleles,
        has_usable_sample_allele_set,
        is_predicted_restriction_row,
        is_truthy,
        restriction_evidence_code,
        restriction_evidence_source,
    )
    from .ms_conditions import CONDITION_PROVENANCE_COLUMNS, enrich_ms_conditions
    from .spanning import finalize_ms_evidence, record_ms_evidence

    if not hits.empty and not (set(CONDITION_PROVENANCE_COLUMNS) <= set(hits.columns)):
        hits = enrich_ms_conditions(hits)

    lookup = scores.set_index(["peptide", "allele"])
    stats, assignments = {}, []
    for row in hits.to_dict(orient="records"):
        peptide = str(row["peptide"])
        restriction = exact_hla_alleles(row.get("mhc_restriction", ""))
        is_predicted = is_predicted_restriction_row(row)
        ev_source = restriction_evidence_source(row)
        ev_code = restriction_evidence_code(row)
        if has_usable_sample_allele_set(row, allow_partial_subset=True):
            sample = exact_hla_alleles(row.get("mhc_allele_set", ""))
        elif is_predicted:
            sample = set()
        else:
            sample = restriction
        mono = (
            is_truthy(row.get("is_monoallelic", False))
            and not is_predicted
            and len(restriction) == 1
        )
        if mono:
            sample = restriction
        tier = "monoallelic_ms" if mono else "sample_allele_ms"
        if not sample:
            if not allow_untyped:
                continue
            tier = "unrestricted_ms"
        for allele in alleles:
            if sample and allele not in sample:
                continue
            affinity = float(lookup.loc[(peptide, allele), "affinity_nm"])
            if affinity >= cutoff:
                continue
            record_ms_evidence(stats, (peptide, allele, tier), row)
            assignments.append(
                {
                    "peptide": peptide,
                    "allele": allele,
                    "evidence_tier": tier,
                    "sample_alleles": ";".join(sorted(sample)),
                    "affinity_nm": affinity,
                    "restriction_evidence": ev_source,
                    "is_predicted_restriction": bool(is_predicted),
                    "mhc_restriction_evidence_code": ev_code,
                    "intervention_type": str(row.get("intervention_type", "") or ""),
                    "is_control_arm": row.get("is_control_arm", pd.NA),
                    "antigen_expression_mode": str(row.get("antigen_expression_mode", "") or ""),
                    "arm_condition_linkage": str(row.get("arm_condition_linkage", "") or ""),
                    **{k: row.get(k, "") for k in ("provenance_id", "assay_iri", "pmid", "source")},
                }
            )
    rows = []
    for peptide, allele in sorted({(p, a) for p, a, _ in stats}):
        for tier in ("monoallelic_ms", "sample_allele_ms", "unrestricted_ms"):
            if (peptide, allele, tier) in stats:
                score = lookup.loc[(peptide, allele)].to_dict()
                rows.append(
                    {
                        "peptide": peptide,
                        "allele": allele,
                        "length": len(peptide),
                        "evidence_tier": tier,
                        **finalize_ms_evidence(stats[peptide, allele, tier]),
                        **score,
                    }
                )
                break
    result = pd.DataFrame(rows)
    result.attrs["ms_assignments"] = pd.DataFrame(
        assignments,
        columns=[
            "peptide",
            "allele",
            "evidence_tier",
            "sample_alleles",
            "affinity_nm",
            "restriction_evidence",
            "is_predicted_restriction",
            "mhc_restriction_evidence_code",
            "intervention_type",
            "is_control_arm",
            "antigen_expression_mode",
            "arm_condition_linkage",
            "provenance_id",
            "assay_iri",
            "pmid",
            "source",
        ],
    )
    return result


def concat_audit_rejections(first: pd.DataFrame, second: pd.DataFrame) -> pd.DataFrame:
    """Concatenate two MS audit-rejection tables preserving columns when empty."""
    if first.empty and second.empty:
        cols = list(dict.fromkeys([*first.columns, *second.columns, "rejection_reason"]))
        return pd.DataFrame(columns=cols)
    if first.empty:
        return second.reset_index(drop=True)
    if second.empty:
        return first.reset_index(drop=True)
    return pd.concat([first, second], ignore_index=True)


def panel_ms_support(
    peptides,
    alleles,
    hits=None,
    predictor="mhcflurry",
    *,
    mode="presentation",
    affinity_nm=1000,
    allow_untyped=False,
    condition_scope="endogenous_only",
):
    """All qualifying MS-supported pMHCs using the existing panel tier policy."""
    from .ms_conditions import filter_ms_conditions, validate_condition_scope

    norm_condition_scope = validate_condition_scope(condition_scope)
    if mode not in {"presentation", "sample_affinity"}:
        raise ValueError("Invalid MS support mode")
    if not math.isfinite(affinity_nm) or affinity_nm <= 0:
        raise ValueError("MS affinity cutoff must be finite and positive")
    from .indexing import load_ms_evidence
    from .scoring import score_presentation
    from .spanning import (
        build_ms_evidence_stats,
        build_panel_candidates,
        index_presentation_scores,
        score_alleles_for_panel,
    )

    if not peptides:
        return pd.DataFrame()
    if hits is None:
        require_current_hitlist()
        hits = load_ms_evidence(
            peptides=set(peptides), drop_binding_assays=False, include_binding=True
        )
    if hits.empty:
        return pd.DataFrame()
    hits = hits[hits.peptide.isin(peptides)].copy()
    if hits.empty:
        return pd.DataFrame()
    for column, value in (("mhc_class", "I"), ("species", "Homo sapiens")):
        if column in hits and not hits[column].eq(value).all():
            raise ValueError("MS inputs must contain only human class-I observations")
    hits, modality_rejected = filter_ms_modality(hits)
    hits, condition_rejected = filter_ms_conditions(
        hits,
        condition_scope=norm_condition_scope,
        exclude_unprofiled=True,
        return_rejected=True,
    )
    rejected = concat_audit_rejections(modality_rejected, condition_rejected)
    attrs = {
        "queried_ms_observations": hits,
        "rejected_ms_observations": rejected,
        "condition_rejected_ms_observations": condition_rejected,
        "ms_condition_scope": norm_condition_scope,
        "ms_input_sha256": sha256(hits.to_csv(index=False).encode()).hexdigest(),
    }
    if hits.empty:
        result = pd.DataFrame()
        result.attrs.update(attrs)
        return result
    wanted = sorted(set(hits.peptide))
    score_alleles = score_alleles_for_panel(alleles, hits)
    scores = score_presentation(wanted, score_alleles, predictor=predictor)
    if scores.duplicated(["peptide", "allele"]).any():
        raise ValueError("Duplicate MS predictions")
    actual = set(zip(scores.peptide, scores.allele))
    if any((p, a) not in actual for p in wanted for a in score_alleles):
        raise ValueError(
            "Incomplete MS presentation prediction coverage; allele inference cannot proceed"
        )
    if mode == "sample_affinity":
        affinities = pd.to_numeric(scores.affinity_nm, errors="raise")
        if not affinities.gt(0).all() or not affinities.map(lambda a: a < float("inf")).all():
            raise ValueError("Invalid MS affinity predictions; allele inference cannot proceed")
        result = sample_affinity_support(hits, scores, alleles, affinity_nm, allow_untyped)
        result.attrs.update(attrs)
        return result
    percentiles = pd.to_numeric(scores.presentation_percentile, errors="raise")
    if not percentiles.between(0, 100).all():
        raise ValueError("Invalid MS presentation percentiles; allele inference cannot proceed")
    meta = pd.DataFrame({"peptide": wanted, "gene_name": "candidate"})
    meta["length"] = meta.peptide.str.len()
    evidence = build_ms_evidence_stats(hits, alleles, index_presentation_scores(scores))
    result = build_panel_candidates(
        scores,
        meta,
        alleles,
        evidence,
        {"monoallelic_ms": 2.0, "sample_allele_ms": 1.0, "unrestricted_ms": 0.5},
        False,
    )
    result = result.drop(
        columns=[c for c in result.columns if isinstance(c, str) and c.startswith("_")]
    ).reset_index(drop=True)
    result.attrs.update(attrs)
    return result
