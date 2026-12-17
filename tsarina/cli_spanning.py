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

"""``tsarina panel`` CLI — CTA x HLA pMHC panel matrix.

Wraps :func:`tsarina.spanning.spanning_pmhc_set` with argparse.
"""

from __future__ import annotations

import argparse
import math
import sys
from pathlib import Path
from typing import SupportsFloat, SupportsIndex

from .cli_common import add_iedb_cedar_args, add_predictor_arg
from .cli_common import parse_lengths as _parse_lengths
from .cli_common import split_csv as _split_csv

_SUPPORTED_FORMATS = ("table", "wide", "long")
_SUPPORTED_PANELS = (
    "iedb27_ab",
    "iedb36_abc",
    "global44_abc",
    "global48_abc",
    "global51_abc_ssa",
    "global51_abc",
    "global53_abc",
    "global54_abc",
)
_DEFAULT_PANEL = "global54_abc"
_DEFAULT_LENGTHS = (8, 9, 10, 11)
_DEFAULT_CTA_RANK_BY = "tumor_prevalence_panel_score"
_DEFAULT_SELECTION_ALLOWLIST = "PRAME,CTAG1A/CTAG1B,MAGEA4"
_DEFAULT_VITAL_TISSUE_MAX_NTPM = None
_DEFAULT_CANCER_RNA_THRESHOLD = 2.0
_DEFAULT_CANCER_TYPE_PREVALENCE_FLOOR = 0.05


def _configure_parser(p: argparse.ArgumentParser) -> argparse.ArgumentParser:
    cta_group = p.add_argument_group("CTA selection and ranking")
    cta_group.add_argument(
        "--cta-count",
        type=int,
        default=25,
        help=(
            "Maximum downstream non-empty CTAs to include when --ctas is not supplied; "
            "lower-ranked candidates are scanned as needed, while --show-empty-ctas "
            "restores the top-candidate audit view (default 25)."
        ),
    )
    cta_group.add_argument(
        "--cta-rank-by",
        default=_DEFAULT_CTA_RANK_BY,
        help=(
            "Column used to rank candidates "
            f"(default '{_DEFAULT_CTA_RANK_BY}', computed from bundled HPA cancer "
            "RNA prevalence; live public-MS support/safety is recomputed from "
            "the hitlist observations index before pMHC scoring; falls back to "
            "alphabetical Symbol order if a non-MS rank column is missing or all-NaN)."
        ),
    )
    cta_group.add_argument(
        "--cancer-rna-threshold",
        type=float,
        default=_DEFAULT_CANCER_RNA_THRESHOLD,
        help=(
            "HPA cancer RNA pTPM threshold used for the default tumor prevalence "
            f"rank (default {_DEFAULT_CANCER_RNA_THRESHOLD})."
        ),
    )
    cta_group.add_argument(
        "--cancer-type-prevalence-floor",
        type=float,
        default=_DEFAULT_CANCER_TYPE_PREVALENCE_FLOOR,
        help=(
            "Minimum fraction of samples in a cancer type above --cancer-rna-threshold "
            "for that cancer type to count toward the default tumor prevalence rank "
            f"(default {_DEFAULT_CANCER_TYPE_PREVALENCE_FLOOR})."
        ),
    )
    cta_group.add_argument(
        "--ctas",
        type=_split_csv,
        default=None,
        help=(
            "Explicit gene symbols, comma-separated (e.g. "
            "'MAGEA4,PRAME,CTAG1A/CTAG1B'). Overrides --cta-count / --cta-rank-by."
        ),
    )
    cta_group.add_argument(
        "--min-restriction-confidence",
        type=_split_csv,
        default=["ANY"],
        help=(
            "Allowed restriction_confidence bins, comma-separated. "
            "Default 'ANY' uses the current OncoRef policy without a legacy HPA confidence gate."
        ),
    )
    cta_group.add_argument(
        "--restriction-levels",
        type=_split_csv,
        default=None,
        help=(
            "Restriction levels to keep, comma-separated, e.g. 'TESTIS,PLACENTAL'. "
            "Default keeps all levels."
        ),
    )
    cta_group.add_argument(
        "--selection-allowlist",
        type=_split_csv,
        default=_split_csv(_DEFAULT_SELECTION_ALLOWLIST),
        help=(
            "CTA names allowed through automatic safety/confidence gates "
            f"(default '{_DEFAULT_SELECTION_ALLOWLIST}'). Aliases such as NY-ESO-1 "
            "and MAGE-A4 are normalized."
        ),
    )
    cta_group.add_argument(
        "--no-vital-tissue-filter",
        dest="exclude_vital_tissue_expression",
        action="store_false",
        help=(
            "Disable the automatic vital-tissue expression filter. By default, panel "
            "excludes CTAs with unique public "
            "healthy-MS observations in brain/CNS/cerebellum, heart, lung, liver, or "
            "pancreas, unless allowlisted. A vital-RNA cutoff is opt-in."
        ),
    )
    cta_group.add_argument(
        "--vital-tissue-max-ntpm",
        type=float,
        default=_DEFAULT_VITAL_TISSUE_MAX_NTPM,
        help=(
            "Optional maximum RNA nTPM in vital tissues for automatic CTA selection "
            "(disabled by default)."
        ),
    )
    cta_group.add_argument(
        "--allow-non-magea4-mage-family",
        dest="exclude_non_magea4_mage_family",
        action="store_false",
        default=False,
        help=(
            "Allow automatic panel selection to include MAGE-family CTAs other than "
            "MAGE-A4 (the default under current OncoRef selection)."
        ),
    )
    cta_group.add_argument(
        "--exclude-non-magea4-mage-family",
        dest="exclude_non_magea4_mage_family",
        action="store_true",
        help="Apply the optional historical MAGE-family exclusion after current OncoRef admission.",
    )

    hla_group = p.add_argument_group("HLA panel and peptide enumeration")
    hla_group.add_argument(
        "--alleles",
        "--hla",
        dest="alleles",
        type=_split_csv,
        default=None,
        help="Explicit allele list (e.g. 'HLA-A*02:01,HLA-A*24:02'). Overrides --panel.",
    )
    hla_group.add_argument(
        "--panel",
        choices=_SUPPORTED_PANELS,
        default=_DEFAULT_PANEL,
        help=f"Named panel from tsarina.alleles (default '{_DEFAULT_PANEL}').",
    )
    hla_group.add_argument(
        "--lengths",
        type=_parse_lengths,
        default=_DEFAULT_LENGTHS,
        help="Peptide lengths to enumerate (default 8,9,10,11).",
    )
    hla_group.add_argument(
        "--ensembl-release",
        type=int,
        default=112,
        help="Ensembl release (default 112).",
    )
    hla_group.add_argument(
        "--no-require-cta-exclusive",
        dest="require_cta_exclusive",
        action="store_false",
        help="Allow CTA peptides that also appear in non-CTA proteins.",
    )

    ms_group = p.add_argument_group("MS evidence tiers and presentation scoring")
    add_predictor_arg(ms_group, context="pMHC presentation scoring")
    ms_group.add_argument(
        "--monoallelic-ms-max-percentile",
        type=float,
        default=2.0,
        help="Max percentile for mono-allelic MS-supported pMHCs. Defaults to 2.0.",
    )
    ms_group.add_argument(
        "--sample-allele-ms-max-percentile",
        type=float,
        default=1.0,
        help=(
            "Max percentile for multi-allelic MS support where the panel allele is "
            "best among the exact or donor-set candidate alleles. Defaults to 1.0."
        ),
    )
    ms_group.add_argument(
        "--unrestricted-ms-max-percentile",
        type=float,
        default=0.5,
        help="Max presentation percentile for peptide-level MS support without usable allele, default 0.5.",
    )
    ms_group.add_argument(
        "--unrestricted-ms-max-affinity-percentile",
        type=float,
        default=1.0,
        help=(
            "Max binding affinity percentile for unrestricted_ms candidates so high "
            "processing scores do not admit weak binders, default 1.0."
        ),
    )
    ms_group.add_argument(
        "--include-predicted-only",
        action="store_true",
        help="Allow prediction-only candidates as last-priority fillers.",
    )
    ms_group.add_argument(
        "--predicted-only-max-percentile",
        type=float,
        default=0.1,
        help="Max percentile for prediction-only candidates when enabled (default 0.1).",
    )
    ms_group.add_argument(
        "--peptides-per-cell",
        type=int,
        default=3,
        help=(
            "Maximum peptides to keep per CTA x HLA cell, ranked by MS source count, "
            "MS hit count, then prediction percentile (default 3)."
        ),
    )
    ms_group.add_argument(
        "--netmhcpan-affinity",
        dest="annotate_netmhcpan_affinity",
        action="store_true",
        help=(
            "Annotate every selected pMHC row with NetMHCpan BA affinity nM and "
            "affinity percentile rank. Requires the external NetMHCpan backend."
        ),
    )
    ms_group.add_argument(
        "--screen-near-self",
        dest="screen_near_self_1mm",
        action="store_true",
        help=(
            "Screen selected panel peptides for 1-aa Hamming-distance near-self matches "
            "against OncoRef's Unsafe proteome (adds near_self_1mm_count, "
            "near_self_1mm_genes, near_self_1mm_peptides in long output)."
        ),
    )
    ms_group.add_argument(
        "--max-near-self-1mm",
        dest="max_near_self_1mm_matches",
        type=int,
        default=None,
        help=(
            "Drop selected panel peptides with more than N 1-aa near-self matches in "
            "OncoRef's Unsafe proteome (e.g. 0). Implies --screen-near-self."
        ),
    )
    ms_group.add_argument(
        "--near-self-background",
        choices=("Unsafe", "Unsafe|Other"),
        default="Unsafe",
        help=(
            "OncoRef exclusion background for 1-aa near-self screening: "
            "'Unsafe' (default) or conservative 'Unsafe|Other'."
        ),
    )
    ms_group.add_argument(
        "--ms-condition-scope",
        choices=("all", "endogenous_only", "exclude_perturbed", "unperturbed_control_only"),
        default="endogenous_only",
        help=(
            "Filter panel MS observations by Hitlist 2.150.0 arm-condition and "
            "antigen-expression provenance: 'endogenous_only' by default "
            "excludes unprofiled arms and exogenous/overexpressed/minigene rows; "
            "'all' retains engineered rows; 'exclude_perturbed' drops perturbed "
            "arms; 'unperturbed_control_only' requires verified unperturbed control arms."
        ),
    )
    add_iedb_cedar_args(ms_group)

    out_group = p.add_argument_group("Grouping and output formatting")
    out_group.add_argument(
        "--no-group-identical-cta-pmhcs",
        dest="group_identical_cta_pmhcs",
        action="store_false",
        help=(
            "Do not collapse CTA targets that produce identical selected pMHC panels. "
            "By default, redundant non-empty CTA rows are grouped and lower-ranked "
            "distinct candidates are backfilled."
        ),
    )
    out_group.add_argument(
        "--no-group-identical-cta-peptide-sets",
        dest="group_identical_cta_peptide_sets",
        action="store_false",
        help=(
            "Do not collapse CTA targets that have identical enumerated peptide sets. "
            "By default, peptide-identical paralog targets are shown as a combined "
            "panel target name before final pMHC grouping."
        ),
    )
    out_group.add_argument(
        "--format",
        choices=_SUPPORTED_FORMATS,
        default="table",
        help=(
            "Output format (default 'table'). 'table' = readable terminal report; "
            "'wide' = CTA rows x allele cols with selected peptides as cell values; "
            "'long' = one row per selected peptide with evidence tier / MS provenance / "
            "percentile / score / affinity columns."
        ),
    )
    out_group.add_argument(
        "--proteoform-labels",
        choices=("symbol", "members"),
        default="symbol",
        help=(
            "How to label identical-protein CTA groups; defaults to 'symbol'. "
            "'symbol' uses oncoref's preferred name -- NY-ESO-1, XAGE1A/B, "
            "SSX2/B -- matching `tsarina personalize`. 'members' keeps the "
            "full members label, CTAG1A/CTAG1B. Both spellings stay valid "
            "--ctas / --selection-allowlist input either way."
        ),
    )
    out_group.add_argument(
        "--no-summary",
        dest="summary",
        action="store_false",
        help="Do not append the panel coverage summary.",
    )
    out_group.add_argument(
        "--show-empty-ctas",
        action="store_true",
        help=(
            "Show automatically selected CTAs that have no selected pMHCs after "
            "peptide, exclusivity, public-MS, and prediction gates. Note: passing "
            "--ctas forces this on; explicit requests are always preserved."
        ),
    )
    out_group.add_argument(
        "--progress",
        choices=("auto", "on", "off"),
        default="auto",
        help=(
            "Progress reporting: 'auto' = messages + scoring bars when stderr is a "
            "TTY (default); 'on' = force both; 'off' = silent."
        ),
    )
    out_group.add_argument(
        "--score-chunk-size",
        type=int,
        default=None,
        help=(
            "Number of HLA alleles per scoring chunk when progress bars are enabled "
            "(default all alleles at once for MHCflurry, 1 for other predictors). "
            "MHCflurry chunking is opt-in because it repeats processing-model work."
        ),
    )
    out_group.add_argument(
        "-o",
        "--output",
        default=None,
        help="Write output to this path (CSV for wide/long, text for table; default stdout).",
    )
    return p


def build_parser(sub: argparse._SubParsersAction) -> argparse.ArgumentParser:
    p = sub.add_parser(
        "panel",
        help="Build a CTA x HLA pMHC matrix for a population HLA panel",
        description=(
            "Produce a CTA x HLA pivot table where each cell is the best MS-supported "
            "peptide-HLA candidate for that CTA and allele. Defaults to up to 25 "
            "non-empty CTAs crossed with the Global-54 HLA-A/B/C panel, 8-11mers, "
            "and tier-specific presentation-percentile cutoffs: mono-allelic MS <2.0, "
            "multi-allelic deconvolved MS <1.0, unrestricted MS <0.5. Prediction-only "
            "candidates are excluded unless --include-predicted-only is supplied. "
            "CTAs with identical peptide sets or selected pMHC panels are grouped by default. "
            "The default output is a readable table plus coverage summary."
        ),
    )
    _configure_parser(p)

    return p


def handle(args: argparse.Namespace) -> None:
    from .spanning import spanning_pmhc_set

    if getattr(args, "deprecated_spanning", False):
        print(
            "Warning: `tsarina spanning` is deprecated and will be removed in tsarina 2.0; use `tsarina panel`.",
            file=sys.stderr,
        )

    min_restriction_confidence: tuple[str, ...] | None
    if any(v.upper() == "ANY" for v in args.min_restriction_confidence):
        min_restriction_confidence = None
    else:
        min_restriction_confidence = tuple(v.upper() for v in args.min_restriction_confidence)

    def _on_progress(msg: str) -> None:
        print(msg, file=sys.stderr)

    show_progress = args.progress != "off"
    if not show_progress:
        progress_bar = False
    elif args.progress == "on":
        progress_bar = True
    else:  # auto
        progress_bar = sys.stderr.isatty()

    output_format = "long" if args.format == "table" else args.format
    df = spanning_pmhc_set(
        cta_count=args.cta_count,
        cta_rank_by=args.cta_rank_by,
        ctas=args.ctas,
        cancer_rna_threshold=args.cancer_rna_threshold,
        cancer_type_prevalence_floor=args.cancer_type_prevalence_floor,
        min_restriction_confidence=min_restriction_confidence,
        restriction_levels=tuple(args.restriction_levels) if args.restriction_levels else None,
        selection_allowlist=tuple(args.selection_allowlist),
        exclude_vital_tissue_expression=args.exclude_vital_tissue_expression,
        vital_tissue_max_ntpm=args.vital_tissue_max_ntpm,
        exclude_non_magea4_mage_family=args.exclude_non_magea4_mage_family,
        alleles=tuple(args.alleles) if args.alleles else None,
        panel=args.panel,
        lengths=args.lengths,
        ensembl_release=args.ensembl_release,
        require_cta_exclusive=args.require_cta_exclusive,
        predictor=args.predictor,
        monoallelic_ms_max_percentile=args.monoallelic_ms_max_percentile,
        sample_allele_ms_max_percentile=args.sample_allele_ms_max_percentile,
        unrestricted_ms_max_percentile=args.unrestricted_ms_max_percentile,
        unrestricted_ms_max_affinity_percentile=getattr(
            args, "unrestricted_ms_max_affinity_percentile", 1.0
        ),
        include_predicted_only=args.include_predicted_only,
        predicted_only_max_percentile=args.predicted_only_max_percentile,
        peptides_per_cell=args.peptides_per_cell,
        group_identical_cta_pmhcs=args.group_identical_cta_pmhcs,
        group_identical_cta_peptide_sets=args.group_identical_cta_peptide_sets,
        annotate_netmhcpan_affinity=args.annotate_netmhcpan_affinity,
        iedb_path=args.iedb_path,
        cedar_path=args.cedar_path,
        evidence_package=getattr(args, "evidence_package", None),
        output_format=output_format,
        proteoform_labels=args.proteoform_labels,
        include_empty_ctas=True if args.ctas is not None else args.show_empty_ctas,
        on_progress=_on_progress if show_progress else None,
        progress_bar=progress_bar,
        score_chunk_size=args.score_chunk_size,
        progress_file=sys.stderr,
        screen_near_self_1mm=getattr(args, "screen_near_self_1mm", False),
        max_near_self_1mm_matches=getattr(args, "max_near_self_1mm_matches", None),
        near_self_background=getattr(args, "near_self_background", "Unsafe"),
        ms_condition_scope=getattr(args, "ms_condition_scope", "endogenous_only"),
    )

    if args.format == "table":
        text = format_panel_table(df)
        if args.summary:
            text = f"{text}\n\n{format_panel_summary(df)}"
        if args.output:
            Path(args.output).write_text(f"{text}\n")
            print(f"Wrote panel report to {args.output}", file=sys.stderr)
        else:
            print(text)
        return

    if args.output:
        df.to_csv(args.output, index=False)
        print(f"Wrote {len(df)} rows to {args.output}", file=sys.stderr)
    else:
        df.to_csv(sys.stdout, index=False)

    if args.summary:
        print(format_panel_summary(df), file=sys.stderr)


def _to_float(value: object) -> float | None:
    if not isinstance(value, (int, float, str, bytes, bytearray, SupportsFloat, SupportsIndex)):
        return None
    try:
        return float(value)
    except (TypeError, ValueError):
        return None


def _format_percent(value: object) -> str:
    number = _to_float(value)
    if number is None:
        return "n/a"
    return f"{100.0 * number:.1f}%"


# HPA-style TCGA cancer-type display name → TCGA project code. Used to keep
# the panel summary table narrow.
_TCGA_PROJECT_CODE = {
    "Bladder Urothelial Carcinoma": "BLCA",
    "Breast Invasive Carcinoma": "BRCA",
    "Cervical Squamous Cell Carcinoma and Endocervical Adenocarcinoma": "CESC",
    "Colon Adenocarcinoma": "COAD",
    "Glioblastoma Multiforme": "GBM",
    "Head and Neck Squamous Cell Carcinoma": "HNSC",
    "Kidney Chromophobe": "KICH",
    "Kidney Renal Clear Cell Carcinoma": "KIRC",
    "Kidney Renal Papillary Cell Carcinoma": "KIRP",
    "Liver Hepatocellular Carcinoma": "LIHC",
    "Lung Adenocarcinoma": "LUAD",
    "Lung Squamous Cell Carcinoma": "LUSC",
    "Ovary Serous Cystadenocarcinoma": "OV",
    "Pancreatic Adenocarcinoma": "PAAD",
    "Prostate Adenocarcinoma": "PRAD",
    "Rectum Adenocarcinoma": "READ",
    "Skin Cuteneous Melanoma": "SKCM",
    "Stomach Adenocarcinoma": "STAD",
    "Testicular Germ Cell Tumor": "TGCT",
    "Thyroid Carcinoma": "THCA",
    "Uterine Corpus Endometrial Carcinoma": "UCEC",
}


def _abbreviate_tcga_cancer_type(value: object) -> str:
    if value is None:
        return ""
    text = str(value).strip()
    if not text:
        return ""
    return _TCGA_PROJECT_CODE.get(text, text[:12])


def _format_rank_value(value: object) -> str:
    number = _to_float(value)
    if number is None:
        return "" if value is None else str(value)
    if math.isfinite(number) and number == int(number):
        return str(int(number))
    return f"{number:.2f}"


def _format_optional_float(value: object, digits: int) -> str:
    number = _to_float(value)
    if number is None or math.isnan(number):
        return ""
    return f"{number:.{digits}f}"


def _pmid_count(value: object) -> str:
    if not isinstance(value, str) or not value.strip():
        return "0"
    return str(len([part for part in value.split(";") if part.strip()]))


def _plain_table(headers: list[str], rows: list[list[str]]) -> str:
    widths = [
        max(len(str(header)), *(len(str(row[i])) for row in rows)) if rows else len(str(header))
        for i, header in enumerate(headers)
    ]
    header_line = "  ".join(str(header).ljust(widths[i]) for i, header in enumerate(headers))
    rule_line = "  ".join("-" * width for width in widths)
    body = ["  ".join(str(value).ljust(widths[i]) for i, value in enumerate(row)) for row in rows]
    return "\n".join([header_line, rule_line, *body])


def _format_ms_safety(row: object) -> str:
    hits = int(getattr(row, "ms_hit_count", 0) or 0)
    if hits <= 0:
        return "-"
    in_cancer = bool(getattr(row, "ms_in_cancer", False))
    in_healthy = bool(getattr(row, "ms_in_healthy_tissue", False))
    if in_healthy and in_cancer:
        return "cancer+healthy!"
    if in_healthy:
        return "healthy!"
    if in_cancer:
        return "cancer"
    return "unclassified"


def format_panel_table(df) -> str:
    if df.empty:
        return "No panel peptides selected."

    cta_order = {cta: i for i, cta in enumerate(df.attrs.get("cta_order", []))}
    allele_order = {allele: i for i, allele in enumerate(df.attrs.get("allele_order", []))}
    cta_rank_values = df.attrs.get("cta_rank_values", {})
    allele_frequencies = df.attrs.get("allele_frequencies", {})

    out = df.copy()
    out["_cta_order"] = out["cta"].map(cta_order).fillna(len(cta_order))
    out["_allele_order"] = out["allele"].map(allele_order).fillna(len(allele_order))
    out = out.sort_values(["_cta_order", "_allele_order", "peptide_rank_in_cell"])
    show_ms_safety = {"ms_in_cancer", "ms_in_healthy_tissue"} <= set(out.columns)
    show_netmhcpan_affinity = {"netmhcpan_affinity_nm", "netmhcpan_affinity_percentile"} <= set(
        out.columns
    ) and (
        out["netmhcpan_affinity_nm"].notna().any()
        or out["netmhcpan_affinity_percentile"].notna().any()
    )

    rows: list[list[str]] = []
    previous_cta = None
    previous_cell: tuple[str, str] | None = None
    for row in out.itertuples(index=False):
        cta = str(row.cta)
        allele = str(row.allele)
        cell = (cta, allele)
        show_cta = cta != previous_cta
        show_allele = cell != previous_cell
        table_row = [
            cta if show_cta else "",
            _format_rank_value(cta_rank_values.get(cta)) if show_cta else "",
            allele if show_allele else "",
            _format_percent(allele_frequencies.get(allele)) if show_allele else "",
            str(row.peptide),
            str(row.evidence_tier),
            str(row.ms_source_count),
            str(row.ms_hit_count),
            _pmid_count(row.ms_pmids),
            *([_format_ms_safety(row)] if show_ms_safety else []),
            _format_optional_float(row.presentation_percentile, 3),
            _format_optional_float(row.presentation_score, 3),
            _format_optional_float(row.affinity_nm, 1),
        ]
        if show_netmhcpan_affinity:
            table_row.extend(
                [
                    _format_optional_float(row.netmhcpan_affinity_percentile, 3),
                    _format_optional_float(row.netmhcpan_affinity_nm, 1),
                ]
            )
        rows.append(table_row)
        previous_cta = cta
        previous_cell = cell

    headers = [
        "CTA",
        "CTA rank",
        "HLA",
        "HLA freq",
        "Peptide",
        "Tier",
        "Sources",
        "MS hits",
        "PMIDs",
        *(["MS safety"] if show_ms_safety else []),
        "%Rank",
        "Score",
        "nM",
    ]
    if show_netmhcpan_affinity:
        headers.extend(["NetMHCpan %Rank", "NetMHCpan nM"])

    table = _plain_table(headers, rows)
    cys_notes = (
        out["ms_detectability_note"].fillna("").astype(str).str.strip()
        if "ms_detectability_note" in out.columns
        else None
    )
    if cys_notes is not None and cys_notes.ne("").any():
        n_cys = int(cys_notes.ne("").sum())
        table += (
            f"\n\nNote: {n_cys} zero-MS panel peptide(s) contain Cys (unmodified elution MS "
            "under-detects Cys oxidation/cysteinylation; see ms_detectability_note in CSV)."
        )
    safety_notes = (
        out["cta_safety_note"].fillna("").astype(str).str.strip()
        if "cta_safety_note" in out.columns
        else None
    )
    if safety_notes is not None and safety_notes.ne("").any():
        n_safety = int(safety_notes.ne("").sum())
        table += (
            f"\n\nNote: {n_safety} panel row(s) carry OncoRef CTA safety caveats "
            "(nuclear snRNA-seq, epitope-scoped clinical clearance, or >=40% 1-mm "
            "near-self overlap; see cta_safety_note in CSV)."
        )
    if "near_self_1mm_count" in out.columns:
        n_mm1 = sum(
            1
            for value in out["near_self_1mm_count"]
            if value is not None and value == value and int(value) > 0
        )
        if n_mm1 > 0:
            table += (
                f"\n\nNote: {n_mm1} panel row(s) have 1-aa near-self matches in the Unsafe "
                "proteome (see near_self_1mm_genes / near_self_1mm_peptides in CSV)."
            )
    return table


def format_panel_summary(df) -> str:
    summary = df.attrs.get("panel_summary")
    if not summary:
        return "Summary unavailable."

    lines = [
        "Summary",
        f"  HLA alleles: {summary['hla_allele_count']}",
        f"  CTAs: {summary['cta_count']}",
        f"  CTA rank: {summary.get('cta_rank_by', 'n/a')}",
        f"  Selected unique peptides: {summary['selected_peptide_count']}",
        (
            "  Filled CTA x HLA cells: "
            f"{summary['filled_cell_count']}/{summary['possible_cell_count']} "
            f"({_format_percent(summary['filled_cell_fraction'])})"
        ),
        (
            "  Mean peptides per filled cell: "
            f"{float(summary['average_peptides_per_filled_cell']):.2f}"
        ),
    ]
    if summary.get("cta_rank_by") == "tumor_prevalence_panel_score":
        lines.append(
            "  Tumor RNA prevalence rank: "
            f"pTPM >= {float(summary.get('cancer_rna_threshold', 2.0)):g}, "
            f"cancer-type floor {_format_percent(summary.get('cancer_type_prevalence_floor', 0.05))}"
        )

    tier_counts = summary.get("evidence_tier_counts", {})
    if tier_counts:
        lines.append(
            "  Evidence tiers: "
            + ", ".join(f"{tier}={count}" for tier, count in sorted(tier_counts.items()))
        )
    empty_count = int(summary.get("empty_cta_count", 0))
    if empty_count and not summary.get("include_empty_ctas", True):
        lines.append(f"  Omitted CTAs with no selected pMHCs: {empty_count}")
    grouped_member_count = int(summary.get("grouped_cta_member_count", 0))
    if grouped_member_count:
        lines.append(f"  Grouped redundant CTA members: {grouped_member_count}")
    lines.append(f"  Coverage note: {summary['coverage_note']}")

    cta_rows = [
        [
            str(row["cta"]),
            str(row["covered_hla_count"]),
            str(row["selected_peptide_count"]),
            str(row.get("monoallelic_ms_pmhc_count", 0)),
            str(row.get("sample_allele_ms_pmhc_count", 0)),
            str(row.get("unrestricted_ms_pmhc_count", 0)),
            _format_percent(row["estimated_population_coverage"]),
            _format_percent(row.get("tcga_pan_prevalence_tpm_ge_1", 0.0)),
            _format_percent(row.get("tcga_pan_prevalence_tpm_ge_5", 0.0)),
            _abbreviate_tcga_cancer_type(row.get("tcga_top_cancer_type", "")),
        ]
        for row in summary["cta_coverage"]
    ]
    lines.extend(
        [
            "",
            "Expected Population Coverage Per CTA",
            _plain_table(
                [
                    "CTA",
                    "HLA hits",
                    "Peptides",
                    "Mono MS",
                    "Sample MS",
                    "Unres MS",
                    "Est. coverage",
                    "TCGA >1 TPM",
                    "TCGA >5 TPM",
                    "TCGA top type",
                ],
                cta_rows,
            ),
        ]
    )

    hla_rows = [
        [
            str(row["allele"]),
            _format_percent(row["weighted_allele_frequency"]),
            str(row.get("frequency_source", "missing")),
            str(row["covered_cta_count"]),
            _format_percent(row["covered_cta_fraction"]),
            str(row["selected_peptide_count"]),
        ]
        for row in summary["hla_coverage"]
    ]
    lines.extend(
        [
            "",
            "CTA Coverage Per HLA",
            _plain_table(
                ["HLA", "HLA freq", "Freq source", "CTAs", "CTA frac", "Peptides"],
                hla_rows,
            ),
        ]
    )
    return "\n".join(lines)
