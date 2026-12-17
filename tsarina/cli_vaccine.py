"""Auditable CTA vaccine construction CLI, aligned with Vaxrank naming."""

from __future__ import annotations

import json
import sys
from argparse import ArgumentTypeError
from dataclasses import replace
from pathlib import Path

from .alleles import panel_names
from .vaccine_species import resolve_vaccine_species


def _species_argument(value):
    try:
        return resolve_vaccine_species(value)
    except (ValueError, ImportError) as error:
        raise ArgumentTypeError(str(error)) from error


def build_parser(sub):
    p = sub.add_parser(
        "vaccine", help="Design a CTA vaccine antigen from human or frozen canine evidence"
    )
    p.add_argument("-o", "--output-dir", required=True)

    species_group = p.add_argument_group("Species and input sources")
    species_group.add_argument(
        "--species",
        type=_species_argument,
        default="human",
        metavar="SPECIES",
        help="Human or domestic dog; PyEnsembl common/scientific names accepted (e.g. dog, 'Canis lupus familiaris'). The canine policy label is retained.",
    )
    species_group.add_argument(
        "--input-bundle", type=Path, help="Versioned frozen canine evidence JSON (canine only)"
    )
    species_group.add_argument(
        "--canine-cohort",
        help="Named untreated primary-tumor cohort in the canine bundle (canine only)",
    )
    species_group.add_argument(
        "--allow-exploratory-dla",
        action="store_true",
        help="Permit sequence-extrapolated DLA affinity evidence; final assessment remains unassessed (canine only)",
    )
    species_group.add_argument(
        "--cta-definition",
        choices=["current", "strict", "loose", "both"],
        default=None,
        help="Human default: current OncoRef selection. strict/loose/both are historical HPA views (human only).",
    )
    species_group.add_argument(
        "--cancer-cohorts",
        type=Path,
        help="JSON mapping mortality categories to disjoint cohort lists (human only)",
    )
    species_group.add_argument("--ensembl-release", type=int, default=112)
    species_group.add_argument(
        "--auto-fetch", action="store_true", help="Allow OncoRef expression downloads (human only)"
    )

    selection_group = p.add_argument_group("Target and HLA panel selection")
    selection_group.add_argument("-k", "--top-k", type=int, default=10)
    selection_group.add_argument(
        "--selection-mode",
        choices=["ranked", "supported", "budget"],
        default="ranked",
        help="Ranked counts candidates; supported requires k contributors; budget ignores k and fills a length cap by marginal gain",
    )
    selection_group.add_argument(
        "--exclude-gene-pattern",
        action="append",
        default=[],
        help="Repeatable gene-symbol glob, e.g. 'MAGE*'; does not alter CTA membership",
    )
    selection_group.add_argument(
        "--allow-gene",
        action="append",
        default=[],
        help="Exact gene-symbol exception to exclusion patterns, e.g. MAGEA4",
    )
    selection_group.add_argument("--panel", choices=[*panel_names(), "bundle"], default=None)
    selection_group.add_argument(
        "--alleles",
        "--hla",
        help="Comma-separated exact HLA-A/B/C or canine DLA-I alleles; overrides panel",
    )
    selection_group.add_argument(
        "--allocation-objective",
        choices=["global_union", "target_specific", "evidence_tradeoff"],
        default="global_union",
        help="Budget-mode allocation objective (default: global_union)",
    )
    selection_group.add_argument(
        "--min-mortality-gain-pp",
        type=float,
        default=0.0,
        help="Minimum mortality-expression gain in percentage points for evidence_tradeoff mode",
    )

    ms_group = p.add_argument_group("MS evidence and normal-tissue safety")
    ms_group.add_argument(
        "--ms-support-mode",
        choices=["presentation", "sample-affinity"],
        default=None,
        help="Presentation tier cutoffs, or affinity to any typed sample allele",
    )
    ms_group.add_argument("--ms-affinity-nm", type=float, default=1000)
    ms_group.add_argument(
        "--normal-ms-policy",
        choices=["audit", "exclude"],
        default=None,
        help="Audit normal MS overlaps, or subtract 8-mers from healthy primary MS outside the CTA tissue scope",
    )
    ms_group.add_argument(
        "--normal-ms-atlas-dir",
        type=Path,
        help="Primary Atlas peptides/donors/sample_hits TSV(.gz) snapshot",
    )
    ms_group.add_argument(
        "--normal-ms-min-donors",
        type=int,
        default=1,
        help="Distinct verified nonmalignant donors for sequence exclusion",
    )
    ms_group.add_argument(
        "--allow-untyped-ms",
        action="store_true",
        help="In sample-affinity mode, permit untyped MS with predicted panel binding",
    )
    ms_group.add_argument(
        "--ms-condition-scope",
        choices=["all", "endogenous_only", "exclude_perturbed", "unperturbed_control_only"],
        default="endogenous_only",
        help=(
            "MS arm-condition and antigen-expression gate: endogenous_only by default "
            "excludes unprofiled arms and exogenous/overexpressed/minigene observations"
        ),
    )

    construct_group = p.add_argument_group("Construct and junction optimization")
    construct_group.add_argument("--min-padding", type=int, default=0)
    construct_group.add_argument("--max-padding", type=int, default=10)
    construct_group.add_argument(
        "--padding-step", type=int, default=5, help="Search step; maximum is always included"
    )
    construct_group.add_argument("--lengths", default="8,9,10,11", help="Class-I ligand lengths")
    construct_group.add_argument(
        "--predictor", choices=["mhcflurry", "netmhcpan", "netmhcpan_el", "frozen"], default=None
    )
    construct_group.add_argument("--junction-affinity-nm", type=float, default=1000)
    construct_group.add_argument(
        "--linkers",
        default="AAY",
        help="Comma-separated candidates; direct joins always considered",
    )
    construct_group.add_argument("--beam-width", type=int, default=4)
    construct_group.add_argument("--optimization-rounds", type=int, default=3)
    construct_group.add_argument("--require-clean-junctions", action="store_true")
    construct_group.add_argument(
        "--panel-backfill-budget",
        type=int,
        default=12,
        help="Max supported K-target panels to test when --require-clean-junctions is set",
    )
    construct_group.add_argument(
        "--resume-from",
        type=Path,
        default=None,
        help="Resume junction search from a verified JSON checkpoint",
    )
    construct_group.add_argument(
        "--save-checkpoint",
        type=Path,
        default=None,
        help="Write resumable junction-search checkpoint JSON after optimization",
    )

    encoding_group = p.add_argument_group("Sequence encoding and length limits")
    encoding_group.add_argument("--vaccine-type", choices=["dna", "rna", "mrna"], default="rna")
    encoding_group.add_argument("--include-utrs", action="store_true")
    encoding_group.add_argument(
        "--utr-5p", default="HBB", help="Vaxrank name, custom nucleotide sequence, or none"
    )
    encoding_group.add_argument("--utr-3p", default="HBB_FI")
    encoding_group.add_argument("--poly-a-length", type=int, default=0)
    encoding_group.add_argument("--max-length-aa", "--max-construct-length-aa", type=int)
    encoding_group.add_argument(
        "--max-length-nt",
        "--max-construct-length-nt",
        type=int,
        help="Total nt including UTRs, stop and polyA",
    )
    encoding_group.add_argument(
        "--codon-species",
        help="Coding table: human defaults to h_sapiens; canine defaults to generic (unoptimized)",
    )
    return p


def handle(args):
    from .vaccine import design_vaccine
    from .vaccine_construct import VaccineConfig

    try:
        canine = args.species == "canine"
        if canine != bool(args.input_bundle):
            raise ValueError("--species canine and --input-bundle must be specified together")
        if canine and args.cta_definition == "both":
            raise ValueError("Canine strict/loose runs require separate frozen policy bundles")
        if canine and args.panel not in {None, "bundle"}:
            raise ValueError("Human named HLA panels cannot be used for canine design")
        if canine and args.predictor not in {None, "frozen"}:
            raise ValueError("Canine CLI requires frozen affinity predictions")
        if not canine and args.predictor == "frozen":
            raise ValueError("Frozen affinity input is a canine policy option")
        if not canine and (
            args.canine_cohort or args.allow_exploratory_dla or args.panel == "bundle"
        ):
            raise ValueError("Canine cohort/policy options require --species canine")
        config = VaccineConfig(
            species=args.species,
            canine_cohort=args.canine_cohort,
            allow_exploratory_dla=args.allow_exploratory_dla,
            top_k=args.top_k,
            selection_mode=args.selection_mode,
            exclude_gene_patterns=tuple(args.exclude_gene_pattern),
            allow_genes=tuple(args.allow_gene),
            ms_support_mode=(
                args.ms_support_mode or ("sample-affinity" if canine else "presentation")
            ).replace("-", "_"),
            ms_affinity_nm=args.ms_affinity_nm,
            allow_untyped_ms=args.allow_untyped_ms,
            ms_condition_scope=getattr(args, "ms_condition_scope", "endogenous_only"),
            normal_ms_policy=args.normal_ms_policy or ("exclude" if canine else "audit"),
            normal_ms_atlas_dir=str(args.normal_ms_atlas_dir) if args.normal_ms_atlas_dir else None,
            normal_ms_min_donors=args.normal_ms_min_donors,
            definition="strict" if args.cta_definition == "both" else args.cta_definition,
            panel=args.panel or ("bundle" if canine else "global54_abc"),
            alleles=tuple(a.strip() for a in args.alleles.split(",")) if args.alleles else None,
            ensembl_release=args.ensembl_release,
            min_padding=args.min_padding,
            max_padding=args.max_padding,
            padding_step=args.padding_step,
            lengths=tuple(map(int, args.lengths.split(","))),
            predictor=args.predictor or ("frozen" if canine else "mhcflurry"),
            junction_affinity_nm=args.junction_affinity_nm,
            linkers=tuple(dict.fromkeys(["", *args.linkers.split(",")])),
            beam_width=args.beam_width,
            optimization_rounds=args.optimization_rounds,
            require_clean_junctions=args.require_clean_junctions,
            panel_backfill_budget=args.panel_backfill_budget,
            allocation_objective=args.allocation_objective,
            min_mortality_gain_pp=args.min_mortality_gain_pp,
            vaccine_type="rna" if args.vaccine_type == "mrna" else args.vaccine_type,
            include_utrs=args.include_utrs,
            utr_5p=args.utr_5p,
            utr_3p=args.utr_3p,
            poly_a_length=args.poly_a_length,
            max_length_aa=args.max_length_aa,
            max_length_nt=args.max_length_nt,
            codon_species=args.codon_species or ("generic" if canine else "h_sapiens"),
        )
        config.validate()
        cohorts = json.loads(args.cancer_cohorts.read_text()) if args.cancer_cohorts else None
        inputs = None
        if canine:
            from .canine_inputs import load_canine_vaccine_inputs

            inputs = load_canine_vaccine_inputs(args.input_bundle)
        definitions = ["strict", "loose"] if args.cta_definition == "both" else [config.definition]
        failed = False
        reports = {}
        for definition in definitions:
            run_label = (
                f"canine/{config.canine_cohort}"
                if canine and config.canine_cohort
                else "canine"
                if canine
                else definition
            )
            out = (
                Path(args.output_dir) / definition
                if len(definitions) > 1 and definition is not None
                else Path(args.output_dir)
            )
            try:
                result = design_vaccine(
                    replace(config, definition=definition),
                    inputs=inputs,
                    cohorts=cohorts,
                    auto_fetch=args.auto_fetch,
                    output_dir=out,
                    on_progress=lambda message: print(message, file=sys.stderr),
                    checkpoint_in=getattr(args, "resume_from", None),
                    checkpoint_out=getattr(args, "save_checkpoint", None),
                )
            except (ValueError, KeyError, ImportError, FileNotFoundError) as error:
                failed = True
                print(f"{run_label} vaccine design failed: {error}", file=sys.stderr)
                continue
            design = result["design"]
            reports[definition] = out
            if canine and result["status"] in {
                "insufficient_supported_targets",
                "rejected_background_overlap",
            }:
                failed = True
            if design:
                status = f"; status: {result['status']}" if canine else ""
                print(
                    f"{run_label}: {design['length_aa']} aa, {design['length_nt']} nt{status}; audit: {out / 'report.md'}"
                )
            else:
                print(f"{run_label}: {result['status']}; evidence: {out / 'report.md'}")
        if len(reports) > 1:
            from .vaccine_website import render_saved_reports

            render_saved_reports(reports, Path(args.output_dir) / "website")
        if failed:
            sys.exit(1)
    except (ValueError, KeyError, ImportError, FileNotFoundError) as error:
        print(f"Vaccine design failed: {error}", file=sys.stderr)
        sys.exit(1)


def build_report_parser(sub):
    p = sub.add_parser(
        "vaccine-report", help="Render a friendly website from verified saved vaccine reports"
    )
    p.add_argument(
        "--report",
        action="append",
        required=True,
        metavar="NAME=PATH",
        help="Repeat for comparisons, e.g. strict=results/strict loose=results/loose",
    )
    p.add_argument("-o", "--output-dir", required=True)
    p.add_argument(
        "--analysis-date",
        help="Explicit ISO analysis date for reproducible presentation (human reports only; canine reports retain frozen source versions)",
    )
    return p


def handle_report(args):
    from .vaccine_website import render_saved_reports

    try:
        reports = {}
        for value in args.report:
            name, path = value.split("=", 1)
            if name in reports:
                raise ValueError(f"Duplicate report name: {name}")
            reports[name] = Path(path)
        index = render_saved_reports(reports, args.output_dir, analysis_date=args.analysis_date)
        print(f"Website: {index}")
    except (ValueError, KeyError, FileNotFoundError) as error:
        print(f"Vaccine report failed: {error}", file=sys.stderr)
        sys.exit(1)
