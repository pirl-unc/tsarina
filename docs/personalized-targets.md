# Personalized target selection

The personalized workflow ranks shared peptide-MHC targets for one patient. It
uses the patient's HLA type and tumor findings to choose candidates, removes
known healthy-tissue risks by default, and returns explicit evidence tiers.

Use this workflow when HLA typing is available and at least one of the
following is known:

- tumor CTA expression in TPM;
- a supported recurrent hotspot mutation; or
- the presence of a supported oncogenic virus.

This is target prioritization from curated shared antigens. It is not
whole-exome discovery of private neoantigens.

## Inputs

| Input | Required | Format | Effect |
|---|---|---|---|
| MHC class I alleles | Yes | Allele names such as `HLA-A*02:01` (`H-2-Kb` for `--species mouse`, `DLA-88*508:01` for `--species dog`) | Defines the presentation-scoring space |
| CTA expression | No | Gene symbol → tumor RNA TPM | Retains expressed current-policy CTAs (evaluated human, mouse, or dog) |
| Patient sex (`--sex`) | No | `female` or `male` (+ `--sex-eligibility all_adult\|sex_organ_only`) | Filters CTAs and admits sex-safe reproductive antigens (RNA + sex-aware MS safety) |
| Host context (`--pregnant`, `--lactating`, `--protect-tissue`, `--allow-tissue`, `--absent-tissue`, `--allow-incomplete-scope`) | No | Composable OncoRef `HostContext` flags across human, mouse, and dog | Protects specified reproductive/peripartum compartments (e.g. excludes `LALBA`/`CSN2`/`BTN1A1` under `--lactating`; `--allow-incomplete-scope` opts in when developmental compartments lack full atlas coverage) |
| 1-aa near-self screen (`--screen-near-self`, `--max-near-self-1mm`) | No | Opt-in 1-aa Hamming screen against OncoRef `Unsafe` (`Unsafe\|Other`) | Annotates/gates peptides within 1 aa of normal-tissue proteins |
| Mutations | No | Supported labels such as `KRAS G12D` | Adds host-exclusive mutation-spanning shared neoantigens |
| Fusions (`--fusion` / `--fusions`) | No | Inline `LABEL:NTERM\|CTERM` or CSV/TSV/JSON breakpoints | Adds host-exclusive junction-spanning fusion neoantigens |
| Viruses | No | Keys such as `hpv16` or `ebv` | Adds host-exclusive peptides from the corresponding viral proteome |
| IEDB/CEDAR data | Recommended | Fetched or registered dataset / `EvidenceStore` package (+ optional `--ms-condition-scope`) | Adds public cancer, somatic, sex-reproductive, and arm-condition MS evidence |

On the command line, `--hla` and `--cta` accept comma- and/or space-separated
entries, quoted or not (`--hla HLA-A*02:01 HLA-B*07:02` works as well as
`--hla 'HLA-A*02:01,HLA-B*07:02'`). An allele's `*` is optional —
`HLA-A0201` and `A0201` both resolve to `HLA-A*02:01` — which means `--hla`
never strictly needs quoting (`*` is a shell glob character).

A `--cta` entry's `=TPM` half is optional too: `--cta MAGEA4` (no TPM) means
"include this gene regardless of `--min-cta-tpm`" rather than "assume zero
expression." Mix bare and `GENE=TPM` entries freely.

At least one target source—CTA expression, mutations, or viruses—must produce
candidates for the result to be non-empty.

## Quick start

### Command line

```bash
tsarina personalize \
  --hla 'HLA-A*02:01,HLA-A*24:02,HLA-B*07:02,HLA-B*44:02' \
  --cta 'MAGEA4=142.5,PRAME=87.3,CTAG1B=215.0' \
  --mutations 'KRAS G12D,TP53 R175H' \
  --viruses hpv16 \
  --output patient-targets.csv
```

IEDB and CEDAR paths resolve from the data registry by default. For a dry run
without public MS evidence, pass `--skip-ms-evidence`.

### Python

```python
from tsarina import personalized_targets

targets = personalized_targets(
    hla_alleles=[
        "HLA-A*02:01",
        "HLA-A*24:02",
        "HLA-B*07:02",
        "HLA-B*44:02",
    ],
    cta_expression={
        "MAGEA4": 142.5,
        "PRAME": 87.3,
        "CTAG1B": 215.0,
    },
    mutations=["KRAS G12D", "TP53 R175H"],
    viruses=["hpv16"],
)
```

## Selection stages

The default selection applies these stages in order:

1. **Choose tumor-relevant sources.** CTAs use current OncoRef admission and at least 2.0 TPM when a measurement
   is supplied. Historical restriction-confidence filtering is optional. Mutations and viruses
   must match supported identifiers.
2. **Enumerate source peptides.** The default lengths are 8, 9, 10, and 11
   amino acids.
3. **Enforce source specificity.** CTA peptides must not occur in a non-CTA
   human protein. Viral peptides must not occur anywhere in the human proteome.
   Mutation peptides must span the altered residue, differ from wild type,
   and be absent from all reference-human coding proteins, including other
   genes, coding isoforms, and germline IG/TR segments. A mutation in one gene
   can otherwise recreate a normal sequence from another gene (for example,
   BRAF V600K can produce the PLK1 sequence `KIGDFGLATK`).
4. **Attach public MS evidence.** Registered IEDB/CEDAR observations are
   aggregated by peptide.
5. **Apply the healthy-tissue gate.** Peptides observed on healthy,
   non-reproductive tissue are removed by default.
6. **Score HLA presentation.** Each peptide is scored against all supplied
   alleles; the best allele and its score are retained.
7. **Assign tiers and sort.** Results are ordered deterministically by tier, MS
   support, presentation percentile, peptide, and best allele.

See [Data and evidence](data-and-evidence.md) for the exact observation
classification used by the MS and healthy-tissue stages.

For raw sequence audits, `mutant_peptides(require_human_exclusive=False)`
retains reference-human matches. The patient and unified target workflows
always use the screened default. This reference-sequence screen does not
prove tumor presentation or clinical safety and does not cover individual
germline variants or rearranged V(D)J junctions.

## Evidence tiers

Lower presentation percentiles are better. The default MHCflurry-calibrated
tiers are:

| Tier | Label | Requirements |
|---:|---|---|
| 1 | `STRONG` | Percentile ≤ 0.25 and either cancer MS evidence or a viral/mutant source |
| 2 | `MODERATE` | Percentile ≤ 0.50 and either any MS evidence or a viral/mutant source |
| 3 | `CANDIDATE` | Percentile ≤ 1.0 |
| 4 | `WEAK` | Does not meet the above, including unscored rows |

Tier 4 is excluded by default. Use `--keep-weak-tier` or
`drop_weak_tier=False` for diagnostics. The `tier_reason` column records which
condition established each tier.

## Output schema

The result is one row per source peptide, annotated with its best patient HLA
allele.

| Column | Meaning |
|---|---|
| `peptide`, `length` | Peptide sequence and length |
| `category` | `cta`, `cta_flagged`, `viral`, or `mutant` |
| `source` | CTA symbol, virus name, or mutation label |
| `source_detail` | Ensembl gene ID, viral protein accession, or mutation string |
| `source_tpm` | Patient tumor RNA expression for CTA rows |
| `flag_reason` | Why OncoRef does not admit this gene to the current CTA set, for `cta_flagged` rows only |
| `unsafe_near_self_1mm_pct` | Percentage of exact-unique 9-mers within 1 aa of OncoRef's `Unsafe` proteome (CTA rows) |
| `clinical_cleared_epitope` | `True` when the peptide matches an OncoRef clinically cleared epitope (e.g. `CTAG2` `SLLMWITQC`, `MAGEA4` `GVYDGREHTV`, `PRAME` `SLLQHLIGL`) |
| `cta_safety_note` | Concise OncoRef CTA caveat (`nuclear_rna_caution`, unverified epitope outside epitope-scoped clearance, sensory/CNS micro-niche caution such as `DBX1`/`ADAD1`/canine `TECTA`, pediatric developmental-window caution such as `AMELX`/canine `LIN28A`, or `>=40%` 1-mm near-self overlap) |
| `near_self_1mm_count`, `near_self_1mm_genes`, `near_self_1mm_peptides` | Optional per-peptide AA21-aware 1-aa Hamming near-self matches when `--screen-near-self` or `--max-near-self-1mm` is enabled |
| `ms_hit_count` | Number of aggregated public MS observations |
| `ms_alleles`, `ms_allele_count` | Observed HLA restrictions and their count |
| `ms_in_cancer` | Whether public cancer MS evidence exists |
| `ms_in_healthy_tissue` | Whether disallowed healthy-tissue MS evidence exists |
| `n_endogenous_observations`, `n_engineered_antigen_observations`, `n_unperturbed_control_observations`, `n_perturbed_arm_observations` | Observation counts split by antigen-expression mode and Hitlist arm-perturbation / unperturbed-control status |
| `ms_intervention_types`, `has_perturbed_arm_evidence`, `has_only_perturbed_or_engineered_ms`, `ms_in_activated_apc`, `ms_in_adjacent_to_tumor` | Arm-level perturbation provenance and activated-APC / tumor-adjacent source flags |
| `best_allele` | Supplied patient allele with the best predicted presentation |
| `presentation_percentile` | Best presentation percentile; lower is better |
| `presentation_score` | Presentation score from the selected predictor |
| `affinity_nm` | Predicted binding affinity in nM |
| `tier`, `tier_label`, `tier_reason` | Prioritization result and provenance |

## Supported shared targets

### Cancer-testis antigens

CTA definitions come directly from
[oncoref](https://github.com/pirl-unc/oncoref). Tsarina does not maintain a
second CTA list. The patient workflow starts from the current OncoRef selection,
then applies expression, optional restriction-confidence, peptide-exclusivity, and
downstream evidence gates.

This gene-based workflow does not comprehensively cover HERV-K (HML-2)
Env/Rec/Np9 antigens. Neither `--cta` nor the supported `--virus` inputs ingest
HERV locus-expression results; see the
[endogenous-retrovirus coverage limits](curation.md#coverage-limits-endogenous-retrovirus-antigens).

Under OncoRef >=1.52.0, `CTAG2` (LAGE-1) is admitted as a current `CTA`
(`core`) via epitope-scoped clinical organ clearance (`SLLMWITQC` on LAGE-1a
`ENST00000369585`, while LAGE-1b `ENST00000247306` remains flagged in
`selection_clinical_unverified_isoforms`). Tsarina's `gene_peptides()` prefers
OncoRef's representative / clinically cleared transcript when present in the
requested Ensembl release so `CTAG2` enumerates LAGE-1a (`SLLMWITQC`).

For an explicitly requested gene outside the current set (such as `MAGEA3` or
`GAGE10`), the existing historical clinical-target compatibility path remains
available. Such a gene appears with `category="cta_flagged"` and the current
decision rationale in `flag_reason`. Its peptides are generated directly from
sequence without the CTA peptide-overlap screen; the flag states this
limitation. A current CTA rejected by an optional confidence filter cannot
re-enter through this path.

The optional mTEC filter and minimum measured tumor TPM apply to both current
and flagged targets. Missing tumor TPM means no measurement was supplied;
missing mTEC evidence does not pass a requested mTEC filter. Selection
warnings distinguish `Unsafe`, `Other`, unassigned and unknown identities,
using the current decision reasons rather than historical expression floors.
A selected gene can still produce no final rows after downstream filtering.

Clinical evidence must remain target-specific: NY-ESO-1-directed TCR trials
are described by [Robbins et al.](https://pubmed.ncbi.nlm.nih.gov/21282551/).
[Afamitresgene autoleucel (Tecelra)](https://www.fda.gov/vaccines-blood-biologics/cellular-gene-therapy-products/tecelra)
targets MAGE-A4. Its approval is not evidence for CTAG2 safety.

#### Identical-protein groups

CTAs that translate to a byte-identical protein are reported as one group
by default, under oncoref's preferred symbol for it: CTAG1A + CTAG1B is
reported as `NY-ESO-1`, XAGE1A + XAGE1B as `XAGE1A/B`, SSX2 + SSX2B as
`SSX2/B`, and the SSX4, MAGEA2, MAGEA9, CT45A, CT47A and GAGE12 families
the same way. Both halves come from oncoref: current selected entity identities for
membership (the registry the panel workflow uses) and `proteoform_symbol`
for the name, which is a curated alias where one exists and the
prefix-contracted members otherwise. Neither is restated in tsarina.

This matters in both directions. Naming one member (`--cta CTAG1B=215`)
still reports `CTAG1A/CTAG1B`, because the peptides are not unique to the
member you named. Naming both collapses them to a single row instead of
double-counting one finding: the group keeps the highest TPM any member
reported (identical proteins, so an RNA quantifier splits reads between
the loci more or less arbitrarily, and summing would inflate one real
signal) and the union of their Ensembl gene IDs in `source_detail`.

Pass `--no-proteoform-rollup` for one row per gene symbol.

See [CTA ownership and downstream evidence](curation.md) for the definition
boundary.

### Oncogenic viruses

| Virus | Associated cancers | Representative oncoproteins |
|---|---|---|
| HPV-16, HPV-18 | Cervical, oropharyngeal, anal | E6, E7 |
| EBV/HHV-4 | Burkitt lymphoma, nasopharyngeal carcinoma, Hodgkin lymphoma | LMP1, EBNA1, LMP2A |
| HTLV-1 | Adult T-cell leukemia/lymphoma | Tax, HBZ |
| HBV | Hepatocellular carcinoma | HBx |
| HCV | Hepatocellular carcinoma, B-cell lymphoma | Core, NS3, NS5A |
| KSHV/HHV-8 | Kaposi sarcoma, primary effusion lymphoma | vFLIP, vCyclin, LANA |
| MCPyV | Merkel cell carcinoma | Large T, small T |
| HIV-1 | Kaposi sarcoma, non-Hodgkin lymphoma | Tat, Nef |

The clinical helper uses human-exclusive viral peptides. For exploratory use,
`cancer_specific_viral_peptides()` permits CTA overlaps while excluding
non-CTA human overlaps.

### Recurrent mutations

| Gene | Supported hotspots | Common contexts |
|---|---|---|
| KRAS | G12C, G12D, G12V, G12R, G13D | Pancreatic, colorectal, NSCLC |
| BRAF | V600E, V600K | Melanoma, colorectal, thyroid |
| TP53 | R175H, R248W, R273H, G245S, R249S | Pan-cancer |
| PIK3CA | H1047R, E545K | Breast, endometrial |
| IDH1 | R132H | Glioma, AML |
| NRAS | Q61R, Q61K | Melanoma |
| EGFR | L858R, T790M | NSCLC |

Use `HOTSPOT_MUTATIONS` for the executable list rather than parsing this table.

## Advanced controls

- Change CTA inclusion with `--min-cta-tpm` and
  `--min-restriction-confidence`.
- Add an mTEC expression gate with `--mtec-matrix-path` and
  `--mtec-max-tpm`.
- Change peptide lengths with `--lengths`.
- Select another supported predictor with `--predictor`. Tier thresholds are
  calibrated to MHCflurry, so interpret other predictors cautiously.
- Filter public MS observations by Hitlist arm-condition and antigen-expression
  provenance with `--ms-condition-scope {all,endogenous_only,exclude_perturbed,unperturbed_control_only}`
  (default `all`, recording the chosen scope in `df.attrs["ms_condition_scope"]`;
  explicitly unprofiled arms are always excluded).
- Retain healthy-tissue observations only for investigation with
  `--no-enforce-tumor-specificity`.
- Relax viral human exclusivity only for investigation with
  `--no-require-human-exclusive-viral`.
- Disable presentation scoring with `--no-score`.
- Choose output shape with `--format {table,csv,tsv}`. When omitted it is
  inferred: from `--output`'s extension (`.csv`, `.tsv`/`.tab`, `.txt`),
  else CSV for any other `--output` path, else a compact fixed-width
  table when printing to the terminal.
- Report one row per gene symbol instead of per identical-protein group
  with `--no-proteoform-rollup` (see below).
- Suppress the stage-progress messages personalize prints to stderr by
  default (peptide generation, MS evidence lookup, presentation scoring)
  with `--quiet`.

Run `tsarina personalize --help` for the complete current option list.
