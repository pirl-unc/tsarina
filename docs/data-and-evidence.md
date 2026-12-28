# Data and evidence

Tsarina combines curated target definitions, IEDB/CEDAR peptide observations
and HLA presentation predictions. Definitions establish the candidate source;
observations provide cancer, healthy-tissue and HLA-restriction evidence;
predictions compare candidate peptide–allele pairs.

MS and prediction evidence can select, rank or exclude a candidate. Canonical
CTA membership comes from OncoRef.

## Evidence model

### Target definitions

| Target category | Definition authority | Patient or panel context |
|---|---|---|
| CTA | Current OncoRef decisions and member identities; historical HPA annotations | Tumor expression or population cancer prevalence |
| Viral | Tsarina's supported oncogenic-virus proteomes | Tumor viral status |
| Mutant | Tsarina's recurrent hotspot registry | Matching tumor mutation |

HERV-K (HML-2) locus/family antigens are outside the gene-based CTA panel's
comprehensive coverage. Tsarina has no locus-expression adapter; absence from
the CTA results does not rule out an ERV antigen. See the
[coverage limits and separate evidence-source requirements](curation.md#coverage-limits-endogenous-retrovirus-antigens).

### Public observations

IEDB and CEDAR ligand exports contribute observed peptides, sample context,
reported HLA restrictions, donor allele sets, tissues, diseases, cell-line
status, publications, and other provenance. Tsarina uses hitlist to normalize
and index these records.

### Prediction

Presentation predictors score candidate peptides against patient alleles or a
population panel. Prediction is used both to rank candidates and, under
stricter thresholds, to assign an allele to peptide-level MS evidence that
lacks a usable exact restriction.

## Observation classification

Each IEDB/CEDAR MS observation is classified by biological source in Hitlist
before aggregation:

| Flag | Source criteria | Interpretation |
|---|---|---|
| `src_cancer` | Process type is occurrence of cancer | Peptide observed in a tumor context |
| `src_healthy_tissue` | Direct ex vivo healthy non-reproductive, non-thymic somatic tissue | Primary off-tumor safety signal |
| `src_healthy_reproductive` | Healthy core reproductive / fetal-placental tissue (`testis`, `placenta`, `embryo`, `epididymis`) | Expected CTA reproductive context |
| `src_healthy_reproductive_female` | Healthy female reproductive tract / mammary tissue (`ovary`, `uterus`, `endometrium`, `cervix`, `fallopian tube`, `vagina`, `breast`) | Same-sex normal organ risk for female `all_adult` dosing; opposite-sex in male patients |
| `src_healthy_reproductive_male` | Healthy male accessory reproductive tissue (`prostate`, `seminal vesicle`) | Same-sex normal organ risk for male `all_adult` dosing; opposite-sex in female patients |
| `src_healthy_thymus` | Source tissue is healthy thymus | Tracked separately because of AIRE-mediated expression |
| `src_cell_line` | Culture condition is cell line or clone | In-vitro evidence rather than direct tissue |
| `src_ebv_lcl` | EBV-transformed B lymphoblastoid cell line | Special-case transformed-cell evidence |
| `src_ex_vivo` | Culture condition is direct ex vivo | Highest-confidence direct-tissue context |

The flags are not mutually exclusive across modalities (e.g., an observation can
be `src_cancer` and `src_ex_vivo`).

### Cysteine MS-detectability caveats

Standard unmodified HLA-I elution MS systematically under-detects
cysteine-containing peptides — particularly ligands ending in a C-terminal
cysteine such as the clinically validated `HLA-A*02:01` NY-ESO-1 epitope
`SLLMWITQC`, which readily undergoes oxidation, cysteinylation, or disulfide
formation during sample preparation. `annotate_ms_detectability()` (wired into
`personalized_targets()` and `spanning_pmhc_set(output_format="long")`)
populates `ms_detectability_note` on zero-MS cysteine peptides and appends a
table footnote without changing presentation scores or tiers.

## Positive and negative evidence

Tsarina applies the same source classification to evidence supporting a target
and evidence warning against it:

- A **positive cancer peptide** has `src_cancer` evidence and is exclusive to
  the applicable CTA, viral, or mutation source rules.
- A **negative safety peptide** has healthy, direct-ex-vivo evidence from
  non-reproductive, non-thymic tissue.

The second category is an on-target, off-tumor warning. Personalized selection
removes such peptides by default. Panel selection applies source- and
peptide-level safety gates while retaining provenance for audit.

Reproductive-tissue and thymus observations are not silently relabeled as
healthy somatic risk. Cell-line and EBV-LCL observations remain distinguishable
from direct-ex-vivo evidence.

## MS arm conditions and antigen-expression provenance

Hitlist `>=2.150.0` provides curated study-arm perturbation, comparator-control,
profiling, and antigen-expression metadata (`hitlist.perturbation_schema`), and
Hitlist `>=2.155.0` materializes observation-level arm linkage
(`OBSERVATION_ARM_LINKAGE_COLUMNS`) directly in `attribute_peptides()`.
Tsarina exposes this provenance through `enrich_ms_conditions()`,
`filter_ms_conditions()`, and `--ms-condition-scope` across `tsarina hits`,
`tsarina personalize`, `tsarina panel`, and `tsarina vaccine`.

| Scope (`VALID_CONDITION_SCOPES`) | Retains | Workflow defaults |
|---|---|---|
| `all` | All profiled observations, attaching full condition provenance | `tsarina hits`, `tsarina personalize` (`personalized_targets`) |
| `endogenous_only` | Excludes explicitly unprofiled arms and engineered antigen sources (`exogenous_pulsed`, `overexpressed_transgene`, `minigene`) | `tsarina panel` (`spanning_pmhc_set`), `tsarina vaccine` (`design_vaccine`) |
| `exclude_perturbed` | Also excludes observations linked to active or mixed perturbation arms (`cytokine`, `small_molecule_drug`, `infection`, `knockout`, `knockdown`, `transfection`, `overexpression`, `stimulation`, `maturation`, `rescue`, `antigen_exposure`, `mixed`) | Opt-in across workflows |
| `unperturbed_control_only` | Retains only affirmative baseline unperturbed control arms (`intervention_type == "unperturbed_control"`, `is_control_arm == True`, non-engineered, profiled) | Opt-in across workflows |

Condition handling enforces four invariants:

- **Unprofiled arms are never credited as MS evidence.** Rows resolving to
  `profiled == "false"` are excluded across all scopes, while missing profiling
  status (`""`) stays distinct from `"false"`.
- **Comparator role is orthogonal to baseline status.** `is_control_arm` and
  `control_role` track experimental comparator status independently of
  `intervention_type == "unperturbed_control"`, so rescued or treated comparator
  arms are not mislabeled as unperturbed baselines.
- **Ambiguous arms are never fabricated as baseline.** Unlinked, role-free,
  unresolved, or heterogeneous multi-arm observations retain explicit
  `arm_condition_linkage` provenance (such as `multi_arm_ambiguous` or
  `shared_multi_arm`) instead of defaulting to `unperturbed_control`.
- **Safety vs. efficacy asymmetry.** Healthy-tissue safety screens
  (`tsarina hits --healthy-tissue`, `cta_healthy_tissue_ms_hits()`, and the
  bundled `gene-ms-safety-evidence.csv` overlay) exclude unprofiled arms and
  engineered-antigen artifacts (`exogenous_pulsed`, `overexpressed_transgene`,
  `minigene`) by default while **retaining** physiological/inflammatory
  perturbations (`cytokine`, `infection`, `maturation`, `stimulation`) on
  healthy somatic tissue as off-tumor safety caveats
  (`ms_healthy_somatic_perturbed_peptide_count`). Pass `--include-engineered-ms`
  (or `exclude_engineered=False` in Python) to inspect engineered rows.

The bundled gene MS safety overlay records `condition_policy:
"exclude_unprofiled_and_engineered_antigen"` in
`tsarina/data/gene-ms-safety-evidence.meta.json`. The `tsarina status` command
reports this policy, the Hitlist version used for the overlay, and whether the
overlay matches the installed OncoRef selection. The live observations index
has a separate freshness check. Hitlist can report it as ready, stale or
unverified when it lacks the inputs to check freshness. Use
`tsarina build mhc-bundle` to refresh a stale index.

## Install and register datasets

List all datasets Tsarina knows about (grouped by Hitlist structured category),
then inspect what is installed:

```bash
tsarina data available --grouped
tsarina data available --category core_immunopeptidomics
tsarina data list
```

Fetch supported remotely available assets (including IEDB, CEDAR, and viral
proteomes):

```bash
tsarina data fetch iedb
tsarina data fetch cedar
tsarina data fetch hpv16
tsarina data fetch ebv
```

`tsarina data fetch <name> --dry-run` (or `tsarina data preflight <name>`)
shows the source, destination, expected size, and free disk space without
downloading. `data list` reports each registered file's state (`installed`,
`missing`, `corrupt`, or `inaccessible`) plus `symlink_status` in JSON;
`data list --json` and `data available --json` give machine-readable output.

If you already downloaded IEDB or CEDAR exports locally, you can register them
directly instead of re-fetching:

```bash
tsarina data register iedb /data/mhc_ligand_full.csv
tsarina data register cedar /data/cedar-mhc-ligand-full.csv
```

Inspect metadata or resolve a registered path:

```bash
tsarina data info iedb
tsarina data path iedb
```

Build the normalized Hitlist MHC bundle index once:

```bash
tsarina build mhc-bundle
```

(`tsarina build observations` remains available as a backward-compatible alias.)

The index is built automatically on first use if needed. Rebuild it after
replacing an input export:

```bash
tsarina build mhc-bundle --force
```

Hitlist validates index freshness before each query. It compares the stored
artifact version and curation-file fingerprints against
`observations.parquet`, and the builder contract against
`peptide_mappings.parquet`. An artifact that no longer matches is rebuilt
automatically, so updated curation applies on the next command. Validation
costs milliseconds when both artifacts are current. Tsarina reports rebuilds
on stderr.

An index copied in without its IEDB/CEDAR exports cannot be validated — hitlist
needs the sources to fingerprint — so it is used as found.

### Verified Hitlist 2.x packages

Hitlist `2.150+` reads hash-verified evidence packages directly through
`hitlist.verify_package()` and `hitlist.load_mhc_elution(..., package=...)` /
`hitlist.load_all_evidence(..., modalities=..., attach_genes=True, package=...)`
(covering both standalone MHC packages written by `write_mhc_evidence_package()`
and full multi-modality packages). It provides `mhc_allele_set_completeness`
and `mhc_typing_resolution`, natively downgrading `pooled_or_over_diploid` cohort
pools from individual sample-genotype support (while `spanning_pmhc_set` also
excludes `partial_subset` rows from best-of-haplotype deconvolution), natively
gating upstream predictor-inferred IEDB restrictions (`is_predicted_restriction`,
`restriction_evidence`, and `mhc_restriction_evidence_code`) so Tsarina can
re-deconvolve them with its own predictor (with `--exclude-predicted-restriction`
on `tsarina hits`), and surfacing structured arm-condition and antigen-expression
provenance (`hitlist.perturbation_schema`, plus native observation-level
`OBSERVATION_ARM_LINKAGE_COLUMNS` in Hitlist `>=2.155.0`), as well as non-human
bulk proteomics catalogs accessible separately from MHC elution via
`nonhuman_bulk_proteomics_catalog()` and `load_species_bulk_proteomics()`. Pass
a verified package path via
`--evidence-package <dir>` on `tsarina hits`, `tsarina personalize`, `tsarina panel`,
or `tsarina catalog mutations`, via `evidence_package=...` in the Python API
(`load_ms_evidence`, `load_public_ms_hits`, `cta_healthy_tissue_ms_hits`,
`CTA_detailed_evidence`, `personalized_targets`, `discover_mutant_ligands`), or
via `TSARINA_EVIDENCE_PACKAGE` / `HITLIST_EVIDENCE_PACKAGE`. Hitlist verifies
the complete package manifest before serving native Parquet rows, pins
gene-mapping lookups to the package, and records the package manifest SHA256 in
`df.attrs`.

The bundled `tsarina/data/gene-ms-safety-evidence.csv` overlay and its
`gene-ms-safety-evidence.meta.json` provenance sidecar can be regenerated from
either the Hitlist observations index or a verified `EvidenceStore` package:

```bash
python scripts/regenerate_gene_ms_safety_evidence.py
python scripts/regenerate_gene_ms_safety_evidence.py --evidence-package /path/to/pkg
```

### Data sources

| Dataset | Upstream source | Acquisition |
|---|---|---|
| IEDB MHC ligand | [IEDB](https://www.iedb.org/) | Manual export and `tsarina data register iedb …` |
| CEDAR MHC ligand | [CEDAR](https://cedar.iedb.org/) | Manual export and `tsarina data register cedar …` |
| Supported viral proteomes | UniProt | `tsarina data fetch <virus>` |
| Mirrored Tsarina assets | Project data releases | `tsarina data fetch-all` |

The data registry is shared with hitlist. Its default storage location is
`~/.hitlist/`; set `HITLIST_DATA_DIR` to use another location.

IEDB columns are resolved from CSV headers, with known-index fallbacks for
compatible historical exports.

## Inspect peptide observations

Query all indexed MS hits attributed to a gene:

```bash
tsarina hits --gene PRAME
```

Filter the observations and include reference-level aggregation:

```bash
tsarina hits \
  --gene PRAME \
  --allele 'HLA-A*24:02' \
  --mhc-class I \
  --format refs
```

Inspect healthy somatic tissue observations separately (excludes unprofiled
arms and engineered-antigen artifacts by default; add `--include-engineered-ms`
to inspect engineered rows):

```bash
tsarina hits --gene PRAME --healthy-tissue
tsarina hits --gene MAGEA4 --ms-condition-scope endogenous_only
tsarina hits --gene MAGEA4 --healthy-tissue --include-engineered-ms
```

The cached observations path preserves multi-gene attribution for shared
peptides. Use `--mono-allelic-only` for direct single-allele evidence or
`--include-binding-assays` to union binding-assay rows with MS observations.

Run `tsarina hits --help` for output formats, resolution filters, raw-export
overrides, and the theoretical peptide-enumeration mode.

## Tissue definitions

Tsarina re-exports oncoref's canonical reproductive-tissue sets for downstream
analysis:

```python
from tsarina.tissues import (
    CORE_REPRODUCTIVE_TISSUES,
    EXTENDED_REPRODUCTIVE_TISSUES,
    PERMISSIVE_REPRODUCTIVE_TISSUES,
    adaptive_rna_threshold,
    is_tissue_restricted,
)
```

The extended set broadens the core reproductive set. `PERMISSIVE_REPRODUCTIVE_TISSUES`
is a compatibility alias of the extended set; neither includes thymus. The helper's
separate `exclude_thymus=True` default ignores thymus when checking the allowed
set, without classifying thymus as reproductive.

These re-exports do not create an independent tissue definition. CTA
restriction decisions and their underlying HPA evidence remain owned by
oncoref; see [CTA ownership and downstream evidence](curation.md).

## Presentation scoring

Score an explicit peptide set against a named HLA panel:

```python
from tsarina.alleles import get_panel
from tsarina.scoring import score_presentation

scores = score_presentation(
    peptides=["SLYNTVATL", "GILGFVFTL"],
    alleles=get_panel("iedb27_ab"),
)
```

The main selection workflows interpret lower presentation percentile as
better. Personalized tier thresholds are documented in
[Personalized target selection](personalized-targets.md); panel evidence
thresholds are documented in [CTA panel design](panel-design.md).

## Output identity and naming

All target categories use the same `source`/`source_detail` relationship:

| Category | `source` | `source_detail` | Example |
|---|---|---|---|
| CTA | Gene symbol | Ensembl gene ID | `MAGEA4` / `ENSG00000147381` |
| Viral | Virus short name | UniProt protein accession | `HPV-16` / `P03126` |
| Mutant | Mutation label | Mutation string | `KRAS G12D` / `G12D` |

Keep both fields when joining or exporting results. `source` is the
human-readable target label; `source_detail` preserves the underlying
identifier needed for provenance.
