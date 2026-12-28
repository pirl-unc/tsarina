# CTA panel design

The panel workflow designs an off-the-shelf set of CTA peptide-MHC targets
across a population HLA panel. It selects biologically suitable CTAs, finds
evidence-supported peptides for each allele, and reports both the resulting
matrix and estimated HLA coverage.

Use this workflow for cohort-level vaccine or TCR-program design. For one
patient with known tumor findings, use
[Personalized target selection](personalized-targets.md) instead.

## Quick start

Build the default panel as a readable report:

```bash
tsarina panel
```

Write one row per selected pMHC for analysis:

```bash
tsarina panel --format long --output panel-long.csv
```

Write a CTA × HLA matrix whose cells contain selected peptides:

```bash
tsarina panel --format wide --output panel-wide.csv
```

The default run targets up to 25 non-empty CTAs across `global54_abc`, uses
8–11mer CTA-exclusive peptides, requires public-MS evidence, scores with
MHCflurry, and retains up to three peptides per CTA × HLA cell.

## Selection pipeline

Panel construction is intentionally staged. Early stages define and screen CTA
sources; later stages select pMHCs without changing CTA definitions.

### 1. Rank candidate CTAs

Automatic selection begins with oncoref's canonical CTA universe. The default
rank, `tumor_prevalence_panel_score`, combines:

- HPA cancer RNA prevalence at pTPM ≥ 2.0;
- cancer-type breadth using a 5% within-type sample-prevalence floor; and
- HPA cancer IHC as a weak tie-breaker.

These OncoRef HPA v25.1 cancer prevalence features establish the scan order.
Live public-MS support and safety are recalculated from the current
observations index in a later stage. Long-format panel outputs also attach
OncoRef 1.67+ CTA safety caveats (`unsafe_near_self_1mm_pct`,
`clinical_cleared_epitope`, `cta_safety_note` — covering nuclear RNA,
epitope-scoped clearance, pediatric, sensory/CNS micro-niche, and high near-self
overlap) and support optional per-peptide AA21-aware 1-aa Hamming near-self
screening (`--screen-near-self`, `--max-near-self-1mm`,
`--near-self-background Unsafe|Unsafe|Other`).

If a requested non-MS rank has no usable values, Tsarina warns and uses
alphabetical symbol order within each priority group. The panel summary records
`Symbol` as `cta_rank_by` and preserves the original `requested_cta_rank_by`.
For the default rank, check that OncoRef can read both HPA cancer datasets.

Change the initial ranking with:

```bash
tsarina panel \
  --cta-rank-by tumor_prevalence_panel_score \
  --cancer-rna-threshold 2.0 \
  --cancer-type-prevalence-floor 0.05
```

### 2. Apply source-level safety gates

Automatic selection starts from OncoRef's current CTA decisions. Historical
HPA confidence and vital-tissue RNA cutoffs, and the MAGE-family exclusion,
are disabled by default. Explicit `--min-restriction-confidence`,
`--vital-tissue-max-ntpm` and `--exclude-non-magea4-mage-family` options apply
those additional filters when requested.

The downstream healthy-MS screen still excludes CTAs with uniquely mapped
peptide evidence in brain/CNS (including spinal cord), heart, lung, liver,
or pancreas, subject to the configured allowlist. This screen and
`tsarina hits --healthy-tissue` use Hitlist's organ taxonomy on the source
tissue, falling back to the cell name if tissue is missing.

`PRAME`, `CTAG1A/CTAG1B`, and `MAGEA4` are allowlisted by default. The
allowlist is applied explicitly and its members are placed ahead of
lower-ranked automatic candidates.

Explicit `--ctas` requests bypass the automatic family and source-selection
gates. Aliases such as `NY-ESO-1` and `MAGE-A4` are normalized.

### 3. Enumerate and group peptides

The workflow enumerates 8–11mer CTA peptides and removes peptides that also
occur in non-CTA human proteins. A single displayed target can expand to more
than one Ensembl gene: CTAG1A and CTAG1B both resolve to one target, reported
as `NY-ESO-1`.

Identical-protein groups are reported under oncoref's preferred symbol — a
curated alias where one exists (`NY-ESO-1`), else the prefix-contracted
members (`XAGE1A/B`, `SSX2/B`, `GAGE12C/D/E`) — which is the same naming
[`tsarina personalize`](personalized-targets.md) uses. Long format keeps the
full membership in `cta_members`, and `panel_summary()["cta_groups"]` lists
it for either format. Every one of these symbols is also accepted as `--ctas`
input, as are the member symbols and the full members label.

Pass `--proteoform-labels members` to report the full members label
(`CTAG1A/CTAG1B`) instead. Selection, filtering, ranking and grouping are
identical either way; only the reported label changes.

Two forms of redundancy are grouped by default:

- CTAs with identical enumerated peptide sets; and
- CTAs with identical final selected pMHC panels.

This prevents paralogs from consuming multiple automatic panel slots.

### 4. Add MS evidence and score HLA presentation

For each candidate batch, Tsarina queries the current hitlist observations
index under `--ms-condition-scope` (default `endogenous_only`, excluding
explicitly unprofiled arms and `exogenous_pulsed`, `overexpressed_transgene`,
and `minigene` observations). It separates monoallelic, sample-allele/deconvolved,
unrestricted, and prediction-only evidence, then applies an evidence-specific
presentation percentile cutoff. Long-format panel rows include
`ms_intervention_types`, `ms_perturbed_hit_count`, and
`ms_engineered_hit_count`, and `panel_summary()` records `ms_condition_scope`.

By default only peptides with an eligible observation reach the predictor.
Grouping and source-level screening use the full enumerated peptide sets.
Alleles outside the requested panel still participate in sample deconvolution.
With `--include-predicted-only`, all peptides from retained sources are scored.

Within each CTA × HLA cell, candidates are ordered by MS source count, MS hit
count, prediction percentile, and deterministic tie-breakers.

### 5. Backfill non-empty targets

The default `--cta-count 25` means up to 25 downstream CTAs with at least one
selected pMHC. When a highly ranked CTA becomes empty after peptide,
exclusivity, MS, or prediction gates, Tsarina scans lower-ranked candidates to
backfill the slot.

Use `--show-empty-ctas` to inspect the original top-ranked candidates,
including downstream failures. Explicit `--ctas` requests are always retained
in the audit view, even when they produce no selected pMHCs.

## Evidence tiers

Lower presentation percentiles are better. The default pMHC evidence tiers
are:

| Evidence tier | Default cutoff | Interpretation |
|---|---:|---|
| `monoallelic_ms` | ≤ 2.0 | Peptide observed in monoallelic MS for the selected HLA |
| `sample_allele_ms` | ≤ 1.0 | Multi-allelic MS with an exact restriction or donor allele set; the selected HLA is best predicted within that set |
| `unrestricted_ms` | ≤ 0.5 | Class-I MS evidence without a usable allele assignment; prediction assigns the panel allele |
| `predicted_only` | ≤ 0.1 | No MS support; disabled unless explicitly requested |

Rows reported only as `HLA class I` can enter `sample_allele_ms` when a usable
donor allele set is available. Unrestricted evidence is suppressed when a
peptide also has usable typing, including typing outside the panel. For
`unrestricted_ms`, Tsarina also applies a maximum affinity percentile of 1.0
when the predictor supplies one (`--unrestricted-ms-max-affinity-percentile`).

Tune the cutoffs with:

```bash
tsarina panel \
  --monoallelic-ms-max-percentile 2.0 \
  --sample-allele-ms-max-percentile 1.0 \
  --unrestricted-ms-max-percentile 0.5
```

Prediction-only candidates are opt-in:

```bash
tsarina panel \
  --include-predicted-only \
  --predicted-only-max-percentile 0.1
```

## Output and progress

| Format | Intended use |
|---|---|
| `table` | Human-readable pMHC report plus coverage summary |
| `long` | One row per selected peptide-HLA pair with evidence and score provenance |
| `wide` | CTA rows × HLA columns, with selected peptides in each cell |

The table summary orders CTAs by selected peptide count, HLA-hit count, and
estimated population coverage. It reports monoallelic MS support separately
from sample-genotype/deconvolved support.

Progress messages cover peptide enumeration, MS loading, scoring, evidence-tier
construction, and final selection. Interactive terminals also show a scoring
bar. Control this behavior with:

```bash
tsarina panel --progress off
tsarina panel --progress on
```

MHCflurry scores all alleles in one batch by default because chunking repeats
allele-independent processing-model work. Use `--score-chunk-size` only when
that tradeoff is desirable.

## HLA panels

| Panel | Alleles | Purpose |
|---|---:|---|
| `iedb27_ab` | 27 | IEDB global baseline for HLA-A/B |
| `iedb36_abc` | 36 | IEDB baseline extended with HLA-C |
| `global44_abc` | 44 | Adds representation for East Asia, South Asia, and Sub-Saharan Africa |
| `global48_abc` | 48 | Adds representation for Latin America and MENA |
| `global51_abc_ssa` | 51 | Legacy Global-48 extension for Sub-Saharan Africa |
| `global51_abc` | 51 | Reference A/B backbone plus frequent HLA-C and common-A/B complements |
| `global53_abc` | 53 | Legacy CTA-MS extension; fixed membership omits C*14:03 |
| `global54_abc` | 54 | Default Global-51 extension with CTA-MS-supported alleles, including C*14:03 |

Use a named panel or provide an explicit list:

```bash
tsarina panel --panel iedb27_ab
tsarina panel --alleles 'HLA-A*02:01,HLA-A*24:02,HLA-B*07:02'
```

### Why Global-54 is the default

`global51_abc` contains:

- the 27 IEDB/TepiTool class-I HLA-A/B reference alleles;
- 21 frequent HLA-C allotypes from the Sarkizova HLA-C peptidome coverage set;
  and
- `B*18:01`, `B*40:02`, and `B*46:01`, the highest-frequency calibrated
  alleles needed to complement the IEDB/Paul common HLA-A/B set.

`global54_abc` adds `A*29:02`, `B*15:02`, and `B*27:05`, which were the top
missing alleles in a public CTA-MS audit. It retains all 21 reference HLA-C
allotypes, including both `C*14:02` and `C*14:03`.

The previous default, `global53_abc`, omitted `C*14:03` because the older
MHCflurry model bundles encoded both C*14 alleles identically and local CTA-MS
support favored `C*14:02`. Its membership remains unchanged; use
`--panel global53_abc` to reproduce that panel.

The MHCflurry 2.3.0 presentation bundle changes the trained representation from
37 to 39 residues and distinguishes these alleles at pseudosequence position
5 (R for `C*14:02`, H for `C*14:03`). The 34-residue representation is the
NetMHCpan-derived reference, not the old trained MHCflurry encoding. The
standalone sequence download already contained 39 residues in download release
2.2.0, although that release's trained models still used 37. Inspect the
sequences bundled with the actual model, not just its software version.

The 2.3.0 presentation archive's `affinity_predictor_train_data.csv.bz2`
contains 171 `C*14:03` rows and unique peptides, all qualitative MS observations
(151 Keskin; 20 PMID 31844290). Thus this allele has direct training evidence;
training inclusion and differing percentile ranks alone do not establish
independently validated biological specificity. The panel restores an existing
reference allotype whose encoding-based exclusion no longer applies.

All 54 default alleles have numeric affinity calibration in the audited 2.3.0
bundle. Tsarina selection uses **presentation** percentiles; it does not require
affinity percentiles for scoring. `HLA-C*15:05`, historically omitted because it
lacked affinity calibration in older bundles, can still be supplied explicitly.
The integration tests verify finite scores without freezing an upstream
allele's calibration availability or assuming permanent sequence equivalence.

Model references:

- [MHCflurry pseudosequence definitions](https://github.com/openvax/mhcflurry/blob/2.3.0/mhcflurry/pseudosequences.py)
- [MHCflurry 2.3.0 release](https://github.com/openvax/mhcflurry/releases/tag/2.3.0)
- [Audited presentation model archive](https://github.com/openvax/mhcflurry/releases/download/2.3.0/models_class1_presentation.20260928.tar.bz2)

Panel references:

- [IEDB allele frequencies and reference sets](https://help.iedb.org/hc/en-us/articles/114094151851-HLA-allele-frequencies-and-reference-sets-with-maximal-population-coverage)
- [TepiTool allele-selection description](https://pmc.ncbi.nlm.nih.gov/articles/PMC4981331/)
- [IEDB/Paul common HLA-A/B thresholds](https://help.iedb.org/hc/en-us/articles/114094151811-Selecting-thresholds-cut-offs-for-MHC-class-I-and-II-binding-predictions)
- [Sarkizova et al. HLA-C peptidome study](https://doi.org/10.1038/s41587-019-0322-9)

### Panel audit for Tsarina 1.69.4

On 2026-12-28, all eight panels produced 25 nonempty CTA groups using the
default selection rules. The runs used OncoRef 1.67.38, Ensembl 112 peptide
sequences, Hitlist 2.226.0 and MHCflurry 2.5.45 with presentation models 2.3.0.
The input was a read-only copy of the regenerated v12 MS table (6,596,181
observations, SHA-256
`c3b8a78f6ad49f768f68f227c8d0e255eb5c884e32004d161df3cff83189c9d7`).
The [gene evidence metadata](https://github.com/pirl-unc/tsarina/blob/main/tsarina/data/gene-ms-safety-evidence.meta.json)
records the raw IEDB and CEDAR hashes.

| Panel | Alleles with hits | Filled cells | Target × peptide × HLA rows | Distinct peptides |
|---|---:|---:|---:|---:|
| `iedb27_ab` | 26/27 | 135 | 207 | 163 |
| `iedb36_abc` | 34/36 | 171 | 259 | 192 |
| `global44_abc` | 40/44 | 186 | 280 | 200 |
| `global48_abc` | 44/48 | 203 | 306 | 211 |
| `global51_abc_ssa` | 46/51 | 208 | 312 | 211 |
| `global51_abc` | 46/51 | 205 | 308 | 202 |
| `global53_abc` | 48/53 | 217 | 326 | 212 |
| `global54_abc` | 49/54 | 218 | 327 | 212 |

All panels retained PRAME, MAGEA4 and NY-ESO-1. Twenty-two groups appeared in
every panel. The selected peptides and tiers agreed with Global-54 wherever
the target and allele were shared. The 327 Global-54 rows represent 321
distinct peptide–HLA pairs because some peptides occur in multiple CTAs.

**How to interpret the gaps.** All 54 alleles received finite scores.
A*31:01, C*04:03, C*08:01 and C*15:02 had no passing candidates. C*07:04 had
one passing candidate outside the final 25 groups. Each panel keeps all
requested allele columns, including those without hits.

**Evidence to review.** The default requires public MS support. It does
not require a cancer observation for each peptide. No selected Global-54 row
for DKKL1, DMRT1, PLAC1, TPTE or ZNF723 had cancer-flagged MS evidence.
Six rows across PRAME, ERVV-2 and ZNF723 had healthy blood evidence. ZNF723
relied on one blood peptide, and TPTE relied on an untyped peptide from
tumor-adjacent liver. Hitlist distinguishes adjacent tissue from healthy
tissue. Inspect source flags and OncoRef caveats before interpreting these
results. The selection snapshot still has open reviews.

## Population coverage

Regional allele frequencies from seven geographic regions support the coverage
estimate. Subpopulation proxy rows remain separate from published global
averages and use the same 0–1 allele-frequency scale.

For each allele, Tsarina uses a regional weighted value when a numeric proxy is
available and falls back to the published global average otherwise. For each
CTA:

1. sum covered allele frequencies within each HLA locus;
2. convert each locus frequency \(f\) to carrier probability
   \(1 - (1 - f)^2\); and
3. combine carrier probabilities across loci.

All default `global54_abc` alleles have source, proxy, resolution, and nonzero
frequency provenance. The result is a panel-design estimate, not a
clinical-grade population-genetics analysis.

## Advanced selection controls

### Source selection

- `--ctas` supplies an explicit target list.
- `--cta-count` changes the maximum automatic non-empty target count.
- `--min-restriction-confidence` and `--restriction-levels` refine oncoref
  restriction axes.
- `--selection-allowlist` replaces the automatic safety allowlist.
- `--no-vital-tissue-filter` or `--vital-tissue-max-ntpm` changes the vital
  tissue gate.
- `--exclude-non-magea4-mage-family` optionally excludes other MAGE-family candidates during
  automatic selection.

### Peptides and grouping

- `--lengths` changes enumerated peptide lengths.
- `--no-require-cta-exclusive` permits peptide matches in non-CTA proteins.
- `--peptides-per-cell` changes the maximum retained per CTA × HLA cell.
- `--no-group-identical-cta-peptide-sets` keeps peptide-identical sources
  separate.
- `--no-group-identical-cta-pmhcs` keeps sources with duplicate final panels
  separate.
- `--proteoform-labels {symbol,members}` chooses how identical-protein groups
  are labeled in the output (default `symbol`; see
  [Enumerate and group peptides](#3-enumerate-and-group-peptides)).
- `--ms-condition-scope {all,endogenous_only,exclude_perturbed,unperturbed_control_only}`
  controls Hitlist arm-condition and antigen-expression gating (default
  `endogenous_only`; see
  [MS arm conditions and antigen-expression provenance](data-and-evidence.md#ms-arm-conditions-and-antigen-expression-provenance)).

### Prediction

- `--predictor` selects a supported presentation backend.
- `netmhcpan` and `netmhcpan_el` both use mhctools' version-detecting
  NetMHCpan adapter. Presentation columns contain EL scores/ranks; affinity
  columns contain BA nM values/ranks. The EL selector remains an alias for
  compatibility and does not require a separate `NetMHCpanEL` Python class.
- `--netmhcpan-affinity` adds NetMHCpan BA affinity nM and percentile
  annotations in a second scoring pass. It requires the external NetMHCpan
  backend.

Run `tsarina panel --help` for the complete current option list.

The separate Python API `build_panel_matrix(metric="peptide_count")` counts
unique peptides with a presentation percentile of at most 1.0 per source
and allele. Set `max_presentation_percentile` to change this inclusive cutoff
(0–100). Missing or invalid ranks never count. This parameter does not change
the definitions of `best_percentile`, `ms_peptide_count`, or `has_peptide`,
or the evidence-tier cutoffs used by `tsarina panel`.
