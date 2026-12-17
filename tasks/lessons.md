# Lessons

- A newer OncoRef package can expose both historical and current selection
  products. When current-policy adoption is requested, migrate membership,
  evidence joins, implicit filters, reference provenance and background
  partitioning together; changing only the dependency version is insufficient.

- Documentation should name the task or subject directly. Avoid "Start with
  your outcome", "Continue to" and similar coaching/navigation filler. Link
  descriptive headings to their guides; use a brief "See:" reference when a
  separate link is needed. Keep technical criteria and caveats precise while
  removing rhetorical introductions and promotional copy.

- Molecular HLA names contain literal asterisks. In Markdown prose and tables,
  use inline code for allele names so paired asterisks cannot become emphasis.
  Verify exact names in rendered HTML, not only the Markdown source.

- A positive marginal expression score can be arbitrarily small. Do not use
  lexicographic precedence to claim a rare CTA is justified over substantially
  more MS-observed peptides from a common CTA. Compare explicit cancer-coverage
  loss tolerances and evidence yield before choosing a scientific default.
  Separate global HLA allele coverage from support for each target protein;
  an allele already represented by another protein can still broaden PRAME
  presentation. Count distinct observed peptides, not duplicate assays or
  inferred peptide–HLA pairs, and preserve restriction evidence tiers.

- When a protein retains little sequence, separate biological exclusions from
  MS support, terminal trimming and budget allocation. Do not imply discarded
  sequence lacks evidence when coverage scoring and length constraints removed it.
  Equal coverage/evidence scores should prefer reuse of selected proteins and
  longer contiguous native regions when the user asks for compact designs.

- Describe scientific project aims directly in website headings and introductions.
  Avoid promotional slogans, sentence fragments and vague claims of broader
  reach. The project heading should describe the project consistently across
  design modes; quantitative differences belong in results and figures.
- A nucleotide budget includes the configured UTRs, polyA and stop codon.
  Derive the amino-acid cap after subtracting those elements, including all
  encoded methionine/linker residues, then regenerate rather than truncate.

- A normal-MS 8-mer veto must consider overlaps from every source ligand
  length, including longer peptides absent intact from the CTA. Verify the
  entire primary blacklist independently; an exact native-peptide query can
  hide partial overlaps even when current examples happen to lose them through
  a different filter.

- Before excluding a normal-tissue peptide, trace the original primary sample,
  donor and study methods. IEDB's source-tissue field alone is insufficient.
  AUT01-DN11 heart observations in the Atlas are nonmalignant primary autopsy
  tissue from a donor without diagnosed malignancy, not adjacent tumor or a
  cell line. Call the tissue nonmalignant, and do not imply disease-free donors.

- Hitlist's legacy evidence split can both admit non-MS rows and hide true MS
  rows in the binding partition. A downstream positive-MS gate cannot recover
  those missing records. Audit both partitions or use the corrected upstream
  index contract, and invalidate caches when that classification changes.

- Public scientific results websites should explain inputs, methods and limits
  without PR/release history. Provide reusable generation and saved-report
  rendering when the user wants both a package output and a standalone site.
- A protein-count cap is a design choice, not a biological requirement. When
  the user changes to a sequence budget, allocate by marginal coverage and
  show segment-level gains versus length alongside the prior count-limited design.
- Tissue MS overlays must query full proteins, including rejected regions.
  Absence in a CTA-specific peptide query is not evidence of tissue absence;
  cancer source tissue must never be relabeled healthy tissue. Retained sequence
  specificity and observed normal-tissue presentation do not prove safety.
- Shared environment updates must use current mutually compatible stable
  releases, preserve editables/local work and refresh stale checkout metadata.
  Report unresolved constraints; do not silently downgrade to make a solver pass.

- For this vaccine's requested MS gate, an exact observed peptide plus predicted
  affinity to any sample allele is sufficient. Do not substitute best-allele
  deconvolution or presentation-percentile cutoffs for that affinity criterion.
  Untyped observations may use panel prediction when explicitly configured;
  preserve the distinction from measured allele-specific MS evidence.

- A nonbinding observation is not automatically an MS-eluted ligand. Before
  reporting MS support, verify positive assay modality and retain rejected
  fluorescence, stability and structural records in the audit. Hitlist #644
  demonstrated that its partition could overstate CTA vaccine evidence.
- When a user requests ten proteins under exclusions, count proteins that
  contribute verified MS-supported native sequence, reserve capacity for each,
  and document backfill separately from the original ranked top-k behavior.
  A gene exclusion must not relabel that gene's proteins as non-CTA background.

- When validating a feature against a just-released sibling, verify the code
  actually imported after every coordinated environment install. A resolver
  can downgrade Hitlist to satisfy an unrelated consumer's exact reference
  pin. For CTA vaccine validation, require Hitlist >=1.64.7 (correctness #637,
  performance/default CTA #641), record both imported source and installed
  distribution versions, and use a compatible isolated stack when shared
  consumers prevent the requested release. Do not validate against a stale
  observations cache without the current Hitlist freshness check.

- Scope completion reports to the issues actually included in the verified
  release. A merged/deployed PR does not mean the repository's remaining open
  bugs are fixed; check a named issue against current code before saying so.

- When reporting a test failure, name the failing test, exception, and resolved
  dependency version. Exercise the library's supported public operation before
  treating an absent convenience helper as an upstream defect or raising the
  required version. Never infer that an API was removed just because its import
  fails; check the history and published export contract.

- Package-rename issues can lag multiple migrations. Verify the current import
  owner and public API before following an old issue's proposed replacement;
  cancerdata/oncodata functionality now belongs to oncoref.

- When a user asks to re-check code after changes, do not rely on prior findings. Re-inspect the current repository state first, preferably by reviewing the latest commit/diff before reporting.
- For interactive CLI defaults, do not assume CSV-on-stdout is acceptable for exploratory commands. If the user is expected to run a long scientific workflow directly, provide visible progress and a readable default report, while keeping machine-readable modes explicit.
- When a progress complaint includes a traceback, inspect the interrupted stack for the actual bottleneck before adding cosmetic logging. Prefer changing the slow call path when a cheaper equivalent exists.
- When a console script can run but an import fails, check the script shebang and `sys.executable` before assuming the package is absent. CLI availability on `PATH` may come from a different virtualenv than the command being debugged.
- When explaining CTA panel gates, distinguish the original adaptive HPA restriction filter from later panel-specific safety vetoes. Report the exact source columns and installed CLI import path/version before concluding a selector default is behaving as intended.
- For MHCflurry percentile-rank support, do not audit only raw transform dictionary keys. Use the public runtime resolver (`percent_rank_calibrated_allele`) and a smoke prediction, since common alleles such as `HLA-A*24:02` may reuse another allele's calibration while still producing numeric percentiles.
- Do not treat a panel selection allowlist as only a safety-filter bypass when the user expects clinical anchor targets to appear in the automatic panel. Pin allowlisted anchors into the automatic top-N before lower-priority ranked candidates, and keep downstream-empty candidates out of default user-facing panel output unless explicitly requested for audit.
- Keep peptide-level MS evidence distinct from pMHC-level evidence. A gene-level cancer peptide count is not enough to assign panel HLA specificity; sample-genotype MS rows should use monoallelic evidence first and otherwise best-of-haplotype prediction even if the row lists exact sample HLA restrictions.
- If an automatic panel option promises a count of non-empty downstream targets, do the backfill after downstream peptide/MS/HLA scoring. Hiding empty top-ranked candidates without scanning lower-ranked replacements makes the count misleading.
- When describing static package data, prefer "bundled" or "packaged" over "shipped"; it is more precise and less misleading when discussing a table that will be regenerated in the next PR.
- For HLA population coverage, do not combine same-locus alleles as independent carrier events. Sum covered allele frequencies within each locus first, convert the locus total to carrier probability, then combine across loci.
- Name boolean evidence-table columns for the biological state they encode. Prefer semantic names like `passes_filters` over process words like `filtered`, while keeping older helper APIs as compatibility aliases when users may already depend on them.
- When paralogous CTAs produce identical selected peptide-HLA panels, do not let each gene consume an automatic panel slot. Group them by final selected pMHC signature, preserve member-gene provenance, and backfill with distinct downstream targets.
- Treat broad class-I MS evidence as peptide-level evidence, not allele-level evidence. If a row only says `HLA class I`, any selected allele is assigned by prediction under the unrestricted-MS cutoff.
- Keep CTA target labels distinct from underlying Ensembl genes in progress text. Alias/group targets such as `NY-ESO-1` can expand to multiple genes for peptide enumeration while still being one biological panel target.
- When grouped CTA targets are made from gene symbols, default the output label to the explicit member-gene group (for example `CTAG1A/CTAG1B`) and keep clinical names like `NY-ESO-1` as accepted aliases unless the user explicitly asks for the clinical alias as canonical.
- Do not chunk MHCflurry presentation scoring by allele by default for progress bars. Its processing predictor work is allele-independent, so allele chunking repeats expensive processing passes and can make interactive panel runs much slower.
- For paralog groups that are both in the clean CTA set, peptides shared among those paralogs still count as CTA-exclusive when absent from non-CTA proteins. Do not treat within-CTA paralog sharing as a non-CTA specificity failure.
- When adding tumor-expression prevalence to panel ranking, keep downstream feasibility in the rank path. Sort MS-supported candidates before zero-MS candidates so prevalence improves target choice without making automatic pMHC backfill spend early batches on unsupported genes.
- Do not let packaged, derived MS-count snapshots drive automatic scientific selection when a live indexed evidence source is available. Use the current hitlist observations index for panel MS safety/support and keep package data focused on stable curation inputs.
- Treat donor allele bags as candidate sets, not restrictions. For sample-narrowed class-I MS rows, assign panel evidence only after best-of-sample prediction and tier cutoffs, while rows with no usable exact or donor-set assignment remain unrestricted-MS evidence.
- For non-monoallelic rows listing multiple exact HLA alleles, do not assign equal evidence to every listed allele. Treat the listed alleles as the deconvolution candidate set and use prediction to pick the best supported allele, still ranking that evidence above unrestricted class-I prediction.
- When comparing `tsarina` and `pirlygenes` CTA sets, use the current public `pirlygenes` API as the relevant reference unless explicitly auditing fallback behavior. Do not foreground stale bundled fallback counts that intentionally predate additions such as `XAGE1B`.
- Before "adding a CTA," check its full HPA tissue vector — not the per-gene JSON, which only reports the enriched tissue and hides somatic leakage. XAGE2 looked placenta-restricted in the JSON but the consensus TSV showed lung 5.3 nTPM, dropping it below the 0.98 gate. Compute the deflated reproductive fraction from the full vector and validate the formula by reproducing a known gene (XAGE3 == 0.9922) before trusting a new one.
- Test a "contamination" hypothesis for a surprising normal-tissue signal by splitting HPA's per-dataset sources (GTEx/HPA/FANTOM). A single-dataset outlier = artifact; replication across all three = real expression. XAGE2's lung replicated everywhere, so it is genuine and keeps a `safety_flags=lung` entry.
- Search sibling-repo issues before designing a curation change. tsarina#78 (filed the same day) had already analyzed lowering the `never_expressed` floor and recommended against a blanket drop (paralog noise) in favor of a parameterized constant + per-gene rescue flag. Honor the existing issue's guidance instead of the first instinct.
- A code-layer curation rescue in `tsarina.gene_sets` does NOT propagate to `pirlygenes`, which reimplements the filter against the raw evidence CSV. Either make the rescue data-borne or have pirlygenes delegate to tsarina. Verify the user-visible end state in the *consumer*, not just tsarina.
- After adopting a new canonical upstream package, search for optional test skips and registry sync scripts that still import the previous owner. A stale `pytest.importorskip()` can hide exactly the integration drift the PR is meant to prevent.
- When auditing an upstream adoption, compatibility parity is not enough. Check
  whether the consumer still bundles the upstream dataset or reimplements its
  membership rules; one library must own the definition, while downstream
  packages retain only genuinely downstream evidence.
- Verifying a CLI change by running the `tsarina` console script can silently
  exercise an older *installed* copy: the script's `sys.path[0]` is `bin/`, so
  site-packages wins, while `python -c "from tsarina.cli import main; main()"`
  from the repo puts the working tree first. A stale non-editable install in a
  shared venv makes the two disagree with no error. Compare
  `tsarina --version` against `python -c "import tsarina; print(tsarina.__version__)"`
  before trusting an end-to-end CLI check.
- Do not describe a filter's behavior change from reading the new
  implementation. Run the old and new code side by side over the real value
  vocabulary and diff the result sets. Replacing tsarina's mhcgnomes serotype
  expansion with hitlist's stored `serotypes` column looked like it added
  public-epitope queries; it did not (those already worked), and what it
  actually added was donor-set matching, a scientific change nobody asked for.
- When swapping a hand-written parser for a library's, let the library
  normalize both sides of the comparison, cached. A local prefix rule silently
  reintroduces the case sensitivity the library does not have, and drifts from
  the upstream rule it was copied from.

- A test that compares committed fixture data against the *installed* library
  must tolerate the library being ahead. `develop.sh` installs sibling
  checkouts, so "installed hitlist is newer than the version floor" is the
  normal state, and an equality assertion turns every upstream improvement into
  a red suite. Split by arity: scalar classifications (`allele_resolution`,
  `mhc_species`) stay equality, because one restriction has one answer and a
  change is real drift; set-valued projections (`serotypes`) assert only that
  the fixture holds nothing the library has stopped assigning, because mhcgnomes
  gaining a specificity is not fixture rot. Then prove the loosened test still
  fails on injected rot before believing it.
- Before adding a rule to one filter, check what the sibling filter already does
  with the same row. `--serotype` was given a donor-set exclusion that `--allele`
  does not have, so the two would have disagreed about a single restriction —
  the same split-brain that the coding-gene-universe work had just been about
  removing. The narrowing the exclusion provided already existed as
  `--min-resolution`, so the rule was both inconsistent and redundant.
- When the corpus makes something the majority case, it is not an edge case to
  special-case. Human class I splits roughly evenly between rows that name one
  allele (1,411,961) and rows that give only a candidate set (1,431,499). A
  design that treats "the presenter is unknown" as an exception is describing a
  different dataset than the one tsarina has.
- A fallback after strict type parsing must not accept arbitrary strings based
  on their shape. Compact molecular alleles such as A0201 resemble serotypes;
  keep legacy-name exceptions explicit and test both spellings of the same
  invalid input, including mixed valid/invalid queries.
- When auditing predictor drift, compare full sequences from explicitly named
  columns in the exact old and new model bundles. Record software and model
  versions independently; do not infer representation length from a prefix or
  equate NetMHCpan's 34-residue reference with MHCflurry's trained representation.
- Do not call pan-allele predictions untrustworthy solely because direct training
  data are absent, or treat different percentile calibrations as proof of
  biological specificity. Separate encoding, training evidence, and validation.
- Publishing an offline scientific report through a documentation builder must
  preserve every downloaded artifact byte-for-byte, including Markdown. Verify
  the full manifest against the built and live site; rendering the main HTML
  page alone does not prove that its downloads or replay hashes survive.
- Species CLI options should resolve common and scientific names through an
  upstream registry before choosing species-specific defaults. Do not copy
  synonym lists or infer a reference taxon from broad MHC-family predicates.
- Distinguish a species-scoped design pipeline from a curated biological CTA
  catalogue. State who supplies candidate admission, which data and tissue policy
  define it, and whether the published example uses real or synthetic proteins.

- Never probe a CLI with a mutating subcommand (`data fetch`, `register`, `remove`)
  against the real data directory. Use `--help` or `--dry-run`, and isolate CLI
  tests with `HITLIST_DATA_DIR` (hitlist reads that variable; `TSARINA_DATA_DIR`
  is read by nothing).
- Always keep `/usr/sbin:/sbin` on `PATH` (and cap `TEST_SH_MAX` when sibling
  sessions share the laptop) when running `./test.sh` or `./deploy.sh`. On macOS
  `sysctl` lives in `/usr/sbin/sysctl`; omitting `/usr/sbin` caused `test.sh`'s
  RAM probe to fail and fall back to 8 xdist workers. `test.sh` now resolves
  `/usr/sbin/sysctl` explicitly and falls back conservatively to at most 2
  workers if a RAM probe is ever unavailable.
