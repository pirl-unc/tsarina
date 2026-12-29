## Golden Rules

1. **Never commit to `main`.** Always `git checkout -b <feature-branch>` before editing. Land via PR.
2. Bump `tsarina/version.py` in every PR, including documentation changes. Commit and push the bump with the PR. `deploy.sh` takes no version argument.
3. Wait for green CI. Run `./deploy.sh` from clean, merged `main`. It reads the committed version, runs lint and `./test.sh --run-mhcflurry`, builds and uploads via Twine. A published GitHub release also triggers [publication](.github/workflows/release.yml). Use one publication path per version. Verify the version on PyPI.
4. **File problems as issues, don't silently work around them.** If you hit a bug here or in a sibling openvax/pirl-unc repo, open a GitHub issue on the correct repo and link it from the PR.
5. **After a PR ships, look for the next block of work.** Read open issues across the relevant openvax repos, group by dependency + urgency. Prefer *foundational* changes that unblock multiple downstream improvements; otherwise chain the smallest independent improvements.

---

## Before Completing Any Task

Before considering any code change complete, you MUST:

1. **Run `./format.sh`** - Auto-format all code
2. **Run `./lint.sh`** - Verify linting passes (this runs `ruff check`, `ruff format --check`, and `ty check --error-on-warning`)
3. **Run `./test.sh`** - Verify all tests pass

Do not tell the user you are "done" or that changes are "complete" until all three of these pass.

## Scripts

Before merging, compare the proposed version with the latest base and published
release, check downstream compatibility and run the release checks in a repository-local
environment. Recheck the version and CI if the base changes.

- `./format.sh` - Formats code with ruff (run this first)
- `./lint.sh` - Checks linting, formatting, and static types with `ruff` and `ty` (must pass)
- `./test.sh` - Runs pytest with coverage (must pass)
- `./deploy.sh` - Deploys to PyPI (gates on lint.sh and test.sh)
- `./develop.sh` - Installs package in development mode, into the active virtualenv when there is one, plus any sibling repo tsarina's results depend on (hitlist, oncoref, mhcgnomes, pyensembl, ...). Prints the resolved path of each so a shadowing release install cannot hide.

## Code Style

- Use ruff for formatting and linting
- Configuration is in `pyproject.toml` under `[tool.ruff]`
- Line length: 100 characters
- Target Python version: 3.11+

---

## Planning and lesson history

Keep a routine fix, its reproducer and verification in the issue or PR. Before changing
a public contract, migrating data, coordinating dependent PRs or handing work off,
add an issue-titled section to `tasks/todo.md`. Record the owner, goal, dependencies,
approach, acceptance tests and next step. Update the last verified step as work proceeds.
Link the final PR and evidence. Revise the plan if an assumption fails.

Search `tasks/lessons.md` by component and symptom before starting. Create the file
on the first durable correction or recurring failure. Append a dated entry headed
`YYYY-MM-DD · component · symptom` with the cause, scope, new practice and a link
to the test, issue or run that supports it. Keep one-off choices in their PR.
Link a reversal both ways with “supersedes” and “superseded by” and preserve the
old reasoning. Use `git log -p -- tasks/lessons.md` to trace changes. Promote an
explicit standing preference or repeated lesson into this guide or a regression test.

## Writing for scientists

Write public names, help and examples for computational biologists and immunologists.
Use established terms and spell out unfamiliar abbreviations on first use. Prefer
`samples_with_expression` to `n` for a count of samples expressing a gene. Name the quantity,
unit and denominator. Avoid terse local abbreviations and analogies borrowed from physics.
Check scientific claims against the original paper, specification or curated record.
Cite the exact table, accession or version and explain any conflicting evidence.

Keep reusable behavior in small public Python functions with NumPy-style docstrings.
Let the CLI parse arguments and call the same API with the same defaults. Reuse
existing library functions. Use module loggers, give actionable errors for invalid
inputs and test observable behavior with plain pytest functions, small realistic
fixtures and a regression case for each bug.

## Local checks

On a laptop, run one heavy suite at a time. Check available memory and existing
workers first. Use `TEST_SH_MAX=1 ./test.sh` under load. Keep the wrapper's memory
and load checks enabled and avoid unbounded `pytest -n auto`.

## Experiments and benchmarks

1. Search `experiments/experiment_log.md` by question and dataset. Read the linked
   baseline and latest failed or negative run. Check whether inputs, split, metric
   and compute budget match. Record what makes a repeat useful.
2. For a new comparison, create `experiments/YYYY-MM-DD_HHMM_agent_slug/README.md`
   before launch. State the question, baseline run ID, one change, primary metric,
   success threshold, budget and stop condition. Keep routine test output in the PR.
3. Save the command, commit, dependencies, hardware and seeds. Use a readable
   `manifest.tsv` with one row per input, including source, release, checksum, split,
   filters, counts and units. Smoke-test on a small subset, then run the control
   and candidate with matched inputs and resources.
4. Save artifact links, costs, failures and per-run results. Compare paired changes
   and variation, flag confounders and say what would change the conclusion. Prepend
   one entry per family to the log, creating it as needed. Include date, question,
   baseline, result with units, decision, next test and a link to the README.
