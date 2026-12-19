# Characterization Test Suite

This directory holds the Phase 2 characterization tests for the receptor-resurfacing pipeline. The suite pins the pipeline's *current* observable behavior, so any divergence introduced by Phase 3+ refactoring becomes visible immediately.

## What this suite is — and is not

These are **characterization tests** in the sense of Feathers, *Working Effectively with Legacy Code*. They assert **stability**, not **correctness**.

The reference outputs live under `tests/full_test_run/example_output_files/`. They were captured from a real pipeline run (the supervisor-demo: 32 designs × 4 MPNN sequences + 2 controls). **They are not certified correct.** Some entries are known or suspected to encode latent bugs (e.g. inverted `scaffold` semantics from glossary §F3, the production/test divergence in `merge_orthogonal_metrics.py` flagged in finding A4, the suspected `--n-cycles 1` reversion-skip from notes6). These tests will not catch those bugs. They will catch any *change* in behavior, which during refactoring is the property that matters.

A test failing during refactoring does **not** by itself mean the refactor is wrong. It means behavior changed. Evaluate the change on its merits. A refactor that *fixes* a latent bug produces a failure that should be welcomed, investigated, and (after confirmation) used to update the reference output via the manual procedure below.

The full framing is in `resurfacing-experiments' notes/inventory/11_phase_2_plan.md` §1.

## Quick-start invocations

Two tiers, mutually exclusive. Every collected test carries exactly one,
which `pytest -m "not logic and not check_test_run"` checks by collecting
nothing.

| Tier | Where it runs | Count | Typical use |
|---|---|---|---|
| `logic` | Mac / anywhere with Python | 1962 | Comparator and helper tests on synthetic or committed input. Run on every commit. |
| `check_test_run` | Needs a finished run tree | 385 | Pins output files from a fresh pipeline run against committed reference outputs. |

```bash
# Anywhere with Python, needing nothing but the `test` extra
pytest -m logic
```

`--cov-fail-under=100` is in `addopts`, and it is a gate on the `logic` tier
alone: most of `bin/` only executes inside the pipeline, so a
`check_test_run` run on its own reports around 15% and fails on coverage
after every test has passed. Pass `--no-cov` when running that tier by
itself.

### What the `check_test_run` tier actually needs

**Not** `RECEPTOR_OUTPUT_ROOT` pointing at a finished whole-pipeline run. That
variable feeds the `output_root` fixture, which is deprecated and which no
live test in this tier uses. Setting it and running the tier skips all 298,
measured on the cluster 2026-11-29.

The live fixture is `stage_output_root`. The usual way to feed it is one
finished pipeline run, since a full run publishes every per-stage
subdirectory a harness does:

```bash
RECEPTOR_STAGE_OUTPUT_ROOT=<outdir of a finished run> \
    pytest -m check_test_run --no-cov
```

That is how the tier was run on 2026-12-19 against the RFD4-Proteina
reference run, on the Mac with the run tree reached over the group-scratch
mount. No test in this tier needs the cluster:
`test_survivor_manifest_from_extract_survivor_manifest_py` is the only one
that reads paths the run stamped on another host, and it resolves them
through a prefix swap it derives from the manifest.

370 passed, 2 skipped, 0 failed, once the plotting change later that day has
been through ORTHOG_PLOTS. Before that one comparison is red on purpose; see
the last section of `docs/known_defects.md`. The 2 skips are
`cycle_0/true_interface_residues.txt` and `wrong_interface_residues.txt` on
the one cohort sequence in sampling mode, where the engine does not write
them. Every other skip was removed on 2026-12-19: a skip no run can turn into
a pass is a test that is not there.

Without the override it falls back to a **per-stage** output directory inside
the checkout, one per stage in `STAGE_ROOTS`:

    tests/rfd4/receptor_resurfacing_results/
    tests/negative_steering/receptor_resurfacing_results/
    tests/orthogonal_metrics/receptor_resurfacing_results/

each produced by that stage's own harness on a cluster and copied back. A
stage whose directory is absent skips with a message naming the script that
produces it, so a partial set is useful.

One caution on the harness route as it stands on this branch. The
negative_steering and orthogonal_metrics harness fixtures still stage the
2026-05-02 RFdiffusion + ProteinMPNN cohort, which shares no sequence with the
reference set's cohort, so their output cannot satisfy the per-sequence
comparators. Both are written up in
`tests/negative_steering/data/README.md` and
`tests/orthogonal_metrics/data/README.md`. The override is the working route.

`rfd4` is in `STAGE_ROOTS` and `tests/rfd4/` has a harness
(`run_test_rfd4.slurm.sh`), but no test binds to that stage yet and there is
no `tests/rfd4/example_output_files/`, so the design half of the pipeline has
no `check_test_run` coverage at all. `bin/rfd4_spec.py`, `rfd4_prep.py`,
`rfd4_filter.py` and `rfd4_select.py` are each at 100% on the `logic` tier
instead.

## Layout

```
tests/
├── __init__.py
└── characterization/
    ├── __init__.py
    ├── conftest.py             # session-scope fixtures
    ├── README.md               # this file
    └── helpers/
        ├── __init__.py
        ├── result.py           # ComparisonResult dataclass
        ├── path_normalize.py   # canonicalize_workdir_paths
        └── tests/
            └── __init__.py     # unit tests for the helpers (Prompt 2)
```

Comparator modules (`csv_compare.py`, `json_compare.py`, `png_compare.py`) and the stage-by-stage characterization tests (`test_preprocessing.py`, …) are added in subsequent prompts.

## Fixtures (session-scope, defined in `conftest.py`)

| Fixture | Returns | Notes |
|---|---|---|
| `repo_root` | `Path` | Discovered by walking upward until a directory containing `nextflow.config` or `main.nf` is found. |
| `reference_root` | `Path` | Defaults to `<repo_root>/tests/full_test_run/example_output_files/`. Override with `RECEPTOR_REF_ROOT`. Skips the test if the path does not exist. |
| `output_root` | `Path` | Set via `RECEPTOR_OUTPUT_ROOT` (no default). Skips the test if unset or missing. |
| `numeric_tolerance` | `(1e-6, 1e-9)` | Default `(abs, rel)`. Per-test override: `@pytest.mark.tolerance(abs=…, rel=…)`. |
| `path_normalizer` | callable | The `canonicalize_workdir_paths` function. |

## Comparison strategies

Three stages draw random numbers, and the strategy for a file follows from
whether its contents are downstream of one. RFdiffusion samples a backbone
with no seed set (`modules/rfdiffusion.nf` passes no `inference.seed`),
ProteinMPNN's `score_only` averages over random decoding orders, and Boltz-2
predicts from `negsteer_num_seeds` seeds. Everything else in the pipeline is a
pure function of its inputs.

### For files the inputs fix

| Strategy | Used for | What it checks |
|---|---|---|
| `TEXT-EXACT` | Staged inputs, ground-truth derivations | Byte-equal. |
| `CSV-EXACT` | CSVs no sampler reaches | Header names + order; row count; row order; string columns byte-equal; numeric columns within `(abs=1e-6, rel=1e-9)`. NaN == NaN. |
| `CSV-STRUCT` | As `CSV-EXACT`, where row order is not guaranteed | Rows sorted by a designated key column first. |
| `JSON-DEEP` | JSONs no sampler reaches | Recursive structural compare; numerics within tolerance; lists positional unless flagged. |
| `JSON-MODULO-PATHS` | No current caller | `JSON-DEEP` after `canonicalize_workdir_paths` on string values. |
| `CSV-EXACT-MODULO-PATHS` | No current caller | `CSV-EXACT` after the same normalisation on non-numeric cells. |

The two path-normalising variants had nine and one caller respectively before
2026-11-30. Every one was a file holding predicted values, so normalising the
paths inside it was never enough to make an exact comparison hold; those tests
are on `JSON-SCHEMA` and `CSV-SCHEMA` now. Both remain for a file that carries
absolute paths and no sampled values. `canonicalize_workdir_paths` itself is
still in use, through `TEXT-MASKED` on `summary.txt`.

As of 2026-11-30 the exact strategies have thirteen live callers:
three `CSV-EXACT`, on `mpnn_cluster_counts.csv`, `qc_metadata.csv` and
`sequence_metadata.csv`; and ten `TEXT-EXACT`, on the staged FASTAs, the
effector template CIF, the true-interface residues, the MPNN corrected FASTA,
the QC report and one representative top FASTA. Three more calls sit in
`test_preprocessing.py` and `test_negsteer_cohort.py` behind skips, because
neither file is in the reference set that would feed it.

### For files a sampler reaches

These compare the shape and the rules, never the values. They live in
`helpers/contract_compare.py`.

| Strategy | Used for | What it checks |
|---|---|---|
| `CSV-SCHEMA` | CSVs of sampled values | Header names + order; per-column kind; optionally the row count and the set of identity-key tuples. No cell values. |
| `CSV-EXACT-EXCEPT` | A CSV where one column is sampled and the rest are not | `CSV-SCHEMA` on the file, then `CSV-EXACT` on every column except the ones named. |
| `JSON-SCHEMA` | JSONs of sampled values | Keys and leaf types. A **record** must have the reference's keys exactly; a **collection** (a list, or an object named in `map_paths` because its keys are data) is checked by element type only, since how many elements there are and which optional fields each carries is sampled. |
| `TEXT-MASKED` | Reports of sampled figures | Line-for-line equal once every free-standing number is masked. Digits inside an identifier, such as `design_42_seq_0`, are left alone. |
| `CSV-INVARIANT` | Any table, alongside a schema check | Per-column ranges, allowed sets, non-null, uniqueness, and sort order. Needs no reference file. A rule naming a column the file lacks fails rather than skipping. |
| `CSV-RECOMPUTED` | A derived column | The column equals what the producer's own function computes from the same row. Needs no reference file. This is what replaces exact comparison: it tests the arithmetic on whatever this run drew. |
| `PNG-RENDERED` | Every plot in the tier | Decodes; more than one colour, so a half-written canvas fails; the reference's exact pixel dimensions, which `figsize` and `dpi` fix. |
| `PNG-EXISTS` | Escape hatch | Both files exist and are non-empty. |

`PNG-PERCEPTUAL` (SSIM ≥ 0.95) is still in `helpers/png_compare.py` and is
used by no test in this tier. Every plot here draws sampled values, and on
2026-11-29 two of them scored 0.8356 and 0.9183 against a reference from a
different run with nothing wrong in either.

### Choosing one

Work out what fixes the file. If a sampler reaches its numbers, the reference
cannot pin them, so pin the shape with `CSV-SCHEMA` or `JSON-SCHEMA` and then
say what else must hold: a rule the producer guarantees (`CSV-INVARIANT`), or
the producer's own arithmetic re-run on this run's numbers
(`CSV-RECOMPUTED`, or a hand-written rebuild where the producer has no
importable function). Import the rule from `bin/` rather than copying it, so
the two cannot drift; `NON_GATING` in `bin/merge_orthogonal_metrics.py` was
promoted to a module constant for exactly that reason.

## Manual reference-update procedure

When a Phase 3+ change legitimately alters behavior (e.g. fixing the Stage 6 AF3 divergence), the reference set must be updated. The procedure is **fully manual** so each update is a deliberate decision, not an automated overwrite.

1. On Mac, run `pytest -m logic`. Confirm the pre-update state is green for everything that does not depend on the affected stage.
2. Sync the change to HPC and run the pipeline.
3. On HPC, run `pytest -m check_test_run` (with `RECEPTOR_OUTPUT_ROOT` pointing at the fresh run). Note which tests fail, and confirm the failures match the *expected* behavior change.
4. For each expected failure, manually copy the new output file from the HPC run into `tests/full_test_run/example_output_files/`, replacing the old reference.
5. Update `tests/full_test_run/example_output_files/README.md`:
   - Add an entry to a "Reference set change log" section noting the date, the Phase 3+ commit hash, the affected files, and a one-line summary of why the reference changed.
   - Update any file-description text that has changed (e.g. column added, field renamed).
6. Re-run `pytest -m check_test_run`. The previously-failing tests should now pass. Anything still failing is an unexpected regression and needs investigation before commit.
7. Commit the reference update and the README update together. Commit message format: `chore(reference): update for <commit hash> — <summary>`.

## Troubleshooting

- **"unknown marker" warnings.** All markers are registered in the root `pyproject.toml` under `[tool.pytest.ini_options].markers`. If you add a marker, register it there or pytest will fail under `--strict-markers`.
- **Tests skipped with "Reference root does not exist".** Either populate `tests/full_test_run/example_output_files/` (the data files are gitignored) or point `RECEPTOR_REF_ROOT` at a populated copy.
- **Tests skipped with "RECEPTOR_OUTPUT_ROOT is not set".** Expected on Mac: HPC-tier tests need a fresh pipeline run directory and have no useful default.
- **Comparator passes locally but fails on HPC round-trip.** This is *real* signal. The cause is either non-determinism not yet accounted for (e.g. an unset random seed), a Nextflow cache poisoning issue, or a comparator bug. The cache hashes the command string rather than the script content, so refactored scripts produce cached old outputs. Investigate before treating as a tolerance problem. Per plan §7.1, the response to repeated benign failures on a single column is a per-column tolerance override + Verification Queue entry, **not** a blanket loosening.
- **A plot test fails.** Every plot is on `PNG-RENDERED`, so a failure is one of three things and none of them is noise: the file did not decode, the figure is a single colour because the plot script raised part way, or `figsize`/`dpi` changed. The third is a legitimate change and wants a reference refresh; the first two are bugs.
