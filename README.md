# Receptor Resurfacing Pipeline <img src="docs/logo.png" align="right" height="120" alt="" />

[![Tests](https://github.com/joshuandwilliams/receptor-resurfacing-pipeline/actions/workflows/test.yml/badge.svg)](https://github.com/joshuandwilliams/receptor-resurfacing-pipeline/actions/workflows/test.yml)
[![Lint](https://github.com/joshuandwilliams/receptor-resurfacing-pipeline/actions/workflows/lint.yml/badge.svg)](https://github.com/joshuandwilliams/receptor-resurfacing-pipeline/actions/workflows/lint.yml)
[![Codecov test coverage](https://codecov.io/gh/joshuandwilliams/receptor-resurfacing-pipeline/graph/badge.svg)](https://app.codecov.io/gh/joshuandwilliams/receptor-resurfacing-pipeline)
![python](https://img.shields.io/badge/python-3.11-1e90ff?logo=python)
![nextflow](https://img.shields.io/badge/nextflow-25.10.4-0dc09d?logo=nextflow)

A Nextflow DSL2 pipeline for *de novo* binder design. It takes a docked
receptor–effector complex and redesigns the receptor surface around the
effector pose. The output is candidate binder sequences with quality metrics
from several orthogonal validators.

Negative steering of the Boltz-2 predictions is a separate repository,
[structure-negative-steering](https://github.com/joshuandwilliams/structure-negative-steering),
installed once per site and called as a tool.

## Where everything lives

This repository is the tool. Two siblings hold everything else:

| Repository | Holds |
|---|---|
| [`resurfacing-experiments`](https://github.com/joshuandwilliams/resurfacing-experiments) | the campaigns with their inputs and parameters, the twelve Chapter 5 analysis documents, and the working notes |
| [`structure-negative-steering`](https://github.com/joshuandwilliams/structure-negative-steering) | the negative-steering engine, installed per site and called as a tool |

The campaign run directories are in none of the three. They are roughly 4.5 GB
for the AVR-PikF campaign alone and have never been tracked. The analyses
resolve them through `$RECEPTOR_RUN_ROOT`.

## Status

Test coverage over `bin/` is **100%**, 0 statements uncovered of 7799, from
1954 tests in the `logic` tier. `pyproject.toml` gates on it, so a statement
added without a test fails CI.

It got there by building fixture run trees rather than by testing against a
real cluster directory. Each builder in `tests/characterization/` is handed
the answer and writes the input that must produce it. That answer is a stated
fact about the fixture, such as this effector sitting 4 A above the receptor,
this seed passing, or this sequence being tier A. A test that then disagrees is
a failure rather than a new blessed reference.

Forty-nine statements are excluded by `# pragma: no cover`, each with its
reason on the line. They are the `gemmi` and `matplotlib` import fallbacks for
packages the `test` extra installs, the container guards, and
a dozen defensive guards whose condition an earlier filter in the same function
has already excluded. None of them is reachable by any input.

The `check_test_run` tier is separate and is not in that figure. It asserts
against a finished pipeline run and needs `RECEPTOR_OUTPUT_ROOT`, a GPU and the
Singularity images, so CI deselects its 273 tests.

All work is on `main`. It is the only branch. The `phase4-impl` and
`remediation` branches were deleted once every one of their commits was on
`main`.

[`notes/codebase_remediation_plan.md`](https://github.com/joshuandwilliams/resurfacing-experiments/blob/main/notes/codebase_remediation_plan.md)
plans the remediation this codebase is going through.
[`notes/upstream_parity_plan.md`](https://github.com/joshuandwilliams/resurfacing-experiments/blob/main/notes/upstream_parity_plan.md) covers the
work to bring it in line with the engine repository.
[`docs/known_defects.md`](docs/known_defects.md) lists ten defects and ten
deliberate oddities that read like defects.  All ten defects were fixed on
2026-11-28, and the entries are kept because every committed campaign ran with
them, so a figure from an earlier run still carries whichever applied.  Each
is verified against the code and pinned by a test.

[`notes/SESSION_HANDOFF.md`](https://github.com/joshuandwilliams/resurfacing-experiments/blob/main/notes/SESSION_HANDOFF.md)
and
[`notes/remediation_state.md`](https://github.com/joshuandwilliams/resurfacing-experiments/blob/main/notes/remediation_state.md)
are per-session working documents rather than orientation. Both carry a
2026-05-14 date and describe an in-flight run, so read them for history, not
for current state.

## What the pipeline does

The input is PDB only. Branch B takes a single pre-docked complex PDB
(receptor + effector already positioned). Branch A takes two separate
monomer PDBs and docks them with the constraint-driven pose solver
before redesign.

### Branch A — pose solver input contract

When you supply `params.receptor_input` + `params.effector_input`,
each must be a **monomer PDB** (not a pre-aligned complex split into
chains). The constraint-driven pose solver
([`modules/pose_solver.nf`](modules/pose_solver.nf)) places the two
monomers into a compact, clash-free arrangement satisfying
user-supplied CA–CA pair restraints. That arrangement gives the design
stage a good starting point. Its job is **geometric placement**
only. Energetics are redesigned downstream, so the pose needs to be
geometrically sensible, not energetically optimal.

Branch A **requires** `params.pose_solver_pairs`: one or more
hard-pinned CA–CA contacts. Write them as space-separated,
chain-prefixed residue pairs, e.g. `"A73-B31 A71-B33 A8-B22"`, with an
optional `@distance` target per pair (e.g. `"A73-B48@4.5"`). `A`
is the receptor, `B` the effector. See the "Pose Solver" block in
[`params_example.yml`](params_example.yml) for the rest of the knobs
(exclusions, min/max pair distance, clash and contact cutoffs,
restart count, the differential-evolution toggle, and interpolation
weight).

An optional manual-pick checkpoint lets you inspect the solved pose
before the expensive design stages. Run with
`params.stop_after_pose_solve: true`, open
`${outdir}/pose_solver/solved_pose_posed.pdb` in ChimeraX, then resume
with `stop_after_pose_solve: false` (`-resume` reuses the solved pose).

From this complex, RFD4-Proteina co-designs candidate receptor backbones
and their sequences around the fixed effector pose: one attempt yields one
backbone and one sequence together, so the co-designed sequence is each
design's `seq_0` and `generation=inverse_folding` adds any further
sequences on the same backbone. Sequences are QC'd and ranked on
`contact_molecular_surface.contact_ms`, the interface packing area, where
higher is better. Each surviving sequence is then validated through a
negative-steering Boltz2 stage (cold-start prediction → identify
wrong-interface contacts → mutate → re-predict → revert
contamination → re-predict). That stage grades it into tiers
A/B/C/none.

Cohort survivors then pass through three orthogonal validators
(AlphaFold3 no-MSA, biophysical metrics, Rosetta InterfaceAnalyzer)
plus a per-row interface-metrics step (iRMSD, fnat, DockQ, weighted
Jaccard). The output is a ranked cohort table of candidate binder
sequences with their quality metrics.

For the full stage-by-stage breakdown, see
[`notes/inventory/04_functional_categorization.md`](https://github.com/joshuandwilliams/resurfacing-experiments/blob/main/notes/inventory/04_functional_categorization.md).
For domain vocabulary, see
[`notes/inventory/06_ubiquitous_language.md`](https://github.com/joshuandwilliams/resurfacing-experiments/blob/main/notes/inventory/06_ubiquitous_language.md).

## Repo layout

```
bin/         Pipeline scripts (Python, called from Nextflow processes)
modules/     Nextflow modules — one per pipeline stage
tests/       Per-module tests, characterization tests, reference data,
             and the curated fixtures each per-module test runs against
containers/  Singularity .def recipes; image + JDK symlinks (git-ignored) go here

scripts/     Everything run by hand: the two SLURM launchers, the site.conf
             loader, the cluster pre-flight check and the fixture-refresh
             helpers.  scripts/README.md indexes them.
main.nf      Top-level workflow
resample_mpnn.nf  Second workflow: re-sequence one existing design
nextflow.config   Per-process SLURM resources; partitions come from site.conf
params_example.yml   Annotated parameter starter
site.conf.example   Every site-specific setting; copy to the gitignored site.conf
```

## Your cluster

Nothing tracked here names a partition, a checkout path, a reference-data
location or an email address. Everything that would is in one file:

```bash
cp site.conf.example site.conf
$EDITOR site.conf
```

`scripts/site_conf.sh` loads it, and the launchers source that. A value already
in the environment beats site.conf, so a one-off override works without
editing the file. With no site.conf at all the partitions resolve to null and
jobs go to the cluster default. On most sites that is right for the CPU stages
and wrong for the GPU ones.

## Running the pipeline

The pipeline runs on HPC. The local Mac repo is for editing only.
Submit a run with:

```bash
sbatch scripts/run_pipeline.slurm.sh ./params_full_test.yml
```

Copy [`params_example.yml`](params_example.yml) as a starting point
for your own parameter file. It documents every parameter inline.
A reference small-scale params file lives at
[`tests/full_test_run/params_full_test.yml`](tests/full_test_run/params_full_test.yml).

## Running the tests

Three layers, each with a different cost and a different question it answers:

- **`pytest -m logic`** (Mac, fast). Tests the comparator framework itself, the helpers in `tests/characterization/helpers/` that pin reference outputs against fresh runs. Run on every commit during development.
- **Per-module Nextflow tests** (HPC, minutes per stage). Each `tests/<module>/test_<module>.nf` runs one pipeline stage end-to-end against a curated fixture in `tests/<module>/data/`. The fixtures are hand-picked from a discovery pipeline run to exercise every distinct path through that stage. Run them with the per-module wrappers, e.g. `sbatch tests/negative_steering/run_test_negative_steering.slurm.sh`. This is the primary characterization safety net during refactoring.
- **`pytest -m check_test_run`** (HPC, slow, 273 tests). Cohort-level characterization tests that pin output files from a fresh pipeline run against committed reference outputs. They are parametrized over each module's own curated fixture cohort (e.g. negative steering's spans the 8 distinct per-sequence outcome classes plus 2 controls), not a legacy sequence trio. Because RFD4-Proteina and Boltz-2 are unseeded, the comparisons check shape, invariants and recomputed arithmetic rather than exact values for anything downstream of a sampler.

```bash
# Local
pytest -m logic

# Per-module on HPC
sbatch tests/<module>/run_test_<module>.slurm.sh

# Cohort-level characterization on HPC
RECEPTOR_OUTPUT_ROOT=<run-output-dir> pytest -m check_test_run
```

See [`tests/characterization/README.md`](tests/characterization/README.md)
for the comparator framework, marker tiers, and how to update reference
outputs after intentional behaviour changes.
[`notes/inventory/14_phase_2_revision_per_module_tests.md`](https://github.com/joshuandwilliams/resurfacing-experiments/blob/main/notes/inventory/14_phase_2_revision_per_module_tests.md)
covers the per-module testing strategy in full.

## Where to look for what

| Question | Document |
|---|---|
| How does the pipeline work? | [`notes/inventory/04_functional_categorization.md`](https://github.com/joshuandwilliams/resurfacing-experiments/blob/main/notes/inventory/04_functional_categorization.md) |
| What does *\<term\>* mean? | [`notes/inventory/06_ubiquitous_language.md`](https://github.com/joshuandwilliams/resurfacing-experiments/blob/main/notes/inventory/06_ubiquitous_language.md) |
| Where is the remediation at? | [`notes/remediation_state.md`](https://github.com/joshuandwilliams/resurfacing-experiments/blob/main/notes/remediation_state.md) |
| What's the testing strategy? | [`notes/inventory/14_phase_2_revision_per_module_tests.md`](https://github.com/joshuandwilliams/resurfacing-experiments/blob/main/notes/inventory/14_phase_2_revision_per_module_tests.md) |
| Why these test fixtures? | [`notes/inventory/15_discovery_run_path_coverage.md`](https://github.com/joshuandwilliams/resurfacing-experiments/blob/main/notes/inventory/15_discovery_run_path_coverage.md) |
| How are containers built? | [`containers/README.md`](containers/README.md) |
| What are the known issues? | [`notes/inventory/05_findings.md`](https://github.com/joshuandwilliams/resurfacing-experiments/blob/main/notes/inventory/05_findings.md) |

## Developing on it

The `logic` tier runs anywhere Python does, with nothing installed beyond the
`test` extra:

```bash
pip install -e '.[test]'
pytest -m logic          # 2176 tests, no cluster, no container, no GPU
ruff check .
```

Coverage over `bin/` is gated at 100%, so a statement added without a test
fails the run. That tier is the fast feedback loop, and it is where a change
should be proved before anything is submitted to a cluster.

The `check_test_run` tier is the other half. It asserts against a finished
pipeline run and needs `RECEPTOR_OUTPUT_ROOT`, a GPU and the Singularity
images, so it is deselected by default and by CI. Each module under `tests/`
also carries its own `run_test_*.slurm.sh` for exercising one stage on a
cluster.

`containers/Dockerfile.test` builds the same environment CI uses, if you would
rather run the suite in a container than install the extra.

## License / contact

TODO — license not yet specified.

Maintainer: Joshua Williams (joshuandwilliams@outlook.com).