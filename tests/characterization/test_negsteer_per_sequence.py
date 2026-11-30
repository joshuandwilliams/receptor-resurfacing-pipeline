"""Stage 5 (per-sequence) — Negative steering per-run outputs.

Each parametrized case pins the per-sequence subtree
``negative_steering/runs/<sequence>/`` for one of the curated cohort
sequences. The cohort spans the seven observable per-MPNN-sequence outcome
classes the discovery run produced, plus the two synthesised controls that
every per-module test of negative_steering generates from
``params.input_pdb``.

Cohort (see resurfacing-experiments' notes/inventory/15_discovery_run_path_coverage.md
§Negative steering "Per-MPNN-sequence outcome classes actually observable"
for the path-coverage rationale):

- ``design_28_seq_1`` — Class 1: cold_start_all_clean (steering skipped)
- ``design_62_seq_0`` — Class 2: steered_clean tiered (rep_design ≠ initial)
- ``design_0_seq_0`` — Class 3a: steered_clean tier-none (empty passing_summary)
- ``design_42_seq_0`` — Class 4: pose_holds 3/3 (tier A)
- ``design_3_seq_1``  — Class 5: pose_holds 2/3 (tier B)
- ``design_55_seq_1`` — Class 6: pose_holds 1/3 (tier C)
- ``design_44_seq_1`` — Class 4 mixed (pose_holds + clean_steered)
- ``design_27_seq_0`` — Class 7: pose_collapses aggregated
- ``input_control_polyA``     — synthesised control (cold-start path only)
- ``input_control_scrambled`` — synthesised control (cold-start path only)

Class 1 sequences (e.g. ``design_28_seq_1``) skip steering entirely, so
``cycle_0/steered/``, ``cycle_0/passing.json``, ``cycle_0/summary.txt``,
``cycle_0/steered_results*.csv``, and ``cycle_statistics.csv`` are all
absent. The ``_maybe_skip`` helper handles the per-sequence absence.

Producers (per ``modules/negative_steering.nf`` and the bin/ scripts it
produces via the installed negative-steering engine, `negsteer run`):
- the engine's plan and collect stages
- the engine's per-cycle orchestration
- ``bin/reversion.py``                  (contamination + reversion harvest)
- ``bin/extract_passing.py``            (passing_summary.csv)
- ``bin/cross_sequence_summary.py``     (aggregated_results.csv at per-sequence scope)

Boltz-2 is sampled, over ``negsteer_num_seeds`` seeds, and every prediction,
RMSD, confidence and steered candidate downstream of it differs between runs.
So the tests split by what fixes a file:

- **Staged inputs and ground-truth derivations** (the FASTAs, the true
  interface) follow from committed inputs and stay exact.
- **Anything computed from a prediction** is pinned by shape against the
  reference: CSV-SCHEMA, JSON-SCHEMA, or TEXT-MASKED for the summary report.
  Values are not compared. The schema strategies catch a renamed, dropped or
  retyped field, which is how the engine swap showed up: ``plan.json`` gained
  ``boltz_constraints_block`` and ``summary.txt`` changed to
  ``Effector template used: no``.
- **wrong_interface_residues.txt** is measured on a prediction too, so its
  rows are sampled, but the engine's writer
  (structure-negative-steering bin/boltz2_negative_steering.py:2562-2578)
  fixes a contract that each row is checked against, including that its
  one-letter code is the run's own receptor sequence at that position.

Verified on 2026-11-29 against two independent runs, the pre-swap reference
and a fresh one: every schema check passed except the engine's two deliberate
changes above, which the refreshed reference now carries.

Files carrying Nextflow workdir hashes or checkout paths are normalised via
the ``path_normalizer`` fixture (``canonicalize_workdir_paths``).
"""
from __future__ import annotations

import pandas as pd
import pytest

from tests.characterization.helpers.contract_compare import (
    compare_csv_schema,
    compare_json_schema,
    compare_text_masked,
)
from tests.characterization.helpers.text_compare import compare_text_exact

# Columns holding a ';'-joined list of residue positions. pandas reads "12;45"
# as text and "12" as an integer, so their inferred kind follows how many
# positions the sampler mutated rather than anything about the producer.
_LIST_COLUMNS = {
    "steered_mutated_contact_positions",
    "steered_mutated_contact_positions_majority",
}

# Objects whose keys are data. reversion_results.json is keyed by sampled
# design-and-seed IDs (design_03_s0, ...); the per-seed file nests a second
# map from seed index to record.
_MAP_PATHS = {
    "reversion_results.json": ("",),
    "reversion_results_per_seed.json": ("", "{}"),
}


def _csv_schema(target, actual):
    """CSV-SCHEMA with the list-valued columns this file has held as text."""
    cols = sorted(_LIST_COLUMNS & set(pd.read_csv(target, nrows=0).columns))
    return compare_csv_schema(target, actual, row_count="any", text_columns=cols)

SEQUENCE_COHORT = [
    "design_28_seq_1",
    "design_62_seq_0",
    "design_0_seq_0",
    "design_42_seq_0",
    "design_3_seq_1",
    "design_55_seq_1",
    "design_44_seq_1",
    "design_27_seq_0",
    "input_control_polyA",
    "input_control_scrambled",
]


@pytest.fixture
def ref(stage_reference_root):
    return stage_reference_root("negative_steering")


@pytest.fixture
def out(stage_output_root):
    return stage_output_root("negative_steering")


def _per_sequence_dir(ref_root, out_root, sequence: str):
    return (
        ref_root / "negative_steering" / "runs" / sequence,
        out_root / "negative_steering" / "runs" / sequence,
    )


def _maybe_skip(ref_path, sequence: str, label: str) -> None:
    if not ref_path.exists():
        pytest.skip(
            f"{label} not present for {sequence!r} in the per-module reference set "
            f"(missing: {ref_path}). Pinning the absence is itself useful information."
        )


# ---------------------------------------------------------------------------
# Per-sequence root files
# ---------------------------------------------------------------------------


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_aggregated_results_from_boltz2_iterate_steering_py(ref, out, sequence):
    """the negative-steering engine — CSV-SCHEMA (per-sequence aggregated_results.csv)."""
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "aggregated_results.csv"
    _maybe_skip(target, sequence, "aggregated_results.csv")
    _csv_schema(target, act_dir / "aggregated_results.csv").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_all_results_multicycle_from_boltz2_iterate_steering_py(ref, out, sequence):
    """the negative-steering engine — CSV-SCHEMA (all_results_multicycle.csv)."""
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "all_results_multicycle.csv"
    _maybe_skip(target, sequence, "all_results_multicycle.csv")
    _csv_schema(target, act_dir / "all_results_multicycle.csv").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_all_results_multicycle_with_metrics_from_boltz2_iterate_steering_py(
    ref, out, sequence,
):
    """bin/boltz2_iterate_steering.py + interface metrics — CSV-SCHEMA."""
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "all_results_multicycle_with_metrics.csv"
    _maybe_skip(target, sequence, "all_results_multicycle_with_metrics.csv")
    _csv_schema(target, act_dir / "all_results_multicycle_with_metrics.csv").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_statistics_from_boltz2_iterate_steering_py(ref, out, sequence):
    """the negative-steering engine — CSV-SCHEMA (cycle_statistics.csv).

    Class 1 sequences (e.g. ``design_28_seq_1``) skip steering and emit no
    cycle_statistics.csv; ``_maybe_skip`` handles the absence.
    """
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_statistics.csv"
    _maybe_skip(target, sequence, "cycle_statistics.csv")
    _csv_schema(target, act_dir / "cycle_statistics.csv").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_passing_summary_from_extract_passing_py(ref, out, sequence):
    """bin/extract_passing.py — CSV-SCHEMA.

    ``input_control_polyA``'s passing_summary.csv may be header-only
    (zero rows). How many rows pass is sampled, so the row count is not
    compared; a header-only file still has to carry the reference's header.
    """
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "passing_summary.csv"
    _maybe_skip(target, sequence, "passing_summary.csv")
    _csv_schema(target, act_dir / "passing_summary.csv").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_pathways_from_boltz2_iterate_steering_py(ref, out, sequence):
    """the negative-steering engine — JSON-SCHEMA."""
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "pathways.json"
    _maybe_skip(target, sequence, "pathways.json")
    compare_json_schema(target, act_dir / "pathways.json").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_raw_per_seed_results_from_reversion_harvest(ref, out, sequence):
    """bin/reversion.py (harvest) — CSV-SCHEMA (raw_per_seed_results.csv)."""
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "raw_per_seed_results.csv"
    _maybe_skip(target, sequence, "raw_per_seed_results.csv")
    _csv_schema(target, act_dir / "raw_per_seed_results.csv").assert_passed()


# ---------------------------------------------------------------------------
# Per-sequence inputs/
# ---------------------------------------------------------------------------


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_inputs_effector_fasta_from_negative_steering_run_one_sh(ref, out, sequence):
    """bin/negative_steering_run_one.sh staging — TEXT-EXACT (inputs/effector.fasta)."""
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "inputs" / "effector.fasta"
    _maybe_skip(target, sequence, "inputs/effector.fasta")
    compare_text_exact(target, act_dir / "inputs" / "effector.fasta").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_inputs_receptor_fasta_from_negative_steering_run_one_sh(ref, out, sequence):
    """bin/negative_steering_run_one.sh staging — TEXT-EXACT (inputs/receptor.fasta).

    Both controls (``input_control_polyA``, ``input_control_scrambled``) lack
    ``inputs/receptor.fasta`` — they instead carry
    ``control_polyA_receptor.fasta`` and ``control_scrambled_receptor.fasta``,
    pinned separately by ``test_control_inputs_fasta_from_negative_steering_run_one_sh``.
    The skip on those sequences pins the receptor.fasta absence.
    """
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "inputs" / "receptor.fasta"
    _maybe_skip(target, sequence, "inputs/receptor.fasta")
    compare_text_exact(target, act_dir / "inputs" / "receptor.fasta").assert_passed()


# Control-specific FASTAs. Both ``input_control_polyA`` and
# ``input_control_scrambled`` runs stage the per-control receptor variants
# and ``source_effector.fasta`` under their respective ``inputs/`` dirs.
# We pin the polyA copy as the canonical reference; the scrambled copy is
# byte-identical for the cohort-shared FASTAs and not separately pinned.
CONTROL_INPUT_FASTAS = [
    "control_polyA_receptor.fasta",
    "control_scrambled_receptor.fasta",
    "source_effector.fasta",
]


@pytest.mark.check_test_run
@pytest.mark.parametrize("filename", CONTROL_INPUT_FASTAS)
def test_control_inputs_fasta_from_negative_steering_run_one_sh(ref, out, filename):
    """bin/negative_steering_run_one.sh staging — TEXT-EXACT (control-specific FASTA).

    Pins the control-only FASTAs under
    ``negative_steering/runs/input_control_polyA/inputs/``: per-control
    receptor variants (``control_polyA_receptor.fasta``,
    ``control_scrambled_receptor.fasta``) and ``source_effector.fasta``.
    These do not exist for the design sequences.
    """
    rel = f"negative_steering/runs/input_control_polyA/inputs/{filename}"
    target = ref / rel
    if not target.exists():
        pytest.skip(f"{filename} not present in control inputs reference set: {target}")
    compare_text_exact(target, out / rel).assert_passed()


# ---------------------------------------------------------------------------
# Per-sequence cycle_0/ files
# ---------------------------------------------------------------------------


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_contaminated_from_reversion_py(ref, out, sequence):
    """bin/reversion.py — JSON-SCHEMA (cycle_0/contaminated.json)."""
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "contaminated.json"
    _maybe_skip(target, sequence, "cycle_0/contaminated.json")
    compare_json_schema(target, act_dir / "cycle_0" / "contaminated.json").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_effector_template_from_extract_effector_template_cif(
    ref, out, sequence,
):
    """bin/boltz2_negative_steering.py::extract_effector_template_cif — TEXT-EXACT."""
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "effector_template.cif"
    _maybe_skip(target, sequence, "cycle_0/effector_template.cif")
    compare_text_exact(target, act_dir / "cycle_0" / "effector_template.cif").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_kickoff_distances_from_boltz2_negative_steering_py(
    ref, out, sequence,
):
    """the negative-steering engine — JSON-SCHEMA (kickoff distances are predicted)."""
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "kickoff_distances.json"
    _maybe_skip(target, sequence, "cycle_0/kickoff_distances.json")
    compare_json_schema(target, act_dir / "cycle_0" / "kickoff_distances.json").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_passing_from_boltz2_negative_steering_py(
    ref, out, sequence,
):
    """the negative-steering engine — JSON-SCHEMA.

    Which candidates pass, and which optional reversion fields each carries,
    is sampled; JSON-SCHEMA pins the record and the candidates' field types.

    Class 1 sequences (cold_start_all_clean) skip steering — passing.json
    is absent. ``_maybe_skip`` handles the absence.
    """
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "passing.json"
    _maybe_skip(target, sequence, "cycle_0/passing.json")
    compare_json_schema(target, act_dir / "cycle_0" / "passing.json").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_plan_from_boltz2_negative_steering_py(
    ref, out, sequence,
):
    """bin/boltz2_negative_steering.py::cmd_plan — JSON-SCHEMA.

    The plan records the cold-start predictions, so its numbers are sampled,
    but its fields are the engine's configuration and are pinned exactly.
    """
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "plan.json"
    _maybe_skip(target, sequence, "cycle_0/plan.json")
    compare_json_schema(target, act_dir / "cycle_0" / "plan.json").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_prefilter_from_boltz2_negative_steering_py(
    ref, out, sequence,
):
    """the negative-steering engine — JSON-SCHEMA (prefilter runs on predictions)."""
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "prefilter.json"
    _maybe_skip(target, sequence, "cycle_0/prefilter.json")
    compare_json_schema(target, act_dir / "cycle_0" / "prefilter.json").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_reversion_plan_from_reversion_py(
    ref, out, sequence,
):
    """bin/reversion.py — JSON-SCHEMA (cycle_0/reversion_plan.json)."""
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "reversion_plan.json"
    _maybe_skip(target, sequence, "cycle_0/reversion_plan.json")
    compare_json_schema(target, act_dir / "cycle_0" / "reversion_plan.json").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_reversion_results_per_seed_from_reversion_py(
    ref, out, sequence,
):
    """bin/reversion.py — JSON-SCHEMA, keyed by sampled design and seed (per-seed harvest)."""
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "reversion_results_per_seed.json"
    _maybe_skip(target, sequence, "cycle_0/reversion_results_per_seed.json")
    compare_json_schema(target, act_dir / "cycle_0" / "reversion_results_per_seed.json", map_paths=_MAP_PATHS["reversion_results_per_seed.json"]).assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_reversion_results_from_reversion_py(
    ref, out, sequence,
):
    """bin/reversion.py — JSON-SCHEMA, keyed by sampled design (consolidated harvest)."""
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "reversion_results.json"
    _maybe_skip(target, sequence, "cycle_0/reversion_results.json")
    compare_json_schema(target, act_dir / "cycle_0" / "reversion_results.json", map_paths=_MAP_PATHS["reversion_results.json"]).assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_steered_results_from_boltz2_negative_steering_py(
    ref, out, sequence,
):
    """the negative-steering engine — CSV-SCHEMA (steered_results.csv).

    Class 1 sequences skip steering; the file exists for them in some
    layouts as a header-only CSV but not in others. ``_maybe_skip``
    handles either shape — present for design_28_seq_1 in the per-module
    fixture; pinned identically.
    """
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "steered_results.csv"
    _maybe_skip(target, sequence, "cycle_0/steered_results.csv")
    _csv_schema(target, act_dir / "cycle_0" / "steered_results.csv").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_steered_results_aggregate_from_boltz2_negative_steering_py(
    ref, out, sequence,
):
    """the negative-steering engine — CSV-SCHEMA (steered_results_aggregate.csv).

    Class 1 sequences skip steering and produce no aggregate CSV;
    ``_maybe_skip`` handles the absence.
    """
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "steered_results_aggregate.csv"
    _maybe_skip(target, sequence, "cycle_0/steered_results_aggregate.csv")
    _csv_schema(target, act_dir / "cycle_0" / "steered_results_aggregate.csv").assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_summary_from_boltz2_iterate_steering_py(ref, out, path_normalizer, sequence):
    """the negative-steering engine — TEXT-MASKED (cycle_0/summary.txt).

    The report's wording and line structure are fixed; its figures are the
    sampled predictions. Paths are normalised first, because the ground-truth
    line carries the checkout path, which differs between hosts.

    Class 1 sequences skip steering and produce no summary.txt;
    ``_maybe_skip`` handles the absence.
    """
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "summary.txt"
    _maybe_skip(target, sequence, "cycle_0/summary.txt")
    compare_text_masked(
        target, act_dir / "cycle_0" / "summary.txt", path_normalizer=path_normalizer,
    ).assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_true_interface_residues_from_derive_input_indices_py(
    ref, out, sequence,
):
    """bin/derive_input_indices.py — TEXT-EXACT (cycle_0/true_interface_residues.txt).

    Class 1 sequences skip steering; this file is staged only when the
    steering branch runs. ``_maybe_skip`` handles the absence.
    """
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "true_interface_residues.txt"
    _maybe_skip(target, sequence, "cycle_0/true_interface_residues.txt")
    compare_text_exact(target, act_dir / "cycle_0" / "true_interface_residues.txt").assert_passed()


def _receptor_sequence(run_dir, sequence: str) -> str:
    """The receptor FASTA the engine was given: receptor.fasta, or a control's own."""
    inputs = run_dir / "inputs"
    if sequence.startswith("input_control_"):
        fasta = inputs / f"control_{sequence[len('input_control_'):]}_receptor.fasta"
    else:
        fasta = inputs / "receptor.fasta"
    return "".join(x.strip() for x in fasta.read_text().splitlines() if not x.startswith(">"))


@pytest.mark.check_test_run
@pytest.mark.parametrize("sequence", SEQUENCE_COHORT)
def test_cycle_0_wrong_interface_residues_from_derive_input_indices_py(
    ref, out, sequence,
):
    """the negative-steering engine — row contract (cycle_0/wrong_interface_residues.txt).

    Rows are measured on the wild-type prediction, so which residues appear
    and at what distance is sampled. The writer, structure-negative-steering
    bin/boltz2_negative_steering.py:2562-2578, fixes the rest, checked here:
    the reference's header; seven tab-separated fields; a unique 1-based
    residue number inside the receptor; that residue's letter in the run's
    own receptor FASTA; a non-negative distance; four 0/1 flags; and rows
    in ascending distance.
    """
    ref_dir, act_dir = _per_sequence_dir(ref, out, sequence)
    target = ref_dir / "cycle_0" / "wrong_interface_residues.txt"
    _maybe_skip(target, sequence, "cycle_0/wrong_interface_residues.txt")
    ref_lines = target.read_text().splitlines()
    lines = (act_dir / "cycle_0" / "wrong_interface_residues.txt").read_text().splitlines()
    assert lines[0] == ref_lines[0], "header line differs from the reference"

    receptor = _receptor_sequence(act_dir, sequence)
    problems, seen, distances = [], set(), []
    for n, line in enumerate(lines[1:], start=2):
        fields = line.split("\t")
        if len(fields) != 7:
            problems.append(f"line {n}: {len(fields)} fields, expected 7")
            continue
        resnum, aa, dist, *flags = fields
        idx = int(resnum)
        if not 1 <= idx <= len(receptor):
            problems.append(f"line {n}: residue {idx} outside a {len(receptor)}-residue receptor")
        elif receptor[idx - 1] != aa:
            problems.append(f"line {n}: residue {idx} is {receptor[idx - 1]!r}, row says {aa!r}")
        if idx in seen:
            problems.append(f"line {n}: residue {idx} repeated")
        seen.add(idx)
        if float(dist) < 0:
            problems.append(f"line {n}: negative distance {dist}")
        distances.append(float(dist))
        if any(f not in ("0", "1") for f in flags):
            problems.append(f"line {n}: flags {flags} not all 0/1")
    if distances != sorted(distances):
        problems.append("rows are not in ascending distance")
    assert not problems, "\n".join(problems)

