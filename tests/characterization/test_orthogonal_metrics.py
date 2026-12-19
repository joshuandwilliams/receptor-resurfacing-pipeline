"""Stage 6 — Orthogonal metrics.

Pins the cohort-level orthogonal-metrics outputs for the survivors that
passed Stage 5. Per-survivor summary CSVs (``af3_nomsa/<seq>/af3_nomsa_summary.csv``,
``biophysical/<seq>/biophysical_summary.csv``, ``rosetta/<seq>/rosetta_summary.csv``)
are *not* pinned individually in Wave 1 — they are captured indirectly by
``survivors_with_orthogonal_metrics.csv`` (which merges them via
``bin/merge_orthogonal_metrics.py``).

The per-module orthogonal_metrics test on the curated fixture only ran
NEGSTEER_INTERFACE_METRICS, EXTRACT_SURVIVOR_MANIFEST, and AF3_SETUP_DB —
the AF3/biophysical/rosetta streams need GPU resources that the per-module
test node does not provide. As a result,
``orthogonal_metrics/survivors_with_orthogonal_metrics.csv`` is absent from
the per-module reference set; the test for it skips with a clear message
and remains as a placeholder for when the reference set is extended.

NEGSTEER_INTERFACE_METRICS publishes its output back into
``negative_steering/cross_sequence_summary_with_interface_metrics.csv``
(the per-module orthogonal_metrics test runs the merge with negsteer
inputs). That file therefore appears under this stage's reference root
even though its publish prefix says ``negative_steering/``.

Producers:
- ``EXTRACT_SURVIVOR_MANIFEST`` → ``bin/extract_survivor_manifest.py``
  (survivor_manifest.csv)
- ``NEGSTEER_INTERFACE_METRICS`` → ``bin/compute_interface_metrics.py``
  (cross_sequence_summary_with_interface_metrics.csv — published under
  negative_steering/ prefix)
- ``NEGSTEER_ORTHOGONAL_METRICS`` → ``bin/merge_orthogonal_metrics.py``
  (survivors_with_orthogonal_metrics.csv — absent from the per-module
  fixture; pin will activate once AF3/biophys/rosetta streams run)

Both files contain absolute Nextflow workdir/results paths in cells. The
shared ``compare_csv_exact_modulo_paths`` helper applies
``canonicalize_workdir_paths`` to every string cell before comparison —
analogous to JSON-MODULO-PATHS for CSVs. Plan §2.6 flagged this exact need.
"""
from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

import pytest

from tests.characterization.helpers.contract_compare import (
    check_csv_invariants,
    check_csv_recomputed,
    compare_csv_schema,
)

# bin/ on the path, the idiom test_orthogonal_merge_and_collect.py uses. These
# two modules import no sibling, so the pathless loader does not apply.
_BIN = Path(__file__).resolve().parents[2] / "bin"
if str(_BIN) not in sys.path:
    sys.path.insert(0, str(_BIN))

import extract_survivor_manifest as esm  # noqa: E402
import merge_orthogonal_metrics as mom  # noqa: E402


@pytest.fixture
def ref(stage_reference_root):
    return stage_reference_root("orthogonal_metrics")


@pytest.fixture
def out(stage_output_root):
    return stage_output_root("orthogonal_metrics")


_HARNESS = Path(__file__).resolve().parents[1] / "orthogonal_metrics" / "test_orthogonal_metrics.nf"


def _harness_thresholds() -> dict:
    """The four orthogonal thresholds as the harness sets them, read not copied."""
    text = _HARNESS.read_text()
    out = {}
    for name in ("sc_min", "bsa_min", "plddt_min", "af3_ra_max"):
        m = re.search(rf"^params\.orthogonal_filter_{name}\s*=\s*([\d.]+)", text, re.MULTILINE)
        assert m, f"params.orthogonal_filter_{name} not found in {_HARNESS}"
        out[name] = float(m.group(1))
    return out


# ``canonical_pdb_abs`` is always
# ``<outdir>/negative_steering/runs/<sequence>/...`` (the producer reads it
# out of that sequence's plan.json), so the outdir the run addressed itself
# by is recoverable from any row.
_CANONICAL_PDB_ANCHOR = "/negative_steering/runs/"


def _stamped_output_root(rows) -> Path | None:
    """The output root the run stamped into its own manifest, or None."""
    for row in rows:
        raw = row.get("canonical_pdb_abs", "")
        idx = raw.find(_CANONICAL_PDB_ANCHOR)
        if idx > 0:
            return Path(raw[:idx])
    return None


@pytest.mark.check_test_run
def test_survivor_manifest_from_extract_survivor_manifest_py(ref, out, path_normalizer):
    """bin/extract_survivor_manifest.py — CSV-SCHEMA, then every path resolves.

    Which survivors reach the manifest depends on which sequences passed
    negative steering, which is sampled, and the three path columns carry the
    checkout and workdir of whichever host ran it. What the producer
    guarantees is that each row names a file that existed when it ran, and two
    sequences read out of the canonical PDB
    (bin/extract_survivor_manifest.py:205-250).

    The paths go through the producer's own ``_remap_repo_path``, which is how
    the script itself resolves a path stamped on another host. Requiring the
    raw absolute path to exist would assert where the run happened rather than
    what the producer wrote.

    The path half of the check needs the host that ran the pipeline. Two of
    the three columns name files that are never published into the output
    tree: ``ground_truth_abs`` is the split design PDB inside RFD4_FILTER's
    Nextflow workdir, and ``canonical_pdb_abs`` is a prediction under
    ``negative_steering/runs/`` as the run itself addressed it. Read the same
    run through a different absolute prefix -- the SMB mount of group scratch
    on a laptop, say, where the cluster's ``/jic/scratch`` arrives somewhere
    else entirely -- and every stamped path is foreign by construction, with
    nothing wrong with any of them. That case is detected from the data rather
    than guessed at: the prefix the producer stamped is recoverable from the
    path itself, and compared with the prefix this run tree was reached by.
    The schema, invariant and sequence checks run either way.
    """
    rel = "orthogonal_metrics/survivor_manifest.csv"
    compare_csv_schema(ref / rel, out / rel, row_count="any").assert_passed()
    check_csv_invariants(
        out / rel,
        not_null=["seq_name", "canonical_pdb_abs", "ground_truth_abs",
                  "effector_template_cif_abs", "receptor_seq", "effector_seq"],
        unique=["seq_name"],
        row_count="nonempty",
    ).assert_passed()

    with open(out / rel) as f:
        rows = list(csv.DictReader(f))

    problems = []
    for row in rows:
        for col in ("receptor_seq", "effector_seq"):
            if not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWYX]+", row[col]):
                problems.append(f"{row['seq_name']}: {col} is not a protein sequence")

    stamped = _stamped_output_root(rows)
    if stamped is not None and stamped != out.resolve():
        assert not problems, "\n".join(problems)
        pytest.skip(
            "the run stamped its paths under "
            f"{stamped}, and this run tree was reached as {out.resolve()}, so "
            "canonical_pdb_abs and ground_truth_abs name files that cannot "
            "resolve from here. Run the tier on the host that produced the "
            "run to check them."
        )

    for row in rows:
        for col in ("canonical_pdb_abs", "ground_truth_abs", "effector_template_cif_abs"):
            if Path(row[col]).is_file():
                continue
            if esm._remap_repo_path(row[col]) is None:
                problems.append(
                    f"{row['seq_name']}: {col} resolves neither on this host nor "
                    f"under this checkout: {row[col]}"
                )
    assert not problems, "\n".join(problems)


@pytest.mark.check_test_run
def test_cross_sequence_summary_with_interface_metrics_from_compute_interface_metrics_py(
    ref, out,
):
    """bin/compute_interface_metrics.py — CSV-SCHEMA on the extended cohort table.

    NEGSTEER_INTERFACE_METRICS publishes under the ``negative_steering/``
    prefix even though the producer runs as part of the orthogonal_metrics
    per-module test. The reference set lives at this stage's root.

    The row set is not pinned, for the reason given at length in
    test_negsteer_cohort.py::test_cross_sequence_summary_from_aggregate: this
    file is that one with the P0-29 interface columns appended, so its cohort
    is sampled in exactly the same way.
    """
    rel = "negative_steering/cross_sequence_summary_with_interface_metrics.csv"
    target = ref / rel
    if not target.exists():
        pytest.skip(
            f"absent from per-module reference set ({target}); "
            "NEGSTEER_INTERFACE_METRICS did not publish under this prefix."
        )
    compare_csv_schema(target, out / rel, row_count="nonempty").assert_passed()


@pytest.mark.check_test_run
def test_survivors_with_orthogonal_metrics_from_merge_orthogonal_metrics_py(
    ref, out, path_normalizer,
):
    """bin/merge_orthogonal_metrics.py — CSV-SCHEMA, then the gate recomputed.

    First produced on 2026-11-29: until then AF3_NOMSA_ON_SURVIVORS never
    reached a GPU node in this harness, so this file did not exist and the
    test was a placeholder that skipped.

    Every metric here is measured on a prediction, so the values are sampled.
    What the producer fixes is which flags gate: ``passes_orthogonal_filters``
    is 1 exactly when no flag outside ``NON_GATING`` is present
    (bin/merge_orthogonal_metrics.py:160-166), so AF3 and interface pLDDT are
    informational. That is recomputed per row from the row's own flags.
    """
    rel = "orthogonal_metrics/survivors_with_orthogonal_metrics.csv"
    target = ref / rel
    if not target.exists():
        pytest.skip(f"absent from per-module reference set ({target}).")
    compare_csv_schema(target, out / rel, row_count="any").assert_passed()
    check_csv_invariants(
        out / rel,
        allowed={"passes_orthogonal_filters": [0, 1]},
        not_null=["mpnn_sequence", "passes_orthogonal_filters"],
        unique=["mpnn_sequence"],
        row_count="nonempty",
    ).assert_passed()

    def gate(row):
        flags = [f for f in (row["orthogonal_flags"] or "").split(",") if f]
        return 0 if [f for f in flags if not f.startswith(mom.NON_GATING)] else 1

    check_csv_recomputed(
        out / rel, column="passes_orthogonal_filters", recompute=gate,
    ).assert_passed()

    # The informational flags must never be the reason a row fails.
    with open(out / rel) as f:
        for row in csv.DictReader(f):
            flags = [x for x in (row["orthogonal_flags"] or "").split(",") if x]
            if flags and all(x.startswith(mom.NON_GATING) for x in flags):
                assert row["passes_orthogonal_filters"] == "1", (
                    f"{row['mpnn_sequence']} carries only informational flags "
                    f"{flags} and was still failed"
                )
