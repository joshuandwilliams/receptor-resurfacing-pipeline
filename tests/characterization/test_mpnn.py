"""Stage 4 — ProteinMPNN cohort outputs.

Pins the consolidated outputs of ``modules/proteinmpnn.nf`` and the
sequence-QC/scoring chain that feeds Stage 5. The per-design ``mpnn/`` tree
contains intermediate per-design fixed-positions / FASTA artefacts; for
Wave 1 we pin the cohort-level files at ``sequences/`` (the consolidated
view), plus one representative per-design top-FASTA as a spot check.

The per-module fixture has two parent designs (design_0, design_28). Only
design_0's sequences pass QC and reach ``sequences/qc_fastas/`` and
``sequences/top_fastas/``; design_28's MPNN sequences are present in the
per-design ``mpnn/design_28/`` tree but are absent from the QC/top sets
(they did not survive ``bin/sequence_qc.py``). The representative spot
check therefore stays on ``design_0_seq_0``.

Producers:
- ``MPNN_CLUSTER`` → ``bin/cluster_sequences.py`` (mpnn_cluster_counts.csv)
- ``SEQUENCE_CORRECTION`` → ``bin/correct_mpnn_sequences.py`` (mpnn_corrected.fasta)
- ``SEQUENCE_QC`` → ``bin/sequence_qc.py`` (qc_metadata.csv, qc_report.txt, sequence_metadata.csv)
- ``MPNN_DESIGN_REGION_SCORE`` → ``bin/score_design_region.py`` (scored_metadata.csv)
- ``MPNN_SELECT_TOP`` → ``bin/select_top_sequences.py`` (top_metadata.csv, top_fastas/*.fasta)
"""
from __future__ import annotations

import csv
import re
from pathlib import Path

import pytest

from tests.characterization.helpers.contract_compare import (
    compare_csv_exact_except,
    compare_csv_schema,
)
from tests.characterization.helpers.csv_compare import compare_csv_exact
from tests.characterization.helpers.pathless_import import import_without_bin_on_path
from tests.characterization.helpers.text_compare import compare_text_exact

# design_region_score is ProteinMPNN's score_only, which averages over random
# decoding orders. Two runs on the same sequences gave 1.5131 and 1.5017 for
# the same row. Every other column in these two tables is reproducible.
SAMPLED = ["design_region_score"]

_HARNESS = Path(__file__).resolve().parents[1] / "proteinmpnn" / "test_proteinmpnn.nf"


def _harness_top_n() -> int:
    """params.mpnn_top_n as the harness sets it, read rather than copied."""
    m = re.search(r"^params\.mpnn_top_n\s*=\s*(\d+)", _HARNESS.read_text(), re.MULTILINE)
    assert m, f"params.mpnn_top_n not found in {_HARNESS}"
    return int(m.group(1))


@pytest.fixture
def ref(stage_reference_root):
    return stage_reference_root("proteinmpnn")


@pytest.fixture
def out(stage_output_root):
    return stage_output_root("proteinmpnn")


@pytest.mark.check_test_run
def test_mpnn_cluster_counts_from_cluster_sequences_py(ref, out):
    """bin/cluster_sequences.py — CSV-EXACT."""
    rel = "sequences/mpnn_cluster_counts.csv"
    compare_csv_exact(ref / rel, out / rel).assert_passed()


@pytest.mark.check_test_run
def test_mpnn_corrected_fasta_from_correct_mpnn_sequences_py(ref, out):
    """bin/correct_mpnn_sequences.py — TEXT-EXACT."""
    rel = "sequences/mpnn_corrected.fasta"
    compare_text_exact(ref / rel, out / rel).assert_passed()


@pytest.mark.check_test_run
def test_qc_metadata_from_sequence_qc_py(ref, out):
    """bin/sequence_qc.py — CSV-EXACT."""
    rel = "sequences/qc_metadata.csv"
    compare_csv_exact(ref / rel, out / rel).assert_passed()


@pytest.mark.check_test_run
def test_qc_report_from_sequence_qc_py(ref, out):
    """bin/sequence_qc.py — TEXT-EXACT."""
    rel = "sequences/qc_report.txt"
    compare_text_exact(ref / rel, out / rel).assert_passed()


@pytest.mark.check_test_run
def test_scored_metadata_from_score_design_region_py(ref, out):
    """bin/score_design_region.py — CSV-EXACT-EXCEPT design_region_score."""
    rel = "sequences/scored_metadata.csv"
    compare_csv_exact_except(ref / rel, out / rel, sampled_columns=SAMPLED).assert_passed()


@pytest.mark.check_test_run
def test_sequence_metadata_from_sequence_qc_py(ref, out):
    """bin/sequence_qc.py — CSV-EXACT."""
    rel = "sequences/sequence_metadata.csv"
    compare_csv_exact(ref / rel, out / rel).assert_passed()


@pytest.mark.check_test_run
def test_top_metadata_from_select_top_sequences_py(ref, out):
    """bin/mpnn_select_top.py — CSV-SCHEMA, then the selection recomputed.

    Which rows survive depends on design_region_score, which is sampled, so
    the reference cannot say which rows to expect. What it can say is the
    shape. The selection itself is then recomputed from this run's own
    scored_metadata.csv with the producer's own ``ranking_column`` and
    ``_score``, sorted and cut at the harness's ``mpnn_top_n``, exactly as
    ``main()`` does at bin/mpnn_select_top.py:91-93.
    """
    rel = "sequences/top_metadata.csv"
    compare_csv_schema(ref / rel, out / rel, row_count="any").assert_passed()

    select = import_without_bin_on_path("mpnn_select_top")
    with open(out / "sequences" / "scored_metadata.csv") as f:
        rows = list(csv.DictReader(f))
    column = select.ranking_column(rows)
    rows.sort(key=lambda r: select._score(r, column))
    expected = [(r["design"], r["seq"]) for r in rows[:_harness_top_n()]]

    with open(out / rel) as f:
        got = [(r["design"], r["seq"]) for r in csv.DictReader(f)]
    assert got == expected, (
        f"top_metadata.csv is not the top {_harness_top_n()} of scored_metadata.csv "
        f"ranked on {column!r}: wrote {got}, recomputed {expected}"
    )


@pytest.mark.check_test_run
def test_design_0_seq_0_top_fasta_from_select_top_sequences_py(ref, out):
    """bin/select_top_sequences.py — TEXT-EXACT (representative spot-check of top_fastas/)."""
    rel = "sequences/top_fastas/design_0_seq_0.fasta"
    compare_text_exact(ref / rel, out / rel).assert_passed()
