"""
tests/characterization/test_cross_summary_view.py
-------------------------------------------------
Local-unit tests for the CrossSummarySnapshot / CrossSummaryRow types
that provide a shallow typed view over cross_sequence_summary.csv.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import pytest

_BIN = Path(__file__).resolve().parents[2] / "bin"
if str(_BIN) not in sys.path:
    sys.path.insert(0, str(_BIN))

import cross_summary_view as csv_view  # noqa: E402
from design_cohort import DesignCohort  # noqa: E402


def _write_csv(path: Path, rows):
    fieldnames = list(rows[0].keys())
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow(r)


@pytest.mark.logic
def test_from_dict_typed_fields():
    row = {
        "mpnn_sequence": "design_1_seq_0",
        "row_type": "steered",
        "cross_tier": "A",
        "cross_composite_score": "0.812",
        "cross_rank_by_composite": "1",
        "cross_rank_by_ra_eff": "2",
        "within_sequence_rank": "0",
        "n_pass": "3",
        "n_seeds": "3",
        "outcome": "pose_holds",
        "outcome_reason": "no contamination",
        "run_one_runtime_sec": "1234.5",
        "extra_col": "leftover",
    }
    r = csv_view.CrossSummaryRow.from_dict(row)
    assert r.mpnn_sequence == "design_1_seq_0"
    assert r.cross_tier == "A"
    assert r.cross_composite_score == pytest.approx(0.812)
    assert r.n_pass == 3
    assert r.run_one_runtime_sec == pytest.approx(1234.5)
    assert r.extras == {"extra_col": "leftover"}


@pytest.mark.logic
def test_empty_fields_become_none():
    row = {
        "mpnn_sequence": "design_1_seq_0",
        "row_type": "steered",
        "cross_tier": "none",
        "cross_composite_score": "",
        "cross_rank_by_composite": "",
        "cross_rank_by_ra_eff": "",
        "within_sequence_rank": "",
        "n_pass": "",
        "n_seeds": "",
        "outcome": "",
        "outcome_reason": "",
        "run_one_runtime_sec": "",
    }
    r = csv_view.CrossSummaryRow.from_dict(row)
    assert r.cross_composite_score is None
    assert r.n_pass is None
    assert r.run_one_runtime_sec is None


@pytest.mark.logic
def test_snapshot_survivors_and_tier_breakdown(tmp_path: Path):
    rows = [
        {"mpnn_sequence": "design_1_seq_0", "row_type": "steered",
         "cross_tier": "A", "cross_composite_score": "0.9",
         "cross_rank_by_composite": "1", "cross_rank_by_ra_eff": "1",
         "within_sequence_rank": "0", "n_pass": "3", "n_seeds": "3",
         "outcome": "pose_holds", "outcome_reason": "",
         "run_one_runtime_sec": "100"},
        {"mpnn_sequence": "design_2_seq_0", "row_type": "steered",
         "cross_tier": "B", "cross_composite_score": "0.6",
         "cross_rank_by_composite": "2", "cross_rank_by_ra_eff": "2",
         "within_sequence_rank": "0", "n_pass": "2", "n_seeds": "3",
         "outcome": "pose_holds", "outcome_reason": "",
         "run_one_runtime_sec": "100"},
        {"mpnn_sequence": "design_3_seq_0", "row_type": "steered",
         "cross_tier": "none", "cross_composite_score": "",
         "cross_rank_by_composite": "", "cross_rank_by_ra_eff": "",
         "within_sequence_rank": "", "n_pass": "0", "n_seeds": "3",
         "outcome": "pose_collapses", "outcome_reason": "",
         "run_one_runtime_sec": "100"},
        {"mpnn_sequence": "ctrl_polyA", "row_type": "control_polyA",
         "cross_tier": "none", "cross_composite_score": "",
         "cross_rank_by_composite": "", "cross_rank_by_ra_eff": "",
         "within_sequence_rank": "", "n_pass": "0", "n_seeds": "3",
         "outcome": "", "outcome_reason": "",
         "run_one_runtime_sec": "50"},
    ]
    p = tmp_path / "cross_summary.csv"
    _write_csv(p, rows)

    snap = csv_view.CrossSummarySnapshot.from_csv(p)
    assert len(snap) == 4
    assert snap.n_steered() == 3
    assert snap.n_controls() == 1

    survivors = snap.survivors()
    assert {r.mpnn_sequence for r in survivors} == {
        "design_1_seq_0", "design_2_seq_0",
    }

    assert snap.tier_breakdown() == {"A": 1, "B": 1, "C": 0, "none": 1}

    ranked = snap.ranked_by_composite()
    assert [r.mpnn_sequence for r in ranked] == [
        "design_1_seq_0", "design_2_seq_0", "design_3_seq_0",
    ]


@pytest.mark.logic
def test_design_cohort_from_cross_summary_csv_returns_snapshot(tmp_path: Path):
    """DesignCohort.from_cross_summary_csv is the typed-snapshot path."""
    rows = [
        {"mpnn_sequence": "design_1_seq_0", "row_type": "steered",
         "cross_tier": "A", "cross_composite_score": "0.9",
         "cross_rank_by_composite": "1", "cross_rank_by_ra_eff": "1",
         "within_sequence_rank": "0", "n_pass": "3", "n_seeds": "3",
         "outcome": "pose_holds", "outcome_reason": "",
         "run_one_runtime_sec": "100"},
    ]
    p = tmp_path / "cross_summary.csv"
    _write_csv(p, rows)
    snap = DesignCohort.from_cross_summary_csv(p)
    assert isinstance(snap, csv_view.CrossSummarySnapshot)
    assert snap.get("design_1_seq_0") is not None
    assert snap.get("design_999_seq_0") is None


# ── Scalar coercion ──────────────────────────────────────────────────

@pytest.mark.parametrize(
    ("raw", "expected"),
    [(None, None), ("", None), ("0.812", 0.812), (0.5, 0.5),
     ("abc", None), ([], None)],
)
@pytest.mark.logic
def test_try_float_returns_none_for_anything_that_is_not_a_number(raw,
                                                                  expected):
    """Every column arrives as a string from csv.DictReader, and a metric the
    engine could not compute arrives as the empty string. A list stands in for
    the TypeError half of the except clause, which a CSV cell cannot reach."""
    assert csv_view._try_float(raw) == expected


@pytest.mark.parametrize(
    ("raw", "expected"),
    [(None, None), ("", None), ("3", 3), (4, 4), ("3.0", None), ("x", None),
     ([], None)],
)
@pytest.mark.logic
def test_try_int_refuses_a_float_string_rather_than_truncating(raw, expected):
    """int("3.0") raises, so a rank column written as a float reads back None
    rather than 3. That differs from orthogonal_metrics_plots._try_int, which
    falls through to float and truncates. cross_sequence_summary.py writes the
    rank and count columns as bare integers, so this stays as it is."""
    assert csv_view._try_int(raw) == expected


# ── Snapshot construction and iteration ──────────────────────────────

@pytest.mark.logic
def test_a_snapshot_built_from_a_list_freezes_its_rows_into_a_tuple():
    """The dataclass is frozen and declares `rows` as a tuple. Callers hand it
    a list, so __post_init__ converts rather than leaving a mutable sequence
    reachable through a record that claims to be read-only."""
    row = csv_view.CrossSummaryRow.from_dict(
        {"mpnn_sequence": "design_1_seq_0"})
    snap = csv_view.CrossSummarySnapshot(rows=[row])
    assert isinstance(snap.rows, tuple)
    assert snap.rows == (row,)
    # A tuple is adopted unchanged.
    assert csv_view.CrossSummarySnapshot(rows=(row,)).rows == (row,)


@pytest.mark.logic
def test_iterating_a_snapshot_yields_its_rows_in_file_order():
    """`for row in snapshot` is the documented access pattern, so __iter__ has
    to walk the stored rows rather than something sorted or filtered."""
    rows = [
        csv_view.CrossSummaryRow.from_dict({"mpnn_sequence": "design_9_seq_0"}),
        csv_view.CrossSummaryRow.from_dict({"mpnn_sequence": "design_1_seq_0"}),
    ]
    snap = csv_view.CrossSummarySnapshot(rows=tuple(rows))
    assert [r.mpnn_sequence for r in snap] == [
        "design_9_seq_0", "design_1_seq_0"]
    assert list(snap) == rows


# ── Row-set queries ──────────────────────────────────────────────────

def _snapshot(*specs):
    """One snapshot from (mpnn_sequence, row_type, cross_tier) triples."""
    return csv_view.CrossSummarySnapshot(rows=tuple(
        csv_view.CrossSummaryRow.from_dict(
            {"mpnn_sequence": name, "row_type": rt, "cross_tier": tier})
        for name, rt, tier in specs
    ))


@pytest.mark.logic
def test_control_rows_are_everything_whose_row_type_is_not_steered():
    """The split is not "steered vs control": it is steered vs everything else,
    so a row_type cross_sequence_summary.py has never written still lands in
    control_rows rather than falling out of both halves."""
    snap = _snapshot(
        ("design_1_seq_0", "steered", "A"),
        ("native_control", "control", "none"),
        ("design_2_seq_0", "polyA_control", "none"),
        ("design_3_seq_0", "something_new", "none"),
    )
    assert [r.mpnn_sequence for r in snap.steered_rows()] == ["design_1_seq_0"]
    assert [r.mpnn_sequence for r in snap.control_rows()] == [
        "native_control", "design_2_seq_0", "design_3_seq_0"]
    assert len(snap.steered_rows()) + len(snap.control_rows()) == len(snap)


@pytest.mark.logic
def test_by_tier_looks_only_at_steered_rows():
    """A control carrying a tier string is not a member of that tier. Controls
    are never ranked, so counting one as tier A would inflate the survivor
    count main.nf's control-miscalibration check reads back."""
    snap = _snapshot(
        ("design_1_seq_0", "steered", "A"),
        ("design_2_seq_0", "steered", "B"),
        ("native_control", "control", "A"),
    )
    assert [r.mpnn_sequence for r in snap.by_tier("A")] == ["design_1_seq_0"]
    assert [r.mpnn_sequence for r in snap.by_tier("B")] == ["design_2_seq_0"]
    assert snap.by_tier("C") == []


@pytest.mark.logic
def test_the_repr_states_the_steered_and_control_counts_and_the_source():
    """The snapshot is what an interactive session holds, so its repr is the
    one-line answer to "which CSV is this, and how big is the cohort?"."""
    snap = csv_view.CrossSummarySnapshot(
        rows=(csv_view.CrossSummaryRow.from_dict(
                  {"mpnn_sequence": "design_1_seq_0", "row_type": "steered"}),
              csv_view.CrossSummaryRow.from_dict(
                  {"mpnn_sequence": "native_control", "row_type": "control"})),
        source_csv=Path("/runs/cross_sequence_summary.csv"),
    )
    assert repr(snap) == (
        "CrossSummarySnapshot(n_steered=1, n_controls=1, "
        "source=/runs/cross_sequence_summary.csv)")
