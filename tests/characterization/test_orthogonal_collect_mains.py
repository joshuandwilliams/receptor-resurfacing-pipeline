"""Drive the orthogonal merge end to end.

This file also covered the design-path Rosetta score collector, which the
RFD4-Proteina swap deleted: that stage scored a polyvaline RFdiffusion
backbone, and RFD4 emits all-atom structures with real sequences, so the
gate it applied no longer describes anything. What is left is `main()` for
the merge, and the sixteen columns it appends.

The merge drops nothing. Every input row is written out, and a survivor with no
summary CSV behind it comes out flagged `sc_missing,bsa_missing` and gated,
because a missing Rosetta run is not evidence that the design was good.
"""
from __future__ import annotations

import csv
import json
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
BIN = REPO / "bin"
HERE = Path(__file__).resolve().parent
for _p in (str(BIN), str(HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import merge_orthogonal_metrics as mom  # noqa: E402


def _write_csv(path: Path, fieldnames, rows) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        for r in rows:
            w.writerow(r)
    return path


def _read_csv(path: Path):
    with open(path, newline="") as f:
        reader = csv.DictReader(f)
        return list(reader.fieldnames or []), list(reader)


# ═════════════════════════════════════════════════════════════════════
# rosetta_filter_collect
# ═════════════════════════════════════════════════════════════════════

_FULL_COLUMNS = ("sc_value dG_separated dSASA_int dG_separated/dSASAx100 "
                 "packstat delta_unsatHbonds nres_int description")


def _score_file(score_dir: Path, stem: str, values: str,
                columns: str = _FULL_COLUMNS) -> Path:
    score_dir.mkdir(parents=True, exist_ok=True)
    p = score_dir / f"interface_scores_{stem}.sc"
    p.write_text(f"SEQUENCE: AAAA\nSCORE: {columns}\nSCORE: {values}\n")
    return p


def _collector_outputs(cwd: Path):
    metrics = json.loads((cwd / "rosetta_filter_metrics.json").read_text())
    summary = json.loads((cwd / "rosetta_filter_summary.json").read_text())
    passing = [ln for ln in
               (cwd / "rosetta_passing_designs.txt").read_text().splitlines() if ln]
    return metrics, summary, passing


# ═════════════════════════════════════════════════════════════════════
# merge_orthogonal_metrics
# ═════════════════════════════════════════════════════════════════════

AF3_SUMMARY = {
    "seq_name": "design_1_seq_1",
    "af3_nomsa_best_ra_eff": "2.100",
    "af3_nomsa_mean_ra_eff": "3.400",
    "af3_nomsa_best_iptm": "0.780",
    "af3_nomsa_mean_iptm": "0.710",
    "af3_nomsa_n_correct_interface": "4",
    "af3_nomsa_total_predictions": "5",
    "af3_nomsa_failures": "",
}
BIO_SUMMARY = {
    "seq_name": "design_1_seq_1",
    "bsa": "912.50",
    "interface_hbonds": "11",
    "biophysical_failures": "",
}
ROSETTA_SUMMARY = {
    "seq_name": "design_1_seq_1",
    "sc": "0.6651",
    "rosetta_ddg": "-59.739",
    "rosetta_failures": "",
}


def _summaries(tmp_path: Path, *, af3=AF3_SUMMARY, bio=BIO_SUMMARY,
               ros=ROSETTA_SUMMARY) -> tuple[str, str, str]:
    for name, row in (("af3", af3), ("bio", bio), ("ros", ros)):
        _write_csv(tmp_path / name / "s.csv", list(row), [row])
    return (str(tmp_path / "af3" / "*.csv"),
            str(tmp_path / "bio" / "*.csv"),
            str(tmp_path / "ros" / "*.csv"))


def _run_mom(monkeypatch, in_csv: Path, out_csv: Path, globs,
             *, af3_ra_max: float = 5.0, sc_min: float = 0.300,
             bsa_min: float = 400.0, plddt_min: float = 0.75) -> int:
    monkeypatch.setattr(sys, "argv", [
        "merge_orthogonal_metrics.py",
        "--input-csv", str(in_csv),
        "--af3-summaries-glob", globs[0],
        "--biophysical-summaries-glob", globs[1],
        "--rosetta-summaries-glob", globs[2],
        "--filter-af3-ra-max", str(af3_ra_max),
        "--filter-sc-min", str(sc_min),
        "--filter-bsa-min", str(bsa_min),
        "--filter-plddt-min", str(plddt_min),
        "--output-csv", str(out_csv),
    ])
    return mom.main()


@pytest.mark.logic
def test_the_three_streams_merge_into_one_fully_known_row(monkeypatch, tmp_path):
    """Every value traces to a named input: the first two columns from the
    input CSV, thirteen from the three summary CSVs, and the last two from
    the filter cascade. The row passes with no flags, so the merge is
    exercised without the filter logic masking a mismapped column."""
    globs = _summaries(tmp_path)
    in_csv = _write_csv(tmp_path / "in.csv", ["mpnn_sequence", "cross_tier"],
                        [{"mpnn_sequence": "design_1_seq_1", "cross_tier": "A"}])
    out_csv = tmp_path / "out" / "survivors.csv"
    assert _run_mom(monkeypatch, in_csv, out_csv, globs) == 0

    header, rows = _read_csv(out_csv)
    assert header == ["mpnn_sequence", "cross_tier"] + mom.ALL_NEW
    assert rows == [{
        "mpnn_sequence": "design_1_seq_1",
        "cross_tier": "A",
        "af3_nomsa_best_ra_eff": "2.100",
        "af3_nomsa_mean_ra_eff": "3.400",
        "af3_nomsa_best_iptm": "0.780",
        "af3_nomsa_mean_iptm": "0.710",
        "af3_nomsa_n_correct_interface": "4",
        "af3_nomsa_total_predictions": "5",
        "af3_nomsa_failures": "",
        "bsa": "912.50",
        "interface_hbonds": "11",
        "biophysical_failures": "",
        "sc": "0.6651",
        "rosetta_ddg": "-59.739",
        "rosetta_failures": "",
        "orthogonal_flags": "",
        "passes_orthogonal_filters": "1",
    }]


@pytest.mark.logic
def test_a_survivor_with_no_summaries_behind_it_is_gated_not_passed(
        monkeypatch, tmp_path):
    """A Rosetta or FreeSASA job that died leaves no summary CSV. Absent is
    not the same as passing, so the row comes out flagged on both gating
    metrics and gated. Carrying it forward as a pass would put an unmeasured
    design into the gBlock selection."""
    globs = _summaries(tmp_path)
    in_csv = _write_csv(tmp_path / "in.csv", ["mpnn_sequence"],
                        [{"mpnn_sequence": "design_99_seq_1"}])
    out_csv = tmp_path / "out.csv"
    assert _run_mom(monkeypatch, in_csv, out_csv, globs) == 0

    _header, rows = _read_csv(out_csv)
    assert rows[0]["sc"] == "" and rows[0]["bsa"] == ""
    assert rows[0]["passes_orthogonal_filters"] == "0"
    flags = rows[0]["orthogonal_flags"].split(",")
    assert set(flags) == {"af3_nomsa_missing", "sc_missing", "bsa_missing"}


@pytest.mark.logic
def test_no_row_is_ever_dropped_whatever_its_flags(monkeypatch, tmp_path):
    """The merge is the last table before the cohort views, which report
    failures as well as survivors. Dropping the failing rows would make the
    hitrate denominator wrong."""
    globs = _summaries(tmp_path)
    in_csv = _write_csv(
        tmp_path / "in.csv", ["mpnn_sequence"],
        [{"mpnn_sequence": "design_1_seq_1"},
         {"mpnn_sequence": "design_2_seq_1"},
         {"mpnn_sequence": "design_3_seq_1"}])
    out_csv = tmp_path / "out.csv"
    assert _run_mom(monkeypatch, in_csv, out_csv, globs) == 0

    _header, rows = _read_csv(out_csv)
    assert [r["mpnn_sequence"] for r in rows] == [
        "design_1_seq_1", "design_2_seq_1", "design_3_seq_1"]
    assert [r["passes_orthogonal_filters"] for r in rows] == ["1", "0", "0"]


@pytest.mark.logic
def test_a_summary_for_a_sequence_not_in_the_input_is_ignored(monkeypatch, tmp_path):
    """The summaries are keyed on seq_name and the input on mpnn_sequence.
    They name the same workdir, so a summary with no matching input row must
    not be attached to whichever row happened to be first."""
    globs = _summaries(tmp_path, ros={**ROSETTA_SUMMARY,
                                      "seq_name": "design_77_seq_1"})
    in_csv = _write_csv(tmp_path / "in.csv", ["mpnn_sequence"],
                        [{"mpnn_sequence": "design_1_seq_1"}])
    out_csv = tmp_path / "out.csv"
    assert _run_mom(monkeypatch, in_csv, out_csv, globs) == 0

    _header, rows = _read_csv(out_csv)
    assert rows[0]["sc"] == ""
    assert "sc_missing" in rows[0]["orthogonal_flags"]


@pytest.mark.logic
def test_the_boundary_values_of_both_gates_are_kept(monkeypatch, tmp_path):
    """Sc and BSA are compared with `value < minimum`, so a design sitting
    exactly on either published threshold passes. The AF3 comparison is the
    other way round, `value >= maximum`, so a ra_eff exactly on its limit is
    flagged, and the flag still does not gate."""
    globs = _summaries(
        tmp_path,
        af3={**AF3_SUMMARY, "af3_nomsa_best_ra_eff": "5.0"},
        bio={**BIO_SUMMARY, "bsa": "400"},
        ros={**ROSETTA_SUMMARY, "sc": "0.300"})
    in_csv = _write_csv(tmp_path / "in.csv", ["mpnn_sequence"],
                        [{"mpnn_sequence": "design_1_seq_1"}])
    out_csv = tmp_path / "out.csv"
    assert _run_mom(monkeypatch, in_csv, out_csv, globs,
                    af3_ra_max=5.0, sc_min=0.300, bsa_min=400.0) == 0

    _header, rows = _read_csv(out_csv)
    assert rows[0]["passes_orthogonal_filters"] == "1"
    assert rows[0]["orthogonal_flags"] == "af3_nomsa_ra_eff_too_high:5.00"


@pytest.mark.logic
def test_a_rerun_does_not_duplicate_the_appended_columns(monkeypatch, tmp_path):
    """The stage is idempotent over its own output. A second `sc` column
    would make the CSV unreadable by every downstream DictReader."""
    globs = _summaries(tmp_path)
    fieldnames = ["mpnn_sequence"] + mom.ALL_NEW
    stale = {c: "stale" for c in mom.ALL_NEW}
    stale["mpnn_sequence"] = "design_1_seq_1"
    in_csv = _write_csv(tmp_path / "in.csv", fieldnames, [stale])
    out_csv = tmp_path / "out.csv"
    assert _run_mom(monkeypatch, in_csv, out_csv, globs) == 0

    header, rows = _read_csv(out_csv)
    assert header == fieldnames
    assert rows[0]["sc"] == "0.6651", "the stale value must be overwritten"
    assert rows[0]["passes_orthogonal_filters"] == "1"


@pytest.mark.logic
def test_a_header_only_input_gives_a_header_only_output(monkeypatch, tmp_path):
    globs = _summaries(tmp_path)
    in_csv = _write_csv(tmp_path / "in.csv", ["mpnn_sequence"], [])
    out_csv = tmp_path / "out.csv"
    assert _run_mom(monkeypatch, in_csv, out_csv, globs) == 0

    header, rows = _read_csv(out_csv)
    assert rows == []
    assert header == ["mpnn_sequence"] + mom.ALL_NEW


@pytest.mark.logic
def test_an_input_with_no_header_at_all_is_an_error_exit(monkeypatch, tmp_path):
    """An empty file means the upstream stage wrote nothing. Exiting 1 stops
    the cascade rather than writing a survivors table with no survivors in
    it, which reads as a cohort that simply failed."""
    globs = _summaries(tmp_path)
    in_csv = tmp_path / "empty.csv"
    in_csv.write_text("")
    out_csv = tmp_path / "out.csv"
    assert _run_mom(monkeypatch, in_csv, out_csv, globs) == 1
    assert not out_csv.exists()


@pytest.mark.logic
def test_globs_matching_nothing_leave_every_metric_blank(monkeypatch, tmp_path):
    """The three streams are optional in the sense that the stage still runs
    without them. What it must not do is report the result as a pass."""
    globs = (str(tmp_path / "none_a" / "*.csv"),
             str(tmp_path / "none_b" / "*.csv"),
             str(tmp_path / "none_c" / "*.csv"))
    in_csv = _write_csv(tmp_path / "in.csv", ["mpnn_sequence"],
                        [{"mpnn_sequence": "design_1_seq_1"}])
    out_csv = tmp_path / "out.csv"
    assert _run_mom(monkeypatch, in_csv, out_csv, globs) == 0

    _header, rows = _read_csv(out_csv)
    assert all(rows[0][c] == "" for c in mom.AF3_COLS + mom.BIO_COLS
               + mom.ROSETTA_COLS)
    assert rows[0]["passes_orthogonal_filters"] == "0"
