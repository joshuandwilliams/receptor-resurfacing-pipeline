"""Drive the MPNN top-N selection stage end to end.

`main()` is the MPNN_SELECT_TOP process. It reads the QC-passed metadata CSV,
keeps the N sequences with the lowest MPNN score, and writes the three things
the structure-prediction stage downstream reads:

    top_fastas/           one FASTA per selected sequence
    top_metadata.csv      the selected rows, in selection order
    selection_report.txt  the human-readable summary

The failure mode worth catching is a selection that is well-formed and wrong.
MPNN score is better when lower, so a sort in the wrong direction would hand
the campaign its N worst sequences and every downstream file would look
exactly as it does now. The same goes for the FASTA copies: a sequence present
in top_metadata.csv but missing from top_fastas/ is never predicted, and
nothing in the stage's own output says so.

WHICH column the sort reads is the same kind of failure. The stage ranks on
`design_region_score` when the input carries one and on `mpnn_score` otherwise,
so the tests below build cohorts where the two columns disagree and assert
which sequences come out. A cohort ranked on the wrong one is a well-formed
file holding the wrong sequences.

The tests state the intended selection at the call site and build the cohort
that must produce it.
"""
from __future__ import annotations

import csv
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
BIN = REPO / "bin"
HERE = Path(__file__).resolve().parent
for _p in (str(BIN), str(HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import mpnn_select_top as mst  # noqa: E402
from fixtures_mpnn_stage import (  # noqa: E402
    SEQUENCE_METADATA_COLUMNS,
    af2_fasta,
    qc_row,
    sequence_metadata_csv,
)


def _cohort(tmp_path: Path, scores, *, with_fastas=True, columns=None,
            region_scores=None):
    """A QC-passed cohort of len(scores) sequences, one per score.

    `scores` maps a (design, seq) pair to that sequence's MPNN score, so the
    ranking a test expects is written out in the call rather than derived.
    Every sequence gets a FASTA in qc_fastas/ unless `with_fastas` says
    otherwise, which is the only state in which a selection can be complete.

    `region_scores` maps the same pairs to a design_region_score and adds that
    column to the CSV. MPNN_DESIGN_REGION_SCORE appends it after SEQUENCE_QC
    has written everything else, so a cohort without it is one that stage
    never ran on, and a cohort whose values are all blank is one it ran on and
    could not score.
    """
    fastas = tmp_path / "qc_fastas"
    rows = []
    for (design, seq), score in scores.items():
        row = qc_row(design=design, seq=seq, mpnn_score=score)
        if region_scores is not None:
            row["design_region_score"] = str(region_scores[(design, seq)])
        rows.append(row)
        if with_fastas:
            af2_fasta(fastas / f"design_{design}_seq_{seq}.fasta",
                      receptor=f"MKT{design}{seq}")
    fastas.mkdir(parents=True, exist_ok=True)
    if columns is None and region_scores is not None:
        columns = [*SEQUENCE_METADATA_COLUMNS, "design_region_score"]
    meta = sequence_metadata_csv(tmp_path / "qc_metadata.csv", rows,
                                 columns=columns)
    return fastas, meta


def _run(monkeypatch, fastas: Path, meta: Path, out: Path, top_n: int) -> int:
    monkeypatch.setattr(sys, "argv", [
        "mpnn_select_top.py",
        "--qc-fastas-dir", str(fastas),
        "--qc-metadata", str(meta),
        "--top-n", str(top_n),
        "--output-dir", str(out),
    ])
    try:
        mst.main()
    except SystemExit as exc:
        return int(exc.code or 0)
    return 0


def _selected(out: Path):
    """The (design, seq) pairs in top_metadata.csv, in file order."""
    with open(out / "top_metadata.csv", newline="") as f:
        return [(r["design"], r["seq"]) for r in csv.DictReader(f)]


def _metadata(out: Path):
    with open(out / "top_metadata.csv", newline="") as f:
        reader = csv.DictReader(f)
        return list(reader.fieldnames or []), list(reader)


def _copied(out: Path):
    return sorted(p.name for p in (out / "top_fastas").iterdir())


# ── Which column decides the ranking ─────────────────────────────────
#
# `mpnn_score` is ProteinMPNN's negative log-likelihood over the whole
# receptor. For a 20-residue design region against a 390-residue retained
# scaffold it is dominated by the scaffold, and the scaffold is identical
# across every sequence being ranked, so it barely separates the cohort.
# `design_region_score` is the mean over the free positions only, which is the
# quantity the selection is meant to be about. The stage prefers it and says
# in the report which one it used.

@pytest.mark.logic
def test_the_design_region_column_is_preferred_when_one_row_carries_a_value():
    """One usable value is enough. The other row is blank, which is what
    mpnn_design_region_score.py writes for a design it could not score, and
    that row then ranks last on the sentinel rather than forcing the whole
    cohort back onto mpnn_score."""
    rows = [{"mpnn_score": "1.0", "design_region_score": ""},
            {"mpnn_score": "2.0", "design_region_score": "0.80"}]
    assert mst.ranking_column(rows) == "design_region_score"


@pytest.mark.logic
def test_an_absent_design_region_column_falls_back_to_mpnn_score():
    """The cohort shape before MPNN_DESIGN_REGION_SCORE has run, which is also
    what a pipeline configured without that stage produces."""
    assert mst.ranking_column([{"mpnn_score": "1.0"},
                               {"mpnn_score": "2.0"}]) == "mpnn_score"


@pytest.mark.logic
@pytest.mark.parametrize("values", [
    ["", ""],
    [None, ""],
    ["   ", "n/a"],
])
def test_a_design_region_column_that_was_never_filled_falls_back_too(values):
    """The fallback is deliberate rather than incidental. A run whose scoring
    step wrote the column and failed to fill it would otherwise rank every
    sequence on the same 999 sentinel, which is a stable sort over equal keys
    and so just input order wearing the look of a ranking. mpnn_score barely
    separates the cohort, and that is still better than not separating it.
    """
    rows = [{"mpnn_score": "1.0", "design_region_score": values[0]},
            {"mpnn_score": "2.0", "design_region_score": values[1]}]
    assert mst.ranking_column(rows) == "mpnn_score"


@pytest.mark.logic
def test_an_empty_cohort_ranks_on_mpnn_score():
    """No row carries a usable value because there is no row, so the fallback
    applies and the report has a column to name."""
    assert mst.ranking_column([]) == "mpnn_score"


@pytest.mark.logic
def test_the_score_reader_reads_whichever_column_it_is_given():
    """Both columns off one row, so a reader that ignored its argument and
    always read mpnn_score would give 2.0 twice."""
    row = {"mpnn_score": "2.0", "design_region_score": "0.50"}
    assert mst._score(row, "mpnn_score") == 2.0
    assert mst._score(row, "design_region_score") == 0.50


@pytest.mark.logic
@pytest.mark.parametrize("column", ["mpnn_score", "design_region_score"])
@pytest.mark.parametrize("raw", [None, "", "   ", "n/a"])
def test_an_unusable_value_reads_as_worst_possible_in_either_column(column, raw):
    """Both columns are negative log-likelihoods, so both need the same
    sentinel. 999 is worse than any real score and sorts the row last."""
    assert mst._score({column: raw}, column) == 999.0
    assert mst._score({}, column) == 999.0


@pytest.mark.logic
def test_the_design_region_column_changes_which_sequences_are_selected(
        monkeypatch, tmp_path):
    """The two columns are built to disagree completely, so the selection is a
    statement about which one was read rather than a coincidence.

    On mpnn_score the order is 0_0 (0.5), 1_0 (1.0), 1_1 (1.5), 0_1 (2.0), so
    the top 2 would be 0_0 and 1_0. On design_region_score it is 0_1 (0.5),
    1_1 (1.0), 1_0 (1.5), 0_0 (2.0), so the top 2 are 0_1 and 1_1. The two
    answers share no sequence at all.
    """
    pairs = {("0", "0"): (0.5, 2.0), ("0", "1"): (2.0, 0.5),
             ("1", "0"): (1.0, 1.5), ("1", "1"): (1.5, 1.0)}
    fastas, meta = _cohort(
        tmp_path,
        {key: mpnn for key, (mpnn, _region) in pairs.items()},
        region_scores={key: region for key, (_mpnn, region) in pairs.items()})
    out = tmp_path / "out"
    assert _run(monkeypatch, fastas, meta, out, 2) == 0
    assert _selected(out) == [("0", "1"), ("1", "1")]
    assert _copied(out) == ["design_0_seq_1.fasta", "design_1_seq_1.fasta"]


@pytest.mark.logic
def test_a_blank_design_region_score_sorts_last_rather_than_deciding_nothing(
        monkeypatch, tmp_path):
    """0_1 carries 0.30 and 0_0 carries nothing, so the ranking is on
    design_region_score with 0_0 at the 999 sentinel. 0_0 has the better
    mpnn_score of the two, so a cohort that had fallen back to mpnn_score
    would select it first and this asserts that it does not.
    """
    fastas, meta = _cohort(tmp_path, {("0", "0"): 0.5, ("0", "1"): 9.0},
                           region_scores={("0", "0"): "",
                                          ("0", "1"): 0.30})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 2)
    assert _selected(out) == [("0", "1"), ("0", "0")]


# ── Selection by score ───────────────────────────────────────────────

@pytest.mark.logic
def test_the_lowest_scoring_sequences_are_the_ones_selected(monkeypatch, tmp_path):
    """MPNN score is a negative log likelihood, so lower is better. Sorting
    the other way would hand the campaign its worst two sequences and every
    output file would still be well-formed."""
    fastas, meta = _cohort(tmp_path, {
        ("0", "0"): 1.50,
        ("0", "1"): 0.50,   # best
        ("1", "0"): 2.50,
        ("1", "1"): 0.90,   # second best
    })
    out = tmp_path / "out"
    assert _run(monkeypatch, fastas, meta, out, 2) == 0
    assert _selected(out) == [("0", "1"), ("1", "1")]


@pytest.mark.logic
def test_the_selection_is_written_in_ascending_score_order(monkeypatch, tmp_path):
    """top_metadata.csv is the ranking, not just the membership. The report
    numbers the rows 1..N off this order, so an unsorted file would print a
    rank that does not match the score beside it."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 3.0, ("0", "1"): 1.0,
                                      ("0", "2"): 2.0})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 3)
    _fields, rows = _metadata(out)
    assert [float(r["mpnn_score"]) for r in rows] == [1.0, 2.0, 3.0]


@pytest.mark.logic
def test_a_tie_keeps_the_order_the_metadata_had(monkeypatch, tmp_path):
    """Three sequences on the same score, so only a stable sort can give a
    reproducible selection. An unstable one would make a rerun of the same
    cohort pick a different sequence."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0, ("0", "1"): 1.0,
                                      ("0", "2"): 1.0})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 2)
    assert _selected(out) == [("0", "0"), ("0", "1")]


@pytest.mark.logic
def test_asking_for_more_than_the_cohort_holds_selects_everything(monkeypatch, tmp_path):
    """--top-n is a cap, not a quota. A cohort of 2 asked for 10 must give 2
    rather than padding or failing."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0, ("0", "1"): 2.0})
    out = tmp_path / "out"
    assert _run(monkeypatch, fastas, meta, out, 10) == 0
    assert len(_selected(out)) == 2


@pytest.mark.logic
def test_asking_for_none_selects_none_from_a_full_cohort(monkeypatch, tmp_path):
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0, ("0", "1"): 2.0})
    out = tmp_path / "out"
    assert _run(monkeypatch, fastas, meta, out, 0) == 0
    assert _selected(out) == []
    assert _copied(out) == []


@pytest.mark.logic
def test_a_cohort_with_no_score_column_at_all_still_selects(monkeypatch, tmp_path):
    """The sort key falls back to 999 for an absent mpnn_score column, so a
    metadata CSV written before the scoring stage ran still produces a
    selection instead of taking the stage down."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0, ("0", "1"): 2.0},
                           columns=["design", "seq"])
    out = tmp_path / "out"
    assert _run(monkeypatch, fastas, meta, out, 1) == 0
    assert _selected(out) == [("0", "0")]


# ── The FASTA copies ─────────────────────────────────────────────────

@pytest.mark.logic
def test_one_fasta_is_copied_per_selected_sequence_and_no_others(monkeypatch, tmp_path):
    """A FASTA copied for an unselected sequence would be predicted and
    reported as a top-N design that was never chosen."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0, ("0", "1"): 2.0,
                                      ("0", "2"): 3.0})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 2)
    assert _copied(out) == ["design_0_seq_0.fasta", "design_0_seq_1.fasta"]


@pytest.mark.logic
def test_the_copy_is_byte_identical_to_the_qc_fasta(monkeypatch, tmp_path):
    """The stage copies rather than regenerates, so the sequence predicted is
    the sequence QC passed."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 1)
    src = (fastas / "design_0_seq_0.fasta").read_text()
    assert (out / "top_fastas" / "design_0_seq_0.fasta").read_text() == src


@pytest.mark.logic
def test_a_missing_fasta_warns_and_the_stage_still_finishes(monkeypatch, tmp_path,
                                                            capsys):
    """The row stays in top_metadata.csv with no FASTA behind it, so the
    warning on stdout is the only record that the sequence will never be
    predicted. Exiting instead would lose the rest of the selection."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0, ("0", "1"): 2.0},
                           with_fastas=False)
    out = tmp_path / "out"
    assert _run(monkeypatch, fastas, meta, out, 2) == 0
    printed = capsys.readouterr().out
    assert printed.count("WARNING") == 2
    assert "design_0_seq_0.fasta not found" in printed
    assert _copied(out) == []
    assert len(_selected(out)) == 2


@pytest.mark.logic
def test_the_output_tree_is_created_rather_than_assumed(monkeypatch, tmp_path):
    """Nextflow runs the stage in a bare work directory."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0})
    out = tmp_path / "a" / "b" / "c"
    assert _run(monkeypatch, fastas, meta, out, 1) == 0
    assert (out / "top_fastas").is_dir()


# ── top_metadata.csv ─────────────────────────────────────────────────

@pytest.mark.logic
def test_every_input_column_survives_into_the_selection(monkeypatch, tmp_path):
    """The downstream stages read corrected_receptor and designed_residues off
    this file. Dropping a column here would make the selected sequences
    unusable even though the selection itself was right."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 1)
    with open(meta, newline="") as f:
        expected = list(csv.DictReader(f).fieldnames or [])
    fields, rows = _metadata(out)
    assert fields == expected
    assert rows[0]["corrected_receptor"]


# ── selection_report.txt ─────────────────────────────────────────────

@pytest.mark.logic
def test_the_report_counts_both_the_cohort_and_the_selection(monkeypatch, tmp_path):
    """4 QC-passed, top 2 requested, 2 selected. Reporting the cohort size as
    the selection size is how an over-wide --top-n would hide itself."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0, ("0", "1"): 2.0,
                                      ("0", "2"): 3.0, ("0", "3"): 4.0})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 2)
    report = (out / "selection_report.txt").read_text()
    assert "Total QC-passed: 4" in report
    assert "Selected top 2: 2" in report


@pytest.mark.logic
def test_the_report_states_the_score_range_of_the_selection_not_the_cohort(
        monkeypatch, tmp_path):
    """The cohort spans 0.5 to 9.0 and the selected two span 0.5 to 1.5, so a
    report quoting 0.500 - 9.000 would be describing sequences it did not
    select. Three decimal places, as the format string asks for."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 0.5, ("0", "1"): 1.5,
                                      ("0", "2"): 9.0})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 2)
    assert "Score range: 0.500 - 1.500" in (out / "selection_report.txt").read_text()


@pytest.mark.logic
def test_the_report_lists_the_selection_numbered_from_one_in_rank_order(
        monkeypatch, tmp_path):
    """What changed: the parenthetical used to read `(score: 1.0)` whatever
    was sorted on, and now names the column. There is no design_region_score
    here, so the ranking falls back to mpnn_score and the label says so.

    A bare 'score' was ambiguous once two columns could decide the order. The
    two are not comparable, so a report quoting a number without saying which
    one it is cannot be read against another cohort's report.
    """
    fastas, meta = _cohort(tmp_path, {("0", "0"): 2.0, ("1", "3"): 1.0})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 2)
    report = (out / "selection_report.txt").read_text()
    assert "  1. design_1_seq_3 (mpnn_score: 1.0)" in report
    assert "  2. design_0_seq_0 (mpnn_score: 2.0)" in report


@pytest.mark.logic
def test_the_report_names_the_column_it_ranked_on(monkeypatch, tmp_path):
    """One line, and it is the only record of which quantity the campaign's
    top-N was chosen by. A cohort ranked on one column cannot be compared with
    a cohort ranked on the other, so a report that omitted this would make two
    rounds of the same campaign look like one series."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 2.0, ("0", "1"): 1.0},
                           region_scores={("0", "0"): 0.4,
                                          ("0", "1"): 0.9})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 2)
    report = (out / "selection_report.txt").read_text()
    assert "Ranked on: design_region_score\n" in report
    assert "  1. design_0_seq_0 (design_region_score: 0.4)" in report


@pytest.mark.logic
def test_the_report_names_the_fallback_column_when_it_falls_back(
        monkeypatch, tmp_path):
    """The fallback has to be visible in the output rather than inferred from
    the absence of a column in the input CSV."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 1)
    assert "Ranked on: mpnn_score\n" in (out / "selection_report.txt").read_text()


@pytest.mark.logic
def test_an_unscored_selection_widens_the_range_rather_than_lowering_it(
        monkeypatch, tmp_path):
    """What changed: the range read `float(r.get("mpnn_score", "0"))`, so an
    unusable value counted as 0.0. On a negative log-likelihood 0.0 is a GOOD
    score, so the reported minimum dropped below anything the cohort held.

    Both sequences are selected and one is unscored, so the range runs from
    the real 1.0 to the 999 sentinel. That reads as an unscored sequence in
    the selection, which is true, where '0.000 - 1.000' read as a sequence
    better than any ProteinMPNN produces.
    """
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0, ("0", "1"): ""})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 2)
    assert "Score range: 1.000 - 999.000" in (
        out / "selection_report.txt").read_text()


# ── The empty cohort ─────────────────────────────────────────────────

@pytest.mark.logic
def test_an_empty_cohort_still_writes_every_published_file(monkeypatch, tmp_path):
    """Nextflow publishes a fixed file list, so a stage that exits without
    writing fails with nothing in the log explaining why."""
    fastas, meta = _cohort(tmp_path, {})
    out = tmp_path / "out"
    assert _run(monkeypatch, fastas, meta, out, 3) == 0
    assert (out / "top_fastas").is_dir()
    assert (out / "top_metadata.csv").is_file()
    assert (out / "selection_report.txt").is_file()


@pytest.mark.logic
def test_the_empty_report_omits_the_score_range_rather_than_inventing_one(
        monkeypatch, tmp_path):
    """min() of nothing raises, so the range line is skipped. A zero range
    would read as a cohort of identical sequences rather than no cohort."""
    fastas, meta = _cohort(tmp_path, {})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 3)
    report = (out / "selection_report.txt").read_text()
    assert "Total QC-passed: 0" in report
    assert "Selected top 3: 0" in report
    assert "Score range" not in report


@pytest.mark.logic
def test_the_empty_cohort_no_longer_writes_a_three_column_header(
        monkeypatch, tmp_path):
    """Changed behaviour. The empty path used to write a hardcoded
    'design,seq,mpnn_score' while the populated path copied the input's ten
    columns through, so a reader indexing top_metadata.csv by column saw a
    different schema depending on whether anything was selected."""
    fastas, meta = _cohort(tmp_path, {})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 3)
    assert _metadata(out)[0] != ["design", "seq", "mpnn_score"]
    assert _metadata(out)[1] == []


@pytest.mark.logic
def test_the_empty_cohort_should_keep_the_input_header(monkeypatch, tmp_path):
    """The header is the input's columns whether or not anything survived, so
    the schema does not depend on the selection size."""
    fastas, meta = _cohort(tmp_path, {})
    out = tmp_path / "out"
    _run(monkeypatch, fastas, meta, out, 3)
    with open(meta, newline="") as f:
        expected = list(csv.DictReader(f).fieldnames or [])
    assert _metadata(out)[0] == expected


@pytest.mark.logic
def test_the_header_is_the_same_whether_or_not_anything_was_selected(
        monkeypatch, tmp_path):
    """The property the two branches now share. One cohort of one sequence
    selected, the same cohort selected down to nothing."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0})
    _run(monkeypatch, fastas, meta, tmp_path / "some", 1)
    _run(monkeypatch, fastas, meta, tmp_path / "none", 0)
    assert _selected(tmp_path / "some") == [("0", "0")]
    assert _selected(tmp_path / "none") == []
    assert _metadata(tmp_path / "some")[0] == _metadata(tmp_path / "none")[0]


@pytest.mark.logic
def test_a_metadata_file_with_no_header_at_all_keeps_the_minimal_columns(
        monkeypatch, tmp_path):
    """A zero-byte qc_metadata.csv carries no schema to copy through, so the
    three columns the prediction stage downstream needs are written instead of
    an empty header line."""
    fastas = tmp_path / "qc_fastas"
    fastas.mkdir(parents=True, exist_ok=True)
    meta = tmp_path / "qc_metadata.csv"
    meta.write_text("")
    out = tmp_path / "out"
    assert _run(monkeypatch, fastas, meta, out, 3) == 0
    assert _metadata(out)[0] == ["design", "seq", "mpnn_score"]


# ── An unusable score ────────────────────────────────────────────────

@pytest.mark.logic
def test_a_blank_score_no_longer_takes_the_stage_down(monkeypatch, tmp_path):
    """What changed: this test pinned a ValueError as
    `test_a_blank_score_takes_the_stage_down` until the defect 5 fix moved the
    sort key onto `_score`. The 999 fallback used to apply only when the
    mpnn_score KEY was absent, so a present-but-empty cell reached float("")
    and lost the whole cohort. The producer writes the column either way, so
    that cell is the shape a failed scoring step actually leaves.

    One of the two sequences carries a score and the other does not. Asking
    for one gets the scored one, and the stage exits 0.
    """
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0, ("0", "1"): ""})
    out = tmp_path / "out"
    assert _run(monkeypatch, fastas, meta, out, 1) == 0
    assert _selected(out) == [("0", "0")]
    assert _copied(out) == ["design_0_seq_0.fasta"]


@pytest.mark.logic
def test_a_blank_score_should_sort_last_like_an_absent_column(monkeypatch, tmp_path):
    """Defect 5, fixed. The xfail marker came off when the sort key moved to
    `_score`. The unscored sequence is still selected when there is room for
    it, and it comes last."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0, ("0", "1"): ""})
    out = tmp_path / "out"
    assert _run(monkeypatch, fastas, meta, out, 2) == 0
    assert _selected(out) == [("0", "0"), ("0", "1")]


# ── The size of the selection ────────────────────────────────────────

@pytest.mark.logic
def test_a_negative_top_n_no_longer_selects_all_but_the_worst(monkeypatch,
                                                              tmp_path):
    """Changed behaviour. --top-n was sliced as rows[:n] with no validation,
    so -1 was a Python negative slice: it dropped the worst sequence, kept
    the other two and reported 'Selected top -1: 2'. Nothing is written
    now."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0, ("0", "1"): 2.0,
                                      ("0", "2"): 3.0})
    out = tmp_path / "out"
    assert _run(monkeypatch, fastas, meta, out, -1) == 2
    assert not (out / "top_metadata.csv").exists()


@pytest.mark.logic
def test_a_negative_top_n_should_be_rejected(monkeypatch, tmp_path, capsys):
    """A negative selection size is a caller's mistake, and its slice
    semantics mean the cohort it produces is well-formed and wrong."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0, ("0", "1"): 2.0,
                                      ("0", "2"): 3.0})
    out = tmp_path / "out"
    assert _run(monkeypatch, fastas, meta, out, -1) == 2
    assert "--top-n must be 0 or greater" in capsys.readouterr().err


@pytest.mark.logic
def test_a_top_n_of_zero_is_still_accepted(monkeypatch, tmp_path):
    """Zero is a real request, not a mistake, so only negatives are refused.
    The three published files are written and the cohort is empty."""
    fastas, meta = _cohort(tmp_path, {("0", "0"): 1.0, ("0", "1"): 2.0})
    out = tmp_path / "out"
    assert _run(monkeypatch, fastas, meta, out, 0) == 0
    assert _selected(out) == []
    assert _copied(out) == []
    assert "Selected top 0: 0" in (out / "selection_report.txt").read_text()
