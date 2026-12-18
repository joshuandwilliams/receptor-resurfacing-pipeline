"""Cover the sequence QC and top-N selection that gate the GPU half.

This stage decides which sequences reach negative steering, so both of its
failure modes are quiet. A QC rule that never fires lets a pathological
sequence through, and a ranking sorted the wrong way selects the worst
designs while still producing a plausible-looking top-N set.

THE RANKING DIRECTION IS THE ONE TO WATCH. `mpnn_select_top.py`, which this
replaces, sorted ascending because a ProteinMPNN score is a negative
log-likelihood. `contact_molecular_surface.contact_ms` is an interface
packing area in square angstroms and higher is better, so the sort is
reversed. Nothing about the output's shape would reveal that being wrong,
which is why it is asserted directly.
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

import rfd4_select as rs  # noqa: E402


# ── Fixtures ─────────────────────────────────────────────────────────


def write_fasta(d: Path, name: str, receptor: str, effector: str = "VVV"):
    (d / f"{name}.fasta").write_text(
        f">receptor\n{receptor}\n>effector\n{effector}\n"
    )


def write_metrics(path: Path, values: dict):
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["example_id", rs.CONTACT_MS_COLUMN, "seed"])
        for stem, v in values.items():
            w.writerow([stem, v, "1"])


# ── Homopolymer runs ─────────────────────────────────────────────────


@pytest.mark.logic
@pytest.mark.parametrize("seq,expected", [
    ("", (0, "")),
    ("A", (1, "A")),
    ("AAAB", (3, "A")),
    ("ABBBBA", (4, "B")),
    ("AABBB", (3, "B")),
])
def test_longest_run(seq, expected):
    assert rs.longest_run(seq) == expected


# ── QC ───────────────────────────────────────────────────────────────


@pytest.mark.logic
def test_a_clean_sequence_has_no_failures():
    assert rs.qc_failures("ACDEFGHIKLMNPQRSTVWY", 5, 0.30) == []


@pytest.mark.logic
def test_an_empty_sequence_fails_once_and_stops():
    """Every other rule would divide by its length."""
    assert rs.qc_failures("", 5, 0.30) == ["empty sequence"]


@pytest.mark.logic
def test_a_long_homopolymer_run_fails():
    got = rs.qc_failures("ACDEFKKKKKKACDEF", 5, 0.95)
    assert any("poly-K run of 6 > 5" in r for r in got)


@pytest.mark.logic
def test_a_run_exactly_at_the_limit_passes():
    """The threshold is a maximum, not a boundary to trip on."""
    assert rs.qc_failures("ACDEKKKKKACDE", 5, 0.95) == []


@pytest.mark.logic
def test_a_non_standard_residue_fails():
    got = rs.qc_failures("ACDEFXZACDEF", 5, 0.95)
    assert any("non-standard residue(s): X,Z" in r for r in got)


@pytest.mark.logic
def test_an_over_represented_residue_fails():
    got = rs.qc_failures("AAAAAAACDE", 99, 0.30)
    assert any(r.startswith("A is 70%") for r in got)


@pytest.mark.logic
def test_every_reason_is_reported_not_only_the_first():
    """One run should say whether a cohort has one problem or several."""
    got = rs.qc_failures("XXXXXXXXXX", 5, 0.30)
    assert len(got) >= 2
    assert any("non-standard" in r for r in got)
    assert any("poly-X" in r for r in got)


# ── Ranking ──────────────────────────────────────────────────────────


@pytest.mark.logic
def test_higher_contact_ms_ranks_first():
    """The direction that matters. Sorted the old ascending way this would
    return the worst design first and look entirely normal."""
    got = rs.rank(
        ["design_0_seq_0", "design_1_seq_0", "design_2_seq_0"],
        {"design_0": 500.0, "design_1": 900.0, "design_2": 700.0},
    )
    assert [n for n, _ in got] == [
        "design_1_seq_0", "design_2_seq_0", "design_0_seq_0"
    ]


@pytest.mark.logic
def test_sequences_of_one_design_share_its_score():
    """contact_ms is a property of the backbone, so every sequence on it
    ranks together; the tie breaks by name for a stable order."""
    got = rs.rank(
        ["design_0_seq_1", "design_0_seq_0", "design_1_seq_0"],
        {"design_0": 100.0, "design_1": 900.0},
    )
    assert [n for n, _ in got] == [
        "design_1_seq_0", "design_0_seq_0", "design_0_seq_1"
    ]


@pytest.mark.logic
def test_an_unrankable_design_sorts_last_and_is_kept():
    """Dropping it would hide it; defaulting it to zero would rank it
    against designs that were measured."""
    got = rs.rank(
        ["design_0_seq_0", "design_9_seq_0"], {"design_0": 1.0},
    )
    assert [n for n, _ in got] == ["design_0_seq_0", "design_9_seq_0"]
    assert got[-1][1] is None


# ── Reading the metrics CSV ──────────────────────────────────────────


@pytest.mark.logic
def test_contact_ms_is_read_by_example_id(tmp_path):
    p = tmp_path / "m.csv"
    write_metrics(p, {"design_0": 536.7676, "design_1": 555.1346})
    assert rs.read_contact_ms(p) == {"design_0": 536.7676, "design_1": 555.1346}


@pytest.mark.logic
@pytest.mark.parametrize("bad", ["", "n/a", "NaN_x"])
def test_an_unusable_value_is_left_out_rather_than_defaulted(tmp_path, bad):
    p = tmp_path / "m.csv"
    write_metrics(p, {"design_0": bad})
    assert rs.read_contact_ms(p) == {}


@pytest.mark.logic
def test_a_missing_metrics_file_is_not_an_error(tmp_path):
    """Ranking then falls back to input order, which is better than
    refusing to select at all."""
    assert rs.read_contact_ms(tmp_path / "nope.csv") == {}
    assert rs.read_contact_ms(None) == {}


# ── main ─────────────────────────────────────────────────────────────


@pytest.mark.logic
def test_main_selects_the_best_n_by_contact_ms(tmp_path):
    fd = tmp_path / "in"; fd.mkdir()
    write_fasta(fd, "design_0_seq_0", "ACDEFGHIKL")
    write_fasta(fd, "design_1_seq_0", "LKIHGFEDCA")
    write_fasta(fd, "design_2_seq_0", "CDEFGHIKLA")
    write_metrics(tmp_path / "m.csv",
                  {"design_0": 500.0, "design_1": 900.0, "design_2": 700.0})
    rc = rs.main([
        "--fasta-dir", str(fd), "--metrics-csv", str(tmp_path / "m.csv"),
        "--out-dir", str(tmp_path / "top"), "--top-n", "2",
        "--out-report", str(tmp_path / "r.txt"),
        "--out-metadata", str(tmp_path / "md.csv"),
    ])
    assert rc == 0
    assert sorted(p.name for p in (tmp_path / "top").iterdir()) == [
        "design_1_seq_0.fasta", "design_2_seq_0.fasta"
    ]
    assert "higher is better" in (tmp_path / "r.txt").read_text()


@pytest.mark.logic
def test_top_n_zero_keeps_everything(tmp_path):
    fd = tmp_path / "in"; fd.mkdir()
    write_fasta(fd, "design_0_seq_0", "ACDEFGHIKL")
    write_fasta(fd, "design_1_seq_0", "LKIHGFEDCA")
    rc = rs.main(["--fasta-dir", str(fd), "--out-dir", str(tmp_path / "top"),
                  "--out-report", str(tmp_path / "r.txt"),
                  "--out-metadata", str(tmp_path / "md.csv")])
    assert rc == 0
    assert len(list((tmp_path / "top").iterdir())) == 2


@pytest.mark.logic
def test_a_failing_sequence_is_not_selected_and_is_recorded(tmp_path):
    fd = tmp_path / "in"; fd.mkdir()
    write_fasta(fd, "design_0_seq_0", "ACDEFGHIKL")
    write_fasta(fd, "design_1_seq_0", "KKKKKKKKKK")   # poly-K and 100% K
    rc = rs.main(["--fasta-dir", str(fd), "--out-dir", str(tmp_path / "top"),
                  "--out-report", str(tmp_path / "r.txt"),
                  "--out-metadata", str(tmp_path / "md.csv")])
    assert rc == 0
    assert [p.name for p in (tmp_path / "top").iterdir()] == [
        "design_0_seq_0.fasta"
    ]
    rows = {r["sequence"]: r for r in
            csv.DictReader(open(tmp_path / "md.csv"))}
    assert rows["design_1_seq_0"]["qc_passed"] == "0"
    assert "poly-K" in rows["design_1_seq_0"]["qc_failures"]
    assert rows["design_0_seq_0"]["selected"] == "1"


@pytest.mark.logic
def test_duplicate_receptor_sequences_are_dropped_keeping_the_first(tmp_path):
    fd = tmp_path / "in"; fd.mkdir()
    write_fasta(fd, "design_0_seq_0", "ACDEFGHIKL")
    write_fasta(fd, "design_1_seq_0", "ACDEFGHIKL")
    rc = rs.main(["--fasta-dir", str(fd), "--out-dir", str(tmp_path / "top"),
                  "--out-report", str(tmp_path / "r.txt"),
                  "--out-metadata", str(tmp_path / "md.csv")])
    assert rc == 0
    assert [p.name for p in (tmp_path / "top").iterdir()] == [
        "design_0_seq_0.fasta"
    ]
    assert "duplicate of design_0_seq_0" in (tmp_path / "r.txt").read_text()


@pytest.mark.logic
def test_duplicates_can_be_kept(tmp_path):
    fd = tmp_path / "in"; fd.mkdir()
    write_fasta(fd, "design_0_seq_0", "ACDEFGHIKL")
    write_fasta(fd, "design_1_seq_0", "ACDEFGHIKL")
    rc = rs.main(["--fasta-dir", str(fd), "--out-dir", str(tmp_path / "top"),
                  "--keep-duplicates",
                  "--out-report", str(tmp_path / "r.txt"),
                  "--out-metadata", str(tmp_path / "md.csv")])
    assert rc == 0
    assert len(list((tmp_path / "top").iterdir())) == 2


@pytest.mark.logic
def test_a_cohort_where_nothing_passes_warns_rather_than_failing(tmp_path,
                                                                 capsys):
    """An empty selection is a real outcome for a bad cohort, and the
    steering stage would otherwise just produce nothing with no message."""
    fd = tmp_path / "in"; fd.mkdir()
    write_fasta(fd, "design_0_seq_0", "KKKKKKKKKK")
    rc = rs.main(["--fasta-dir", str(fd), "--out-dir", str(tmp_path / "top"),
                  "--out-report", str(tmp_path / "r.txt"),
                  "--out-metadata", str(tmp_path / "md.csv")])
    assert rc == 0
    assert "will have no input" in capsys.readouterr().err


@pytest.mark.logic
@pytest.mark.parametrize("args,code,msg", [
    (["--top-n", "-1"], 2, "must be 0 or greater"),
    ([], 1, "no .fasta files"),
])
def test_bad_input_is_refused(tmp_path, capsys, args, code, msg):
    fd = tmp_path / "in"; fd.mkdir()
    rc = rs.main(["--fasta-dir", str(fd), "--out-dir", str(tmp_path / "top"),
                  "--out-report", str(tmp_path / "r.txt"),
                  "--out-metadata", str(tmp_path / "md.csv")] + args)
    assert rc == code
    assert msg in capsys.readouterr().err


@pytest.mark.logic
def test_a_missing_fasta_directory_is_refused(tmp_path, capsys):
    rc = rs.main(["--fasta-dir", str(tmp_path / "nope"),
                  "--out-dir", str(tmp_path / "top"),
                  "--out-report", str(tmp_path / "r.txt"),
                  "--out-metadata", str(tmp_path / "md.csv")])
    assert rc == 2
    assert "no such directory" in capsys.readouterr().err


@pytest.mark.logic
def test_blank_lines_and_wrapped_sequences_are_read(tmp_path):
    """FASTA in the wild carries blank lines between records and wraps long
    sequences, and both would otherwise corrupt the receptor string."""
    p = tmp_path / "design_0_seq_0.fasta"
    p.write_text(">receptor\nACDEF\nGHIKL\n\n>effector\nVVV\n\n")
    got = rs.read_fasta(p)
    assert got == {"receptor": "ACDEFGHIKL", "effector": "VVV"}
