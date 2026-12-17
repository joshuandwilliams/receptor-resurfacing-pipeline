"""Cover the stage that converts the input complex for RFD4-Proteina.

RFD4 refuses a PDB outright, in
`condition_spec._validate_structure_file_suffix`, so this conversion is not
a convenience. The risk it carries is that the contig and the structure
disagree: `bin/rfd4_spec.py` writes a carried chain into the contig using a
residue extent, and if the conversion moved a residue number, a contig
naming the old one still parses, still runs, and holds the wrong residues.

So `rfd4_prep` measures extents on the CIF it wrote rather than on the PDB
it read, and `check_round_trip` compares the two. These tests pin that
comparison, the water filtering that decides what an extent even covers,
and the refusals.

WHAT IS NOT COVERED HERE, AND WHY. `_load`, `_write_cif` and `_extents`
carry `# pragma: no cover`: atomworks is installed only in the RFD4
container, and the logic tier runs on the `test` extra, which has no
structure library. The tests below drive `main` with those three
monkeypatched, so everything around them is exercised. The real path was
checked separately against RFD4-Proteina v0.0.3's own
`load_condition_spec_inputs`, `apply_contig` and `_apply_conditions` on
`tests/rfdiffusion/data/pikp1_avrpikf_complex.pdb`, which accepted the
written CIF and held 2218 of 2218 kept atoms under C_SEQ and every kept
atom with coordinates under C_CRD.
"""
from __future__ import annotations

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

import rfd4_prep as rp  # noqa: E402

FIXTURE_CONTIG = "A1-32/10-20/A46-72/6-6 C"
FIXTURE_RFD4 = "A1-32, 10-20, A46-72, 6, /0, C32-113"


# ── extents_from_arrays ──────────────────────────────────────────────


@pytest.mark.logic
def test_extents_span_each_chain():
    got = rp.extents_from_arrays(
        ["A", "A", "A", "C", "C"], [1, 50, 78, 32, 113]
    )
    assert got == {"A": (1, 78), "C": (32, 113)}


@pytest.mark.logic
def test_waters_do_not_stretch_a_chain_extent():
    """The fixture's chain C is 82 polymer residues over 32..113 plus HOH
    records numbered above them. Counting the waters reports 32..228, and a
    contig written from that names residues that are not polymer."""
    chain = ["C"] * 4
    res = [32, 113, 200, 228]
    names = ["ALA", "LYS", "HOH", "HOH"]
    assert rp.extents_from_arrays(chain, res, names) == {"C": (32, 113)}


@pytest.mark.logic
@pytest.mark.parametrize("water", ["HOH", "hoh", " WAT ", "DOD"])
def test_every_water_spelling_is_filtered(water):
    got = rp.extents_from_arrays(["C", "C"], [10, 99], ["ALA", water])
    assert got == {"C": (10, 10)}


@pytest.mark.logic
def test_waters_are_kept_when_filtering_is_turned_off():
    got = rp.extents_from_arrays(
        ["C", "C"], [10, 99], ["ALA", "HOH"], drop_waters=False
    )
    assert got == {"C": (10, 99)}


@pytest.mark.logic
def test_residues_out_of_order_still_give_the_true_span():
    got = rp.extents_from_arrays(["A", "A", "A"], [50, 1, 78])
    assert got == {"A": (1, 78)}


@pytest.mark.logic
def test_mismatched_array_lengths_raise():
    with pytest.raises(rp.Rfd4PrepError, match="differ in length"):
        rp.extents_from_arrays(["A", "A"], [1])
    with pytest.raises(rp.Rfd4PrepError, match="res_name has length"):
        rp.extents_from_arrays(["A"], [1], ["ALA", "GLY"])


@pytest.mark.logic
def test_a_structure_of_nothing_but_water_raises():
    with pytest.raises(rp.Rfd4PrepError, match="no polymer residues"):
        rp.extents_from_arrays(["C", "C"], [1, 2], ["HOH", "HOH"])


# ── check_round_trip ─────────────────────────────────────────────────


@pytest.mark.logic
def test_matching_numbering_passes_silently():
    assert rp.check_round_trip({"A": (1, 78)}, {"A": (1, 78)}) is None


@pytest.mark.logic
def test_a_shifted_residue_number_aborts_and_names_the_chain():
    """The quiet failure this check exists to make loud."""
    with pytest.raises(rp.Rfd4PrepError) as exc:
        rp.check_round_trip({"A": (1, 78), "C": (32, 113)},
                            {"A": (1, 78), "C": (33, 114)})
    msg = str(exc.value)
    assert "changed the residue numbering" in msg
    assert "chain C: input (32, 113), written CIF (33, 114)" in msg
    assert "chain A" not in msg


@pytest.mark.logic
def test_a_chain_lost_in_conversion_aborts():
    with pytest.raises(rp.Rfd4PrepError, match="chain C: input"):
        rp.check_round_trip({"A": (1, 78), "C": (32, 113)}, {"A": (1, 78)})


# ── build_spec ───────────────────────────────────────────────────────


@pytest.mark.logic
def test_build_spec_emits_the_contig_rfd4_accepted():
    got = rp.build_spec(
        FIXTURE_CONTIG, {"A": (1, 78), "C": (32, 113)}, "prepared.cif"
    )
    assert got["design"]["contig"] == FIXTURE_RFD4
    assert got["design"]["input"] == "prepared.cif"


@pytest.mark.logic
def test_a_contig_naming_an_absent_chain_raises_before_the_job_starts():
    with pytest.raises(rp.Rfd4PrepError, match=r"does not hold"):
        rp.build_spec(FIXTURE_CONTIG, {"A": (1, 78)}, "prepared.cif")


@pytest.mark.logic
@pytest.mark.parametrize("hotspot,expected", [
    ("", []),
    ("   ", []),
    ("C45", ["sel('C/*/45')"]),
    ("C45, C60", ["sel('C/*/45')", "sel('C/*/60')"]),
    ("C45,,C60", ["sel('C/*/45')", "sel('C/*/60')"]),
])
def test_hotspots_are_split_on_commas_and_blanks_ignored(hotspot, expected):
    got = rp.build_spec(
        FIXTURE_CONTIG, {"A": (1, 78), "C": (32, 113)}, "prepared.cif",
        hotspot=hotspot,
    )
    cond = got["design"]["conditions"]
    if expected:
        assert [e["select"] for e in cond["C_HOT"][True]] == expected
    else:
        assert "C_HOT" not in cond


# ── main ─────────────────────────────────────────────────────────────


class FakeArray:
    """The three fields `_extents` reads, and nothing else."""

    def __init__(self, chain_id, res_id, res_name):
        self.chain_id = chain_id
        self.res_id = res_id
        self.res_name = res_name


def fixture_array():
    return FakeArray(
        ["A", "A", "C", "C"], [1, 78, 32, 113], ["GLY", "LYS", "ALA", "VAL"]
    )


@pytest.fixture
def stub_structure(monkeypatch):
    """Stand in for atomworks, recording what would have been written."""
    written = {}

    def fake_load(path):
        return fixture_array()

    def fake_write(arr, path):
        written["path"] = Path(path)
        Path(path).write_text("# fake cif\n")

    monkeypatch.setattr(rp, "_load", fake_load)
    monkeypatch.setattr(rp, "_write_cif", fake_write)
    return written


@pytest.mark.logic
def test_main_writes_both_files_and_reports_success(tmp_path, stub_structure,
                                                    capsys):
    pdb = tmp_path / "in.pdb"
    pdb.write_text("ATOM\n")
    cif = tmp_path / "out" / "prepared.cif"
    spec = tmp_path / "out" / "spec.json"
    rc = rp.main([
        "--input-pdb", str(pdb), "--contigs", FIXTURE_CONTIG,
        "--out-cif", str(cif), "--out-spec", str(spec),
    ])
    assert rc == 0
    body = json.loads(spec.read_text())["design"]
    assert body["contig"] == FIXTURE_RFD4
    # The spec points at the CIF by name, so the two travel together into
    # the task directory without an absolute path baked in.
    assert body["input"] == "prepared.cif"
    assert set(body["conditions"]) == {"C_CRD", "C_SEQ"}
    out = capsys.readouterr().out
    assert "A 1-78, C 32-113" in out


@pytest.mark.logic
def test_main_refuses_a_missing_input(tmp_path, capsys):
    rc = rp.main([
        "--input-pdb", str(tmp_path / "nope.pdb"), "--contigs", FIXTURE_CONTIG,
        "--out-cif", str(tmp_path / "a.cif"),
        "--out-spec", str(tmp_path / "a.json"),
    ])
    assert rc == 2
    assert "no such input" in capsys.readouterr().err


@pytest.mark.logic
def test_main_reports_a_contig_that_names_an_absent_chain(tmp_path,
                                                          stub_structure,
                                                          capsys):
    pdb = tmp_path / "in.pdb"
    pdb.write_text("ATOM\n")
    rc = rp.main([
        "--input-pdb", str(pdb), "--contigs", "A1-32/10-20/A46-72 Z",
        "--out-cif", str(tmp_path / "a.cif"),
        "--out-spec", str(tmp_path / "a.json"),
    ])
    assert rc == 1
    assert "does not hold" in capsys.readouterr().err


@pytest.mark.logic
def test_main_aborts_when_the_conversion_renumbers(tmp_path, monkeypatch,
                                                   capsys):
    """Second read differs from the first, which is the drift the check
    exists to catch."""
    seen = {"n": 0}

    def drifting_load(path):
        seen["n"] += 1
        if seen["n"] == 1:
            return fixture_array()
        return FakeArray(["A", "A", "C", "C"], [1, 78, 33, 114],
                         ["GLY", "LYS", "ALA", "VAL"])

    monkeypatch.setattr(rp, "_load", drifting_load)
    monkeypatch.setattr(rp, "_write_cif",
                        lambda arr, path: Path(path).write_text("x"))
    pdb = tmp_path / "in.pdb"
    pdb.write_text("ATOM\n")
    rc = rp.main([
        "--input-pdb", str(pdb), "--contigs", FIXTURE_CONTIG,
        "--out-cif", str(tmp_path / "a.cif"),
        "--out-spec", str(tmp_path / "a.json"),
    ])
    assert rc == 1
    assert "changed the residue numbering" in capsys.readouterr().err
    assert not (tmp_path / "a.json").exists()


@pytest.mark.logic
def test_main_passes_the_design_chain_and_name_through(tmp_path,
                                                       stub_structure):
    pdb = tmp_path / "in.pdb"
    pdb.write_text("ATOM\n")
    spec = tmp_path / "spec.json"
    rc = rp.main([
        "--input-pdb", str(pdb), "--contigs", FIXTURE_CONTIG,
        "--out-cif", str(tmp_path / "a.cif"), "--out-spec", str(spec),
        "--design-chain", "C", "--name", "resurface",
    ])
    assert rc == 0
    body = json.loads(spec.read_text())
    assert set(body) == {"resurface"}
    assert body["resurface"]["contig"].startswith("C32-113, /0, ")


@pytest.mark.logic
def test_main_reports_a_malformed_hotspot(tmp_path, stub_structure, capsys):
    pdb = tmp_path / "in.pdb"
    pdb.write_text("ATOM\n")
    rc = rp.main([
        "--input-pdb", str(pdb), "--contigs", FIXTURE_CONTIG,
        "--out-cif", str(tmp_path / "a.cif"),
        "--out-spec", str(tmp_path / "a.json"),
        "--hotspot", "not-a-hotspot",
    ])
    assert rc == 1
    assert "hotspot" in capsys.readouterr().err
