"""Cover the stage that reads RFD4-Proteina's generated CIFs.

This module answers the one question everything downstream keys off: which
residues of the designed chain are de novo and which are retained scaffold.
The old answer divided a total de novo length across the contig's gaps and
guessed, and `docs/known_defects.md` defect 7 measures what that cost --
62 of 64 designs mis-mapped on `crystal_auto5A_contig`, so negative
steering was offered scaffold to mutate and blocked from positions it was
meant to build.

RFD4 writes the answer per atom, in the `SA_SRC` column. So the tests here
pin that the column is read rather than inferred, that a CIF without it is
refused rather than guessed at, and that the metrics file this writes is
still the shape `bin/derive_design_region.py` and
`bin/derive_true_interface.py` consume -- those two are the gate to the
whole negative-steering half, and they are not being changed.

CHECKED AGAINST A REAL GENERATED FILE, not only against these fixtures.
`rfd4_filter` was run over the CIF from the October container test
(a PD-L1 binder, chain B designed, chain A target). It found 157 contacts
and 65 de novo residues, and the sequence it read out of `_atom_site`
matched RFD4's own `_entity_poly` record character for character at 65 of
65. Both derivers then ran on its output unchanged, giving a 1..65 design
region and 27 interface positions.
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

import rfd4_filter as rf  # noqa: E402


# ── Fixture builders ─────────────────────────────────────────────────


def atom(chain, resnum, resname, name, x, y, z, src):
    return {"chain": chain, "resnum": resnum, "resname": resname,
            "atom": name, "x": x, "y": y, "z": z, "src": src}


def two_chain_atoms():
    """Designed chain A, three residues, the middle one de novo.

    Chain B sits 3 A away from residue 2 only, so exactly one residue pair
    is in contact at a 5 A cutoff and it is a de novo one.
    """
    return [
        atom("A", 1, "GLY", "CA", 0.0, 0.0, 0.0, "A10"),
        atom("A", 2, "ALA", "CA", 0.0, 0.0, 10.0, "."),
        atom("A", 3, "LYS", "CA", 0.0, 0.0, 20.0, "A12"),
        atom("B", 1, "VAL", "CA", 0.0, 3.0, 10.0, "C40"),
    ]


def write_cif(path, atoms, with_src=True, rows=True):
    """A minimal CIF carrying the columns read_atom_table asks for."""
    cols = ["label_asym_id", "auth_seq_id", "label_comp_id", "label_atom_id",
            "Cartn_x", "Cartn_y", "Cartn_z"]
    if with_src:
        cols.append(rf.SA_SRC_COLUMN)
    lines = ["data_test", "#", "loop_"]
    lines += [f"_atom_site.{c}" for c in cols]
    if rows:
        for a in atoms:
            vals = [a["chain"], str(a["resnum"]), a["resname"], a["atom"],
                    f"{a['x']:.3f}", f"{a['y']:.3f}", f"{a['z']:.3f}"]
            if with_src:
                vals.append(a["src"])
            lines.append(" ".join(vals))
    lines.append("#")
    Path(path).write_text("\n".join(lines) + "\n")


# ── Reading the CIF ──────────────────────────────────────────────────


@pytest.mark.logic
def test_atoms_round_trip_through_a_cif(tmp_path):
    p = tmp_path / "d.cif"
    write_cif(p, two_chain_atoms())
    got = rf.read_atom_table(p)
    assert len(got) == 4
    assert got[1]["src"] == "."
    assert got[0]["chain"] == "A" and got[0]["resname"] == "GLY"
    assert got[3]["z"] == pytest.approx(10.0)


@pytest.mark.logic
def test_a_cif_without_the_provenance_column_is_refused(tmp_path):
    """Without SA_SRC there is no way to tell de novo from retained, and
    guessing is the failure this whole module removes."""
    p = tmp_path / "d.cif"
    write_cif(p, two_chain_atoms(), with_src=False)
    with pytest.raises(rf.Rfd4FilterError, match="no .* column"):
        rf.read_atom_table(p)


@pytest.mark.logic
def test_a_cif_with_no_atoms_is_refused_distinctly(tmp_path):
    """gemmi's find() returns nothing when any tag is missing, so an empty
    file and a wrong-tool file look alike unless told apart."""
    p = tmp_path / "d.cif"
    write_cif(p, [], rows=False)
    with pytest.raises(rf.Rfd4FilterError, match="no _atom_site rows"):
        rf.read_atom_table(p)


# ── Which residues are de novo ───────────────────────────────────────


@pytest.mark.logic
def test_de_novo_residues_come_from_the_provenance_column():
    assert rf.design_residues(two_chain_atoms(), "A") == [2]


@pytest.mark.logic
def test_a_question_mark_counts_as_generated():
    """CIF spells an absent value `.` or `?`, and RFD4 writes `.`; both are
    treated as 'no source' rather than as a chain named `?`."""
    atoms = [atom("A", 1, "GLY", "CA", 0, 0, 0, "?")]
    assert rf.design_residues(atoms, "A") == [1]


@pytest.mark.logic
def test_a_residue_split_between_kept_and_generated_is_refused():
    """Whole residues are either kept or built, so a mix is a malformed
    file rather than a case with a sensible reading."""
    atoms = [
        atom("A", 1, "GLY", "N", 0, 0, 0, "A10"),
        atom("A", 1, "GLY", "CA", 1, 0, 0, "."),
    ]
    with pytest.raises(rf.Rfd4FilterError, match="both kept and generated"):
        rf.design_residues(atoms, "A")


@pytest.mark.logic
def test_residue_order_is_the_order_of_appearance_deduplicated():
    atoms = [
        atom("A", 5, "GLY", "N", 0, 0, 0, "."),
        atom("A", 5, "GLY", "CA", 0, 0, 0, "."),
        atom("A", 1, "ALA", "CA", 0, 0, 0, "."),
    ]
    assert rf.residues_in_order(atoms, "A") == [5, 1]


# ── Contacts ─────────────────────────────────────────────────────────


@pytest.mark.logic
def test_contacts_are_found_across_the_interface_only():
    got = rf.contact_pairs(two_chain_atoms(), "A", "B", 5.0)
    assert got == [(2, 1)]


@pytest.mark.logic
def test_a_wider_cutoff_finds_more_pairs():
    got = rf.contact_pairs(two_chain_atoms(), "A", "B", 12.0)
    assert got == [(1, 1), (2, 1), (3, 1)]


@pytest.mark.logic
def test_no_contacts_when_the_chains_are_far_apart():
    assert rf.contact_pairs(two_chain_atoms(), "A", "B", 1.0) == []


@pytest.mark.logic
def test_a_partner_far_along_x_is_rejected_without_the_full_distance():
    """The x-axis early exit. Separating along x alone drives the branch
    that the other fixtures, which sit at x = 0 throughout, never reach."""
    atoms = [
        atom("A", 1, "GLY", "CA", 0.0, 0.0, 0.0, "."),
        atom("B", 1, "VAL", "CA", 50.0, 0.0, 0.0, "C40"),   # far in x
        atom("B", 2, "LEU", "CA", 2.0, 0.0, 0.0, "C41"),    # near in x
    ]
    assert rf.contact_pairs(atoms, "A", "B", 5.0) == [(1, 2)]


# ── Sequence ─────────────────────────────────────────────────────────


@pytest.mark.logic
def test_sequence_is_one_letter_in_residue_order():
    assert rf.one_letter_sequence(two_chain_atoms(), "A") == "GAK"


@pytest.mark.logic
def test_an_unknown_residue_becomes_x_rather_than_vanishing():
    """Dropping it would shorten the sequence and silently shift every
    positional index taken into it."""
    atoms = [atom("A", 1, "GLY", "CA", 0, 0, 0, "."),
             atom("A", 2, "MSE", "CA", 0, 0, 0, ".")]
    assert rf.one_letter_sequence(atoms, "A") == "GX"


# ── Split PDB ────────────────────────────────────────────────────────


@pytest.mark.logic
def test_split_pdb_renames_the_chains_to_a_and_b():
    """Every post-design consumer assumes A is the designed chain and B the
    effector; RFD4 keeps the input ids, which here are A and B but on the
    resurfacing fixture are A and C."""
    lines = rf.split_pdb_lines(two_chain_atoms(), "A", "B")
    atoms = [ln for ln in lines if ln.startswith("ATOM")]
    assert len(atoms) == 4
    assert [ln[21] for ln in atoms] == ["A", "A", "A", "B"]
    assert lines.count("TER") == 2
    assert lines[-1] == "END"


@pytest.mark.logic
def test_split_pdb_renames_a_non_b_effector_chain():
    atoms = [atom("A", 1, "GLY", "CA", 0, 0, 0, "."),
             atom("C", 7, "VAL", "CA", 1, 1, 1, "C7")]
    lines = [ln for ln in rf.split_pdb_lines(atoms, "A", "C")
             if ln.startswith("ATOM")]
    assert [ln[21] for ln in lines] == ["A", "B"]
    # The effector keeps its own residue number, which is what the
    # effector FASTA and the negsteer reference pose are indexed by.
    assert lines[1][22:26].strip() == "7"


# ── The metrics entry ────────────────────────────────────────────────


@pytest.mark.logic
def test_entry_carries_the_fields_the_negsteer_derivers_read():
    """derive_design_region intersects these two lists; derive_true_interface
    reads the third. They are the gate to the whole steering half."""
    e = rf.build_entry("design_0", two_chain_atoms(), "A", "B", 5.0, 0.0)
    assert e["receptor_position_order"] == [1, 2, 3]
    assert e["per_design_design_residues"] == [2]
    assert e["receptor_contact_residues"] == [2]
    assert e["design"] == "design_0"


@pytest.mark.logic
def test_mapping_source_records_that_nothing_was_guessed():
    e = rf.build_entry("design_0", two_chain_atoms(), "A", "B", 5.0, 0.0)
    assert e["mapping_source"] == "sa_src"


@pytest.mark.logic
def test_contact_fractions_are_counted_against_the_de_novo_set():
    e = rf.build_entry("design_0", two_chain_atoms(), "A", "B", 12.0, 0.0)
    assert e["n_contact_pairs"] == 3
    assert e["n_contacts_in_design"] == 1      # only residue 2 is de novo
    assert e["n_contacts_outside_design"] == 2
    assert e["frac_contacts_in_design"] == pytest.approx(1 / 3, abs=1e-4)


@pytest.mark.logic
@pytest.mark.parametrize("threshold,expected", [(0.0, True), (0.3, True),
                                                (0.4, False), (1.0, False)])
def test_the_gate_compares_the_fraction_against_the_threshold(threshold,
                                                              expected):
    e = rf.build_entry("d", two_chain_atoms(), "A", "B", 12.0, threshold)
    assert e["passes_filter"] is expected


@pytest.mark.logic
def test_a_design_with_no_contacts_fails_whatever_the_threshold():
    e = rf.build_entry("d", two_chain_atoms(), "A", "B", 1.0, 0.0)
    assert e["n_contact_pairs"] == 0
    assert e["passes_filter"] is False


@pytest.mark.logic
def test_an_absent_design_chain_is_refused_by_name():
    with pytest.raises(rf.Rfd4FilterError, match="holds no residues"):
        rf.build_entry("d", two_chain_atoms(), "Z", "B", 8.0, 0.0)


@pytest.mark.logic
def test_coverage_is_zero_rather_than_a_division_by_zero():
    """A chain with nothing de novo is a degenerate contig, not a crash."""
    atoms = [atom("A", 1, "GLY", "CA", 0, 0, 0, "A10"),
             atom("B", 1, "VAL", "CA", 0, 1, 0, "C40")]
    e = rf.build_entry("d", atoms, "A", "B", 5.0, 0.0)
    assert e["design_region_coverage"] == 0.0
    assert e["per_design_design_residues"] == []


# ── main ─────────────────────────────────────────────────────────────


@pytest.mark.logic
def test_main_writes_metrics_split_pdbs_and_fastas(tmp_path, capsys):
    designs = tmp_path / "designs"
    designs.mkdir()
    write_cif(designs / "design_0_generated.cif", two_chain_atoms())
    write_cif(designs / "design_1_generated.cif", two_chain_atoms())

    rc = rf.main([
        "--design-dir", str(designs), "--design-chain", "A",
        "--effector-chain", "B", "--contact-cutoff", "5.0",
        "--out-metrics", str(tmp_path / "m.json"),
        "--out-summary", str(tmp_path / "s.json"),
        "--split-dir", str(tmp_path / "split"),
        "--fasta-dir", str(tmp_path / "fastas"),
        "--passing-list", str(tmp_path / "passing.txt"),
    ])
    assert rc == 0

    metrics = json.loads((tmp_path / "m.json").read_text())
    # The "_generated" suffix rfd4-generate appends is stripped, so design
    # stems stay the keys the downstream joins use.
    assert [e["design"] for e in metrics["designs"]] == ["design_0", "design_1"]

    summary = json.loads((tmp_path / "s.json").read_text())
    assert summary["n_total"] == 2 and summary["n_passing"] == 2
    assert (tmp_path / "passing.txt").read_text().split() == ["design_0",
                                                              "design_1"]
    assert (tmp_path / "split" / "design_0.pdb").exists()
    # seq_0, because the co-designed sequence is this backbone's first
    # sequence and the design_N_seq_M naming has to survive the swap.
    assert (tmp_path / "fastas" / "design_1_seq_0.fasta").read_text().startswith(
        ">receptor\nGAK\n>effector\n"
    )
    assert "2/2 designs pass" in capsys.readouterr().out


@pytest.mark.logic
def test_main_refuses_a_directory_with_no_cifs(tmp_path, capsys):
    empty = tmp_path / "empty"
    empty.mkdir()
    rc = rf.main(["--design-dir", str(empty), "--design-chain", "A",
                  "--effector-chain", "B"])
    assert rc == 1
    assert "no .cif files" in capsys.readouterr().err


@pytest.mark.logic
def test_main_reports_a_malformed_design_rather_than_half_writing(tmp_path,
                                                                  capsys):
    designs = tmp_path / "designs"
    designs.mkdir()
    # design_0, not "bad": the stem guard runs first, and this test is
    # about the provenance column rather than the name.
    write_cif(designs / "design_0.cif", two_chain_atoms(), with_src=False)
    rc = rf.main([
        "--design-dir", str(designs), "--design-chain", "A",
        "--effector-chain", "B",
        "--out-metrics", str(tmp_path / "m.json"),
        "--out-summary", str(tmp_path / "s.json"),
        "--split-dir", str(tmp_path / "split"),
        "--fasta-dir", str(tmp_path / "fastas"),
        "--passing-list", str(tmp_path / "p.txt"),
    ])
    assert rc == 1
    assert not (tmp_path / "m.json").exists()
    assert "no " + rf.SA_SRC_COLUMN in capsys.readouterr().err


@pytest.mark.logic
def test_main_filters_against_the_threshold(tmp_path):
    designs = tmp_path / "designs"
    designs.mkdir()
    write_cif(designs / "design_0.cif", two_chain_atoms())
    rc = rf.main([
        "--design-dir", str(designs), "--design-chain", "A",
        "--effector-chain", "B", "--contact-cutoff", "12.0",
        "--min-design-region-contact-frac", "0.9",
        "--out-metrics", str(tmp_path / "m.json"),
        "--out-summary", str(tmp_path / "s.json"),
        "--split-dir", str(tmp_path / "split"),
        "--fasta-dir", str(tmp_path / "fastas"),
        "--passing-list", str(tmp_path / "p.txt"),
    ])
    assert rc == 0
    summary = json.loads((tmp_path / "s.json").read_text())
    assert summary["n_passing"] == 0
    assert summary["filtered_designs"] == ["design_0"]
    assert (tmp_path / "p.txt").read_text() == ""


# ── Inverse-folding sequence mode ────────────────────────────────────


@pytest.mark.logic
def test_fasta_only_numbers_sequences_from_the_given_start(tmp_path):
    """Inverse-folding replicates continue from the co-designed sequence 0
    rather than colliding with it."""
    designs = tmp_path / "ifold"
    designs.mkdir()
    write_cif(designs / "a.cif", two_chain_atoms())
    write_cif(designs / "b.cif", two_chain_atoms())
    rc = rf.main([
        "--design-dir", str(designs), "--design-chain", "A",
        "--effector-chain", "B", "--fasta-only",
        "--design-name", "design_3", "--seq-start", "1",
        "--fasta-dir", str(tmp_path / "f"),
    ])
    assert rc == 0
    assert sorted(p.name for p in (tmp_path / "f").iterdir()) == [
        "design_3_seq_1.fasta", "design_3_seq_2.fasta"
    ]
    assert (tmp_path / "f" / "design_3_seq_1.fasta").read_text() == (
        ">receptor\nGAK\n>effector\nV\n"
    )
    # No metrics, no split PDBs: there is no new geometry to score.
    assert not (tmp_path / "split").exists()


@pytest.mark.logic
def test_fasta_only_without_a_design_name_is_refused(tmp_path, capsys):
    designs = tmp_path / "ifold"
    designs.mkdir()
    write_cif(designs / "a.cif", two_chain_atoms())
    rc = rf.main(["--design-dir", str(designs), "--design-chain", "A",
                  "--effector-chain", "B", "--fasta-only",
                  "--fasta-dir", str(tmp_path / "f")])
    assert rc == 2
    assert "--fasta-only needs --design-name" in capsys.readouterr().err


@pytest.mark.logic
def test_fasta_only_reports_a_malformed_cif(tmp_path, capsys):
    designs = tmp_path / "ifold"
    designs.mkdir()
    write_cif(designs / "a.cif", two_chain_atoms(), with_src=False)
    rc = rf.main(["--design-dir", str(designs), "--design-chain", "A",
                  "--effector-chain", "B", "--fasta-only",
                  "--design-name", "design_3",
                  "--fasta-dir", str(tmp_path / "f")])
    assert rc == 1
    assert rf.SA_SRC_COLUMN in capsys.readouterr().err


# ── The design-stem guard ────────────────────────────────────────────


@pytest.mark.logic
@pytest.mark.parametrize("stem", ["design_0", "design_7", "design_63"])
def test_a_well_formed_design_stem_is_accepted(stem):
    assert rf.check_design_stem(stem) is None


@pytest.mark.logic
@pytest.mark.parametrize("stem", [
    "rfd4_short_test_0",      # named after the project, the real regression
    "design",                 # no replicate index
    "design_0_extra",
    "Design_0",
])
def test_a_stem_the_joins_would_drop_is_refused(stem):
    """main.nf parses ^(design_\\d+)_seq_\\d+$ and silently drops anything
    else, so the whole steering half runs on an empty channel and Nextflow
    still reports success. That is caught here instead."""
    with pytest.raises(rf.Rfd4FilterError, match="design_<N>"):
        rf.check_design_stem(stem)


@pytest.mark.logic
def test_main_refuses_a_run_whose_stems_would_be_dropped(tmp_path, capsys):
    designs = tmp_path / "designs"
    designs.mkdir()
    write_cif(designs / "rfd4_short_test_0_generated.cif", two_chain_atoms())
    rc = rf.main([
        "--design-dir", str(designs), "--design-chain", "A",
        "--effector-chain", "B",
        "--out-metrics", str(tmp_path / "m.json"),
        "--out-summary", str(tmp_path / "s.json"),
        "--split-dir", str(tmp_path / "split"),
        "--fasta-dir", str(tmp_path / "fastas"),
        "--passing-list", str(tmp_path / "p.txt"),
    ])
    assert rc == 1
    err = capsys.readouterr().err
    assert "design_<N>" in err and "--name design" in err
    assert not (tmp_path / "m.json").exists()
