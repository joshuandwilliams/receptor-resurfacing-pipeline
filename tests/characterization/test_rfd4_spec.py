"""Cover the RFdiffusion-contig to RFD4-Proteina-spec translator.

`bin/rfd4_spec.py` crosses two grammars that look alike and are not, into a
model where keeping a residue and holding it in place are separate
statements. Both failure modes here are silent. A contig token written in the
wrong separator is a parse error RFD4 raises inside the container, minutes
into a GPU job; a kept segment left out of `conditions:` is not an error at
all, and the model regenerates residues the contig said to keep.

So these tests pin three things:

  1. The exact emitted contig for this repo's own fixture and campaign
     contigs, so a change to the separator, token order or carried-chain
     form cannot pass unnoticed.
  2. That every residue the contig keeps also appears in a `C_CRD` and a
     `C_SEQ` selector. This is the invariant the module exists to hold, and
     it is checked structurally rather than by string match, so it survives a
     change in how selectors are rendered.
  3. That the cases the module refuses do raise, rather than emitting a spec
     that quietly designs something else.

ON THE EXPECTED CONTIG. `A1-32, 10-20, A46-72, 6, /0, C32-113` is not written
from the grammar alone. It was run through RFD4-Proteina v0.0.3's own
`apply_contig` and `_apply_conditions` against
`tests/rfdiffusion/data/pikp1_avrpikf_complex.pdb`, which accepted it and
assembled chain A at res_id 1..61 (59 preserved plus two collapsed expandable
placeholders) and chain C at 1..82, with `original_res_id` 1..72 and 32..113
respectively. The conditions covered 1097 of 1097 kept heavy atoms and 0 of 2
de novo atoms. The remaining 1123 atoms of that structure are hydrogen
placeholders the parser adds with no coordinates, which is what the
`has_nan_coord()` guard in the C_CRD selectors is for.

ON THE FIXTURE EXTENTS. Chain C of that PDB is 82 polymer residues numbered
32..113 with no internal gaps. A structure reader that counts the 28 HOH
records in the same chain reports 110 residues spanning 32..228 instead,
which is waters, not disorder. The extents here are the polymer ones.
"""
from __future__ import annotations

import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
BIN = REPO / "bin"
HERE = Path(__file__).resolve().parent
for _p in (str(BIN), str(HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from contig_spec import ContigSpec  # noqa: E402
import rfd4_spec as rs  # noqa: E402

# Polymer extents of tests/rfdiffusion/data/pikp1_avrpikf_complex.pdb.
FIXTURE_EXTENTS = {"A": (1, 78), "C": (32, 113)}
FIXTURE_CONTIG = "A1-32/10-20/A46-72/6-6 C"
FIXTURE_RFD4 = "A1-32, 10-20, A46-72, 6, /0, C32-113"


# ── Helpers ──────────────────────────────────────────────────────────


def selectors(conditions, arm):
    """The selector strings under one condition arm."""
    return [e["select"] for e in conditions[arm][True]]


def residues_named(selector_text):
    """Every residue number a selector mentions, as a set.

    Reads the bracketed res_id list form that `_range_selector` writes. A
    whole-chain selector names no residues and yields an empty set, so the
    coverage test below pairs it with the chain's extent instead.
    """
    if "[" not in selector_text:
        return set()
    body = selector_text.split("[", 1)[1].split("]", 1)[0]
    out = set()
    for part in body.split(","):
        part = part.strip()
        if "-" in part:
            lo, hi = part.split("-", 1)
            out |= set(range(int(lo), int(hi) + 1))
        elif part:
            out.add(int(part))
    return out


def covered(conditions, arm, extents):
    """Residues the arm's selectors hold, per chain."""
    out = {}
    for text in selectors(conditions, arm):
        chain = text.split("'", 1)[1][0]
        named = residues_named(text)
        if not named:
            lo, hi = extents[chain]
            named = set(range(lo, hi + 1))
        out.setdefault(chain, set()).update(named)
    return out


def kept_residues(spec, extents):
    """Every input residue the contig keeps, per chain, from the ContigSpec."""
    out = {}
    for chain in spec.chains:
        got = rs.kept_ranges(chain, extents.get(chain.chain_id))
        out[chain.chain_id] = {
            r for start, end in got for r in range(start, end + 1)
        }
    return out


# ── The emitted contig ───────────────────────────────────────────────


@pytest.mark.logic
def test_fixture_contig_matches_the_string_rfd4_accepted():
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    assert rs.rfd4_contig(spec, FIXTURE_EXTENTS) == FIXTURE_RFD4


@pytest.mark.logic
def test_campaign_contig_puts_the_designed_chain_first():
    """`params_example.yml` writes the carried chain first; RFD4 does not.

    The de novo segments are on chain A, so chain A leads the output and the
    carried chain follows after the `/0`, whatever order the input used.
    """
    spec = ContigSpec.from_string("B A1-400/20-30/A426-435")
    got = rs.rfd4_contig(spec, {"A": (1, 435), "B": (5, 120)})
    assert got == "A1-400, 20-30, A426-435, /0, B5-120"


@pytest.mark.logic
def test_separator_is_comma_and_runs_split_on_slash_zero():
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    got = rs.rfd4_contig(spec, FIXTURE_EXTENTS)
    assert "/" not in got.replace("/0", "")
    assert got.count("/0") == len(spec.chains) - 1


@pytest.mark.logic
def test_fixed_length_de_novo_is_written_bare_not_as_a_range():
    """`6-6` in means `6` out, which is what RFD4's own configs write."""
    spec = ContigSpec.from_string("A1-5/6-6/A10-20 B")
    got = rs.rfd4_contig(spec, {"A": (1, 20), "B": (1, 9)})
    assert ", 6, " in got
    assert "6-6" not in got


@pytest.mark.logic
def test_de_novo_range_keeps_both_bounds():
    spec = ContigSpec.from_string("A1-5/10-20/A10-20 B")
    got = rs.rfd4_contig(spec, {"A": (1, 20), "B": (1, 9)})
    assert ", 10-20, " in got


@pytest.mark.logic
def test_break_segment_becomes_a_chain_break_token():
    spec = ContigSpec.from_string("A1-5/0/A10-20")
    got = rs.rfd4_contig(spec, {"A": (1, 20)})
    assert got == "A1-5, /0, A10-20"


@pytest.mark.logic
def test_explicit_design_chain_overrides_the_default():
    spec = ContigSpec.from_string("A1-10/5/A20-30 B")
    got = rs.rfd4_contig(spec, {"A": (1, 30), "B": (1, 40)}, design_chain="B")
    assert got.startswith("B1-40, /0, ")


@pytest.mark.logic
def test_default_design_chain_falls_back_to_the_first_chain():
    """No chain carries a de novo segment, so order decides."""
    spec = ContigSpec.from_string("A1-10 B")
    got = rs.rfd4_contig(spec, {"A": (1, 10), "B": (1, 40)})
    assert got == "A1-10, /0, B1-40"


# ── Conditions hold everything the contig keeps ──────────────────────


@pytest.mark.logic
@pytest.mark.parametrize("arm", ["C_CRD", "C_SEQ"])
def test_every_kept_residue_is_conditioned(arm):
    """The invariant the module exists to hold.

    A preserved segment RFD4's conditions do not name is regenerated with no
    error, so this compares the conditioned set against the kept set rather
    than against a fixed string.
    """
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    cond = rs.rfd4_conditions(spec, FIXTURE_EXTENTS)
    assert covered(cond, arm, FIXTURE_EXTENTS) == kept_residues(
        spec, FIXTURE_EXTENTS
    )


@pytest.mark.logic
def test_de_novo_residues_are_not_conditioned():
    """A1-32 and A46-72 are held; 33..45 and the C-terminal tail are not."""
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    cond = rs.rfd4_conditions(spec, FIXTURE_EXTENTS)
    held = covered(cond, "C_SEQ", FIXTURE_EXTENTS)["A"]
    assert held == set(range(1, 33)) | set(range(46, 73))
    assert not held & set(range(33, 46))


@pytest.mark.logic
def test_coordinate_arm_carries_the_nan_guard_and_sequence_arm_does_not():
    """C_CRD is per-atom, so it guards; C_SEQ is per-residue, so it cannot."""
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    cond = rs.rfd4_conditions(spec, FIXTURE_EXTENTS)
    assert all("has_nan_coord()" in s for s in selectors(cond, "C_CRD"))
    assert not any("has_nan_coord()" in s for s in selectors(cond, "C_SEQ"))


@pytest.mark.logic
def test_crdgrp_is_never_emitted_alongside_crd():
    """They are mutually exclusive per atom, so mixing them would leave the
    relative geometry of receptor and effector unconstrained."""
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    cond = rs.rfd4_conditions(spec, FIXTURE_EXTENTS)
    assert "C_CRDGRP" not in cond


@pytest.mark.logic
def test_a_chain_held_whole_is_selected_by_name_not_by_range():
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    cond = rs.rfd4_conditions(spec, FIXTURE_EXTENTS)
    assert "sel('C')" in selectors(cond, "C_SEQ")


@pytest.mark.logic
def test_a_partly_held_chain_is_selected_by_residue_ranges():
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    cond = rs.rfd4_conditions(spec, FIXTURE_EXTENTS)
    assert "sel('A/*/[1-32, 46-72]')" in selectors(cond, "C_SEQ")


@pytest.mark.logic
def test_a_single_residue_range_renders_without_a_dash():
    spec = ContigSpec.from_string("A5-5/10/A20-30 B")
    cond = rs.rfd4_conditions(spec, {"A": (1, 30), "B": (1, 9)})
    assert "sel('A/*/[5, 20-30]')" in selectors(cond, "C_SEQ")


# ── Hotspots ─────────────────────────────────────────────────────────


@pytest.mark.logic
def test_no_hotspots_means_no_hot_arm():
    """Every campaign in this repo has run with `hotspot: ""`."""
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    for empty in (None, [], [""], ["  "]):
        assert "C_HOT" not in rs.rfd4_conditions(
            spec, FIXTURE_EXTENTS, hotspots=empty
        )


@pytest.mark.logic
def test_a_residue_hotspot_becomes_a_whole_residue_selector():
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    cond = rs.rfd4_conditions(spec, FIXTURE_EXTENTS, hotspots=["C45", "C60"])
    assert selectors(cond, "C_HOT") == ["sel('C/*/45')", "sel('C/*/60')"]


@pytest.mark.logic
def test_an_atom_level_selector_passes_through_untouched():
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    atomic = "sel('C/*/56/[CG,OH]')"
    cond = rs.rfd4_conditions(spec, FIXTURE_EXTENTS, hotspots=[atomic])
    assert selectors(cond, "C_HOT") == [atomic]


@pytest.mark.logic
@pytest.mark.parametrize("bad", ["45", "CC", "chain C 45", "C45x"])
def test_an_unreadable_hotspot_raises(bad):
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    with pytest.raises(rs.Rfd4SpecError, match="hotspot"):
        rs.rfd4_conditions(spec, FIXTURE_EXTENTS, hotspots=[bad])


# ── Refusals ─────────────────────────────────────────────────────────


@pytest.mark.logic
def test_a_carried_chain_with_no_extent_raises():
    """RFD4 has no bare-chain token, so the range has to come from somewhere."""
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    with pytest.raises(rs.Rfd4SpecError, match="no explicit residue range"):
        rs.rfd4_contig(spec, {"A": (1, 78)})


@pytest.mark.logic
def test_a_kept_range_outside_the_chain_raises_here_not_in_the_container():
    """RFD4 raises the same condition, but only once the GPU job is running."""
    spec = ContigSpec.from_string("A1-32/10-20/A46-200 C")
    with pytest.raises(rs.Rfd4SpecError, match="spans only"):
        rs.rfd4_contig(spec, FIXTURE_EXTENTS)


@pytest.mark.logic
def test_a_chain_naming_its_own_ranges_needs_no_extent():
    """An extent is what a bare-letter chain lacks, not what every chain
    needs. A chain whose contig names explicit ranges is self-sufficient, so
    it emits without one -- and gives up the range check in exchange, since
    there is then nothing to check against."""
    spec = ContigSpec.from_string("A1-10/5/A20-30")
    assert rs.rfd4_contig(spec, {}) == "A1-10, 5, A20-30"


@pytest.mark.logic
def test_an_unknown_design_chain_raises():
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    with pytest.raises(rs.Rfd4SpecError, match="not in the contig"):
        rs.rfd4_contig(spec, FIXTURE_EXTENTS, design_chain="Z")


@pytest.mark.logic
def test_an_empty_contig_raises():
    spec = ContigSpec(chains=(), contig_string="")
    with pytest.raises(rs.Rfd4SpecError, match="no chains"):
        rs.rfd4_contig(spec, {})


@pytest.mark.logic
def test_a_passthrough_mixed_into_a_designed_chain_raises():
    """`A1-10/5/A` cannot be written out: which residues the bare letter
    stands for is no longer recoverable once other segments name ranges in
    the same chain."""
    spec = ContigSpec.from_string("A1-10/5/A")
    with pytest.raises(rs.Rfd4SpecError, match="passthrough"):
        rs.rfd4_contig(spec, {"A": (1, 40)})


# ── The assembled spec ───────────────────────────────────────────────


@pytest.mark.logic
def test_rfd4_spec_carries_input_contig_and_conditions_under_one_name():
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    got = rs.rfd4_spec(
        spec, FIXTURE_EXTENTS, input_path="prepared.cif", name="resurface"
    )
    assert set(got) == {"resurface"}
    body = got["resurface"]
    assert body["input"] == "prepared.cif"
    assert body["contig"] == FIXTURE_RFD4
    assert set(body["conditions"]) == {"C_CRD", "C_SEQ"}


@pytest.mark.logic
def test_rfd4_spec_defaults_its_name():
    spec = ContigSpec.from_string(FIXTURE_CONTIG)
    got = rs.rfd4_spec(spec, FIXTURE_EXTENTS, input_path="prepared.cif")
    assert set(got) == {"design"}


@pytest.mark.logic
def test_spec_contig_and_conditions_agree_on_the_design_chain():
    """Both derive the default from the same place, so a contig led by one
    chain cannot be paired with conditions ordered by another."""
    spec = ContigSpec.from_string("B A1-400/20-30/A426-435")
    extents = {"A": (1, 435), "B": (5, 120)}
    body = rs.rfd4_spec(spec, extents, input_path="x.cif")["design"]
    assert body["contig"].startswith("A1-400")
    assert body["conditions"]["C_SEQ"][True][0]["select"].startswith("sel('A")
