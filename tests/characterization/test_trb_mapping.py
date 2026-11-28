"""Cover the .trb reader that replaces the guessed residue map.

`rfdiffusion_filter.build_receptor_resnum_map` divides the total de novo length
across the gaps and guesses, which is exact only when at most one segment
carries a length range. `docs/known_defects.md` defect 7 measures what that
costs: on `crystal_auto5A_contig` it misplaced design-region positions for 62
of 64 designs, so negative steering was offered retained scaffold to mutate and
blocked from positions it was meant to build.

`bin/trb_mapping.py` reads RFdiffusion's own answer instead. The tests here
prove two things. The .trb path is exact on the input the guess gets wrong, and
a .trb that cannot be trusted raises rather than returning a partial map,
because a partial map is the failure mode the module exists to remove.

ON THE FIXTURE. No .trb survives in any run tree reachable from this machine:
the pipeline did not publish them and `scripts/clean_finished_run.sh` deletes
`work/`. So these build one, to the layout in RFdiffusion's own writer at
`scripts/run_inference.py` (a plain `pickle.dump` of a dict) with the keys
`rfdiffusion/contigs.py::ContigMap.get_mappings` puts in it. That layout is
corroborated by `analyses/02-design-region-novelty/trb_metrics.py` in
`resurfacing-experiments`, which ran against real salvaged .trb files and reads
`con_ref_pdb_idx`, `con_hal_pdb_idx` and `sampled_mask` exactly this way.

A NAMING TRAP these tests hold to. RFdiffusion's "receptor" is the target chain
it holds fixed, which this project calls the effector. Its "inpaint" chain is
the one carrying the designed region, which this project calls the receptor.
`con_ref_pdb_idx` / `con_hal_pdb_idx` are built from the inpaint chain, so they
are the designed chain's correspondence and need no filtering.
"""
from __future__ import annotations

import pickle
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[2]
BIN = REPO / "bin"
HERE = Path(__file__).resolve().parent
for _p in (str(BIN), str(HERE)):
    if _p not in sys.path:
        sys.path.insert(0, _p)

import rfdiffusion_filter as rf  # noqa: E402
import trb_mapping as tm  # noqa: E402

# ── Fixture builders ─────────────────────────────────────────────────

def rec_atoms(n: int, start: int = 1):
    """`n` design receptor CA atoms, numbered from `start`, 3.8 A apart.

    One atom per residue on a line, which is all the mapping needs: it keys on
    `resnum` and never on geometry.
    """
    return [{"chain": "A", "resnum": start + i, "x": i * 3.8, "y": 0.0,
             "z": 0.0} for i in range(n)]


def trb_dict(*, held, mask, **extra):
    """A .trb holding `held` as its correspondence and `mask` as its contig.

    `held` is `[(design_resnum, input_resnum), ...]`. RFdiffusion stores the
    two halves as separate index-for-index lists of `(chain, resnum)` tuples,
    so this splits them the same way round: `con_ref_pdb_idx` is the INPUT
    numbering and `con_hal_pdb_idx` the DESIGN numbering.

    The four run-metadata keys are included because the real file has them, so
    a reader that assumed the dict held only mappings would pass here and fail
    on a real one.
    """
    doc = {
        "con_ref_pdb_idx": [("A", inp) for _des, inp in held],
        "con_hal_pdb_idx": [("A", des) for des, _inp in held],
        "sampled_mask": [mask] if isinstance(mask, str) else mask,
        "config": {"inference": {"num_designs": 1}},
        "plddt": None,
        "device": "CPU",
        "time": 1.0,
    }
    doc.update(extra)
    return doc


def write_trb(path: Path, doc) -> Path:
    """`pickle.dump`, which is what RFdiffusion's writer does."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "wb") as f:
        pickle.dump(doc, f)
    return path


def two_region_design():
    """The case the guess gets wrong, with its answer stated.

    Contig `A1-10/2-10/A11-20/2-10`: 20 held residues and two de novo segments
    that each declare 2-10. The design really produced 4 and 8. Total 32.

    Held: design 1-10 from input 1-10, design 15-24 from input 11-20. The
    4-mer sits at design 11-14 and the 8-mer at design 25-32, so the de novo
    POSITIONS (0-based) are 10-13 and 24-31.
    """
    held = ([(1 + k, 1 + k) for k in range(10)]
            + [(15 + k, 11 + k) for k in range(10)])
    return {
        "rec": rec_atoms(32),
        "trb": trb_dict(held=held, mask="A1-10/4-4/A11-20/8-8"),
        "declared_contig": "A1-10/2-10/A11-20/2-10 B",
        "true_lengths": [4, 8],
        "true_denovo_positions": list(range(10, 14)) + list(range(24, 32)),
        "fixed_input_resnums": set(range(1, 21)),
    }


def denovo_positions(meta, fixed_input_resnums):
    """Positions the map calls design, which is how downstream decides.

    `derive_design_region` takes exactly this set out of
    `receptor_position_order` and writes it as negsteer's `--design-region`.
    """
    return sorted(i for i, rn in enumerate(meta["receptor_position_order"])
                  if rn not in fixed_input_resnums)


# ── The thing the guess cannot do ────────────────────────────────────

@pytest.mark.logic
def test_two_variable_segments_map_exactly_from_the_trb():
    """4 and 8, not 6 and 6. This is defect 7's input, answered."""
    c = two_region_design()
    _m, meta = tm.build_receptor_resnum_map_from_trb(c["rec"], c["trb"])
    assert meta["per_region_lengths"] == c["true_lengths"]


@pytest.mark.logic
def test_the_guess_gets_that_same_input_wrong():
    """Paired with the test above so the contrast cannot rot.

    The guess divides 12 proportionally by max_len across two segments that
    both declare 2-10, so it cannot tell 4+8 from 6+6 and returns the even
    split. Asserted as today's behaviour, not as correct.
    """
    c = two_region_design()
    _m, meta = rf.build_receptor_resnum_map(
        c["rec"], c["declared_contig"], "A")
    assert meta["per_region_lengths"] == [6, 6]
    assert meta["per_region_lengths"] != c["true_lengths"]


@pytest.mark.logic
def test_the_design_region_positions_are_exact_from_the_trb():
    """The set, not just the count.

    The count is right either way, because the total is recoverable from the
    PDB. The identity is what negative steering acts on, and it is what the
    guess gets wrong.
    """
    c = two_region_design()
    _m, meta = tm.build_receptor_resnum_map_from_trb(c["rec"], c["trb"])
    assert denovo_positions(meta, c["fixed_input_resnums"]) == \
        c["true_denovo_positions"]


@pytest.mark.logic
def test_the_guess_misplaces_four_of_those_positions():
    """Exactly which four, so the failure is a stated quantity.

    The guess puts the first region at 10-15 instead of 10-13, so positions 14
    and 15 are called design when they are retained scaffold, and 24 and 25 are
    called scaffold when they are design.
    """
    c = two_region_design()
    _m, meta = rf.build_receptor_resnum_map(
        c["rec"], c["declared_contig"], "A")
    got = set(denovo_positions(meta, c["fixed_input_resnums"]))
    want = set(c["true_denovo_positions"])
    assert sorted(got - want) == [14, 15]
    assert sorted(want - got) == [24, 25]


@pytest.mark.logic
def test_the_region_atom_ranges_follow_the_real_segments():
    c = two_region_design()
    _m, meta = tm.build_receptor_resnum_map_from_trb(c["rec"], c["trb"])
    assert meta["per_region_atom_ranges"] == [(10, 14), (24, 32)]


@pytest.mark.logic
def test_a_held_position_maps_to_the_input_residue_the_trb_names():
    """The pairs are read in the right direction.

    Design 15 came from input 11. Reading the two lists the other way round
    would return 15 here and shift every fixed residue, which a geometric test
    would not catch because the atoms still line up with each other.
    """
    c = two_region_design()
    m, _meta = tm.build_receptor_resnum_map_from_trb(c["rec"], c["trb"])
    assert m[0] == 1        # design resnum 1  -> input 1
    assert m[14] == 11      # design resnum 15 -> input 11
    assert m[23] == 20      # design resnum 24 -> input 20


# ── Any number of variable segments ──────────────────────────────────

@pytest.mark.logic
@pytest.mark.parametrize("lengths", [[1], [5, 5], [1, 3, 1, 1, 4, 6], [2, 9, 4]])
def test_the_number_of_variable_segments_does_not_matter(lengths):
    """The guess degrades as segments are added; this does not.

    `[1, 3, 1, 1, 4, 6]` is a real realised split, from
    `crystal_auto3A_contig` design_0's own sampled_mask.
    """
    held, mask_parts, design_rn, input_rn = [], [], 1, 1
    for n in lengths:
        for _ in range(3):                      # a 3-residue anchor each time
            held.append((design_rn, input_rn))
            design_rn += 1
            input_rn += 1
        mask_parts.append(f"A{input_rn - 3}-{input_rn - 1}")
        mask_parts.append(f"{n}-{n}")
        design_rn += n                          # the de novo residues
        input_rn += n                           # the input gap they replace
    rec = rec_atoms(design_rn - 1)
    trb = trb_dict(held=held, mask="/".join(mask_parts))
    _m, meta = tm.build_receptor_resnum_map_from_trb(rec, trb)
    assert meta["per_region_lengths"] == lengths


@pytest.mark.logic
def test_an_all_fixed_contig_has_no_regions():
    held = [(1 + k, 1 + k) for k in range(12)]
    trb = trb_dict(held=held, mask="A1-12")
    m, meta = tm.build_receptor_resnum_map_from_trb(rec_atoms(12), trb)
    assert meta["per_region_lengths"] == []
    assert meta["per_region_atom_ranges"] == []
    assert [m[i] for i in range(12)] == list(range(1, 13))


@pytest.mark.logic
def test_two_adjacent_de_novo_segments_stay_two_regions():
    """The reason the regions come from sampled_mask and not from runs.

    `A1-5/3-3/4-4/A6-10` builds seven unheld residues in a row. In the design
    PDB they are one unbroken run, so counting runs would report one region of
    7 where the contig asked for 3 and 4.
    """
    held = ([(1 + k, 1 + k) for k in range(5)]
            + [(13 + k, 6 + k) for k in range(5)])
    trb = trb_dict(held=held, mask="A1-5/3-3/4-4/A6-10")
    _m, meta = tm.build_receptor_resnum_map_from_trb(rec_atoms(17), trb)
    assert meta["per_region_lengths"] == [3, 4]
    assert meta["per_region_atom_ranges"] == [(5, 8), (8, 12)]


@pytest.mark.logic
def test_a_de_novo_residue_cannot_collide_with_an_input_resnum():
    """Downstream calls a residue design exactly when its number is absent
    from the fixed set, so a collision would classify a rebuilt residue as
    retained."""
    c = two_region_design()
    _m, meta = tm.build_receptor_resnum_map_from_trb(c["rec"], c["trb"])
    synthetic = [rn for rn in meta["receptor_position_order"]
                 if rn not in c["fixed_input_resnums"]]
    assert min(synthetic) > max(c["fixed_input_resnums"])


@pytest.mark.logic
def test_the_position_order_covers_every_atom():
    c = two_region_design()
    m, meta = tm.build_receptor_resnum_map_from_trb(c["rec"], c["trb"])
    assert len(meta["receptor_position_order"]) == len(c["rec"])
    assert len(m) == len(c["rec"])


# ── Reading the file ─────────────────────────────────────────────────

@pytest.mark.logic
def test_a_real_pickle_round_trips(tmp_path):
    c = two_region_design()
    p = write_trb(tmp_path / "design_0.trb", c["trb"])
    doc = tm.load_trb(p)
    assert doc["sampled_mask"] == ["A1-10/4-4/A11-20/8-8"]
    assert doc["device"] == "CPU"


@pytest.mark.logic
def test_the_trb_sits_beside_its_pdb():
    assert tm.trb_path_for(Path("/w/x/design_12.pdb")).name == "design_12.trb"


@pytest.mark.logic
def test_a_missing_file_names_itself(tmp_path):
    with pytest.raises(tm.TrbError) as exc:
        tm.load_trb(tmp_path / "absent.trb")
    assert "absent.trb" in str(exc.value)


@pytest.mark.logic
def test_a_file_that_is_not_a_pickle_names_itself(tmp_path):
    p = tmp_path / "design_0.trb"
    p.write_text("this is not a pickle\n")
    with pytest.raises(tm.TrbError) as exc:
        tm.load_trb(p)
    assert "design_0.trb" in str(exc.value)


@pytest.mark.logic
def test_a_pickle_of_the_wrong_type_is_refused(tmp_path):
    p = write_trb(tmp_path / "design_0.trb", ["not", "a", "dict"])
    with pytest.raises(tm.TrbError) as exc:
        tm.load_trb(p)
    assert "not a dict" in str(exc.value)


# ── Refusing a .trb that cannot be trusted ───────────────────────────

@pytest.mark.logic
def test_a_trb_with_no_mappings_is_refused():
    """get_mappings() runs only when the sampler has a contig_map, so a .trb
    without these keys came from a run that recorded no correspondence. There
    is nothing to fall back to inside the file."""
    with pytest.raises(tm.TrbError) as exc:
        tm.fixed_pairs({"config": {}, "plddt": None}, source="d0.trb")
    assert "con_ref_pdb_idx" in str(exc.value)
    assert "d0.trb" in str(exc.value)


@pytest.mark.logic
def test_mismatched_pair_lists_are_refused():
    """The two lists are built index for index from the same filtered list, so
    different lengths mean the file was not written by that code. Zipping to
    the shorter one would drop real correspondences silently."""
    doc = trb_dict(held=[(1, 1), (2, 2)], mask="A1-2")
    doc["con_hal_pdb_idx"] = doc["con_hal_pdb_idx"][:1]
    with pytest.raises(tm.TrbError) as exc:
        tm.fixed_pairs(doc, source="d0.trb")
    assert "2 entries" in str(exc.value) and "1" in str(exc.value)


@pytest.mark.logic
def test_an_unrealised_mask_is_refused():
    """A realised mask records the sampled length as a degenerate range. A
    real range means the file predates sampling, and dividing it is the guess
    this module replaces."""
    with pytest.raises(tm.TrbError) as exc:
        tm.mask_segment_lengths("A1-10/2-10/A11-20", source="d0.trb")
    assert "still a range" in str(exc.value)


@pytest.mark.logic
def test_a_multi_chain_sampled_mask_is_refused():
    """This pipeline designs one chain. Silently taking the first entry of a
    two-chain mask would map the wrong chain's segments onto this one."""
    doc = trb_dict(held=[(1, 1)], mask=["A1-1", "B1-1"])
    with pytest.raises(tm.TrbError) as exc:
        tm.realised_mask(doc, source="d0.trb")
    assert "2 chain entries" in str(exc.value)


@pytest.mark.logic
def test_the_two_records_in_the_trb_must_agree():
    """The mapping comes from the pairs and the regions from the mask. If they
    disagree on the total de novo count, an assumption has broken and neither
    is used, rather than returning a map that is wrong after the first bad
    segment."""
    c = two_region_design()
    doc = dict(c["trb"])
    doc["sampled_mask"] = ["A1-10/4-4/A11-20/9-9"]     # claims 13, pairs say 12
    with pytest.raises(tm.TrbError) as exc:
        tm.build_receptor_resnum_map_from_trb(c["rec"], doc, source="d0.trb")
    assert "disagree" in str(exc.value)


@pytest.mark.logic
def test_a_repeated_design_residue_is_refused():
    """Two input residues claiming one design residue is not a function, and
    dict() would silently keep the last."""
    doc = trb_dict(held=[(1, 1), (1, 7)], mask="A1-1")
    with pytest.raises(tm.TrbError) as exc:
        tm.build_receptor_resnum_map_from_trb(rec_atoms(1), doc,
                                              source="d0.trb")
    assert "more than once" in str(exc.value)


@pytest.mark.logic
def test_a_trb_with_no_sampled_mask_is_refused():
    """The regions come from the mask, so without it there is nothing to
    separate two adjacent de novo segments with."""
    with pytest.raises(tm.TrbError) as exc:
        tm.realised_mask({"config": {}}, source="d0.trb")
    assert "no sampled_mask" in str(exc.value)
    assert "d0.trb" in str(exc.value)


@pytest.mark.logic
def test_the_chain_break_marker_is_not_a_segment():
    """`0` is RFdiffusion's chain break. Counting it as a zero-length de novo
    segment would add a phantom region to per_region_lengths."""
    assert tm.mask_segment_lengths("A1-5/0/A6-10") == []
    assert tm.mask_segment_lengths("A1-5/3-3/0/A6-10") == [3]


@pytest.mark.logic
def test_an_already_unwrapped_mask_is_accepted():
    """Tolerated so a caller that read sampled_mask[0] itself still works."""
    doc = trb_dict(held=[(1, 1)], mask="A1-1")
    doc["sampled_mask"] = "A1-1"
    assert tm.realised_mask(doc) == "A1-1"


# ── The resolver in rfdiffusion_filter ───────────────────────────────

@pytest.mark.logic
def test_the_resolver_prefers_the_trb_and_says_so(tmp_path):
    c = two_region_design()
    p = write_trb(tmp_path / "design_0.trb", c["trb"])
    _m, meta, source = rf.resolve_receptor_resnum_map(
        c["rec"], c["declared_contig"], "A", trb_path=p)
    assert source == "trb"
    assert meta["per_region_lengths"] == c["true_lengths"]


@pytest.mark.logic
def test_the_resolver_falls_back_when_there_is_no_trb(tmp_path):
    """Designs made before the pipeline published .trb files have none and
    still have to be analysable."""
    c = two_region_design()
    _m, meta, source = rf.resolve_receptor_resnum_map(
        c["rec"], c["declared_contig"], "A",
        trb_path=tmp_path / "design_0.trb")
    assert source == "contig_guess"
    assert meta["per_region_lengths"] == [6, 6]


@pytest.mark.logic
def test_the_resolver_falls_back_on_an_unusable_trb(tmp_path, capsys):
    """And warns, so the log says which route produced the numbers."""
    c = two_region_design()
    doc = dict(c["trb"])
    doc["sampled_mask"] = ["A1-10/4-4/A11-20/9-9"]
    p = write_trb(tmp_path / "design_0.trb", doc)
    _m, _meta, source = rf.resolve_receptor_resnum_map(
        c["rec"], c["declared_contig"], "A", trb_path=p)
    assert source == "contig_guess"
    assert "disagree" in capsys.readouterr().err


@pytest.mark.logic
def test_require_trb_turns_the_fallback_off(tmp_path):
    c = two_region_design()
    with pytest.raises(tm.TrbError) as exc:
        rf.resolve_receptor_resnum_map(
            c["rec"], c["declared_contig"], "A",
            trb_path=tmp_path / "design_0.trb", require_trb=True)
    assert "no .trb" in str(exc.value)


@pytest.mark.logic
def test_require_trb_also_refuses_an_unusable_one(tmp_path):
    c = two_region_design()
    doc = dict(c["trb"])
    del doc["con_ref_pdb_idx"]
    p = write_trb(tmp_path / "design_0.trb", doc)
    with pytest.raises(tm.TrbError):
        rf.resolve_receptor_resnum_map(
            c["rec"], c["declared_contig"], "A", trb_path=p,
            require_trb=True)


@pytest.mark.logic
def test_the_resolver_with_no_path_at_all_guesses():
    """trb_path=None is the pre-.trb call shape, and must not raise."""
    c = two_region_design()
    _m, _meta, source = rf.resolve_receptor_resnum_map(
        c["rec"], c["declared_contig"], "A")
    assert source == "contig_guess"
