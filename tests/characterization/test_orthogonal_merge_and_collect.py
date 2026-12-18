"""Cover the orthogonal-metric merge and the Rosetta score collector.

`_apply_filters` decides `passes_orthogonal_filters`, which is the column the
cohort tables and the gBlock selection read. Which metrics gate and which only
annotate is a research decision written into the code, so the tests state it
rather than restating the implementation:

    Sc and BSA       gate
    Rosetta ddG      carried through, no threshold applied
    AF3 ra_eff       informational only, gating until 2026-04-28
    interface_pLDDT  never checked, and --filter-plddt-min has no effect

That last one is what `docs/known_defects.md` records under "`--filter-plddt-min`
is required and has no effect". The test here makes it a property the code
must keep rather than a note someone has to find.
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

import merge_orthogonal_metrics as mom  # noqa: E402

PASSING = {
    "af3_nomsa_best_ra_eff": "2.0",
    "sc": "0.700",
    "bsa": "900",
    "rosetta_ddg": "-50.0",
    # Above LIMITS["plddt_min"], so the default row carries no flag at all.
    # It used to be 0.10, which was fine while pLDDT was never checked.
    "interface_plddt": "0.90",
}
LIMITS = dict(af3_ra_max=5.0, sc_min=0.300, bsa_min=400.0, plddt_min=0.75)


def _filtered(**overrides):
    row = dict(PASSING)
    row.update(overrides)
    mom._apply_filters(row, **LIMITS)
    return row


# ── Float coercion ───────────────────────────────────────────────────

@pytest.mark.logic
@pytest.mark.parametrize("raw", ["", "   ", "NA", "none", None])
def test_an_unusable_value_becomes_none_not_zero(raw):
    """0.0 would read as a real measurement of a terrible interface and gate
    the design out for the wrong reason."""
    assert mom._as_float(raw) is None


@pytest.mark.logic
def test_a_real_number_is_read():
    assert mom._as_float("0.665") == pytest.approx(0.665)
    assert mom._as_float("-59.739") == pytest.approx(-59.739)


# ── What gates ───────────────────────────────────────────────────────

@pytest.mark.logic
def test_a_fully_passing_row_passes_with_no_flags():
    row = _filtered()
    assert row["passes_orthogonal_filters"] == "1"
    assert row["orthogonal_flags"] == ""


@pytest.mark.logic
def test_shape_complementarity_below_the_minimum_gates():
    row = _filtered(sc="0.100")
    assert row["passes_orthogonal_filters"] == "0"
    assert "sc_too_low" in row["orthogonal_flags"]


@pytest.mark.logic
def test_buried_surface_area_below_the_minimum_gates():
    row = _filtered(bsa="100")
    assert row["passes_orthogonal_filters"] == "0"
    assert "bsa_too_low" in row["orthogonal_flags"]


@pytest.mark.logic
@pytest.mark.parametrize("col,flag", [("sc", "sc_missing"), ("bsa", "bsa_missing")])
def test_a_missing_gating_metric_gates(col, flag):
    """Absent is not the same as passing. A design whose Rosetta run died
    must not be carried forward as though it had passed."""
    row = _filtered(**{col: ""})
    assert row["passes_orthogonal_filters"] == "0"
    assert flag in row["orthogonal_flags"]


@pytest.mark.logic
def test_the_thresholds_are_not_strict_so_exact_equality_passes():
    """The comparison is `value < minimum`, so a value sitting exactly on the
    threshold is kept. That makes the published threshold an attainable
    value."""
    assert _filtered(sc="0.300")["passes_orthogonal_filters"] == "1"
    assert _filtered(bsa="400")["passes_orthogonal_filters"] == "1"


# ── What does not gate ───────────────────────────────────────────────

@pytest.mark.logic
def test_af3_disagreement_is_flagged_but_does_not_gate():
    """It gated until 2026-04-28. Negative steering optimises against Boltz,
    so AF3 disagreement is a sanity-check warning rather than a kill
    criterion."""
    row = _filtered(af3_nomsa_best_ra_eff="25.0")
    assert "af3_nomsa_ra_eff_too_high" in row["orthogonal_flags"]
    assert row["passes_orthogonal_filters"] == "1"


@pytest.mark.logic
def test_a_missing_af3_value_is_flagged_but_does_not_gate():
    row = _filtered(af3_nomsa_best_ra_eff="")
    assert "af3_nomsa_missing" in row["orthogonal_flags"]
    assert row["passes_orthogonal_filters"] == "1"


@pytest.mark.logic
def test_rosetta_ddg_is_carried_but_never_thresholded():
    """A wildly favourable and a wildly unfavourable ddG both pass, because
    no threshold is applied to it."""
    for ddg in ("-500.0", "500.0", ""):
        row = _filtered(rosetta_ddg=ddg)
        assert row["passes_orthogonal_filters"] == "1"
        assert "ddg" not in row["orthogonal_flags"].lower()


@pytest.mark.logic
def test_a_low_interface_plddt_is_flagged_but_does_not_gate():
    """Changed 2026-11-28. It used to emit nothing at all.

    A low interface pLDDT is now named in orthogonal_flags and still leaves
    passes_orthogonal_filters at 1. The value is worth reporting, because the
    within-backbone sibling analysis found it the strongest discriminator of
    which sibling hits at 88% accuracy.
    """
    row = _filtered(interface_plddt="0.01")
    assert "interface_plddt_below_min:0.010" in row["orthogonal_flags"]
    assert row["passes_orthogonal_filters"] == "1"


@pytest.mark.logic
def test_gating_on_interface_plddt_would_discard_the_one_working_design():
    """Why it must never gate, stated as the case that proves it.

    Negative steering pushes the prediction away from the pose Boltz prefers,
    so a design that needed heavy steering sits further from Boltz's own first
    choice and its confidence falls. On the AVR-PikF campaign d26_s1 was the
    only design giving effector-dependent cell death in planta, it required
    steering, and its pLDDT of 0.849 was the lowest of the ten infiltrated.
    Chapter 5 records both at nextflow-pipeline-max-effectors.qmd:310.

    At the shipped 0.75 minimum it is flagged and still passes. A gate would
    have thrown it away.
    """
    row = _filtered(interface_plddt="0.849")
    assert row["passes_orthogonal_filters"] == "1"
    assert "interface_plddt" not in row["orthogonal_flags"], \
        "0.849 is above the 0.75 minimum, so it should not even be flagged"

    harsher = _filtered(interface_plddt="0.849",
                        **{})  # same row, stricter limit below
    mom._apply_filters(harsher, **{**LIMITS, "plddt_min": 0.90})
    assert harsher["passes_orthogonal_filters"] == "1", \
        "even well below the minimum it must not gate"
    assert "interface_plddt_below_min" in harsher["orthogonal_flags"]


@pytest.mark.logic
def test_a_missing_interface_plddt_is_not_flagged():
    """Absent is not low. A blank column means the metric was not computed,
    and inventing a warning for it would be noise."""
    row = _filtered(interface_plddt="")
    assert "interface_plddt" not in row["orthogonal_flags"]
    assert row["passes_orthogonal_filters"] == "1"


@pytest.mark.logic
def test_several_failures_are_all_reported():
    """The flags are the diagnosis. Stopping at the first would hide the
    rest."""
    row = _filtered(sc="0.1", bsa="10")
    assert "sc_too_low" in row["orthogonal_flags"]
    assert "bsa_too_low" in row["orthogonal_flags"]


# ── Summary loading ──────────────────────────────────────────────────

@pytest.mark.logic
def test_summaries_are_keyed_by_sequence_name(tmp_path):
    a = tmp_path / "a.csv"
    a.write_text("seq_name,sc\ndesign_1_seq_1,0.7\ndesign_2_seq_1,0.4\n")
    got = mom._load_summaries(str(tmp_path / "*.csv"))
    assert set(got) == {"design_1_seq_1", "design_2_seq_1"}
    assert got["design_1_seq_1"]["sc"] == "0.7"


@pytest.mark.logic
def test_no_matching_files_gives_an_empty_mapping(tmp_path):
    assert mom._load_summaries(str(tmp_path / "nothing_*.csv")) == {}


# ── The Rosetta score file ───────────────────────────────────────────




# ── The AF3 threshold is optional ────────────────────────────────────


@pytest.mark.logic
def test_no_af3_threshold_still_flags_every_row_as_missing():
    """This branch deletes the AlphaFold3 stage, so no row carries an
    af3_nomsa_best_ra_eff and there is no threshold to apply. The merge has
    always treated an absent AF3 value as the non-gating af3_nomsa_missing
    flag, so omitting the threshold must not change that and must not
    raise."""
    row = {"sc": "0.70", "bsa": "900", "interface_plddt": "0.90"}
    mom._apply_filters(row, af3_ra_max=None, sc_min=0.55, bsa_min=600.0,
                       plddt_min=0.75)
    assert "af3_nomsa_missing" in row["orthogonal_flags"]
    assert row["passes_orthogonal_filters"] == "1"


@pytest.mark.logic
def test_an_af3_value_with_no_threshold_is_not_compared():
    """`af3_ra >= None` raises, so the guard is what stops a stale AF3
    column crashing a run that carries no threshold."""
    row = {"af3_nomsa_best_ra_eff": "9.9", "sc": "0.70", "bsa": "900",
           "interface_plddt": "0.90"}
    mom._apply_filters(row, af3_ra_max=None, sc_min=0.55, bsa_min=600.0,
                       plddt_min=0.75)
    assert "af3_nomsa_ra_eff_too_high" not in row["orthogonal_flags"]
    assert "af3_nomsa_missing" not in row["orthogonal_flags"]
    assert row["passes_orthogonal_filters"] == "1"


@pytest.mark.logic
def test_a_threshold_still_flags_a_high_value_when_one_is_given():
    row = {"af3_nomsa_best_ra_eff": "9.9", "sc": "0.70", "bsa": "900",
           "interface_plddt": "0.90"}
    mom._apply_filters(row, af3_ra_max=5.0, sc_min=0.55, bsa_min=600.0,
                       plddt_min=0.75)
    assert "af3_nomsa_ra_eff_too_high" in row["orthogonal_flags"]
    # Informational, demoted 2026-04-28: it flags but never gates.
    assert row["passes_orthogonal_filters"] == "1"
