"""Unit tests for tests/characterization/helpers/contract_compare.py.

Each strategy is driven both ways: once on a pair that should pass and once on
a pair carrying exactly the defect the strategy exists to catch. A strategy
that only ever passes in its own tests proves nothing about the pipeline.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest
from PIL import Image, ImageDraw

from tests.characterization.helpers.contract_compare import (
    check_csv_invariants,
    check_csv_recomputed,
    compare_csv_schema,
    compare_json_schema,
    compare_png_rendered,
    compare_text_masked,
    mask_numbers,
)
from tests.characterization.helpers.path_normalize import canonicalize_workdir_paths


def _write(path: Path, content: str) -> Path:
    path.write_text(content)
    return path


def _json(path: Path, obj) -> Path:
    path.write_text(json.dumps(obj))
    return path


# ---------------------------------------------------------------------------
# CSV-SCHEMA
# ---------------------------------------------------------------------------


@pytest.mark.logic
def test_csv_schema_passes_when_only_sampled_values_differ(tmp_path):
    """Every value can change; the header, kinds and row count cannot."""
    ref = _write(tmp_path / "r.csv", "design,score,label\n0,1.5131,a\n1,1.475,b\n")
    act = _write(tmp_path / "a.csv", "design,score,label\n0,1.5017,c\n1,1.4901,d\n")
    result = compare_csv_schema(ref, act)
    assert result.passed, result.differences
    assert result.strategy == "CSV-SCHEMA"


@pytest.mark.logic
def test_csv_schema_fails_on_a_dropped_column_and_names_it(tmp_path):
    """The stale orthogonal fixture: three columns present in the reference only."""
    ref = _write(tmp_path / "r.csv", "a,corrected_receptor,b\n1,X,2\n")
    act = _write(tmp_path / "a.csv", "a,b\n1,2\n")
    result = compare_csv_schema(ref, act)
    assert not result.passed
    assert result.message == "header mismatch"
    assert any("corrected_receptor" in d and "missing" in d for d in result.differences)


@pytest.mark.logic
def test_csv_schema_fails_on_a_reordered_header(tmp_path):
    ref = _write(tmp_path / "r.csv", "a,b\n1,2\n")
    act = _write(tmp_path / "a.csv", "b,a\n2,1\n")
    result = compare_csv_schema(ref, act)
    assert not result.passed
    assert any("order" in d for d in result.differences)


@pytest.mark.logic
def test_csv_schema_reports_an_extra_column_in_actual(tmp_path):
    ref = _write(tmp_path / "r.csv", "a\n1\n")
    act = _write(tmp_path / "a.csv", "a,new\n1,2\n")
    result = compare_csv_schema(ref, act)
    assert not result.passed
    assert any("not in reference" in d and "new" in d for d in result.differences)


@pytest.mark.logic
def test_csv_schema_fails_when_a_numeric_column_turns_to_text(tmp_path):
    """A score column that starts carrying strings is a producer bug, not a sample."""
    ref = _write(tmp_path / "r.csv", "design,score\n0,1.5\n1,1.4\n")
    act = _write(tmp_path / "a.csv", "design,score\n0,oops\n1,1.4\n")
    result = compare_csv_schema(ref, act)
    assert not result.passed
    assert result.message == "column kind mismatch"
    assert any("'score'" in d and "numeric" in d and "text" in d for d in result.differences)


@pytest.mark.logic
def test_csv_schema_treats_an_all_null_column_as_either_kind(tmp_path):
    """An optional metric that was not computed is an empty column, whatever pandas infers."""
    ref = _write(tmp_path / "r.csv", "design,af3\n0,\n1,\n")
    act = _write(tmp_path / "a.csv", "design,af3\n0,0.82\n1,0.77\n")
    assert compare_csv_schema(ref, act).passed
    assert compare_csv_schema(act, ref).passed


@pytest.mark.logic
def test_csv_schema_treats_a_bool_column_as_its_own_kind(tmp_path):
    ref = _write(tmp_path / "r.csv", "design,passes\n0,True\n1,False\n")
    act = _write(tmp_path / "a.csv", "design,passes\n0,1\n1,0\n")
    result = compare_csv_schema(ref, act)
    assert not result.passed
    assert any("bool" in d for d in result.differences)


@pytest.mark.logic
def test_csv_schema_text_columns_absorb_a_list_column_that_reads_as_a_number(tmp_path):
    """One mutated position reads as an int; two read as text. Both are one column."""
    ref = _write(tmp_path / "r.csv", "seq,positions\ns1,12;45\n")
    act = _write(tmp_path / "a.csv", "seq,positions\ns1,12\n")
    assert not compare_csv_schema(ref, act).passed
    assert compare_csv_schema(ref, act, text_columns=["positions"]).passed


@pytest.mark.logic
def test_csv_schema_unknown_text_column_is_an_error(tmp_path):
    ref = _write(tmp_path / "r.csv", "a\n1\n")
    with pytest.raises(ValueError, match="text_columns"):
        compare_csv_schema(ref, ref, text_columns=["nope"])


@pytest.mark.logic
def test_csv_schema_row_count_rules(tmp_path):
    ref = _write(tmp_path / "r.csv", "a\n1\n2\n3\n")
    act = _write(tmp_path / "a.csv", "a\n1\n")
    empty = _write(tmp_path / "e.csv", "a\n")
    equal = compare_csv_schema(ref, act)
    assert not equal.passed
    assert "row count mismatch: reference=3 actual=1" in equal.message
    assert compare_csv_schema(ref, act, row_count="any").passed
    assert compare_csv_schema(ref, act, row_count="nonempty").passed
    nonempty = compare_csv_schema(ref, empty, row_count="nonempty")
    assert not nonempty.passed
    assert nonempty.message == "actual has no rows"
    assert compare_csv_schema(ref, empty, row_count="any").passed


@pytest.mark.logic
def test_csv_schema_rejects_an_unknown_row_count_rule(tmp_path):
    ref = _write(tmp_path / "r.csv", "a\n1\n")
    with pytest.raises(ValueError, match="row_count"):
        compare_csv_schema(ref, ref, row_count="roughly")


@pytest.mark.logic
def test_csv_schema_key_columns_pin_identity_but_not_order(tmp_path):
    """Which sequences a table names is fixed by the inputs even when their scores are not."""
    ref = _write(tmp_path / "r.csv", "seq,score\ndesign_0_seq_0,1.0\ndesign_0_seq_1,2.0\n")
    shuffled = _write(tmp_path / "s.csv", "seq,score\ndesign_0_seq_1,9.0\ndesign_0_seq_0,8.0\n")
    swapped = _write(tmp_path / "w.csv", "seq,score\ndesign_0_seq_0,1.0\ndesign_9_seq_9,2.0\n")
    assert compare_csv_schema(ref, shuffled, key_columns=["seq"]).passed
    result = compare_csv_schema(ref, swapped, key_columns=["seq"])
    assert not result.passed
    assert "key set mismatch" in result.message
    assert any("design_0_seq_1" in d and "reference only" in d for d in result.differences)
    assert any("design_9_seq_9" in d and "actual only" in d for d in result.differences)


@pytest.mark.logic
def test_csv_schema_key_columns_equate_3_and_3_point_0(tmp_path):
    """pandas reads an integer column as float as soon as one cell is null."""
    ref = _write(tmp_path / "r.csv", "design,seq\n3,0\n4,\n")
    act = _write(tmp_path / "a.csv", "design,seq\n3,0\n4,\n")
    assert compare_csv_schema(ref, act, key_columns=["design", "seq"]).passed


@pytest.mark.logic
def test_csv_schema_unknown_key_column_is_an_error_not_a_pass(tmp_path):
    ref = _write(tmp_path / "r.csv", "a\n1\n")
    with pytest.raises(ValueError, match="key_columns"):
        compare_csv_schema(ref, ref, key_columns=["nope"])


@pytest.mark.logic
def test_csv_schema_reports_missing_files(tmp_path):
    present = _write(tmp_path / "p.csv", "a\n1\n")
    no_ref = compare_csv_schema(tmp_path / "absent.csv", present)
    no_act = compare_csv_schema(present, tmp_path / "absent.csv")
    assert not no_ref.passed and "reference file not found" in no_ref.message
    assert not no_act.passed and "actual file not found" in no_act.message


# ---------------------------------------------------------------------------
# JSON-SCHEMA
# ---------------------------------------------------------------------------


@pytest.mark.logic
def test_json_schema_ignores_values_and_list_lengths(tmp_path):
    """n_passing and the passing list are sampled; their types are not."""
    ref = _json(tmp_path / "r.json", {"n_passing": 3, "designs": [{"id": "d1", "sc": 0.61}]})
    act = _json(
        tmp_path / "a.json",
        {"n_passing": 2, "designs": [{"id": "d14", "sc": 0.58}, {"id": "d0", "sc": 0.7}]},
    )
    result = compare_json_schema(ref, act)
    assert result.passed, result.differences


@pytest.mark.logic
def test_json_schema_counts_int_and_float_as_one_type(tmp_path):
    ref = _json(tmp_path / "r.json", {"rmsd": 1.0})
    act = _json(tmp_path / "a.json", {"rmsd": 2})
    assert compare_json_schema(ref, act).passed


@pytest.mark.logic
def test_json_schema_keeps_bool_distinct_from_number(tmp_path):
    ref = _json(tmp_path / "r.json", {"passes": True})
    act = _json(tmp_path / "a.json", {"passes": 1})
    result = compare_json_schema(ref, act)
    assert not result.passed
    assert any("passes" in d and "bool" in d for d in result.differences)


@pytest.mark.logic
def test_json_schema_fails_on_a_missing_or_unexpected_key(tmp_path):
    ref = _json(tmp_path / "r.json", {"a": {"b": 1, "c": 2}})
    act = _json(tmp_path / "a.json", {"a": {"b": 1, "d": 2}})
    result = compare_json_schema(ref, act)
    assert not result.passed
    assert "a.c: missing in actual" in result.differences
    assert "a.d: unexpected in actual" in result.differences


@pytest.mark.logic
def test_json_schema_does_not_pin_which_optional_fields_a_candidate_carries(tmp_path):
    """A candidate carries reversion_verdict only if it was reverted, which is sampled."""
    ref = _json(tmp_path / "r.json", {"selected": [{"pdb": "x", "reversion_verdict": "kept"}]})
    act = _json(tmp_path / "a.json", {"selected": [{"pdb": "y"}, {"pdb": "z", "extra": 1}]})
    assert compare_json_schema(ref, act).passed


@pytest.mark.logic
def test_json_schema_still_checks_types_inside_a_collection(tmp_path):
    ref = _json(tmp_path / "r.json", {"c": [{"pdb": "x", "rmsd": 1.0}]})
    act = _json(tmp_path / "a.json", {"c": [{"pdb": "x", "rmsd": "1.0"}]})
    result = compare_json_schema(ref, act)
    assert not result.passed
    assert "c[].rmsd: reference is number, actual is string" in result.differences


@pytest.mark.logic
def test_json_schema_pins_the_fields_of_a_record_nested_in_a_record(tmp_path):
    """Only collections are lenient. A record inside a record is still exact."""
    ref = _json(tmp_path / "r.json", {"config": {"threshold": 5.0, "mode": "mild"}})
    act = _json(tmp_path / "a.json", {"config": {"threshold": 5.0}})
    result = compare_json_schema(ref, act)
    assert not result.passed
    assert "config.mode: missing in actual" in result.differences


@pytest.mark.logic
def test_json_schema_map_paths_treat_data_keys_as_a_collection(tmp_path):
    """reversion_results.json is keyed by sampled design IDs, so its keys are data."""
    ref = _json(tmp_path / "r.json", {"design_00_s0": {"verdict": "kept", "rmsd": 1.2}})
    act = _json(tmp_path / "a.json", {"design_03_s1": {"verdict": "dropped", "rmsd": 4.0}})
    as_record = compare_json_schema(ref, act)
    assert not as_record.passed
    assert "design_00_s0: missing in actual" in as_record.differences
    assert compare_json_schema(ref, act, map_paths=[""]).passed
    assert compare_json_schema(ref, act, map_paths=["<root>"]).passed


@pytest.mark.logic
def test_json_schema_map_of_maps_and_a_type_change_inside_it(tmp_path):
    """reversion_results_per_seed.json is design -> seed -> record."""
    ref = _json(tmp_path / "r.json", {"design_00_s0": {"0": {"rmsd": 1.2}, "1": {"rmsd": 2.0}}})
    ok = _json(tmp_path / "o.json", {"design_07_s2": {"2": {"rmsd": 3.3}}})
    bad = _json(tmp_path / "b.json", {"design_07_s2": {"2": {"rmsd": True}}})
    assert compare_json_schema(ref, ok, map_paths=["", "{}"]).passed
    result = compare_json_schema(ref, bad, map_paths=["", "{}"])
    assert not result.passed
    assert "{}.{}.rmsd: reference is number, actual is bool" in result.differences


@pytest.mark.logic
def test_json_schema_list_of_lists_merges_its_element_shapes(tmp_path):
    ref = _json(tmp_path / "r.json", {"m": [[1, 2], [3]]})
    act = _json(tmp_path / "a.json", {"m": [["x"]]})
    result = compare_json_schema(ref, act)
    assert not result.passed
    assert "m[][]: reference is number, actual is string" in result.differences


@pytest.mark.logic
def test_json_schema_treats_null_and_empty_lists_as_compatible(tmp_path):
    """An optional metric written as null, or a list with no candidates, carries no shape."""
    ref = _json(tmp_path / "r.json", {"af3": None, "cands": [], "nested": [[1, 2]]})
    act = _json(tmp_path / "a.json", {"af3": 0.81, "cands": [{"pdb": "x"}], "nested": [[]]})
    assert compare_json_schema(ref, act).passed
    assert compare_json_schema(act, ref).passed


@pytest.mark.logic
def test_json_schema_merges_null_elements_into_the_list_shape(tmp_path):
    ref = _json(tmp_path / "r.json", {"x": [None, {"a": 1}, {"b": 2}]})
    act = _json(tmp_path / "a.json", {"x": [{"a": 3, "b": 4}]})
    assert compare_json_schema(ref, act).passed


@pytest.mark.logic
def test_json_schema_reports_mixed_element_types(tmp_path):
    ref = _json(tmp_path / "r.json", {"x": [1, 2]})
    act = _json(tmp_path / "a.json", {"x": [1, "two"]})
    result = compare_json_schema(ref, act)
    assert not result.passed
    assert any("x[]" in d and "mixed" in d for d in result.differences)


@pytest.mark.logic
def test_json_schema_fails_on_a_type_change_at_the_root(tmp_path):
    ref = _json(tmp_path / "r.json", {"a": 1})
    act = _json(tmp_path / "a.json", [1])
    result = compare_json_schema(ref, act)
    assert not result.passed
    assert any(d.startswith("<root>") for d in result.differences)


@pytest.mark.logic
def test_json_schema_caps_the_difference_list(tmp_path):
    ref = _json(tmp_path / "r.json", {f"k{i}": 1 for i in range(25)})
    act = _json(tmp_path / "a.json", {})
    result = compare_json_schema(ref, act)
    assert not result.passed
    assert len(result.differences) == 10
    assert result.message.startswith("10+")


@pytest.mark.logic
def test_json_schema_reports_missing_files(tmp_path):
    present = _json(tmp_path / "p.json", {})
    result = compare_json_schema(present, tmp_path / "absent.json")
    assert not result.passed and "actual file not found" in result.message


# ---------------------------------------------------------------------------
# TEXT-MASKED
# ---------------------------------------------------------------------------


@pytest.mark.logic
@pytest.mark.parametrize(
    ("line", "masked"),
    [
        ("n_passing: 3", "n_passing: <N>"),
        ("rmsd -1.25e-03 and 0.5", "rmsd <N> and <N>"),
        ("Sc=0.611 (threshold .55)", "Sc=<N> (threshold <N>)"),
        ("pLDDT nan, ddG inf", "pLDDT <N>, ddG <N>"),
        ("kept 12/64 designs, 18.75%", "kept <N>/<N> designs, <N>%"),
        ("design_42_seq_0 passed", "design_42_seq_0 passed"),
        ("seed s1 in cycle_0", "seed s1 in cycle_0"),
        ("file design_3.pdb", "file design_3.pdb"),
    ],
)
def test_mask_numbers(line, masked):
    """Free-standing numbers are masked; digits inside an identifier are not."""
    assert mask_numbers(line) == masked


@pytest.mark.logic
def test_text_masked_passes_when_only_figures_change(tmp_path):
    ref = _write(tmp_path / "r.txt", "Passing: 3 of 4\nmean Sc 0.611\n")
    act = _write(tmp_path / "a.txt", "Passing: 2 of 4\nmean Sc 0.587\n")
    assert compare_text_masked(ref, act).passed


@pytest.mark.logic
def test_text_masked_fails_when_wording_changes(tmp_path):
    ref = _write(tmp_path / "r.txt", "Passing: 3 of 4\n")
    act = _write(tmp_path / "a.txt", "Failing: 3 of 4\n")
    result = compare_text_masked(ref, act)
    assert not result.passed
    assert any("line 1" in d for d in result.differences)


@pytest.mark.logic
def test_text_masked_still_pins_which_designs_a_report_names(tmp_path):
    ref = _write(tmp_path / "r.txt", "best: design_42_seq_0\n")
    act = _write(tmp_path / "a.txt", "best: design_43_seq_0\n")
    assert not compare_text_masked(ref, act).passed


@pytest.mark.logic
def test_text_masked_line_count(tmp_path):
    ref = _write(tmp_path / "r.txt", "a 1\na 2\nb 3\n")
    act = _write(tmp_path / "a.txt", "a 9\nb 8\n")
    equal = compare_text_masked(ref, act)
    assert not equal.passed
    assert "line count mismatch: reference=3 actual=2" in equal.message
    assert compare_text_masked(ref, act, line_count="any").passed


@pytest.mark.logic
def test_text_masked_any_reports_lines_on_one_side_only(tmp_path):
    ref = _write(tmp_path / "r.txt", "a 1\n")
    act = _write(tmp_path / "a.txt", "b 1\n")
    result = compare_text_masked(ref, act, line_count="any")
    assert not result.passed
    assert "reference only: 'a <N>'" in result.differences
    assert "actual only:    'b <N>'" in result.differences


@pytest.mark.logic
def test_text_masked_applies_the_path_normalizer_first(tmp_path):
    # Real Nextflow task hashes: two hex characters, then 30.
    ref = _write(tmp_path / "r.txt", "pdb /hpc-home/a/work/ab/" + "c" * 30 + "/x.pdb\n")
    act = _write(tmp_path / "a.txt", "pdb /Users/b/work/1f/" + "e" * 30 + "/x.pdb\n")
    assert not compare_text_masked(ref, act).passed
    assert compare_text_masked(ref, act, path_normalizer=canonicalize_workdir_paths).passed


@pytest.mark.logic
def test_text_masked_caps_the_difference_list(tmp_path):
    ref = _write(tmp_path / "r.txt", "".join(f"x{i}\n" for i in range(20)))
    act = _write(tmp_path / "a.txt", "".join(f"y{i}\n" for i in range(20)))
    result = compare_text_masked(ref, act)
    assert len(result.differences) == 10
    assert result.message.startswith("10+")


@pytest.mark.logic
def test_text_masked_rejects_an_unknown_line_count_rule(tmp_path):
    ref = _write(tmp_path / "r.txt", "x\n")
    with pytest.raises(ValueError, match="line_count"):
        compare_text_masked(ref, ref, line_count="some")


@pytest.mark.logic
def test_text_masked_reports_missing_files(tmp_path):
    present = _write(tmp_path / "p.txt", "x\n")
    result = compare_text_masked(tmp_path / "absent.txt", present)
    assert not result.passed and "reference file not found" in result.message


# ---------------------------------------------------------------------------
# CSV-INVARIANT
# ---------------------------------------------------------------------------


@pytest.mark.logic
def test_invariants_pass_on_a_well_formed_table(tmp_path):
    act = _write(
        tmp_path / "a.csv",
        "seq,tier,plddt,rank\ns1,A,91.2,1\ns2,B,84.9,2\ns3,,70.0,3\n",
    )
    result = check_csv_invariants(
        act,
        ranges={"plddt": (0, 100), "rank": (1, None)},
        allowed={"tier": ["A", "B", "C"]},
        not_null=["seq", "plddt"],
        unique=["seq", ("seq", "tier")],
        sorted_by=[("rank", True)],
        row_count="nonempty",
    )
    assert result.passed, result.differences
    assert result.strategy == "CSV-INVARIANT"


@pytest.mark.logic
def test_invariants_catch_a_value_out_of_range(tmp_path):
    act = _write(tmp_path / "a.csv", "plddt\n91.2\n104.0\n")
    result = check_csv_invariants(act, ranges={"plddt": (0, 100)})
    assert not result.passed
    assert any("row 1" in d and "104.0" in d for d in result.differences)


@pytest.mark.logic
def test_invariants_catch_text_in_a_ranged_column(tmp_path):
    act = _write(tmp_path / "a.csv", "plddt\n91.2\nbad\n")
    result = check_csv_invariants(act, ranges={"plddt": (0, 100)})
    assert not result.passed
    assert any("is not a number" in d for d in result.differences)


@pytest.mark.logic
def test_invariants_catch_a_value_not_in_the_allowed_set(tmp_path):
    act = _write(tmp_path / "a.csv", "tier\nA\nD\n")
    result = check_csv_invariants(act, allowed={"tier": ["A", "B", "C"]})
    assert not result.passed
    assert any("'D'" in d for d in result.differences)


@pytest.mark.logic
def test_invariants_catch_a_null_and_a_duplicate(tmp_path):
    act = _write(tmp_path / "a.csv", "seq,score\ns1,1\ns1,\n")
    result = check_csv_invariants(act, not_null=["score"], unique=["seq"])
    assert not result.passed
    assert any("null" in d for d in result.differences)
    assert any("repeats" in d for d in result.differences)


@pytest.mark.logic
def test_invariants_catch_an_unsorted_ranked_table(tmp_path):
    act = _write(tmp_path / "a.csv", "seq,composite\ns1,0.4\ns2,0.9\n")
    result = check_csv_invariants(act, sorted_by=[("composite", False)])
    assert not result.passed
    assert any("not sorted" in d and "row 0" in d for d in result.differences)


@pytest.mark.logic
def test_invariants_break_ties_on_the_next_key(tmp_path):
    act = _write(tmp_path / "a.csv", "tier,composite\nA,0.9\nA,0.4\nB,0.95\n")
    assert check_csv_invariants(act, sorted_by=[("tier", True), ("composite", False)]).passed


@pytest.mark.logic
def test_invariants_on_a_missing_column_fail_rather_than_skip(tmp_path):
    """A renamed column must not switch a check off silently."""
    act = _write(tmp_path / "a.csv", "a\n1\n")
    result = check_csv_invariants(
        act,
        ranges={"gone": (0, 1)},
        allowed={"gone2": [1]},
        not_null=["gone3"],
        unique=[("a", "gone4")],
        sorted_by=[("gone5", True)],
    )
    assert not result.passed
    for name in ("gone", "gone2", "gone3", "gone4", "gone5"):
        assert any(f"{name!r}" in d for d in result.differences), name


@pytest.mark.logic
def test_invariants_row_count_rules(tmp_path):
    empty = _write(tmp_path / "e.csv", "a\n")
    assert check_csv_invariants(empty).passed
    result = check_csv_invariants(empty, row_count="nonempty")
    assert not result.passed and result.message == "actual has no rows"
    with pytest.raises(ValueError, match="row_count"):
        check_csv_invariants(empty, row_count="equal")


@pytest.mark.logic
def test_invariants_cap_the_difference_list(tmp_path):
    act = _write(tmp_path / "a.csv", "x\n" + "".join("200\n" for _ in range(30)))
    result = check_csv_invariants(act, ranges={"x": (0, 100)}, allowed={"x": [1]})
    assert not result.passed
    assert len(result.differences) == 10
    assert result.message.startswith("10+")


@pytest.mark.logic
def test_invariants_report_a_missing_file(tmp_path):
    result = check_csv_invariants(tmp_path / "absent.csv")
    assert not result.passed and "actual file not found" in result.message


# ---------------------------------------------------------------------------
# CSV-RECOMPUTED
# ---------------------------------------------------------------------------


@pytest.mark.logic
def test_recomputed_passes_when_the_column_matches_its_formula(tmp_path):
    act = _write(tmp_path / "a.csv", "a,b,total\n1,2,3\n0.5,0.25,0.75\n")
    result = check_csv_recomputed(act, column="total", recompute=lambda r: r["a"] + r["b"])
    assert result.passed, result.differences
    assert result.message == "2 row(s) recomputed"


@pytest.mark.logic
def test_recomputed_catches_a_row_the_producer_got_wrong(tmp_path):
    act = _write(tmp_path / "a.csv", "a,b,total\n1,2,3\n1,1,3\n")
    result = check_csv_recomputed(act, column="total", recompute=lambda r: r["a"] + r["b"])
    assert not result.passed
    assert any("row 1" in d and "recomputed 2" in d for d in result.differences)


@pytest.mark.logic
def test_recomputed_compares_nulls_text_bools_and_infinities(tmp_path):
    act = _write(
        tmp_path / "a.csv",
        # "empty" rather than "null": pandas reads the word null as a missing value.
        "kind,flag,txt,val\nempty,True,x,\nfinite,False,y,inf\n",
    )

    def expect(row):
        return {"empty": None, "finite": float("inf")}[row["kind"]]

    assert check_csv_recomputed(act, column="val", recompute=expect).passed
    assert check_csv_recomputed(act, column="flag", recompute=lambda r: r["kind"] == "empty").passed
    assert check_csv_recomputed(act, column="txt", recompute=lambda r: r["txt"]).passed
    wrong_null = check_csv_recomputed(act, column="val", recompute=lambda r: 1.0)
    assert not wrong_null.passed
    wrong_text = check_csv_recomputed(act, column="txt", recompute=lambda r: "z")
    assert not wrong_text.passed
    wrong_inf = check_csv_recomputed(
        act, column="val", recompute=lambda r: None if r["kind"] == "empty" else 5.0,
    )
    assert not wrong_inf.passed


@pytest.mark.logic
def test_recomputed_where_limits_the_rows_checked(tmp_path):
    act = _write(tmp_path / "a.csv", "kind,v\nsteered,2\ncontrol,999\n")
    result = check_csv_recomputed(
        act, column="v", recompute=lambda r: 2, where=lambda r: r["kind"] == "steered",
    )
    assert result.passed
    assert result.message == "1 row(s) recomputed"


@pytest.mark.logic
def test_recomputed_caps_the_difference_list(tmp_path):
    act = _write(tmp_path / "a.csv", "v\n" + "".join("1\n" for _ in range(30)))
    result = check_csv_recomputed(act, column="v", recompute=lambda r: 2)
    assert len(result.differences) == 10
    assert result.message.startswith("10+")


@pytest.mark.logic
def test_recomputed_reports_a_missing_file_or_column(tmp_path):
    missing = check_csv_recomputed(tmp_path / "absent.csv", column="v", recompute=lambda r: 1)
    assert not missing.passed and "actual file not found" in missing.message
    act = _write(tmp_path / "a.csv", "a\n1\n")
    no_col = check_csv_recomputed(act, column="v", recompute=lambda r: 1)
    assert not no_col.passed and "'v' is not in the file" in no_col.message


# ---------------------------------------------------------------------------
# PNG-RENDERED
# ---------------------------------------------------------------------------


def _png(path: Path, size=(120, 80), draw=True) -> Path:
    img = Image.new("RGB", size, "white")
    if draw:
        ImageDraw.Draw(img).line([(5, 5), (size[0] - 5, size[1] - 5)], fill="black", width=3)
    img.save(path)
    return path


@pytest.mark.logic
def test_png_rendered_passes_on_a_different_plot_of_the_same_size(tmp_path):
    """Pixels differ because the data was sampled; the figure is still there."""
    ref = _png(tmp_path / "r.png")
    act = tmp_path / "a.png"
    img = Image.new("RGB", (120, 80), "white")
    ImageDraw.Draw(img).rectangle([10, 10, 60, 70], fill="red")
    img.save(act)
    result = compare_png_rendered(ref, act)
    assert result.passed, result.message
    assert result.strategy == "PNG-RENDERED"


@pytest.mark.logic
def test_png_rendered_fails_on_a_blank_canvas(tmp_path):
    ref = _png(tmp_path / "r.png")
    act = _png(tmp_path / "a.png", draw=False)
    result = compare_png_rendered(ref, act)
    assert not result.passed
    assert "blank" in result.message


@pytest.mark.logic
def test_png_rendered_fails_on_a_different_size_unless_tolerated(tmp_path):
    ref = _png(tmp_path / "r.png", size=(120, 80))
    act = _png(tmp_path / "a.png", size=(126, 80))
    exact = compare_png_rendered(ref, act)
    assert not exact.passed
    assert "width differs by 5.0%" in exact.message
    assert compare_png_rendered(ref, act, size_tolerance_pct=10.0).passed


@pytest.mark.logic
def test_png_rendered_fails_on_an_empty_or_corrupt_file(tmp_path):
    ref = _png(tmp_path / "r.png")
    empty = tmp_path / "e.png"
    empty.write_bytes(b"")
    corrupt = tmp_path / "c.png"
    corrupt.write_bytes(b"not a png at all")
    assert compare_png_rendered(ref, empty).message == "actual file is empty"
    bad = compare_png_rendered(ref, corrupt)
    assert not bad.passed and "does not decode" in bad.message


@pytest.mark.logic
def test_png_rendered_reports_missing_files(tmp_path):
    ref = _png(tmp_path / "r.png")
    result = compare_png_rendered(ref, tmp_path / "absent.png")
    assert not result.passed and "actual file not found" in result.message


# ---------------------------------------------------------------------------
# CSV-EXACT-EXCEPT
# ---------------------------------------------------------------------------


@pytest.mark.logic
def test_exact_except_exempts_only_the_named_sampled_column(tmp_path):
    """The 2026-11-29 scored_metadata.csv: only design_region_score moved."""
    from tests.characterization.helpers.contract_compare import compare_csv_exact_except

    ref = _write(tmp_path / "r.csv", "design,seq,mpnn_score,design_region_score\n0,0,1.2,1.5131\n0,1,1.3,1.475\n")
    act = _write(tmp_path / "a.csv", "design,seq,mpnn_score,design_region_score\n0,0,1.2,1.5017\n0,1,1.3,1.4901\n")
    assert not compare_csv_exact_except(ref, act, sampled_columns=[]).passed
    result = compare_csv_exact_except(ref, act, sampled_columns=["design_region_score"])
    assert result.passed, result.differences
    assert result.strategy == "CSV-EXACT-EXCEPT"


@pytest.mark.logic
def test_exact_except_still_pins_the_other_columns(tmp_path):
    from tests.characterization.helpers.contract_compare import compare_csv_exact_except

    ref = _write(tmp_path / "r.csv", "seq,mpnn_score,design_region_score\nAAA,1.2,1.5\n")
    act = _write(tmp_path / "a.csv", "seq,mpnn_score,design_region_score\nAAB,1.2,1.4\n")
    result = compare_csv_exact_except(ref, act, sampled_columns=["design_region_score"])
    assert not result.passed
    assert any("'seq'" in d for d in result.differences)


@pytest.mark.logic
def test_exact_except_holds_the_sampled_column_to_the_schema(tmp_path):
    """Exempt from value comparison is not exempt from existing."""
    from tests.characterization.helpers.contract_compare import compare_csv_exact_except

    ref = _write(tmp_path / "r.csv", "seq,design_region_score\nAAA,1.5\n")
    act = _write(tmp_path / "a.csv", "seq\nAAA\n")
    result = compare_csv_exact_except(ref, act, sampled_columns=["design_region_score"])
    assert not result.passed
    assert result.strategy == "CSV-EXACT-EXCEPT"
    assert result.message == "header mismatch"


@pytest.mark.logic
def test_exact_except_unknown_sampled_column_is_an_error(tmp_path):
    from tests.characterization.helpers.contract_compare import compare_csv_exact_except

    ref = _write(tmp_path / "r.csv", "a\n1\n")
    with pytest.raises(ValueError, match="sampled_columns"):
        compare_csv_exact_except(ref, ref, sampled_columns=["nope"])
