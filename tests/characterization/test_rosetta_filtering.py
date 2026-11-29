"""Stage 3 — Rosetta filtering.

Pins the outputs of ``modules/rosetta_filtering.nf``::ROSETTA_FILTER, which
runs ``bin/rosetta_filter.py``.

The per-module fixture curates four designs spanning the sc_threshold gate
(design_0 strong pass, design_1 marginal pass, design_14 boundary fail,
design_59 clear fail — see resurfacing-experiments' notes/inventory/15_discovery_run_path_coverage.md
§Rosetta filtering). The cohort-level metrics JSON contains all four
designs' rows, so the existing cohort-shaped tests cover the four-design
parametrisation implicitly.

FastRelax is a Monte Carlo protocol, so Sc moves between runs and with it
which designs pass. On 2026-11-29 the reference had design_1 passing and
design_14 failing, and a fresh run had the reverse. The four input designs are
committed, so which designs are scored is fixed; their scores are not.

So the reference pins the shape and the set of designs, and the filter's own
arithmetic is checked on whatever this run drew. ``passes_filter`` is
recomputed from the rule at bin/rosetta_filter_collect.py:158, and the summary
and passing list are rebuilt from those per-design decisions.
"""
from __future__ import annotations

import json
import math

import pytest

from tests.characterization.helpers.contract_compare import compare_json_schema

# sc_value is written rounded to 4 places (bin/rosetta_filter_collect.py:169),
# so a design within half a unit of the last place of the threshold can round
# across it. Those are the only rows the recomputed decision may disagree on.
_ROUNDING = 0.5e-4


def _metrics(root):
    return json.loads((root / "rosetta_filtering" / "rosetta_filter_metrics.json").read_text())


def _recomputed_pass(design: dict, threshold: float):
    """bin/rosetta_filter_collect.py:158, or None where rounding makes it undecidable."""
    sc = design["sc_value"]
    if sc is None or (isinstance(sc, float) and math.isnan(sc)):
        return False
    if abs(sc - threshold) <= _ROUNDING:
        return None
    return sc >= threshold


@pytest.fixture
def ref(stage_reference_root):
    return stage_reference_root("rosetta_filtering")


@pytest.fixture
def out(stage_output_root):
    return stage_output_root("rosetta_filtering")


@pytest.mark.check_test_run
def test_rosetta_filter_metrics_from_rosetta_filter_py(ref, out):
    """bin/rosetta_filter_collect.py — JSON-SCHEMA, design set, pass rule recomputed."""
    rel = "rosetta_filtering/rosetta_filter_metrics.json"
    compare_json_schema(ref / rel, out / rel).assert_passed()

    ref_m, act_m = _metrics(ref), _metrics(out)
    assert sorted(d["design"] for d in act_m["designs"]) == sorted(
        d["design"] for d in ref_m["designs"]
    ), "the designs scored are the committed inputs, so the set cannot change"

    threshold = act_m["sc_threshold"]
    wrong = []
    for d in act_m["designs"]:
        expected = _recomputed_pass(d, threshold)
        if expected is not None and d["passes_filter"] != expected:
            wrong.append(
                f"{d['design']}: wrote passes_filter={d['passes_filter']}, rule gives {expected} "
                f"(sc_value={d['sc_value']}, sc_threshold={threshold})"
            )
    assert not wrong, "\n".join(wrong)


@pytest.mark.check_test_run
def test_rosetta_filter_summary_from_rosetta_filter_py(ref, out):
    """bin/rosetta_filter_collect.py — JSON-SCHEMA, then every count rebuilt from the metrics."""
    rel = "rosetta_filtering/rosetta_filter_summary.json"
    compare_json_schema(ref / rel, out / rel).assert_passed()

    summary = json.loads((out / rel).read_text())
    metrics = _metrics(out)
    designs = metrics["designs"]
    filtered = [d["design"] for d in designs if not d["passes_filter"]]
    expected = {
        "n_total": len(designs),
        "n_passing": len(designs) - len(filtered),
        "n_filtered": len(filtered),
        "sc_threshold": metrics["sc_threshold"],
        "filtered_designs": filtered,
    }
    got = {k: summary[k] for k in expected}
    assert got == expected


@pytest.mark.check_test_run
def test_rosetta_passing_designs_from_rosetta_filter_py(ref, out):
    """bin/rosetta_filter_collect.py — the passing designs, in metrics order, one per line."""
    rel = "rosetta_filtering/rosetta_passing_designs.txt"
    assert (ref / rel).exists(), f"reference file not found: {ref / rel}"
    got = (out / rel).read_text().split()
    expected = [d["design"] for d in _metrics(out)["designs"] if d["passes_filter"]]
    assert got == expected
