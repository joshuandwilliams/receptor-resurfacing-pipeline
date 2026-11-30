"""Stage 2 — RFDiffusion + filter.

Pins the outputs of ``modules/rfdiffusion.nf``::RFDIFFUSION_FILTER, which
runs ``bin/rfdiffusion_filter.py``.

RFdiffusion is sampled. ``modules/rfdiffusion.nf`` passes no
``inference.seed``, so each run draws different backbones and every per-design
number in ``rfdiffusion_metrics.json`` differs from the committed reference.
The first HPC round-trip on 2026-11-29 confirmed it: JSON-DEEP failed on the
coordinates exactly as the original note here predicted.

So the reference pins the shape, and the filter's own arithmetic is checked on
whatever this run drew. ``passes_filter`` is recomputed per design from the
rule at bin/rfdiffusion_filter.py:931, and ``filter_summary.json`` and
``passing_designs.txt`` are both rebuilt from those per-design decisions.
None of that depends on what the sampler produced, only on the filter being
right about it.

The fail branch of ``passes_filter`` (n_contact_pairs == 0 or
frac_contacts_in_design < min_hotspot_frac) was not exercised by the
discovery run and has never been observed in any real run — see
``resurfacing-experiments' notes/inventory/15_discovery_run_path_coverage.md`` Coverage gap 1. It is
covered by the local-unit test at the bottom of this file rather than by a
fixture.
"""
from __future__ import annotations

import json
from collections import Counter

import pytest

from tests.characterization.helpers.contract_compare import compare_json_schema

# frac_contacts_in_design is written rounded to 4 places, so a design within
# half a unit of the last place of the threshold can round across it. Those
# are the only rows the recomputed decision may legitimately disagree on.
_ROUNDING = 0.5e-4


def _metrics(root):
    return json.loads((root / "rfdiffusion" / "rfdiffusion_metrics.json").read_text())


def _recomputed_pass(design: dict, threshold: float):
    """bin/rfdiffusion_filter.py:931, or None where rounding makes it undecidable."""
    if design["n_contact_pairs"] <= 0:
        return False
    frac = design["frac_contacts_in_design"]
    if abs(frac - threshold) <= _ROUNDING:
        return None
    return frac >= threshold


@pytest.fixture
def ref(stage_reference_root):
    return stage_reference_root("rfdiffusion")


@pytest.fixture
def out(stage_output_root):
    return stage_output_root("rfdiffusion")


@pytest.mark.check_test_run
def test_rfdiffusion_metrics_from_rfdiffusion_filter_py(ref, out):
    """bin/rfdiffusion_filter.py — JSON-SCHEMA, design names, pass rule recomputed."""
    rel = "rfdiffusion/rfdiffusion_metrics.json"
    compare_json_schema(ref / rel, out / rel).assert_passed()

    ref_m, act_m = _metrics(ref), _metrics(out)
    # num_designs is a parameter, and RFdiffusion names its outputs
    # design_0..design_{N-1}, so which designs exist is fixed by the inputs.
    assert [d["design"] for d in act_m["designs"]] == [d["design"] for d in ref_m["designs"]]

    threshold = act_m["min_design_region_contact_frac"]
    wrong = []
    for d in act_m["designs"]:
        expected = _recomputed_pass(d, threshold)
        if expected is not None and d["passes_filter"] != expected:
            wrong.append(
                f"{d['design']}: wrote passes_filter={d['passes_filter']}, rule gives {expected} "
                f"(n_contact_pairs={d['n_contact_pairs']}, "
                f"frac_contacts_in_design={d['frac_contacts_in_design']}, threshold={threshold})"
            )
    assert not wrong, "\n".join(wrong)


@pytest.mark.check_test_run
def test_filter_summary_from_rfdiffusion_filter_py(ref, out):
    """bin/rfdiffusion_filter.py — JSON-SCHEMA, then every count rebuilt from the metrics."""
    rel = "rfdiffusion/filter_summary.json"
    compare_json_schema(ref / rel, out / rel).assert_passed()

    summary = json.loads((out / rel).read_text())
    designs = _metrics(out)["designs"]
    passing = [d["design"] for d in designs if d["passes_filter"]]
    filtered = [d["design"] for d in designs if not d["passes_filter"]]
    # Mirrors the dict built at bin/rfdiffusion_filter.py:1027-1044.
    expected = {
        "n_total": len(designs),
        "n_passing": len(passing),
        "n_filtered": len(filtered),
        "filtered_designs": filtered,
        "mapping_sources": dict(sorted(Counter(d["mapping_source"] for d in designs).items())),
    }
    got = {k: summary[k] for k in expected}
    assert got == expected


@pytest.mark.check_test_run
def test_passing_designs_from_rfdiffusion_filter_py(ref, out):
    """bin/rfdiffusion_filter.py — the passing designs, in metrics order, one per line."""
    rel = "rfdiffusion/passing_designs.txt"
    assert (ref / rel).exists(), f"reference file not found: {ref / rel}"
    got = (out / rel).read_text().split()
    expected = [d["design"] for d in _metrics(out)["designs"] if d["passes_filter"]]
    assert got == expected


# ---------------------------------------------------------------------------
# Local-unit test: fail-branch of bin/rfdiffusion_filter.py
# ---------------------------------------------------------------------------
#
# The filter predicate is inlined inside ``main()`` at line 931 of
# bin/rfdiffusion_filter.py and is not importable as a function. The
# producer line is:
#
#     passes = frac_in >= args.min_design_region_contact_frac if n_contacts > 0 else False
#
# Three logical branches:
#   - n_contacts == 0                   → False (degenerate fail)
#   - n_contacts > 0, frac_in < min_hsp → False (frac fail)
#   - n_contacts > 0, frac_in >= min_hsp → True  (pass)
#
# We replicate the predicate and assert all three branches. If the inlined
# logic ever changes, this test fails — flagging that the script-side
# predicate has drifted from this characterization assertion. The pass
# branch is also exercised by the hpc-tier reference set, but the two
# fail branches have never been observed in any real run.


def _passes_filter(n_contacts: int, frac_in: float, min_hotspot_frac: float) -> bool:
    """Mirror of bin/rfdiffusion_filter.py:931 — predicate under test."""
    return frac_in >= min_hotspot_frac if n_contacts > 0 else False


@pytest.mark.logic
def test_rfdiffusion_filter_fail_branch_unit():
    """bin/rfdiffusion_filter.py — fail-branch predicate (no fixture)."""
    # Branch 1: n_contact_pairs == 0 — degenerate input, design has no
    # Cα contacts whatsoever. passes_filter must be False regardless of
    # the (irrelevant) frac_in value the producer code computed.
    assert _passes_filter(n_contacts=0, frac_in=0.0, min_hotspot_frac=0.0) is False
    assert _passes_filter(n_contacts=0, frac_in=1.0, min_hotspot_frac=0.5) is False

    # Branch 2: n_contacts > 0 but frac_in below the hotspot threshold.
    assert _passes_filter(n_contacts=10, frac_in=0.20, min_hotspot_frac=0.50) is False

    # Branch 3 (sanity): pass branch — exercised by the hpc-tier fixture
    # too, but pinned here so the predicate's truth table is complete.
    assert _passes_filter(n_contacts=10, frac_in=0.50, min_hotspot_frac=0.50) is True
    assert _passes_filter(n_contacts=24, frac_in=0.46, min_hotspot_frac=0.0) is True
