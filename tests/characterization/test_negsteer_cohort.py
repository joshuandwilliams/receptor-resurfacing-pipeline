"""Stage 5 (cohort) — Negative steering cross-sequence summary + input derivations.

Per-sequence outputs are pinned in ``test_negsteer_per_sequence.py``. This
module pins the cohort-level summaries plus the input-derivation artefacts
under ``negative_steering/controls_inputs/`` and ``negative_steering/indices/``.

The per-module fixture's ``indices/`` directory is curated to the eight
parent designs whose sequences appear in the negsteer fixture cohort
(design_0, design_3, design_27, design_28, design_42, design_44, design_55,
design_62) — each contributing two files (``_design_region.txt`` and
``_true_interface.txt``). The parametrize list resolves at import time from
whatever files are on disk.

``cross_sequence_summary_with_interface_metrics.csv`` is produced by
NEGSTEER_INTERFACE_METRICS, which runs as part of the per-module
*orthogonal_metrics* test (not the per-module negative_steering test). The
file therefore appears in the orthogonal_metrics reference set, not the
negative_steering one — see test_orthogonal_metrics.py for the actual pin.
The test below stays as a placeholder and skips.

Producers:
- ``NEGSTEER_CROSS_SEQUENCE`` → ``bin/cross_sequence_summary.py::aggregate``
  (cross_sequence_summary.csv)
- ``NEGSTEER_INTERFACE_METRICS`` → ``bin/compute_interface_metrics.py``
  (cross_sequence_summary_with_interface_metrics.csv — emitted by the
  orthogonal_metrics per-module test, not this one)
- ``DERIVE_INPUT_INDICES`` → ``bin/derive_input_indices.py``
  (controls_inputs/*.txt, indices/*.txt)
"""
from __future__ import annotations

import csv
import re
from collections import Counter
from pathlib import Path

import pytest

from tests.characterization.conftest import STAGE_ROOTS
from tests.characterization.helpers.contract_compare import (
    check_csv_invariants,
    compare_csv_schema,
)
from tests.characterization.helpers.csv_compare import compare_csv_exact
from tests.characterization.helpers.pathless_import import import_without_bin_on_path
from tests.characterization.helpers.text_compare import compare_text_exact

# A cross-summary row is one designed sequence or one of the two synthesised
# controls. main.nf's own join is keyed on the design_<N> stem (main.nf:882),
# so a stem that does not parse is a sequence that silently dropped out of
# steering rather than a naming variant.
_SEQUENCE_NAME = re.compile(
    r"design_\d+_seq_\d+|input_control_polyA|input_control_scrambled"
)


@pytest.fixture
def ref(stage_reference_root):
    return stage_reference_root("negative_steering")


@pytest.fixture
def out(stage_output_root):
    return stage_output_root("negative_steering")


@pytest.mark.check_test_run
def test_cross_sequence_summary_from_aggregate(ref, out):
    """bin/cross_sequence_summary.py::aggregate — CSV-SCHEMA, cohort, counts and order.

    The exact row set is NOT pinned, and that is a change from when this
    fixture was a per-module harness over eight committed FASTAs. Against a
    full pipeline run the cohort is sampled twice over: RFD4-Proteina runs
    unseeded, and ``bin/rfd4_select.py`` then drops any sequence whose
    receptor sequence duplicates an earlier one, which took 128 to 107 on the
    2026-12-19 reference run. ``key_columns=["mpnn_sequence", "row_type"]``
    would therefore report a different-but-correct cohort as a regression.

    What a run does fix is pinned instead: the header and column kinds; the
    naming contract on every row; exactly one of each control; that every
    steered row has the per-sequence subtree it claims to summarise, which is
    what catches a cohort silently truncating upstream; the per-sequence
    counts rebuilt from each sequence's own passing_summary.csv with the
    producer's ``_tier_for_row`` (bin/cross_sequence_summary.py:761-765); and
    the row order rebuilt with its final sort key (:871-879).
    """
    rel = "negative_steering/cross_sequence_summary.csv"
    compare_csv_schema(ref / rel, out / rel, row_count="nonempty").assert_passed()
    check_csv_invariants(
        out / rel,
        allowed={
            "cross_tier": ["A", "B", "C", "none"],
            "row_type": ["steered", "control_polyA", "control_scrambled"],
        },
        not_null=["mpnn_sequence", "row_type", "cross_tier"],
        unique=["mpnn_sequence"],
    ).assert_passed()

    css = import_without_bin_on_path("cross_sequence_summary")
    with open(out / rel) as f:
        records = list(csv.DictReader(f))

    names = [r["mpnn_sequence"] for r in records]
    bad_names = [n for n in names if not _SEQUENCE_NAME.fullmatch(n)]
    assert not bad_names, f"rows not named design_<N>_seq_<M> or a control: {bad_names}"
    row_types = Counter(r["row_type"] for r in records)
    assert row_types["control_polyA"] == 1 and row_types["control_scrambled"] == 1, (
        f"expected exactly one of each control, got {dict(row_types)}"
    )
    orphans = [
        r["mpnn_sequence"] for r in records
        if not (out / "negative_steering" / "runs" / r["mpnn_sequence"]).is_dir()
    ]
    assert not orphans, (
        "summarised sequences with no negative_steering/runs/<sequence>/ "
        f"subtree: {orphans}"
    )

    wrong = []
    for rec in records:
        ps = out / "negative_steering" / "runs" / rec["mpnn_sequence"] / "passing_summary.csv"
        rows = list(csv.DictReader(open(ps))) if ps.exists() else []
        tiers = Counter(css._tier_for_row(r) for r in rows)
        expected = {
            "passing_rows_in_sequence": len(rows),
            "n_tier_A_in_sequence": tiers["A"],
            "n_tier_B_in_sequence": tiers["B"],
            "n_tier_C_in_sequence": tiers["C"],
        }
        got = {k: int(float(rec[k])) for k in expected}
        if got != expected:
            wrong.append(f"{rec['mpnn_sequence']}: wrote {got}, rebuilt {expected}")
    assert not wrong, "\n".join(wrong)

    def sort_key(rec):
        try:
            rank = int(float(rec["cross_rank_by_composite"]))
        except (TypeError, ValueError):
            rank = 10**9
        return (rank, css._TIER_ORDER[rec["cross_tier"]], rec["mpnn_sequence"])

    order = [r["mpnn_sequence"] for r in records]
    assert order == [r["mpnn_sequence"] for r in sorted(records, key=sort_key)], (
        f"rows are not in the producer's final order: {order}"
    )

@pytest.mark.check_test_run
def test_cross_sequence_summary_with_interface_metrics_from_compute_interface_metrics_py(
    ref, out,
):
    """bin/compute_interface_metrics.py — CSV-EXACT.

    Skipped — absent from the per-module negative_steering reference set.
    NEGSTEER_INTERFACE_METRICS runs in the per-module orthogonal_metrics
    test; the produced file lives at
    ``tests/orthogonal_metrics/example_output_files/negative_steering/cross_sequence_summary_with_interface_metrics.csv``.
    test_orthogonal_metrics.py owns that pin.
    """
    rel = "negative_steering/cross_sequence_summary_with_interface_metrics.csv"
    if not (ref / rel).exists():
        pytest.skip(
            f"absent from per-module reference set ({ref / rel}); "
            "produced by the per-module orthogonal_metrics test instead."
        )
    compare_csv_exact(ref / rel, out / rel).assert_passed()


def _files_in_subdir(ref_root: Path, sub: str) -> list[str]:
    base = ref_root / sub
    if not base.exists():
        return []
    return sorted(p.name for p in base.iterdir() if p.is_file() and not p.name.startswith("."))


def _safe_negsteer_ref_root() -> Path | None:
    """Resolve the negative_steering reference root at import time so
    parametrize ids are stable. Returns None if the directory is absent on
    a fresh checkout (data files are gitignored)."""
    here = Path(__file__).resolve()
    for parent in (here, *here.parents):
        if (parent / "nextflow.config").exists() or (parent / "main.nf").exists():
            candidate = parent / STAGE_ROOTS["negative_steering"] / "example_output_files"
            return candidate if candidate.exists() else None
    return None


_REF = _safe_negsteer_ref_root()
_CONTROLS_INPUTS = _files_in_subdir(_REF, "negative_steering/controls_inputs") if _REF else []
_INDICES = _files_in_subdir(_REF, "negative_steering/indices") if _REF else []


@pytest.mark.check_test_run
@pytest.mark.parametrize("filename", _CONTROLS_INPUTS)
def test_controls_inputs_from_derive_input_indices_py(ref, out, filename):
    """bin/derive_input_indices.py — TEXT-EXACT (controls_inputs/)."""
    rel = f"negative_steering/controls_inputs/{filename}"
    compare_text_exact(ref / rel, out / rel).assert_passed()


@pytest.mark.check_test_run
@pytest.mark.parametrize("filename", _INDICES)
def test_indices_from_derive_input_indices_py(ref, out, filename):
    """bin/derive_input_indices.py — TEXT-EXACT (indices/)."""
    rel = f"negative_steering/indices/{filename}"
    compare_text_exact(ref / rel, out / rel).assert_passed()
