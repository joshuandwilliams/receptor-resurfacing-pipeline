"""Stage 7 — Plots.

Pins each PNG in the per-stage ``plots/`` directories with PNG-RENDERED: the
file decodes, carries more than one colour, and has the reference's exact
pixel dimensions.

Not PNG-PERCEPTUAL, because every plot in this tier draws values a sampler
chose. The first HPC round-trip, on 2026-11-29, measured it: against a
reference from a different run, ``mpnn_score_distribution.png`` scored
SSIM 0.8356 and ``rosetta_sc_histogram.png`` 0.9183, both below the 0.95
threshold, with nothing wrong in either. Comparing pixels across runs would
measure RFdiffusion, ProteinMPNN and Boltz-2 rather than the plot scripts, and
refreshing the reference each time only hides that by comparing a file with
itself.

What the plot scripts do fix is the figure geometry, from ``figsize`` and
``dpi``, and that a figure was drawn at all: a script that raised half way
still leaves a single-colour canvas on disk. All 26 plots matched the
reference's dimensions exactly across two independent runs, and the smallest
colour count was 264, so both halves of this check have real force. The
content of each plot is pinned upstream, through the CSV and JSON its data
comes from.

Each parametrised case carries an explicit ``stage`` field so the
reference and output paths resolve under the per-module roots:

    negative_steering  → tests/negative_steering/example_output_files/plots/
    orthogonal_metrics → tests/orthogonal_metrics/example_output_files/plots/

(The rfdiffusion, rosetta_filtering and proteinmpnn stages left with the
engine swap, and so did their plot CLIs. `STAGE_ROOTS` in conftest.py is the
live list.)

Producers (by filename prefix; full mapping in plan §2.7):
- ``negsteer_*.png``   → ``NEGSTEER_PLOTS`` / ``NEGSTEER_WITHIN_SEQUENCE_PLOTS``
                         (``bin/negsteer_plots.py`` / within-sequence variants)
- ``orthogonal_*.png`` → ``ORTHOG_PLOTS`` /
                         ``bin/orthogonal_metrics_plots.py``

Plots emitted by the orthogonal_metrics module are absent from the
per-module reference set (the AF3/biophys/rosetta streams that feed those
plots did not run on the per-module fixture — see test_orthogonal_metrics.py).
A skip-only placeholder row keeps each ORTHOG_PLOTS plot in the
parametrize list so the reference can be extended without adding new
tests.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from tests.characterization.conftest import STAGE_ROOTS
from tests.characterization.helpers.contract_compare import compare_png_rendered


def _safe_repo_root() -> Path | None:
    here = Path(__file__).resolve()
    for parent in (here, *here.parents):
        if (parent / "nextflow.config").exists() or (parent / "main.nf").exists():
            return parent
    return None


def _enumerate_pngs() -> list[tuple[str, str]]:
    """Walk each per-stage example_output_files/plots/ and return
    (stage, filename) tuples for every PNG present. Resolved at import
    time so parametrize ids are stable across collection runs.
    """
    repo_root = _safe_repo_root()
    if repo_root is None:
        return []
    pairs: list[tuple[str, str]] = []
    for stage, stage_dir in STAGE_ROOTS.items():
        plots = repo_root / stage_dir / "example_output_files" / "plots"
        if not plots.exists():
            continue
        for p in sorted(plots.iterdir()):
            if p.is_file() and p.suffix == ".png":
                pairs.append((stage, p.name))
    return pairs


# Plots known to be produced by ORTHOG_PLOTS but absent from the per-module
# orthogonal_metrics reference set (the AF3/biophys/rosetta streams that
# feed them did not run on the per-module fixture). Kept as parametrize
# placeholders so the reference can be extended without new tests.
_ORTHOGONAL_PLOTS_PLACEHOLDERS: list[tuple[str, str]] = [
    ("orthogonal_metrics", "orthogonal_combined_cohort_summary.png"),
    ("orthogonal_metrics", "orthogonal_filter_cascade.png"),
    ("orthogonal_metrics", "orthogonal_metrics_vs_composite.png"),
]


_PNGS_PRESENT = _enumerate_pngs()
_PNGS = sorted(set(_PNGS_PRESENT) | set(_ORTHOGONAL_PLOTS_PLACEHOLDERS))


# Every one of these figures is saved with ``bbox_inches="tight"``, so its
# pixel size follows the rendered extent of its text, and two hosts with
# different font metrics render the same figure at slightly different sizes.
# At the default 0% the strategy can therefore only pass when the reference
# and the run were rendered on the same machine -- which is not the documented
# route: tests/characterization/README.md has the tier run on a laptop against
# a cluster run.
#
# 1% is measured, not guessed. Rendering the SAME plot code on both hosts
# against the 2026-12-19 reference run's own CSVs gave, cluster against Mac:
# cascade 0.07% / 0.82%, metrics-vs-composite 0.05% / 0.09%, combined summary
# 0.13% / 0.03%, af3-vs-boltz 0.24% / 0.23% (width / height). The largest is
# 0.82%. For contrast, the content change in the same session -- dropping the
# AF3 column from the combined summary -- moved its width 5.26% on one host,
# so a real column leaving is still five times the tolerance.
_PNG_SIZE_TOLERANCE_PCT = 1.0


@pytest.mark.check_test_run
@pytest.mark.parametrize(
    ("stage", "filename"),
    _PNGS,
    ids=[f"{s}-{f}" for s, f in _PNGS],
)


def test_plot_from_plot_module(stage_reference_root, stage_output_root, stage, filename):
    """matplotlib plot module (see filename prefix in module docstring) — PNG-RENDERED."""
    ref_root = stage_reference_root(stage)
    rel = f"plots/{filename}"
    target = ref_root / rel
    if not target.exists():
        pytest.skip(
            f"absent from per-module reference set ({target}); "
            "the producer chain feeding this plot did not run on the per-module fixture."
        )
    out_root = stage_output_root(stage)
    compare_png_rendered(
        target, out_root / rel, size_tolerance_pct=_PNG_SIZE_TOLERANCE_PCT,
    ).assert_passed()
