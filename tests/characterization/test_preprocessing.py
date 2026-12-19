"""Stage 1 — Preprocessing.

Pins the output of ``modules/preprocessing.nf``: ``RESOLVE_CONTIGS`` runs
``bin/resolve_contigs.py`` and writes ``processed_contigs.txt``.

TEXT-EXACT, because nothing here is sampled. The script expands the bare
chain letters in ``params.contigs`` into explicit residue ranges measured off
``params.pdb_file``, so for fixed inputs there is one right answer:
``A1-32/10-20/A46-72/6-6 C`` becomes ``A1-32/10-20/A46-72/6-6 C32-113``.
That expansion is not cosmetic. ``bin/derive_input_design_region.py``'s
``_parse_contigs`` reads the bare form as ``('C', 0, 0, False)``, a
zero-length range, and the resolved form as ``('C', 32, 113, False)``, so
without it the input control's true interface is derived against residues
that are not there.

The whole file was ``pytest.mark.skip`` until 2026-12-19, on the grounds that
preprocessing had no per-module reference set. It has one now, holding the
single 30-byte file above, and the test runs. The producer was
``bin/rfdiffusion_contigs.py``; the RFD4-Proteina swap deleted that script
with the rest of the RFdiffusion module and it came back as
``bin/resolve_contigs.py``, since RESOLVE_CONTIGS is a stage the swap keeps.
"""
from __future__ import annotations

import pytest

from tests.characterization.helpers.text_compare import compare_text_exact


@pytest.fixture
def ref(stage_reference_root):
    return stage_reference_root("preprocessing")


@pytest.fixture
def out(stage_output_root):
    return stage_output_root("preprocessing")


@pytest.mark.check_test_run
def test_processed_contigs_from_resolve_contigs_py(ref, out):
    """bin/resolve_contigs.py — TEXT-EXACT."""
    rel = "preprocessing/processed_contigs.txt"
    compare_text_exact(ref / rel, out / rel).assert_passed()
