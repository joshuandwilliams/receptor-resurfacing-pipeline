"""Unit tests for bin/designed_sequence.py (Phase 4 Tier 4.1)."""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

_REPO_ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(_REPO_ROOT / "bin"))

import contig_spec as cs  # noqa: E402
import designed_backbone as db  # noqa: E402
import designed_sequence as ds  # noqa: E402
import protein_structure_prediction as psp  # noqa: E402

from tests.characterization.helpers.pathless_import import (  # noqa: E402
    import_without_bin_on_path,
)


def _make_backbone(tmp_path):
    p = tmp_path / "f.pdb"
    p.write_text("")
    contig = cs.ContigSpec.from_resolved_string("A1-10/5/A15-20 B")
    s = psp.ProteinStructurePrediction(
        path=p, receptor_chain="A", effector_chain="B")
    return db.DesignedBackbone(
        pdb_path=p, design_id="design_03", contig=contig, structure=s)


_RECEPTOR_21 = "A" * 10 + "MNRSV" + "L" * 6   # 21 residues
_NATIVE_DR = "MNRSV"   # the wild-type residues at design positions
_MPNN_DR = "MPRSY"     # MPNN-designed at design positions


@pytest.mark.logic
class TestConstruction:
    def test_basic(self, tmp_path):
        b = _make_backbone(tmp_path)
        d = ds.DesignedSequence(
            backbone=b, sequence_id="design_03_seq_01",
            corrected_receptor=_RECEPTOR_21,
            designed_residues=_MPNN_DR,
            native_residues=_NATIVE_DR,
            mpnn_score=0.8)
        assert d.sequence_id == "design_03_seq_01"
        assert d.design_id == "design_03"
        assert d.receptor_chain == "A"

    def test_empty_sequence_id_raises(self, tmp_path):
        b = _make_backbone(tmp_path)
        with pytest.raises(ValueError, match="sequence_id"):
            ds.DesignedSequence(
                backbone=b, sequence_id="",
                corrected_receptor=_RECEPTOR_21,
                designed_residues=_MPNN_DR, native_residues=_NATIVE_DR)

    def test_wrong_backbone_type_raises(self):
        with pytest.raises(TypeError, match="DesignedBackbone"):
            ds.DesignedSequence(
                backbone="not a backbone", sequence_id="d",
                corrected_receptor=_RECEPTOR_21,
                designed_residues=_MPNN_DR, native_residues=_NATIVE_DR)

    def test_short_corrected_receptor_raises(self, tmp_path):
        b = _make_backbone(tmp_path)
        with pytest.raises(ValueError, match="too short"):
            ds.DesignedSequence(
                backbone=b, sequence_id="d",
                corrected_receptor="A" * 5,  # too short for the 21-residue contig
                designed_residues=_MPNN_DR, native_residues=_NATIVE_DR)


@pytest.mark.logic
class TestSequenceViews:
    def test_to_fasta(self, tmp_path):
        b = _make_backbone(tmp_path)
        d = ds.DesignedSequence(
            backbone=b, sequence_id="d",
            corrected_receptor=_RECEPTOR_21,
            designed_residues=_MPNN_DR, native_residues=_NATIVE_DR)
        fasta = d.to_fasta()
        assert fasta.startswith(">d\n")
        assert _RECEPTOR_21 in fasta

    def test_mutations_vs_native(self, tmp_path):
        b = _make_backbone(tmp_path)
        d = ds.DesignedSequence(
            backbone=b, sequence_id="d",
            corrected_receptor=_RECEPTOR_21,
            designed_residues=_MPNN_DR, native_residues=_NATIVE_DR)
        # _MPNN_DR = "MPRSY" vs _NATIVE_DR = "MNRSV"
        # Position 0: M vs M (same)
        # Position 1: P vs N (different) -> at design position 12
        # Position 2: R vs R (same)
        # Position 3: S vs S (same)
        # Position 4: Y vs V (different) -> at design position 15
        muts = d.mutations_vs_native()
        # Design region is 11..15
        assert (12, "N", "P") in muts
        assert (15, "V", "Y") in muts
        assert len(muts) == 2

    def test_n_changes(self, tmp_path):
        b = _make_backbone(tmp_path)
        d = ds.DesignedSequence(
            backbone=b, sequence_id="d",
            corrected_receptor=_RECEPTOR_21,
            designed_residues=_MPNN_DR, native_residues=_NATIVE_DR)
        assert d.n_changes() == 2

    def test_no_changes_when_identical(self, tmp_path):
        b = _make_backbone(tmp_path)
        d = ds.DesignedSequence(
            backbone=b, sequence_id="d",
            corrected_receptor=_RECEPTOR_21,
            designed_residues=_NATIVE_DR, native_residues=_NATIVE_DR)
        assert d.mutations_vs_native() == []
        assert d.n_changes() == 0


@pytest.mark.logic
class TestImmutability:
    def test_frozen(self, tmp_path):
        b = _make_backbone(tmp_path)
        d = ds.DesignedSequence(
            backbone=b, sequence_id="d",
            corrected_receptor=_RECEPTOR_21,
            designed_residues=_MPNN_DR, native_residues=_NATIVE_DR)
        with pytest.raises((AttributeError, Exception)):
            d.sequence_id = "new"  # type: ignore


# ── Non-string sequence fields ───────────────────────────────────────
#
# Each of the three sequence fields is type-checked separately rather than in
# one loop, because the fields are populated from three different columns of
# scored_metadata.csv and a missing column reads back as None, not "". A None
# that reached mutations_vs_native() would raise AttributeError on .replace()
# several frames away from the record that was built wrong.

@pytest.mark.logic
@pytest.mark.parametrize(
    ("field", "value"),
    [("corrected_receptor", None), ("designed_residues", None),
     ("native_residues", None), ("designed_residues", ["M", "P"])],
)
def test_a_non_string_sequence_field_is_refused_at_construction(
        tmp_path, field, value):
    kwargs = dict(
        backbone=_make_backbone(tmp_path), sequence_id="design_03_seq_01",
        corrected_receptor=_RECEPTOR_21, designed_residues=_MPNN_DR,
        native_residues=_NATIVE_DR)
    kwargs[field] = value
    with pytest.raises(TypeError, match=field):
        ds.DesignedSequence(**kwargs)


# ── Repr ─────────────────────────────────────────────────────────────

@pytest.mark.logic
def test_the_repr_formats_the_mpnn_score_to_three_places(tmp_path):
    """MPNN writes scores like 1.0423, and the repr is what appears in a
    traceback or an interactive listing, so it is fixed to three places."""
    b = _make_backbone(tmp_path)
    d = ds.DesignedSequence(
        backbone=b, sequence_id="design_03_seq_01",
        corrected_receptor=_RECEPTOR_21, designed_residues=_MPNN_DR,
        native_residues=_NATIVE_DR, mpnn_score=1.0423)
    assert repr(d) == (
        "DesignedSequence(sequence_id='design_03_seq_01', "
        "design_id='design_03', mpnn_score=1.042)")


@pytest.mark.logic
def test_the_repr_says_none_for_an_unscored_sequence(tmp_path):
    """mpnn_score is optional: a sequence built before the MPNN score join
    carries None, and formatting None with :.3f would raise inside __repr__."""
    b = _make_backbone(tmp_path)
    d = ds.DesignedSequence(
        backbone=b, sequence_id="design_03_seq_01",
        corrected_receptor=_RECEPTOR_21, designed_residues=_MPNN_DR,
        native_residues=_NATIVE_DR)
    assert repr(d) == (
        "DesignedSequence(sequence_id='design_03_seq_01', "
        "design_id='design_03', mpnn_score=None)")


# ── Container import path ────────────────────────────────────────────

@pytest.mark.logic
def test_the_module_puts_bin_on_the_path_before_importing_its_siblings():
    """`from designed_backbone import DesignedBackbone` resolves in the
    container only because the module first inserts its own directory into
    sys.path. Every other test here imports it with bin/ already on the path,
    which skips the insert."""
    module = import_without_bin_on_path("designed_sequence")
    assert module.DesignedSequence is not ds.DesignedSequence
    assert module.DesignedBackbone.__name__ == "DesignedBackbone"
