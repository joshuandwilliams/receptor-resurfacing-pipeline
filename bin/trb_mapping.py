#!/usr/bin/env python3
"""Read RFdiffusion's own input-to-output residue mapping from a .trb file.

`rfdiffusion_filter.build_receptor_resnum_map` has to guess which design
residues came from which input residues, because a design PDB records only the
TOTAL number of de novo residues and not how they were split between the gaps.
With two or more variable-length segments that guess is usually wrong, and
everything keyed off the map shifts with it, including the design region handed
to negative steering.  `docs/known_defects.md` defect 7 measures the cost.

RFdiffusion already knows the answer and writes it down.  This module reads it.

What a .trb is
--------------
A plain `pickle.dump` of a dict, written next to each design PDB as
`<prefix>.trb`.  From RFdiffusion's `scripts/run_inference.py`:

    trb = dict(config=..., plddt=..., device=..., time=...)
    if hasattr(sampler, "contig_map"):
        for key, value in sampler.contig_map.get_mappings().items():
            trb[key] = value
    with open(f"{out_prefix}.trb", "wb") as f_out:
        pickle.dump(trb, f_out)

`get_mappings()` in `rfdiffusion/contigs.py` supplies the two keys used here:

    con_ref_pdb_idx    [(chain, resnum), ...]  held residues, INPUT numbering
    con_hal_pdb_idx    [(chain, resnum), ...]  the same residues, DESIGN
                                               numbering, index-for-index
    sampled_mask       [str, ...]  the realised contig per designed chain,
                                   every segment at its actual length

Both `con_*` lists are built from `contig_map.inpaint` and
`contig_map.inpaint_hal`, which cover the designed chain only.  The
carried-through binding partner is in `self.receptor` and appears under the
`complex_con_*` and `receptor_con_*` keys instead, so the `con_*` pair is
exactly the correspondence this pipeline wants and needs no filtering by which
chain is which.

A NAMING TRAP.  RFdiffusion's "receptor" is the target chain it holds fixed,
which this project calls the EFFECTOR.  RFdiffusion's "inpaint" chain is the
one carrying the designed region, which this project calls the RECEPTOR.  The
two vocabularies use the same word for opposite things, so this module says
`design`/`input` and never `receptor` except for the caller's chain argument.

Why the format is taken from source rather than from a file
-----------------------------------------------------------
No .trb survives in any run tree reachable from this machine: the pipeline does
not publish them and `scripts/clean_finished_run.sh` deletes `work/`.  The
layout above comes from RFdiffusion's own writer, and it is corroborated by
`analyses/02-design-region-novelty/trb_metrics.py` in
`resurfacing-experiments`, which ran against real .trb files salvaged from a
work directory and reads exactly these three keys the same way.
"""
from __future__ import annotations

import pickle
import re
from pathlib import Path
from typing import Dict, List, Optional, Sequence, Tuple

# A de novo segment in a realised sampled_mask.  RFdiffusion writes the
# sampled length as a degenerate range, so `4-4` means exactly four residues.
# A segment that still carries a real range has not been sampled and is a
# caller error rather than something to interpret.
_DENOVO_SEG = re.compile(r"^(\d+)-(\d+)$")
# A fixed segment: a chain letter then one residue or an inclusive range.
_FIXED_SEG = re.compile(r"^([A-Za-z]+)(\d+)(?:-(\d+))?$")


class TrbError(ValueError):
    """A .trb that cannot be used, naming the file and what is wrong with it.

    Raised rather than returning a partial mapping.  A partial mapping is the
    failure mode this module exists to remove: it looks like an answer and is
    silently wrong for every residue after the first bad segment.
    """


def load_trb(path: Path) -> dict:
    """The .trb as a dict, or TrbError naming the file.

    `pickle.load` rather than `numpy.load`: numpy only reaches the pickle
    branch for a non-npy file and would hide a genuinely corrupt one behind an
    error about magic bytes.
    """
    try:
        with open(path, "rb") as f:
            obj = pickle.load(f)
    except FileNotFoundError:
        raise TrbError(f"{path}: no such .trb")
    except Exception as exc:  # noqa: BLE001 - pickle raises many types
        raise TrbError(f"{path}: not a readable .trb: "
                       f"{type(exc).__name__}: {exc}") from exc
    if not isinstance(obj, dict):
        raise TrbError(f"{path}: .trb holds {type(obj).__name__}, not a dict")
    return obj


def fixed_pairs(trb: dict, *, source: str = "<trb>") -> List[Tuple[int, int]]:
    """`[(design_resnum, input_resnum), ...]` for every residue RFdiffusion held.

    Taken index-for-index from `con_hal_pdb_idx` and `con_ref_pdb_idx`, which
    `get_mappings` builds from the same filtered list in the same order.  A
    length mismatch between them means the file was not written by that code,
    so it raises rather than zipping to the shorter one.
    """
    try:
        ref = trb["con_ref_pdb_idx"]
        hal = trb["con_hal_pdb_idx"]
    except KeyError as exc:
        raise TrbError(
            f"{source}: .trb has no {exc.args[0]}.  get_mappings() writes it "
            f"whenever the sampler has a contig_map, so a .trb without it came "
            f"from a run with no contig and carries no mapping to use."
        ) from exc
    if len(ref) != len(hal):
        raise TrbError(f"{source}: con_ref_pdb_idx has {len(ref)} entries and "
                       f"con_hal_pdb_idx has {len(hal)}; they are built index "
                       f"for index and must match")
    out = []
    for r, h in zip(ref, hal):
        out.append((int(h[1]), int(r[1])))
    return out


def realised_mask(trb: dict, *, source: str = "<trb>") -> str:
    """The designed chain's realised contig, as one string.

    `sampled_mask` is a list with one entry per designed chain. This pipeline
    designs one chain, so a .trb with more than one entry is from a different
    kind of run and is refused rather than silently reduced to its first.
    """
    try:
        mask = trb["sampled_mask"]
    except KeyError as exc:
        raise TrbError(f"{source}: .trb has no sampled_mask") from exc
    if isinstance(mask, str):
        # Tolerated: a caller that already unwrapped it.
        return mask
    if not isinstance(mask, Sequence) or len(mask) != 1:
        n = len(mask) if isinstance(mask, Sequence) else "?"
        raise TrbError(f"{source}: sampled_mask has {n} chain entries, expected "
                       f"exactly 1.  This pipeline designs a single chain.")
    return str(mask[0])


def mask_segment_lengths(mask: str, *, source: str = "<mask>") -> List[int]:
    """De novo segment lengths, in order, from a realised sampled_mask.

    Every de novo segment in a realised mask is a degenerate range, so this is
    exact rather than divided. An unresolved range such as `2-10` means the
    mask was not realised and raises, because dividing it is the guess this
    module replaces.
    """
    out = []
    for seg in (s.strip() for s in mask.split("/")):
        if not seg or seg == "0":
            continue
        m = _DENOVO_SEG.match(seg)
        if not m:
            continue
        lo, hi = int(m.group(1)), int(m.group(2))
        if lo != hi:
            raise TrbError(
                f"{source}: sampled_mask segment {seg!r} is still a range. A "
                f"realised mask records the sampled length, so this file was "
                f"not written after sampling and its lengths are not usable."
            )
        out.append(lo)
    return out


def build_receptor_resnum_map_from_trb(
    rec_atoms: Sequence[dict],
    trb: dict,
    *,
    source: str = "<trb>",
    synthetic_base: Optional[int] = None,
) -> Tuple[Dict[int, int], dict]:
    """`build_receptor_resnum_map`'s contract, taken from the .trb.

    Returns `(mapping, segment_info)` with the same shape the guessing version
    returns, so it is a drop-in:

        mapping[positional_index] -> input PDB resnum, or a synthetic number
                                     above every real one for a de novo residue
        segment_info["per_region_lengths"]      actual, not divided
        segment_info["per_region_atom_ranges"]  (start, end) per region
        segment_info["receptor_position_order"] resnum per position, in order

    A held position takes its input resnum from the .trb pair whose design
    resnum matches that atom. A position with no pair is de novo. Nothing is
    inferred from segment arithmetic, so a contig with any number of
    variable-length segments maps exactly.

    TWO INDEPENDENT DERIVATIONS, CROSS-CHECKED.  The mapping comes from the
    `con_*` pairs, which assume nothing about how the design chain is numbered.
    The region boundaries come from walking `sampled_mask`, which is the only
    source that separates two ADJACENT de novo segments: in the design PDB they
    are one unbroken run of unheld residues, so a run-length reading of the
    same file would report one region where the contig asked for two.  The two
    derivations must agree on the total de novo count, and a disagreement
    raises.  A disagreement means an assumption broke, and a map that is
    silently wrong after the first bad segment is the defect this module exists
    to remove.

    `synthetic_base` defaults to just above the highest input resnum the .trb
    mentions, which keeps the guessing version's invariant that a de novo
    number can never collide with a real one. Downstream calls a residue
    "design" exactly when its number is absent from the fixed set.
    """
    pairs = fixed_pairs(trb, source=source)
    design_to_input = dict(pairs)
    if len(design_to_input) != len(pairs):
        dupes = sorted({d for d, _ in pairs
                        if sum(1 for x, _ in pairs if x == d) > 1})
        raise TrbError(f"{source}: design residue(s) {dupes[:10]} appear more "
                       f"than once in con_hal_pdb_idx; the mapping would not "
                       f"be a function")

    if synthetic_base is None:
        synthetic_base = (max(design_to_input.values()) + 1000
                          if design_to_input else 1000)

    # ── The mapping, from the pairs ──────────────────────────────────────
    mapping: Dict[int, int] = {}
    order: List[int] = []
    denovo_positions: List[int] = []
    synthetic = synthetic_base
    for idx, atom in enumerate(rec_atoms):
        held = design_to_input.get(int(atom["resnum"]))
        if held is not None:
            mapping[idx] = held
            order.append(held)
        else:
            mapping[idx] = synthetic
            order.append(synthetic)
            denovo_positions.append(idx)
            synthetic += 1

    # ── The region boundaries, from the mask ─────────────────────────────
    seg_lengths = mask_segment_lengths(realised_mask(trb, source=source),
                                       source=source)
    if sum(seg_lengths) != len(denovo_positions):
        raise TrbError(
            f"{source}: sampled_mask gives {sum(seg_lengths)} de novo residues "
            f"in segments {seg_lengths}, but {len(denovo_positions)} of the "
            f"{len(rec_atoms)} design residues are absent from "
            f"con_hal_pdb_idx. The .trb's two records of the same run "
            f"disagree, so neither is used."
        )

    region_ranges: List[Tuple[int, int]] = []
    cursor = 0
    for n in seg_lengths:
        block = denovo_positions[cursor:cursor + n]
        region_ranges.append((block[0], block[-1] + 1) if block else (0, 0))
        cursor += n

    return mapping, {
        "per_region_lengths": list(seg_lengths),
        "per_region_atom_ranges": region_ranges,
        "receptor_position_order": order,
    }


def trb_path_for(design_pdb: Path) -> Path:
    """The .trb RFdiffusion writes beside `design_pdb`.

    `inference.output_prefix` drives both names, so `design_3.pdb` is
    accompanied by `design_3.trb`.
    """
    return design_pdb.with_suffix(".trb")
