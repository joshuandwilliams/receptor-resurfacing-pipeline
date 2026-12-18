#!/usr/bin/env python
"""
rfd4_filter.py
--------------
Read RFD4-Proteina's generated CIFs and write what the rest of the pipeline
already consumes: a metrics JSON in the shape of the old
``rfdiffusion_metrics.json``, split two-chain PDBs, and per-design FASTAs.

WHY THE MAPPING IS NOW EXACT
----------------------------
Everything downstream keys off one question: which residues of the designed
chain are de novo, and which are retained scaffold.  The old answer divided
a total de novo length across the contig's gaps and guessed, which is exact
only when at most one segment carries a length range.
``docs/known_defects.md`` defect 7 measures the cost: on
``crystal_auto5A_contig`` the guess misplaced design-region positions for
62 of 64 designs, so negative steering was offered retained scaffold to
mutate and blocked from positions it was meant to build.

RFD4 writes the answer per atom.  Every generated CIF carries an
``_atom_site`` column ``annotation_src-component_1_atom`` -- ``SA_SRC`` --
holding the source contig label of each atom, such as ``A17``, or ``.``
where the atom was generated.  There is no total to divide and no
arithmetic to get wrong.  The model predicts the correspondence itself
through two auxiliary heads, so this is structural rather than incidental.

``mapping_source`` is written as ``"sa_src"`` in every entry, where the old
file wrote ``"trb"`` or ``"contig_guess"``, so a reader can still tell which
route produced the numbers.

NUMBERING
---------
RFD4 renumbers each output chain from 1.  That makes
``receptor_position_order`` simply ``[1..N]`` over the designed chain, and
``per_design_design_residues`` the subset whose ``SA_SRC`` is ``.``.  The
old file had to invent synthetic residue numbers above the highest input
one to name de novo positions; nothing here does.

``bin/derive_design_region.py`` intersects those two lists to get 0-based
positional indices, so the pair has to be consistent with each other rather
than with the input structure, which it is by construction.

CHAIN NAMING
------------
The split PDBs are written chain A = designed, chain B = effector,
renumbered from 1, because that is what every post-design consumer assumes
and what ``modules/negative_steering.nf`` passes as
``params.rfdiff_output_receptor_chain`` / ``_effector_chain``.  RFD4's own
output keeps the input chain ids instead -- on this repo's fixture that is A
and C, and on a whole-chain binder design it is A and B -- so the rename
happens here rather than being assumed anywhere downstream.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import sys
from typing import Dict, List, Optional, Sequence, Tuple

# Every downstream join keys on this. main.nf parses a FASTA name with
# ^(design_\d+)_seq_\d+$ and silently drops anything else, so a stem in any
# other shape does not fail, it steers nothing and Nextflow calls that
# success. Checked here instead, where it can say what to do about it.
DESIGN_STEM = re.compile(r"^design_\d+$")

__all__ = [
    "Rfd4FilterError",
    "DESIGN_STEM",
    "check_design_stem",
    "SA_SRC_COLUMN",
    "read_atom_table",
    "design_residues",
    "contact_pairs",
    "split_pdb_lines",
    "one_letter_sequence",
    "main",
]

# The CIF column RFD4 writes per-atom provenance into.  Named in its
# docs/reference/output-format.md as the SA_SRC standard annotation.
SA_SRC_COLUMN = "annotation_src-component_1_atom"

# Value SA_SRC carries for an atom that was generated rather than kept.
UNCONDITIONED = "."

THREE_TO_ONE = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
}


class Rfd4FilterError(ValueError):
    """A generated CIF that cannot be read, raised rather than guessed at."""


# ═════════════════════════════════════════════════════════════════════════
# CIF reading
# ═════════════════════════════════════════════════════════════════════════


def read_atom_table(path) -> List[dict]:
    """Every atom of a generated CIF, as dicts.

    Reads the ``_atom_site`` loop as a table rather than building a
    structure, because the columns that matter here -- ``SA_SRC`` above all
    -- are RFD4's own additions that a structure reader discards.

    Returns one dict per atom with keys ``chain``, ``resnum``, ``resname``,
    ``atom``, ``x``, ``y``, ``z`` and ``src``.
    """
    import gemmi  # noqa: PLC0415

    block = gemmi.cif.read(str(path)).sole_block()
    # gemmi's find() returns no rows when ANY requested tag is absent, so a
    # CIF without the SA_SRC column looks identical to one with no atoms.
    # The two are told apart here, because the first is a CIF from some
    # other tool and the second is a broken file, and the fixes differ.
    table = block.find("_atom_site.", [
        "label_asym_id", "auth_seq_id", "label_comp_id", "label_atom_id",
        "Cartn_x", "Cartn_y", "Cartn_z", SA_SRC_COLUMN,
    ])
    if not len(table):
        if not len(block.find("_atom_site.", ["label_asym_id"])):
            raise Rfd4FilterError(f"{path}: no _atom_site rows")
        raise Rfd4FilterError(
            f"{path}: no {SA_SRC_COLUMN} column.  That is RFD4-Proteina's "
            f"per-atom provenance, and without it which residues are de "
            f"novo cannot be recovered.  This looks like a CIF from "
            f"something other than rfd4-generate."
        )
    out = []
    for row in table:
        out.append({
            "chain": str(row[0]),
            "resnum": int(row[1]),
            "resname": str(row[2]).strip().upper(),
            "atom": str(row[3]).strip(),
            "x": float(row[4]), "y": float(row[5]), "z": float(row[6]),
            "src": str(row[7]).strip(),
        })
    return out


def check_design_stem(name: str) -> None:
    """Refuse a design stem the downstream joins would silently drop.

    rfd4-generate names each output after its example id, and
    ConditionSpecDataset appends ``_<i>`` per replicate at every replicate
    count, so an example named ``design`` yields ``design_0``, ``design_1``
    and so on. Naming it anything else -- the project name, say -- yields
    stems that main.nf's regex rejects, and the whole steering half then
    runs on an empty channel without erroring.
    """
    if DESIGN_STEM.match(name):
        return
    raise Rfd4FilterError(
        f"design stem {name!r} is not of the form design_<N>, so every "
        f"downstream join would drop it and negative steering would run on "
        f"nothing while still reporting success.  rfd4-generate names its "
        f"outputs after the example id in the condition spec, so pass "
        f"`--name design` to bin/rfd4_prep.py rather than a run-specific "
        f"name."
    )


# ═════════════════════════════════════════════════════════════════════════
# Pure core
# ═════════════════════════════════════════════════════════════════════════


def residues_in_order(atoms: Sequence[dict], chain: str) -> List[int]:
    """This chain's residue numbers, in the order they appear, deduplicated."""
    seen = set()
    out = []
    for a in atoms:
        if a["chain"] != chain or a["resnum"] in seen:
            continue
        seen.add(a["resnum"])
        out.append(a["resnum"])
    return out


def design_residues(atoms: Sequence[dict], chain: str) -> List[int]:
    """Residue numbers of ``chain`` that RFD4 generated rather than kept.

    A residue counts as de novo when every one of its atoms carries the
    unconditioned SA_SRC marker.  Whole residues are either kept or built,
    so a residue with a mix is a contradiction rather than a partial case,
    and this refuses instead of choosing.
    """
    by_res: Dict[int, set] = {}
    for a in atoms:
        if a["chain"] != chain:
            continue
        by_res.setdefault(a["resnum"], set()).add(
            a["src"] == UNCONDITIONED or a["src"] == "?"
        )
    mixed = sorted(r for r, flags in by_res.items() if len(flags) > 1)
    if mixed:
        raise Rfd4FilterError(
            f"chain {chain} residue(s) {mixed[:10]} carry both kept and "
            f"generated atoms in {SA_SRC_COLUMN}.  A residue is one or the "
            f"other, so this is a malformed CIF rather than a case to "
            f"interpret."
        )
    return sorted(r for r, flags in by_res.items() if True in flags)


def contact_pairs(
    atoms: Sequence[dict],
    design_chain: str,
    effector_chain: str,
    cutoff: float,
) -> List[Tuple[int, int]]:
    """Residue pairs across the interface within ``cutoff`` angstroms.

    All-atom rather than CA-only, because RFD4 writes side chains and the
    old backbone-only interface was an artefact of RFdiffusion emitting
    N/CA/C/O with de novo positions labelled glycine.
    """
    cut2 = cutoff * cutoff
    rec = [a for a in atoms if a["chain"] == design_chain]
    eff = [a for a in atoms if a["chain"] == effector_chain]
    pairs = set()
    for a in rec:
        ax, ay, az = a["x"], a["y"], a["z"]
        for b in eff:
            dx = ax - b["x"]
            if dx * dx > cut2:
                continue
            dy = ay - b["y"]
            dz = az - b["z"]
            if dx * dx + dy * dy + dz * dz <= cut2:
                pairs.add((a["resnum"], b["resnum"]))
    return sorted(pairs)


def one_letter_sequence(atoms: Sequence[dict], chain: str) -> str:
    """The chain's sequence, one letter per residue, in residue order.

    An unrecognised residue becomes ``X`` rather than being dropped, so the
    sequence stays the same length as the residue list and positional
    indices into it keep meaning.
    """
    seq = []
    for resnum in residues_in_order(atoms, chain):
        name = next(
            a["resname"] for a in atoms
            if a["chain"] == chain and a["resnum"] == resnum
        )
        seq.append(THREE_TO_ONE.get(name, "X"))
    return "".join(seq)


def split_pdb_lines(
    atoms: Sequence[dict],
    design_chain: str,
    effector_chain: str,
) -> List[str]:
    """PDB ATOM records with the designed chain as A and the effector as B.

    Residue numbers are already 1-based per chain in RFD4's output, so they
    are carried straight through.
    """
    lines = []
    serial = 1
    for src_chain, out_chain in ((design_chain, "A"), (effector_chain, "B")):
        for a in atoms:
            if a["chain"] != src_chain:
                continue
            name = a["atom"]
            padded = f" {name:<3}" if len(name) < 4 else name
            element = (name[0] if name[0].isalpha() else name[1:2]).upper()
            lines.append(
                f"ATOM  {serial:>5} {padded}{'':1}{a['resname']:>3} "
                f"{out_chain}{a['resnum']:>4}{'':4}"
                f"{a['x']:>8.3f}{a['y']:>8.3f}{a['z']:>8.3f}"
                f"{1.00:>6.2f}{0.00:>6.2f}{'':>10}{element:>2}"
            )
            serial += 1
        lines.append("TER")
    lines.append("END")
    return lines


def build_entry(
    name: str,
    atoms: Sequence[dict],
    design_chain: str,
    effector_chain: str,
    cutoff: float,
    min_frac: float,
) -> dict:
    """One design's metrics entry, in the shape the old file used."""
    order = residues_in_order(atoms, design_chain)
    if not order:
        raise Rfd4FilterError(
            f"{name}: chain {design_chain!r} holds no residues "
            f"(chains present: {sorted({a['chain'] for a in atoms})})"
        )
    denovo = design_residues(atoms, design_chain)
    pairs = contact_pairs(atoms, design_chain, effector_chain, cutoff)
    denovo_set = set(denovo)
    n_contacts = len(pairs)
    n_in = sum(1 for r, _ in pairs if r in denovo_set)
    frac_in = n_in / n_contacts if n_contacts else 0.0
    contacted = {r for r, _ in pairs if r in denovo_set}
    coverage = len(contacted) / len(denovo) if denovo else 0.0
    passes = frac_in >= min_frac if n_contacts else False

    return {
        "design": name,
        # Where the old file wrote "trb" or "contig_guess".  Nothing here
        # is derived by arithmetic over a total length.
        "mapping_source": "sa_src",
        "n_receptor_residues": len(order),
        "n_contact_pairs": n_contacts,
        "n_unique_receptor_residues": len({r for r, _ in pairs}),
        "n_unique_effector_residues": len({e for _, e in pairs}),
        "n_contacts_in_design": n_in,
        "n_contacts_outside_design": n_contacts - n_in,
        "frac_contacts_in_design": round(frac_in, 4),
        "design_region_coverage": round(coverage, 4),
        "receptor_contact_residues": sorted({r for r, _ in pairs}),
        "effector_contact_residues": sorted({e for _, e in pairs}),
        "contact_pairs": [list(p) for p in pairs],
        "per_design_design_residues": denovo,
        "receptor_position_order": order,
        "passes_filter": passes,
    }


# ═════════════════════════════════════════════════════════════════════════
# CLI
# ═════════════════════════════════════════════════════════════════════════


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="Filter RFD4-Proteina designs and write pipeline metrics."
    )
    ap.add_argument("--design-dir", required=True,
                    help="directory holding the generated *.cif files")
    ap.add_argument("--design-chain", required=True,
                    help="chain being redesigned, in RFD4's output naming")
    ap.add_argument("--effector-chain", required=True,
                    help="binding partner chain, in RFD4's output naming")
    ap.add_argument("--contact-cutoff", type=float, default=8.0)
    ap.add_argument("--min-design-region-contact-frac", type=float, default=0.0)
    ap.add_argument("--out-metrics", default="rfd4_metrics.json")
    ap.add_argument("--out-summary", default="filter_summary.json")
    ap.add_argument("--split-dir", default="split")
    ap.add_argument("--fasta-dir", default="fastas")
    ap.add_argument("--passing-list", default="passing_designs.txt")
    # Inverse-folding mode.  RFD4_INVERSE_FOLD resamples sequences on one
    # already-generated backbone, so there is no new geometry to score and
    # no metrics entry to write -- only sequences, numbered from
    # --seq-start so they continue the co-designed sequence 0 rather than
    # colliding with it.
    ap.add_argument("--fasta-only", action="store_true",
                    help="write sequences only, no metrics or split PDBs")
    ap.add_argument("--design-name", default=None,
                    help="stem for --fasta-only output, e.g. design_3")
    ap.add_argument("--seq-start", type=int, default=0,
                    help="index of the first sequence written")
    args = ap.parse_args(argv)

    cifs = sorted(
        os.path.join(args.design_dir, f)
        for f in os.listdir(args.design_dir)
        if f.endswith(".cif")
    )
    if not cifs:
        print(f"ERROR: no .cif files in {args.design_dir}", file=sys.stderr)
        return 1

    os.makedirs(args.fasta_dir, exist_ok=True)

    if args.fasta_only:
        if not args.design_name:
            print("ERROR: --fasta-only needs --design-name", file=sys.stderr)
            return 2
        for i, path in enumerate(cifs):
            try:
                atoms = read_atom_table(path)
            except Rfd4FilterError as exc:
                print(f"ERROR: {exc}", file=sys.stderr)
                return 1
            rec = one_letter_sequence(atoms, args.design_chain)
            eff = one_letter_sequence(atoms, args.effector_chain)
            seq_index = args.seq_start + i
            out = os.path.join(
                args.fasta_dir, f"{args.design_name}_seq_{seq_index}.fasta"
            )
            with open(out, "w") as fh:
                fh.write(f">receptor\n{rec}\n>effector\n{eff}\n")
            print(f"  {args.design_name}_seq_{seq_index}: "
                  f"{len(rec)} receptor residues")
        print(f"  wrote {len(cifs)} sequence(s)")
        return 0

    os.makedirs(args.split_dir, exist_ok=True)

    entries, passing, filtered = [], [], []
    for path in cifs:
        name = os.path.basename(path)[: -len(".cif")]
        if name.endswith("_generated"):
            name = name[: -len("_generated")]
        try:
            check_design_stem(name)
            atoms = read_atom_table(path)
            entry = build_entry(
                name, atoms, args.design_chain, args.effector_chain,
                args.contact_cutoff, args.min_design_region_contact_frac,
            )
        except Rfd4FilterError as exc:
            print(f"ERROR: {exc}", file=sys.stderr)
            return 1

        entries.append(entry)
        (passing if entry["passes_filter"] else filtered).append(name)

        with open(os.path.join(args.split_dir, f"{name}.pdb"), "w") as fh:
            fh.write("\n".join(
                split_pdb_lines(atoms, args.design_chain, args.effector_chain)
            ) + "\n")

        # Named design_N_seq_0, not design_N.  The co-designed sequence is
        # this backbone's sequence 0, and any inverse-folding replicates are
        # 1 upward, so the design_N_seq_M naming that fourteen files parse
        # and every per-sequence tiering rule keys on survives the engine
        # swap untouched.
        rec = one_letter_sequence(atoms, args.design_chain)
        eff = one_letter_sequence(atoms, args.effector_chain)
        fasta = os.path.join(args.fasta_dir, f"{name}_seq_0.fasta")
        with open(fasta, "w") as fh:
            fh.write(f">receptor\n{rec}\n>effector\n{eff}\n")

        print(f"  {name}: {entry['n_contact_pairs']} contacts, "
              f"{len(entry['per_design_design_residues'])} de novo residues, "
              f"frac_in_design={entry['frac_contacts_in_design']}, "
              f"{'PASS' if entry['passes_filter'] else 'FAIL'}")

    with open(args.out_metrics, "w") as fh:
        json.dump({"designs": entries}, fh, indent=2)
    with open(args.out_summary, "w") as fh:
        json.dump({
            "n_total": len(entries),
            "n_passing": len(passing),
            "n_filtered": len(filtered),
            "min_design_region_contact_frac":
                args.min_design_region_contact_frac,
            "filtered_designs": filtered,
        }, fh, indent=2)
    with open(args.passing_list, "w") as fh:
        fh.write("\n".join(passing) + ("\n" if passing else ""))

    print(f"  {len(passing)}/{len(entries)} designs pass")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
