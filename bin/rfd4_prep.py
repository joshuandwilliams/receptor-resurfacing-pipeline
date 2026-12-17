#!/usr/bin/env python
"""
rfd4_prep.py
------------
Turn this pipeline's input complex and contig into the two files
``rfd4-generate`` consumes: a CIF of the structure, and a condition spec
naming the contig and the conditions that hold it.

WHY A CONVERSION STEP EXISTS AT ALL
-----------------------------------
RFdiffusion took ``inference.input_pdb`` directly.  RFD4 refuses a PDB, in
``condition_spec._validate_structure_file_suffix``:

    condition_spec inputs must be CIF or BinaryCIF (plain, gzip, or
    Zstandard), got {path}. PDB files don't reliably encode the
    bonds/formal charges the model consumes directly -- convert with
    atomworks.io.parser.parse + to_cif_file, and manually audit the
    resulting bonds/charges before using it.

So the conversion is mandatory and the method is prescribed.  This module
uses exactly that route rather than a general structure library, so the
bonds and formal charges RFD4 reads are the ones its own loader would have
built.

WHY THE EXTENTS ARE MEASURED AFTER THE ROUND TRIP, NOT BEFORE
-------------------------------------------------------------
``bin/rfd4_spec.py`` needs each chain's residue extent to write a carried
chain into the contig, because RFD4 has no bare-chain token.  Those numbers
have to be the ones RFD4 will see.  Measuring them on the input PDB and
writing the CIF separately would let the two drift, and the failure is
quiet: a contig naming a range that shifted by one still parses, still
runs, and holds the wrong residues.

So this module writes the CIF first, reads it back, measures the extents on
what it read, and builds the contig from those.  :func:`check_round_trip`
then asserts the two agree and aborts if they do not.

WATERS
------
A crystal structure's waters sit in the same chain as the polymer, and an
extent measured over them is wrong.  On this repo's own fixture, chain C
holds 82 polymer residues numbered 32..113 plus 28 HOH records numbered
above them, so a reader that keeps them reports the chain as spanning
32..228, and a contig written from that would name residues that are not
polymer.

``atomworks.io.parser.parse`` already excludes waters -- measured on that
fixture, the parsed array holds 0 HOH atoms -- so nothing here has to drop
them.  :func:`extents_from_arrays` filters them anyway, because it is a
pure function that takes sequences from wherever a caller got them and
cannot see which loader produced them.  That guard is the reason the number
above is 82 and not 110; it is not currently reached by the CLI path.

JSON RATHER THAN YAML
---------------------
RFD4 accepts either.  JSON needs no dependency beyond the standard library,
and its object keys are always strings, which is handled: RFD4's
``_coerce_bool`` accepts real booleans and the exact strings ``"true"`` and
``"false"``, and rejects everything else rather than guessing.  Its own
docstring says it is written that way because "JSON object keys are always
strings, and quoting a YAML key does the same thing".
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path
from typing import Dict, Mapping, Optional, Sequence, Tuple

# Import-time cost matters here: this module is imported by its tests on a
# runner that installs only the `test` extra, where atomworks is absent.
# Everything that needs atomworks is imported inside the function that uses
# it, so the pure parts stay testable.
from contig_spec import ContigSpec
from rfd4_spec import Rfd4SpecError, rfd4_spec

__all__ = [
    "Rfd4PrepError",
    "extents_from_arrays",
    "check_round_trip",
    "build_spec",
    "main",
]

# Residue names dropped before anything is measured.  Waters only: a ligand
# or an ion a contig deliberately keeps must survive, and the contig is the
# place that decides.
WATER_RESIDUES = frozenset({"HOH", "DOD", "WAT"})


class Rfd4PrepError(ValueError):
    """Input that cannot be prepared, raised rather than worked around."""


# ═════════════════════════════════════════════════════════════════════════
# Pure core
# ═════════════════════════════════════════════════════════════════════════


def extents_from_arrays(
    chain_id: Sequence[str],
    res_id: Sequence[int],
    res_name: Optional[Sequence[str]] = None,
    drop_waters: bool = True,
) -> Dict[str, Tuple[int, int]]:
    """Per-chain ``(first, last)`` residue numbers.

    Takes plain sequences rather than an atom array so it can be exercised
    without atomworks installed.

    Raises:
        Rfd4PrepError: nothing survives the water drop.
    """
    if len(chain_id) != len(res_id):
        raise Rfd4PrepError(
            f"chain_id and res_id differ in length "
            f"({len(chain_id)} vs {len(res_id)})"
        )
    if res_name is not None and len(res_name) != len(chain_id):
        raise Rfd4PrepError(
            f"res_name has length {len(res_name)}, expected {len(chain_id)}"
        )

    out: Dict[str, Tuple[int, int]] = {}
    for i, chain in enumerate(chain_id):
        if (
            drop_waters
            and res_name is not None
            and str(res_name[i]).strip().upper() in WATER_RESIDUES
        ):
            continue
        num = int(res_id[i])
        key = str(chain)
        lo, hi = out.get(key, (num, num))
        out[key] = (min(lo, num), max(hi, num))

    if not out:
        raise Rfd4PrepError(
            "the input structure holds no polymer residues once waters are "
            "dropped, so there is nothing to design against"
        )
    return out


def check_round_trip(
    before: Mapping[str, Tuple[int, int]],
    after: Mapping[str, Tuple[int, int]],
) -> None:
    """Abort unless the written CIF numbers residues as the input did.

    The contig is built from ``after``.  If the conversion moved a residue
    number, a contig naming the old one still parses and still runs, and
    holds the wrong residues, so this is the one place that can catch it.
    """
    if dict(before) == dict(after):
        return
    lines = []
    for chain in sorted(set(before) | set(after)):
        b, a = before.get(chain), after.get(chain)
        if b != a:
            lines.append(f"  chain {chain}: input {b}, written CIF {a}")
    raise Rfd4PrepError(
        "converting the input to CIF changed the residue numbering, so a "
        "contig written against the input would hold the wrong residues:\n"
        + "\n".join(lines)
    )


def build_spec(
    contigs: str,
    extents: Mapping[str, Tuple[int, int]],
    cif_path: str,
    design_chain: Optional[str] = None,
    hotspot: Optional[str] = None,
    name: str = "design",
) -> Dict[str, dict]:
    """The condition spec, with every chain in the contig checked present."""
    spec = ContigSpec.from_string(contigs)
    missing = [c for c in spec.chain_ids if c not in extents]
    if missing:
        raise Rfd4PrepError(
            f"contig names chain(s) {missing} that the input structure does "
            f"not hold (it has {sorted(extents)}).  Check the contig against "
            f"the input rather than letting RFD4 reject it after the job has "
            f"started."
        )
    hotspots = [h.strip() for h in (hotspot or "").split(",") if h.strip()]
    return rfd4_spec(
        spec,
        extents,
        input_path=cif_path,
        design_chain=design_chain,
        hotspots=hotspots,
        name=name,
    )


# ═════════════════════════════════════════════════════════════════════════
# Structure handling (atomworks)
# ═════════════════════════════════════════════════════════════════════════


def _load(path: Path):  # pragma: no cover - atomworks lives only in the RFD4 container; the logic tier installs the `test` extra, which has no structure library
    """Parse a structure the way RFD4's own loader would.

    ``parse`` hands back an assembly dict whose arrays carry a model
    dimension; this returns the single model as a flat atom array.
    """
    from atomworks.io.parser import parse  # noqa: PLC0415

    result = parse(str(path))
    arr = result
    if isinstance(result, dict):
        if "atom_array" in result:
            arr = result["atom_array"]
        elif "asym_unit" in result:
            arr = result["asym_unit"]
        elif "assemblies" in result:
            arr = next(iter(result["assemblies"].values()))
        else:
            raise Rfd4PrepError(
                f"atomworks returned no structure for {path} "
                f"(keys: {sorted(result)})"
            )
    if isinstance(arr, (list, tuple)):
        arr = arr[0]
    if getattr(arr, "coord", None) is not None and arr.coord.ndim == 3:
        arr = arr[0]
    return arr


def _write_cif(arr, path: Path) -> None:  # pragma: no cover - as _load
    from atomworks.io.utils.io_utils import to_cif_file  # noqa: PLC0415

    to_cif_file(arr, str(path))


def _extents(arr) -> Dict[str, Tuple[int, int]]:  # pragma: no cover - as _load; the pure core it delegates to is covered directly
    return extents_from_arrays(
        [str(c) for c in arr.chain_id],
        [int(r) for r in arr.res_id],
        [str(n) for n in arr.res_name],
    )


# ═════════════════════════════════════════════════════════════════════════
# CLI
# ═════════════════════════════════════════════════════════════════════════


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="Prepare an RFD4-Proteina CIF and condition spec."
    )
    ap.add_argument("--input-pdb", required=True,
                    help="input complex, PDB or CIF")
    ap.add_argument("--contigs", required=True,
                    help="contig in this repo's RFdiffusion form")
    ap.add_argument("--out-cif", required=True,
                    help="where to write the converted structure")
    ap.add_argument("--out-spec", required=True,
                    help="where to write the condition spec (JSON)")
    ap.add_argument("--hotspot", default="",
                    help="comma-separated hotspots, e.g. 'C45,C60'. "
                         "Empty means no C_HOT arm, which is what every "
                         "campaign in this repo has used.")
    ap.add_argument("--design-chain", default=None,
                    help="chain to place first; defaults to the chain "
                         "carrying de novo segments")
    ap.add_argument("--name", default="design",
                    help="example name inside the condition spec")
    args = ap.parse_args(argv)

    in_path = Path(args.input_pdb)
    out_cif = Path(args.out_cif)
    out_spec = Path(args.out_spec)

    if not in_path.is_file():
        print(f"ERROR: no such input: {in_path}", file=sys.stderr)
        return 2

    try:
        arr = _load(in_path)
        before = _extents(arr)

        out_cif.parent.mkdir(parents=True, exist_ok=True)
        _write_cif(arr, out_cif)

        # Measure on what was written, not on what was loaded.  The contig
        # is built from these, so they must be RFD4's view of the file.
        after = _extents(_load(out_cif))
        check_round_trip(before, after)

        spec = build_spec(
            contigs=args.contigs,
            extents=after,
            cif_path=out_cif.name,
            design_chain=args.design_chain,
            hotspot=args.hotspot,
            name=args.name,
        )
    except (Rfd4PrepError, Rfd4SpecError, ValueError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    out_spec.parent.mkdir(parents=True, exist_ok=True)
    out_spec.write_text(json.dumps(spec, indent=2, sort_keys=False) + "\n")

    body = spec[args.name]
    print(f"  chains: "
          + ", ".join(f"{c} {lo}-{hi}" for c, (lo, hi) in sorted(after.items())))
    print(f"  contig: {body['contig']}")
    print(f"  conditions: {', '.join(sorted(body['conditions']))}")
    print(f"  wrote {out_cif} and {out_spec}")
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
