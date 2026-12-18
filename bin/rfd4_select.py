#!/usr/bin/env python
"""
rfd4_select.py
--------------
Filter the designed sequences and keep the best N, before the expensive
GPU half of the pipeline runs on them.

Replaces ``mpnn_sequence_qc.py`` and ``mpnn_select_top.py``, which were
written around ProteinMPNN's score columns and a metadata CSV that
``SEQUENCE_CORRECTION`` built. RFD4-Proteina writes the whole complex
sequence into each generated CIF, so the FASTAs ``rfd4_filter.py`` extracts
are the only sequence input needed here, and the ranking column comes
straight from RFD4's own metrics CSV.

RANKING IS REVERSED FROM THE OLD ONE
------------------------------------
``mpnn_select_top.py`` sorted ascending, because a ProteinMPNN score is a
negative log-likelihood and lower is better. This ranks on
``contact_molecular_surface.contact_ms``, the interface packing area in
square angstroms, where **higher is better**. Sorting it the old way would
have selected the worst designs while looking like it worked, so the
direction is stated here and asserted in the tests.

WHAT IS CHECKED, AND WHAT IS NOT
--------------------------------
Carried over from ``mpnn_sequence_qc.py``:

  - poly-X runs longer than ``--max-poly-x``
  - a single amino acid above ``--max-single-aa-frac`` of the sequence
  - non-standard amino acids
  - duplicate receptor sequences, keeping the first

Dropped: percent identity to the native receptor. Under RFD4 the retained
scaffold is held at its input sequence by the ``C_SEQ`` conditioning
``rfd4_spec.py`` writes, so identity to native is set by how much of the
chain the contig keeps rather than by anything sequence design did. The
first real run measured ``sequence_adherence`` 1.0 with 0 violations on
both designs, which is that conditioning holding exactly. A bound on
identity would therefore be a bound on the contig, and the contig is
already explicit.
"""

from __future__ import annotations

import argparse
import csv
import os
import re
import shutil
import sys
from typing import Dict, List, Optional, Sequence, Tuple

__all__ = [
    "Rfd4SelectError",
    "STANDARD_AA",
    "CONTACT_MS_COLUMN",
    "longest_run",
    "qc_failures",
    "read_contact_ms",
    "rank",
    "main",
]

STANDARD_AA = set("ACDEFGHIKLMNPQRSTVWY")

# RFD4 prefixes every metric column with its config key, so the full name
# of contact_molecular_surface's contact_ms output is this.
CONTACT_MS_COLUMN = "contact_molecular_surface.contact_ms"

SEQ_NAME = re.compile(r"^(design_\d+)_seq_(\d+)$")


class Rfd4SelectError(ValueError):
    """Input that cannot be selected from, raised rather than worked around."""


# ═════════════════════════════════════════════════════════════════════════
# Quality checks
# ═════════════════════════════════════════════════════════════════════════


def longest_run(seq: str) -> Tuple[int, str]:
    """The longest homopolymer run, as ``(length, residue)``.

    An empty sequence yields ``(0, "")`` rather than raising, because a
    chain with no residues is a different failure and is reported as one.
    """
    best_n, best_c, n, prev = 0, "", 0, None
    for c in seq:
        n = n + 1 if c == prev else 1
        prev = c
        if n > best_n:
            best_n, best_c = n, c
    return best_n, best_c


def qc_failures(
    seq: str,
    max_poly_x: int,
    max_single_aa_frac: float,
) -> List[str]:
    """Every reason this sequence fails, rather than only the first.

    Returning all of them means one run of the stage tells you whether a
    cohort has one problem or several, which deciding on the first failure
    alone would hide.
    """
    out: List[str] = []
    if not seq:
        out.append("empty sequence")
        return out

    bad = sorted(set(seq) - STANDARD_AA)
    if bad:
        out.append(f"non-standard residue(s): {','.join(bad)}")

    run_n, run_c = longest_run(seq)
    if run_n > max_poly_x:
        out.append(f"poly-{run_c} run of {run_n} > {max_poly_x}")

    for aa in sorted(set(seq)):
        frac = seq.count(aa) / len(seq)
        if frac > max_single_aa_frac:
            out.append(f"{aa} is {frac:.0%} of the sequence > "
                       f"{max_single_aa_frac:.0%}")
    return out


# ═════════════════════════════════════════════════════════════════════════
# Reading
# ═════════════════════════════════════════════════════════════════════════


def read_fasta(path) -> Dict[str, str]:
    """A two-record FASTA as ``{header: sequence}``."""
    out: Dict[str, str] = {}
    name = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].strip()
                out[name] = ""
            elif name is not None:
                out[name] += line
    return out


def read_contact_ms(path) -> Dict[str, float]:
    """``{design_stem: contact_ms}`` from RFD4's per-example metrics.

    Keyed on ``example_id``, which is the design stem, because rfd4-generate
    names each example after the condition spec key plus its replicate
    index. A design whose row carries no usable value is left out rather
    than defaulted, so :func:`rank` can say which designs it could not rank
    instead of silently ordering them worst.
    """
    out: Dict[str, float] = {}
    if not path or not os.path.isfile(path):
        return out
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            stem = (row.get("example_id") or "").strip()
            raw = (row.get(CONTACT_MS_COLUMN) or "").strip()
            if not stem or not raw:
                continue
            try:
                out[stem] = float(raw)
            except ValueError:
                continue
    return out


# ═════════════════════════════════════════════════════════════════════════
# Ranking
# ═════════════════════════════════════════════════════════════════════════


def rank(
    names: Sequence[str],
    contact_ms: Dict[str, float],
) -> List[Tuple[str, Optional[float]]]:
    """Sequences best first, by their design's interface packing area.

    HIGHER IS BETTER, which is the opposite of the ProteinMPNN score this
    replaces. Sequences whose design has no value sort last, keeping their
    input order, so an unrankable design is kept and visible rather than
    dropped or promoted.
    """
    scored, unscored = [], []
    for n in names:
        m = SEQ_NAME.match(n)
        stem = m.group(1) if m else n
        if stem in contact_ms:
            scored.append((n, contact_ms[stem]))
        else:
            unscored.append((n, None))
    scored.sort(key=lambda t: (-t[1], t[0]))
    return scored + unscored


# ═════════════════════════════════════════════════════════════════════════
# CLI
# ═════════════════════════════════════════════════════════════════════════


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(
        description="QC the designed sequences and keep the best N."
    )
    ap.add_argument("--fasta-dir", required=True)
    ap.add_argument("--metrics-csv", default=None,
                    help="RFD4 per_example_metrics.csv, for contact_ms")
    ap.add_argument("--out-dir", required=True,
                    help="where the surviving FASTAs are written")
    ap.add_argument("--out-report", default="selection_report.txt")
    ap.add_argument("--out-metadata", default="sequence_metadata.csv")
    ap.add_argument("--max-poly-x", type=int, default=5)
    ap.add_argument("--max-single-aa-frac", type=float, default=0.30)
    ap.add_argument("--top-n", type=int, default=0,
                    help="keep this many after QC; 0 keeps all")
    ap.add_argument("--keep-duplicates", action="store_true",
                    help="skip duplicate receptor-sequence removal")
    args = ap.parse_args(argv)

    if args.top_n < 0:
        print(f"ERROR: --top-n must be 0 or greater, got {args.top_n}",
              file=sys.stderr)
        return 2
    if not os.path.isdir(args.fasta_dir):
        print(f"ERROR: no such directory: {args.fasta_dir}", file=sys.stderr)
        return 2

    fastas = sorted(f for f in os.listdir(args.fasta_dir)
                    if f.endswith(".fasta"))
    if not fastas:
        print(f"ERROR: no .fasta files in {args.fasta_dir}", file=sys.stderr)
        return 1

    contact_ms = read_contact_ms(args.metrics_csv)

    passed: List[str] = []
    rows: List[dict] = []
    failures: List[Tuple[str, str]] = []
    seen: Dict[str, str] = {}

    for fname in fastas:
        name = fname[: -len(".fasta")]
        recs = read_fasta(os.path.join(args.fasta_dir, fname))
        receptor = recs.get("receptor", "")
        reasons = qc_failures(receptor, args.max_poly_x,
                              args.max_single_aa_frac)

        if not reasons and not args.keep_duplicates and receptor in seen:
            reasons.append(f"duplicate of {seen[receptor]}")
        if not reasons:
            seen.setdefault(receptor, name)
            passed.append(name)

        m = SEQ_NAME.match(name)
        stem = m.group(1) if m else name
        rows.append({
            "sequence": name,
            "design": stem,
            "seq": m.group(2) if m else "",
            "receptor_length": len(receptor),
            "contact_ms": contact_ms.get(stem, ""),
            "qc_passed": 0 if reasons else 1,
            "qc_failures": "; ".join(reasons),
        })
        for r in reasons:
            failures.append((name, r))

    ordered = [n for n, _ in rank(passed, contact_ms)]
    selected = ordered[: args.top_n] if args.top_n > 0 else ordered

    os.makedirs(args.out_dir, exist_ok=True)
    for name in selected:
        shutil.copy(os.path.join(args.fasta_dir, f"{name}.fasta"),
                    os.path.join(args.out_dir, f"{name}.fasta"))

    chosen = set(selected)
    for row in rows:
        row["selected"] = 1 if row["sequence"] in chosen else 0
    with open(args.out_metadata, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

    with open(args.out_report, "w") as fh:
        fh.write(f"sequences in:   {len(fastas)}\n")
        fh.write(f"passed QC:      {len(passed)}\n")
        fh.write(f"selected:       {len(selected)}"
                 f"{f' (top {args.top_n})' if args.top_n else ' (all)'}\n")
        fh.write("ranked on:      "
                 f"{CONTACT_MS_COLUMN}, higher is better\n\n")
        if failures:
            fh.write("QC failures\n")
            for n, r in failures:
                fh.write(f"  {n}: {r}\n")
            fh.write("\n")
        fh.write("Selected, best first\n")
        for n in selected:
            m = SEQ_NAME.match(n)
            stem = m.group(1) if m else n
            v = contact_ms.get(stem)
            fh.write(f"  {n}  contact_ms={v if v is not None else 'n/a'}\n")

    print(f"  {len(passed)}/{len(fastas)} passed QC, "
          f"{len(selected)} selected")
    if not selected:
        print("  WARNING: nothing selected; the steering stage will have "
              "no input", file=sys.stderr)
    return 0


if __name__ == "__main__":  # pragma: no cover
    raise SystemExit(main())
