#!/usr/bin/env python3
"""
mpnn_select_top.py
------------------
Select the top N ProteinMPNN sequences by score (lower = better).

Ranks on `design_region_score` when the input carries it, and falls back to
`mpnn_score` when it does not.  `mpnn_score` is ProteinMPNN's negative
log-likelihood over the WHOLE receptor, which for a 20-residue design region
against a 390-residue retained scaffold is dominated by the scaffold, and the
scaffold is identical across every sequence being ranked.
`mpnn_design_region_score.py` exists to fix that and writes
`design_region_score` into the metadata CSV this module reads.  Until
2026-11-28 the selection never looked at it.  That was defect 10 in
docs/known_defects.md.

Which column decided the order is written into selection_report.txt, because a
cohort ranked on one is not comparable with a cohort ranked on the other.

Outputs:
    top_fastas/           - FASTA files for the top N sequences
    top_metadata.csv      - Metadata for selected sequences
    selection_report.txt  - Human-readable selection summary
"""

import argparse
import csv
import os
import shutil
import sys

_BIN_DIR = os.path.dirname(os.path.abspath(__file__))
if _BIN_DIR not in sys.path:  # pragma: no cover - set already when pytest imports this
    sys.path.insert(0, _BIN_DIR)
from mpnn_sequence_qc import WORST_MPNN_SCORE, mpnn_score  # noqa: E402


def ranking_column(rows):
    """The column to rank on, and why.

    `design_region_score` when at least one row carries a usable value, else
    `mpnn_score`.  Requiring a usable value rather than just the column means a
    run whose scoring step wrote the column but failed to fill it falls back
    rather than ranking every sequence on the same sentinel.
    """
    if any(_score(r, "design_region_score") < WORST_MPNN_SCORE for r in rows):
        return "design_region_score"
    return "mpnn_score"


def _score(row, column):
    """`row[column]` as a float, worst-possible when it is not usable."""
    if column == "mpnn_score":
        return mpnn_score(row)
    raw = row.get(column)
    if raw is None:
        return WORST_MPNN_SCORE
    try:
        return float(raw)
    except (TypeError, ValueError):
        return WORST_MPNN_SCORE


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--qc-fastas-dir", required=True)
    parser.add_argument("--qc-metadata", required=True)
    parser.add_argument("--top-n", type=int, required=True)
    parser.add_argument("--output-dir", default=".")
    args = parser.parse_args()
    # A negative value is sliced as rows[:-n], which quietly selects
    # all-but-n sequences and reports "Selected top -1: 2".  Zero stays
    # legal, because a cohort selected down to nothing is a real request.
    if args.top_n < 0:
        parser.error(f"--top-n must be 0 or greater, got {args.top_n}")
    return args


def main():
    args = parse_args()
    top_fastas_dir = os.path.join(args.output_dir, "top_fastas")
    os.makedirs(top_fastas_dir, exist_ok=True)

    rows = []
    with open(args.qc_metadata) as f:
        reader = csv.DictReader(f)
        input_columns = list(reader.fieldnames or [])
        for row in reader:
            rows.append(row)

    column = ranking_column(rows)
    rows.sort(key=lambda r: _score(r, column))
    selected = rows[:args.top_n]

    for row in selected:
        name = f"design_{row['design']}_seq_{row['seq']}"
        src = os.path.join(args.qc_fastas_dir, f"{name}.fasta")
        if os.path.exists(src):
            shutil.copy(src, os.path.join(top_fastas_dir, f"{name}.fasta"))
        else:
            print(f"WARNING: {src} not found")

    meta_path = os.path.join(args.output_dir, "top_metadata.csv")
    # One schema whether or not anything was selected.  The empty branch used
    # to write a hardcoded "design,seq,mpnn_score", so a reader indexing
    # top_metadata.csv by column saw different columns on an empty cohort.
    # The three-column fallback survives only for an input with no header at
    # all, where there is no schema to carry through.
    if selected:
        header = list(selected[0].keys())
    elif input_columns:
        header = input_columns
    else:
        header = ["design", "seq", "mpnn_score"]
    with open(meta_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=header)
        writer.writeheader()
        writer.writerows(selected)

    with open(os.path.join(args.output_dir, "selection_report.txt"), "w") as f:
        f.write(f"MPNN Top-N Selection Report\n{'=' * 60}\n")
        f.write(f"Total QC-passed: {len(rows)}\nSelected top {args.top_n}: {len(selected)}\n")
        f.write(f"Ranked on: {column}\n")
        if selected:
            # Worst-possible rather than 0.0 for an unusable value.  0.0 is a
            # GOOD score on a negative log-likelihood, so it used to pull the
            # reported minimum down and claim a range the cohort never had.
            scores = [_score(r, column) for r in selected]
            f.write(f"Score range: {min(scores):.3f} - {max(scores):.3f}\n")
        f.write("\nSelected:\n")
        for i, row in enumerate(selected):
            f.write(f"  {i+1}. design_{row['design']}_seq_{row['seq']} "
                    f"({column}: {row.get(column, 'N/A')})\n")

    print(f"Selected {len(selected)} / {len(rows)} (top {args.top_n} by MPNN score)")


if __name__ == "__main__":
    main()
