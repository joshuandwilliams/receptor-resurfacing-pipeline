#!/usr/bin/env python3
"""
extract_survivor_manifest.py
----------------------------
P0-31 · Given the P0-29 extended CSV and the set of per-sequence
workdirs, emit a one-row-per-survivor manifest that NextFlow can
splitCsv over to fan out the three orthogonal streams.

"Survivor" here is any row with:
  - a non-empty rep_canonical_pdb
  - a workdir under the runs/ glob containing plan.json

For each survivor, the manifest provides:
  seq_name, canonical_pdb_abs, ground_truth_abs,
  effector_template_cif_abs, receptor_seq, effector_seq

Sequences are extracted from chain A and chain B of the canonical_pdb
itself — the final designed construct, same one Boltz predicted on.
This guarantees AF3 sees exactly the sequence that will go to wet-lab.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path
from typing import Dict, List, Optional

# The local _AA3TO1 dict is gone. _extract_chain_seq below delegates to
# structure_metrics.get_chain_sequence, which reads THREE_TO_ONE from
# contig_utils.py, so there is one three-to-one mapping in the repository.

# nf-core-style sentinel (see bin/NO_FILE). --effector-template defaults off
# in the negative-steering engine as of 2026-11-29, so plan.json's
# effector_template_cif is unset for every sequence unless the flag was
# passed. That is expected, not a reason to drop the survivor from AF3,
# biophysical AND Rosetta scoring -- all three fan out from this one row.
# Stamping this sentinel's path keeps the row, and
# modules/negsteer_af3_nomsa.nf recognises the basename and skips
# templating chain B instead of trying to read it.
_NO_FILE_SENTINEL = Path(__file__).resolve().parent / "NO_FILE"


def _extract_chain_seq(pdb_path: Path, chain_id: str) -> Optional[str]:
    """Read Cα sequence for a chain from a PDB file.

    Thin wrapper around ``structure_metrics.get_chain_sequence``.
    Preserves the previous behaviour of
    returning ``None`` on read failure or on a missing chain (callers
    depend on the Optional return; the canonical helper raises on
    missing chain).
    """
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from structure_metrics import get_chain_sequence  # noqa: E402
    try:
        seq = get_chain_sequence(pdb_path, chain_id)
    except (OSError, ValueError):
        return None
    return seq or None


def _find_workdir(seq_name: str, workdirs_glob: str) -> Optional[Path]:
    from glob import glob
    for wd in glob(workdirs_glob):
        if Path(wd).name == seq_name:
            return Path(wd)
    return None


def _resolve_plan_json(workdir: Path) -> Optional[Path]:
    for candidate in [
        workdir / "plan.json",
        workdir / "cycle_0" / "plan.json",
    ]:
        if candidate.is_file():
            return candidate
    return None


def _remap_canonical_pdb(
    original: str, seq_name: str, workdir: Path
) -> Optional[Path]:
    """Re-derive a canonical_pdb path against the local workdir.

    The cohort CSV stamps absolute paths into rep_canonical_pdb at
    aggregation time.  When the test fixture is generated on one
    machine (e.g. Mac at /Users/...) and consumed on another (HPC at
    /hpc-home/...), those paths don't resolve.  This helper looks for
    a ``/runs/<seq_name>/`` segment in the original path and joins
    the tail onto the discovered ``workdir``.

    Returns the remapped Path if the file exists locally, else None.
    """
    if not original:
        return None
    marker = f"/runs/{seq_name}/"
    idx = original.find(marker)
    if idx == -1:
        return None
    tail = original[idx + len(marker):]
    remapped = workdir / tail
    return remapped if remapped.is_file() else None


def _runtime_repo_root() -> Path:
    """Repo root deduced from this script's location.

    extract_survivor_manifest.py lives at ``<repo>/bin/<this file>``,
    so ``parent.parent`` is the repo.  Used to remap stale absolute
    paths embedded in plan.json (ground_truth, effector_template_cif)
    when the fixture was generated on a different host.
    """
    return Path(__file__).resolve().parent.parent


def _remap_repo_path(original: str) -> Optional[Path]:
    """Remap a stale absolute path against the runtime repo root.

    Strategy: find the first ``/tests/`` (or ``/bin/``, ``/scripts/``,
    ``/modules/``) segment in the original path — those are the
    canonical top-level repo directories — and rejoin from there
    against ``_runtime_repo_root()``.

    Returns the remapped Path if the file exists locally, else None.
    """
    if not original:
        return None
    repo_root = _runtime_repo_root()
    for marker in ("/tests/", "/bin/", "/scripts/", "/modules/"):
        idx = original.find(marker)
        if idx == -1:
            continue
        # Keep the marker (minus its leading slash) as part of the tail.
        tail = original[idx + 1:]
        candidate = repo_root / tail
        if candidate.is_file():
            return candidate
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-csv", required=True, type=Path,
                    help="cross_sequence_summary_with_interface_metrics.csv")
    ap.add_argument("--workdirs-glob", required=True, type=str,
                    help="Glob for per-sequence workdirs containing plan.json")
    ap.add_argument("--receptor-chain", default="A")
    ap.add_argument("--effector-chain", default="B")
    ap.add_argument("--output-manifest", required=True, type=Path)
    ap.add_argument(
        "--tier-filter", choices=("all", "abc"), default="all",
        help="Which cross_tier values to include in the orthogonal "
             "cascade.  'all' (default): every steered row gets "
             "AF3/biophys/Rosetta, including tier-none failed designs "
             "— useful diagnostic for understanding why designs failed.  "
             "'abc': restrict to cross_tier in (A, B, C); skips "
             "tier-none rows and reduces GPU/CPU cost when only "
             "survivors are of interest.",
    )
    args = ap.parse_args()

    with open(args.input_csv, newline="") as f:
        reader = csv.DictReader(f)
        rows = list(reader)

    out_rows: List[Dict[str, str]] = []
    skipped: Dict[str, int] = {}
    # Counted but never a reason to drop a row -- see effector_template_cif
    # handling below. Printed separately so it is not mistaken for the
    # skip histogram, which the empty-manifest guard reads.
    informational: Dict[str, int] = {}

    for row in rows:
        seq_name = row.get("mpnn_sequence", "")
        if not seq_name:
            skipped["no_mpnn_sequence"] = skipped.get("no_mpnn_sequence", 0) + 1
            continue

        # Tier filter — controlled by --tier-filter (params.orthogonal_tier_filter).
        # Default 'all' lets every row through (including tier-none failed
        # designs).  'abc' restricts to cross_tier in {A, B, C}.
        if args.tier_filter == "abc":
            tier = (row.get("cross_tier") or "").strip()
            if tier not in ("A", "B", "C"):
                skipped["tier_excluded"] = skipped.get("tier_excluded", 0) + 1
                continue

        # Resolve workdir BEFORE checking canonical_pdb so we can use
        # it to remap stale absolute paths embedded in the CSV.
        workdir = _find_workdir(seq_name, args.workdirs_glob)
        if workdir is None:
            skipped["workdir_missing"] = skipped.get("workdir_missing", 0) + 1
            continue

        canonical_pdb = row.get("rep_canonical_pdb", "")
        if not canonical_pdb:
            skipped["canonical_pdb_missing"] = skipped.get("canonical_pdb_missing", 0) + 1
            continue
        if not Path(canonical_pdb).is_file():
            # Stamped path doesn't resolve (typically: CSV produced on
            # one host, consumed on another).  Try remapping against
            # the local workdir.
            remapped = _remap_canonical_pdb(canonical_pdb, seq_name, workdir)
            if remapped is None:
                skipped["canonical_pdb_missing"] = skipped.get("canonical_pdb_missing", 0) + 1
                continue
            canonical_pdb = str(remapped)

        plan_json = _resolve_plan_json(workdir)
        if plan_json is None:
            skipped["plan_json_missing"] = skipped.get("plan_json_missing", 0) + 1
            continue

        try:
            with open(plan_json) as f:
                plan = json.load(f)
        except (json.JSONDecodeError, OSError):
            skipped["plan_json_unreadable"] = skipped.get("plan_json_unreadable", 0) + 1
            continue

        ground_truth = plan.get("ground_truth")
        if not ground_truth:
            skipped["ground_truth_missing"] = skipped.get("ground_truth_missing", 0) + 1
            continue
        if not Path(ground_truth).is_file():
            remapped = _remap_repo_path(ground_truth)
            if remapped is None:
                skipped["ground_truth_missing"] = skipped.get("ground_truth_missing", 0) + 1
                continue
            ground_truth = str(remapped)

        effector_template = plan.get("effector_template_cif")
        if not effector_template:
            # Not an error: --effector-template is off by default, so this
            # is the expected shape of plan.json for every sequence unless
            # the flag was passed. Kept counted and separate from the
            # skip histogram below -- a row counted here still makes it
            # into the manifest, with the NO_FILE sentinel in its place.
            informational["effector_template_not_requested"] = (
                informational.get("effector_template_not_requested", 0) + 1
            )
            effector_template = str(_NO_FILE_SENTINEL)
        elif not Path(effector_template).is_file():
            # The plan named a template but it is not where plan.json says.
            # That is a real anomaly -- the engine wrote the path, so it
            # should be on disk -- not the expected absent-by-default case
            # above. Effector template lives inside the workdir under
            # cycle_0/; try the /runs/<seq>/ remap first, then a generic
            # repo remap as a fallback.
            remapped = _remap_canonical_pdb(effector_template, seq_name, workdir)
            if remapped is None:
                remapped = _remap_repo_path(effector_template)
            if remapped is None:
                skipped["effector_template_missing"] = skipped.get("effector_template_missing", 0) + 1
                continue
            effector_template = str(remapped)

        receptor_seq = _extract_chain_seq(Path(canonical_pdb), args.receptor_chain)
        effector_seq = _extract_chain_seq(Path(canonical_pdb), args.effector_chain)
        if not receptor_seq or not effector_seq:
            skipped["seq_extraction_failed"] = skipped.get("seq_extraction_failed", 0) + 1
            continue

        out_rows.append({
            "seq_name": seq_name,
            "canonical_pdb_abs":     str(Path(canonical_pdb).resolve()),
            "ground_truth_abs":      str(Path(ground_truth).resolve()),
            "effector_template_cif_abs": str(Path(effector_template).resolve()),
            "receptor_seq": receptor_seq,
            "effector_seq": effector_seq,
        })

    args.output_manifest.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output_manifest, "w", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=["seq_name", "canonical_pdb_abs", "ground_truth_abs",
                        "effector_template_cif_abs", "receptor_seq", "effector_seq"],
        )
        writer.writeheader()
        for r in out_rows:
            writer.writerow(r)

    print(f"Manifest: {len(out_rows)} survivors written to {args.output_manifest}")
    if informational:
        print("Noted (row still written):")
        for reason, n in sorted(informational.items()):
            print(f"  {reason}: {n}")
    if skipped:
        print("Skipped:")
        for reason, n in sorted(skipped.items()):
            print(f"  {reason}: {n}")

    # Empty-manifest guard.  Previously this script silently exited 0
    # when every survivor was skipped, leaving downstream AF3 / biophys
    # / rosetta / orthogonal stages to fan out over an empty channel
    # (Nextflow treats that as a successful no-op).  Surface it loudly
    # instead — the consuming workflow will fail and the operator will
    # see the skipped-reason histogram above.
    if rows and not out_rows:
        print(
            "ERROR: 0 survivors after processing "
            f"{len(rows)} cross_sequence_summary rows.  See 'Skipped:' "
            "histogram above.  Common causes: stale absolute paths in "
            "rep_canonical_pdb (host A → host B); workdir glob missing "
            "the survivor directories; ground_truth or effector_template "
            "paths point at locations not available at runtime.",
            file=sys.stderr,
        )
        return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
