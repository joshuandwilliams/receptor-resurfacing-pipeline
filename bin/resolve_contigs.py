"""
resolve_contigs.py
------------------
Expand a contig's bare chain letters into explicit residue ranges, read off
the input structure.

ENGINE-NEUTRAL, DESPITE WHERE IT CAME FROM. This was bin/rfdiffusion_contigs.py
and it does no RFdiffusion-specific work: it calls contig_utils.resolve_contigs
against a PDB. The RFD4-Proteina swap deleted it as part of that module's
scripts, which broke RESOLVE_CONTIGS in modules/preprocessing.nf, a stage the
swap keeps.

WHY RESOLUTION IS STILL NEEDED. bin/rfd4_prep.py expands a bare chain itself,
from the extents it measures on the CIF it writes, so RFD4_PREP does not need
this. bin/derive_input_design_region.py does: given the bare form, its
_parse_contigs returns ('C', 0, 0, False) for chain C, a zero-length range,
where the resolved form gives ('C', 32, 113, False). It would otherwise derive
the input control's true interface against residues that are not there.
"""


import argparse

from contig_utils import resolve_contigs


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--contigs", required=True, help="Raw contig string")
    parser.add_argument("--pdb", required=True, help="Input PDB file")
    parser.add_argument("--output", default="processed_contigs.txt",
                        help="Output file (default: processed_contigs.txt)")
    return parser.parse_args()


def main():
    args = parse_args()
    processed = resolve_contigs(args.contigs, args.pdb)

    print(f"Raw contigs:       {args.contigs}")
    print(f"Processed contigs: {processed}")

    with open(args.output, "w") as f:
        f.write(processed)


if __name__ == "__main__":
    main()
