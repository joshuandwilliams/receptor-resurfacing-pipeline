# RFD4-Proteina module test

Runs `RFD4_PREP → RFD4_GENERATE → RFD4_FILTER` in isolation against the
complex and contig the deleted `tests/rfdiffusion/` harness used, so the two
engines can be compared design for design against the same input.

```bash
sbatch tests/rfd4/run_test_rfd4.slurm.sh
```

## What it covers

`RFD4_PREP` converts the input complex to CIF and writes the condition
spec. RFD4 refuses a PDB outright, in
`condition_spec._validate_structure_file_suffix`, so this is mandatory
rather than a convenience.

`RFD4_GENERATE` co-designs four backbones with their sequences. One attempt
yields one backbone and one sequence together, so `num_designs` maps to
`rfd4-generate`'s `num_replicates`. Four rather than one, so the per-design
output layout is exercised rather than a single-file special case.

The contig is written in this repository's RFdiffusion form and translated
by `bin/rfd4_spec.py`:

```
A1-32/10-20/A46-72/6-6 C   ->   A1-32, 10-20, A46-72, 6, /0, C32-113
```

That translation, and the conditions beside it, were checked against
RFD4-Proteina v0.0.3's own `load_condition_spec_inputs`, `apply_contig` and
`_apply_conditions` on this very fixture, with no GPU. C_SEQ held 2218 of
2218 kept atoms and C_CRD held every kept atom carrying coordinates.

## The fixture

`data/pikp1_avrpikf_complex.pdb` is the complex the RFDiffusion harness
used, carried over when that harness was deleted so the two engines can be
compared on the same structure.

Chain A is 78 residues, 1..78. Chain C is **82 polymer residues numbered
32..113, with no internal gaps**. A structure reader that folds the 28 HOH
records into chain C reports 110 residues spanning 32..228 instead, which is
waters rather than disorder, and a contig written from that extent would
name residues that are not polymer. `atomworks.io.parser.parse` excludes
waters, and `rfd4_prep.extents_from_arrays` filters them again because it
cannot see which loader produced its input.

## Paths

`projectDir` is this directory, not the repository root, so
`nextflow.config`'s `"${projectDir}/containers/..."` resolves here. The
`bin` and `containers` symlinks beside `test_rfd4.nf` are what make that
work, the same arrangement every other `tests/<module>/` harness uses.

## Walking the DAG without a cluster

`-stub-run` exercises the wiring and the stub blocks with no container and
no GPU. `nextflow.config` asks for the GPU queue and 64 GB, which a laptop
refuses, so the resource asks need overriding too:

```bash
nextflow run tests/rfd4/test_rfd4.nf \
    -c nextflow.config -c <override>.config -stub-run
```

where the override sets `process.executor = 'local'` and small `cpus` and
`memory` for `RFD4_PREP` and `RFD4_GENERATE`. A plain `-process.memory`
will not do it: the `withName:` selectors in `nextflow.config` are more
specific and win.
