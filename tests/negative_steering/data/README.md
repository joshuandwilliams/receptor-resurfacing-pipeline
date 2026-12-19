# tests/negative_steering/data/

Canonical inputs for `test_negative_steering.nf`. Eight MPNN sequences
span the observable per-MPNN-sequence outcome classes derived in
`resurfacing-experiments' notes/inventory/15_discovery_run_path_coverage.md` §Negative steering.
The fixture also holds the parent RFDiffusion design PDBs they
reference, the `RFDIFFUSION_FILTER` metrics blob, and the input complex
PDB used by the negative-controls path.

## This fixture and the check_test_run cohort are no longer the same set

Read this before using the harness to feed `tests/characterization`.

These eight FASTAs come from the RFdiffusion + ProteinMPNN discovery run of
2026-05-02. On this branch RFDIFFUSION_FILTER and ProteinMPNN are gone, and
`example_output_files/` was re-curated on 2026-12-19 from the RFD4-Proteina
reference run, whose cohort is `design_0_seq_0`, `design_6_seq_0`,
`design_7_seq_1`, `design_15_seq_0`, `design_22_seq_0`, `design_30_seq_1`,
`design_38_seq_1` and `design_42_seq_0` (see `SEQUENCE_COHORT` in
`tests/characterization/test_negsteer_per_sequence.py`). The two sets share
no sequence except `design_0_seq_0`, and that one by coincidence of the
replicate index rather than by being the same design.

So harness output no longer lines up with the reference set, and the
`check_test_run` tier is run against a full pipeline run instead, via
`RECEPTOR_STAGE_OUTPUT_ROOT`:

```bash
RECEPTOR_STAGE_OUTPUT_ROOT=<outdir of a finished run> \
    pytest tests/characterization -m check_test_run --no-cov
```

The harness itself still runs. `rfdiffusion_metrics.json` carries every key
`NEGSTEER_DERIVE_INDICES` reads -- `per_design_design_residues`,
`receptor_contact_residues`, `receptor_position_order` -- which is why it has
not been swapped for an `rfd4_metrics.json`. Diffed against the reference
run's blob, the two share 15 per-design keys, which include all three of
those. This one has seven more that only RFdiffusion produced
(`motif_rmsd`, `per_region_coords`, `per_region_lengths`,
`design_region_coords`, `design_region_com_displacement`,
`endpoint_distance_design`, `endpoint_distance_input`) and four top-level
keys the RFD4 blob has no equivalent for (`fixed_residues`,
`hotspot_residues`, `rfdiff_contact_cutoff`, `min_hotspot_frac`); the RFD4
blob adds `mapping_source`, set to `sa_src`: the per-atom contig label
`rfd4_filter.py` reads out of each generated CIF to decide which residues were
designed.
What the harness cannot do any more is produce the sequences the comparators
expect.

## Layout

```
data/
├── input_complex.pdb              <- receptor+effector complex (controls)
├── rfdiffusion_metrics.json       <- per-design metrics blob (all 64 designs)
├── design_pdbs/                   <- 8 parent design PDBs (deduped from 8 sequences)
│   ├── design_0.pdb
│   ├── design_3.pdb
│   ├── design_27.pdb
│   ├── design_28.pdb
│   ├── design_42.pdb
│   ├── design_44.pdb
│   ├── design_55.pdb
│   └── design_62.pdb
└── fastas/                        <- 8 MPNN-corrected combined FASTAs
    ├── design_0_seq_0.fasta
    ├── design_3_seq_1.fasta
    ├── design_27_seq_0.fasta
    ├── design_28_seq_1.fasta
    ├── design_42_seq_0.fasta
    ├── design_44_seq_1.fasta
    ├── design_55_seq_1.fasta
    └── design_62_seq_0.fasta
```

## Sequence → outcome class mapping

| Sequence | Class | Tier | Notes |
|---|---|---|---|
| `design_28_seq_1` | 1 — `cold_start_all_clean` | A | Top-ranked cohort representative. `cold_start_all_clean=true`, plan stage skipped steering. |
| `design_62_seq_0` | 2 — `steered_clean` (tiered) | A | Steering ran, every design `clean_steered` (no contamination on mutations), at least one design has `steered_ra_eff < 5.0` → tiered. Doubles as the orthogonal-metrics survivor. |
| `design_0_seq_0`  | 3a — `steered_clean` (tier-none) | none | Empty `passing_summary.csv`; cross_summary's tier-none-fallback path picks the representative. Exercises the structurally distinct empty-passing branch in `bin/cross_sequence_summary.py`. |
| `design_44_seq_1` | 4 — `pose_holds` 3/3 | A | Mixed within-sequence: representative `design_00` has `n_pose_holds=1, n_clean_steered=2` (n_pass=3=n_seeds). Other designs in the sequence are `pose_holds 2/1/0`. |
| `design_42_seq_0` | 4 — `pose_holds` 3/3 | A | Cleanest 3/3 example: representative `design_03` has `n_pose_holds=3, n_pose_collapses=0, n_clean_steered=0`. |
| `design_3_seq_1`  | 5 — `pose_holds` 2/3 | B | Representative `design_00` has `n_pose_holds=2, n_pose_collapses=1`. |
| `design_55_seq_1` | 6 — `pose_holds` 1/3 | C | Sole tier-C row in the cohort. Representative `design_02` has `n_pose_holds=1, n_pose_collapses=0, n_no_data=2`. The sequence's `aggregated_results.csv` carries all four verdict types — most heterogeneous fixture in the set. |
| `design_27_seq_0` | 7 — `pose_collapses` outcome | none | Representative is a clean 0/3 collapse: `n_pass=0` (3 seeds all classified pose_collapses). |

The test workflow itself generates two negative controls
(`input_control_polyA`, `input_control_scrambled`) from
`params.input_pdb` via `DERIVE_INPUT_INDICES` + `NEGSTEER_CONTROLS`.
They are *not* curated here. See `test_negative_steering.nf` lines
297–323.

## File-by-file

### `input_complex.pdb`

Receptor+effector complex PDB consumed by `DERIVE_INPUT_INDICES` when
`params.run_negative_controls = true` (default). Identical to
`tests/rfdiffusion/data/af3_pikp1_native_avrpikf_complex.pdb`.

### `rfdiffusion_metrics.json`

The full `RFDIFFUSION_FILTER` metrics blob (all 64 designs from the
discovery run). `NEGSTEER_DERIVE_INDICES` reads it via
`derive_design_region.py` and `derive_true_interface.py` to compute
the per-design region and true interface index files.

The blob contains entries for designs not present in `design_pdbs/`.
Those entries are unused by the test, because the index derivation runs
per-PDB. We keep the blob unfiltered so the file is byte-identical to
the discovery-run output.

### `design_pdbs/design_<N>.pdb`

Parent RFDiffusion design PDBs (chain A = Cα-only designed receptor
backbone, chain B = native effector). The filename pattern is
`design_<N>.pdb`. The basename keys the `combine(by: 0)` join between
FASTAs and PDBs in the workflow (`test_negative_steering.nf:236–242`).

Source: `tests/full_test_run/results/rfdiffusion/passing/`.

### `fastas/design_<N>_seq_<M>.fasta`

Combined receptor+effector FASTAs in the `>receptor` / `>effector`
shape that the engine's `negsteer run` command expects. The orchestrator
splits each combined FASTA into separate receptor/effector files at
runtime (lines 168–198 of `modules/negative_steering.nf`).

Filename **must** match `/^design_\d+_seq_\d+\.fasta$/`. The
workflow's regex extracts the `design_<N>` stem from the filename to
join against `design_pdbs/`.

Source: `tests/full_test_run/results/sequences/top_fastas/`.

## Path coverage

See `resurfacing-experiments' notes/inventory/15_discovery_run_path_coverage.md` §Negative
steering for the full taxonomy and per-class verification commands.
The fixture covers Classes 1, 2, 3a, 4 (×2 — within-sequence-mixed +
clean-3/3), 5, 6, and 7. Class 3b and Class 8 are uncovered:

- **Class 3b** (mixed `no_reversion` + `pose_collapses` in the same
  sequence) — skipped as a representative-selection artefact. The
  same code paths fire as Class 7 + Class 3a together. See report
  Coverage gap 4.
- **Class 8** (`new_contamination` aggregated) — not produced by the
  discovery run at any resolution. Will be covered by a separate
  manufactured fixture or unit test, not by this fixture. See report
  Coverage gap 2.

## Source

Discovery run `tests/full_test_run/results/`, discovery date
2026-05-02, params per `params_full_test.yml`.
