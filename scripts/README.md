# scripts/

Five scripts, all run by hand. Nothing here is invoked by `main.nf`.
Everything in `bin/` is.

## Launching a run

| | |
|---|---|
| `run_pipeline.slurm.sh` | Submits `main.nf`. `sbatch scripts/run_pipeline.slurm.sh <params.yml> [extra nextflow args]`. |
| `run_resample_mpnn.slurm.sh` | Submits `resample_mpnn.nf`, which regenerates ProteinMPNN sequences for one already-generated RFdiffusion design and carries them through QC, negative steering and orthogonal validation. |

Both resolve the repository root from their own location, so they work from any
working directory, and `RECEPTOR_PIPELINE_DIR` in `site.conf` overrides it.
The run's `work/` and `tmp/` go next to the params file, not next to the
checkout, so one checkout serves many campaigns.

## Site configuration

| | |
|---|---|
| `site_conf.sh` | Sourced by the launchers. Loads `site.conf` without clobbering anything already in the environment. |

Precedence, highest first: a value already exported (including one `sbatch`
carried from the submitting shell), then `site.conf`, then each consumer's own
default. That ordering is what lets a one-off run override a setting on the
command line without editing `site.conf`.

Copy `site.conf.example` to `site.conf` and fill in the values it lists:

- three SLURM partitions, plus the account and the QOS
- the GPU request string
- four AlphaFold database and model paths
- the negative-steering install directory and container image
- the pipeline checkout directory
- the output root, for the `check_test_run` test tier

`site.conf` is gitignored. A checkout therefore carries no cluster's queue
names, account or filesystem layout.

No script in this repository hardcodes a partition.
`check_environment.slurm.sh` needs a GPU one, so submit it as
`sbatch -p "$RECEPTOR_PARTITION_GPU" scripts/check_environment.slurm.sh`. A
`sbatch -p` on the command line beats both the environment and a header
line.

## Cluster operations

| | |
|---|---|
| `check_environment.slurm.sh` | Pre-flight check on a GPU node. Confirms every container, model weight and CUDA runtime the pipeline needs is present and loadable, before a 72-hour run discovers it is not. Run this first at a new site. |
| `clean_finished_run.sh` | Reclaims disk and inodes from one finished run. Refuses a run that was never executed, warns loudly on a failed one, then deletes `work/`, `.nextflow/cache` and `.nextflow/plr`. Those three are orphaned once `work/` is gone. |

`clean_finished_run.sh` takes a run directory, which is wherever the run's
`params.yml` lives.

## What used to be here

Seven scripts have been removed, because none of them is needed to run the
pipeline. Four were a maintainer's own loop against one specific cluster, and
each hardcoded a path, host or key that no other site has:

- `sync_to_hpc.sh` and `sync_from_hpc.sh` rsynced a checkout to a named host
  over a named SSH alias and key. Anyone else clones the repository on their
  own cluster instead.
- `refresh_orthog_fixture.sh` and `rewrite_fixture_paths.py` regenerated this
  repository's committed test fixtures from one cluster's `/hpc-home/` layout.

`pipeline_intro_for_students.ipynb` was a teaching tour of what each stage
does, which is documentation for a particular lab rather than part of the tool.
`make_gblocks.py` reverse-translated chosen sequences for gBlock ordering,
which is wet-lab work downstream of the pipeline. The Colab notebook
`RFDiffusion_JoshW_v4_incremental_save_2.ipynb` is what this pipeline replaced.

All seven are in
[`resurfacing-experiments`](https://github.com/joshuandwilliams/resurfacing-experiments),
under `scripts/maintainer/`, `teaching/`, `scripts/` and
`notes/colab_precursor/` respectively.
