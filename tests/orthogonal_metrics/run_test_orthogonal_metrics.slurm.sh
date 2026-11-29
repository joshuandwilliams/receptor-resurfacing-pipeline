#!/bin/bash
#SBATCH --job-name="nf_test_orthogonal"
# No -p: the partition is site-specific.  tests/run_tests.sh passes
# RECEPTOR_PARTITION_CPU from site.conf as `sbatch -p`, where it beats both
# the environment and a header line.  Submitting this script directly takes
# the cluster's default partition.
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH --time=24:00:00
#SBATCH --output=slurm_%j.out
#SBATCH --error=slurm_%j.err
#SBATCH --mail-type=END,FAIL
# No --mail-user: sbatch(1) mails the submitting user when only --mail-type
# is given, so an address here would be site-specific and redundant.
# No --chdir: the path is site-specific.  tests/run_tests.sh passes it as
# `sbatch --chdir`, which is what sets the $PWD this script resolves its
# inputs from.  Submit from this directory if you run it by hand.

# -----------------------------------------------------------------------------
# Launch wrapper for the orthogonal-metrics test (P0-31).
#
# Runs the full post-negative-steering cascade on a completed
# test_negative_steering output dir.  Expects:
#
#   tests/negative_steering/receptor_resurfacing_results/negative_steering/
#       cross_sequence_summary.csv
#       runs/design_*_seq_*/{plan.json, effector_template.cif, cycle_0/...}
#
# Five stages downstream of that:
#   1. NEGSTEER_INTERFACE_METRICS     — P0-29
#   2. EXTRACT_SURVIVOR_MANIFEST
#   3. AF3-no-MSA         \\
#      biophysical        |  — three streams, each fan-out per survivor
#      Rosetta            /
#   4. NEGSTEER_ORTHOGONAL_METRICS    — merge + filter
#
# The launcher itself is lightweight (jic-medium, 2 cpu, 4 GB).  Heavy
# work happens in the spawned process jobs — AF3_NOMSA_ON_SURVIVORS hits
# jic-gpu with up to max_af3_parallel=30 concurrent jobs.  Wall-clock
# budget of 24h is generous for a 20-survivor test; real wall will be
# dominated by AF3 (~5-10 min per survivor) plus queue waits.
# -----------------------------------------------------------------------------

set -euo pipefail

# ── Paths ─────────────────────────────────────────────────────────────────
PIPELINE_DIR="${RECEPTOR_PIPELINE_DIR:-$(cd "../.." && pwd)}"
NEXTFLOW_IMG="${PIPELINE_DIR}/containers/NextFlow.img"

# ── Site configuration ────────────────────────────────────────────────────
# nextflow.config reads every partition name out of the environment
# (System.getenv('RECEPTOR_PARTITION_GPU') and friends). Without this source
# those lookups return null, Nextflow submits each process with no
# `#SBATCH -p`, and the work lands on the cluster's default partition. CPU
# stages survive that. GPU ones do not, because the default partition has no
# GPU nodes, and sbatch rejects the job outright:
#   sbatch: error: Batch job submission failed: Requested node configuration
#   is not available
# RECEPTOR_PIPELINE_DIR is exported first because a non-empty value already in
# the environment beats site.conf, so this keeps the dir resolved above.
export RECEPTOR_PIPELINE_DIR="${PIPELINE_DIR}"
# shellcheck source=../../scripts/site_conf.sh
source "${PIPELINE_DIR}/scripts/site_conf.sh"

TEST_DIR="${PIPELINE_DIR}/tests/orthogonal_metrics"
NXF_HOME="${PIPELINE_DIR}/nxf_home"
NXF_WORK="${TEST_DIR}/work"
NXF_TEMP="${TEST_DIR}/tmp"

# ── Java ──────────────────────────────────────────────────────────────────
export JAVA_HOME="${PIPELINE_DIR}/containers/jdk-17.0.2"
export PATH="${JAVA_HOME}/bin:${PATH}"

# ── Nextflow environment ──────────────────────────────────────────────────
export NXF_OFFLINE=true
export NXF_PLUGINS_DEFAULT=false
export NXF_HOME="${NXF_HOME}"
export NXF_WORK="${NXF_WORK}"
export NXF_TEMP="${NXF_TEMP}"

mkdir -p "${NXF_HOME}" "${NXF_WORK}" "${NXF_TEMP}"

# ── Nextflow binary ───────────────────────────────────────────────────────
NEXTFLOW_BIN="${NXF_HOME}/nextflow"
# Extracted to a private temp file and moved into place, because rename is
# atomic within a filesystem and a plain redirect is not.  The five per-module
# harnesses share one NXF_HOME, so submitting them together had each writing
# this file while the others tried to run it.  Two died with "Text file busy",
# and one ran a half-written file, which is still chmod +x, so `[ ! -x ]`
# passed, the truncated script did nothing and exited 0, and the harness
# printed "Test finished" having run no pipeline at all.
#
# The size check is the second half.  An empty or truncated launcher is
# executable and silently successful, so its presence is not evidence it works.
if [ ! -s "${NEXTFLOW_BIN}" ] || [ "$(stat -c %s "${NEXTFLOW_BIN}" 2>/dev/null || echo 0)" -lt 1000000 ]; then
    echo "Extracting nextflow binary from container..."
    _tmp="${NEXTFLOW_BIN}.$$"
    singularity exec "${NEXTFLOW_IMG}" cat /usr/local/bin/nextflow > "${_tmp}"
    chmod +x "${_tmp}"
    mv -f "${_tmp}" "${NEXTFLOW_BIN}"
fi

# ── Seed plugin cache if needed ───────────────────────────────────────────
if [ ! -d "${NXF_HOME}/plugins" ] || [ -z "$(ls -A "${NXF_HOME}/plugins" 2>/dev/null)" ]; then
    echo "Seeding NXF_HOME from container..."
    singularity exec --bind "${NXF_HOME}:/mnt/out" "${NEXTFLOW_IMG}" \
        bash -c "cp -r /opt/nextflow/* /mnt/out" 2>/dev/null || true
fi

# ── Launch ────────────────────────────────────────────────────────────────
echo "============================================================"
echo "Orthogonal-Metrics Test — Nextflow Launcher (P0-31)"
echo "============================================================"
echo "Pipeline dir:  ${PIPELINE_DIR}"
echo "Test dir:      ${TEST_DIR}"
echo "NXF_WORK:      ${NXF_WORK}"
echo "Date:          $(date)"
echo "Node:          $(hostname)"
echo "============================================================"

"${NEXTFLOW_BIN}" run "${TEST_DIR}/test_orthogonal_metrics.nf" \
    -c "${PIPELINE_DIR}/nextflow.config" \
    -resume \
    "$@"

echo ""
echo "============================================================"
echo "Test finished: $(date)"
echo "============================================================"
