#!/bin/bash
#SBATCH --job-name="nf_resample_mpnn"
# No -p: the partition is site-specific.  tests/run_tests.sh passes
# RECEPTOR_PARTITION_CPU from site.conf as `sbatch -p`, where it beats both
# the environment and a header line.  Submitting this script directly takes
# the cluster's default partition.
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH --time=72:00:00
#SBATCH --output=nextflow_pipeline_%j.out
#SBATCH --error=nextflow_pipeline_%j.err
#SBATCH --mail-type=END,FAIL
# No --mail-user: sbatch(1) mails the submitting user when only --mail-type
# is given, so an address here would be site-specific and redundant.

set -euo pipefail

# ── Usage check ───────────────────────────────────────────────────────────
if [ "$#" -lt 1 ]; then
    echo "Usage: sbatch scripts/run_resample_mpnn.slurm.sh <path/to/params.yml> [extra nextflow args]"
    echo ""
    echo "Runs resample_mpnn.nf — regenerates ProteinMPNN sequences for a"
    echo "single already-generated RFDiffusion design and carries them"
    echo "through QC / negative-steering / orthogonal validation."
    echo ""
    echo "Params file must specify:"
    echo "  source_run_dir:    the ORIGINAL run's results/ dir that produced"
    echo "                     the design being resampled"
    echo "  source_design_id:  RFDiffusion design stem, e.g. 'design_26'"
    echo "  pdb_file:          the SAME pre-docked complex PDB the source run used"
    echo "  contigs:           the SAME contig spec string the source run used"
    echo ""
    echo "See resample_mpnn.nf for the full parameter list."
    exit 1
fi

PARAMS_FILE="$(realpath "$1")"
shift

if [ ! -f "${PARAMS_FILE}" ]; then
    echo "ERROR: params file not found: ${PARAMS_FILE}"
    exit 1
fi

# ── Paths ─────────────────────────────────────────────────────────────────
# Locate the checkout, which is what holds site_conf.sh and the containers.
#
# sbatch does not execute the file it was handed.  It copies that file to
# /var/spool/slurmd/job<id>/slurm_script and runs the copy, so
# ${BASH_SOURCE[0]} names the spool copy and nothing sits beside it.  An
# earlier version of this block trusted BASH_SOURCE alone, which made
# `sbatch /path/to/scripts/run_pipeline.slurm.sh` die on the site_conf.sh
# source line for every submission that did not come from the checkout root.
#
# Probe instead, and take the first directory that really holds site_conf.sh:
#   1. BASH_SOURCE.  Right for `bash scripts/run_pipeline.slurm.sh`, and for
#      the exec out of an installation wrapper, where this script is a child
#      process rather than the file that was submitted.
#   2. The path sbatch was handed, which `scontrol show job` reports as
#      Command=.  This is the only route back to the checkout when the script
#      itself was submitted from an unrelated directory.
#   3. RECEPTOR_PIPELINE_DIR, when the environment already names the checkout.
#   4. The submit directory, either a checkout or an installation root that
#      contains one.
_self_dir_candidates() {
    printf '%s\n' "$(dirname "${BASH_SOURCE[0]}")"
    if [ -n "${SLURM_JOB_ID:-}" ] && command -v scontrol >/dev/null 2>&1; then
        local _cmd
        _cmd="$(scontrol show job "${SLURM_JOB_ID}" 2>/dev/null \
                | tr -s ' ' '\n' | sed -n 's/^Command=//p' | head -1)" || true
        if [ -n "${_cmd}" ]; then
            printf '%s\n' "$(dirname "${_cmd}")"
        fi
    fi
    if [ -n "${RECEPTOR_PIPELINE_DIR:-}" ]; then
        printf '%s\n' "${RECEPTOR_PIPELINE_DIR}/scripts"
    fi
    if [ -n "${SLURM_SUBMIT_DIR:-}" ]; then
        printf '%s\n' "${SLURM_SUBMIT_DIR}/scripts"
        printf '%s\n' "${SLURM_SUBMIT_DIR}/receptor-resurfacing-pipeline/scripts"
    fi
    return 0
}

_SELF_DIR=""
while IFS= read -r _cand; do
    [ -n "${_cand}" ] || continue
    if [ -f "${_cand}/site_conf.sh" ]; then
        _SELF_DIR="$(cd "${_cand}" && pwd)"
        break
    fi
done < <(_self_dir_candidates)

if [ -z "${_SELF_DIR}" ]; then
    echo "ERROR: cannot find the pipeline checkout (its scripts/site_conf.sh)." >&2
    echo "       Tried, in order:" >&2
    _self_dir_candidates | sed 's|^|         |' >&2
    echo "       Export RECEPTOR_PIPELINE_DIR to the checkout root, or submit" >&2
    echo "       from inside the checkout." >&2
    exit 1
fi

_REPO_ROOT="$(cd "${_SELF_DIR}/.." && pwd)"
# shellcheck source=scripts/site_conf.sh
source "${_SELF_DIR}/site_conf.sh"
PIPELINE_DIR="${RECEPTOR_PIPELINE_DIR:-${_REPO_ROOT}}"
NEXTFLOW_IMG="${PIPELINE_DIR}/containers/NextFlow.img"
RFDIFF_CONTAINER="${PIPELINE_DIR}/containers/HADDOCK_RFDiffusion_ProteinMPNN_MMseqs2.img"
AF2_DATA_DIR="/nbi/Reference-Data/AlphaFold/db-v2.3.2"

EXPERIMENT_DIR="$(dirname "${PARAMS_FILE}")"

# ── Java ──────────────────────────────────────────────────────────────────
export JAVA_HOME="${PIPELINE_DIR}/containers/jdk-17.0.2"
export PATH="${JAVA_HOME}/bin:${PATH}"

# ── Nextflow environment ──────────────────────────────────────────────────
export NXF_OFFLINE=true
export NXF_PLUGINS_DEFAULT=false
export NXF_HOME="${PIPELINE_DIR}/nxf_home"
export NXF_WORK="${EXPERIMENT_DIR}/work"
export NXF_TEMP="${EXPERIMENT_DIR}/tmp"

mkdir -p "${NXF_HOME}" "${NXF_WORK}" "${NXF_TEMP}"

# ── Extract nextflow binary if needed ─────────────────────────────────────
NEXTFLOW_BIN="${NXF_HOME}/nextflow"
if [ ! -x "${NEXTFLOW_BIN}" ]; then
    echo "Extracting nextflow binary from container..."
    singularity exec "${NEXTFLOW_IMG}" cat /usr/local/bin/nextflow > "${NEXTFLOW_BIN}"
    chmod +x "${NEXTFLOW_BIN}"
fi

# ── Seed plugin cache if needed ───────────────────────────────────────────
if [ ! -d "${NXF_HOME}/plugins" ] || [ -z "$(ls -A "${NXF_HOME}/plugins" 2>/dev/null)" ]; then
    echo "Seeding NXF_HOME from container..."
    singularity exec --bind "${NXF_HOME}:/mnt/out" "${NEXTFLOW_IMG}" \
        bash -c "cp -r /opt/nextflow/* /mnt/out" 2>/dev/null || true
fi

# ── Launch ────────────────────────────────────────────────────────────────
echo "============================================================"
echo "Receptor Resurfacing Pipeline — Resample-MPNN Launcher"
echo "============================================================"
echo "Params file:     ${PARAMS_FILE}"
echo "Experiment dir:  ${EXPERIMENT_DIR}"
echo "Pipeline dir:    ${PIPELINE_DIR}"
echo "NXF_HOME:        ${NXF_HOME}"
echo "NXF_WORK:        ${NXF_WORK}"
echo "NXF_TEMP:        ${NXF_TEMP}"
echo "JAVA_HOME:       ${JAVA_HOME}"
echo "Java:            $(java -version 2>&1 | head -1)"
echo "sbatch:          $(which sbatch)"
echo "Nextflow:        ${NEXTFLOW_BIN}"
echo "Date:            $(date)"
echo "Node:            $(hostname)"
echo "============================================================"

"${NEXTFLOW_BIN}" run "${PIPELINE_DIR}/resample_mpnn.nf" \
    -params-file "${PARAMS_FILE}" \
    --rfdiff_container "${RFDIFF_CONTAINER}" \
    --af2_data_dir "${AF2_DATA_DIR}" \
    -resume \
    "$@"

echo ""
echo "============================================================"
echo "Pipeline finished: $(date)"
echo "============================================================"
