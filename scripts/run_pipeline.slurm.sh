#!/bin/bash
#SBATCH --job-name="nf_receptor_resurfacing"
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH --time=72:00:00
#SBATCH --output=nextflow_pipeline_%j.out
#SBATCH --error=nextflow_pipeline_%j.err
# No --mail-user: sbatch(1) says --mail-type alone mails the submitting user,
# so naming an address here would be both site-specific and redundant.
#SBATCH --mail-type=END,FAIL
#
# No -p: the partition is site-specific and nothing site-specific is tracked
# here.  Run this script directly and it resubmits itself with
# RECEPTOR_PARTITION_HEAD from site.conf; see the block that does it below.

set -euo pipefail

# ── Usage check ───────────────────────────────────────────────────────────
if [ "$#" -lt 1 ]; then
    echo "Usage: sbatch scripts/run_pipeline.slurm.sh <path/to/params.yml> [extra nextflow args]"
    echo ""
    echo "Params file can specify either:"
    echo "  pdb_file:          Pre-docked complex PDB (skips the pose solver)"
    echo "  receptor_input:    Receptor monomer PDB (+ effector_input → pose solver docks them)"
    echo "  effector_input:    Effector monomer PDB (Branch A also requires pose_solver_pairs)"
    echo ""
    echo "Both inputs must be PDB files."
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

# Run directly rather than through sbatch, and this submits itself with the
# head partition from site.conf:
#
#     scripts/run_pipeline.slurm.sh params.yml
#
# The partition cannot be an #SBATCH header, because nothing site-specific is
# tracked in this repository, and a header cannot read site.conf. Without one
# this cluster's job_submit/lua plugin chose jic-training, which caps at two
# days against a 72h request, with EnforcePartLimits=NO so the job is accepted
# at submit and killed at the limit instead.
#
# `sbatch scripts/run_pipeline.slurm.sh ...` still works and still takes
# whatever partition the caller gives it, because SLURM_JOB_ID is set by then.
if [ -z "${SLURM_JOB_ID:-}" ]; then
    exec sbatch ${RECEPTOR_PARTITION_HEAD:+-p "${RECEPTOR_PARTITION_HEAD}"} \
        "${_SELF_DIR}/$(basename "${BASH_SOURCE[0]}")" "${PARAMS_FILE}" "$@"
fi
NEXTFLOW_IMG="${PIPELINE_DIR}/containers/NextFlow.img"
# Combined container providing RFDiffusion, ProteinMPNN and MMseqs2.
# Its filename/recipe still bundle HADDOCK3, but the haddock3 CLI is
# unused — Branch A docking is now the pose solver (modules/pose_solver.nf).
# Variable name kept as RFDIFF_CONTAINER for backwards compatibility with
# the .nf modules that reference it as params.rfdiff_container.
RFDIFF_CONTAINER="${PIPELINE_DIR}/containers/HADDOCK_RFDiffusion_ProteinMPNN_MMseqs2.img"
AF2_DATA_DIR="${RECEPTOR_AF2_DB:-}"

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
echo "Receptor Resurfacing Pipeline v0.4.0 — Nextflow Launcher"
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

"${NEXTFLOW_BIN}" run "${PIPELINE_DIR}/main.nf" \
    -params-file "${PARAMS_FILE}" \
    --rfdiff_container "${RFDIFF_CONTAINER}" \
    --af2_data_dir "${AF2_DATA_DIR}" \
    -resume \
    "$@"

echo ""
echo "============================================================"
echo "Pipeline finished: $(date)"
echo "============================================================"
