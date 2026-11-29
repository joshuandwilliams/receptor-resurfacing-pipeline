#!/bin/bash
# -----------------------------------------------------------------------------
# tests/run_tests.sh
# -----------------------------------------------------------------------------
# Fan-out dispatcher: submit per-module Nextflow test SLURM jobs in parallel.
# Runs on the HPC login node (NOT itself a SLURM job — just calls sbatch
# repeatedly and exits).
#
# Usage:
#   ./tests/run_tests.sh --modules MOD [MOD ...] [--with-plots] [--dry-run]
#
# Examples:
#   ./tests/run_tests.sh --modules rfdiffusion proteinmpnn
#   ./tests/run_tests.sh --modules negative_steering --with-plots
#   ./tests/run_tests.sh --modules rfdiffusion --dry-run        # print, don't submit
#
# Recognised modules: rfdiffusion, proteinmpnn, rosetta_filtering,
# negative_steering, orthogonal_metrics, pose_solver, full_test_run.
#
# full_test_run runs the end-to-end main.nf pipeline against
# tests/full_test_run/params_full_test.yml.  It uses the project-root
# scripts/run_pipeline.slurm.sh launcher (not a per-module test wrapper).  ETA
# is ~24h+ depending on GPU queue.  --no-clean preserves Nextflow state
# (work/, .nextflow*) so a follow-up sbatch with --resume can continue
# an interrupted run.
#
# --with-plots adds the per-module plot SLURM script as a dependency
# (afterok:<workflow-job-id>) so plots only run if the workflow test
# succeeds.  Modules without a plot script (pose_solver, full_test_run)
# silently skip.
#
# Each module is its own independent sbatch — they run in parallel
# subject to cluster capacity.  Output / error logs land in each
# module's tests/<module>/ directory (slurm_<jobid>.out / .err).
# -----------------------------------------------------------------------------

set -euo pipefail

# ERR trap: print the failing command + line + exit code BEFORE the
# shell exits.  Defends against the failure mode this script hit at
# commit c15923f, where the last command of a function returned
# non-zero from a short-circuited `[ ... ] && cmd`, killing the
# dispatcher mid-loop with no visible diagnostic.
trap 'rc=$?; printf >&2 "\nERROR: %s exited %d at line %d:\n  %s\n" \
    "$(basename "$0")" "$rc" "${LINENO}" "${BASH_COMMAND}"' ERR

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

# site.conf, for the same reason scripts/run_pipeline.slurm.sh sources it.
# This dispatcher reads RECEPTOR_PARTITION_CPU below to build `sbatch -p`, and
# sbatch exports the submitting environment into the job, which is how
# nextflow.config's System.getenv() calls see the queue names at all. Without
# this the dispatcher only worked from a shell that had already sourced
# site.conf by hand, and no document in this repository says to. An already
# exported non-empty value still wins, so a one-off override on the command
# line is unaffected.
# shellcheck source=../scripts/site_conf.sh
source "$(dirname "${SCRIPT_DIR}")/scripts/site_conf.sh"

VALID_MODULES=(
    rfdiffusion
    proteinmpnn
    rosetta_filtering
    negative_steering
    orthogonal_metrics
    pose_solver
    full_test_run
)

MODULES=()
WITH_PLOTS=0
DRY_RUN=0
CLEAN=1   # default ON; --no-clean to opt out

usage() {
    cat <<EOF
Usage: $(basename "$0") --modules MOD [MOD ...] [--with-plots] [--no-clean] [--dry-run]

  --modules     One or more of: ${VALID_MODULES[*]}
  --with-plots  Also submit the per-module plot SLURM script with an
                afterok:<workflow-job> dependency.
  --no-clean    Skip pre-run cleanup.  By default the dispatcher wipes
                stale Nextflow/SLURM artefacts in each tests/<module>/
                before sbatch'ing so the new run is not served from
                Nextflow's resume cache.  Use --no-clean if you DO want
                to resume an interrupted run.
  --dry-run     Print what would be submitted, but do not call sbatch.
EOF
}

while [[ $# -gt 0 ]]; do
    case "$1" in
        --modules)
            shift
            while [[ $# -gt 0 && "$1" != --* ]]; do
                MODULES+=("$1"); shift
            done
            ;;
        --with-plots)  WITH_PLOTS=1; shift ;;
        --no-clean)    CLEAN=0;      shift ;;
        --dry-run)     DRY_RUN=1;    shift ;;
        -h|--help)     usage; exit 0 ;;
        *)             echo "ERROR: unknown argument: $1" >&2; usage; exit 2 ;;
    esac
done

if [ ${#MODULES[@]} -eq 0 ]; then
    echo "ERROR: --modules requires at least one module" >&2
    usage
    exit 2
fi

# Validate every requested module name.
for m in "${MODULES[@]}"; do
    if [[ ! " ${VALID_MODULES[*]} " == *" $m "* ]]; then
        echo "ERROR: unknown module: $m" >&2
        echo "       valid: ${VALID_MODULES[*]}" >&2
        exit 2
    fi
done

clean_module() {
    # Wipe stale Nextflow + SLURM artefacts so the next run starts from
    # scratch (Nextflow's resume cache would otherwise serve cached
    # outputs from the previous run with the previous code).  Preserves
    # the inputs (data/, bin/), the fixture (example_output_files/), the
    # workflow definitions (test_*.nf, run_test_*.slurm.sh), the manifest,
    # and the .tar.gz backups.
    local module="$1"
    local mod_dir="${SCRIPT_DIR}/${module}"

    echo "[${module}] clean: wiping work/ tmp/ receptor_resurfacing_results/ "
    echo "[${module}]        .nextflow* slurm_*.out|err test_plots_*.out|err"

    if [ "${DRY_RUN}" = "1" ]; then
        return
    fi

    rm -rf  "${mod_dir}/work" \
            "${mod_dir}/tmp" \
            "${mod_dir}/receptor_resurfacing_results" \
            "${mod_dir}"/.nextflow*
    # Per-job logs from previous runs.  Glob-with-nullglob so the rm
    # silently no-ops when there are no matches.
    shopt -s nullglob
    local stale_logs=(
        "${mod_dir}"/slurm_*.out
        "${mod_dir}"/slurm_*.err
        "${mod_dir}"/test_plots_*.out
        "${mod_dir}"/test_plots_*.err
    )
    shopt -u nullglob
    # Use a full `if` (not `[ … ] && rm …`) so that an empty stale_logs
    # array doesn't make this function return non-zero on its last
    # command, which under `set -e` would silently kill the dispatcher.
    if [ ${#stale_logs[@]} -gt 0 ]; then
        rm -f "${stale_logs[@]}"
    fi
}

submit_one() {
    local module="$1"
    local mod_dir="${SCRIPT_DIR}/${module}"
    # --chdir and -p on the command line, because both are site-specific
    # and neither belongs in a tracked #SBATCH header.  sbatch's own
    # precedence puts a command-line option above an environment variable
    # above a header line, so this wins.  The module scripts resolve their
    # inputs from $PWD, which is what --chdir sets, so it is load-bearing
    # rather than cosmetic: ${BASH_SOURCE[0]} points into
    # /var/spool/slurmd under sbatch and cannot be used instead.
    local _sb=(--parsable --chdir="${mod_dir}")
    [ -n "${RECEPTOR_PARTITION_CPU:-}" ] && _sb+=(-p "${RECEPTOR_PARTITION_CPU}")

    # full_test_run is the end-to-end pipeline run, not a per-module
    # test.  Its launcher lives in scripts/ (scripts/run_pipeline.slurm.sh)
    # and takes a params file as an argument.  Special-case it here so
    # the dispatcher's clean + sbatch flow still applies.
    if [ "${module}" = "full_test_run" ]; then
        local repo_root="$(dirname "${SCRIPT_DIR}")"
        local pipeline_script="${repo_root}/scripts/run_pipeline.slurm.sh"
        local params_file="${mod_dir}/params_full_test.yml"
        if [ ! -f "${pipeline_script}" ]; then
            echo "[${module}] SKIP: pipeline launcher not found: ${pipeline_script}" >&2
            return
        fi
        if [ ! -f "${params_file}" ]; then
            echo "[${module}] SKIP: params file not found: ${params_file}" >&2
            return
        fi
        if [ "${CLEAN}" = "1" ]; then
            clean_module "${module}"
        fi
        echo "[${module}] sbatch ${pipeline_script} ${params_file}"
        if [ "${DRY_RUN}" = "1" ]; then
            echo "[${module}]   (dry-run; nothing submitted)"
        else
            local jid
            jid=$(sbatch "${_sb[@]}" "${pipeline_script}" "${params_file}")
            echo "[${module}]   pipeline job id: ${jid}"
            echo "[${module}]   outdir: ${mod_dir}/results"
            echo "[${module}]   ETA: ~24h+ (subject to GPU queue)"
        fi
        if [ "${WITH_PLOTS}" = "1" ]; then
            echo "[${module}]   --with-plots is a no-op: the full pipeline runs every plot process inline." >&2
        fi
        return
    fi

    local workflow_script="${mod_dir}/run_test_${module}.slurm.sh"

    if [ ! -f "${workflow_script}" ]; then
        echo "[${module}] SKIP: workflow script not found: ${workflow_script}" >&2
        return
    fi

    if [ "${CLEAN}" = "1" ]; then
        clean_module "${module}"
    fi

    echo "[${module}] sbatch ${workflow_script}"
    if [ "${DRY_RUN}" = "1" ]; then
        local workflow_jid="DRY_RUN_JOBID"
    else
        # sbatch with --parsable emits just the job id on stdout, which
        # makes the dependency wiring below trivial.
        local workflow_jid
        workflow_jid=$(sbatch "${_sb[@]}" "${workflow_script}")
        echo "[${module}]   workflow job id: ${workflow_jid}"
    fi

    if [ "${WITH_PLOTS}" = "1" ]; then
        # Plot test SLURM scripts vary by module name:
        #   tests/<module>/run_test_<module>_plots.slurm.sh
        # except a couple where the naming differs slightly — list them
        # all here.  Modules without a plot script (pose_solver) silently skip.
        local plot_scripts=()
        case "${module}" in
            rfdiffusion|proteinmpnn|rosetta_filtering)
                # Singular short name: run_test_<short>_plots.slurm.sh
                local short="${module/proteinmpnn/mpnn}"
                short="${short/rosetta_filtering/rosetta_filtering}"
                plot_scripts+=("${mod_dir}/run_test_${short}_plots.slurm.sh")
                ;;
            negative_steering)
                plot_scripts+=("${mod_dir}/run_test_negsteer_plots.slurm.sh")
                plot_scripts+=("${mod_dir}/run_test_negsteer_within_sequence_plots.slurm.sh")
                ;;
            orthogonal_metrics)
                plot_scripts+=("${mod_dir}/run_test_orthogonal_metrics_plot.slurm.sh")
                ;;
            pose_solver)
                # No plot tests yet — POSE_SOLVER_PLOTS runs inline as
                # part of the workflow test.
                ;;
        esac

        for plot_script in "${plot_scripts[@]:-}"; do
            # Skip the empty-array sentinel emitted by `${arr[@]:-}` under set -u.
            [ -z "${plot_script}" ] && continue
            if [ ! -f "${plot_script}" ]; then
                echo "[${module}]   SKIP plot test: ${plot_script} (not found)" >&2
                continue
            fi
            echo "[${module}]   --with-plots: sbatch ${plot_script} (afterok:${workflow_jid})"
            if [ "${DRY_RUN}" != "1" ]; then
                local plot_jid
                plot_jid=$(sbatch "${_sb[@]}" \
                    --dependency=afterok:"${workflow_jid}" \
                    "${plot_script}")
                echo "[${module}]   plot job id:     ${plot_jid}"
            fi
        done
    fi
}

echo "============================================================"
echo "run_tests.sh"
echo "  Modules:    ${MODULES[*]}"
echo "  With plots: ${WITH_PLOTS}"
echo "  Clean:      ${CLEAN}   (--no-clean to skip)"
echo "  Dry-run:    ${DRY_RUN}"
echo "============================================================"

for m in "${MODULES[@]}"; do
    submit_one "$m"
done

echo "============================================================"
if [ "${DRY_RUN}" = "1" ]; then
    echo "Dry-run complete — nothing was submitted."
else
    echo "All requested jobs submitted.  Monitor with: squeue -u \$USER"
    echo "When a module finishes, refresh its fixture with:"
    echo "  sbatch tests/update_example_dataset.slurm.sh \\"
    echo "        --module <module> \\"
    echo "        --updated-output-folder tests/<module>/receptor_resurfacing_results"
fi
echo "============================================================"
