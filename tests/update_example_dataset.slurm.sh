#!/bin/bash
#SBATCH --job-name="update_examples"
# No -p: the partition is site-specific.  See site.conf.example.
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH --mem=4G
#SBATCH --time=00:30:00
#SBATCH --output=update_examples_%j.out
#SBATCH --error=update_examples_%j.err
# No --chdir: sbatch starts the job in the submitting directory.
# -----------------------------------------------------------------------------
# update_example_dataset.slurm.sh
# -----------------------------------------------------------------------------
# Replace tests/<module>/example_output_files/ with the subset of a freshly-
# run output folder that matches tests/<module>/reference_manifest.txt.
#
# Usage:
#   sbatch tests/update_example_dataset.slurm.sh \
#         --module <module> \
#         --updated-output-folder <path-to-receptor_resurfacing_results>
#
# Example:
#   sbatch tests/update_example_dataset.slurm.sh \
#         --module rfdiffusion \
#         --updated-output-folder tests/rfdiffusion/receptor_resurfacing_results
#
# Notes:
# - The script runs non-interactively (no confirmation prompt).  Diff is
#   printed to stdout so you can review in slurm_<job-id>.out / .err.
# - A manifest pattern that matches ZERO files in the updated output
#   folder is a hard error: either the test run didn't produce that
#   output, or the manifest is stale.  Fix one before re-running.
# - To preview without writing, run locally on Mac:
#       python3 tests/_update_example_dataset_impl.py \
#           --module rfdiffusion --updated-output-folder <path> --dry-run
# - After this job completes, copy example_output_files/ back to wherever you
#   commit from, then commit + push.  The two rsync wrappers that used to do
#   this were specific to one cluster and one SSH alias, so they moved to
#   resurfacing-experiments under scripts/maintainer/.
# -----------------------------------------------------------------------------

set -euo pipefail

# Find the impl alongside this script.  Under sbatch, ${BASH_SOURCE[0]}
# resolves to the spool-copy at /var/spool/slurmd/job<id>/, NOT to the
# real tests/ directory.  Prefer ${PWD} (set by #SBATCH --chdir above);
# fall back to BASH_SOURCE for direct shell invocation.
if [ -f "${PWD}/_update_example_dataset_impl.py" ]; then
    IMPL="${PWD}/_update_example_dataset_impl.py"
else
    SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
    IMPL="${SCRIPT_DIR}/_update_example_dataset_impl.py"
fi

if [ ! -f "${IMPL}" ]; then
    echo "ERROR: implementation not found.  Tried:" >&2
    echo "  ${PWD}/_update_example_dataset_impl.py" >&2
    echo "  ${BASH_SOURCE[0]%/*}/_update_example_dataset_impl.py" >&2
    exit 2
fi

echo "============================================================"
echo "update_example_dataset.slurm.sh"
echo "  Date: $(date)"
echo "  Node: $(hostname)"
echo "  CWD:  $(pwd)"
echo "  Args: $*"
echo "============================================================"

python3 "${IMPL}" "$@"

echo ""
echo "============================================================"
echo "Update complete: $(date)"
echo "============================================================"
echo "Next step, wherever you commit from:"
echo "  copy this run's tests/<module>/example_output_files/ back"
echo "  git diff --stat tests/<module>/example_output_files/"
echo "  git add tests/<module>/example_output_files/"
echo "  git commit -m \"tests/<module>: regenerate example_output_files\""
echo "  git push"
