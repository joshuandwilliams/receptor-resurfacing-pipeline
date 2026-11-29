/*
 * =============================================================================
 * modules/negsteer_controls.nf
 *
 * Task 6 (P0-6, revised in v7) · Scrambled and polyA negative controls.
 *
 * TWO negative-control variants are generated once per cohort and run
 * through the SAME negative-steering inner loop as a real MPNN sequence,
 * BOTH against the input structure (the receptor+effector complex going
 * into RFDiffusion — "rfdiffusion_input.pdb"):
 *
 *   control_scrambled  — the design region of the input receptor
 *                        sequence is permuted under a deterministic
 *                        seed, preserving length and amino-acid
 *                        composition.  Tests the ranker's bias toward
 *                        sequence-pattern matching independent of
 *                        geometric design intent.
 *
 *   control_polyA      — design-region positions are substituted with
 *                        alanine, EXCEPT where the source receptor
 *                        already carries glycine (those stay G to avoid
 *                        forcing alanine into glycine-only Φ/ψ wells).
 *                        Tests the ranker's reliance on the designable
 *                        surface for its binding-site call.
 *
 * Outside the design region the receptor is held verbatim in BOTH
 * controls.  The effector chain is passed through unchanged (controls
 * test the receptor binding face, not the effector).
 *
 * The "design region on the input structure" is the gap between anchor
 * segments in the contigs string — i.e. positions on the native
 * receptor that RFDiffusion is being asked to REPLACE with de novo
 * chemistry.  Derived by DERIVE_INPUT_INDICES (process below) via the
 * bin/derive_input_design_region.py script.
 *
 * TOTAL controls per cohort = 2 (not 2N).  The headline question they
 * answer — "if RFDiffusion did a terrible job, what metrics would those
 * sequences get?" — is a property of the target + its contigs, not of
 * any particular RFDiffusion design.  Per-design pathology is covered
 * by Task 8 AUROC instead.
 *
 * Re-uses `negsteer run` as the orchestrator so controls go through
 * identical Boltz settings, identical post-processing, and produce an
 * identical passing_summary.csv shape.  The only difference is the
 * row_type.txt sidecar this process writes alongside the
 * passing_summary, which cross_sequence_summary.py picks up to mark
 * these rows as 'control_scrambled' or 'control_polyA'.
 * =============================================================================
 */


/*
 * DERIVE_INPUT_INDICES
 * ────────────────────
 * Produce the two index files the NEGSTEER_CONTROLS process consumes:
 *   input_design_region.txt   — 1-based positional indices on the receptor
 *                               chain (matches derive_design_region.py format)
 *   input_true_interface.txt  — 0-based positional indices (matches
 *                               derive_true_interface.py format)
 *
 * Runs once per pipeline invocation (not fan-out).  Consumes the
 * rfdiffusion_input.pdb and the resolved contigs string — both produced
 * by either Branch A (BUILD_CONTIGS) or Branch B (RESOLVE_CONTIGS) of
 * the preprocessing workflow.
 */
process DERIVE_INPUT_INDICES {
    tag "derive_input_indices"
    label 'cpu'

    publishDir "${params.outdir}/negative_steering/controls_inputs", mode: 'copy'

    input:
    path  input_pdb
    val   contigs
    val   receptor_chain
    val   effector_chain
    val   contact_cutoff
    path  derive_script

    output:
    path "input_design_region.txt",  emit: design_region
    path "input_true_interface.txt", emit: true_interface
    // Re-emit the input PDB so downstream consumers can pick it up
    // from this process's output channels without sharing the
    // upstream rfdiff_pdb_ch with a second operator consumer.
    path "${input_pdb.name}",        emit: input_pdb

    script:
    """
    set -euo pipefail

    singularity exec --bind \${PWD}:\${PWD} ${params.boltz2_container} \\
        python ${derive_script} \\
            --input-pdb           ${input_pdb} \\
            --contigs             "${contigs}" \\
            --receptor-chain      ${receptor_chain} \\
            --effector-chain      ${effector_chain} \\
            --contact-cutoff      ${contact_cutoff} \\
            --design-region-output input_design_region.txt \\
            --true-interface-output input_true_interface.txt

    echo "Input-structure design region + true interface derived:"
    ls -la input_design_region.txt input_true_interface.txt
    """

    // Same two formats as NEGSTEER_DERIVE_INDICES — 1-based ranges for
    // the design region, 0-based one-per-line for the true interface.
    //
    // No copy of the input PDB.  The third output re-emits the staged
    // input under its own name, which the real script relies on too,
    // and copying a file onto itself would fail.
    stub:
    """
    {
        printf '# derived from input structure ${input_pdb.name} + contigs\\n'
        printf '# contigs: ${contigs}\\n'
        printf '# receptor chain: ${receptor_chain}\\n'
        printf '# coordinate system: 1-based positional indices on the receptor chain\\n'
        printf '3-6\\n'
    } > input_design_region.txt

    {
        printf '# derived from input structure ${input_pdb.name} + contigs\\n'
        printf '# contact cutoff: ${contact_cutoff}\\n'
        printf '# coordinate system: 0-based positional indices on the receptor chain\\n'
        printf '3\\n4\\n'
    } > input_true_interface.txt
    """
}


process NEGSTEER_CONTROLS {
    tag "${control_name}"
    label 'gpu'

    publishDir "${params.outdir}/negative_steering/runs", mode: 'copy'

    input:
    // control_name = "input_control_<scrambled|polyA>"
    // control_type = "scrambled" | "polyA"
    // input_pdb    = rfdiffusion_input.pdb (receptor + effector complex)
    // design_region = input_design_region.txt from DERIVE_INPUT_INDICES
    // true_interface = input_true_interface.txt from DERIVE_INPUT_INDICES
    tuple val(control_name), val(control_type),
          path(input_pdb), path(design_region), path(true_interface)
    val  receptor_chain
    val  effector_chain
    val  plan_extra_args
    val  postprocess_rmsd_threshold
    val  postprocess_metric_column
    val  postprocess_contact_cutoff
    path build_script

    output:
    path "${control_name}/", emit: per_control_workdir

    script:
    """
    set -euo pipefail

    mkdir -p ${control_name}/inputs

    # ─── Extract effector sequence from the input PDB ─────────────────
    # The input PDB carries both chains; we need the effector as a
    # single-record FASTA to hand to build_control_sequences.py.  Use
    # the same get_chain_sequence helper the rest of the pipeline
    # uses, so chain-letter conventions stay consistent.
    singularity exec --bind \${PWD}:\${PWD} ${params.boltz2_container} \\
        python - <<PYEOF
import sys
from pathlib import Path
sys.path.insert(0, "${projectDir}/bin")
from structure_metrics import get_chain_sequence
seq = get_chain_sequence(Path("${input_pdb}"), "${effector_chain}")
if not seq:
    raise SystemExit("ERROR: effector chain empty in ${input_pdb}")
out = Path("${control_name}/inputs/source_effector.fasta")
out.parent.mkdir(parents=True, exist_ok=True)
out.write_text(f">effector\\n{seq}\\n")
print(f"wrote {out} ({len(seq)} effector residues)")
PYEOF

    # ─── Build the control receptor + companion FASTAs ───────────────
    singularity exec --bind \${PWD}:\${PWD} ${params.boltz2_container} \\
        python ${build_script} \\
            --source-pdb         "${input_pdb}" \\
            --design-region-file "${design_region}" \\
            --effector-fasta     "${control_name}/inputs/source_effector.fasta" \\
            --receptor-chain     "${receptor_chain}" \\
            --effector-chain     "${effector_chain}" \\
            --output-dir         "${control_name}/inputs"

    # The synthesised files the orchestrator will consume.  build_control_
    # sequences.py writes three single-record FASTAs:
    #   control_scrambled_receptor.fasta
    #   control_polyA_receptor.fasta
    #   effector.fasta
    # We pick the receptor matching this control_type and use the shared
    # effector.fasta for both flavours.
    CONTROL_RECEPTOR="${control_name}/inputs/control_${control_type}_receptor.fasta"
    EFFECTOR_FASTA="${control_name}/inputs/effector.fasta"
    if [[ ! -f "\$CONTROL_RECEPTOR" || ! -f "\$EFFECTOR_FASTA" ]]; then
        echo "ERROR: build_control_sequences did not produce expected files" >&2
        ls -la "${control_name}/inputs/" >&2
        exit 1
    fi

    # ─── Stamp the row_type sidecar BEFORE running the orchestrator ──
    # cross_sequence_summary.py reads this file from the same directory
    # as passing_summary.csv.  Writing it up-front (rather than after
    # the orchestrator finishes) means even a crashed inner loop leaves
    # the workdir in a state where the partial output is correctly
    # identified as a control rather than mistaken for a steered run.
    echo "control_${control_type}" > ${control_name}/row_type.txt

    # ─── Hand the control sequence to the negative-steering engine ───
    # Same invocation as NEGSTEER_RUN_ONE.  --reference-pdb is the input
    # PDB because, for the controls, the "true" complex is the input
    # structure itself — we're asking "what does Boltz say about this
    # input structure if we wreck the native sequence at the would-be
    # design region?" and the true-interface indices were derived
    # against this exact PDB by DERIVE_INPUT_INDICES.
    #
    # This used to shell out to bin/negative_steering_run_one.sh.  That
    # script went with the vendored engine, so the invocation moved to
    # the engine's own `negsteer run` command, exactly as
    # NEGSTEER_RUN_ONE does.
    singularity exec --nv --bind \${PWD}:\${PWD} ${params.negsteer_container} \\
        negsteer run \\
            --name            "${control_name}" \\
            --receptor-fasta  "\$CONTROL_RECEPTOR" \\
            --effector-fasta  "\$EFFECTOR_FASTA" \\
            --reference-pdb   "${input_pdb}" \\
            --design-region   "${design_region}" \\
            --true-interface  "${true_interface}" \\
            --receptor-chain  "${receptor_chain}" \\
            --effector-chain  "${effector_chain}" \\
            --outdir          "${control_name}" \\
            ${plan_extra_args} \\
            --postprocess-rmsd-threshold  "${postprocess_rmsd_threshold}" \\
            --metric-column               "${postprocess_metric_column}" \\
            --postprocess-contact-cutoff  "${postprocess_contact_cutoff}"

    # Same invariant check as NEGSTEER_RUN_ONE — fail loudly if the
    # final deliverable is missing.
    if [[ ! -f "${control_name}/passing_summary.csv" ]]; then
        echo "ERROR: ${control_name}/passing_summary.csv not produced" >&2
        ls -la ${control_name}/ || true
        exit 1
    fi
    """

    // The same workdir shape NEGSTEER_RUN_ONE's stub writes, because the
    // two are mixed into one channel and the aggregator walks them
    // identically.  The one real difference is row_type.txt, which marks
    // the row as a control so cross_sequence_summary.py keeps it out of
    // the cross-rank and main.nf's onComplete check picks it up.
    stub:
    """
    mkdir -p ${control_name}/inputs ${control_name}/cycle_0

    echo "control_${control_type}" > ${control_name}/row_type.txt

    printf '>receptor\\nAAAAAAAAAAAAAAAAA\\n' \\
        > ${control_name}/inputs/control_${control_type}_receptor.fasta
    printf '>effector\\nMRFSTLLAIFAALS\\n' \\
        > ${control_name}/inputs/effector.fasta

    printf 'ATOM      1  CA  GLY ${receptor_chain}   1       0.000   0.000   0.000  1.00 90.00           C\\n' \\
        > ${control_name}/cycle_0/canonical_prediction.pdb
    printf 'ATOM      2  CA  GLY ${effector_chain}   1       5.000   0.000   0.000  1.00 90.00           C\\nEND\\n' \\
        >> ${control_name}/cycle_0/canonical_prediction.pdb
    printf 'data_stub\\n_entry.id stub\\n' > ${control_name}/cycle_0/effector_template.cif

    GT=\$(readlink -f ${input_pdb})
    CANON=\$(readlink -f ${control_name}/cycle_0/canonical_prediction.pdb)
    CIF=\$(readlink -f ${control_name}/cycle_0/effector_template.cif)

    {
        printf '{"ground_truth": "%s", "effector_template_cif": "%s",' "\$GT" "\$CIF"
        printf ' "truth_receptor_chain": "${receptor_chain}",'
        printf ' "truth_effector_chain": "${effector_chain}",'
        printf ' "pred_receptor_chain": "${receptor_chain}",'
        printf ' "pred_effector_chain": "${effector_chain}",'
        printf ' "true_interface_idx": [3, 4], "skip_steering": false,'
        printf ' "designs": []}\\n'
    } > ${control_name}/cycle_0/plan.json

    {
        printf 'rank_by_composite_score,cycle,design,canonical_pdb,n_seeds,'
        printf 'n_pass,outcome,ra_eff_vs_truth_median,true_jaccard_median\\n'
        printf '1,0,design_00,%s,1,1,steered,9.9,0.1\\n' "\$CANON"
    } > ${control_name}/passing_summary.csv

    {
        printf 'cycle,design,n_seeds,canonical_pdb,'
        printf 'steered_ra_eff_vs_truth_median,steered_true_jaccard_median\\n'
        printf '0,design_00,1,%s,9.9,0.1\\n' "\$CANON"
    } > ${control_name}/aggregated_results.csv

    {
        printf 'cycle,design,seed_index,status,pdb,'
        printf 'steered_ra_eff_vs_truth,steered_true_jaccard\\n'
        printf '0,design_00,0,ok,%s,9.9,0.1\\n' "\$CANON"
    } > ${control_name}/raw_per_seed_results.csv

    printf '0\\n' > ${control_name}/run_one_runtime_sec.txt

    printf '{"name": "${control_name}", "status": "ok", "n_pass": 1}\\n' \\
        > ${control_name}/negsteer_result.json
    """
}
